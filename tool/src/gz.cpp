// DEFLATE (RFC 1951) and gzip member (RFC 1952) decoding with two-level tables.
#include "gz.h"

namespace {
const size_t WINDOW = 32768, CHUNK = 4u << 20, INBUF = 4u << 20;
const int LBITS = 11, DBITS = 9;

const uint16_t LEN_BASE[29] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,  15,  17,  19,  23, 27,
                               31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
const uint8_t LEN_EXTRA[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                               2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
const uint16_t DIST_BASE[30] = {1,   2,   3,   4,   5,   7,    9,    13,   17,   25,
                                33,  49,  65,  97,  129, 193,  257,  385,  513,  769,
                                1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
const uint8_t DIST_EXTRA[30] = {0, 0, 0, 0, 1, 1, 2, 2,  3,  3,  4,  4,  5,  5,  6,
                                6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

// Entry layout: bits 0-7 code length to consume, 8-15 kind/extra, 16-31 value.
// kind: 0..13 extra bits of a length/distance, 32 literal, 64 end, 128 link, 255 bad.
struct Huff {
  std::vector<uint32_t> t;
  int bits = 0;

  bool build(const uint8_t* len, int n, int primary, bool lit) {
    bits = primary;
    int count[16] = {0}, next[17] = {0};
    for (int i = 0; i < n; ++i) count[len[i]]++;
    count[0] = 0;
    int code = 0, left = 1;
    for (int b = 1; b <= 15; ++b) {
      left = left * 2 - count[b];
      if (left < 0) return false;
      code = (code + count[b - 1]) << 1;
      next[b] = code;
    }
    t.assign((size_t)1 << primary, 0xff01u | (255u << 8));
    // Longest code under each primary prefix decides the subtable size.
    std::vector<uint8_t> sub((size_t)1 << primary, 0);
    int nx[17];
    memcpy(nx, next, sizeof(nx));
    auto rev = [](int c, int l) {
      int r = 0;
      for (int i = 0; i < l; ++i) r = (r << 1) | ((c >> i) & 1);
      return r;
    };
    for (int s = 0; s < n; ++s)
      if (len[s]) {
        int r = rev(nx[len[s]]++, len[s]);
        if (len[s] > primary) {
          uint8_t& m = sub[r & ((1 << primary) - 1)];
          m = std::max<uint8_t>(m, len[s] - primary);
        }
      }
    for (size_t p = 0; p < sub.size(); ++p)
      if (sub[p]) {
        size_t off = t.size();
        t.resize(off + ((size_t)1 << sub[p]), 0xff01u | (255u << 8));
        t[p] = ((uint32_t)off << 16) | (128u << 8) | sub[p];
        if (off > 65535) return false;
      }
    for (int s = 0; s < n; ++s)
      if (len[s]) {
        int l = len[s], r = rev(next[l]++, l);
        uint32_t e;
        if (lit) {
          if (s < 256) e = ((uint32_t)s << 16) | (32u << 8);
          else if (s == 256) e = 64u << 8;
          else if (s < 286) e = ((uint32_t)LEN_BASE[s - 257] << 16) | ((uint32_t)LEN_EXTRA[s - 257] << 8);
          else e = 255u << 8;
        } else {
          e = s < 30 ? ((uint32_t)DIST_BASE[s] << 16) | ((uint32_t)DIST_EXTRA[s] << 8) : 255u << 8;
        }
        if (l <= primary) {
          for (size_t i = r; i < ((size_t)1 << primary); i += (size_t)1 << l) t[i] = e | l;
        } else {
          uint32_t link = t[r & ((1 << primary) - 1)];
          size_t off = link >> 16;
          int sb = link & 255;
          for (size_t i = r >> primary; i < ((size_t)1 << sb); i += (size_t)1 << (l - primary))
            t[off + i] = e | (l - primary);
        }
      }
    return true;
  }
};
}  // namespace

struct ByteSource::Impl {
  std::string path;
  FILE* f = nullptr;
  bool gz = false, eof = false, done = false;
  std::vector<uint8_t> in;
  size_t ip = 0, ie = 0;
  uint64_t bb = 0;
  int bn = 0;
  std::vector<uint8_t> out;  // WINDOW bytes of history then fresh output
  size_t op = 0;
  int state = 0;  // 0 member header, 1 block header, 2 stored, 3 compressed
  bool last = false, any_member = false;
  size_t stored = 0;
  Huff lit, dist;

  void refill_input() {
    if (eof) return;
    size_t rest = ie - ip;
    memmove(in.data(), in.data() + ip, rest);
    ip = 0;
    ie = rest;
    while (ie < INBUF) {
      size_t g = fread(in.data() + ie, 1, INBUF - ie, f);
      if (g == 0) {
        if (ferror(f)) die("read error in " + path);
        eof = true;
        break;
      }
      ie += g;
    }
    memset(in.data() + ie, 0, 16);
  }
  void need(size_t n) {
    if (ie - ip < n) refill_input();
  }
  void fill() {  // at least 56 valid bits unless at the end of input
    uint64_t v;
    memcpy(&v, in.data() + ip, 8);
    bb |= v << bn;
    int take = (63 - bn) >> 3;
    if (ip + take > ie) {
      take = (int)(ie - ip);
      if (bn + take * 8 < 64) bb &= (((uint64_t)1 << (bn + take * 8)) - 1);
    }
    ip += take;
    bn += take * 8;
  }
  uint32_t get(int n) {
    if (bn < n) {
      need(16);
      fill();
      if (bn < n) die("truncated gzip data in " + path);
    }
    uint32_t v = (uint32_t)(bb & (((uint64_t)1 << n) - 1));
    bb >>= n;
    bn -= n;
    return v;
  }
  bool header() {
    // Bits left in the buffer are whole bytes here.
    while (bn >= 8) {
      --ip;
      bn -= 8;
    }
    bb = 0;
    bn = 0;
    need(1 << 16);
    if (ie - ip < 18) return false;
    const uint8_t* q = in.data() + ip;
    if (q[0] != 0x1f || q[1] != 0x8b) {
      if (any_member) return false;  // trailing padding
      die("bad gzip header in " + path);
    }
    int flg = q[3];
    ip += 10;
    if (flg & 4) {
      size_t n = in[ip] | (in[ip + 1] << 8);
      ip += 2 + n;
      need(1 << 12);
    }
    for (int b : {8, 16})
      if (flg & b) {
        while (ip < ie && in[ip]) ++ip;
        ++ip;
      }
    if (flg & 2) ip += 2;
    any_member = true;
    return true;
  }
  void dynamic_tables() {
    static const uint8_t ord[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    int nl = get(5) + 257, nd = get(5) + 1, nc = get(4) + 4;
    uint8_t cl[19] = {0}, len[320] = {0};
    for (int i = 0; i < nc; ++i) cl[ord[i]] = get(3);
    Huff ch;
    if (!ch.build(cl, 19, 7, false)) die("bad deflate block in " + path);
    // Rebuild plain symbol decoding for the code-length alphabet.
    int cnt[8] = {0}, nx[8] = {0}, code = 0;
    for (int i = 0; i < 19; ++i) cnt[cl[i]]++;
    cnt[0] = 0;
    for (int b = 1; b < 8; ++b) {
      code = (code + cnt[b - 1]) << 1;
      nx[b] = code;
    }
    uint8_t sym[128], sl[128];
    memset(sl, 0, sizeof(sl));
    for (int s = 0; s < 19; ++s)
      if (cl[s]) {
        int c = nx[cl[s]]++, r = 0;
        for (int i = 0; i < cl[s]; ++i) r = (r << 1) | ((c >> i) & 1);
        for (int i = r; i < 128; i += 1 << cl[s]) {
          sym[i] = s;
          sl[i] = cl[s];
        }
      }
    for (int i = 0; i < nl + nd;) {
      if (bn < 16) {
        need(16);
        fill();
      }
      int x = bb & 127;
      if (!sl[x] || sl[x] > bn) die("bad deflate code lengths in " + path);
      bb >>= sl[x];
      bn -= sl[x];
      int s = sym[x];
      if (s < 16) {
        len[i++] = s;
        continue;
      }
      int rep, val = 0;
      if (s == 16) {
        if (!i) die("bad deflate repeat in " + path);
        val = len[i - 1];
        rep = 3 + get(2);
      } else if (s == 17) rep = 3 + get(3);
      else rep = 11 + get(7);
      if (i + rep > nl + nd) die("bad deflate repeat in " + path);
      while (rep--) len[i++] = val;
    }
    if (!lit.build(len, nl, LBITS, true) || !dist.build(len + nl, nd, DBITS, false))
      die("bad deflate tables in " + path);
  }
  void fixed_tables() {
    uint8_t len[288], d[32];
    for (int i = 0; i < 288; ++i) len[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
    memset(d, 5, 32);
    lit.build(len, 288, LBITS, true);
    dist.build(d, 32, DBITS, false);
  }
  void inflate_some() {  // produce until op reaches the soft limit or input ends
    const size_t limit = WINDOW + CHUNK;
    while (op < limit && !done) {
      if (state == 0) {
        if (!header()) {
          done = true;
          break;
        }
        state = 1;
        last = false;
      } else if (state == 1) {
        if (last) {
          int drop = bn & 7;
          bb >>= drop;
          bn -= drop;
          get(16), get(16), get(16), get(16);  // CRC32 and ISIZE
          state = 0;
          continue;
        }
        last = get(1);
        int type = get(2);
        if (type == 0) {
          int drop = bn & 7;
          bb >>= drop;
          bn -= drop;
          uint32_t a = get(16), b = get(16);
          if ((a ^ b) != 0xffff) die("bad stored block in " + path);
          stored = a;
          while (bn >= 8) {
            --ip;
            bn -= 8;
          }
          bb = 0;
          bn = 0;
          state = 2;
        } else if (type == 1) {
          fixed_tables();
          state = 3;
        } else if (type == 2) {
          dynamic_tables();
          state = 3;
        } else die("bad deflate block type in " + path);
      } else if (state == 2) {
        need(stored);
        size_t n = std::min(stored, ie - ip);
        if (n < stored) die("truncated gzip data in " + path);
        memcpy(out.data() + op, in.data() + ip, n);
        op += n;
        ip += n;
        state = 1;
      } else {
        const uint32_t *lt = lit.t.data(), *dt = dist.t.data();
        uint8_t* o = out.data();
        while (op < limit) {
          if (ie - ip < 32) need(32);
          fill();
          uint32_t e = lt[bb & ((1 << LBITS) - 1)];
          if (((e >> 8) & 255) == 128) {
            bb >>= LBITS;
            bn -= LBITS;
            e = lt[(e >> 16) + (bb & ((1u << (e & 255)) - 1))];
          }
          bb >>= e & 255;
          bn -= e & 255;
          int kind = (e >> 8) & 255;
          if (kind == 32) {
            o[op++] = e >> 16;
            // A second and third literal usually fit in the same refill.
            for (int r = 0; r < 2; ++r) {
              e = lt[bb & ((1 << LBITS) - 1)];
              if (((e >> 8) & 255) != 32 || bn < 15) break;
              bb >>= e & 255;
              bn -= e & 255;
              o[op++] = e >> 16;
            }
            if (bn < 0) die("truncated gzip data in " + path);
            continue;
          }
          if (kind == 64) {
            state = 1;
            break;
          }
          if (kind > 13) die("bad deflate symbol in " + path);
          size_t len = (e >> 16) + (bb & ((1u << kind) - 1));
          bb >>= kind;
          bn -= kind;
          if (bn < 32) fill();
          e = dt[bb & ((1 << DBITS) - 1)];
          if (((e >> 8) & 255) == 128) {
            bb >>= DBITS;
            bn -= DBITS;
            e = dt[(e >> 16) + (bb & ((1u << (e & 255)) - 1))];
          }
          bb >>= e & 255;
          bn -= e & 255;
          kind = (e >> 8) & 255;
          if (kind > 13) die("bad deflate distance in " + path);
          size_t dd = (e >> 16) + (bb & ((1u << kind) - 1));
          bb >>= kind;
          bn -= kind;
          if (bn < 0) die("truncated gzip data in " + path);
          if (dd > op) die("bad deflate distance in " + path);
          uint8_t *dst = o + op, *src = dst - dd;
          op += len;
          if (dd >= 8) {
            uint8_t* end = o + op;
            do {
              memcpy(dst, src, 8);
              dst += 8;
              src += 8;
            } while (dst < end);
          } else
            for (size_t i = 0; i < len; ++i) dst[i] = src[i];
        }
      }
    }
  }
};

ByteSource::ByteSource(const std::string& path) : p(new Impl) {
  p->path = path;
  p->f = fopen(path.c_str(), "rb");
  if (!p->f) die("cannot open " + path);
  p->in.resize(INBUF + 64);
  p->refill_input();
  p->gz = p->ie >= 2 && p->in[0] == 0x1f && p->in[1] == 0x8b;
  if (p->gz) {
    p->out.resize(WINDOW + CHUNK + 65536 + 1024);
    p->op = WINDOW;
  }
}
ByteSource::~ByteSource() {
  if (p->f) fclose(p->f);
}
bool ByteSource::next(std::vector<char>& o) {
  if (!p->gz) {
    if (p->ie == p->ip) p->refill_input();
    if (p->ie == p->ip) return false;
    o.assign(p->in.data() + p->ip, p->in.data() + p->ie);
    p->ip = p->ie = 0;
    return true;
  }
  if (p->done) return false;
  p->inflate_some();
  size_t n = p->op - WINDOW;
  if (!n) return false;
  o.assign(p->out.data() + WINDOW, p->out.data() + p->op);
  memmove(p->out.data(), p->out.data() + p->op - WINDOW, WINDOW);
  p->op = WINDOW;
  return true;
}
