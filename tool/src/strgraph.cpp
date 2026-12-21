#include "strgraph.h"

#include <queue>
#include <unordered_map>

OvType classify(const Overlap& o, int la, int lb, int max_hang, float hang_ratio) {
  int al = o.as, ar = la - o.ae, bl = o.rev ? lb - o.be : o.bs, br = o.rev ? o.bs : lb - o.be;
  int hang = std::min(al, bl) + std::min(ar, br);
  int span = std::max(o.ae - o.as, o.be - o.bs);
  if (hang > max_hang || hang > span * hang_ratio) return OV_INTERNAL;
  if (al <= bl && ar <= br) return OV_A_IN_B;
  if (al >= bl && ar >= br) return OV_B_IN_A;
  return al > bl ? OV_A_TO_B : OV_B_TO_A;
}

StringGraph::StringGraph(const std::vector<uint32_t>& lens) : e(2 * lens.size()), len_(lens), gone_(lens.size(), 0) {}

void StringGraph::add(const Overlap& o, OvType t) {
  int la = len_[o.a], lb = len_[o.b];
  int al = o.as, ar = la - o.ae, bl = o.rev ? lb - o.be : o.bs, br = o.rev ? o.bs : lb - o.be;
  uint32_t v = 2 * o.a, w = 2 * o.b + (o.rev ? 1 : 0);
  int ov = std::min(o.ae - o.as, o.be - o.bs);
  const int ma = (o.as + o.ae) / 2, bl2 = bl + (o.be - o.bs) / 2;  // same column in both oriented frames
  if (t == OV_A_TO_B) {
    e[v].push_back({w, std::max(1, al - bl), ov, o.identity, false, ma, bl2});
    e[w ^ 1].push_back({v ^ 1, std::max(1, br - ar), ov, o.identity, false, lb - bl2, la - ma});
  } else if (t == OV_B_TO_A) {
    e[w].push_back({v, std::max(1, bl - al), ov, o.identity, false, bl2, ma});
    e[v ^ 1].push_back({w ^ 1, std::max(1, ar - br), ov, o.identity, false, la - ma, lb - bl2});
  }
}

void StringGraph::finish() {
  parallel_blocks(e.size(), 1024, [&](size_t lo, size_t hi, int) {
    for (size_t v = lo; v < hi; ++v) {
      auto& x = e[v];
      std::sort(x.begin(), x.end(), [](const SGEdge& p, const SGEdge& q) {
        if (p.adv != q.adv) return p.adv < q.adv;
        if (p.to != q.to) return p.to < q.to;
        return p.ov > q.ov;
      });
      std::vector<SGEdge> y;
      for (auto& z : x) {
        bool dup = false;
        for (auto& w : y) dup |= w.to == z.to;
        if (!dup) y.push_back(z);
      }
      x.swap(y);
    }
  });
  // Both directions must exist after duplicate removal.
  for (size_t v = 0; v < e.size(); ++v)
    for (auto& x : e[v]) {
      bool ok = false;
      for (auto& y : e[x.to ^ 1]) ok |= y.to == ((uint32_t)v ^ 1);
      if (!ok) x.del = true;
    }
}

int StringGraph::degree(uint32_t v) const {
  int d = 0;
  for (auto& x : e[v]) d += !x.del;
  return d;
}
const SGEdge* StringGraph::single(uint32_t v) const {
  const SGEdge* r = nullptr;
  for (auto& x : e[v])
    if (!x.del) {
      if (r) return nullptr;
      r = &x;
    }
  return r;
}
void StringGraph::del_edge(uint32_t v, uint32_t w) {
  for (auto& x : e[v])
    if (x.to == w) x.del = true;
  for (auto& x : e[w ^ 1])
    if (x.to == (v ^ 1)) x.del = true;
}
void StringGraph::drop_node(uint32_t n) {
  for (uint32_t v = 2 * n; v < 2 * n + 2; ++v)
    for (auto& x : e[v])
      if (!x.del) del_edge(v, x.to);
  gone_[n] = 1;
}

size_t StringGraph::transitive_reduction(int fuzz) {
  std::vector<std::vector<uint32_t>> drop(e.size());
  parallel_blocks(e.size(), 256, [&](size_t lo, size_t hi, int) {
    std::unordered_map<uint32_t, int> mark;  // 1 in play, 2 eliminated
    for (size_t v = lo; v < hi; ++v) {
      if (degree(v) < 2) continue;
      mark.clear();
      int far = 0;
      for (auto& x : e[v])
        if (!x.del) mark[x.to] = 1, far = std::max(far, x.adv);
      far += fuzz;
      for (auto& x : e[v]) {
        if (x.del || mark[x.to] != 1) continue;
        for (auto& y : e[x.to]) {
          if (y.del) continue;
          if (x.adv + y.adv > far) break;  // edges are sorted by advance
          auto it = mark.find(y.to);
          if (it != mark.end() && y.to != x.to) it->second = 2;
        }
      }
      for (auto& x : e[v])
        if (!x.del && mark[x.to] == 2) drop[v].push_back(x.to);
    }
  });
  size_t n = 0;
  for (size_t v = 0; v < e.size(); ++v)
    for (uint32_t w : drop[v]) del_edge(v, w), ++n;
  return n;
}

size_t StringGraph::clip_tips(int max_nodes) {
  // Path from a dead end to the node where it meets another branch; empty when it does not.
  auto walk = [&](uint32_t s, int64_t& bp) {
    std::vector<uint32_t> p;
    if (gone_[s >> 1] || degree(s ^ 1) != 0 || degree(s) == 0) return p;
    uint32_t v = s;
    bp = 0;
    p.push_back(v);
    while ((int)p.size() <= max_nodes) {
      const SGEdge* x = single(v);
      if (!x) break;
      bp += x->adv;
      if (degree(x->to ^ 1) > 1) return p;
      v = x->to;
      p.push_back(v);
    }
    p.clear();
    return p;
  };
  std::vector<std::pair<int64_t, uint32_t>> cand;
  for (uint32_t s = 0; s < e.size(); ++s) {
    int64_t bp;
    if (!walk(s, bp).empty()) cand.push_back({bp, s});
  }
  // Shortest first; the last branch at a junction survives because the junction is gone by then.
  std::sort(cand.begin(), cand.end());
  size_t n = 0;
  for (auto& c : cand) {
    int64_t bp;
    for (uint32_t w : walk(c.second, bp)) drop_node(w >> 1), ++n;
  }
  return n;
}

size_t StringGraph::pop_bubbles(int max_span) {
  // Superbubble detection in topological order; keeps the path through the longest overlaps.
  size_t n = 0;
  for (uint32_t s = 0; s < e.size(); ++s) {
    if (gone_[s >> 1] || degree(s) < 2) continue;
    struct Info {
      int dist, left;
      uint32_t from;
      long ov;
    };
    std::unordered_map<uint32_t, Info> in;
    std::vector<uint32_t> ready(1, s), order;
    in[s] = {0, 0, NONE_, 0};
    int open = 0;
    bool fail = false;
    uint32_t sink = NONE_;
    while (!ready.empty() && !fail) {
      uint32_t v = ready.back();
      ready.pop_back();
      order.push_back(v);
      Info iv = in[v];
      if (degree(v) == 0 && v != s) fail = true;
      for (auto& x : e[v]) {
        if (x.del) continue;
        if (x.to == s || (x.to ^ 1) == s || iv.dist + x.adv > max_span || in.size() > 400) {
          fail = true;
          break;
        }
        auto it = in.find(x.to);
        if (it == in.end()) {
          it = in.insert({x.to, {iv.dist + x.adv, degree(x.to ^ 1), v, iv.ov + x.ov}}).first;
          ++open;
        } else if (iv.ov + x.ov > it->second.ov) {
          it->second.from = v;
          it->second.ov = iv.ov + x.ov;
          it->second.dist = iv.dist + x.adv;
        }
        if (--it->second.left == 0) {
          ready.push_back(x.to);
          --open;
        }
      }
      if (!fail && ready.size() == 1 && open == 0) {
        sink = ready[0];
        break;
      }
    }
    if (fail || sink == NONE_ || (sink >> 1) == (s >> 1)) continue;
    std::vector<uint32_t> keep;
    for (uint32_t v = sink; v != NONE_; v = in[v].from) keep.push_back(v);
    for (uint32_t v : order)
      if (v != s && std::find(keep.begin(), keep.end(), v) == keep.end()) drop_node(v >> 1), ++n;
    // Only the kept path may remain between s and the sink.
    for (size_t i = keep.size() - 1; i > 0; --i) {
      std::vector<uint32_t> cut;
      for (auto& x : e[keep[i]])
        if (!x.del && x.to != keep[i - 1]) cut.push_back(x.to);
      for (uint32_t w : cut) del_edge(keep[i], w), ++n;
    }
  }
  return n;
}

size_t StringGraph::drop_short_overlaps(float ratio, float id_weight) {
  std::vector<std::pair<uint32_t, uint32_t>> cut;
  for (uint32_t v = 0; v < e.size(); ++v) {
    if (degree(v) < 2) continue;
    float top = 0, best = 0;
    for (auto& x : e[v])
      if (!x.del) top = std::max(top, x.id);
    auto score = [&](const SGEdge& x) { return x.ov * std::max(0.1f, 1 - id_weight * (top - x.id)); };
    for (auto& x : e[v])
      if (!x.del) best = std::max(best, score(x));
    for (auto& x : e[v])
      if (!x.del && score(x) < ratio * best) cut.push_back({v, x.to});
  }
  for (auto& c : cut) del_edge(c.first, c.second);
  return cut.size();
}

std::vector<StringGraph::Path> StringGraph::unitigs() const {
  std::vector<Path> r;
  size_t n = gone_.size();
  std::vector<uint8_t> seen(n, 0);
  auto next = [&](uint32_t v) -> const SGEdge* {
    const SGEdge* x = single(v);
    if (!x || !single(x->to ^ 1) || (x->to >> 1) == (v >> 1)) return nullptr;
    return x;
  };
  for (int pass = 0; pass < 2; ++pass)
    for (uint32_t u = 0; u < n; ++u) {
      if (gone_[u] || seen[u]) continue;
      uint32_t s = NONE_;
      if (pass) s = 2 * u;
      else if (!next(2 * u + 1)) s = 2 * u;
      else if (!next(2 * u)) s = 2 * u + 1;
      if (s == NONE_) continue;
      Path p;
      uint32_t v = s;
      for (;;) {
        p.v.push_back(v);
        seen[v >> 1] = 1;
        const SGEdge* x = next(v);
        if (!x) break;
        if (seen[x->to >> 1]) {
          if (x->to == s) p.circular = true, p.adv.push_back(x->adv), p.cut.push_back({x->cut, x->tcut});
          break;
        }
        p.adv.push_back(x->adv);
        p.cut.push_back({x->cut, x->tcut});
        v = x->to;
      }
      r.push_back(std::move(p));
    }
  return r;
}
