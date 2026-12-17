/*
#include "bipartite_matching.hpp"

#include <memory>
#include <vector>

// 这是可编译的起始模板。请在此处实现带权二分图最大权匹配算法。
struct BipartiteMatcher::Impl {
    Impl(std::uint32_t left_count, std::uint32_t right_count, const std::vector<Edge>& edges)
        : left_count(left_count), right_count(right_count), edges(edges) {}

    std::uint32_t left_count;
    std::uint32_t right_count;
    std::vector<Edge> edges;
};

BipartiteMatcher::BipartiteMatcher(std::uint32_t left_count, std::uint32_t right_count,
                                   const std::vector<Edge>& edges)
    : impl_(std::make_unique<Impl>(left_count, right_count, edges)) {}

BipartiteMatcher::~BipartiteMatcher() = default;

std::vector<std::int32_t> BipartiteMatcher::maximumWeightMatching() const {
    // 请实现总权重最大的非空合法匹配；无边时返回全 -1 表示无解。
    // 当前占位实现只能处理无边输入，任何有边的测试都会失败。
    return std::vector<std::int32_t>(impl_->left_count, -1);
}
*/
#include "bipartite_matching.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <memory>
#include <queue>
#include <utility>
#include <vector>

namespace {

constexpr std::int64_t kInf = std::numeric_limits<std::int64_t>::max() / 4;

class MinCostFlow {
public:
    struct Edge {
        int to, rev, cap;
        std::int64_t cost;
    };

    explicit MinCostFlow(int n) : n_(n), g_(n) {}

    int AddEdge(int u, int v, int cap, std::int64_t cost) {
        int idx = static_cast<int>(g_[u].size());
        g_[u].push_back(Edge{v, static_cast<int>(g_[v].size()), cap, cost});
        g_[v].push_back(Edge{u, idx, 0, -cost});
        return idx;
    }

    const Edge& EdgeAt(int u, int idx) const { return g_[u][idx]; }

    // 不断增广，直到最短增广路的真实费用 >= 0（即再增广也不会提高总权重）
    void AugmentWhileNegative(int s, int t) {
        std::vector<std::int64_t> pot(n_, 0);

        // 初始势：SPFA（初始图是分层 DAG，只有前进边，很快）
        {
            std::vector<std::int64_t> dist(n_, kInf);
            std::vector<char> inq(n_, 0);
            std::vector<int> q;
            dist[s] = 0;
            q.push_back(s);
            inq[s] = 1;
            for (std::size_t head = 0; head < q.size(); ++head) {
                int u = q[head];
                inq[u] = 0;
                for (const Edge& e : g_[u]) {
                    if (e.cap > 0 && dist[e.to] > dist[u] + e.cost) {
                        dist[e.to] = dist[u] + e.cost;
                        if (!inq[e.to]) {
                            inq[e.to] = 1;
                            q.push_back(e.to);
                        }
                    }
                }
            }
            for (int i = 0; i < n_; ++i)
                if (dist[i] < kInf) pot[i] = dist[i];
        }

        std::vector<std::int64_t> dist(n_);
        std::vector<int> pv(n_), pe(n_);

        while (true) {
            std::fill(dist.begin(), dist.end(), kInf);
            std::fill(pv.begin(), pv.end(), -1);
            std::fill(pe.begin(), pe.end(), -1);

            using State = std::pair<std::int64_t, int>;
            std::priority_queue<State, std::vector<State>, std::greater<State>> pq;
            dist[s] = 0;
            pq.push({0, s});

            while (!pq.empty()) {
                const auto [d, u] = pq.top();
                pq.pop();
                if (d != dist[u]) continue;

                for (int i = 0; i < static_cast<int>(g_[u].size()); ++i) {
                    const Edge& e = g_[u][i];
                    if (e.cap <= 0) continue;
                    const std::int64_t nd = d + e.cost + pot[u] - pot[e.to];
                    if (nd < dist[e.to]) {
                        dist[e.to] = nd;
                        pv[e.to] = u;
                        pe[e.to] = i;
                        pq.push({nd, e.to});
                    }
                }
            }

            if (dist[t] >= kInf) break;

            const std::int64_t real_cost = dist[t] + pot[t] - pot[s];
            if (real_cost >= 0) break;  // 再增广也不能提高总权重，停

            for (int i = 0; i < n_; ++i)
                if (dist[i] < kInf) pot[i] += dist[i];

            for (int v = t; v != s; v = pv[v]) {
                Edge& e = g_[pv[v]][pe[v]];
                e.cap -= 1;
                g_[v][e.rev].cap += 1;
            }
        }
    }

private:
    int n_;
    std::vector<std::vector<Edge>> g_;
};

}  // namespace

struct BipartiteMatcher::Impl {
    Impl(std::uint32_t left_count, std::uint32_t right_count, const std::vector<Edge>& edges)
        : left_count(left_count), right_count(right_count), edges(edges) {}

    std::uint32_t left_count;
    std::uint32_t right_count;
    std::vector<Edge> edges;
};

BipartiteMatcher::BipartiteMatcher(std::uint32_t left_count, std::uint32_t right_count,
                                   const std::vector<Edge>& edges)
    : impl_(std::make_unique<Impl>(left_count, right_count, edges)) {}

BipartiteMatcher::~BipartiteMatcher() = default;

std::vector<std::int32_t> BipartiteMatcher::maximumWeightMatching() const {
    const std::uint32_t L = impl_->left_count;
    const std::uint32_t R = impl_->right_count;
    const std::vector<Edge>& edges = impl_->edges;

    std::vector<std::int32_t> answer(L, -1);
    if (edges.empty()) return answer;

    // 没有正权边时，最优非空匹配就是权重最大的那一条边（全负也必须选一条）
    const Edge* best = &edges.front();
    for (const Edge& e : edges)
        if (e.weight > best->weight) best = &e;
    if (best->weight <= 0) {
        answer[best->left] = static_cast<std::int32_t>(best->right);
        return answer;
    }

    // 有正权边：最优解一定非空，按“允许空匹配”求最大权（流的最小费用）
    const int S = static_cast<int>(L) + static_cast<int>(R);
    const int T = S + 1;
    MinCostFlow mcf(T + 1);

    for (std::uint32_t i = 0; i < L; ++i)
        mcf.AddEdge(S, static_cast<int>(i), 1, 0);
    for (std::uint32_t j = 0; j < R; ++j)
        mcf.AddEdge(static_cast<int>(L + j), T, 1, 0);

    struct Ref {
        std::uint32_t left, right;
        int idx;
    };
    std::vector<Ref> refs;
    refs.reserve(edges.size());
    for (const Edge& e : edges) {
        const int idx = mcf.AddEdge(static_cast<int>(e.left),
                                    static_cast<int>(L + e.right), 1, -e.weight);
        refs.push_back(Ref{e.left, e.right, idx});
    }

    mcf.AugmentWhileNegative(S, T);

    // 正向边容量从 1 变成 0 说明它被选中了
    for (const Ref& r : refs) {
        if (mcf.EdgeAt(static_cast<int>(r.left), r.idx).cap == 0)
            answer[r.left] = static_cast<std::int32_t>(r.right);
    }
    return answer;
}

