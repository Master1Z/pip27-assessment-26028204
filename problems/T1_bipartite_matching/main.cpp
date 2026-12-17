#include "bipartite_matching.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <random>
#include <vector>

using namespace std;

struct Brute {
    uint32_t L = 0, R = 0;
    vector<vector<pair<uint32_t, long long>>> adj;
    long long best = numeric_limits<long long>::min();
    bool found = false;

    void dfs(uint32_t i, uint32_t mask, long long sum, bool used) {
        if (i == L) {
            if (used) {
                found = true;
                best = max(best, sum);
            }
            return;
        }
        dfs(i + 1, mask, sum, used);              // 左 i 不匹配
        for (auto& [j, w] : adj[i])               // 左 i 匹配到某个右 j
            if (!(mask >> j & 1u))
                dfs(i + 1, mask | (1u << j), sum + w, true);
    }
};

static void check(uint32_t L, uint32_t R, const vector<Edge>& edges) {
    Brute b;
    b.L = L;
    b.R = R;
    b.adj.resize(L);
    for (auto& e : edges) b.adj[e.left].push_back({e.right, e.weight});
    b.dfs(0, 0, 0, false);

    BipartiteMatcher m(L, R, edges);
    auto ans = m.maximumWeightMatching();

    vector<char> usedR(R, 0);
    long long sum = 0;
    bool any = false;
    for (uint32_t i = 0; i < L; ++i) {
        int j = ans[i];
        if (j == -1) continue;
        any = true;
        if (j < 0 || static_cast<uint32_t>(j) >= R || usedR[j]) {
            printf("INVALID: duplicate/out of range\n");
            abort();
        }
        usedR[j] = 1;
        bool foundEdge = false;
        for (auto& e : edges)
            if (e.left == i && e.right == static_cast<uint32_t>(j)) {
                foundEdge = true;
                sum += e.weight;
                break;
            }
        if (!foundEdge) {
            printf("INVALID: edge not in input\n");
            abort();
        }
    }
    if (edges.empty()) {
        if (any) { printf("INVALID: should be all -1\n"); abort(); }
        return;
    }
    if (!any) { printf("INVALID: empty matching\n"); abort(); }
    if (!b.found || sum != b.best) {
        printf("MISMATCH L=%u R=%u got=%lld expect=%lld\n", L, R, sum, b.best);
        abort();
    }
}

int main() {
    // 题面例子
    check(3, 3, {{0,0,5},{0,1,5},{1,0,5},{1,1,5},{2,2,-7}});
    // 边界
    check(3, 3, {});
    check(3, 3, {{0,0,-1},{1,1,-2}});
    check(3, 3, {{0,0,0},{1,1,0}});
    check(1, 1, {{0,0,-5}});

    mt19937 rng(12345);
    for (int t = 0; t < 3000; ++t) {
        uint32_t L = rng() % 7, R = rng() % 7;
        vector<Edge> es;
        if (L > 0 && R > 0) {
            for (uint32_t i = 0; i < L; ++i)
                for (uint32_t j = 0; j < R; ++j)
                    if (rng() % 3 == 0) {
                        long long w = static_cast<long long>(rng() % 41) - 20;
                        es.push_back({i, j, w});
                    }
        }
        check(L, R, es);
    }
    printf("ALL TESTS PASSED\n");
    return 0;
}