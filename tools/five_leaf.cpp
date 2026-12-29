// G43: enumerate every observed five-tuple. Shortest-path edge counts on the
// original numeric tree give each quartet by the unrooted four-point rule.
#include "tricolor.hpp"
#include <numeric>

using namespace std;
using namespace tricolor;

struct Trial {
    int e;
    vector<int> left, right, sister, outside;

    void read(const vector<bool> &anchor, vector<bool> &focal) {
        int limit = int(anchor.size()) - 1;
        auto available = anchor;
        e = number(1, limit);
        check(!anchor[e], "extra cannot be an anchor");
        focal[e] = true;
        for (auto *set : {&left, &right, &sister}) {
            int n = number(1, limit);
            for (int j = 0; j < n; ++j) {
                int leaf = number(1, limit);
                check(available[leaf], "overlap or unknown arm");
                available[leaf] = false;
                focal[leaf] = true;
                set->push_back(leaf);
            }
        }
        for (int i = 1; i <= limit; ++i)
            if (available[i]) outside.push_back(i);
        check(!outside.empty(), "missing outer group");
    }
};

struct Metric {
    const RawTree &tree;
    vector<vector<int>> distance;

    Metric(const RawTree &t, const vector<int> &sources) : tree(t), distance(t.leaf.size()) {
        vector<int> queue;
        for (int id : sources) {
            int start = t.leaf[id];
            if (start < 0) continue;
            auto &d = distance[id];
            d.assign(t.parent.size(), -1);
            queue.assign(1, start);
            d[start] = 0;
            for (size_t j = 0; j < queue.size(); ++j) {
                int u = queue[j];
                t.adjacent(u, [&](int v) {
                    if (d[v] < 0) {
                        d[v] = d[u] + 1;
                        queue.push_back(v);
                    }
                });
            }
            check(queue.size() == t.parent.size(), "disconnected tree");
        }
    }

    vector<int> seen(const vector<int> &all) const {
        vector<int> selected;
        for (int x : all) if (tree.leaf[x] >= 0) selected.push_back(x);
        return selected;
    }

    int d(int a, int b) const { return distance[a][tree.leaf[b]]; }

    int quartet(int a, int b, int c, int out) const {
        int x = d(a, b) + d(c, out);
        int y = d(a, c) + d(b, out);
        int z = d(a, out) + d(b, c);
        if (x == y && y == z) return 3;
        if (x < y && y == z) return 0;
        if (y < x && x == z) return 1;
        check(z < x && x == y, "invalid tree metric");
        return 2;
    }

    void emit(const Trial &q) const {
        auto left = seen(q.left), right = seen(q.right);
        auto sister = seen(q.sister), outside = seen(q.outside);
        int e = q.e;
        bool present = tree.leaf[e] >= 0;
        array<Int, 1024> counts{};
        array<array<int, 5>, 1024> witness;
        I4 ol{}, oright{}, inner{};
        if (present) {
            for (int c : sister) {
                // Keep complete original O and I, even on genes without a joint sample.
                for (int o : outside) {
                    for (int l : left) ++ol[quartet(e, l, c, o)];
                    for (int r : right) ++oright[quartet(e, r, c, o)];
                }
                for (int l : left) for (int r : right) {
                    int i = quartet(l, r, e, c);
                    ++inner[i];
                    for (int o : outside) {
                        int code = (quartet(e,l,c,o) << 8) | (quartet(e,r,c,o) << 6) |
                                   (i << 4) | (quartet(l,r,e,o) << 2) | quartet(l,r,c,o);
                        array<int, 5> tips{l,r,e,c,o};
                        if (!counts[code] || tips < witness[code]) witness[code] = tips;
                        ++counts[code];
                    }
                }
            }
        }
        cout << left.size() << ' ' << right.size() << ' ' << int(present) << ' '
             << sister.size() << ' ' << outside.size();
        for (auto &v : {ol, oright, inner}) for (Int x : v) cout << ' ' << x;
        cout << ' ' << count_if(counts.begin(), counts.end(), [](Int x){return x>0;}) << '\n';
        for (int k = 0; k < 1024; ++k) if (counts[k]) {
            for (int shift = 8; shift >= 0; shift -= 2) cout << "ABCU"[(k >> shift) & 3];
            cout << ' ' << counts[k];
            for (int tip : witness[k]) cout << ' ' << tip;
            for (int i = 0; i < 4; ++i)
                for (int j = i + 1; j < 5; ++j)
                    cout << ' ' << d(witness[k][i], witness[k][j]);
            cout << '\n';
        }
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        int limit = number(5, 20000), n = number(4, limit), q = number(1, 100);
        int loci = number(1, 10000);
        vector<bool> anchor(limit + 1), core(limit + 1);
        for (int j = 0; j < n; ++j) {
            int id = number(1, limit);
            check(!anchor[id], "duplicate registered anchor");
            anchor[id] = true;
        }
        vector<Trial> tests(q);
        for (auto &test : tests) test.read(anchor, core);
        vector<int> focal;
        for (int i=1; i<=limit; ++i) if (core[i]) focal.push_back(i);
        check(focal.size() <= 200, "unexpected G43 scope");
        RawTree tree;
        for (int i = 0; i < loci; ++i) {
            string raw;
            check(bool(cin >> raw), "truncated panel");
            tree.read(raw, limit);
            Metric metric(tree, focal);
            for (const auto &test : tests) metric.emit(test);
        }
        string extra;
        check(!(cin >> extra), "extra data");
        cout.flush();
        check(bool(cout), "failed G43 output");
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 1;
    }
}
