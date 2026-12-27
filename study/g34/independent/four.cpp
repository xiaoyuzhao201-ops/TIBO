// G34. Exhaustive four-point distances on two integer-labelled trees.
// Input is streamed by check.py. No quartet counts enter this program.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Ids = vector<int>;
using Zones = array<Ids,4>;
using Counts = array<uint64_t,16>;
constexpr int absent = -1;
constexpr int infinity = 16000;
void need(bool ok) { if (!ok) throw runtime_error("invalid numeric tree or input"); }

// Between consecutive leaves the comma depth is their shared path length
// from the root. Between arbitrary leaves take the minimum intervening depth.
// Keep the minimum even when a label is outside the common sample list.
struct Tree {
    Ids leaves, gap, depth, pos;
    Tree(const string &text, const Ids &labels, int n) : depth(n), pos(n, absent) {
        int level = -1, boundary = infinity;
        bool expect = true;
        for (size_t i = 0; i < text.size();) {
            char c = text[i++];
            if (c == '(') {
                need(expect && ++level < infinity);
            } else if (c == ',') {
                need(!expect && level >= 0);
                boundary = min(boundary, level);
                expect = true;
            } else if (c == ')') {
                need(!expect && level >= 0);
                --level;
            } else if (c == ';') {
                need(!expect && level == -1 && i == text.size());
            } else {
                need(expect && c >= '1' && c <= '9' && level >= 0);
                expect = false;
                int number = c - '0';
                while (i < text.size() && '0' <= text[i] && text[i] <= '9') {
                    need(number < int(labels.size()));
                    number = 10*number + text[i++] - '0';
                }
                need(number < int(labels.size()));
                int x = labels[number];
                if (x == absent) continue;
                need(pos[x] == absent);
                pos[x] = int(leaves.size());
                leaves.push_back(x);
                gap.push_back(boundary);
                depth[x] = level + 1;
                boundary = infinity;
            }
        }
        need(!text.empty() && text.back() == ';');
    }
    // Distances in number of edges to all selected leaves, including
    // the original path lengths through suppressed or unselected nodes.
    vector<int16_t> distances(int x) const {
        vector<int16_t> row(pos.size());
        int k = pos[x];
        need(k != absent);
        for (int i = k-1, h = infinity; i >= 0; --i) {
            h = min(h, gap[i+1]);
            row[leaves[i]] = int16_t(depth[x] + depth[leaves[i]] - 2*h);
        }
        for (int i = k+1, h = infinity; i < int(leaves.size()); ++i) {
            h = min(h, gap[i]);
            row[leaves[i]] = int16_t(depth[x] + depth[leaves[i]] - 2*h);
        }
        return row;
    }
};

struct Pair { int16_t l, r; };
using Row = vector<Pair>;

// The two largest sums of distances are equal on a tree. At most one
// cyclic comparison succeeds. Code 3 means all three sums are equal.
inline int split(int a, int b, int c) {
    return 3 - 3*(a<b) - 2*(b<c) - (c<a);
}
inline int cell(Pair xz, Pair xy, Pair yz, Pair xd, Pair zd, Pair yd) {
    return 4*split(xz.l+yd.l, xy.l+zd.l, yz.l+xd.l)
           + split(xz.r+yd.r, xy.r+zd.r, yz.r+xd.r);
}

struct Locus {
    Tree l, r;
    vector<vector<int16_t>> left, right;
    vector<Row> tails;
    Locus(const string &a, const string &b, const Ids &lab4, const Ids &lab3, int n)
        : l(a, lab4, n), r(b, lab3, n), left(n), right(n), tails(n) {}
    Pair dist(int x, int y) const { return {left[x][y],right[x][y]}; }
    void prepare(int x, const Ids &d) {
        if (left[x].empty()) {
            left[x] = l.distances(x);
            right[x] = r.distances(x);
        }
        Row &row = tails[x];
        row.resize(d.size());
        for (size_t i = 0; i < d.size(); ++i) row[i] = dist(x,d[i]);
    }
    void tally(const Zones &query, bool &found) {
        Zones q;
        for (int k=0; k<4; ++k) {
            for (int i: query[k])
                if (l.pos[i] != absent && r.pos[i] != absent) q[k].push_back(i);
            cout << q[k].size() << ' ';
        }
        array<Counts,8> banks{};
        array<int,5> witness{};
        if (all_of(q.begin(), q.end(), [](auto &v){ return !v.empty(); })) {
            const auto &d = q[3];
            for (int k=0; k<3; ++k) for (int x: q[k]) prepare(x, d);
            vector<uint8_t> codes(d.size());
            for (int x: q[0]) for (int z: q[1]) for (int y: q[2]) {
                auto xz=dist(x,z), xy=dist(x,y), yz=dist(y,z);
                const auto &xd=tails[x], &zd=tails[z], &yd=tails[y];
                // Consecutive elements permit auto-vectorization. Every
                // combination still has its own code and histogram update.
                for (size_t i=0; i<d.size(); ++i)
                    codes[i] = uint8_t(cell(xz,xy,yz,xd[i],zd[i],yd[i]));
                for (size_t i=0; i<d.size(); ++i) ++banks[i%8][codes[i]];
                if (!found) for (size_t i=0; i<d.size(); ++i) {
                    int a=codes[i]/4, b=codes[i]%4;
                    if (a<3 && b<3 && a!=b) {
                        witness = {x,z,y,d[i],codes[i]};
                        found = true;
                        break;
                    }
                }
            }
        }
        Counts result{};
        for (const auto &bank: banks)
            for (int i=0; i<16; ++i) result[i] += bank[i];
        for (auto v: result) cout << v << ' ';
        for (auto v: witness) cout << v << ' ';
        cout << '\n';
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    cin.exceptions(ios::badbit | ios::failbit);
    int n, tests, genes;
    cin >> n >> tests >> genes;
    Ids lab4(20486, absent), lab3(10711, absent);
    for (int i=1; i<=n; ++i) {
        int x, y;
        cin >> x >> y;
        lab4.at(x) = lab3.at(y) = i;
    }
    vector<Zones> qs(tests);
    for (auto &q: qs) for (auto &v: q) {
        int m; cin >> m;
        v.resize(m);
        for (int &x: v) { cin >> x; need(x>0 && x<=n); }
    }
    vector<int> seen(tests);
    for (int i=0; i<genes; ++i) {
        string a,b;
        cin >> a >> b;
        Locus trees(a,b,lab4,lab3,n+1);
        for (int j=0; j<tests; ++j) {
            bool found = seen[j];
            trees.tally(qs[j], found);
            seen[j] = found;
        }
    }
}
