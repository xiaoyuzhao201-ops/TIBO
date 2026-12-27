// Four-way comparison of two crossing clades. Inputs are numeric unrooted
// topologies. A query partitions the matched records as X,Z,Y,D and optionally
// excludes other witnesses. The algorithm counts at the median of X, Z and Y.
// G25 can pass --d-lists to mark either the included or excluded D leaves.
// Only paths from labelled leaves to the root are revisited between queries.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using I = int64_t;
using V = array<int, 4>; // X, Z, Y, explicit D or excluded
using Cell = array<I, 8>;
using Query = vector<pair<int, int>>;

static void check(bool good, const string& why) {
    if (!good) throw runtime_error(why);
}
static int integer(int lo, int hi) {
    int v;
    check(bool(cin >> v) && v >= lo && v <= hi, "invalid integer");
    return v;
}
static void add(V& a, const V& b) {
    for (int i = 0; i < 4; ++i) a[i] += b[i];
}
static V difference(const V& a, const V& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2], a[3]-b[3]};
}
static int outside(int total, const V& a) {
    return total - a[0] - a[1] - a[2] - a[3];
}

struct Node {
    int parent = -1, degree = 0, total = 0;
    int head = -1, next = -1, waiting = 0;
    bool marked = false;
    V v{};
};

struct Topology {
    vector<Node> nodes;
    vector<int> at, touched, ready;
    explicit Topology(int n): at(n + 1, -1) {
        nodes.reserve(2*n);
        touched.reserve(2*n);
        ready.reserve(2*n);
    }
    bool has(int tip) const { return at[tip] >= 0; }

    void read(const string& s) {
        nodes.clear();
        fill(at.begin(), at.end(), -1);
        if (s == "-") return;
        check(s.size() > 3 && s.front() == '(' && s.back() == ';', "expected numeric Newick");
        int p = -1;
        bool want = true;
        for (size_t i = 0; i + 1 < s.size();) {
            char c = s[i++];
            if (want) {
                check((p >= 0 || nodes.empty()) && nodes.size() < 2*at.size(), "unexpected child");
                int u = int(nodes.size());
                nodes.emplace_back();
                nodes[u].parent = p;
                if (p >= 0) ++nodes[p].degree;
                if (c == '(') { p = u; continue; }
                check(c >= '1' && c <= '9', "expected a positive numeric terminal");
                size_t tip = size_t(c - '0');
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') {
                    tip = tip*10 + size_t(s[i++]-'0');
                    check(tip < at.size(), "terminal too large");
                }
                check(tip < at.size() && at[tip] == -1, "repeated or unknown terminal");
                at[tip] = u;
                want = false;
            } else if (c == ',') {
                check(p >= 0, "unmatched comma");
                want = true;
            } else {
                check(c == ')' && p >= 0 && nodes[p].degree >= 2, "invalid internal node");
                p = nodes[p].parent;
            }
        }
        check(p == -1 && !want, "unterminated tree");
    }

    void include(int tip) { nodes[at[tip]].total = 1; }

    void finish() {
        for (int i = int(nodes.size()) - 1; i > 0; --i)
            nodes[nodes[i].parent].total += nodes[i].total;
    }

    // Directions without selected X,Z,Y leaves do not contribute here.
    // Their D leaves are still counted in the unresolved denominator.
    void median(const Node& v, const V& whole, Cell& out, bool positives) const {
        V up = difference(whole, v.v);
        int room = nodes[0].total - v.total;
        I corr_ab = I(up[0])*up[1], corr_ac = I(up[0])*up[2], corr_bc = I(up[1])*up[2];
        for (int j = v.head; j != -1; j = nodes[j].next) {
            auto [a,b,c,off] = nodes[j].v;
            corr_ab += I(a)*b; corr_ac += I(a)*c; corr_bc += I(b)*c;
        }
        auto vote = [&](const V& s, int total) {
            I w = positives ? s[3] : outside(total, s);
            if (!w) return;
            I a = s[0], b = s[1], c = s[2];
            I x = whole[0] - a, y = whole[1] - b, z = whole[2] - c;
            out[4] += c*w*(x*y - corr_ab + a*b);
            out[5] += b*w*(x*z - corr_ac + a*c);
            out[6] += a*w*(y*z - corr_bc + b*c);
        };
        vote(up, room);
        for (int j = v.head; j != -1; j = nodes[j].next) vote(nodes[j].v, nodes[j].total);
    }

    Cell count(const Query& query, const vector<int>& labels, bool positives) {
        V whole{};
        touched.clear();
        ready.clear();
        for (auto [index, color]: query) {
            int u = at[labels[index]];
            if (u < 0 || nodes[u].total == 0) continue;
            nodes[u].v[color] = 1;
            ++whole[color];
            ready.push_back(u);
            while (u >= 0 && !nodes[u].marked) {
                Node& here = nodes[u];
                here.marked = true;
                touched.push_back(u);
                int p = here.parent;
                if (p >= 0) {
                    here.next = nodes[p].head;
                    nodes[p].head = u;
                    ++nodes[p].waiting;
                }
                u = p;
            }
        }
        Cell out{whole[0],whole[1],whole[2],positives ? whole[3] : outside(nodes[0].total, whole),0,0,0,0};
        I n = out[0]*out[1]*out[2]*out[3];
        if (n) {
            for (size_t i = 0; i < ready.size(); ++i) {
                const Node& v = nodes[ready[i]];
                if (v.head >= 0 && nodes[v.head].next >= 0) median(v, whole, out, positives);
                if (v.parent >= 0) {
                    Node& p = nodes[v.parent];
                    add(p.v, v.v);
                    if (!--p.waiting) ready.push_back(v.parent);
                }
            }
            check(ready.size() == touched.size() && nodes[0].v == whole, "postorder mismatch");
            out[7] = n - out[4] - out[5] - out[6];
        }
        for (int u: touched) {
            Node& v = nodes[u];
            v.head = v.next = -1;
            v.waiting = 0;
            v.marked = false;
            v.v = {};
        }
        check(*min_element(out.begin(),out.end()) >= 0, "negative quartet tally");
        return out;
    }
};

static void emit(const Cell& r) {
    char buf[40];
    int p = 0;
    for (int i = 0; i < 8; ++i) {
        uint64_t value = uint64_t(r[i]);
        for (int k = 0; k < (i < 4 ? 2 : 8); ++k) {
            buf[p++] = char(value & 255);
            value >>= 8;
        }
        check(!value, "count overflow");
    }
    cout.write(buf, p);
}

static void work(bool d_lists) {
    int L = integer(4, 32000), R = integer(4, 32000);
    int n = integer(4, min(L,R)), q = integer(1, 50000);
    vector<int> a(n), b(n), ix(L+1, -1), iy(R+1, -1);
    for (int i = 0; i < n; ++i) {
        a[i] = integer(1,L); b[i] = integer(1,R);
        check(ix[a[i]] == -1 && iy[b[i]] == -1, "non-bijective registration");
        ix[a[i]] = iy[b[i]] = i;
    }
    vector<Query> queries(q);
    vector<bool> positives(q, false);
    for (int id = 0; id < q; ++id) {
        auto& query = queries[id];
        if (d_lists) positives[id] = integer(0, 1);
        vector<bool> used(n);
        for (int c = 0; c < 4; ++c) {
            int size = integer(c == 3 ? 0 : 1, n);
            for (int j = 0; j < size; ++j) {
                int i = ix[integer(1,L)];
                check(i >= 0 && !used[i], "overlapping or unmapped colours");
                used[i] = true;
                query.emplace_back(i,c);
            }
        }
    }
    Topology left(L), right(R), mask(R);
    string s,t,u;
    while (cin >> s) {
        check(bool(cin >> t >> u), "short locus");
        bool l = s != "-", r = t != "-", masked = u != "-";
        check((l || r) && (!masked || (l && r)), "bad paired configuration");
        left.read(s); right.read(t); mask.read(u);
        for (int i = 0; i < n; ++i) {
            if (masked && mask.has(b[i])) check(right.has(b[i]), "mask outside target");
            if ((!l || left.has(a[i])) && (!r || right.has(b[i])) &&
                (!masked || mask.has(b[i]))) {
                if (l) left.include(a[i]);
                if (r) right.include(b[i]);
            }
        }
        left.finish(); right.finish();
        for (int id = 0; id < q; ++id) {
            const auto& query = queries[id];
            Cell x{}, y{};
            if (l) { x = left.count(query,a,positives[id]); emit(x); }
            if (r) { y = right.count(query,b,positives[id]); emit(y); }
            if (l && r) check(equal(x.begin(),x.begin()+4,y.begin()), "asymmetric sampling");
        }
    }
    cout.flush();
    check(cin.eof() && bool(cout), "I/O failure");
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        check(argc == 1 || (argc == 2 && string(argv[1]) == "--d-lists"), "unknown option");
        work(argc == 2);
    }
    catch (const exception& e) { cerr << e.what() << '\n'; return 1; }
    return 0;
}
