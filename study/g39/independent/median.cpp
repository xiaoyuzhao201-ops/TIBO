// Count all requested e at once.  Each cut carries only the three leaf counts.
// Contributions at triplet medians are scattered to intervals of the leaf order.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Int = int64_t;
using Colors = array<Int,3>;
using Votes = array<Int,4>;
constexpr int MAXTIP = 30000;

void need(bool ok) {
    if (!ok) throw runtime_error("invalid tree, disjointness, or quartet totals");
}

struct Node {
    int parent, first, next, start, stop, tip;
};

struct Tree {
    vector<Node> nodes;
    vector<int> position;
    int tips = 0;

    explicit Tree(const string &text): position(MAXTIP,-1) {
        int top = -1;
        bool child = true;
        need(!text.empty() && text.back()==';');
        for (size_t i=0; i<text.size();) {
            char c = text[i++];
            if (c=='(' || (c>='0' && c<='9')) {
                need(child && (top>=0 || nodes.empty()));
                int new_id = int(nodes.size());
                int prev = top<0 ? -1 : nodes[top].first;
                nodes.push_back({top,-1,prev,tips,-1,0});
                if (top>=0) nodes[top].first = new_id;
                if (c=='(') {
                    top = new_id;
                    continue;
                }
                int id = c-'0';
                while (i<text.size() && text[i]>='0' && text[i]<='9') {
                    need(id<MAXTIP);
                    id = 10*id + text[i++]-'0';
                }
                need(id>0 && id<MAXTIP && position[id]<0);
                nodes.back().tip = id;
                position[id] = tips++;
                nodes.back().stop = tips;
                child = false;
            } else if (c==',') {
                need(!child && top>=0);
                child = true;
            } else if (c==')') {
                need(!child && top>=0);
                nodes[top].stop = tips;
                top = nodes[top].parent;
            } else {
                need(c==';' && !child && top==-1 && i==text.size());
            }
        }
    }
};

struct Request {
    vector<int> e;
    vector<int8_t> tag;
    Request():tag(MAXTIP,-1) {
        // Classes 0,1,2 are respectively paired with e for A,B,C.
        for (int c=0; c<4; ++c) {
            int n;
            cin >> n;
            need(cin && 0<=n && n<MAXTIP);
            for (int j=0; j<n; ++j) {
                int t;
                cin >> t;
                need(cin && t>0 && t<MAXTIP && tag[t]<0);
                tag[t] = int8_t(c);
                if (c==3) e.push_back(t);
            }
        }
    }
};

// Products inside one incident component, summed over the local fan.
// Index i stores the product of the two colors other than i.
Votes products(const Colors &v) {
    return {v[1]*v[2],v[0]*v[2],v[0]*v[1],v[0]*v[1]*v[2]};
}

void add(Votes &a,const Votes &b) {
    for (int k=0; k<4; ++k) a[k] += b[k];
}

Votes median(const Colors &total, const Colors &port, const Votes &sum) {
    Votes w{}, same = products(port);
    Colors other;
    for (int i=0; i<3; ++i) other[i] = total[i] - port[i];
    Votes all = products(other);
    // Resolved case i. Color i is in the component toward e.
    // The two remaining leaves must enter two DIFFERENT other components.
    for (int i=0; i<3; ++i)
        w[i] = port[i] * (all[i] - (sum[i] - same[i]));
    // Unresolved. All three colors on distinct components away from e.
    // Subtract three equal-port events and correct the triple intersection.
    w[3] = all[3] + 2*(sum[3] - same[3]);
    for (int i=0; i<3; ++i) w[3] -= other[i]*(sum[i] - same[i]);
    need(*min_element(w.begin(), w.end())>=0);
    return w;
}

// Independent literal enumeration for the small OneKP panels only.
// The minimum of the adjacent-tip LCA depths over (i,j] is depth(LCA(i,j)).
struct Pairs {
    vector<vector<int16_t>> matrix;
    explicit Pairs(const Tree &tree) {
        int n = tree.tips;
        need(n<=1200);
        vector<int> previous(n), depth(tree.nodes.size());
        for (size_t v=1; v<tree.nodes.size(); ++v) {
            auto &node = tree.nodes[v];
            depth[v] = depth[node.parent]+1;
            if (node.start!=tree.nodes[node.parent].start)
                previous[node.start] = depth[node.parent];
        }
        matrix.assign(n, vector<int16_t>(n));
        for (int i=0; i<n; ++i) {
            int value = n*2;
            for (int j=i+1; j<n; ++j) {
                value = min(value,previous[j]);
                matrix[i][j] = matrix[j][i] = int16_t(value);
            }
        }
    }
    Votes enumerate(int e, const array<vector<int>,3> &positions) const {
        Votes w{};
        for (int x:positions[0]) for (int y:positions[1]) for (int z:positions[2]) {
            int a=max(matrix[e][x],matrix[y][z]);
            int b=max(matrix[e][y],matrix[x][z]);
            int c=max(matrix[e][z],matrix[x][y]);
            if (a>b && a>c) ++w[0];
            else if (b>a && b>c) ++w[1];
            else if (c>a && c>b) ++w[2];
            else { need(a==b && b==c); ++w[3]; }
        }
        return w;
    }
};

void count(const string &locus, const Tree &tree, const Request &q, int request, const Pairs *pairs) {
    auto &nodes = tree.nodes;
    vector<Colors> down(nodes.size());
    for (int v=int(nodes.size())-1; v>=0; --v) {
        auto &n = nodes[v];
        if (n.tip && q.tag[n.tip]>=0 && q.tag[n.tip]<3) ++down[v][q.tag[n.tip]];
        if (n.parent>=0) for (int i=0; i<3; ++i) down[n.parent][i] += down[v][i];
    }
    const Colors total = down[0];
    const Int expected = total[0]*total[1]*total[2];
    vector<Votes> deltas(tree.tips+1);
    vector<int> hits(tree.tips+1);
    for (int id:q.e) if (tree.position[id]>=0) ++hits[tree.position[id]+1];
    partial_sum(hits.begin(),hits.end(),hits.begin());
    auto range = [&](int l,int r,const Votes &a) {
        for (int i=0; i<4; ++i) {
            deltas[l][i] += a[i];
            deltas[r][i] -= a[i];
        }
    };
    if (expected && hits.back()) {
        for (int v=0; v<int(nodes.size()); ++v) {
            auto &n = nodes[v];
            if (n.tip) continue;
            Colors up;
            for (int i=0; i<3; ++i) up[i] = total[i] - down[v][i];
            Votes sum = products(up);
            for (int j=n.first; j>=0; j=nodes[j].next) add(sum,products(down[j]));
            if (hits[n.start] || hits.back()>hits[n.stop]) {
                auto w = median(total,up,sum);
                range(0,n.start,w);
                range(n.stop,tree.tips,w);
            }
            for (int j=n.first; j>=0; j=nodes[j].next) {
                auto &k = nodes[j];
                if (hits[k.stop]==hits[k.start]) continue;
                range(k.start,k.stop,median(total,down[j],sum));
            }
        }
        for (int i=1; i<=tree.tips; ++i) add(deltas[i],deltas[i-1]);
        need(deltas.back()==Votes{});
    }
    array<vector<int>,3> positions;
    if (pairs) for (const auto &node:nodes)
        if (node.tip && q.tag[node.tip]>=0 && q.tag[node.tip]<3)
            positions[q.tag[node.tip]].push_back(node.start);
    for (int id:q.e) {
        const int p = tree.position[id];
        Votes votes = p<0 ? Votes{} : deltas[p];
        if (pairs && p>=0) need(pairs->enumerate(p,positions)==votes);
        need(accumulate(votes.begin(),votes.end(),Int(0))==(p<0 ? 0 : expected));
        cout << locus << ' ' << request << ' ' << id << ' ' << (p>=0);
        for (Int value:total) cout << ' ' << value;
        for (Int value:votes) cout << ' ' << value;
        cout << '\n';
    }
}

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    const bool verify=argc==2 && string(argv[1])=="--enumerate";
    need(argc==1 || verify);
    int queries;
    cin >> queries;
    need(cin && queries>0);
    vector<Request> tests(queries);
    string locus,tree;
    while (cin>>locus) {
        cin >> tree;
        need(bool(cin));
        Tree current(tree);
        if (verify) {
            Pairs pairs(current);
            for (int i=0; i<queries; ++i) count(locus,current,tests[i],i,&pairs);
        } else {
            for (int i=0; i<queries; ++i) count(locus,current,tests[i],i,nullptr);
        }
    }
}

