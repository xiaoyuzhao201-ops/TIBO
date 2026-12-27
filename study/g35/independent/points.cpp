// G35. Exhaustive four-point check on the numeric GPWG trees only.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using List = vector<int>;
using Query = array<List,4>;

void need(bool ok) {
    if (!ok) throw runtime_error("invalid numeric tree or four-point metric");
}

struct Tree {
    List tip;
    vector<List> edges, distance;

    explicit Tree(const string &s) : tip(20486, -1) {
        // check.py has verified the numeric Newick grammar and the exact leaf
        // set. Build the undirected graph, keeping all original polytomies.
        List stack;
        for (size_t i=0; i<s.size();) {
            char c=s[i++];
            if (c==',' || c==';') continue;
            if (c==')') {
                need(!stack.empty());
                stack.pop_back();
                continue;
            }
            int u=int(edges.size());
            edges.emplace_back();
            if (!stack.empty()) {
                edges[u].push_back(stack.back());
                edges[stack.back()].push_back(u);
            }
            if (c=='(') stack.push_back(u);
            else {
                need(c>='1' && c<='9');
                int raw=c-'0';
                while (i<s.size() && s[i]>='0' && s[i]<='9') {
                    need(raw<int(tip.size()));
                    raw=raw*10+s[i++]-'0';
                }
                need(raw<int(tip.size()) && tip[raw]<0);
                tip[raw]=u;
            }
        }
        need(!edges.empty() && stack.empty());
        distance.resize(edges.size());
    }

    const List &from(int start) {
        // A tree has just one simple path between two vertices.
        List &d=distance[start];
        if (!d.empty()) return d;
        d.assign(edges.size(),-1);
        d[start]=0;
        List queue{start};
        for (size_t i=0; i<queue.size(); ++i) {
            int u=queue[i];
            for (int v: edges[u]) {
                if (d[v]>=0) continue;
                d[v]=d[u]+1;
                queue.push_back(v);
            }
        }
        need(queue.size()==edges.size());
        return d;
    }

    void count(const Query &q) {
        Query parts;
        bool covered=true;
        for (int i=0; i<4; ++i) {
            for (int raw:q[i]) if (tip.at(raw)>=0) parts[i].push_back(tip[raw]);
            cout << parts[i].size() << ' ';
            if (parts[i].empty()) covered=false;
        }
        array<uint64_t,4> cells{};
        if (covered) {
            for (int x:parts[0]) for (int z:parts[1]) for (int y:parts[2]) {
                const List &dx=from(x), &dz=from(z), &dy=from(y);
                for (int d:parts[3]) {
                    int a=dx[z]+dy[d], b=dx[y]+dz[d], c=dz[y]+dx[d];
                    if (a==b && b==c) ++cells[3];
                    else if (a<b && b==c) ++cells[0];
                    else if (b<a && a==c) ++cells[1];
                    else if (c<a && a==b) ++cells[2];
                    else need(false);
                }
            }
        }
        cout<<cells[0]<<' '<<cells[1]<<' '<<cells[2]<<' '<<cells[3]<<'\n';
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    cin.exceptions(ios::failbit | ios::badbit);
    int nq, nt;
    cin >> nq >> nt;
    vector<Query> queries(nq);
    for (Query &q:queries) for (List &ids:q) {
        int n;
        cin >> n;
        ids.resize(n);
        for (int &x:ids) cin >> x;
    }
    while (nt--) {
        string s;
        cin >> s;
        Tree t(s);
        for (const auto &q:queries) t.count(q);
    }
}
