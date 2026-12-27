// G35 independent enumeration. Numeric published trees only; input protocol
// and native-endian transient output are private to audit.py on this host.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Counts = array<uint32_t, 4>;
using Zones = array<vector<int>, 4>;

void check(bool ok) {
    if (!ok) throw runtime_error("inconsistent tree or quartet partition");
}

// For every pair of relevant leaves, record depth of their shared ancestor.
// Each pair is encountered once, while merging two different child branches.
struct Depth {
    int n;
    vector<int> height;
    vector<bool> seen;

    Depth(int size, const vector<int>& map, const string& tree):
        n(size), height(n*n, -1), seen(n, false) {
        vector<vector<int>> path(1);
        bool want = true;
        for (size_t i=0; i<tree.size(); ) {
            char c=tree[i++];
            if (c=='(') {
                check(want);
                path.emplace_back();
            } else if (isdigit(static_cast<unsigned char>(c))) {
                check(want && path.size()>=2);
                int v=c-'0';
                while (i<tree.size() && isdigit(static_cast<unsigned char>(tree[i]))) {
                    check(v<1000000);
                    v=10*v+tree[i++]-'0';
                }
                if (v<int(map.size()) && map[v]>=0) {
                    int a=map[v];
                    check(!seen[a]);
                    seen[a]=true;
                    for (int b:path.back()) height[a*n+b]=height[b*n+a]=int(path.size());
                    path.back().push_back(a);
                }
                want=false;
            } else if (c==',') {
                check(!want && path.size()>=2);
                want=true;
            } else if (c==')') {
                check(!want && path.size()>=2);
                auto children=std::move(path.back());
                path.pop_back();
                auto& siblings=path.back();
                for (int a:children) for (int b:siblings)
                    height[a*n+b]=height[b*n+a]=int(path.size());
                siblings.insert(siblings.end(),children.begin(),children.end());
            } else {
                check(c==';' && i==tree.size() && !want && path.size()==1);
            }
        }
        check(path.size()==1 && !want && !tree.empty() && tree.back()==';');
    }

    inline int vote(int x,int z,int y,int d) const {
        // The deepest pair is a cherry in the induced quartet. Ties
        // between disjoint pairs indicate the same split. Tied overlapping
        // pairs force a three-way fork and hence an unresolved quartet.
        int a=max(height[x*n+z],height[y*n+d]);
        int b=max(height[x*n+y],height[z*n+d]);
        int c=max(height[x*n+d],height[z*n+y]);
        if (a>b && a>c) return 0;
        if (b>a && b>c) return 1;
        if (c>a && c>b) return 2;
        check(a==b && b==c);
        return 3;
    }
};

void emit(const Counts& r) {
    cout.write(reinterpret_cast<const char*>(r.data()), sizeof(uint32_t)*4);
}

void enumerate(const Depth& tree, const Zones& all, const Zones& present) {
    Counts size{},total{};
    uint64_t choices=1;
    for (int k=0;k<4;++k) {
        size[k]=uint32_t(present[k].size());
        choices*=size[k];
    }
    check(choices<=UINT32_MAX);
    vector<Counts> use(tree.n);
    if (choices) {
        for (int x:present[0]) for (int z:present[1])
            for (int y:present[2]) for (int d:present[3]) {
                const int k=tree.vote(x,z,y,d);
                ++total[k];
                ++use[x][k]; ++use[z][k]; ++use[y][k]; ++use[d][k];
            }
    }
    emit(size);
    emit(total);
    for (int k=0;k<4;++k) {
        Counts sum{};
        for (int i:all[k]) {
            Counts after{};
            for (int j=0;j<4;++j) {
                check(use[i][j]<=total[j]);
                sum[j]+=use[i][j];
                after[j]=total[j]-use[i][j];
            }
            emit(after);
        }
        check(sum==total);
    }
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n,m,l;
    cin>>n>>m>>l;
    check(cin && n>0 && n<=1000 && m>0 && l>0);
    array<vector<int>,2> labels;
    for (int i=0;i<n;++i) for (auto& key:labels) {
        int v; cin>>v;
        check(v>0 && v<=100000);
        if (int(key.size())<=v) key.resize(v+1,-1);
        check(key[v]==-1);
        key[v]=i;
    }
    vector<Zones> tests(m);
    for (auto& test:tests) {
        vector<bool> used(n);
        for (auto& leaves:test) {
            int count; cin>>count;
            check(count>0 && count<=n);
            leaves.resize(count);
            for (auto& v:leaves) {
                cin>>v;
                check(0<=v && v<n && !used[v]);
                used[v]=true;
            }
        }
    }
    for (int i=0;i<l;++i) {
        string gp,k4,k3;
        cin>>gp>>k4>>k3;
        check(bool(cin));
        Depth a(n,labels[0],gp), b(n,labels[0],k4), c(n,labels[1],k3);
        for (const auto& test:tests) {
            Zones native,common;
            for (int k=0;k<4;++k) for (int v:test[k]) if (a.seen[v]) {
                native[k].push_back(v);
                if (b.seen[v] && c.seen[v]) common[k].push_back(v);
            }
            enumerate(a,test,native);
            enumerate(a,test,common);
            enumerate(b,test,common);
            enumerate(c,test,common);
        }
    }
    return 0;
}
