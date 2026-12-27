// Independent G35 joint enumeration. Newick reader and LCA test adapted
// from the G35 material-deletion audit. No data sources opened here.
#include <memory>
#include <utility>
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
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


// Tree order is part of the code. All faces use precisely the same
// ordered set of four indices for each increment of the joint histogram.
template<size_t N>
void tally(const string& mode, const string& gene,
           const array<const Depth*,N>& tree, const vector<Zones>& tests) {
    for (auto p : tree) if (!p) return;
    for (size_t q=0;q<tests.size();++q) {
        cout << mode << '\t' << gene << '\t' << q;
        Zones visible;
        uint64_t eligible=1;
        for (size_t k=0;k<4;++k) {
            for (int id:tests[q][k]) {
                bool shared=true;
                for (auto p:tree) shared=shared && p->seen[id];
                if (shared) visible[k].push_back(id);
            }
            eligible*=visible[k].size();
            cout << '\t' << visible[k].size();
        }
        array<uint64_t,1u<<(2*N)> histogram{};
        if (eligible) {
            for (int x:visible[0]) for (int z:visible[1])
                for (int y:visible[2]) for (int d:visible[3]) {
                    int cell=0;
                    for (auto p:tree) cell=4*cell+p->vote(x,z,y,d);
                    ++histogram[cell];
                }
        }
        uint64_t sum=0;
        cout << '\t';
        for (size_t k=0;k<histogram.size();++k) if (histogram[k]) {
            if (sum) cout << ',';
            for (size_t j=N;j>0;--j) cout << "ABCU"[(k>>(2*(j-1)))&3];
            cout << ':' << histogram[k];
            sum+=histogram[k];
        }
        check(eligible==sum);
        cout << '\n';
    }
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n,m,l;
    cin >> n >> m >> l;
    check(cin && n>0 && n<=1000 && m>0 && l>0);
    vector<int> row;
    for (int i=0;i<n;++i) {
        int k;
        cin >> k;
        check(k>0 && k<=100000);
        if (int(row.size())<=k) row.resize(k+1,-1);
        check(row[k]<0);
        row[k]=i;
    }
    vector<Zones> tests(m);
    for (auto& groups:tests) {
        vector<bool> used(n);
        for (auto& zone:groups) {
            int count;
            cin >> count;
            check(count>0 && count<=n);
            zone.resize(count);
            for (auto& k:zone) {
                cin >> k;
                check(k>0 && k<int(row.size()) && row[k]>=0 && !used[row[k]]);
                k=row[k];
                used[k]=true;
            }
        }
    }
    for (int i=0;i<l;++i) {
        string gene;
        cin >> gene;
        array<unique_ptr<Depth>,5> trees;
        for (auto& p:trees) {
            string text;
            cin >> text;
            check(bool(cin));
            if (text!="-") p=make_unique<Depth>(n,row,text);
        }
        auto a=trees[0].get(), b=trees[1].get(), c=trees[2].get();
        auto k4=trees[3].get(), k3=trees[4].get();
        tally<1>("main",gene,{a},tests);
        tally<1>("strict",gene,{b},tests);
        tally<1>("reduced",gene,{c},tests);
        if (gene.find('_')!=string::npos) continue;
        tally<3>("matched",gene,{a,k4,k3},tests);
        tally<3>("trio",gene,{a,b,c},tests);
        tally<5>("shared",gene,{a,b,c,k4,k3},tests);
    }
    return 0;
}
