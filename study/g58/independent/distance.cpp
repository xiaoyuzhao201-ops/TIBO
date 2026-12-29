// G58. Enumerate the four tips; compare all three sums of graph distances.
#include "../../g53/independent/numeric_tree.hpp"
#include <algorithm>
#include <map>
#include <numeric>
#include <utility>

using Counts = array<long long,4>;
using Sides = array<vector<int>,4>;

struct Distances {
    const Tree& t;
    map<int,vector<int>> by_tip;
    explicit Distances(const Tree &tree):t(tree) {}
    const vector<int>& from(int i) {
        auto [it, added]=by_tip.try_emplace(i);
        auto& d=it->second;
        if (added) {
            d.assign(t.links.size(),-1);
            vector<int> todo{i};
            d[i]=0;
            for (size_t k=0;k<todo.size();++k) {
                int v=todo[k];
                for (int w:t.links[v]) if(d[w]<0) {
                    d[w]=d[v]+1;
                    todo.push_back(w);
                }
            }
            insist(todo.size()==t.links.size());
        }
        return d;
    }
};

int pairing(int abcd,int acbd,int adbc) {
    const int maximum=max({abcd,acbd,adbc});
    const int minimum=min({abcd,acbd,adbc});
    if (minimum==maximum) return 3;
    insist((abcd==maximum)+(acbd==maximum)+(adbc==maximum)==2);
    return abcd==minimum?0:acbd==minimum?1:2;
}

void census(const Tree& tree, Distances& d, const string &code, int reference) {
    insist(code.size()==tree.at.size()-1 && reference>=0 && reference<int(tree.at.size()));
    Sides groups;
    for (size_t i=1;i<tree.at.size();++i) {
        int j=code[i-1]-'0';
        insist(j>=0 && j<=4);
        if(j && tree.at[i]>=0) groups[j-1].push_back(tree.at[i]);
    }
    int withdrawn=reference?tree.at[reference]:-1;
    Counts before{},after{},width{},shorter{};
    for (int i=0;i<4;++i) {
        width[i]=groups[i].size();
        shorter[i]=width[i]-count(groups[i].begin(),groups[i].end(),withdrawn);
    }
    for (int a:groups[0]) {
        const auto& da=d.from(a);
        for (int b:groups[1]) {
            const auto& db=d.from(b);
            for (int c:groups[2]) {
                const auto& dc=d.from(c);
                for (int x:groups[3]) {
                    int p=pairing(da[b]+dc[x],da[c]+db[x],da[x]+db[c]);
                    ++before[p];
                    if(a!=withdrawn && b!=withdrawn && c!=withdrawn && x!=withdrawn) ++after[p];
                }
            }
        }
    }
    cout<<(withdrawn>=0);
    for(const auto& values:{width,before,shorter,after})
        for(auto val:values) cout<<' '<<val;
    cout<<'\n';
}

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int count,n,anchor;
    string tree,mask;
    while(cin>>n>>tree>>count){
        insist(n>0 && count>0);
        Tree t(n,tree);
        Distances d(t);
        for(int j=0;j<count;++j){
            insist(bool(cin>>anchor>>mask));
            census(t,d,mask,anchor);
        }
    }
    insist(cin.eof());
}
