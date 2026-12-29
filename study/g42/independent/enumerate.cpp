// Exhaustive rooted, equal-cost verification for the actual measured placements.
// No compression by homogeneous subtrees is used here.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

using Mask=std::uint64_t;
struct State { int cost; Mask gains; };
struct Block { int zeros,ones; std::vector<int> places; };

State merge(State a, State b) {
    Mask x=a.gains, result=0;
    while(x) {
        unsigned shift=__builtin_ctzll(x);
        if(shift+63-__builtin_clzll(b.gains)>=64) throw std::overflow_error("gain mask");
        result|=b.gains<<shift;
        x &= x-1;
    }
    return {a.cost+b.cost,result};
}
State choose(State keep, State other, bool gain) {
    other.cost++;
    if(gain) {
        if(other.gains>>63) throw std::overflow_error("gain");
        other.gains <<= 1;
    }
    if(keep.cost<other.cost) return keep;
    if(keep.cost>other.cost) return other;
    return {keep.cost,keep.gains|other.gains};
}
struct Enumeration {
    int n;
    std::vector<int> parent,zero,one;
    std::vector<Block> blocks;
    std::vector<State> a,b;
    std::map<std::pair<int,Mask>,std::uint64_t> outcomes;
    void score() {
        // Multiple tips in one block are siblings, each with its own incident
        // edge. Unobserved tips cost zero for either ancestral state.
        for(int i=0;i<n;i++) {
            if(one[i]>=64) throw std::overflow_error("observed gains");
            a[i]={one[i],Mask(1)<<one[i]};
            b[i]={zero[i],1};
        }
        for(int i=n-1;i>0;i--) {
            int p=parent[i];
            a[p]=merge(a[p],choose(a[i],b[i],true));
            b[p]=merge(b[p],choose(b[i],a[i],false));
        }
        outcomes[{a[0].cost,a[0].gains}]++;
    }
    void run(std::size_t index) {
        if(index==blocks.size()) { score(); return; }
        const auto &block=blocks[index];
        for(int i:block.places) {
            one[i]+=block.ones;zero[i]+=block.zeros;
            run(index+1);
            one[i]-=block.ones;zero[i]-=block.zeros;
        }
    }
};
int main() {
    int n,m;
    if(!(std::cin>>n>>m) || n<1 || m<0) return 1;
    Enumeration e;
    e.n=n;
    e.a.resize(n);e.b.resize(n);
    for(int i=0;i<n;i++) {
        int p,z,o;
        if(!(std::cin>>p>>z>>o)||z<0||o<0||(i==0?p!=-1:(p<0||p>=i))) return 2;
        e.parent.push_back(p);e.zero.push_back(z);e.one.push_back(o);
    }
    for(int b=0;b<m;b++) {
        Block x;
        int q;
        if(!(std::cin>>x.zeros>>x.ones>>q)||q<1||x.zeros<0||x.ones<0||x.zeros+x.ones==0) return 3;
        for(int j=0;j<q;j++) {
            int p;
            if(!(std::cin>>p)||p<0||p>=n) return 4;
            x.places.push_back(p);
        }
        e.blocks.push_back(x);
    }
    std::string extra;
    if(std::cin>>extra) return 5;
    e.run(0);
    for(const auto &[key,count]:e.outcomes)
        std::cout<<key.first<<" "<<key.second<<" "<<count<<"\n";
}
