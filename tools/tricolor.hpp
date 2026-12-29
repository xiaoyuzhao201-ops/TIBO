#pragma once
// Coloured triples on published numeric Newick trees. No rooting assumptions,
// binary refinements, support thresholds or inferred branch lengths.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace tricolor {

using Int = std::int64_t;
using I3 = std::array<Int,3>;
using I4 = std::array<Int,4>;

inline void check(bool ok, const char *what) {
    if (!ok) throw std::runtime_error(what);
}

inline int number(int low, int high) {
    int x;
    check(bool(std::cin >> x) && x >= low && x <= high,"number outside limits");
    return x;
}

inline Int product(const I3 &t) { return t[0]*t[1]*t[2]; }

// Information crossing one directed edge toward a prospective outgroup.
// For role i, resolved[i] counts triples in which the other two roles
// arrived through one branch strictly below the point where i joined.
struct Component {
    I3 n{}, resolved{};
    I4 votes() const {
        Int last=product(n)-resolved[0]-resolved[1]-resolved[2];
        check(last>=0 && *std::min_element(resolved.begin(),resolved.end())>=0,
              "invalid triple resolution");
        return {resolved[0],resolved[1],resolved[2],last};
    }
};

// At one vertex, components meet simultaneously. Merging branches in pairs
// would create resolution in a polytomy. Holding the diagonal pair products
// separately also permits deleting a whole neighbour in constant time.
struct Junction {
    I3 n{}, pairs{}, carry{};
    template<int sign=1> void include(const Component &s) {
        const Int total=product(s.n);
        for(int i=0;i<3;++i) {
            n[i]+=sign*s.n[i];
            pairs[i]+=sign*s.n[(i+1)%3]*s.n[(i+2)%3];
            carry[i]+=sign*(s.resolved[i]-total);
        }
    }
    Component close() const {
        Component c{n,{}};
        for(int i=0;i<3;++i) c.resolved[i]=carry[i]+n[i]*pairs[i];
        return c;
    }
};

// Preorder numbers allow bottom-up and top-down traversals without recursion.
struct RawTree {
    std::vector<int> parent, tip, first, next, leaf;
    void read(const std::string &s,int max_tip) {
        check(max_tip>0 && max_tip<=100000 && !s.empty(),"invalid tree bound");
        parent.clear(); tip.clear(); first.clear(); next.clear();
        leaf.assign(max_tip+1,-1);
        if(s==".") return;
        check(s.size()>=2 && s.back()==';',"invalid Newick terminator");
        int p=-1;
        bool expect=true;
        for(std::size_t i=0;i+1<s.size();) {
            char c=s[i++];
            if(expect) {
                check(p>=0 || parent.empty(),"multiple roots");
                int k=int(parent.size());
                check(k<2*max_tip,"too many vertices");
                parent.push_back(p);
                first.push_back(-1);
                next.push_back(p<0?-1:first[p]);
                if(p>=0) first[p]=k;
                tip.push_back(0);
                if(c=='(') {p=k;continue;}
                check(c>='1' && c<='9',"invalid leaf");
                int id=c-'0';
                while(i+1<s.size() && s[i]>='0' && s[i]<='9') {
                    id=id*10+s[i++]-'0';
                    check(id<=max_tip,"unknown terminal");
                }
                check(id<=max_tip && leaf[id]<0,"terminal out of range or repeated");
                leaf[id]=k;
                tip[k]=id;
                expect=false;
            } else if(c==',') {
                check(p>=0,"top-level comma");
                expect=true;
            } else {
                check(c==')' && p>=0 && first[p]>=0 && next[first[p]]>=0,
                      "invalid vertex or unary node");
                p=parent[p];
            }
        }
        check(!expect && p==-1 && !parent.empty(),"incomplete tree");
    }
    template<class F> void adjacent(int k,F use) const {
        if(parent[k]>=0) use(parent[k]);
        for(int j=first[k];j>=0;j=next[j]) use(j);
    }
};

} // namespace tricolor
