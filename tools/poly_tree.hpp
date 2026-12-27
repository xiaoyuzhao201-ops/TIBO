#pragma once
#include "local_quartets.hpp"

struct Result {
    uint16_t a,b,c,d;
    U ab,ac,bc,unresolved;
};
static_assert(sizeof(Result)==40);

struct Sides {
    int a=0,b=0,c=0,d=0;
    void add(const Sides &v) {
        a+=v.a; b+=v.b; c+=v.c; d+=v.d;
    }
    Sides minus(const Sides &v) const {
        return {a-v.a,b-v.b,c-v.c,d-v.d};
    }
};

struct Vertex {
    int parent=0, first=0, next=0, degree=0, rank=0;
};

// Vertex indices are preorder. Store children as linked siblings, not a
// fixed-size binary array. No stack recursion or per-reference-edge allocation.
struct Unrooted {
    vector<Vertex> nodes;
    vector<int> prefix;
    explicit Unrooted(const Reference &ref,const string &s):Unrooted(ref.rank,s) {}
    Unrooted(const vector<int> &order,const string &s):prefix(order.size()) {
        int bound=int(order.size())-1;
        require(3<=bound && bound<=32768,"bad gene tree size");
        require(s.size()>1 && s.front()=='(' && s.back()==';',"expected numeric Newick");
        nodes.reserve(2*bound);
        nodes.emplace_back();
        int p=0;
        bool need=true;
        for (size_t pos=0;pos<s.size()-1;) {
            char c=s[pos++];
            if (need) {
                require(nodes.size()<size_t(2*bound) && (p || nodes.size()==1),"too many vertices");
                int v=int(nodes.size());
                nodes.push_back({p,0,nodes[p].first,0,0});
                nodes[p].first=v;
                ++nodes[p].degree;
                if (c=='(') {
                    p=v;
                    continue;
                }
                require(c>='1' && c<='9',"expected tip or subtree");
                int label=c-'0';
                while (s[pos]>='0' && s[pos]<='9') {
                    label=10*label+(s[pos++]-'0');
                    require(label<=bound,"tip outside universe");
                }
                require(label<=bound && order[label] && !prefix[order[label]],"invalid or duplicate tip");
                nodes[v].rank=order[label];
                prefix[nodes[v].rank]=1;
                need=false;
            } else if (c==',') {
                require(p>0,"comma outside tree");
                need=true;
            } else {
                require(c==')' && p && nodes[p].degree>=(p==1 ? 3 : 2),
                        "expected unrooted tree without degree-two vertices");
                p=nodes[p].parent;
            }
        }
        require(!need && p==0,"unfinished gene tree");
        for (int i=1;i<=bound;++i) prefix[i]+=prefix[i-1];
    }
    int observed(const Node &v) const {
        return prefix[v.tip]-prefix[v.tip-v.size];
    }
};

// Same-direction pair counts at a candidate median. The component not
// below this vertex is always included (empty for the Newick root).
struct Pairs {
    int ab=0,ac=0,bc=0;
    void add(const Sides &s) {
        ab+=s.a*s.b; ac+=s.a*s.c; bc+=s.b*s.c;
    }
    void count(const Sides &s,const Sides &total,Result &r) const {
        if (!s.d) return;
        int a=total.a-s.a, b=total.b-s.b, c=total.c-s.c;
        if (s.c) r.ab+=U(s.d)*s.c*(a*b-(ab-s.a*s.b));
        if (s.b) r.ac+=U(s.d)*s.b*(a*c-(ac-s.a*s.c));
        if (s.a) r.bc+=U(s.d)*s.a*(b*c-(bc-s.b*s.c));
    }
};

