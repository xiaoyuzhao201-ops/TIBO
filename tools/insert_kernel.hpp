#pragma once
// Independently insert each missing terminal, using only homologous gene
// tree observations on a shared backbone. Arbitrary gene polytomies are
// retained; no selected query is ever an anchor for any other query.
#include "poly_index.hpp"
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <set>
using I=int64_t;

struct Delta {
    I a=0,b=0;
    Delta &operator+=(const Delta &d) {a+=d.a; b+=d.b; return *this;}
    Delta &operator-=(const Delta &d) {a-=d.a; b-=d.b; return *this;}
};

// A reference vertex has three arms A,B,C, with C pointing towards
// the exterior. For each triple (a,b,c) the median in the gene tree
// has three distinct incident directions for those three colours.
// x shares d with its paired colour, or lies in a fourth direction.
static Delta shift(const Sides &d,const Sides &sum,const Pairs &same) {
    int a=sum.a-d.a,b=sum.b-d.b,c=sum.c-d.c;
    I ab=I(d.c)*(a*b-(same.ab-d.a*d.b));
    return {I(d.a)*(b*c-(same.bc-d.b*d.c))-ab,
            I(d.b)*(a*c-(same.ac-d.a*d.c))-ab};
}

struct Trial {
    const Reference &ref;
    const Unrooted &gene;
    SparseTree g;
    int anchor,max_known;
    vector<int> active,begin,end,seen,marked;
    vector<Sides> counts;
    vector<Delta> events;
    vector<I> cells;
    I total=0;

    Trial(const Reference &r,const Unrooted &t,int exterior,const vector<bool> *include=nullptr)
     :ref(r),gene(t),g(t),anchor(ref.n[1].size),max_known(anchor+exterior),
      begin(g.size.size()),end(g.size.size()),seen(g.size.size()),counts(g.size.size()) {
        // Counts exclude every query leaf, including the query under test.
        const auto &v=gene.nodes;
        for (int i=1;i<int(v.size());++i) {
            begin[i]=int(active.size());
            if (v[i].rank>max_known) {
                int j=v[i].rank-max_known-1;
                if (!include || include->at(j)) active.push_back(j);
                g.size[i]=0;
            } else g.size[i]=int(bool(v[i].rank));
            end[i]=int(active.size());
        }
        for (int i=int(v.size())-1;i>1;--i) {
            int p=v[i].parent;
            end[p]=max(end[p],end[i]);
            g.size[p]+=g.size[i];
        }
        I n=gene.prefix[anchor],other=gene.prefix[max_known]-n;
        total=n*(n-1)*(n-2)/6+n*(n-1)/2*other;
        require(g.size[1]==n+other,"anchor count");
        events.resize(active.size()+1);
        marked.reserve(v.size());
    }

    void notify(int k,Delta d) {
        events[begin[k]]+=d;
        events[end[k]]-=d;
    }
    void compute(int id,const vector<int> &tips,int stop,int a,int b) {
        Sides total_col{a,b,g.size[1]-a-b,0};
        if (!a || !b || !total_col.c) return;
        // Only visit the minimal subtree joining the A,B representatives.
        // A node outside has a single direction toward both A and B and
        // cannot be a median. Unary paths can have informative C arms.
        const auto &v=gene.nodes;
        int top=g.lca(tips.front(),tips.back());
        marked.clear();
        for (int x:tips) {
            size_t first=marked.size();
            for (int k=x;seen[k]!=id;k=v[k].parent) {
                seen[k]=id;
                marked.push_back(k);
                if (k==top) break;
            }
            reverse(marked.begin()+first,marked.end());
        }
        Delta base;
        for (int j=int(marked.size())-1;j>=0;--j) {
            int k=marked[j];
            if (v[k].rank) {
                counts[k]=v[k].rank<=stop ? Sides{1,0,0,0} : Sides{0,1,0,0};
                continue;
            }
            Sides s;
            Pairs p;
            int used=0;
            for (int child=v[k].first;child;child=v[child].next) {
                if (seen[child]!=id) counts[child]={0,0,g.size[child],0};
                s.add(counts[child]);
                p.add(counts[child]);
                used+=g.size[child]!=0;
            }
            counts[k]=s;
            Sides up=total_col.minus(s);
            used+=g.size[k]!=g.size[1];
            if (used<3) continue;
            p.add(up);
            if (begin[k] || end[k]!=int(active.size())) {
                Delta z=shift(up,total_col,p);
                base+=z;
                notify(k,{-z.a,-z.b});
            }
            for (int child=v[k].first;child;child=v[child].next)
                if (begin[child]!=end[child]) notify(child,shift(counts[child],total_col,p));
        }
        require(counts[top].a==a && counts[top].b==b,"missing arm");
        I *left=cells.data()+size_t(ref.n[id].child[0])*active.size();
        I *right=cells.data()+size_t(ref.n[id].child[1])*active.size();
        for (size_t j=0;j<active.size();++j) {
            base+=events[j];
            left[j]=base.a;
            right[j]=base.b;
            events[j]={};
        }
        events.back()={};
    }

    void run() {
        size_t w=active.size();
        if (!w || !total) return;
        cells.resize(size_t(ref.length+1)*w);
        vector<vector<int>> positions(ref.length+1);
        for (int i=ref.length;i>=1;--i) {
            const Node &p=ref.n[i];
            auto &t=positions[i];
            if (!p.degree) {
                if (g.at[p.tip]) t.push_back(g.at[p.tip]);
            } else {
                auto &x=positions[p.child[0]], &y=positions[p.child[1]];
                t.resize(x.size()+y.size());
                merge(x.begin(),x.end(),y.begin(),y.end(),t.begin());
                compute(i,t,ref.n[p.child[0]].tip,int(x.size()),int(y.size()));
                vector<int>().swap(x);
                vector<int>().swap(y);
            }
        }
        // The incoming edge of the ingroup is the zero for each column.
        for (int i=2;i<=ref.length;++i) {
            I *here=cells.data()+size_t(i)*w;
            const I *parent=cells.data()+size_t(ref.n[i].parent)*w;
            for (size_t j=0;j<w;++j) here[j]+=parent[j];
        }
    }
};

