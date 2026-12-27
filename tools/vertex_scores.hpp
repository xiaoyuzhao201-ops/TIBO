#pragma once
// Tripartition contribution to twice the shared unrooted quartet count.
#include "local_quartets.hpp"
#include <limits>

U pairs(int a) {return U(a)*(a-1)/2;}
U fours(int n) {return U(n)*(n-1)*(n-2)*(n-3)/24;}

U around(const Colour &x,const Colour &y,const Colour &z) {
    return pairs(x.a)*(y.b*z.c+y.c*z.b)
          +pairs(x.b)*(y.a*z.c+y.c*z.a)
          +pairs(x.c)*(y.a*z.b+y.b*z.a);
}

struct Census {
    const Gene &g;
    vector<U> path_pairs;
    U twice=0;
    explicit Census(const Gene &gt):g(gt),path_pairs(gt.n.size()) {
        // Every nonroot internal vertex is binary. Only differences
        // strictly below the upper endpoint of an actual arm are used.
        for (size_t i=2;i<g.n.size();i++) {
            int p=g.n[i].parent;
            path_pairs[i]=path_pairs[p]+pairs(g.n[p].size-g.n[i].size);
        }
    }

    void count(const vector<int> &leaves, int stop, Colour total, vector<Frame> &stack) {
        // At each reference vertex two descendant arms supply A and B,
        // and the complement supplies C. Count selections of type 2,1,1
        // whose pair is together on one gene arm, the two remaining tips
        // on the other two. A shared quartet contributes at precisely two
        // reference vertices and one gene vertex per reference vertex.
        auto vertex=[&](Frame &f) {
            const Node &p=g.n[f.v];
            if (!p.degree) return;
            auto *arm=f.part;
            for (int i=0;i<p.degree;i++)
                arm[i].c=g.n[p.child[i]].size-arm[i].sum();
            if (p.degree==2) {
                arm[2]=total-f.sum;
                arm[2].c=g.total-p.size-arm[2].sum();
            }
            twice+=around(arm[0],arm[1],arm[2])+around(arm[1],arm[2],arm[0])+around(arm[2],arm[0],arm[1]);
        };
        auto skipped=[&](int w,int u,Colour below) {
            if (w==u) return;
            // On a unary compressed path, each unused offshoot contains
            // only C. Its contribution is linear in count and choose(C,2).
            Colour up=total-below;
            U amount=g.n[w].size-g.n[u].size;
            U paired=path_pairs[u]-path_pairs[w];
            twice+=amount*(pairs(below.a)*up.b+pairs(below.b)*up.a+
                           pairs(up.a)*below.b+pairs(up.b)*below.a)
                   +paired*(up.a*below.b+up.b*below.a);
        };
        if (total.a && total.b && total.sum()<g.total)
            traverse(g,leaves,0,stop,int(g.at.size()),stack,vertex,skipped);
    }
};

void add(U &sum,U value) {
    require(numeric_limits<U>::max()-sum>=value,"panel score overflow");
    sum+=value;
}

