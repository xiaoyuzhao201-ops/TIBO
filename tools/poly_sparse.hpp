#pragma once
#include "poly_index.hpp"

struct Partial {
    int node;
    size_t base;
    Sides sum;
    Pairs same;
};

struct SparseCounter {
    const SparseTree &tree;
    vector<Partial> stack;
    vector<Sides> directions;

    explicit SparseCounter(const SparseTree &t):tree(t) {}
    void evaluate(const vector<int> &tips,int from,int mid,int to,Result &r) {
        const Sides total{r.a,r.b,r.c,r.d};
        stack.clear();
        directions.clear();
        auto remove=[&]() {
            Partial item=stack.back();
            stack.pop_back();
            auto &s=item.sum;
            s.d=tree.size[item.node]-s.a-s.b-s.c;
            if (directions.size()!=item.base) {
                // Pure-D directions give zero in every resolved term. Their
                // quartets are still counted in the residual for unresolved.
                Sides above=total.minus(s);
                item.same.add(above);
                item.same.count(above,total,r);
                for (size_t j=item.base;j<directions.size();++j)
                    item.same.count(directions[j],total,r);
                directions.resize(item.base);
            }
            return item;
        };
        auto attach=[&](Partial item) {
            Partial &parent=stack.back();
            int first=tree.first_child(parent.node,item.node);
            item.sum.d+=tree.size[first]-tree.size[item.node];
            parent.sum.add(item.sum);
            parent.same.add(item.sum);
            directions.push_back(item.sum);
        };
        int last=0;
        for (int v:tips) {
            if (last) {
                int ancestor=tree.lca(last,v);
                while (stack.size()>=2 && tree.depth[stack[stack.size()-2].node]>=tree.depth[ancestor])
                    attach(remove());
                if (stack.back().node!=ancestor) {
                    auto prior=remove();
                    stack.push_back({ancestor,directions.size(),{},{}});
                    attach(prior);
                }
            }
            int rank=tree.gene.nodes[v].rank;
            Sides s=(rank<from || rank>to) ? Sides{0,0,1,0} :
                    (rank<=mid ? Sides{1,0,0,0}:Sides{0,1,0,0});
            stack.push_back({v,directions.size(),s,{}});
            last=v;
        }
        while (stack.size()>1) attach(remove());
        Sides sum=remove().sum;
        require(sum.a==r.a && sum.b==r.b && sum.c==r.c && directions.empty(),"inconsistent virtual tree");
        U all=U(r.a)*r.b*r.c*r.d;
        require(r.ab+r.ac+r.bc<=all,"invalid resolved total");
        r.unresolved=all-r.ab-r.ac-r.bc;
    }
};

vector<Result> sparse(const Reference &ref,const Unrooted &gene) {
    SparseTree tree(gene);
    SparseCounter count(tree);
    vector<vector<int>> leaves(ref.length+1);
    vector<Result> out(ref.edges);
    for (int i=ref.length;i>0;--i) {
        const Node &p=ref.n[i];
        auto &present=leaves[i];
        if (!p.degree) {
            if (int x=tree.at[p.tip];x) present.push_back(x);
            continue;
        }
        auto &a=leaves[p.child[0]], &b=leaves[p.child[1]];
        present.resize(a.size()+b.size());
        merge(a.begin(),a.end(),b.begin(),b.end(),present.begin());
        vector<int>().swap(a);
        vector<int>().swap(b);
        for (int j=0;j<2;++j) {
            int k=p.child[j];
            const Node &v=ref.n[k];
            if (!v.degree) continue;
            auto &r=out[ref.row[k]];
            auto &left=ref.n[v.child[0]];
            r.a=gene.observed(left);
            r.b=gene.observed(ref.n[v.child[1]]);
            r.c=gene.observed(ref.n[p.child[1-j]]);
            r.d=tree.size[1]-present.size();
            if (r.a && r.b && r.c && r.d)
                count.evaluate(present,left.tip-left.size+1,left.tip,v.tip,r);
        }
    }
    return out;
}
