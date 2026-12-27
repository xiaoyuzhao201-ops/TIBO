#pragma once
// Sparse evaluation for a binary reference and arbitrary unrooted gene trees.
#include "poly_tree.hpp"

struct SparseTree {
    const Unrooted &gene;
    vector<int> at, depth, size, offset, children;
    vector<vector<int>> up;

    explicit SparseTree(const Unrooted &input) :gene(input),at(input.prefix.size()),
        depth(input.nodes.size()),size(input.nodes.size()),offset(input.nodes.size()+1),
        children(input.nodes.size()) {
        auto &n=gene.nodes;
        up.emplace_back(n.size());
        for (int i=1;i<int(n.size());++i) {
            depth[i]=depth[n[i].parent]+1;
            up[0][i]=n[i].parent;
            if (n[i].rank) {
                at[n[i].rank]=i;
                size[i]=1;
            }
            offset[i+1]=offset[i]+n[i].degree;
            int next=offset[i+1];
            for (int j=n[i].first;j;j=n[j].next) children[--next]=j;
        }
        for (int i=int(n.size())-1;i>1;--i) size[n[i].parent]+=size[i];
        for (size_t len=2;len<=n.size();len*=2) {
            vector<int> layer(n.size()+1-len);
            auto &last=up.back();
            for (size_t i=0;i<layer.size();++i) layer[i]=min(last[i],last[i+len/2]);
            up.push_back(std::move(layer));
        }
    }
    int lca(int a,int b) const {
        int k=31-__builtin_clz(unsigned(b-a));
        return min(up[k][a+1],up[k][b+1-(1<<k)]);
    }
    // The first edge on the real path determines the direction's D count.
    int first_child(int parent,int descendant) const {
        auto first=children.begin()+offset[parent], last=children.begin()+offset[parent+1];
        if (last-first==2) return first[descendant>=first[1]];
        return *prev(upper_bound(first,last,descendant));
    }
};

