#pragma once
// Shared integer Newick parser and constant-time LCA on binary unrooted trees.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using U = uint64_t;
void require(bool ok, const char *reason) {
    if (!ok) throw invalid_argument(reason);
}

struct Node {
    int parent=0, depth=0, tip=0, size=0, degree=0;
    int child[3]={};
    void append(int i) {
        require(degree < 3, "excess children");
        child[degree++]=i;
    }
};

struct Gene {
    vector<Node> n;
    vector<int> at;
    vector<vector<int>> anc;
    int total=0;

    Gene(const string &s,int bound): at(bound+1) {
        n.reserve(2*bound);
        n.emplace_back();
        require(s.size()>1 && s[0]=='(' && s.back()==';',"bad gene tree envelope");
        bool expect=true;
        int p=0;
        for (size_t pos=0;pos<s.size()-1;) {
            char t=s[pos++];
            if (expect) {
                require(int(n.size())<2*bound && (p || n.size()==1),"too many gene vertices");
                int i=int(n.size());
                n.emplace_back();
                Node &v=n[i];
                n[p].append(i);
                v.parent=p;
                v.depth=n[p].depth+1;
                if (t=='(') {
                    p=i;
                    continue;
                }
                require(t>='1' && t<='9',"expected leaf or subtree");
                int id=t-'0';
                while (s[pos]>='0' && s[pos]<='9') {
                    id=id*10+(s[pos++]-'0');
                    require(id<=bound,"terminal out of bounds");
                }
                require(id<=bound && !at[id],"unrecognized or repeated terminal");
                at[id]=i;
                v.tip=id;
                v.size=1;
                ++n[p].size;
                expect=false;
            } else if (t==',') {
                require(p>0,"unmatched comma");
                expect=true;
            } else {
                require(t==')' && p && n[p].degree==(p==1 ? 3:2),
                        "expected unrooted binary gene tree");
                int q=n[p].parent;
                n[q].size+=n[p].size;
                p=q;
            }
        }
        require(!expect && p==0,"incomplete gene tree");
        total=n[1].size;
        // LCA(i,j), i<j, is the minimum preorder parent of (i,j].
        // Every parent lies below or at the LCA, with equality for the
        // first vertex in the LCA child subtree containing j.
        anc.emplace_back(n.size());
        for (size_t i=1;i<n.size();++i) anc[0][i]=n[i].parent;
        for (size_t length=2;length<=n.size();length*=2) {
            vector<int> layer(n.size()+1-length);
            const auto &prev=anc.back();
            for (size_t j=0;j<layer.size();++j) layer[j]=min(prev[j],prev[j+length/2]);
            anc.push_back(std::move(layer));
        }
    }

    int lca(int i,int j) const {
        int h=31-__builtin_clz(unsigned(j-i));
        return min(anc[h][i+1],anc[h][j+1-(1<<h)]);
    }
};

