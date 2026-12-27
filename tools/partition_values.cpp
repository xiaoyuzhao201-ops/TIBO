// Score a DAG of candidate partitions in topological order. Each record
// describes a leaf or the disjoint union of two earlier records. Alternate
// partitions of a cluster must merge to the same leaf set. No name input.
#include "vertex_scores.hpp"
#include <fstream>

struct Pair {
    int a,b;
    U value=0;
    bool known=false;
};
struct Cluster {
    vector<Pair> splits;
    vector<int> leaves;
    int tip=0;
    bool needed=false;
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        bool reuse=argc==2 && string(argv[1])=="reuse";
        bool dump=argc==3 && string(argv[1])=="per-gene";
        require(argc==1 || reuse || dump,"bad partition option");
        ofstream file;
        vector<U> parts;
        if (dump) {
            int test=1;
            require(*reinterpret_cast<const unsigned char*>(&test)==1,"need little-endian output");
            file.open(argv[2],ios::binary);
            require(file.good(),"cannot create per-gene table");
        }
        int bound,n;
        require(bool(cin>>bound>>n) && bound>=4 && bound<=32768 &&
                n>=bound-1 && n<=2000000,"expected dimensions");
        vector<Cluster> nodes(n);
        vector<int> tips(bound+1);
        for (int i=0;i<n;++i) {
            Cluster &v=nodes[i];
            int t,k;
            require(bool(cin>>t>>k) && t>=0 && t<=bound && k>=0 && k<=n &&
                    ((t>0) != (k>0)),"bad cluster");
            if (t) {
                require(!tips[t],"duplicate terminal");
                tips[t]=1;
                v.tip=t;
                v.leaves={t};
            }
            for (int j=0;j<k;++j) {
                int a,b;
                require(bool(cin>>a>>b) && a>=0 && b>=0 && a!=b && a<i && b<i,"bad partition");
                Pair partition{a,b};
                if (reuse) {
                    string field;
                    require(bool(cin>>field),"missing cache field");
                    if (field!="*") {
                        require(!field.empty() && field.find_first_not_of("0123456789")==string::npos,"bad cached score");
                        partition.known=true;
                        partition.value=stoull(field);
                    }
                }
                v.needed|=!partition.known;
                v.splits.push_back(partition);
            }
        }
        require(count(tips.begin(),tips.end(),1)==bound-1,"expected one terminal outside");
        // Check partition identities once on the complete leaf set.
        vector<int> alt;
        for (auto &v:nodes) if (!v.tip) {
            for (auto split:v.splits) {
                auto &a=nodes[split.a].leaves, &b=nodes[split.b].leaves;
                alt.resize(a.size()+b.size());
                merge(a.begin(),a.end(),b.begin(),b.end(),alt.begin());
                require(adjacent_find(alt.begin(),alt.end())==alt.end(),"overlapping arms");
                if (v.leaves.empty()) v.leaves=alt;
                else require(v.leaves==alt,"different cluster");
            }
        }
        require(int(nodes.back().leaves.size())==bound-1,"missing root");
        // Only form the subtrees needed by an uncached partition.
        for (int i=n-1;i>=0;--i) if (nodes[i].needed) {
            bool first=true;
            for (auto &p:nodes[i].splits) {
                if (first || !p.known) nodes[p.a].needed=nodes[p.b].needed=true;
                first=false;
            }
        }
        vector<Frame> stack;
        int ng=0;
        U total=0;
        string id,tree;
        while (cin>>id) {
            require(bool(cin>>tree),"missing gene tree");
            Gene g(tree,bound);
            add(total,fours(g.total)*2);
            Census census(g);
            parts.clear();
            for (auto &v:nodes) {
                if (!v.needed) continue;
                v.leaves.clear();
                if (v.tip) {
                    if (int p=g.at[v.tip];p) v.leaves.push_back(p);
                    continue;
                }
                for (auto &split:v.splits) {
                    auto &a=nodes[split.a].leaves, &b=nodes[split.b].leaves;
                    if (&split==&v.splits.front()) {
                        v.leaves.resize(a.size()+b.size());
                        merge(a.begin(),a.end(),b.begin(),b.end(),v.leaves.begin());
                    }
                    if (dump) parts.push_back(0);
                    if (split.known || a.empty() || b.empty() || int(v.leaves.size())==g.total) continue;
                    for (int x:a) g.n[x].tip=1;
                    for (int x:b) g.n[x].tip=2;
                    census.twice=0;
                    census.count(v.leaves,1,{int(a.size()),int(b.size()),0},stack);
                    add(split.value,census.twice);
                    if (dump) parts.back()=census.twice;
                }
            }
            if (dump) {
                file.write(reinterpret_cast<const char*>(parts.data()),sizeof(U)*parts.size());
                require(file.good(),"short write");
            }
            ++ng;
        }
        require(cin.eof() && ng,"no genes");
        if (dump) {file.close(); require(!file.fail(),"failed per-gene write");}
        cout<<ng<<" "<<total<<'\n';
        for (auto &v:nodes)
            for (auto &s:v.splits) cout<<s.value<<'\n';
    } catch (const exception &e) {
        cerr<<"partitions: "<<e.what()<<endl;
        return 1;
    }
}
