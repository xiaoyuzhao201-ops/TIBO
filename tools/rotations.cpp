// Reorient each tripartition before counting so its two explicit sides
// never contain label 1. The third is implicit, even if it is the small
// arm towards the bookkeeping root of the full dynamic program.
#include "vertex_scores.hpp"
#include <fstream>

struct Union {
    int leaf=0,a=-1,b=-1;
    vector<int> tips;
    bool active=false;
};
struct Query {
    int a=-1,b=-1;
    U value=0;
    bool known=false;
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        int bound,groups,ns;
        int one=1;
        bool dump=argc==2;
        require((dump || argc==1) && *reinterpret_cast<const unsigned char*>(&one)==1,"bad arguments or byte order");
        require(bool(cin>>bound>>groups>>ns) && bound>=4 && bound<=32768 && groups>0 && ns>0,
                "invalid rotation counts");
        vector<Union> nodes(groups);
        vector<Query> queries(ns);
        for (int i=0;i<groups;++i) {
            auto &v=nodes[i];
            require(bool(cin>>v.leaf>>v.a>>v.b),"missing subset");
            if (v.leaf) {
                require(v.leaf>=2 && v.leaf<=bound && v.a==-1 && v.b==-1,"bad leaf");
                v.tips.push_back(v.leaf);
            } else {
                require(v.a>=0 && v.b>=0 && v.a<i && v.b<i,"bad union");
                auto &x=nodes[v.a].tips, &y=nodes[v.b].tips;
                v.tips.resize(x.size()+y.size());
                merge(x.begin(),x.end(),y.begin(),y.end(),v.tips.begin());
                require(adjacent_find(v.tips.begin(),v.tips.end())==v.tips.end(),"overlapping subarms");
            }
        }
        auto disjoint=[](const vector<int>&a,const vector<int>&b){
            size_t i=0,j=0;
            while (i<a.size() && j<b.size()) {
                if (a[i]==b[j]) return false;
                if (a[i]<b[j]) ++i;
                else ++j;
            }
            return true;
        };
        for (auto &p:queries) {
            require(bool(cin>>p.a>>p.b>>p.known>>p.value) && p.a>=0 && p.a<groups && p.b>=0 && p.b<groups,
                    "missing rotation or invalid arm");
            require(!p.known || !dump,"cannot reconstruct cached per-tree weights");
            require(p.known || p.value==0,"bad initial score");
            require(disjoint(nodes[p.a].tips,nodes[p.b].tips),"overlapping partition arms");
            if (!p.known) nodes[p.a].active=nodes[p.b].active=true;
        }
        for (int i=groups-1;i>=0;--i) {
            auto &v=nodes[i];
            if (v.active && !v.leaf) nodes[v.a].active=nodes[v.b].active=true;
        }
        ofstream file;
        if (dump) {
            file.open(argv[1],ios::binary);
            require(file.good(),"cannot open weight matrix");
        }
        vector<U> parts(dump?ns:0);
        vector<int> tmp;
        vector<Frame> stack;
        string key,input;
        U total=0;
        int n=0;
        while (cin>>key) {
            require(bool(cin>>input),"missing tree");
            Gene g(input,bound);
            add(total,2*fours(g.total));
            Census census(g);
            for (auto &v:nodes) if (v.active) {
                v.tips.clear();
                if (v.leaf) {
                    if (int x=g.at[v.leaf];x) v.tips.push_back(x);
                } else {
                    auto &x=nodes[v.a].tips, &y=nodes[v.b].tips;
                    v.tips.resize(x.size()+y.size());
                    merge(x.begin(),x.end(),y.begin(),y.end(),v.tips.begin());
                }
            }
            for (int i=0;i<ns;++i) {
                auto &p=queries[i];
                if (p.known) continue;
                auto &a=nodes[p.a].tips, &b=nodes[p.b].tips;
                census.twice=0;
                if (!a.empty() && !b.empty() && int(a.size()+b.size())<g.total) {
                    for (int x:a) g.n[x].tip=1;
                    for (int x:b) g.n[x].tip=2;
                    tmp.resize(a.size()+b.size());
                    merge(a.begin(),a.end(),b.begin(),b.end(),tmp.begin());
                    census.count(tmp,1,{int(a.size()),int(b.size()),0},stack);
                    add(p.value,census.twice);
                }
                if (dump) parts[i]=census.twice;
            }
            if (dump) file.write(reinterpret_cast<char*>(parts.data()),streamsize(parts.size()*sizeof(U)));
            if (++n%25==0) cerr<<"gene "<<n<<'\n';
        }
        if (dump) {file.close(); require(file.good(),"weights not written");}
        require(n && cin.eof(),"empty or malformed panel");
        cout<<n<<'\t'<<total<<'\n';
        for (auto &p:queries) cout<<p.value<<'\n';
        require(cout.good(),"failed to write total weights");
    } catch (const exception &e) {
        cerr<<"rotations: "<<e.what()<<'\n';
        return 1;
    }
}
