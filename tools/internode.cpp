// Pairwise internode distances on published gene topologies only. Upper
// bits hold a sum, low nine bits the number of informative gene trees.
// Entry x*(x-1)/2+y represents zero-based ordinals x>y. The diagonal is
// unused. The edge count minus one is the number of internal vertices.
#include "gene_tree.hpp"

struct Tip {
    int index,depth,separator;
};

void contribute(const Gene &g,vector<uint32_t> &matrix) {
    vector<Tip> tips;
    vector<int> pos(g.at.size(),-1);
    int prev=0;
    for (int i=1;i<int(g.n.size());++i) {
        const auto &v=g.n[i];
        if (v.tip) {
            pos[v.tip-1]=int(tips.size());
            tips.push_back({v.tip-1,v.depth,prev ? g.n[g.lca(prev,i)].depth:0});
            prev=i;
        }
    }
    const int count=int(tips.size());
    for (int x=1;x<int(pos.size());++x) {
        const int i=pos[x];
        if (i==-1) continue;
        auto *row=&matrix[size_t(x)*(x-1)/2];
        const int d=tips[i].depth-1;
        // LCA depth is the interval minimum of consecutive-leaf LCA depths.
        int top=tips[i].depth;
        for (int j=i+1;j<count;++j) {
            auto t=tips[j];
            top=min(top,t.separator);
            if (t.index<x)
                row[t.index]+=uint32_t(d+t.depth-2*top)*512+1;
        }
        top=tips[i].depth;
        for (int j=i-1;j>=0;--j) {
            auto t=tips[j];
            top=min(top,tips[j+1].separator);
            if (t.index<x)
                row[t.index]+=uint32_t(d+t.depth-2*top)*512+1;
        }
    }
}

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        require(argc==2,"need terminal count");
        const int bound=stoi(argv[1]);
        int one=1;
        require(*reinterpret_cast<const unsigned char*>(&one)==1,"need little endian");
        require(bound>=3 && bound<=32768,"invalid size");
        vector<uint32_t> raw(size_t(bound)*(bound-1)/2);
        int n=0;
        string tree;
        size_t observations=0;
        while (cin>>tree) {
            require(++n<512 && U(bound)*n<(1<<23),"too many loci for 32-bit cells");
            Gene g(tree,bound);
            contribute(g,raw);
            observations+=size_t(g.total)*(g.total-1)/2;
            if (n%10==0) cerr<<"counted "<<n<<endl;
        }
        require(n>0 && cin.eof(),"gene read failure");
        size_t total=0,missing=0;
        for (auto v:raw) {
            total+=v&511;
            missing+=!v;
            require((v>>9)>=(v&511) && (v&511)<=unsigned(n),"invalid distances");
        }
        require(total==observations,"co-occurrence error");
        cout.write(reinterpret_cast<char*>(raw.data()),raw.size()*4);
        require(bool(cout),"write failure");
        cerr<<"trees "<<n<<" observations "<<observations<<" missing "<<missing<<endl;
    } catch (const exception &e) {
        cerr<<"internode: "<<e.what()<<endl;
        return 1;
    }
}
