// Score every quartet in common between an unrooted binary reference tree
// and a panel of unrooted binary gene trees on arbitrary subsets. Also
// report integer alternative scores along every reference edge for NNI.
// Reference is rooted next to the one terminal omitted from its preorder.
// Reusing the original numerical leaf IDs requires no tip name information.
#include "vertex_scores.hpp"

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        string mode=argc==2 ? argv[1] : "both";
        require(argc<=2 && (mode=="both" || mode=="global" || mode=="nni" || mode=="cells"),"bad mode");
        bool global=mode=="both" || mode=="global";
        bool local=mode!="global";
        bool dump=mode=="cells";
        Reference ref(true);
        require(ref.bound*2-3==ref.length,"expected exactly one terminal outside reference");
        struct Totals {U ab=0,ac=0,bc=0,count=0;};
        vector<Totals> table(ref.edges);
        int count=0;
        U matched=0,all=0;
        string id,tree;
        while (cin>>id) {
            require(bool(cin>>tree),"missing gene tree");
            Gene g(tree,ref.bound);
            for (size_t i=1;i<g.n.size();++i)
                if (int &x=g.n[i].tip; x) x=ref.rank[x];
            vector<int> old=g.at;
            for (int x=1;x<=ref.bound;++x) g.at[ref.rank[x]]=old[x];
            Census census(g);
            auto visit=[&](const Node &v,const vector<int> &leaves,const vector<int> &sizes,vector<Frame> &stack) {
                if (global)
                    census.count(leaves,ref.n[v.child[0]].tip,{sizes[v.child[0]],sizes[v.child[1]],0},stack);
            };
            auto result=calculate(ref,g,visit,local);
            if (dump) {
                cout.write(reinterpret_cast<const char*>(result.data()),result.size()*sizeof(Record));
                require(bool(cout),"short write");
                ++count;
                continue;
            }
            if (global) {
                require(census.twice%2==0 && census.twice/2<=fours(g.total),"invalid agreement");
                add(matched,census.twice/2);
                add(all,fours(g.total));
                cout<<id<<'\t'<<census.twice/2<<'\t'<<fours(g.total)<<'\n';
            }
            if (local) for (int i=0;i<ref.edges;++i) {
                auto v=result[i];
                add(table[i].ab,v.ab);
                add(table[i].ac,v.ac);
                add(table[i].bc,v.bc);
                table[i].count+=(v.ab+v.ac+v.bc)>0;
            }
            ++count;
        }
        require(cin.eof() && count,"expected at least one gene tree");
        if (!dump) {
            cout<<"TOTAL\t"<<count<<'\t'<<matched<<'\t'<<all<<'\n';
            if (local) for (auto u:table)
                cout<<u.ab<<'\t'<<u.ac<<'\t'<<u.bc<<'\t'<<u.count<<'\n';
        }
    } catch (const exception &e) {
        cerr<<"agreement: "<<e.what()<<endl;
        return 1;
    }
}
