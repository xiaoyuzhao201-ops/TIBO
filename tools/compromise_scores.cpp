// Full-locus score vectors relative to the root stem for requested columns.
// The remaining supplemental terminals are still excluded from anchor counts.
#include "insert_kernel.hpp"
int main(int argc,char **argv){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        require(argc==2,"need the query list");
        Reference ref(false,3);
        int ext=0,n=ref.n[1].size;
        require(bool(cin>>ext) && ext>=0 && n+ext<ref.bound && ref.length==2*n-1,"registry size");
        int q=ref.bound-ext-n;
        vector<bool> wanted(q,false);
        vector<int> keys;
        ifstream file(argv[1]);
        int key;
        while(file>>key){
            require(key>=1 && key<=q && !wanted[key-1],"invalid or duplicate query");
            keys.push_back(key-1);
            wanted[key-1]=true;
        }
        require(file.eof() && !keys.empty() && keys.size()*size_t(ref.length)<50000000,"bad column set");
        vector<vector<I>> totals(q);
        for(int j:keys) totals[j].resize(ref.length+1);
        vector<I> trials(q);
        set<string> seen;
        string locus,tree;
        while(cin>>locus){
            require(bool(cin>>tree) && seen.size()<10000 && seen.insert(locus).second,"locus register");
            Unrooted g(ref,tree);
            Trial t(ref,g,ext,&wanted);
            t.run();
            if(!t.total) continue;
            size_t w=t.active.size();
            for(int j:t.active){
                require(t.total<=numeric_limits<I>::max()-trials[j],"possible score overflow");
                trials[j]+=t.total;
            }
            for(int e=1;e<=ref.length;++e){
                for(size_t c=0;c<w;++c){
                    I v=t.cells[w*e+c];
                    require(v>=-t.total && v<=t.total,"incorrect locus contrast");
                    totals[t.active[c]][e]+=v;
                }
            }
        }
        require(cin.eof() && !seen.empty(),"no gene trees");
        for(int j:keys){
            require(totals[j][1]==0,"root of relative score");
            cout<<j+1<<'\t'<<trials[j];
            for(int e=1;e<=ref.length;++e) cout<<'\t'<<totals[j][e];
            cout<<'\n';
        }
        cout.flush();
        require(cout.good(),"vector write failed");
    }catch(const exception &e){
        cerr<<"compromise scores: "<<e.what()<<'\n';
        return 1;
    }
}
