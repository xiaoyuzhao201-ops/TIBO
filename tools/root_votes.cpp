// For each outgroup and gene separately score every root edge of one
// fixed ingroup topology using only quartets with exactly one outgroup.
// The two children of the bookkeeping root correspond to the same edge.
#include "insert_kernel.hpp"
int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        require(argc==2,"usage: root_votes <temporary scores>");
        Reference ref(true,5);
        int n=ref.n[1].size,q=ref.bound-n;
        require(n>=3 && q>0 && q<=32,"invalid ranks");
        for (int x=1;x<=n;++x) require(ref.rank[x]<=n,"incorrect ingroup labels");
        require(n<=30000,"integer bounds");
        ofstream out(argv[1],ios::binary);
        require(bool(out),"missing output");
        string locus,tree;
        vector<I> row(ref.length+1);
        int i=0;
        while (cin>>locus) {
            ++i;
            require(bool(cin>>tree),"missing tree");
            Unrooted gene(ref,tree);
            Trial test(ref,gene,0);
            test.run();
            if (!test.total || test.active.empty()) continue;
            for (size_t x=0;x<test.active.size();++x) {
                int id=n+1+test.active[x];
                I high=0,low=0;
                for (int j=1;j<=ref.length;++j) {
                    I score=test.cells[j*test.active.size()+x];
                    high=max(high,score);
                    low=min(low,score);
                    row[j]=score;
                    if (j==1 || ref.n[j].parent==1) require(!score,"root duplication error");
                }
                require(high-low<=test.total,"root interval exceeds number of quartets");
                out.write(reinterpret_cast<char*>(row.data()),streamsize(row.size()*sizeof(I)));
                cout<<locus<<'\t'<<id<<'\t'<<test.total<<'\t'<<high<<'\t'<<low<<'\n';
            }
        }
        out.close();
        require(i>0 && out.good() && cout.good(),"output failed");
    } catch (const exception &e) {
        cerr<<"root_votes: "<<e.what()<<'\n';
        return 1;
    }
}
