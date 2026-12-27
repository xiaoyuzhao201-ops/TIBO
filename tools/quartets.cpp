// Exact local four-colour quartet counts on binary unrooted gene trees.
// Input: bounds, preorder (parent, tip) of a binary reference including
// terminals 1..n, then whitespace-separated pairs of locus and Newick.
// Gene-only terminals n+1..bound belong to the outside for every edge.
// Output: one 32-byte little-endian record per locus per internal nonroot
// reference vertex in preorder (4 side sizes, 3 quartet counts).
#include "local_quartets.hpp"

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        int one=1;
        require(*reinterpret_cast<const unsigned char*>(&one)==1,"need little endian");
        Reference ref;
        int count=0;
        string id,tree;
        while (cin>>id) {
            require(bool(cin>>tree),"missing tree");
            Gene gene(tree,ref.bound);
            auto result=calculate(ref,gene,[](auto&,auto&,auto&,auto&) {});
            cout.write(reinterpret_cast<const char*>(result.data()),result.size()*sizeof(Record));
            require(bool(cout),"output failed");
            ++count;
        }
        require(cin.eof() && count,"expected at least one gene tree");
    } catch (const exception &e) {
        cerr<<"quartets: "<<e.what()<<'\n';
        return 1;
    }
}
