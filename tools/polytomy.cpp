// Exact four-colour counts, including unresolved quartets. See 72-polytomy.md.
#include "local_quartets.hpp"
#include <set>
#include <cstring>

#include "poly_tree.hpp"

vector<Result> compute(const Reference &ref,const Unrooted &gene) {
    vector<Result> answer(ref.edges);
    vector<Sides> below(gene.nodes.size());
    for (int k=2;k<=ref.length;++k) {
        if (ref.row[k]<0) continue;
        const Node &v=ref.n[k], &p=ref.n[v.parent];
        const Node &left=ref.n[v.child[0]], &right=ref.n[v.child[1]];
        const Node &sib=ref.n[p.child[p.child[0]==k ? 1 : 0]];
        Result &r=answer[ref.row[k]];
        r.a=gene.observed(left); r.b=gene.observed(right);
        r.c=gene.observed(sib); r.d=gene.prefix.back()-gene.observed(p);
        if (!(r.a && r.b && r.c && r.d)) continue;
        const Sides total{r.a,r.b,r.c,r.d};
        // Reuse the same scratch array for every branch. No counts from a
        // previous branch survive: children are overwritten before parents.
        for (int i=int(gene.nodes.size())-1;i>=1;--i) {
            const Vertex &node=gene.nodes[i];
            Sides &sum=below[i];
            if (node.rank) {
                int x=node.rank;
                if (x<=p.tip-p.size || x>p.tip) sum={0,0,0,1};
                else if (x<=v.tip-v.size || x>v.tip) sum={0,0,1,0};
                else if (x<=left.tip) sum={1,0,0,0};
                else sum={0,1,0,0};
                continue;
            }
            sum={};
            Pairs same;
            for (int j=node.first;j;j=gene.nodes[j].next) {
                sum.add(below[j]);
                same.add(below[j]);
            }
            // If fewer than two colours occur below, at most two directions
            // can contribute distinct colours of the A,B,C triple.
            if ((sum.a!=0)+(sum.b!=0)+(sum.c!=0)<2) continue;
            Sides up=total.minus(sum);
            same.add(up);
            same.count(up,total,r);
            for (int j=node.first;j;j=gene.nodes[j].next)
                same.count(below[j],total,r);
        }
        U all=U(r.a)*r.b*r.c*r.d;
        require(r.ab+r.ac+r.bc<=all,"quartet overflow");
        r.unresolved=all-r.ab-r.ac-r.bc;
    }
    return answer;
}

#include "poly_sparse.hpp"

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        int one=1;
        require(*reinterpret_cast<const unsigned char*>(&one)==1,"need little endian");
        bool dense=argc==2 && string(argv[1])=="--dense";
        bool cross=argc==2 && string(argv[1])=="--compare";
        require(argc==1 || dense || cross,"bad option");
        Reference ref(true);
        set<string> seen;
        string id, tree;
        while (cin>>id) {
            require(id[0]!='0' && id.find_first_not_of("0123456789")==string::npos &&
                    seen.insert(id).second,"invalid or duplicate positive locus ID");
            require(bool(cin>>tree),"missing gene tree");
            Unrooted input(ref,tree);
            auto result=dense ? compute(ref,input) : sparse(ref,input);
            if (cross) {
                auto slow=compute(ref,input);
                require(result.size()==slow.size() &&
                        memcmp(result.data(),slow.data(),result.size()*sizeof(Result))==0,
                        "dense and sparse quartet counts disagree");
            }
            cout.write(reinterpret_cast<const char*>(result.data()),result.size()*sizeof(Result));
            require(bool(cout),"output failed");
        }
        require(cin.eof() && !seen.empty(),"expected gene trees");
        cout.flush();
        require(bool(cout),"flush failed");
    } catch (const exception &error) {
        cerr<<"polytomy: "<<error.what()<<'\n';
        return 1;
    }
}
