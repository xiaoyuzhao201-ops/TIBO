// Exact global agreement of an unrooted binary tree with a multifurcating
// tree on a subset of its tips. Each quartet appears exactly once in the
// result. There are no tip names or taxonomy inputs.
#include "poly_index.hpp"
#include "vertex_scores.hpp"

struct Group {
    int node;
    size_t begin;
    Sides sum;
    Pairs same;
    U used=0;
};

struct Global {
    const SparseTree &g;
    vector<U> paired,side;
    vector<Group> stack;
    vector<Sides> active;
    U twice=0,stars=0;

    explicit Global(const SparseTree &tree):g(tree),paired(tree.size.size()),side(tree.size.size()) {
        auto &v=g.gene.nodes;
        for (int i=1;i<int(v.size());++i) {
            // Count quartets occupying four distinct directions at this node.
            // An unresolved quartet has exactly one such node.
            U e1=g.size[1]-g.size[i], e2=0,e3=0;
            for (int j=v[i].first;j;j=v[j].next) {
                U k=g.size[j];
                stars+=e3*k;
                e3+=e2*k;
                e2+=e1*k;
                e1+=k;
                side[i]+=pairs(int(k));
            }
            if (i>1) {
                int p=v[i].parent;
                paired[i]=paired[p]+side[p]-pairs(g.size[i]);
            }
        }
    }

    static U arm(const Sides &s,const Sides &all,const Pairs &same) {
        int a=all.a-s.a,b=all.b-s.b,c=all.c-s.c;
        return pairs(s.a)*(b*c-(same.bc-s.b*s.c))
              +pairs(s.b)*(a*c-(same.ac-s.a*s.c))
              +pairs(s.c)*(a*b-(same.ab-s.a*s.b));
    }

    void count(const vector<int> &leaves,int stop,int a,int b) {
        int c=g.size[1]-a-b;
        if (!a || !b || !c) return;
        Sides total{a,b,c,0};
        stack.clear();
        active.clear();
        auto remove=[&]() {
            Group item=stack.back();
            stack.pop_back();
            Sides &sum=item.sum;
            sum.c=g.size[item.node]-sum.a-sum.b;
            if (item.begin!=active.size()) {
                Sides above=total.minus(sum);
                auto &same=item.same;
                same.add(above);
                twice+=arm(above,total,same);
                for (size_t j=item.begin;j<active.size();++j)
                    twice+=arm(active[j],total,same);
                // Unlisted child directions contain C only.
                twice+=(side[item.node]-item.used)*(a*b-same.ab);
                active.resize(item.begin);
            }
            return item;
        };
        auto attach=[&](Group child) {
            Group &p=stack.back();
            int first=g.first_child(p.node,child.node);
            Sides &s=child.sum;
            if (first!=child.node) {
                // Suppressed vertices on this path have two active directions.
                // Their other directions may provide one C or a pair in one arm.
                int x=a-s.a,y=b-s.b;
                U one=g.size[first]-g.size[child.node];
                U two=paired[child.node]-paired[first];
                twice+=one*(pairs(s.a)*y+pairs(s.b)*x+pairs(x)*s.b+pairs(y)*s.a)
                       +two*(s.a*y+s.b*x);
                s.c+=int(one);
            }
            p.sum.add(s);
            p.same.add(s);
            p.used+=pairs(g.size[first]);
            active.push_back(s);
        };
        int prev=0;
        for (int v:leaves) {
            if (prev) {
                int z=g.lca(prev,v);
                while (stack.size()>=2 && g.depth[stack[stack.size()-2].node]>=g.depth[z])
                    attach(remove());
                if (stack.back().node!=z) {
                    Group lower=remove();
                    stack.push_back({z,active.size(),{},{}});
                    attach(lower);
                }
            }
            const int rank=g.gene.nodes[v].rank;
            Sides s=rank<=stop ? Sides{1,0,0,0} : Sides{0,1,0,0};
            stack.push_back({v,active.size(),s,{}});
            prev=v;
        }
        while (stack.size()>1) attach(remove());
        Sides sum=remove().sum;
        require(sum.a==a && sum.b==b && active.empty(),"tripartition changed");
    }

    void compare(const Gene &ref,const vector<int> &rank) {
        vector<vector<int>> leaves(ref.n.size());
        vector<int> right(ref.n.size());
        for (int i=int(ref.n.size())-1;i>=1;--i) {
            const auto &v=ref.n[i];
            auto &t=leaves[i];
            if (v.tip) {
                right[i]=rank[v.tip];
                if (int j=g.at[right[i]];j) t.push_back(j);
            } else {
                // The root's third child is its C arm. At every other node
                // the parent direction serves as C.
                auto &a=leaves[v.child[0]], &b=leaves[v.child[1]];
                t.resize(a.size()+b.size());
                merge(a.begin(),a.end(),b.begin(),b.end(),t.begin());
                count(t,right[v.child[0]],int(a.size()),int(b.size()));
                right[i]=right[v.child[1]];
                vector<int>().swap(a);
                vector<int>().swap(b);
            }
        }
    }
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        bool terminals=argc==2 && string(argv[1])=="--terminals";
        require(argc==1 || terminals,"invalid option");
        int bound;
        require(bool(cin>>bound) && bound>=4 && bound<=32768,"invalid bound");
        string locus,reference,other;
        bool any=false;
        while (cin>>locus) {
            require(bool(cin>>reference>>other),"expected pair");
            Gene r(reference,bound);
            vector<int> rank(bound+1);
            int k=0;
            for (auto &v:r.n) if (v.tip) rank[v.tip]=++k;
            Unrooted tree(rank,other);
            SparseTree g(tree);
            int n=g.size[1];
            require(n>=4 && n<=r.total,"bad common sample size");
            Global score(g);
            score.compare(r,rank);
            U agree=score.twice/2,all=fours(n);
            require(!(score.twice%2) && agree+score.stars<=all,"quartet accounting");
            cout<<locus<<'\t'<<n<<'\t'<<agree<<'\t'<<all-agree-score.stars<<'\t'
                <<score.stars<<'\t'<<all<<'\n';
            if (terminals) {
                require(n==r.total && n>=4,"need identical terminal sets");
                U matches=0,stars=0,per=fours(n)-fours(n-1);
                for (int x=1;x<=bound;++x) if (rank[x]) {
                    int slot=rank[x],tip=g.at[slot];
                    require(tip>0,"missing terminal");
                    g.at[slot]=0;
                    for (int i=tip;i;i=tree.nodes[i].parent) --g.size[i];
                    Global omitted(g);
                    omitted.compare(r,rank);
                    U same=agree-omitted.twice/2,star=score.stars-omitted.stars;
                    require(!(omitted.twice%2) && same<=per && star<=per-same,"invalid terminal score");
                    matches+=same;
                    stars+=star;
                    cout<<locus<<'\t'<<x<<'\t'<<same<<'\t'<<per-same-star<<'\t'<<star<<'\t'<<per<<'\n';
                    g.at[slot]=tip;
                    for (int i=tip;i;i=tree.nodes[i].parent) ++g.size[i];
                }
                require(matches==4*agree && stars==4*score.stars,"terminal sum differs from global scores");
            }
            any=true;
        }
        require(any && cin.eof() && bool(cout),"empty or damaged stream");
    } catch (const exception &e) {
        cerr<<"poly_agreement: "<<e.what()<<'\n';
        return 1;
    }
}
