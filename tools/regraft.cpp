/*
    All insertion positions of each requested terminal on a fixed binary tree.
    Input is the numeric reference of agreement.cpp, a query count and list,
    then locus/newick lines. No reference name or published label is used.
    The integer objective is the unweighted sum of displayed quartets.

    For each reference vertex partitioned into A,B,C, count quartets pairing
    the query with each of the three arms. This gives all local changes for
    moving an insertion point. A query already in the reference is excluded
    from its original arm, even when that arm is the outside.
*/
#include "local_quartets.hpp"
#include <limits>
#include <fstream>
#include <sstream>
#include <ctime>

using I=int64_t;

struct Vote {
    I a=0,b=0;
    I bc=0,ac=0,ab=0;
    Vote &operator+=(const Vote &y) {
        a+=y.a; b+=y.b; bc+=y.bc; ac+=y.ac; ab+=y.ab;
        return *this;
    }
    Vote operator-(const Vote &y) const {
        return {a-y.a,b-y.b,bc-y.bc,ac-y.ac,ab-y.ab};
    }
    Vote &operator-=(const Vote &y) {
        a-=y.a; b-=y.b; bc-=y.bc; ac-=y.ac; ab-=y.ab;
        return *this;
    }
};

inline Vote split(const Colour &d,const Colour &e,const Colour &f) {
    I bc=e.b*f.c+e.c*f.b,ac=e.a*f.c+e.c*f.a,ab=e.a*f.b+e.b*f.a;
    return {d.a*bc-d.c*ab,d.b*ac-d.c*ab,bc,ac,ab};
}

struct Changes {I a=0,b=0;};

struct Contributions {
    const Gene &g;
    vector<int> label,index,lo,hi;
    vector<Frame> stack;
    vector<Vote> events;
    Vote base;
    explicit Contributions(const Gene &gene,const vector<int> &query)
        :g(gene),lo(g.n.size()),hi(g.n.size()) {
        // A subtree spans one interval in the query order of this locus.
        for (size_t i=1;i<g.n.size();++i) {
            lo[i]=int(index.size());
            int x=g.n[i].tip;
            if (x && query[x]>=0) {
                label.push_back(x);
                index.push_back(query[x]);
            }
            hi[i]=int(index.size());
        }
        for (int i=int(g.n.size())-1;i>1;--i)
            hi[g.n[i].parent]=max(hi[g.n[i].parent],hi[i]);
        events.resize(index.size()+1);
    }

    void notify(const Node &v,Colour l,Colour r,Colour up) {
        // The median of any selected A,B,C triple is unique. If the query
        // lies in direction d, it is paired with the colour taken from d.
        // The final correction removes that query itself as a possible pick.
        auto x=v.child[0],y=v.child[1];
        l.c=g.n[x].size-l.sum();
        r.c=g.n[y].size-r.sum();
        up.c=g.total-g.n[x].size-g.n[y].size-up.sum();
        Vote z=split(up,l,r);
        base+=z;
        if (lo[x]!=hi[x]) {
            Vote d=split(l,r,up)-z;
            events[lo[x]]+=d;
            events[hi[x]]-=d;
        }
        if (lo[y]!=hi[y]) {
            Vote d=split(r,l,up)-z;
            events[lo[y]]+=d;
            events[hi[y]]-=d;
        }
    }

    void count(Changes *dest,const vector<int> &leaves,int low,int stop,int end,Colour total) {
        if (!total.a || !total.b || total.a+total.b>=g.total || index.empty()) return;
        base={};
        auto vertex=[&](Frame &f){
            const Node &v=g.n[f.v];
            if (!v.degree) return;
            notify(v,f.part[0],f.part[1],total-f.part[0]-f.part[1]);
        };
        auto skipped=[&](int w,int u,Colour below){
            // A suppressed side shoot has only C. It can be the third
            // direction of the median and may contain a query.
            while (w!=u) {
                int p=g.n[u].parent;
                const Node &v=g.n[p];
                require(v.degree==2,"unary path through traversal root");
                bool left=v.child[0]==u;
                notify(v,left?below:Colour{},left?Colour{}:below,total-below);
                u=p;
            }
        };
        traverse(g,leaves,0,stop,int(g.at.size()),stack,vertex,skipped);
        // stop is a rank on the reference, not a rank on the observed gene.
        // The left rank of A must also refer to the full reference tree.
        Vote run=base;
        for (size_t j=0;j<index.size();++j) {
            run+=events[j];
            events[j]={};
            int t=label[j];
            Changes &to=dest[index[j]];
            if (t<low || t>end) {
                to.a+=run.a+run.ab;
                to.b+=run.b+run.ab;
            } else if (t<=stop) {
                to.a+=run.a-run.bc;
                to.b+=run.b;
            } else {
                to.a+=run.a;
                to.b+=run.b-run.ac;
            }
        }
        events.back()={};
    }
};

struct Result {
    I initial=numeric_limits<I>::min(),best=numeric_limits<I>::min(),next=numeric_limits<I>::min();
    int original=0,edge=0,ties=0,second=0;
    void update(int id,I value) {
        if (value>best) {
            next=best; second=edge;
            best=value; edge=id; ties=1;
        } else if (value==best) {
            ++ties;
        } else if (value>next) {
            next=value; second=id;
        }
    }
};

struct Search {
    Reference ref;
    int width=0;
    vector<int> keys,query,original,vertices;
    vector<Result> results;
    vector<int> genes;
    vector<U> total;
    vector<vector<I>> carry;
    vector<int> ranked;
    int inside=0,crown=0,stop=0;
    bool eligible(int j,int k) const {
        // The stem is available from both sides. Its endpoints may be
        // suppressed on deleting a query, leaving the old edge canonical.
        return !inside || k==crown || ((keys[j]<=inside)==(k>crown && k<=stop));
    }
    explicit Search(int restrict_to=0):ref(true),inside(restrict_to) {
        require(ref.n[1].size==ref.bound-1 && ref.length==2*ref.bound-3 && ref.bound>=4,
                "expected a full tree with one orientation tip");
        require(bool(cin>>width) && width>0 && width<=ref.bound,"invalid query count");
        keys.resize(width);
        query.assign(ref.bound+1,-1);
        ranked.resize(width);
        original.resize(width);
        results.resize(width);
        genes.resize(width);
        total.resize(width);
        carry.resize(ref.length+1);
        for (int j=0;j<width;++j) {
            int k;
            require(bool(cin>>k) && k>0 && k<=ref.bound && query[ref.rank[k]]<0,"invalid query");
            keys[j]=k;
            ranked[j]=ref.rank[k];
            query[ranked[j]]=j;
            if (ranked[j]==ref.bound) original[j]=1;
        }
        for (int i=1;i<=ref.length;++i) {
            if (ref.n[i].degree) vertices.push_back(i);
            else if (query[ref.n[i].tip]>=0) original[query[ref.n[i].tip]]=ref.n[i].parent;
        }
        if (inside) {
            require(2<=inside && inside<=ref.bound-2,"two nontrivial sides required");
            int hi=0,lo=ref.bound;
            for (int id=1;id<=inside;++id) {
                hi=max(hi,ref.rank[id]);
                lo=min(lo,ref.rank[id]);
            }
            require(hi<ref.bound && hi-lo+1==inside,"must orient traversal at an exterior tip");
            for (int k:vertices)
                if (ref.n[k].size==inside && ref.n[k].tip==hi) crown=k;
            require(crown>1,"specified split is absent");
            stop=crown+2*inside-2;
        }
        for (int j=0;j<width;++j)
            require(original[j]>0 && eligible(j,original[j]),"invalid original position");
    }

    void propagate(const vector<Changes> &block,int first,int last,ostream *full) {
        // An edge is named by its lower endpoint in the original preorder.
        // Suppressing the former parent of x identifies its three incident
        // edges. Retain its parent edge as the unique original position.
        if (first==0) {
            carry[1].resize(width);
            for (int j=0;j<width;++j) {
                if (eligible(j,1)) results[j].update(1,0);
                if (original[j]==1) results[j].initial=0;
            }
        }
        vector<I> row(width);
        for (int v=first;v<last;++v) {
            int i=vertices[v];
            const Node &n=ref.n[i];
            auto src=block.data()+size_t(v-first)*width;
            require(int(carry[i].size())==width,"preorder carry error");
            for (int arm=0;arm<2;++arm) {
                int k=n.child[arm];
                for (int j=0;j<width;++j) {
                    I s=carry[i][j]+(arm?src[j].b:src[j].a);
                    row[j]=s;
                    if (original[j]==k) results[j].initial=s;
                    if (original[j]==i) require(s==carry[i][j],"unsuppressed original parent");
                    else if (eligible(j,k)) results[j].update(k,s);
                }
                if (full) {
                    *full<<k;
                    for (auto s:row) *full<<'\t'<<s;
                    *full<<'\n';
                }
                if (ref.n[k].degree) carry[k]=row;
            }
            vector<I>().swap(carry[i]);
        }
    }

    void run(int height,ostream *full) {
        vector<string> input;
        string id,tree;
        while (cin>>id) {
            require(bool(cin>>tree),"missing tree");
            input.push_back(std::move(tree));
        }
        require(cin.eof() && !input.empty() && input.size()<=10000,"bad input count");
        int limit=int(vertices.size());
        if (full) {
            *full<<1;
            for (int j=0;j<width;++j) *full<<"\t0";
            *full<<'\n';
        }
        for (int first=0;first<limit;first+=height) {
            int last=min(limit,first+height);
            vector<Changes> block(size_t(last-first)*width);
            for (auto &s:input) {
                Gene g(s,ref.bound);
                for (size_t i=1;i<g.n.size();++i)
                    if (int &x=g.n[i].tip; x) x=ref.rank[x];
                auto old=g.at;
                for (int x=1;x<=ref.bound;++x) g.at[ref.rank[x]]=old[x];
                Contributions batch(g,query);
                if (!first) for (int j:batch.index) {
                    ++genes[j];
                    int n=g.total-1;
                    total[j]+=U(n)*(n-1)*(n-2)/6;
                }
                if (batch.index.empty() || g.total<4) continue;
                auto visit=[&](const Node &v,const vector<int> &leaves,const vector<int> &sizes,auto&){
                    int i=int(&v-ref.n.data());
                    int index=ref.row[i]+1;
                    if (index<first || index>=last) return;
                    require(i==vertices[index],"vertex order mismatch");
                    batch.count(block.data()+size_t(index-first)*width,leaves,v.tip-v.size+1,ref.n[v.child[0]].tip,v.tip,
                                {sizes[v.child[0]],sizes[v.child[1]],0});
                };
                calculate(ref,g,visit,false);
            }
            propagate(block,first,last,full);
            if (last<limit && limit>1000) cerr<<"vertices "<<last<<" / "<<limit<<" cpu_s "<<double(clock())/CLOCKS_PER_SEC<<'\n';
        }
        cout<<"tip\tgenes\ttotal\toriginal_edge\tbest_edge\tbest_count\tgain\tlower_edge\tgap\tfrom_pivot\n";
        for (int j=0;j<width;++j) {
            auto &r=results[j];
            require(r.initial!=numeric_limits<I>::min() && r.best>=r.initial &&
                    U(r.best-r.initial)<=total[j],"inconsistent regraft score");
            cout<<keys[j]<<'\t'<<genes[j]<<'\t'<<total[j]<<'\t'<<original[j]<<'\t'<<r.edge<<'\t'
                <<r.ties<<'\t'<<r.best-r.initial<<'\t';
            if (r.second) cout<<r.second<<'\t'<<r.best-r.next;
            else cout<<'\t';
            cout<<'\t'<<r.initial<<'\n';
        }
    }
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        int n=0;
        if (argc>=4 && string(argv[argc-2])=="--ingroup") {
            n=stoi(argv[argc-1]);
            require(n>=2,"invalid ingroup");
            argc-=2;
        }
        require(argc==2 || argc==3,"usage regraft rows-per-block [score-table] [--ingroup n]");
        int height=stoi(argv[1]);
        require(height>0 && height<100000,"invalid block size");
        ofstream out;
        if (argc==3) {
            out.open(argv[2]);
            require(bool(out),"score table open failed");
        }
        Search tree(n);
        tree.run(height,argc==3?&out:nullptr);
        if (argc==3) {
            out.close();
            require(bool(out),"score table write failed");
        }
    } catch(const exception &e) {
        cerr<<"regraft: "<<e.what()<<'\n';
        return 1;
    }
}
