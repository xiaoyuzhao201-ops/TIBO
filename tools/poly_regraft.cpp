// Exact pooled single-leaf regraft on a binary ingroup with arbitrary
// missing terminals and unresolved gene vertices. See research note 114.
#include "insert_kernel.hpp"
#include <cstdio>
#include <memory>

struct Locus {
    const Reference &ref;
    const Unrooted &tree;
    SparseTree g;
    vector<int> lo,hi,active,labels,seen,marked;
    vector<Sides> count;
    vector<Delta> events;
    Locus(const Reference &r,const Unrooted &t,const vector<int> &column)
     :ref(r),tree(t),g(t),lo(t.nodes.size()),hi(lo.size()),seen(lo.size()),count(lo.size()) {
        for (int k=1;k<int(lo.size());k++) {
            lo[k]=int(active.size());
            int x=t.nodes[k].rank;
            if (column[x]>=0) {
                labels.push_back(x);
                active.push_back(column[x]);
            }
            hi[k]=int(active.size());
        }
        for (int k=int(lo.size())-1;k>1;k--) {
            int p=t.nodes[k].parent;
            hi[p]=max(hi[p],hi[k]);
        }
        events.resize(active.size()+1);
        marked.reserve(lo.size());
    }
    void notify(int k,Delta d) {
        events[lo[k]]+=d;
        events[hi[k]]-=d;
    }
    void compute(int id,const vector<int> &tips,int a,int b,Delta *out) {
        const Sides total{a,b,g.size[1]-a-b,0};
        if (!a || !b || !total.c) return;
        const Node &v=ref.n[id];
        int low=v.tip-v.size+1,stop=ref.n[v.child[0]].tip;
        const auto &nodes=tree.nodes;
        // Every possible median lies on a path between A and B leaves.
        int top=g.lca(tips.front(),tips.back());
        marked.clear();
        for (int x:tips) {
            auto first=marked.size();
            for (int k=x;seen[k]!=id;k=nodes[k].parent) {
                seen[k]=id;
                marked.push_back(k);
                if (k==top) break;
            }
            reverse(marked.begin()+first,marked.end());
        }
        Delta running;
        for (auto it=marked.rbegin();it!=marked.rend();++it) {
            int k=*it;
            if (nodes[k].rank) {
                count[k]=nodes[k].rank<=stop ? Sides{1,0,0,0}:Sides{0,1,0,0};
                continue;
            }
            Sides s;
            Pairs same;
            for (int j=nodes[k].first;j;j=nodes[j].next) {
                if (seen[j]!=id) count[j]={0,0,g.size[j],0};
                s.add(count[j]);
                same.add(count[j]);
            }
            count[k]=s;
            Sides up=total.minus(s);
            same.add(up);
            if (lo[k] || hi[k]!=int(active.size())) {
                Delta d=shift(up,total,same);
                running+=d;
                notify(k,{-d.a,-d.b});
            }
            for (int j=nodes[k].first;j;j=nodes[j].next)
                if (lo[j]!=hi[j]) notify(j,shift(count[j],total,same));
        }
        // The spurious x=x pick occurred exactly once per opposite pair,
        // at the median of x and that pair. Remove it from the arm of x.
        I bc=I(b)*total.c,ac=I(a)*total.c,ab=I(a)*b;
        for (size_t j=0;j<active.size();j++) {
            running+=events[j];
            events[j]={};
            Delta d=running;
            int x=labels[j];
            if (x<low || x>v.tip) {d.a+=ab;d.b+=ab;}
            else if (x<=stop) d.a-=bc;
            else d.b-=ac;
            out[active[j]]+=d;
        }
        events.back()={};
    }
    void add(vector<Delta> &block,int width) {
        if (active.empty() || g.size[1]<4) return;
        vector<vector<int>> pos(ref.length+1);
        for (int i=ref.length;i>=1;i--) {
            const Node &v=ref.n[i];
            auto &t=pos[i];
            if (!v.degree) {
                if (g.at[v.tip]) t.push_back(g.at[v.tip]);
            } else {
                auto &x=pos[v.child[0]],&y=pos[v.child[1]];
                if (x.empty()) t.swap(y);
                else if (y.empty()) t.swap(x);
                else {
                    t.resize(x.size()+y.size());
                    merge(x.begin(),x.end(),y.begin(),y.end(),t.begin());
                    compute(i,t,int(x.size()),int(y.size()),block.data()+size_t(ref.row[i]+1)*width);
                    vector<int>().swap(x);
                    vector<int>().swap(y);
                }
            }
        }
    }
};

using Temp=unique_ptr<FILE,decltype(&fclose)>;
Temp scratch() {
    Temp f(tmpfile(),fclose);
    require(bool(f),"cannot create temporary file");
    return f;
}

struct Search {
    Reference ref{false,3};
    vector<int> tips,parent;
    int q=0;
    Search() {
        int n=ref.n[1].size;
        require(bool(cin>>q) && q>=1 && q<=n,"bad query count");
        parent.resize(n+1);
        for (int i=1;i<=ref.length;i++)
            if (!ref.n[i].degree) parent[ref.n[i].tip]=ref.n[i].parent;
        vector<int> seen(n+1);
        tips.resize(q);
        for (int &t:tips)
            require(bool(cin>>t) && t>=1 && t<=n && !seen[t]++,"invalid or repeated query");
    }
    void report(int first,int w,vector<Delta> &block,FILE *cache,ostream *table,int prefix) {
        // Overwrite child transitions with accumulated scores. Both
        // children of a suppressed parent must equal its incoming score.
        vector<I> zero(w);
        auto row=[&](int i,int j)->I& {
            if (i==1) return zero[j];
            int p=ref.n[i].parent;
            Delta &d=block[size_t(ref.row[p]+1)*w+j];
            return ref.n[p].child[0]==i ? d.a:d.b;
        };
        vector<I> init(w),best(w,INT64_MIN),second(w,INT64_MIN),line(w);
        vector<int> original(w);
        for (int j=0;j<w;j++) original[j]=parent[tips[first+j]];
        for (int i=1;i<=ref.length;i++) {
            int p=ref.n[i].parent;
            for (int j=0;j<w;j++) {
                I &s=row(i,j);
                if (p) s+=row(p,j);
                if (i==original[j]) init[j]=s;
                if (p==original[j]) {
                    require(s==init[j],"nonzero suppressed transition");
                    continue;
                }
                if (s>best[j]) {second[j]=best[j];best[j]=s;}
                else if (s<best[j]) second[j]=max(second[j],s);
            }
        }
        for (int j=0;j<w;j++) {
            cout<<tips[first+j]<<'\t'<<original[j]<<'\t';
            bool comma=false;
            for (int i=1;i<=ref.length;i++)
                if (ref.n[i].parent!=original[j] && row(i,j)==best[j]) {
                    if (comma) cout<<',';
                    cout<<i;
                    comma=true;
                }
            cout<<'\t'<<best[j]-init[j]<<'\t';
            if (second[j]!=INT64_MIN) cout<<best[j]-second[j];
            cout<<'\n';
        }
        if (table) for (int i=1;i<=ref.length;i++) {
            for (int j=0;j<w;j++) line[j]=row(i,j)-init[j];
            if (cache) require(fwrite(line.data(),sizeof(I),w,cache)==size_t(w),"cache write failed");
            else {
                *table<<i;
                for (int j=0;j<(prefix?prefix:w);j++) *table<<'\t'<<line[j];
                *table<<'\n';
            }
        }
    }
    void run(ostream *table,int columns,int prefix) {
        int width=min({q,columns,46000000/ref.length});
        // Multi-study searches only need the dense table for overlapping tips.
        // Put these first. The ordinary summary still covers every tip.
        require(prefix==0 || (table && prefix>0 && prefix<=width),"prefix must fit first block");
        bool multi=width<q;
        Temp input(nullptr,fclose);
        if (multi) input=scratch();
        vector<Temp> caches;
        int genes=0;
        for (int first=0;first<q;first+=width) {
            int w=min(q-first,width);
            vector<int> col(ref.bound+1,-1);
            for (int j=0;j<w;j++) col[tips[first+j]]=j;
            vector<Delta> block(size_t(ref.edges+1)*w);
            auto add=[&](const string &s) {
                Unrooted tree(ref,s);
                Locus(ref,tree,col).add(block,w);
            };
            string s;
            if (!first) {
                set<string> ids;
                string name;
                while (cin>>name) {
                    require(++genes<=10000 && name.size()<=1024 && ids.insert(name).second &&
                            bool(cin>>s),"missing or repeated locus or input limit");
                    add(s);
                    if (multi) {
                        size_t len=s.size();
                        require(fwrite(&len,sizeof(len),1,input.get())==1 &&
                                fwrite(s.data(),1,len,input.get())==len,"input cache write failed");
                    }
                }
                require(cin.eof() && genes,"empty or invalid input");
                cout<<"tip\toriginal\tbest\tgain\tgap\n";
            } else {
                require(fseek(input.get(),0,SEEK_SET)==0,"input cache seek failed");
                for (int i=0;i<genes;i++) {
                    size_t len;
                    require(fread(&len,sizeof(len),1,input.get())==1,"input cache length failed");
                    s.resize(len);
                    require(fread(s.data(),1,len,input.get())==len,"input cache read failed");
                    add(s);
                }
            }
            if (multi && table && !prefix) caches.push_back(scratch());
            report(first,w,block,multi && table && !prefix?caches.back().get():nullptr,
                   first && prefix?nullptr:table,prefix);
        }
        if (!caches.empty()) {
            for (auto &f:caches) require(fseek(f.get(),0,SEEK_SET)==0,"table cache seek failed");
            vector<I> buf(width);
            for (int i=1;i<=ref.length;i++) {
                *table<<i;
                int left=q;
                for (auto &f:caches) {
                    int w=min(left,width);
                    require(fread(buf.data(),sizeof(I),w,f.get())==size_t(w),"table cache read failed");
                    for (int j=0;j<w;j++) *table<<'\t'<<buf[j];
                    left-=w;
                }
                *table<<'\n';
            }
        }
    }
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        ofstream table;
        int columns=32768,prefix=0;
        for (int i=1;i<argc;i+=2) {
            require(i+1<argc,"missing argument");
            if (string(argv[i])=="--table" && !table.is_open()) {
                table.open(argv[i+1]);
                require(bool(table),"cannot open table");
            } else if (string(argv[i])=="--prefix") {
                string arg=argv[i+1];
                size_t used;
                prefix=stoi(arg,&used);
                require(prefix>0 && used==arg.size(),"bad prefix");
            } else if (string(argv[i])=="--columns") {
                string arg=argv[i+1];
                size_t used;
                columns=stoi(arg,&used);
                require(columns>0 && used==arg.size(),"bad block width");
            } else throw invalid_argument("unexpected option");
        }
        Search().run(table.is_open()?&table:nullptr,columns,prefix);
        if (table.is_open()) {table.close();require(table.good(),"table write failed");}
        cout.flush();
        require(cout.good(),"output failed");
    } catch (const exception &e) {
        cerr<<"poly_regraft: "<<e.what()<<'\n';
        return 1;
    }
}
