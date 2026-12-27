// Pooled quartet counts on a fixed projected edge. Keep the two largest
// local labels x,y as actual tips. Classify all other labels by attachment
// points and off-path directions along the gene tree path x -> y.
#include "poly_index.hpp"
#include <fstream>
#include <numeric>
#include <tuple>

struct Record4 {
    int a,b,c,d;
    U ab=0,ac=0,bc=0,u=0;

    void add(U n,U first,U second,U third) {
        require(first+second+third<=n,"quartet excess");
        ab+=first; ac+=second; bc+=third; u+=n-first-second-third;
    }
};

struct Group {
    int edge,start,stop;
    vector<int> taxa;
    vector<Record4> rows;

    Group(int e,int l,int r,vector<int> tips):edge(e),start(l),stop(r),taxa(std::move(tips)) {
        for (int c=2;c<int(taxa.size());c++)
            for (int d=c+1;d<int(taxa.size());d++)
                for (int a=0;a<c;a++)
                    for (int b=a+1;b<c;b++) rows.push_back({a,b,c,d});
    }
    void write() {
        sort(rows.begin(),rows.end(),[](const Record4 &l,const Record4 &r){
            return tie(l.a,l.b,l.c,l.d)<tie(r.a,r.b,r.c,r.d);
        });
        for (auto &q:rows)
            cout<<edge<<'\t'<<q.a<<'\t'<<q.b<<'\t'<<q.c<<'\t'<<q.d
                <<'\t'<<q.ab<<'\t'<<q.ac<<'\t'<<q.bc<<'\t'<<q.u<<'\n';
    }
};

struct Layout {
    int n,m,genes;
    vector<int> order,sorted;
    vector<Group> groups;
    Layout() {
        require(bool(cin>>n>>m>>genes) && n>=3 && n<=32768 && m>=3 && m<=2*n-1 &&
                genes>0 && genes<=10000,"bad dimensions");
        order.resize(n+1);
        iota(order.begin(),order.end(),0);
        vector<int> parent(m+1),last(m+1),degree(m+1),anchor(m+1);
        iota(last.begin(),last.end(),0);
        int prev=0;
        for (int e=1;e<=m;e++) {
            int p;
            require(bool(cin>>p) && p<e && (e==1?p==0:p>0),"bad parent");
            while (prev>p) prev=parent[prev];
            require(prev==p && ++degree[p]<=2,"bad reference preorder");
            parent[e]=p;
            prev=e;
        }
        for (int e=m;e>=2;--e) last[parent[e]]=max(last[parent[e]],last[e]);
        vector<vector<pair<int,int>>> members(m+1);
        vector<int> seen(n+1);
        int count=0;
        for (int i=1;i<=n;i++) {
            int e,q;
            require(bool(cin>>e>>q) && e>=0 && e<=m && q>=0 && q<=n,"bad entry");
            if (q) {
                require(e && !seen[q]++,"query missing edge or repeated");
                members[e].emplace_back(q,i);
                ++count;
            } else if (e) {
                require(!anchor[e],"multiple anchors");
                anchor[e]=i;
            }
            // e=q=0 denotes an observed external label.
        }
        for (int q=1;q<=count;q++) require(seen[q]==1,"query gap");
        vector<int> start(m+1),stop(m+1);
        for (int e=1;e<=m;e++) {
            require(degree[e]==(anchor[e]?0:2),"invalid anchor tree");
            sort(members[e].begin(),members[e].end());
            for (auto pair:members[e]) sorted.push_back(pair.second);
            start[e]=int(sorted.size());
            if (anchor[e]) sorted.push_back(anchor[e]);
            stop[e]=int(sorted.size());
        }
        U rows=0;
        for (int e=1;e<=m;e++) if (members[e].size()>=2) {
            U k=members[e].size();
            rows+=(k+2)*(k+1)*k*(k-1)/24;
            require(rows<=3000000,"too many rows to hold in memory");
            vector<int> tips(2);
            for (auto pair:members[e]) tips.push_back(pair.second);
            groups.emplace_back(e,start[e],stop[last[e]],std::move(tips));
        }
    }
};

struct Counts {
    int down=0,local=0;
    void add(Counts s) {down+=s.down;local+=s.local;}
};
struct Attachment {
    int pos=0,branch=0;
    int before[2]={},at[2]={},same[2]={};
};

struct Paths {
    const Unrooted &gene;
    SparseTree tree;
    vector<int> last,marked,depthOrder,path,right;
    vector<Counts> tally;
    vector<Attachment> place;
    vector<int> observed;
    int stamp=0;

    explicit Paths(const Unrooted &t):gene(t),tree(t),last(t.nodes.size()),
       marked(t.nodes.size()),tally(t.nodes.size()) {
        iota(last.begin(),last.end(),0);
        for (int k=int(t.nodes.size())-1;k>0;--k) {
            int p=t.nodes[k].parent;
            last[p]=max(last[p],last[k]);
        }
    }
    // Only paths from local or lower tips need marking. Untouched
    // subtrees contain exclusively upper observations.
    void mark(int v,bool local) {
        if (!v) return;
        auto start=depthOrder.size();
        for (int k=v;k && marked[k]!=stamp;k=gene.nodes[k].parent) {
            marked[k]=stamp;
            tally[k]={};
            depthOrder.push_back(k);
        }
        reverse(depthOrder.begin()+start,depthOrder.end());
        tally[v]={!local,local};
    }

    void pair_counts(const Group &group,int x,int y,Record4 *out) {
        const auto &nodes=gene.nodes;
        const auto &tips=group.taxa;
        int v=tree.at[tips[x]],w=tree.at[tips[y]];
        int lca=tree.lca(min(v,w),max(v,w));
        path.clear();
        right.clear();
        for (int k=v;k!=lca;k=nodes[k].parent) path.push_back(k);
        path.push_back(lca);
        for (int k=w;k!=lca;k=nodes[k].parent) right.push_back(k);
        path.insert(path.end(),right.rbegin(),right.rend());

        U same=0,ux=0,dx=0;
        int prefix[2]={};
        for (int i=1;i+1<int(path.size());i++) {
            int k=path[i], here[2]={};
            auto arm=[&](int t,bool above) {
                Counts s=marked[t]==stamp?tally[t]:Counts{};
                int total=tree.size[t];
                if (above) {
                    total=tree.size[1]-total;
                    s.down=tally[1].down-s.down;
                    s.local=tally[1].local-s.local;
                }
                int u=total-s.local-s.down;
                require(u>=0 && s.down>=0,"bad component");
                here[0]+=u;
                here[1]+=s.down;
                same+=U(u)*s.down;
                if (s.local) for (int z:observed) {
                    if (z>=x) break;
                    int j=tree.at[tips[z]];
                    if ((t<=j && j<=last[t])!=above)
                        place[z]={i,above?-t:t,{prefix[0],prefix[1]},{},{u,s.down}};
                }
            };
            for (int t=nodes[k].first;t;t=nodes[t].next)
                if (t!=path[i-1] && t!=path[i+1]) arm(t,false);
            if (k==lca && k!=1) arm(k,true);
            for (int z:observed) {
                if (z>=x) break;
                if (place[z].pos==i) {
                    place[z].at[0]=here[0];
                    place[z].at[1]=here[1];
                }
            }
            ux+=U(prefix[0])*here[1];
            dx+=U(prefix[1])*here[0];
            prefix[0]+=here[0];prefix[1]+=here[1];
        }
        require(prefix[1]==tally[1].down && prefix[0]+prefix[1]+tally[1].local==tree.size[1],
                "path does not partition ports");
        for (int a=0;a<x;a++) for (int b=a+1;b<x;b++,out++) {
            if (b==1) {
                out->add(U(prefix[0])*prefix[1],same,ux,dx);
            } else if (tree.at[tips[b]]) {
                const Attachment &r=place[b];
                if (a<2) {
                    int suffix=prefix[a]-r.before[a]-r.at[a];
                    out->add(prefix[a],r.same[a],r.before[a],suffix);
                } else if (tree.at[tips[a]]) {
                    const Attachment &l=place[a];
                    out->add(1,l.branch==r.branch,l.pos<r.pos,l.pos>r.pos);
                }
            }
        }
    }

    void count(Group &group,const vector<int> &sorted) {
        const auto &tips=group.taxa;
        observed.clear();
        for (int j=2;j<int(tips.size());j++) if (tree.at[tips[j]]) observed.push_back(j);
        if (observed.size()<2) return;
        ++stamp;
        depthOrder.clear();
        for (int j:observed) mark(tree.at[tips[j]],true);
        for (int j=group.start;j<group.stop;j++) mark(tree.at[sorted[j]],false);
        for (auto it=depthOrder.rbegin();it!=depthOrder.rend();++it)
            if (*it!=1) tally[gene.nodes[*it].parent].add(tally[*it]);
        require(tally[1].local==int(observed.size()),"bad local coverage");
        place.resize(tips.size());
        Record4 *out=group.rows.data();
        for (int x=2;x<int(tips.size());x++)
            for (int y=x+1;y<int(tips.size());y++) {
                if (tree.at[tips[x]] && tree.at[tips[y]]) {
                    fill(place.begin(),place.begin()+x,Attachment{});
                    pair_counts(group,x,y,out);
                }
                out+=x*(x-1)/2;
            }
        require(out==group.rows.data()+group.rows.size(),"unexpected row count");
    }
};

// Optional scratch stream. Only a single locus must fit in memory.
// Pointers stay valid until the final sort for TSV export.
struct Cells {
    vector<const U*> fields;
    vector<U> previous;
    vector<unsigned char> buf;
    ofstream out;
    void open(const char *name,const Layout &layout) {
        out.open(name,ios::binary);
        require(out.good(),"cannot create scratch stream");
        for (auto &g:layout.groups) {
            vector<const Record4*> order;
            for (auto &r:g.rows) order.push_back(&r);
            sort(order.begin(),order.end(),[](auto l,auto r){
                return tie(l->a,l->b,l->c,l->d)<tie(r->a,r->b,r->c,r->d);
            });
            for (auto p:order) fields.insert(fields.end(),{&p->ab,&p->ac,&p->bc,&p->u});
        }
        previous.resize(fields.size());
        buf.resize(4*fields.size());
    }
    void append() {
        if (fields.empty()) return;
        for (size_t j=0;j<fields.size();j++) {
            U total=*fields[j],v=total-previous[j];
            require(total>=previous[j] && v<=UINT32_MAX,"scratch uint32 overflow");
            previous[j]=total;
            for (int k=0;k<4;k++) buf[4*j+k]=(v>>(8*k))&255;
        }
        out.write(reinterpret_cast<const char*>(buf.data()),buf.size());
        require(out.good(),"cannot write scratch stream");
    }
    void verify(const char *name,int genes) {
        out.close();
        require(out.good(),"cannot close scratch stream");
        ifstream in(name,ios::binary);
        require(in.good(),"cannot reopen scratch stream");
        fill(previous.begin(),previous.end(),0);
        for (int i=0;i<genes && !buf.empty();i++) {
            in.read(reinterpret_cast<char*>(buf.data()),buf.size());
            require(in.good(),"truncated scratch stream");
            for (size_t j=0;j<fields.size();j++) {
                auto p=buf.data()+4*j;
                previous[j]+=U(p[0])+256*(U(p[1])+256*(U(p[2])+256*U(p[3])));
            }
        }
        require(in.peek()==EOF && !in.bad(),"bad scratch stream size");
        for (size_t j=0;j<fields.size();j++)
            require(previous[j]==*fields[j],"scratch totals disagree");
    }
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        Layout layout;
        require(argc==1 || argc==2,"expected optional scratch filename");
        Cells cells;
        if (argc==2) cells.open(argv[1],layout);
        for (int i=0;i<layout.genes;i++) {
            string s;
            require(bool(cin>>s),"missing topology");
            Unrooted gene(layout.order,s);
            Paths paths(gene);
            for (auto &g:layout.groups) paths.count(g,layout.sorted);
            if (argc==2) cells.append();
        }
        string extra;
        require(!(cin>>extra) && cin.eof(),"trailing data");
        if (argc==2) cells.verify(argv[1],layout.genes);
        cout<<"edge\ta\tb\tc\td\tab\tac\tbc\tu\n";
        for (auto &g:layout.groups) g.write();
        require(cout.good(),"output failed");
    } catch (const exception &e) {
        cerr<<"port_counts: "<<e.what()<<'\n';
        return 1;
    }
}
