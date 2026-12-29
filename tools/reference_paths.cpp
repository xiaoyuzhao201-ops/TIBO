// G54. For each pair (e,t) count just the quartets containing reference t.
// Along the unique e--t path, two other leaves either attach in a strict order,
// are in the same off-path component or form an unresolved star. All original
// children are processed together at the meeting vertex.
#include "tricolor.hpp"
#include <iostream>
#include <numeric>
using namespace std;
using namespace tricolor;
using U=uint64_t;
constexpr U SCALE=U(1)<<28;
struct Cell {uint16_t size[4]; I4 votes;};
static_assert(sizeof(Cell)==40);

struct Mark {
    I3 n{},diagonal{};
    inline Int pair(int a, int b)const {return n[a]*n[b];}
};

struct Tree {
    vector<int> parent,leaf,depth,count;
    Tree(const string &s,int limit,const vector<bool> &ref){
        RawTree t;
        t.read(s,limit);
        parent=std::move(t.parent);leaf=std::move(t.leaf);
        depth.resize(parent.size());count.resize(parent.size());
        for(int i=1;i<int(parent.size());++i) depth[i]=depth[parent[i]]+1;
        for(int i=int(parent.size())-1;i>=0;--i){
            count[i]+=ref[t.tip[i]];
            if(i) count[parent[i]]+=count[i];
        }
    }
};

struct Segment {
    Int x=0,y=0,xy=0,yx=0,same=0;
    inline void append(Int a,Int b,Int together){
        xy+=x*b; yx+=y*a;
        same+=together;
        x+=a; y+=b;
    }
};

struct Field {
    vector<int> marked;
    vector<unsigned char> touched;
    vector<Mark> marks;
    Field(int limit):touched(2*limit),marks(2*limit){}
    void mark(const Tree &tree,int v,bool exterior){
        size_t start=marked.size();
        for(;v>=0 && !touched[v];v=tree.parent[v]){
            touched[v]=1;
            marked.push_back(v);
            marks[v]=Mark{};
            if(exterior) marks[v].n[2]=tree.count[v];
        }
        reverse(marked.begin()+start,marked.end());
    }
    void start(const Tree &t,const vector<int> arm[3],const vector<int> &focal,bool outside,bool needD){
        check(marked.empty(),"unclosed path");
        for(int k=0;k<3;++k){
            if(outside && k==2 && !needD) continue;
            for(int u:arm[k]){
                int v=t.leaf[u];
                if(v<0) continue;
                mark(t,v,outside);
                if(outside) --marks[v].n[2];
                ++marks[v].n[k];
            }
        }
        for(int u:focal) if(t.leaf[u]>=0) mark(t,t.leaf[u],outside);
        check(!marked.empty() && marked.front()==0,"empty tree for a measured item");
        for(int j=int(marked.size())-1;j>0;--j){
            int v=marked[j],p=t.parent[v];
            auto &dest=marks[p];
            const auto &src=marks[v];
            if(outside) dest.n[2]-=t.count[v];
            for(int k=0;k<3;++k){
                dest.n[k]+=src.n[k];
                dest.diagonal[k]+=src.pair((k+1)%3,(k+2)%3);
            }
        }
    }
    void end(){
        for(int i:marked)touched[i]=0;
        marked.clear();
    }
    I4 involving(const Tree &tree,int e,int t,int k)const{
        int a=(k+1)%3,b=(k+2)%3;
        Segment before,after;
        auto move=[&](int v,int p,Segment &s){
            const auto &u=marks[v]; const auto &h=marks[p];
            s.append(h.n[a]-u.n[a],h.n[b]-u.n[b],h.diagonal[k]-u.pair(a,b));
        };
        // Raise the deeper endpoint, leaving the final common parent untouched.
        while(tree.depth[e]>tree.depth[t]){move(e,tree.parent[e],before);e=tree.parent[e];}
        while(tree.depth[t]>tree.depth[e]){move(t,tree.parent[t],after);t=tree.parent[t];}
        while(tree.parent[e]!=tree.parent[t]){
            move(e,tree.parent[e],before); e=tree.parent[e];
            move(t,tree.parent[t],after); t=tree.parent[t];
        }
        int p=tree.parent[e];
        const Mark &m=marks[p],&x=marks[e],&y=marks[t],&all=marks[0];
        Int upper=(all.n[a]-m.n[a])*(all.n[b]-m.n[b]);
        before.append(all.n[a]-x.n[a]-y.n[a],all.n[b]-x.n[b]-y.n[b],
                   m.diagonal[k]-x.pair(a,b)-y.pair(a,b)+upper);
        I4 r{};
        r[k]=before.same+after.same;
        r[a]=before.xy+after.yx+before.x*after.y;
        r[b]=before.yx+after.xy+before.y*after.x;
        r[3]=all.pair(a,b)-r[0]-r[1]-r[2];
        return r;
    }
};

struct Bound {
    U l=0,h=0,ml=0,mh=0;
    void add(U votes,U n){
        U x=votes*SCALE;
        U a=x/n,b=a+(x%n!=0);
        l+=a;h+=b;ml=max(ml,a);mh=max(mh,b);
    }
};
struct Group {
    int count=0;
    Bound scores[3];
    void add(Int n,const I4 &votes){
        if(!n) return;
        ++count;
        for(int k=0;k<3;++k) scores[k].add(U(votes[k]),U(n));
    }
    char result()const{
        if(count<2)return count?'1':'0';
        U half=(count-1)*(SCALE/2);
        bool pending=false;
        for(int k=0;k<3;++k){
            const auto &s=scores[k];
            if(s.l-s.ml>half)return "ABC"[k];
            if(s.h-s.mh>half)pending=true;
        }
        return pending?'?':'M';
    }
};
struct Test {
    int index,axis;
    vector<array<Group,3>> grades;
    // Only needed when fixed point bounds straddle the decision boundary.
    vector<array<Int,4>> details;
    Test(int i,int k,size_t width,size_t loci):index(i),axis(k),grades(width),details(width*loci){}
};

void block(const vector<Tree> &trees,const vector<bool> &registered,Field &work,int width,int q,int limit){
    // Order of the three alternative partners of e is (A,C,D) for
    // the outside question and (C,L,R) for the inside question.
    vector<int> arms[3];
    vector<bool> seen(limit+1);
    for(int i=0;i<(q?3:2);++i){
        for(int j=number(0,limit);j>0;--j){
            int u=number(1,limit);
            check(registered[u]&&!seen[u],"invalid reference identity");
            seen[u]=true; arms[i].push_back(u);
        }
    }
    if(!q) for(int i=1;i<=limit;++i) if(registered[i]&&!seen[i])arms[2].push_back(i);
    vector<int> focal;
    vector<Test> tasks;
    bool needD=false;
    for(int i=0;i<width;++i){
        int u=number(1,limit),mask=number(0,7);
        check(!registered[u]&&!seen[u],"invalid candidate");
        seen[u]=true;
        focal.push_back(u);
        for(int k=0;k<3;++k) if(mask&(1<<k)){
            check(!arms[k].empty(),"empty queried arm");
            tasks.emplace_back(i,k,arms[k].size(),trees.size());
            if(k==2) needD=true;
        }
    }
    check(cin.get()=='\n',"expected binary data");
    vector<Cell> raw(trees.size()*width);
    check(bool(cin.read(reinterpret_cast<char*>(raw.data()),raw.size()*sizeof(Cell))),"missing original cells");
    for(int j=0;j<int(trees.size());++j){
        const auto &tree=trees[j];
        bool open=false;
        for(auto &test:tasks){
            const auto &c=raw[j*width+test.index];
            Int n=accumulate(c.votes.begin(),c.votes.end(),Int(0));
            if(!n) continue;
            if(!open){ work.start(tree,arms,focal,!q,needD); open=true; }
            int u=tree.leaf[focal[test.index]],k=test.axis;
            I3 expected=q ? I3{c.size[3],c.size[0],c.size[1]}: I3{c.size[1],c.size[2],c.size[3]};
            check(u>=0 && expected==work.marks[0].n && n==product(expected) && U(n)<=U(-1)/SCALE,"reference denominator");
            I4 total{};
            for(int r=0;r<int(arms[k].size());++r){
                int v=tree.leaf[arms[k][r]];
                I4 y=c.votes;
                Int m=n;
                if(v>=0){
                    I4 x=work.involving(tree,u,v,k);
                    m-=n/expected[k];
                    for(int i=0;i<4;++i){
                        check(x[i]>=0 && x[i]<=y[i],"invalid path contribution");
                        y[i]-=x[i];total[i]+=x[i];
                    }
                    check(accumulate(y.begin(),y.end(),Int(0))==m,"subtraction does not close");
                }
                test.details[r*trees.size()+j]={m,y[0],y[1],y[2]};
                auto &grade=test.grades[r];
                grade[0].add(m,y);grade[1+j%2].add(m,y);
            }
            check(total==c.votes,"reference marginals did not reproduce the original cell");
        }
        if(open) work.end();
    }
    for(auto &test:tasks)for(int r=0;r<int(test.grades.size());++r){
        auto &g=test.grades[r];
        string word;
        for(auto &v:g)word+=v.result();
        cout<<g[0].count<<' '<<g[1].count<<' '<<word;
        if(word.find('?')!=string::npos){
            for(size_t j=0;j<trees.size();++j){
                auto &v=test.details[r*trees.size()+j];
                if(v[0]) cout<<' '<<j<<' '<<v[0]<<' '<<v[1]<<' '<<v[2]<<' '<<v[3];
            }
        }
        cout<<'\n';
    }
    cout.flush();
}

int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    try{
        U little=1;
        check(*reinterpret_cast<unsigned char*>(&little)==1,"requires little-endian input");
        int limit=number(1,65535),loci=number(1,1005);
        vector<bool> refs(limit+1);
        for(int k=number(1,limit);k>0;--k){
            int u=number(1,limit);check(!refs[u],"repeated registration");refs[u]=true;
        }
        vector<Tree> trees;
        for(int j=0;j<loci;++j){string s;check(bool(cin>>s),"missing tree");trees.emplace_back(s,limit,refs);}
        Field work(limit);
        int w;
        while(cin>>w){
            check(w>0 && w<=1530,"invalid width");
            block(trees,refs,work,w,number(0,1),limit);
        }
    }catch(exception &e){cerr<<e.what()<<'\n';return 2;}
}
