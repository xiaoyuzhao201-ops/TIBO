#pragma once
#include "gene_tree.hpp"

struct Record {
    uint16_t a,b,c,d;
    U ab,ac,bc;
};
static_assert(sizeof(Record) == 32);

struct Reference {
    vector<Node> n;
    vector<int> row;
    int bound=0, length=0, edges=0;
    vector<int> rank;
    explicit Reference(bool remap=false,int minimum_length=5) {
        require(bool(cin>>bound>>length) && bound>=3 && bound<=32768 &&
                length>=minimum_length && length<=bound*2-1,"bad input dimensions");
        rank.resize(bound+1);
        n.resize(length+1);
        row.resize(length+1,-1);
        int ntips=0,last=0;
        for (int i=1;i<=length;++i) {
            int p,t;
            require(bool(cin>>p>>t) && p<i && (i==1 ? p==0 : p>=1) &&
                    t>=0 && t<=bound,"invalid reference vertex");
            while (last>p) last=n[last].parent;
            require(last==p,"vertices must be in preorder");
            n[i].parent=p;
            n[p].append(i);
            if (t) {
                ++ntips;
                require(!rank[t] && (remap || t==ntips), "repeated or nonsequential terminal");
                rank[t]=ntips;
                n[i].tip=ntips;
                n[i].size=1;
            } else if (p) {
                row[i]=edges++;
            }
            last=i;
        }
        for (int id=1;id<=bound;++id) if (!rank[id]) rank[id]=++ntips;
        for (int i=length;i>0;--i) {
            require(n[i].degree==(n[i].tip?0:2),"reference is not binary");
            n[n[i].parent].size+=n[i].size;
            // Internal vertices store the right endpoint of the tip interval.
            if (n[i].degree) n[i].tip=n[n[i].child[1]].tip;
        }
    }
};

struct Colour {
    int a=0,b=0,c=0;
    int sum() const {return a+b+c;}
    Colour &operator+=(const Colour &y) {
        a+=y.a; b+=y.b; c+=y.c;
        return *this;
    }
    Colour operator-(const Colour &y) const {return {a-y.a,b-y.b,c-y.c};}
};

struct Frame {
    int v;
    Colour sum,part[3];
    explicit Frame(int x, Colour init={}):v(x),sum(init){}
    int attach(const Gene &g, int u, Colour val) {
        const Node &p=g.n[v];
        int dir=(u>=p.child[1])+(p.degree==3 && u>=p.child[2]);
        require(part[dir].sum()==0,"duplicate virtual edge");
        part[dir]=val;
        sum+=val;
        return p.child[dir];
    }
    void count(const Gene &g, Record &r) {
        const Node &p=g.n[v];
        if (!p.degree) return;
        int outside[3];
        for (int i=0;i<p.degree;++i)
            outside[i]=g.n[p.child[i]].size-part[i].sum();
        if (p.degree==2) {
            part[2]=Colour{r.a,r.b,r.c}-sum;
            outside[2]=g.total-p.size-part[2].sum();
        }
        // The median of a selected A,B,C triple is unique. D lies in
        // one of its three incident directions, paired with that colour.
        for (int i=0;i<3;++i) if (outside[i]) {
            const auto &x=part[i],&y=part[(i+1)%3],&z=part[(i+2)%3];
            U d=outside[i];
            r.ab+=d*x.c*(y.a*z.b+y.b*z.a);
            r.ac+=d*x.b*(y.a*z.c+y.c*z.a);
            r.bc+=d*x.a*(y.b*z.c+y.c*z.b);
        }
    }
};

// Compress paths lacking selected A,B,C splits. O(K) stack operations on
// K sorted leaves. Physical descendant counts retain every omitted D leaf.
template<class Vertex,class Path>
void traverse(const Gene &g,const vector<int> &leaves,
              int alo,int ahi,int bhi,vector<Frame> &stack,Vertex hit,Path path) {
    stack.clear();
    int prev=0;
    auto collapse=[&] {
        Frame &top=stack.back();
        hit(top);
        int w=stack[stack.size()-2].attach(g,top.v,top.sum);
        path(w,top.v,top.sum);
        stack.pop_back();
    };
    for (int y:leaves) {
        if (prev) {
            int z=g.lca(prev,y);
            while (stack.size()>1 && g.n[stack[stack.size()-2].v].depth>=g.n[z].depth)
                collapse();
            if (stack.back().v!=z) {
                Frame old=stack.back();
                hit(old);
                stack.back()=Frame(z);
                int w=stack.back().attach(g,old.v,old.sum);
                path(w,old.v,old.sum);
            }
        }
        int label=g.n[y].tip;
        Colour colour=(label<alo || label>bhi) ? Colour{0,0,1} :
                      (label<=ahi ? Colour{1,0,0}:Colour{0,1,0});
        stack.emplace_back(y,colour);
        prev=y;
    }
    while (stack.size()>1) collapse();
    hit(stack.back());
}

void score(const Gene &g,const vector<int> &leaves,
           int alo,int ahi,int bhi,Record &r,vector<Frame> &stack) {
    traverse(g,leaves,alo,ahi,bhi,stack,[&](Frame &v){v.count(g,r);},[](int,int,Colour){});
    Colour sum=stack.back().sum;
    require(sum.a==r.a && sum.b==r.b && sum.c==r.c,"side accounting");
    require(r.ab+r.ac+r.bc==U(r.a)*r.b*r.c*r.d,"quartet partition");
}

template<class Visit>
vector<Record> calculate(const Reference &ref,const Gene &g,Visit visit,bool local=true) {
    vector<Record> out(ref.edges);
    vector<vector<int>> present(ref.length+1);
    vector<int> counts(ref.length+1);
    vector<Frame> stack;
    for (int i=ref.length;i>0;--i) {
        const Node &p=ref.n[i];
        auto &v=present[i];
        if (!p.degree) {
            if (g.at[p.tip]) v.push_back(g.at[p.tip]);
        } else {
            auto &x=present[p.child[0]],&y=present[p.child[1]];
            v.resize(x.size()+y.size());
            merge(x.begin(),x.end(),y.begin(),y.end(),v.begin());
            vector<int>().swap(x);
            vector<int>().swap(y);
            visit(p,v,counts,stack);
            if (local) for (int j=0;j<2;++j) {
                int k=p.child[j];
                const Node &t=ref.n[k];
                if (!t.degree) continue;
                int a=t.child[0],b=t.child[1],c=p.child[1-j];
                Record &r=out[ref.row[k]];
                r.a=counts[a]; r.b=counts[b]; r.c=counts[c]; r.d=g.total-v.size();
                if (r.a && r.b && r.c && r.d)
                    score(g,v,ref.n[a].tip-ref.n[a].size+1,ref.n[a].tip,t.tip,r,stack);
            }
        }
        counts[i]=int(v.size());
    }
    return out;
}

