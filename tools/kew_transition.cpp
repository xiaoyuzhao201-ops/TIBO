// Ordered quartet transitions between two published numeric trees.
// The variable colour is indexed in both DFS orders. A branch incident on
// a triple median is a leaf interval or the complement of one. Intersect
// two such regions using a range-count query on the recorded tip pairs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Quartet = array<int,4>;
using Plan = array<vector<int>,4>;
using Counts = array<int64_t,16>;
static void require(bool ok,const char *what) {
    if(!ok) throw runtime_error(what);
}
static int number(int low,int high) {
    int x;
    require(bool(cin>>x) && low<=x && x<=high,"out-of-range input");
    return x;
}

struct Branch {
    int lo, hi;
    bool inverse;
    int count(int n) const {return inverse ? n-(hi-lo) : hi-lo;}
    bool has(int pos) const {return (lo<=pos && pos<hi)!=inverse;}
};

struct Tree {
    static constexpr int levels=17;
    struct Node {
        int left, right, depth;
        array<int,levels> up;
    };
    vector<Node> nodes;
    vector<int> by, rank;
    int size=0;
    explicit Tree(int max_id): by(max_id+1,-1) {}

    void parse(const string& s){
        fill(by.begin(),by.end(),-1);
        size=0;
        nodes.clear();
        require(s.size()>3 && s[0]=='(' && s.back()==';',"numeric tree expected");
        int p=-1;
        bool expect=true;
        for(size_t j=0;j+1<s.size();){
            char ch=s[j++];
            if(expect){
                int id=int(nodes.size());
                require((p>=0 || id==0) && id<(1<<levels),"invalid nesting");
                Node a{};
                a.depth=p<0 ? 0 : nodes[p].depth+1;
                a.left=size;
                a.up[0]=p<0 ? id : p;
                for(int k=1;k<levels;k++) a.up[k]=p<0 ? id : nodes[a.up[k-1]].up[k-1];
                if(ch=='('){
                    nodes.push_back(a);p=id;
                }else{
                    require(ch>='0' && ch<='9',"missing sample");
                    int label=ch-'0';
                    while(j+1<s.size() && s[j]>='0' && s[j]<='9'){
                        require(label<=int(by.size()),"tip too large");
                        label=10*label+s[j++]-'0';
                    }
                    require(label>=1 && label<int(by.size()) && by[label]<0,"invalid or repeated sample");
                    a.right=++size;
                    by[label]=id;
                    nodes.push_back(a);
                    expect=false;
                }
            }else if(ch==')'){
                require(p>=0 && size-nodes[p].left>=2,"invalid internal node");
                nodes[p].right=size;
                p=p==0 ? -1 : nodes[p].up[0];
            }else{
                require(ch==',' && p>=0,"missing comma");
                expect=true;
            }
        }
        require(!expect && p<0 && nodes[0].right==size,"incomplete tree");
    }
    int pos(int i) const {return nodes[by[i]].left;}
    bool contains(int v,int w) const {
        return nodes[v].left<=nodes[w].left && nodes[w].right<=nodes[v].right;
    }
    int common(int x,int y) const {
        for(int k=levels-1;k>=0;--k){
            int u=nodes[x].up[k];
            if(!contains(u,y))x=u;
        }
        return nodes[x].up[0];
    }
    Branch side(int m,int tip) const {
        bool beyond=!contains(m,tip);
        int v=m;
        if(!beyond){
            int d=nodes[tip].depth-nodes[m].depth-1;
            require(d>=0,"tip as a median");
            v=tip;
            for(int k=0;d;d>>=1,++k) if(d&1) v=nodes[v].up[k];
        }
        return {rank[nodes[v].left],rank[nodes[v].right],beyond};
    }
    array<Branch,3> split(int x,int y,int z) const {
        int best=common(x,y);
        for(int i:{common(x,z),common(y,z)})if(nodes[i].depth>nodes[best].depth)best=i;
        return {side(best,x),side(best,y),side(best,z)};
    }
    void prepare(const vector<int>& variable,const vector<int>& id){
        rank.assign(size+1,0);
        for(int a:variable)++rank[pos(id[a])+1];
        partial_sum(rank.begin(),rank.end(),rank.begin());
    }
};

// Wavelet matrix on the permutation mapping DFS positions restricted to
// the variable colour. No estimate of branch length or divergence time.
struct Ranges {
    int n, bits;
    vector<vector<int>> prefix;
    vector<int> offset;

    Ranges(Tree& a,Tree& b,const vector<int>& variable,const vector<int>& link):n(variable.size()){
        vector<int> data(n),scratch(n);
        for(int i:variable)data[a.rank[a.pos(i)]]=b.rank[b.pos(link[i])];
        bits=0;
        while((1<<bits)<n)++bits;
        prefix.resize(bits);
        offset.resize(bits);
        for(int k=bits-1;k>=0;--k){
            auto& row=prefix[k];
            row.resize(n+1);
            for(int i=0;i<n;++i)row[i+1]=row[i]+((data[i]>>k)&1);
            int u=0,v=offset[k]=n-row[n];
            for(int x:data)scratch[(x>>k)&1 ? v++:u++]=x;
            data.swap(scratch);
        }
    }
    int before(int lo,int hi,int cut) const {
        if(!cut)return 0;
        if(cut==n)return hi-lo;
        int answer=0;
        for(int k=bits-1;k>=0 && lo<hi;--k){
            int u=prefix[k][lo],v=prefix[k][hi];
            if((cut>>k)&1){
                answer+=(hi-v)-(lo-u);
                lo=u+offset[k]; hi=v+offset[k];
            }else{
                lo-=u;hi-=v;
            }
        }
        return answer;
    }
    int both(const Branch& a,const Branch& b) const {
        int cell=before(a.lo,a.hi,b.hi)-before(a.lo,a.hi,b.lo);
        if(a.inverse)cell=b.hi-b.lo-cell;
        if(b.inverse)cell=a.count(n)-cell;
        return cell;
    }
};

struct Result {
    Counts counts{};
    Quartet first{};
    int row=-1,column=-1;
};

static Result calculate(Tree& a,Tree& b,const vector<int>& link,const vector<int>& self,
                        const Plan& q,bool witness){
    Result answer;
    int main=0;
    for(int c=0;c<4;c++){
        if(q[c].empty())return answer;
        if(q[c].size()>q[main].size())main=c;
    }
    const auto& variable=q[main];
    a.prepare(variable,self); b.prepare(variable,link);
    Ranges sampler(a,b,variable,link);
    int n=int(variable.size());
    Quartet t{};
    // Pairing main with main XOR j recovers the original direction j-1
    // for any choice of the largest colour.
    for(int u:q[main^1])for(int v:q[main^2])for(int w:q[main^3]){
        auto left=a.split(a.by[u],a.by[v],a.by[w]);
        auto right=b.split(b.by[link[u]],b.by[link[v]],b.by[link[w]]);
        int rem=n;
        bool switched=false;
        int columns[3];
        for(int j=0;j<3;j++)columns[j]=right[j].count(n);
        for(int i=0;i<3;i++){
            int rows=left[i].count(n);
            if(!rows)continue;
            int rest=rows;
            for(int j=0;j<3 && rest;j++){
                if(!columns[j])continue;
                int y=right[j].count(n);
                int cell=rows==n ? y : y==n ? rows : sampler.both(left[i],right[j]);
                require(cell>=0 && cell<=columns[j] && cell<=rest,"invalid overlap");
                answer.counts[4*i+j]+=cell;
                columns[j]-=cell;
                rest-=cell;
                if(cell && i!=j)switched=true;
            }
            answer.counts[4*i+3]+=rest;
            rem-=rows;
        }
        for(int j=0;j<3;j++) {
            rem-=columns[j];
            answer.counts[12+j]+=columns[j];
        }
        require(rem>=0,"negative unresolved count");
        answer.counts[15]+=rem;
        if(witness && switched){
            t[main^1]=u;t[main^2]=v;t[main^3]=w;
            for(int d:variable){
                t[main]=d;
                if(answer.first[0] && !(t<answer.first)) break;
                int x=3,y=3;
                for(int j=0;j<3;j++){
                    if(left[j].has(a.rank[a.pos(d)]))x=j;
                    if(right[j].has(b.rank[b.pos(link[d])]))y=j;
                }
                if(x!=y && x<3 && y<3){
                    answer.first=t;answer.row=x;answer.column=y;
                    break;
                }
            }
        }
    }
    return answer;
}

static void run(){
    int limit=number(4,32000),right=number(4,32000);
    int n=number(4,min(limit,right)),k=number(1,50000),loci=number(1,4000);
    vector<int> link(limit+1),self(limit+1),seen(right+1,0);
    for(int j=0;j<n;j++){
        int a=number(1,limit),b=number(1,right);
        require(!link[a] && !seen[b],"non-bijective link");
        link[a]=b;seen[b]=a;self[a]=a;
    }
    vector<Plan> plans(k);
    vector<bool> found(k,false);
    for(auto& plan:plans){
        vector<int> used(limit+1);
        for(auto& arm:plan){
            arm.resize(number(1,n));
            int prev=0;
            for(auto& key:arm){
                key=number(1,limit);
                require(link[key] && !used[key] && prev<key,"invalid arm");
                used[key]=1;
                prev=key;
            }
        }
    }
    Tree a(limit),b(right);
    for(int t=0;t<loci;t++){
        string s,r;
        require(bool(cin>>s>>r),"missing locus");
        a.parse(s);b.parse(r);
        for(int i=0;i<k;i++){
            Plan q;
            cout<<t<<" "<<i;
            for(int z=0;z<4;z++){
                for(int key:plans[i][z]){
                    if(a.by[key]>=0 && b.by[link[key]]>=0)q[z].push_back(key);
                }
                cout<<" "<<q[z].size();
            }
            auto result=calculate(a,b,link,self,q,!found[i]);
            if(result.first[0])found[i]=true;
            for(auto c:result.counts)cout<<" "<<c;
            for(int x:result.first)cout<<" "<<x;
            cout<<" "<<result.row<<" "<<result.column<<"\n";
        }
    }
    string leftover;
    require(!(cin>>leftover) && cin.eof() && bool(cout),"incomplete I/O");
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    try {run();return 0;}
    catch(const exception& e){cerr<<e.what()<<"\n";return 2;}
}
