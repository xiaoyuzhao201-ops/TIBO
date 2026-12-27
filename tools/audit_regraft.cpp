// Independent leaf insertion scores by rooted triplet agreement.
// Reads a fixed binary reference (outermost pair: tree, orientation leaf),
// then unrooted gene topologies. No production code or support values.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using namespace std;
using I = int64_t;
using Triple = array<int,3>;
using Scores = array<I,3>;

struct Node {
    int id=0, degree=0;
    array<int,3> adj{};
    void connect(int y) {
        assert(degree<3);
        adj[degree++]=y;
    }
};

struct Graph {
    vector<Node> nodes;
    vector<int> leaf;
    vector<int> order,begin,end,last;
    Graph(const string &s,int n):leaf(n+1) {
        nodes.emplace_back();
        int p=0;
        for(size_t j=0;j<s.size();j++) {
            if(s[j]==',' || s[j]==';' || s[j]=='x')continue;
            if(s[j]==')'){
                assert(p>0);
                end[p]=order.size();
                last[p]=int(nodes.size())-1;
                p=p==1?0:nodes[p].adj[0];
                continue;
            }
            int i=nodes.size();
            nodes.emplace_back();
            if(p){
                nodes[p].connect(i);
                nodes[i].connect(p);
            }
            begin.resize(i+1);end.resize(i+1);last.resize(i+1);
            begin[i]=order.size();
            if(s[j]=='('){p=i;continue;}
            int t=0;
            while(j<s.size() && s[j]>='0' && s[j]<='9')t=t*10+s[j++]-'0';
            j--;
            assert(t>0 && t<=n && !leaf[t]);
            leaf[t]=i;nodes[i].id=t;
            order.push_back(t);
            end[i]=order.size();last[i]=i;
        }
        assert(!p && s.back()==';');
        for(int i=1;i<int(nodes.size());i++)assert(nodes[i].degree==(nodes[i].id?1:3));
    }
};

struct Rooted {
    const Graph &g;
    vector<int> parent,size,visited;
    vector<array<int,2>> child;
    vector<int8_t> mark;
    int root;
    Triple total{};
    Scores weight{};

    Rooted(const Graph &gene,int x):g(gene),parent(g.nodes.size()),size(g.nodes.size()),
            child(g.nodes.size()),mark(g.nodes.size(),-1) {
        // Remove x and direct all remaining edges away from its neighbour.
        int u=g.leaf[x];
        root=g.nodes[u].adj[0];
        orient(root,u);
        assert(size[root]+1==int(g.order.size()));
    }
    int orient(int v,int from) {
        parent[v]=(v==root?0:from);
        if(g.nodes[v].id)return size[v]=1;
        int count=0;
        for(int a:g.nodes[v].adj)if(a!=from) {
            child[v][count++]=a;
            size[v]+=orient(a,v);
        }
        assert(count==2);
        return size[v];
    }

    void tag(int i,int colour){
        if(!i || !size[i])return;
        total[colour]++;
        assert(mark[i]==-1);
        mark[i]=colour;
        visited.push_back(i);
        for(int p=parent[i];p && mark[p]==-1;p=parent[p]){
            mark[p]=2;
            visited.push_back(p);
        }
    }
    Triple solve(int v) {
        if(mark[v]==-1)return {0,0,size[v]};
        if(size[v]==1)return {int(mark[v]==0),int(mark[v]==1),0};
        auto l=solve(child[v][0]), r=solve(child[v][1]);
        Triple sub{l[0]+r[0],l[1]+r[1],l[2]+r[2]};
        // For each query-facing colour i, the other two must meet
        // here, and the member of i must lie outside this rooted clade.
        for(int i=0;i<3;i++){
            int j=(i+1)%3,k=(i+2)%3;
            weight[i]+=I(l[j]*r[k]+l[k]*r[j])*(total[i]-sub[i]);
        }
        return sub;
    }

    Scores at(const Graph &ref,int left,int right) {
        weight={};total={};
        for(int i=ref.begin[left];i<ref.end[left];i++)tag(g.leaf[ref.order[i]],0);
        for(int i=ref.begin[right];i<ref.end[right];i++)tag(g.leaf[ref.order[i]],1);
        total[2]=size[root]-total[0]-total[1];
        I count=I(total[0])*total[1]*total[2];
        if(count){
            auto observed=solve(root);
            assert(observed==total);
            assert(weight[0]+weight[1]+weight[2]==count);
        }
        for(int i:visited)mark[i]=-1;
        visited.clear();
        return weight;
    }

    vector<I> insertion(const Graph &ref) {
        int edges=int(ref.nodes.size())-1;
        vector<I> diff(edges+2);
        auto add=[&](int lo,int hi,I v){
            if(lo<=hi){diff[lo]+=v;diff[hi+1]-=v;}
        };
        I all=0;
        for(int i=1;i<=edges;i++)if(!ref.nodes[i].id){
            int a=ref.nodes[i].adj[i!=1],b=ref.nodes[i].adj[1+(i!=1)];
            assert(a==i+1 && b==ref.last[a]+1);
            auto s=at(ref,a,b);
            all+=s[0]+s[1]+s[2];
            // The root location determines which two arms descend here.
            add(a,ref.last[a],s[0]);
            add(b,ref.last[b],s[1]);
            add(1,i,s[2]);
            add(ref.last[b]+1,edges,s[2]);
        }
        I m=size[root];
        assert(all==m*(m-1)*(m-2)/6);
        for(int i=1;i<=edges;i++){
            diff[i]+=diff[i-1];
            assert(0<=diff[i] && diff[i]<=all);
        }
        return diff;
    }
};

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n,k;
    cin>>n>>k;
    vector<int> focus(k);
    for(auto &x:focus)cin>>x;
    string s;
    // Suppress the artificial outer root by joining the last orientation
    // leaf directly to the first internal vertex; preserve preorder IDs.
    cin>>s;
    assert(s[0]=='(' && s[1]=='(' && s.back()==';');
    auto stop=s.rfind("),");
    assert(stop!=string::npos);
    s.erase(stop,1);s.erase(0,1);
    Graph ref(s,n);
    assert(int(ref.order.size())==n);
    int edges=2*n-3; // ordinal of final orientation leaf is edges+1
    int locus;
    while(cin>>locus>>s){
        Graph g(s,n);
        for(int x:focus)if(g.leaf[x]){
            Rooted tree(g,x);
            auto absolute=tree.insertion(ref);
            I header[3]={locus,x,I(g.order.size())};
            cout.write(reinterpret_cast<char*>(header),sizeof(header));
            cout.write(reinterpret_cast<char*>(&absolute[1]),edges*sizeof(I));
        }
    }
    assert(cin.eof() && cout.good());
}
