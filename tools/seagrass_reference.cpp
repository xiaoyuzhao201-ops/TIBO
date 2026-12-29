// G58. Direct a numerical tree away from the tested leaf e. Each group
// uses its own G10 sides. Run the same colour recursion before/after
// withholding reference t, on native coverage and on paired coverage.
#include "tricolor.hpp"

using namespace tricolor;
constexpr int MAX=30000;
struct Member {int role=0,peer=0;};

struct Oriented {
    const RawTree &tree;
    std::vector<int> order,parent;
    std::vector<std::array<Component,2>> dp;
    Oriented(const RawTree &t,int root):tree(t),parent(t.tip.size()),dp(t.tip.size()) {
        if(t.tip.empty()) return;
        int v=t.leaf[root];
        if(v<0) v=0;
        order.push_back(v);
        parent[v]=-1;
        for(size_t i=0;i<order.size();++i) {
            int k=order[i];
            tree.adjacent(k,[&](int j){
                if(j!=parent[k]) {
                    parent[j]=k;
                    order.push_back(j);
                }
            });
        }
        check(order.size()==tree.tip.size(),"tree coverage");
    }
    void compute(const std::vector<Member> &labels,int e,int other_e,int t,bool inner,
                 const RawTree *peer) {
        auto seen=[&](int tip,int partner) {
            return tip && tree.leaf[tip]>=0 && (!peer || peer->leaf[partner]>=0);
        };
        int active=seen(e,other_e);
        int present=seen(t,labels[t].peer);
        // Physical L,R,C,D map to direction slots C,L,R for I and A,C,D for O.
        constexpr int slot[2][5]={{-1,0,0,1,2},{-1,1,2,0,-1}};
        for(auto iter=order.rbegin();iter!=order.rend();++iter) {
            int v=*iter;
            std::array<Junction,2> sums{};
            tree.adjacent(v,[&](int k){
                if(k==parent[v]) return;
                for(int j=0;j<2;++j) sums[j].include(dp[k][j]);
            });
            int id=tree.tip[v];
            const auto &s=labels[id];
            int h=slot[inner][s.role];
            for(int j=0;j<2;++j) {
                auto &part=dp[v][j];
                part=sums[j].close();
                if(h>=0 && (!j||t!=id) && (!peer||peer->leaf[s.peer]>=0)) ++part.n[h];
            }
        }
        std::cout<<present;
        for(int j=0;j<2;++j) {
            auto root=order.empty()?Component{}:dp[order[0]][j];
            auto n=root.n;
            I4 sizes=inner?I4{n[1],n[2],active,n[0]}:I4{active,n[0],n[1],n[2]};
            for(auto x:sizes) std::cout<<' '<<x;
            for(auto v:(active?root.votes():I4{})) std::cout<<' '<<v;
        }
        std::cout<<'\n';
    }
};

struct Test {
    int e[2],t[2],inner;
    std::vector<Member> marks[2];
    Test() {
        inner=number(0,1);
        for(int j=0;j<2;++j) {
            e[j]=number(1,MAX);
            t[j]=number(0,MAX);
            marks[j].resize(MAX+1);
        }
        int n=number(0,MAX);
        for(int i=0;i<n;++i) {
            int x=number(1,MAX),y=number(1,MAX),r=number(1,4);
            check(!marks[0][x].role&&!marks[1][y].role&&x!=e[0]&&y!=e[1],"duplicate role");
            marks[0][x]={r,y}; marks[1][y]={r,x};
        }
        check((!t[0]&&!t[1])||(t[0]&&t[1]&&marks[0][t[0]].peer==t[1]),"unknown reference");
    }
};

int main() try {
    std::ios::sync_with_stdio(false); std::cin.tie(nullptr);
    int n=number(1,2000),w=number(1,100),both=number(0,1);
    std::vector<Test> tests(w);
    for(int j=0;j<n;++j) {
        RawTree tree[2];
        for(int i=0;i<=both;++i) {
            std::string s;
            check(bool(std::cin>>s),"missing tree");
            tree[i].read(s,MAX);
        }
        for(const auto &test:tests) for(int i=0;i<=both;++i) {
            Oriented t(tree[i],test.e[i]);
            for(int paired=0;paired<=both;++paired)
                t.compute(test.marks[i],test.e[i],test.e[1-i],test.t[i],test.inner,
                          paired?&tree[1-i]:nullptr);
        }
    }
    std::string tail;
    check(!(std::cin>>tail),"trailing input");
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
