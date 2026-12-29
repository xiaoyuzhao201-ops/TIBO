// G53. Direct every numerical topology away from the single Z leaf.
// Count triples by their first common vertex, without resolving any vertex.
#include "tricolor.hpp"

using namespace tricolor;
constexpr int limit = 100000;
enum { X=1,Y0,Y1,Y2,Z,C,D0,DR };
struct Entry { int colour=0, peer=0, runs=0; };
using Map = std::vector<Entry>;
using Bin = std::array<Int,8>; // X, all Y, y0, y1, y2, C, D0, D
struct Oriented {
    const RawTree& t;
    std::vector<int> order, above;
    bool nz;
    Oriented(const RawTree& tree,int z): t(tree), above(t.tip.size()), nz(t.leaf[z]>=0) {
        if (t.tip.empty()) return;
        int root=nz?t.leaf[z]:0;
        order.push_back(root);
        above[root]=-1;
        for (size_t i=0;i<order.size();++i) {
            int v=order[i];
            t.adjacent(v,[&](int j){
                if(j!=above[v]) {
                    above[j]=v;
                    order.push_back(j);
                }
            });
        }
        check(order.size()==t.tip.size(),"orientation");
    }

    void count(const Map& m,const RawTree& partner,int scope) const {
        std::vector<Bin> bins(t.tip.size());
        const bool has_z=nz && (scope<3||partner.leaf[m[t.tip[order[0]]].peer]>=0);
        I3 answer[4][3]{};
        for (auto it=order.rbegin();it!=order.rend();++it) {
            int v=*it;
            auto& b=bins[v];
            const Entry& r=m[t.tip[v]];
            if (r.colour && (!scope||r.peer) && ((scope!=2 && scope!=4)||r.runs)
                && (scope<3||partner.leaf[r.peer]>=0)) {
                switch (r.colour) {
                    case X: ++b[0]; break;
                    case Y0: case Y1: case Y2: ++b[1]; ++b[2+r.colour-Y0]; break;
                    case Z: break;
                    case C: ++b[5]; break;
                    case D0: ++b[6]; ++b[7]; break;
                    case DR: ++b[7]; break;
                }
            }
            if(above[v]>=0)
                for(int k=0;k<8;++k) bins[above[v]][k]+=b[k];
        }
        // For A the X and Y tips must occupy one child of v, and W
        // another. Three distinct children at v give U, never A/B/C.
        if(has_z) for (int j:order) {
            if(above[j]<0) continue;
            const auto &b=bins[j], &p=bins[above[j]];
            if(!b[0] && !b[1]) continue;
            for(int a=0;a<4;++a) for(int w=0;w<3;++w) {
                auto& v=answer[a][w];
                v[0]+=b[0]*b[1+a]*(p[5+w]-b[5+w]);
                v[1]+=b[1+a]*b[5+w]*(p[0]-b[0]);
                v[2]+=b[0]*b[5+w]*(p[1+a]-b[1+a]);
            }
        }
        Bin b=order.empty()?Bin{}:bins[order[0]];
        for(int a=0;a<4;++a) for(int w=0;w<3;++w) {
            const auto& v=answer[a][w];
            Int n=b[0]*b[a+1]*has_z*b[w+5];
            Int u=n-v[0]-v[1]-v[2];
            check(u>=0,"resolved excess");
            std::cout<<b[0]<<' '<<b[1+a]<<' '<<has_z<<' '<<b[5+w]<<' '
                     <<v[0]<<' '<<v[1]<<' '<<v[2]<<' '<<u<<'\n';
        }
    }
};
int main(int argc,char** argv) try {
    const bool edge=argc==2 && std::string(argv[1])=="--g10";
    check(argc==1||edge,"unexpected option");
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n=number(1,limit), loci=number(1,10000), kz=0, zz=0;
    Map k(limit+1),z(limit+1);
    for(int i=0;i<n;++i) {
        int a=number(1,limit), b=number(0,limit), c=number(X,DR), r=number(0,1);
        check(!k[a].colour && !z[b].colour && (b||!r),"mapping collision");
        k[a]={c,b,r};
        if(b) z[b]={c,a,r};
        if(c==Z) { check(!kz && r,"Z must be unique and paired"); kz=a; zz=b; }
    }
    check(kz,"empty Z");
    for(int j=0;j<loci;++j) {
        RawTree k_tree,z_tree;
        std::string s;
        check(bool(std::cin>>s),"missing Kew");
        k_tree.read(s,limit);
        if(edge) {
            Oriented(k_tree,kz).count(k,z_tree,0);
            continue;
        }
        check(bool(std::cin>>s),"missing Z24");
        z_tree.read(s,limit);
        for(int tip:k_tree.tip) check(!tip||k[tip].colour||(20476<=tip&&tip<=20485),"unregistered Kew tip");
        {
            Oriented a(k_tree,kz), b(z_tree,zz);
            for(int i=0;i<5;++i) a.count(k,z_tree,i);
            for(int i=1;i<5;++i) b.count(z,k_tree,i);
        }
        for(int p=0;p<3;++p) {
            check(bool(std::cin>>s),"missing alternate");
            z_tree.read(s,limit);
            Oriented alt(z_tree,zz);
            for(int i=1;i<=2;++i) alt.count(z,k_tree,i);
        }
    }
    std::string extra;
    check(!(std::cin>>extra),"surplus tree input");
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 2;
}
