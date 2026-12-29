// Post hoc G50. At each marker, exchanging two labels in the same
// reference role is an involution of the *ordered* observed quartets.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;
using U=uint64_t;
using Mass=array<U,4>;
struct Cell { array<uint16_t,4> n; Mass v; };
static_assert(sizeof(Cell)==40);
void require(bool ok) {
    if(!ok) throw runtime_error("G50 paired-label audit failed");
}
void add(Mass &target,const Mass &v) {
    for(int j=0;j<4;++j) target[j]+=v[j];
}
struct Count {
    Mass total{};
    int measured=0,checked=0,omitted=0;
    void audit(const Mass &v,int fixed,bool complete) {
        if(!accumulate(v.begin(),v.end(),U(0))) return;
        ++measured;
        if(!complete) {++omitted; return;}
        require(v[(fixed+1)%3]==v[(fixed+2)%3] && v[fixed]%2==0 && v[3]%2==0);
        ++checked;
        add(total,v);
    }
    void emit()const {
        cout<<measured<<' '<<checked<<' '<<omitted;
        for(U x:total) cout<<' '<<x;
        cout<<'\n';
    }
};

int main() try {
    ios::sync_with_stdio(false);cin.tie(nullptr);
    U little=1;
    require(*reinterpret_cast<unsigned char*>(&little)==1);
    int width,loci,inner;
    char text[8193];
    while(scanf("%d%d%d%8192s",&width,&loci,&inner,text)==4) {
        string labels(text);
        require(width>0 && width<=8124 && loci>0 && loci<=1005 &&
                (inner==0||inner==1) && int(labels.size())==width && getchar()=='\n');
        int nouter=0;
        vector<int> role;
        for(char c:labels) {
            int j=int(string("LRCD").find(c));
            require(j>=0 && j<4);
            role.push_back(j);
        }
        vector<Cell> row(width);
        Count result[3]{};
        for(int i=0;i<loci;++i) {
            require(fread(row.data(),sizeof(Cell),width,stdin)==size_t(width));
            int bins[4]{};
            for(int j=0;j<width;++j) {
                int e=row[j].n[2*inner];
                require(e<=1);
                bins[role[j]]+=e;
            }
            if(!inner) nouter=row[0].n[3]+int(role[0]==3 && row[0].n[0]);
            require(inner || nouter>=bins[3]);
            Mass contribution[3]{};
            for(int j=0;j<width;++j) {
                auto &v=row[j];
                int e=v.n[2*inner],z=role[j];
                U n=1;
                for(U x:v.n) n*=x;
                require(n==accumulate(v.v.begin(),v.v.end(),U(0)));
                if(inner) {
                    require(v.n[0]+(z==0 && e)==bins[0] && v.n[1]+(z==1 && e)==bins[1]
                            && v.n[3]+(z==2 && e)==bins[2]);
                    if(z<3) add(contribution[(z+1)%3],v.v);  // L=B, R=C, C=A
                } else {
                    require(v.n[1]+(z<2 && e)==bins[0]+bins[1] && v.n[2]+(z==2 && e)==bins[2]
                            && v.n[3]+(z==3 && e)==nouter);
                    add(contribution[z<2?0:z-1],v.v);
                }
            }
            for(int j=0;j<3;++j) result[j].audit(contribution[j],j,inner||j!=2||nouter==bins[3]);
        }
        for(auto &item:result) item.emit();
        cout.flush();
    }
    require(feof(stdin) && !ferror(stdin));
    return 0;
} catch(const exception& e) {
    cerr<<e.what()<<'\n';
    return 1;
}
