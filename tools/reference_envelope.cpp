// G54. Certified simultaneous bounds for deleting any reference from one role.
// All lower quotients rounded down, upper quotients up. The sum after
// discarding the maximal coordinate is increasing in every coordinate.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using U=uint64_t;
constexpr U SCALE=U(1)<<28;
struct Cell{uint16_t sizes[4]; U votes[4];};
static_assert(sizeof(Cell)==40);
void check(bool x){if(!x) throw runtime_error("invalid G54 bounds");}
struct Margin {
    U sum=0,best=0;
    void push(U x){ sum+=x; best=max(best,x); }
    U value() const { return sum-best; }
};
struct Envelope {
    int n=0;
    Margin low[3],high[3];
    void add(const Cell &c,U t,U lost){
        ++n;
        U nleft=t-lost;
        for(int j=0;j<3;++j){
            U v=c.votes[j];
            U a=max(v,lost)-lost;
            U b=min(v,nleft);
            low[j].push(a*SCALE/nleft);
            high[j].push((b*SCALE+nleft-1)/nleft);
        }
    }
    char grade()const{
        if(n<2) return n ? '1' : '0';
        U limit=(SCALE/2)*(n-1);
        char v='M';
        for(int j=0;j<3;++j){
            if(low[j].value()>limit) return "ABC"[j];
            if(high[j].value()>limit) v='?';
        }
        return v;
    }
};

int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int w,k,q;
    try{
        U little=1;
        check(*reinterpret_cast<unsigned char*>(&little)==1);
        while(cin>>w>>k>>q){
            check(cin.get()=='\n' && w>0 && w<=1530 && k>0 && k<=1005 && (q==0||q==1));
            vector<Cell> cells(w*k);
            check(bool(cin.read(reinterpret_cast<char*>(cells.data()),cells.size()*sizeof(Cell))));
            // Roles are in column order after the focal has been removed.
            int roles[]={q ? 0:1,q ? 1:2,3};
            for(int col=0;col<w;++col){
                Envelope env[3][3]{};
                int isolated[3]{};
                for(int j=0;j<k;++j){
                    const auto &c=cells[j*w+col];
                    U t=c.sizes[2*q];
                    check(t<=1);
                    for(int r: roles){check(c.sizes[r]<=8124); t*=c.sizes[r];}
                    check(t<=(U(-1)/(SCALE+1)));
                    U v=0;
                    for(auto a:c.votes){check(a<=t);v+=a;}
                    check(v==t);
                    if(!t) continue;
                    for(int h=0;h<3;++h){
                        int m=c.sizes[roles[h]];
                        isolated[h]+=m==1;
                        // The sole leaf will be evaluated separately.
                        U lost=m==1 ? 0 : t/m;
                        env[h][0].add(c,t,lost);
                        env[h][1+j%2].add(c,t,lost);
                    }
                }
                cout<<env[0][0].n<<' '<<env[0][1].n;
                for(int h=0;h<3;++h){
                    cout<<' '<<isolated[h]<<' ';
                    for(auto &test:env[h]) cout<<test.grade();
                }
                cout<<'\n';
            }
            cout.flush();
        }
    }catch(exception &e){cerr<<e.what()<<'\n';return 1;}
}
