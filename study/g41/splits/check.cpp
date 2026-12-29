// Check paired quartet counts by exact integer inequalities, never by vote ratios.
// Each panel stream is already matched to its independently recomputed ledger.
#include <array>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>

using namespace std;
using U = uint64_t;
using Cell = array<U,5>;
static_assert(sizeof(Cell)==40);

void require(bool ok) {
    if (!ok) throw runtime_error("invalid paired quartets");
}

U total(const Cell &c) {
    return c[1]+c[2]+c[3]+c[4];
}

struct Stats {
    U n=0, left=0, right=0, lost_coverage=0, gained_coverage=0, different=0;
    U up_u=0, down_u=0, down_a=0, down_b=0, down_c=0;
    U left_choices=0, right_choices=0, u_before=0, u_after=0;
    U errors=0, first_block=0, first_unit=0;

    // mode 0: no support for a monotonicity claim
    // mode 1: same leaves, split subset
    // mode 2: strict leaf subset, identical splits after restriction
    // mode 3: strict leaf subset, split subset after restriction
    void check(const Cell &a, const Cell &b, int mode, int block, int unit) {
        ++n;
        U orig=total(a), final=total(b);
        left+=orig>0; right+=final>0;
        lost_coverage+=orig && !final;
        gained_coverage+=!orig && final;
        left_choices+=orig; right_choices+=final;
        different+=a[0]!=b[0];
        up_u+=b[4]>a[4]; down_u+=b[4]<a[4];
        down_a+=b[1]<a[1]; down_b+=b[2]<a[2]; down_c+=b[3]<a[3];
        u_before+=a[4]; u_after+=b[4];
        if (!mode) return;
        bool ok = b[1]<=a[1] && b[2]<=a[2] && b[3]<=a[3];
        if (mode==1) {
            ok = ok && a[0]==b[0] && b[4]>=a[4] &&
                b[4]-a[4] == (a[1]-b[1])+(a[2]-b[2])+(a[3]-b[3]);
        } else {
            for (int i=0;i<4;++i)
                ok = ok && ((b[0]>>(16*i))&65535)<=((a[0]>>(16*i))&65535);
            // Leaf loss may remove U. Demand monotone U only if the
            // projected edge set is identical or our leaf choices coincide.
            if (mode==2) ok = ok && b[4]<=a[4];
            if (a[0]==b[0]) ok = ok && b[4]>=a[4] && orig==final;
        }
        if (!ok && ++errors==1) {
            first_block=block;
            first_unit=unit;
        }
    }
    void emit() const {
        for (U x : {n,left,right,lost_coverage,gained_coverage,different,up_u,down_u,
                    down_a,down_b,down_c,left_choices,right_choices,u_before,u_after,
                    errors,first_block,first_unit})
            printf("%llu ", static_cast<unsigned long long>(x));
        putchar('\n');
    }
};

struct Test {
    int before, after;
    vector<int> modes;
    array<vector<Stats>,2> columns;
};

int main() {
    const U little=1;
    require(*reinterpret_cast<const unsigned char*>(&little)==1);
    int np,nl,nt;
    require(scanf("%d%d%d",&np,&nl,&nt)==3 && np>1 && np<6 && nl>0 && nl<=1005 && nt>0 && nt<10);
    vector<Test> tests(nt);
    for (auto &t:tests) {
        require(scanf("%d%d",&t.before,&t.after)==2 && t.before>=0 && t.before<np &&
                t.after>=0 && t.after<np && t.before!=t.after);
        t.modes.resize(nl);
        for (int &v:t.modes) require(scanf("%d",&v)==1 && v>=0 && v<=3);
        for (auto &axis:t.columns) axis.resize(nl);
    }
    int m,inside,block=0;
    vector<vector<Cell>> panel(np);
    while(scanf("%d",&m)==1) {
        require(m>0 && m<=1530 && scanf("%d",&inside)==1 && (inside==0||inside==1) && getchar()=='\n');
        ++block;
        int size=m*nl;
        for (auto &data:panel) {
            data.resize(size);
            require(fread(data.data(), sizeof(Cell), size, stdin)==size_t(size));
        }
        for (auto &t:tests) {
            const auto &a=panel[t.before], &b=panel[t.after];
            for (int i=0;i<nl;++i) {
                Stats &s=t.columns[inside][i];
                for(int j=0;j<m;++j)
                    s.check(a[i*m+j],b[i*m+j],t.modes[i],block,j+1);
            }
        }
    }
    require(feof(stdin));
    for (const auto &t:tests)
        for (const auto &col:t.columns)
            for (const auto &s:col) s.emit();
    require(fflush(stdout)==0);
}
