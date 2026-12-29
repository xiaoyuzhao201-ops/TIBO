// G50 independent paired grader. Bound the normalized masses by two
// adjacent multiples of 2^-28. Python resolves any open decision exactly.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace std;
using U=uint64_t;
using Cell=array<U,5>;
static_assert(sizeof(Cell)==40);
constexpr U SCALE=U(1)<<28;

static void need(bool ok) {
    if (!ok) throw runtime_error("invalid G50 cell or order");
}

struct Grade {
    int n=0;
    array<U,3> lo{},hi{},top_lo{},top_hi{};
    void add(const Cell &v,U total) {
        ++n;
        for (int k=0;k<3;++k) {
            U x=SCALE*v[k+1],a=x/total,b=a+(x%total!=0);
            lo[k]+=a; hi[k]+=b;
            top_lo[k]=max(top_lo[k],a);
            top_hi[k]=max(top_hi[k],b);
        }
    }
    char result() const {
        if (n<2) return n ? 'S':'M';
        char answer='-';
        U target=(SCALE/2)*(n-1);
        for (int k=0;k<3;++k) {
            if (lo[k]-top_lo[k]>target) return "ABC"[k];
            if (hi[k]-top_hi[k]>target) answer='?';
        }
        return answer;
    }
    void emit() const {
        putchar(n&255);
        putchar(n>>8);
        putchar(result());
    }
};

struct Profile {
    array<Grade,3> parts{};
    void add(const Cell &v,int i,U total) {
        parts[0].add(v,total);
        parts[1+i%2].add(v,total);
    }
};

static U total(const Cell &v) {
    U n=1;
    for (int k=0;k<4;++k) n*=(v[0]>>(16*k))&65535;
    need(n<=numeric_limits<U>::max()/SCALE);
    for (int k=1;k<=4;++k) need(v[k]<=n);
    need(v[1]+v[2]+v[3]+v[4]==n);
    return n;
}

int main() {
    try {
        U test=1;
        need(*reinterpret_cast<unsigned char*>(&test)==1);
        int units,loci;
        while (scanf("%d",&units)==1) {
            need(scanf("%d",&loci)==1 && getchar()=='\n');
            need(units>0 && units<=10000 && loci>0 && loci<=1005);
            vector<Cell> outer(units*loci),inner(units);
            vector<array<Profile,4>> summaries(units);
            need(fread(outer.data(),sizeof(Cell),outer.size(),stdin)==outer.size());
            for (int i=0;i<loci;++i) {
                need(fread(inner.data(),sizeof(Cell),units,stdin)==size_t(units));
                for (int j=0;j<units;++j) {
                    const Cell &o=outer[i*units+j], &m=inner[j];
                    U e=o[0]&65535;
                    need(e<=1 && e==((m[0]>>32)&65535));
                    need(((o[0]>>16)&65535)==(m[0]&65535)+((m[0]>>16)&65535));
                    need(((o[0]>>32)&65535)==m[0]>>48);
                    U a=total(o),b=total(m);
                    auto &out=summaries[j];
                    if (a) out[0].add(o,i,a);
                    if (b) out[1].add(m,i,b);
                    if (a && b) {
                        out[2].add(o,i,a);
                        out[3].add(m,i,b);
                    }
                }
            }
            for (const auto &unit:summaries)
                for (const auto &series:unit)
                    for (const Grade &g:series.parts) g.emit();
            need(!fflush(stdout));
        }
        need(feof(stdin));
    } catch (const exception &e) {
        fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
