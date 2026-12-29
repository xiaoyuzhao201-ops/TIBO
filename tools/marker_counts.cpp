// G47: regrade every measured single-marker deletion on the G40 integer tape.
// Each direction is bounded independently. Any unsettled profile is handed
// back to the exact Python implementation, including exact half-thresholds.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using U=uint64_t;
using Cell=array<U,5>;
static_assert(sizeof(Cell)==40);
constexpr U SCALE=U(1)<<28;

static void need(bool ok) {
    if (!ok) throw runtime_error("invalid G47 stream");
}

struct Bounds {
    U low=0,high=0;
};

struct Best {
    U sum=0,top=0,next=0;
    void add(U x) {
        sum+=x;
        if (x>=top) {
            next=top;
            top=x;
        } else next=max(next,x);
    }
    U retained(bool removing,U value) const {
        // Subtract the omitted locus, then the largest remaining share.
        return removing ? sum-value-(value==top ? next : top) : sum-top;
    }
};

struct Site {
    int position;
    array<Bounds,3> fraction;
};

struct Group {
    int n=0;
    array<Best,3> low{},high{};
    void add(const Site &s) {
        ++n;
        for (int d=0;d<3;++d) {
            low[d].add(s.fraction[d].low);
            high[d].add(s.fraction[d].high);
        }
    }
    char grade(const Site *remove=nullptr) const {
        int size=n-(remove!=nullptr);
        if (size<2) return size ? '1' : '0';
        U target=U(size-1)*(SCALE/2);
        bool uncertain=false;
        for (int d=0;d<3;++d) {
            Bounds f=remove ? remove->fraction[d] : Bounds{};
            if (low[d].retained(remove!=nullptr,f.low)>target) return "ABC"[d];
            if (high[d].retained(remove!=nullptr,f.high)>target) uncertain=true;
        }
        return uncertain ? '?' : 'M';
    }
};

static void measure(const vector<Cell> &cells,int units,int loci,int member,int q,vector<U> &coverage) {
    array<Group,3> groups{};
    vector<Site> seen;
    for (int i=0;i<loci;++i) {
        const auto &c=cells[i*units+member];
        U n=1;
        for (int j=0;j<4;++j) {
            U b=(c[0]>>(16*j))&65535;
            if (j==2*q) need(b<=1);
            n*=b;
        }
        need(n<=numeric_limits<U>::max()/SCALE);
        for (int j=1;j<=4;++j) need(c[j]<=n);
        need(c[1]+c[2]+c[3]+c[4]==n);
        if (!n) continue;
        ++coverage[i];
        Site s{i,{}};
        for (int j=0;j<3;++j) {
            U x=c[j+1]*SCALE;
            s.fraction[j]={x/n,x/n+(x%n!=0)};
        }
        groups[0].add(s);
        groups[1+i%2].add(s);
        seen.push_back(s);
    }
    string initial;
    for (auto &g:groups) initial+=g.grade();
    int unresolved=int(count(initial.begin(),initial.end(),'?'));
    vector<pair<int,string>> changed;
    for (const auto &s:seen) {
        string after=initial;
        int k=1+s.position%2;
        after[0]=groups[0].grade(&s);
        after[k]=groups[k].grade(&s);
        unresolved+=int(after[0]=='?')+int(after[k]=='?');
        if (after!=initial) changed.emplace_back(s.position,after);
    }
    cout << groups[0].n << ' ' << groups[1].n << ' ' << groups[2].n << ' '
         << initial << ' ' << unresolved << ' ' << (unresolved ? 0 : changed.size());
    if (!unresolved)
        for (const auto &row:changed) cout << ' ' << row.first << ' ' << row.second;
    cout << '\n';
}

int main() {
    ios::sync_with_stdio(false);
    try {
        U little=1;
        need(*reinterpret_cast<unsigned char*>(&little)==1);
        int width,loci,q;
        vector<Cell> cells;
        array<vector<U>,2> coverage;
        while (scanf("%d",&width)==1) {
            need(scanf("%d %d",&loci,&q)==2 && getchar()=='\n');
            need(width>=0 && width<=1530 && loci>0 && loci<=1005 && (q==0 || q==1));
            for (auto &part:coverage) {
                if (part.empty()) part.assign(loci,0);
                need(int(part.size())==loci);
            }
            if (width) {
                cells.resize(loci*width);
                need(fread(cells.data(),sizeof(Cell),cells.size(),stdin)==cells.size());
                for (int j=0;j<width;++j) measure(cells,width,loci,j,q,coverage[q]);
            } else {
                for (auto &part:coverage) {
                    for (U n:part) cout << n << ' ';
                    cout << '\n';
                    part.clear();
                }
            }
            cout.flush();
            need(bool(cout));
        }
        need(feof(stdin) && coverage[0].empty());
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 1;
    }
}
