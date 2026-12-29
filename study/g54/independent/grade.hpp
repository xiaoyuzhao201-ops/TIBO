#pragma once
// G54. Independently bound exact after-removal margins at resolution 2^-29.
// A group is certified only if *every* reference has the original verdict.
#include <limits>

struct Row {
    uint16_t bins[4];
    Votes v;
    Int total() const { return accumulate(v.begin(),v.end(),Int(0)); }
    int size(int j, bool inner) const {
        // Direction slots are A C D for O, C L R for I.
        constexpr int col[2][3]={{1,2,3},{3,0,1}};
        return bins[col[inner][j]];
    }
    void audit(bool inner) const {
        Int n=1;
        for (int b:bins) n*=b;
        need(bins[2*inner]<=1 && n==total() && *min_element(v.begin(),v.end())>=0);
    }
};
static_assert(sizeof(Row)==40);

using Word=uint64_t;
constexpr Word resolution=Word(1)<<29;
struct Predicate {
    int n=0;
    Word lower[3]{},upper[3]{},largest_low[3]{},largest_high[3]{};
    void add(const Votes &votes,Int total,Int reduction) {
        ++n;
        Word m=Word(total-reduction);
        need(total>reduction && reduction>=0 && Word(total)<=numeric_limits<Word>::max()/resolution);
        for(int d=0;d<3;++d) {
            Word lo=Word(max(Int(0),votes[d]-reduction))*resolution/m;
            Word p=min(Word(votes[d]),m)*resolution;
            Word hi=p/m + (p%m!=0);
            lower[d]+=lo; upper[d]+=hi;
            largest_low[d]=max(largest_low[d],lo);
            largest_high[d]=max(largest_high[d],hi);
        }
    }
    char verdict() const {
        if(n<2) return n?'1':'0';
        Word limit=resolution/2*Word(n-1);
        bool undecided=false;
        for(int d=0;d<3;++d) {
            if (lower[d]-largest_low[d]>limit) return "ABC"[d];
            if (upper[d]-largest_high[d]>limit) undecided=true;
        }
        return undecided?'?':'M';
    }
};

struct Verdict {
    array<int,3> n{};
    array<char,3> dir{};
    bool different(const Verdict &v) const { return n!=v.n || dir!=v.dir; }
    bool uncertain() const {return find(dir.begin(),dir.end(),'?')!=dir.end();}
    void read() {
        for(int i=0;i<3;++i) {
            cin>>n[i]>>dir[i];
            need(cin && n[i]>=0 && n[i]<=1005 && string("ABC01M").find(dir[i])!=string::npos);
        }
        need(n[0]==n[1]+n[2]);
    }
    void print() const {
        for(int i=0;i<3;++i) cout<<' '<<n[i]<<' '<<dir[i];
    }
};

struct Window {
    array<Predicate,3> parts{};
    void add(int index,const Votes &v,Int total,Int reduction=0) {
        parts[0].add(v,total,reduction);
        parts[1+index%2].add(v,total,reduction);
    }
    Verdict result() const {
        Verdict r;
        for (int i=0;i<3;++i) {
            r.n[i]=parts[i].n;
            r.dir[i]=parts[i].verdict();
        }
        return r;
    }
};

struct Profile {
    int tip=0;
    Verdict base;
    array<int,3> singles{},expand{};
    void read() {
        cin>>tip;
        base.read();
        for(int j=0;j<3;++j) {
            cin>>singles[j]>>expand[j];
            need(cin && singles[j]>=0 && singles[j]<=base.n[0] && (expand[j]==0||expand[j]==1));
            need(!singles[j]||expand[j]);
        }
    }
    void certify(const vector<Row>& data,int width,int col,bool inner) const {
        array<int,3> isolated{};
        Window bound[3]{};
        for (int i=0;i*width<int(data.size());++i) {
            const Row &r=data[i*width+col];
            r.audit(inner);
            Int total=r.total();
            if(!total) continue;
            for(int j=0;j<3;++j) {
                int m=r.size(j,inner);
                if(m==1) ++isolated[j];
                if(!expand[j]) {
                    need(m>1 && total%m==0);
                    bound[j].add(i,r.v,total,total/m);
                }
            }
        }
        need(isolated==singles);
        for(int j=0;j<3;++j) if(!expand[j]) {
            Verdict r=bound[j].result();
            need(!r.uncertain() && !r.different(base));
        }
    }
};
