// Independent quartet counter for TIBO numeric audit. No dependency on project code.
// For a split ab|cd, count pairs spanning two children of v, times all opposite
// pairs outside v, summing over v and both choices of the spanning pair. This
// counts each resolution once, except when the LCAs of ab and cd are incomparable.
// Those were counted twice; subtract one for each choice of different child
// subtrees at the LCA of all four. Unresolved quartets never enter either sum.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
using I = int64_t;
using cell = array<I,8>;
struct tally {
    int a=0,b=0,c=0,used=0;
    I ab=0,cd=0,ac=0,bd=0,bc=0,ad=0,abcd=0;
    bool active=false;
};
struct point {
    int parent=-1;
    int population=0;
    tally q;
};
static void require(bool v,const string& s){if(!v) throw runtime_error(s);}
struct tree {
    vector<point> m; vector<int> post;
    array<int,33000> pos;
    int root;
    int parse(stringstream& ss,int parent){
        const int i=(int)m.size(); m.emplace_back();m[i].parent=parent;
        if(ss.peek()=='('){
            ss.get();
            do {parse(ss,i);} while (ss.peek()==',' && ss.get());
            require(ss.get()==')',"newick closure");
        } else {
            int n;require(bool(ss>>n)&&n>0&&n<(int)pos.size()&&pos[n]<0,"tip label");
            pos[n]=i;
        }
        return i;
    }
    void load(const string& s){
        pos.fill(-1);m.clear();
        if(s=="-") {root=-1;return;}
        stringstream ss(s);root=parse(ss,-1);
        require(ss.get()==';' && ss.peek()==-1,"newick trailer");
    }
    void finish(){
        for(int i=(int)m.size()-1;i>0;--i)m[m[i].parent].population+=m[i].population;
    }
    static I resolve(I a,I b,I c,I d,I ao,I bo,I co,I do_, I sab,I scd,I prod4){
        return (a*b-sab)*co*do_ + (c*d-scd)*ao*bo - (sab*scd-prod4);
    }
    cell answer(const array<vector<int>,3>& arms, const vector<int>& mapping){
        array<int,3> sums{};
        for(int g=0;g<3;g++)for(int idx:arms[g]){
            int j=mapping[idx];if(j<0)continue;
            sums[g]++;
        }
        const int A=sums[0],B=sums[1],C=sums[2],D=m[root].population-A-B-C;
        cell out{A,B,C,D,0,0,0,0};
        if(!A||!B||!C||!D)return out;
        post.clear();
        for(int g=0;g<3;++g)for(int idx:arms[g]){
            int j=mapping[idx]; if(j<0)continue;
            const int start=(int)post.size();
            auto& t=m[j].q;
            t.a=(g==0);t.b=(g==1);t.c=(g==2);t.used=1;
            while(j>=0 && !m[j].q.active){m[j].q.active=true;post.push_back(j);j=m[j].parent;}
            reverse(post.begin()+start,post.end());
        }
        for(auto it=post.rbegin();it!=post.rend();++it){
            point& v=m[*it];
            auto& t=v.q;
            I a=t.a,b=t.b,c=t.c,d=v.population-t.used;
            if(v.parent>=0){
                auto& p=m[v.parent].q;
                p.a+=a;p.b+=b;p.c+=c;p.used+=t.used;
                p.ab+=a*b;p.ac+=a*c;p.bc+=b*c;p.cd+=c*d;p.bd+=b*d;p.ad+=a*d;
                p.abcd+=a*b*c*d;
            }
            out[4]+=resolve(a,b,c,d,A-a,B-b,C-c,D-d,t.ab,t.cd,t.abcd);
            out[5]+=resolve(a,c,b,d,A-a,C-c,B-b,D-d,t.ac,t.bd,t.abcd);
            out[6]+=resolve(b,c,a,d,B-b,C-c,A-a,D-d,t.bc,t.ad,t.abcd);
            t=tally{};
        }
        out[7]=I(A)*B*C*D-out[4]-out[5]-out[6];
        return out;
    }
};
// A row on disk is four little-endian 16-bit arm sizes, then four
// little-endian 64-bit counts for ab, ac, bc, unresolved.
using record = array<unsigned char,40>;
static record pack(const cell& c) {
    record buf{};
    int at=0;
    for (int i=0;i<8;i++){
        require(c[i]>=0 && (i>=4 || c[i]<65536), "bad count");
        for(int shift=0;shift<(i<4?16:64);shift+=8)buf[at++]=c[i]>>shift;
    }
    return buf;
}
int main(int argc, char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    require(argc==2 || argc==3,"one or two output files");
    const bool pair=argc==3;
    int n,q,h;
    require(bool(cin>>n>>q>>h) && n>0 && q>0 && h>0,"trial header");
    vector<int> left(n),right(n),li(n),ri(n);
    for(int i=0;i<n;i++){
        require(bool(cin>>left[i]>>right[i]),"observation");
        require(0<left[i] && left[i]<33000 && 0<=right[i] && right[i]<33000,"tip range");
    }
    vector<array<vector<int>,3>> tests(q);
    for(auto& arms:tests){
        vector<int> seen(n,0);
        for(auto& part:arms){
            int size;
            require(bool(cin>>size) && size>=0 && size<=n,"arm size");
            part.resize(size);
            for(int& i:part){
                require(bool(cin>>i) && i>=0 && i<n && !seen[i],"duplicate or bad arm member");
                seen[i]=1;
            }
        }
    }
    tree x,y;
    vector<record> first(q*h),second(pair?q*h:0);
    for(int t=0;t<h;t++){
        string a,b;
        require(bool(cin>>a>>b) && (pair==(b!="-")) && a!="-","locus");
        x.load(a);y.load(b);
        for(int i=0;i<n;i++){
            int l=x.pos[left[i]],r=y.pos[right[i]];
            if(l<0 || (pair && r<0)) l=r=-1;
            li[i]=l;ri[i]=r;
            if(l>=0)x.m[l].population=1;
            if(r>=0)y.m[r].population=1;
        }
        x.finish();y.finish();
        for(int j=0;j<q;j++){
            auto row=x.answer(tests[j],li);
            first[j*h+t]=pack(row);
            if(pair){
                auto row2=y.answer(tests[j],ri);
                require(equal(row.begin(),row.begin()+4,row2.begin()), "different paired arms");
                second[j*h+t]=pack(row2);
            }
        }
    }
    cin>>ws; require(cin.eof(),"trailing data");
    for(int i=1;i<argc;i++){
        const auto& v=(i==1 ? first:second);
        ofstream out(argv[i],ios::binary);
        out.write(reinterpret_cast<const char*>(v.data()),sizeof(record)*v.size());
        out.close();
        require(bool(out),"write error");
    }
}
