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
#include <sstream>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
using I = int64_t;
using cell = array<I,8>;
struct tally {
    int a=0,b=0,c=0,marked=0;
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
    cell answer(const array<vector<int>,4>& arms, const vector<int>& mapping, bool include_d){
        array<int,4> sums{};
        for(int g=0;g<4;g++)for(int idx:arms[g]){
            int j=mapping[idx];if(j<0)continue;
            sums[g]++;
        }
        const int A=sums[0],B=sums[1],C=sums[2];
        // G25 supports short lists of D members as well as short exclusions.
        // Mark only D leaves in include mode, and all non-D leaves otherwise.
        const int D=include_d ? sums[3] : m[root].population-sums[3]-A-B-C;
        require(D>=0,"negative exterior count");
        cell out{A,B,C,D,0,0,0,0};
        if(!A||!B||!C||!D)return out;
        post.clear();
        for(int g=0;g<4;++g)for(int idx:arms[g]){
            int j=mapping[idx]; if(j<0)continue;
            const int start=(int)post.size();
            auto& t=m[j].q;
            t.a=(g==0);t.b=(g==1);t.c=(g==2);t.marked=(!include_d || g==3);
            while(j>=0 && !m[j].q.active){m[j].q.active=true;post.push_back(j);j=m[j].parent;}
            reverse(post.begin()+start,post.end());
        }
        for(auto it=post.rbegin();it!=post.rend();++it){
            point& v=m[*it];
            auto& t=v.q;
            I a=t.a,b=t.b,c=t.c,d=include_d ? t.marked : v.population-t.marked;
            if(v.parent>=0){
                auto& p=m[v.parent].q;
                p.a+=a;p.b+=b;p.c+=c;p.marked+=t.marked;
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
static cell readcell(){
    cell out{}; unsigned char buf[40];cin.read((char*)buf,40);
    require(bool(cin),"truncated record"); int n=0;
    for(int i=0;i<8;++i)for(int shift=0;shift<(i<4?16:64);shift+=8)out[i]+=I(buf[n++])<<shift;
    return out;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int n,q,h;
    require(bool(cin>>n>>q>>h),"trial header");
    vector<int> left(n),right(n),li(n),ri(n);
    for(int i=0;i<n;i++)cin>>left[i]>>right[i];
    vector<array<vector<int>,4>> tests(q);
    vector<int> include_d(q);
    for(int j=0;j<q;j++){
        require(bool(cin>>include_d[j]) && (include_d[j]==0||include_d[j]==1),"D mode");
        for(auto& part:tests[j]){
            int size;require(bool(cin>>size)&&size>=0&&size<=n,"region size");
            part.resize(size);
            for(int& i:part)require(bool(cin>>i)&&i>=0&&i<n,"mapped tip");
        }
    }
    tree x,y,mask; I total=0,measured=0;
    for(int t=0;t<h;t++){
        string a,b,c;
        require(bool(cin>>a>>b>>c)&&cin.get()=='\n',"locus");
        x.load(a);y.load(b);mask.load(c);
        bool L=a!="-",R=b!="-",M=c!="-";
        for(int i=0;i<n;i++){
            int l=x.pos[left[i]],r=y.pos[right[i]];
            if((L&&l<0)||(R&&r<0)||(M&&mask.pos[right[i]]<0))l=r=-1;
            li[i]=l;ri[i]=r;
            if(l>=0)x.m[l].population=1;
            if(r>=0)y.m[r].population=1;
        }
        x.finish();y.finish();
        for(int j=0;j<q;j++){
            auto check=[&](const cell& fresh){
                auto archived=readcell();total++;measured+=(fresh[0]&&fresh[1]&&fresh[2]&&fresh[3]);
                if(fresh!=archived){
                    cerr<<"locus offset "<<t<<" test offset "<<j<<" cell "<<total-1<<"\n";
                    for(auto n:fresh)cerr<<n<<" ";cerr<<"\n";
                    for(auto n:archived)cerr<<n<<" ";cerr<<"\n";
                    throw runtime_error("mismatched tally");
                }
            };
            if(L)check(x.answer(tests[j],li,include_d[j]));
            if(R)check(y.answer(tests[j],ri,include_d[j]));
        }
    }
    require(cin.peek()==-1,"unconsumed records");
    cout<<total<<" "<<measured<<"\n";
}
