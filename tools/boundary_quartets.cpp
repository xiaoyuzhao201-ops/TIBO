// G40 primary counter. Bidirectional coloured triples on the union of paths
// to A, C and candidate leaves. Every other anchor is D. An omitted component
// is either uncoloured or pure D: it contributes its D count at the original
// attachment, and cannot contribute a mixed pair or resolved triple. No new
// edges or regrouping of neighbours at a multifurcation are permitted.
#include "tricolor.hpp"
#include <numeric>

namespace {
using namespace tricolor;
using namespace std;
using Bytes = vector<unsigned char>;
struct Config {
    vector<int> arms[3], candidates, remove;
    Config(int limit, const vector<bool> &refs, bool withhold) {
        vector<bool> seen(limit+1);
        vector<int> role(limit+1,3);
        for (int i=0;i<4;++i) {
            auto &out = i==3 ? candidates : arms[i];
            int n=number(int(i==3),limit);
            for(int j=0;j<n;++j) {
                int k=number(1,limit);
                if (i<3) {
                    check(role[k]==3 && refs[k],"overlap or unregistered anchor");
                    role[k]=i;
                } else {
                    check(!seen[k] && refs[k]==withhold,"repeated or wrong sample type");
                    seen[k]=true;
                    remove.push_back(withhold ? role[k] : -1);
                }
                out.push_back(k);
            }
        }
    }
};

struct Locus {
    vector<int> leaf,parent,count;
    Locus(const string &raw,int limit,const vector<bool> &refs) {
        RawTree tree;
        tree.read(raw,limit);
        leaf=std::move(tree.leaf);
        parent=std::move(tree.parent);
        count.assign(parent.size(),0);
        for(int i=int(parent.size())-1;i>=0;--i) {
            count[i]+=refs[tree.tip[i]];
            if(i) count[parent[i]]+=count[i];
        }
    }
};

struct Message {
    Junction outer,inner;
    void up(const Message &a) {
        outer.include(a.outer.close());
        inner.include(a.inner.close());
    }
    void down(Message parent) {
        parent.outer.include<-1>(outer.close());
        parent.inner.include<-1>(inner.close());
        up(parent);
    }
};

void emit(Bytes &out,I4 dims,I4 votes) {
    check(dims[0]*dims[1]*dims[2]*dims[3]==accumulate(votes.begin(),votes.end(),Int(0)),
          "quartet denominator");
    for(Int n:dims) {
        check(n>=0 && n<65536,"dimension overflow");
        out.push_back(static_cast<unsigned char>(n));
        out.push_back(static_cast<unsigned char>(n>>8));
    }
    for(Int x:votes) {
        check(x>=0,"negative votes");
        for(int j=0;j<8;++j,x>>=8) out.push_back(static_cast<unsigned char>(x&255));
    }
}

struct Sweep {
    vector<unsigned char> active;
    vector<Message> value;
    vector<int> order;
    Bytes out, in;
    explicit Sweep(int limit) : active(2*limit),value(2*limit) {}

    void path(const Locus &t,int leaf) {
        // Each appended path segment is reversed once. Earlier entries are
        // always ancestors or disjoint, so no sorting or recursion is needed.
        size_t start=order.size();
        for(int u=leaf;u>=0 && !active[u];u=t.parent[u]) {
            active[u]=1;
            order.push_back(u);
            value[u]=Message{};
            value[u].outer.n[2]=t.count[u];
        }
        reverse(order.begin()+start,order.end());
    }

    void measure(const Locus &t,const Config &query) {
        I3 n{};
        for(int i=0;i<3;++i) for(int k:query.arms[i]) n[i]+=t.leaf[k]>=0;
        Int l=n[0],r=n[1],a=l+r,c=n[2],d=(t.count.empty()?0:t.count[0])-a-c;
        check(d>=0,"reference complement");
        bool usable=c && a && (d || (l && r)) &&
                    any_of(query.candidates.begin(),query.candidates.end(),[&](int u){return t.leaf[u]>=0;});
        if(usable) {
            for(int i=0;i<3;++i) for(int k:query.arms[i]) {
                int v=t.leaf[k];
                if(v<0) continue;
                path(t,v);
                auto &s=value[v];
                s.outer.n[2]=0;
                s.outer.n[i==2?1:0]=1;
                s.inner.n[(i+1)%3]=1;
            }
            for(int k:query.candidates) if(t.leaf[k]>=0) path(t,t.leaf[k]);
            check(!order.empty() && order[0]==0,"lost root");
            for(size_t p=order.size()-1;p>0;--p) {
                int k=order[p];
                auto &parent=value[t.parent[k]];
                // Remove the accidental D contribution of this whole child
                // before adding back the child's true colours.
                parent.outer.n[2]-=t.count[k];
                parent.up(value[k]);
            }
            check(value[0].outer.n==I3{a,c,d} && value[0].inner.n==I3{c,l,r},"root colours");
            for(size_t p=1;p<order.size();++p) {
                int k=order[p];
                value[k].down(value[t.parent[k]]);
            }
        }
        for(size_t j=0;j<query.candidates.size();++j) {
            int k=t.leaf[query.candidates[j]];
            Int e=k>=0;
            int role=e ? query.remove[j] : -1;
            Int lx=l-(role==0),rx=r-(role==1),cx=c-(role==2),dx=d-(role==3);
            I4 o{},i{};
            if(usable && e) {
                auto &s=value[k];
                check(s.outer.n==I3{a,c,d} && s.inner.n==I3{c,l,r},"candidate colours");
                // G50 only. At the candidate tip the leaf itself contributes
                // one color count and no pair or triple. The entire complement
                // has already arrived through the edge above that leaf.
                auto outer=s.outer,inner=s.inner;
                if(role>=0) {
                    --outer.n[role<2 ? 0 : role-1];
                    if(role<3) --inner.n[(role+1)%3];
                }
                check(outer.n==I3{lx+rx,cx,dx} && inner.n==I3{cx,lx,rx},"self retained");
                o=outer.close().votes();
                i=inner.close().votes();
            }
            emit(out,{e,lx+rx,cx,dx},o);
            emit(in,{lx,rx,e,cx},i);
        }
        for(int k:order) active[k]=0;
        order.clear();
    }

    void run(const vector<Locus> &trees,const Config &q) {
        out.clear(); in.clear();
        size_t size=40*trees.size()*q.candidates.size();
        out.reserve(size); in.reserve(size);
        for(auto &t:trees) measure(t,q);
        for(auto *part:{&out,&in}) {
            check(part->size()==size,"wrong byte count");
            cout.write(reinterpret_cast<const char *>(part->data()),part->size());
        }
        check(bool(cout.flush()),"incomplete output");
    }
};
} // namespace

int main(int argc, char **argv) {
    using namespace std;
    using namespace tricolor;
    try {
        bool withhold=argc==2 && string(argv[1])=="--withhold-anchor";
        check(argc==1 || withhold,"unknown counting mode");
        ios::sync_with_stdio(false);
        cin.tie(nullptr);
        int limit=number(1,65535),m=number(1,5000),n=number(1,50000);
        vector<bool> refs(limit+1);
        for(int i=number(1,limit);i>0;--i) {
            int k=number(1,limit);
            check(!refs[k],"duplicate anchor");
            refs[k]=true;
        }
        string raw;
        vector<Locus> trees;
        trees.reserve(m);
        for(int i=0;i<m;++i) {
            check(bool(cin>>raw),"missing tree");
            trees.emplace_back(raw,limit,refs);
        }
        Sweep sweep(limit);
        while(n--) sweep.run(trees,Config(limit,refs,withhold));
        check(!(cin>>raw),"excess data");
    } catch(const exception &e) {
        cerr<<e.what()<<'\n';
        return 2;
    }
}
