// Exact local quartet optimization. The two ports are real directions.
// Root at port 0. Write all minimizing decompositions, never just one tree.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;
using Cost=int64_t;
using Mask=uint64_t;
using Tree=vector<Mask>;
using Votes=array<Cost,4>;
constexpr Cost INF=numeric_limits<Cost>::max()/4;
inline Mask bit(int x) { return Mask(1)<<x; }
inline int countBits(Mask x) { return __builtin_popcountll(x); }
inline int first(Mask x) { return __builtin_ctzll(x); }
inline void check(bool condition,const char *what) { if (!condition) throw runtime_error(what); }

struct State {
    Mask mask;
    Cost best=INF;
    vector<pair<int,int>> ties;
    bool active=false;
    explicit State(Mask s):mask(s) {}
};

struct Edge {
    int n;
    Mask all;
    vector<Cost> weights,degree;
    vector<int> order;
    Cost upper=0,ceiling=0;
    size_t visited=0,transitions=0;
    vector<State> dp;
    Tree search;
    explicit Edge(int size): n(size),all(0) {
        check(4<=n && n<=44,"unsupported group size");
        all=bit(n)-1;
        weights.resize(n*n*n*n);
        degree.resize(n);
    }
    inline Cost &r(int a,int b,int c,int d) {
        return weights[((a*n+b)*n+c)*n+d];
    }
    void set(int i,int j,int k,int l,Cost value) {
        r(i,j,k,l)=r(j,i,k,l)=r(i,j,l,k)=r(j,i,l,k)=
        r(k,l,i,j)=r(l,k,i,j)=r(k,l,j,i)=r(l,k,j,i)=value;
    }
    void setup(const vector<Votes> &values) {
        int row=0;
        for (int a=0;a<n;a++) for (int b=a+1;b<n;b++)
            for (int c=b+1;c<n;c++) for (int d=c+1;d<n;d++) {
                auto [ab,ac,bc,u]=values.at(row++);
                check(u>=0,"invalid unresolved count");
                Cost high=max({ab,ac,bc}),low=min({ab,ac,bc});
                check(low>=0 && high<INF/4-ceiling,"overflowing quartet weights");
                ceiling+=high;
                set(a,b,c,d,high-ab);
                set(a,c,b,d,high-ac);
                set(a,d,b,c,high-bc);
                for (int x:{a,b,c,d}) degree[x]+=high-low;
            }
        order.resize(n);
        iota(order.begin(),order.end(),0);
        stable_sort(order.begin()+1,order.end(),[this](int a,int b) {return degree[a]>degree[b];});
    }
    // Construction is a bound only. A tree is the laminar set of all its
    // nonzero oriented clades (all leaves except pivot 0, and the stem).
    static Tree add(const Tree &t,int x,Mask e) {
        Tree out=t;
        for (auto &v:out) if ((v&e)==e) v|=bit(x);
        out.push_back(e);
        out.push_back(bit(x));
        return out;
    }
    static Tree remove(const Tree &t,int x) {
        Tree out;
        for (auto s:t) if (s!=bit(x)) out.push_back(s&~bit(x));
        sort(out.begin(),out.end());
        out.erase(unique(out.begin(),out.end()),out.end());
        return out;
    }
    Cost score(const Tree &t,Mask used,int x=-1,Cost cutoff=INF) {
        // For each triple among old leaves use the observed mate of x
        // in the decorated four-tip restriction. Each quartet is counted once.
        Cost loss=0;
        Mask subset=x<0?used:bit(x);
        for (Mask u=subset;u;u&=u-1) {
            int a=first(u);
            Mask rest=x<0?u&(u-1):used&~bit(a);
            for (Mask s=rest;s;s&=s-1) for (Mask v=s&(s-1);v;v&=v-1)
                for (Mask w=v&(v-1);w;w&=w-1) {
                    int b=first(s),c=first(v),d=first(w);
                    Mask four=bit(a)|bit(b)|bit(c)|bit(d);
                    bool ok=false;
                    for (Mask clade:t) {
                        Mask p=clade&four;
                        if (countBits(p)!=2) continue;
                        if (!(p&bit(a))) p^=four;
                        loss+=p&bit(b)?r(a,b,c,d):p&bit(c)?r(a,c,b,d):r(a,d,b,c);
                        ok=true; break;
                    }
                    check(ok,"unresolved candidate");
                    if (loss>=cutoff) return loss;
                }
        }
        return loss;
    }
    pair<Cost,Tree> place(const Tree &t,Mask used,int x) {
        pair<Cost,Tree> best{INF,{}};
        for (Mask edge:t) {
            Tree next=add(t,x,edge);
            Cost local=score(next,used|bit(x),x,best.first);
            if (local<best.first) best={local,std::move(next)};
        }
        return best;
    }
    Tree incumbent() {
        int start=order[1];
        Tree t{bit(start)};
        Mask active=1|bit(start);
        for (int j=2;j<n;j++) {
            int x=order[j];
            auto best=place(t,active,x);
            upper+=best.first;
            active|=bit(x);
            t=std::move(best.second);
        }
        check(score(t,all)==upper,"initial sum mismatch");
        for (int j=0;j<12 && upper;j++) {
            Cost old=upper;
            for (int x=1;x<n;x++) {
                Cost prev=score(t,all,x);
                if (!prev) continue;
                auto best=place(remove(t,x),all&~bit(x),x);
                check(best.first<=prev,"original edge missing");
                if (best.first<prev) {
                    t=std::move(best.second);
                    upper-=prev-best.first;
                }
            }
            if (old==upper) break;
        }
        check(score(t,all)==upper && t.size()==2*n-3u,"invalid incumbent");
        return t;
    }
    // Placing x with 'same' newly forces every pairing xy | ab where y
    // was already here and a,b already on the other side. All regrets
    // are nonnegative. Unassigned leaves cannot reverse such a split.
    Cost append(int x,Mask same,Mask other,Cost residual) {
        Cost result=0;
        for (Mask a=same;a;a&=a-1) for (Mask b=other;b;b&=b-1)
            for (Mask c=b&(b-1);c;c&=c-1) {
                result+=r(x,first(a),first(b),first(c));
                if (result>residual) return result;
            }
        return result;
    }
    void scan(int i,Mask a,Mask b,Cost room) {
        visited++;
        if (i==n) {
            if (a) search.push_back(a);
            return;
        }
        int x=order[i];
        Cost u=append(x,a,b,room),v=append(x,b,a,room);
        if (u<=room) scan(i+1,a|bit(x),b,room-u);
        if (v<=room) scan(i+1,a,b|bit(x),room-v);
    }
    // In the tree rooted at the pivot, a quartet either splits 2+2
    // at its LCA, or 3+1. In the latter case book it where the three
    // split 2+1, below the fourth. Thus each quartet is paid once.
    Cost leftPairs(Mask a,Mask b,Mask outside,bool pairs,Cost limit) {
        Cost loss=0;
        for (Mask i=a;i;i&=i-1) for (Mask j=i&(i-1);j;j&=j-1) {
            for (Mask u=b;u;u&=u-1) {
                Mask other=outside|(pairs?u&(u-1):Mask(0));
                for (Mask v=other;v;v&=v-1)
                    loss+=r(first(i),first(j),first(u),first(v));
            }
            if (loss>limit) break;
        }
        return loss;
    }
    Cost contribution(Mask a,Mask b,Cost limit) {
        Mask outside=all^(a|b);
        Cost value=leftPairs(a,b,outside,true,limit);
        return value>limit ? value : value+leftPairs(b,a,outside,false,limit-value);
    }
    void solve() {
        unordered_map<Mask,int> pos;
        dp.reserve(search.size());
        for (Mask m:search) {
            int size=countBits(m);
            State state(m);
            if (size==1) state.best=0;
            for (int i=0;i<int(dp.size());i++) {
                Mask a=dp[i].mask,b=m^a;
                int count=countBits(a);
                if (count*2>size) break;
                if ((m&a)!=a || (count*2==size && a>b) || dp[i].best>upper) continue;
                auto it=pos.find(b);
                if (it==pos.end()) continue;
                int j=it->second;
                transitions++;
                Cost value=dp[i].best+dp[j].best;
                Cost limit=min(state.best,upper);
                if (value>limit) continue;
                value+=contribution(a,b,limit-value);
                if (value>limit) continue;
                if (value<state.best) {
                    state.best=value;
                    state.ties.clear();
                }
                state.ties.emplace_back(i,j);
            }
            if (state.best<=upper) {
                pos.emplace(m,int(dp.size()));
                dp.push_back(std::move(state));
            }
        }
        check(dp.back().mask==all-1 && dp.back().best<=upper,"failed to restore admissible tree");
        dp.back().active=true;
        for (int i=int(dp.size())-1;i>=0;i--) {
            if (!dp[i].active) continue;
            for (auto [a,b]:dp[i].ties)
                dp[a].active=dp[b].active=true;
        }
    }
    void write(ostream &out,int index) {
        int states=0;
        for (auto &s:dp) if (s.active) states++;
        out<<index<<' '<<n<<' '<<ceiling<<' '<<upper<<' '<<visited<<' '<<search.size()
            <<' '<<transitions<<' '<<dp.back().best<<' '<<states<<'\n';
        for (auto &s:dp) if (s.active) {
            out<<s.mask<<' '<<s.best<<' '<<s.ties.size();
            for (auto [i,j]:s.ties) out<<' '<<dp[i].mask<<' '<<dp[j].mask;
            out<<'\n';
        }
    }
    Tree extractTree() const {
        vector<int> todo{int(dp.size())-1};
        Tree t;
        while (!todo.empty()) {
            auto &s=dp[todo.back()];
            todo.pop_back();
            t.push_back(s.mask);
            if (!s.ties.empty()) {
                auto [a,b]=s.ties[0];
                todo.push_back(b);
                todo.push_back(a);
            }
        }
        check(t.size()==2*n-3u,"short traceback");
        return t;
    }
    void prepare(Tree t={}) {
        if (t.empty()) t=incumbent();
        else upper=score(t,all);
        scan(1,0,1,upper);
        sort(search.begin(),search.end(),[](Mask a,Mask b) {
            int na=countBits(a),nb=countBits(b);
            return na<nb || (na==nb && a<b);
        });
        for (auto k:t) check(find(search.begin(),search.end(),k)!=search.end(),"incorrect pruning");
    }
};

// Input rows are in lexicographic 4-subset order. In optional batch
// mode the per-locus table is little-endian u32 [gene][row][ab,ac,bc,u].
using Cell=array<uint32_t,4>;
static_assert(sizeof(Cell)==16,"requires 16-byte cells");

void batch(istream &cells,int index,int n,int genes,int length,int offset,
           const vector<Votes> &pooled,const Tree &representative) {
    int width=int(pooled.size());
    check(offset>=0 && length-offset>=width,"out-of-range group");
    vector<Cell> panel(size_t(genes)*width);
    vector<Votes> halves[2]={vector<Votes>(width),vector<Votes>(width)};
    for (int j=0;j<genes;j++) {
        cells.seekg((size_t(j)*length+offset)*sizeof(Cell));
        auto row=panel.data()+size_t(j)*width;
        cells.read(reinterpret_cast<char*>(row),sizeof(Cell)*width);
        check(bool(cells),"truncated gene counts");
        for (int i=0;i<width;i++) for (int x=0;x<4;x++)
            halves[j%2][i][x]+=row[i][x];
    }
    for (int i=0;i<width;i++) for (int x=0;x<4;x++)
        check(halves[0][i][x]+halves[1][i][x]==pooled[i][x],"gene sum disagrees");
    auto optimize=[&](const vector<Votes> &table) {
        Edge problem(n);
        problem.setup(table);
        problem.prepare(representative);
        problem.solve();
        problem.write(cout,index);
    };
    for (auto &half:halves) optimize(half);
    vector<Votes> data(width);
    for (int j=0;j<genes;j++) {
        for (int i=0;i<width;i++) for (int x=0;x<4;x++)
            data[i][x]=pooled[i][x]-panel[size_t(j)*width+i][x];
        optimize(data);
    }
}

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        check(argc==1 || argc==4,"usage: solver [locus.u32 genes total-keys]");
        int genes=0,length=0,offset=0;
        ifstream cells;
        if (argc==4) {
            uint32_t probe=1;
            check(*reinterpret_cast<char*>(&probe)==1,"need little endian counts");
            cells.open(argv[1],ios::binary|ios::ate);
            genes=stoi(argv[2]);
            length=stoi(argv[3]);
            check(genes>=2 && genes<=10000 && length>0 && cells &&
                  cells.tellg()==streamoff(size_t(genes)*length*sizeof(Cell)),"invalid locus table");
        }
        int index,n;
        while (cin>>index) {
            check(bool(cin>>n),"missing group size");
            Edge problem(n);
            int width=n*(n-1)*(n-2)*(n-3)/24;
            vector<Votes> counts(width);
            for (auto &r:counts)
                check(bool(cin>>r[0]>>r[1]>>r[2]>>r[3]),"missing quartet");
            problem.setup(counts);
            problem.prepare();
            problem.solve();
            auto canonical=problem.extractTree();
            check(problem.score(canonical,problem.all)==problem.dp.back().best,"wrong optimum score");
            problem.write(cout,index);
            if (genes) batch(cells,index,n,genes,length,offset,counts,canonical);
            offset+=width;
        }
        check(cin.eof() && (!genes || offset==length) && cout.good(),"input or output failure");
    } catch (const exception &e) {
        cerr<<e.what()<<endl;
        return 1;
    }
}
