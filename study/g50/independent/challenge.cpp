// G50. Adapted from G40 independent ledger.cpp. At each median also scatter
// the number of partner pairs to remove if the tested tip supplied a color.
// Contributions at triplet medians are scattered to intervals of the leaf order.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <cstdio>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Int = int64_t;
using Colors = array<Int,3>;
using Votes = array<Int,4>;
constexpr int MAXTIP = 30000;

void need(bool ok) {
    if (!ok) throw runtime_error("invalid tree, disjointness, or quartet totals");
}

struct Node {
    int parent, first, next, start, stop, tip;
};

struct Tree {
    vector<Node> nodes;
    vector<int> position;
    int tips = 0;

    explicit Tree(const string &text): position(MAXTIP,-1) {
        int top = -1;
        bool child = true;
        need(!text.empty() && text.back()==';');
        for (size_t i=0; i<text.size();) {
            char c = text[i++];
            if (c=='(' || (c>='0' && c<='9')) {
                need(child && (top>=0 || nodes.empty()));
                int new_id = int(nodes.size());
                int prev = top<0 ? -1 : nodes[top].first;
                nodes.push_back({top,-1,prev,tips,-1,0});
                if (top>=0) nodes[top].first = new_id;
                if (c=='(') {
                    top = new_id;
                    continue;
                }
                int id = c-'0';
                while (i<text.size() && text[i]>='0' && text[i]<='9') {
                    need(id<MAXTIP);
                    id = 10*id + text[i++]-'0';
                }
                need(id>0 && id<MAXTIP && position[id]<0);
                nodes.back().tip = id;
                position[id] = tips++;
                nodes.back().stop = tips;
                child = false;
            } else if (c==',') {
                need(!child && top>=0);
                child = true;
            } else if (c==')') {
                need(!child && top>=0);
                nodes[top].stop = tips;
                top = nodes[top].parent;
            } else {
                need(c==';' && !child && top==-1 && i==text.size());
            }
        }
    }
};

// Products inside one incident component, summed over the local fan.
// Index i stores the product of the two colors other than i.
Votes products(const Colors &v) {
    return {v[1]*v[2],v[0]*v[2],v[0]*v[1],v[0]*v[1]*v[2]};
}

void add(Votes &a,const Votes &b) {
    for (int k=0; k<4; ++k) a[k] += b[k];
}

struct Weight {
    Votes all;
    Colors self;
};

Weight median(const Colors &total, const Colors &port, const Votes &sum) {
    Votes w{}, same = products(port);
    Colors other;
    for (int i=0; i<3; ++i) other[i] = total[i] - port[i];
    Votes all = products(other);
    // Resolved case i. Color i is in the component toward e.
    // The two remaining leaves must enter two DIFFERENT other components.
    Colors partners{};
    for (int i=0; i<3; ++i) {
        partners[i] = all[i] - (sum[i] - same[i]);
        w[i] = port[i] * partners[i];
    }
    // Unresolved. All three colors on distinct components away from e.
    // Subtract three equal-port events and correct the triple intersection.
    w[3] = all[3] + 2*(sum[3] - same[3]);
    for (int i=0; i<3; ++i) w[3] -= other[i]*(sum[i] - same[i]);
    need(*min_element(w.begin(), w.end())>=0);
    return {w,partners};
}


using PairColors=array<Colors,2>;
using PairVotes=array<Votes,2>;

struct Request {
    array<vector<int>,4> ids;
    vector<int> role;
    explicit Request(const vector<bool> &anchor) {
        vector<bool> seen(MAXTIP);
        vector<int> color(MAXTIP,3);
        for (int j=0; j<4; ++j) {
            int n;
            cin>>n;
            need(cin && n>=0 && n<MAXTIP);
            ids[j].resize(n);
            for (int &t:ids[j]) {
                cin>>t;
                need(cin && t>0 && t<MAXTIP && anchor[t]);
                if (j<3) {
                    need(color[t]==3);
                    color[t]=j;
                } else {
                    need(!seen[t]);
                    seen[t]=true;
                    role.push_back(color[t]);
                }
            }
        }
        need(!ids[3].empty());
    }
};

using Cell=array<uint64_t,5>;
static_assert(sizeof(Cell)==40);

void encode(Cell &cell, const array<int,4> &sizes, const Votes &tally) {
    Int total=1;
    uint64_t first=0;
    for (int i=0;i<4;++i) {
        need(sizes[i]>=0 && sizes[i]<65536);
        total*=sizes[i];
        first |= uint64_t(sizes[i]) << (16*i);
    }
    need(total==accumulate(tally.begin(),tally.end(),Int(0)));
    cell[0]=first;
    for (int j=0;j<4;++j) {
        need(tally[j]>=0);
        cell[j+1]=uint64_t(tally[j]);
    }
}

// A and C must both be present. Any contributing vertex is on a path
// between a member of A and a member of C. Grow just those rootward paths.
struct Ledger {
    const Tree &tree;
    vector<int> location, anchors, waiting, queue;
    vector<array<int,3>> counts;
    vector<pair<int,int>> hits;
    vector<PairVotes> changes;
    vector<PairColors> remove;
    vector<Cell> batch;

    Ledger(const Tree &t,const vector<bool> &anchor):tree(t),location(MAXTIP,-1),
        anchors(t.nodes.size()),waiting(t.nodes.size()),counts(t.nodes.size()) {
        for (int v=int(t.nodes.size())-1; v>=0; --v) {
            auto &n=t.nodes[v];
            if (n.tip) {
                location[n.tip]=v;
                anchors[v]=anchor[n.tip];
            }
            if (n.parent>=0) anchors[n.parent]+=anchors[v];
        }
    }
    // For O the possible partners of e are A,C,D. For I they are C,L,R.
    PairColors colors(int v) const {
        auto [l,r,c]=counts[v];
        return {Colors{l+r,c,anchors[v]-l-r-c},Colors{c,l,r}};
    }
    void prepare(const Request &query) {
        queue.clear();
        for (int j=0; j<3; ++j) for (int id:query.ids[j]) {
            int v=location[id];
            if (v<0) continue;
            counts[v][j]=1;
            queue.push_back(v);
            for (int p=tree.nodes[v].parent;p>=0;p=tree.nodes[p].parent)
                if (++waiting[p]>1) break;
        }
        for (size_t i=0; i<queue.size(); ++i) {
            int v=queue[i], p=tree.nodes[v].parent;
            if (p<0) continue;
            for (int j=0; j<3; ++j) counts[p][j]+=counts[v][j];
            if (!--waiting[p]) queue.push_back(p);
        }
        need(queue.empty() || queue.back()==0);
    }
    int rank(int position) const {
        if (position<=hits.front().first) return 0;
        if (position>hits.back().first) return int(hits.size());
        auto needle=make_pair(position,-1);
        return int(lower_bound(hits.begin(),hits.end(),needle)-hits.begin());
    }
    void scatter(int j,int a,int b,const Weight &weight) {
        for (int k=0;k<4;++k) {
            changes[a][j][k]+=weight.all[k];
            changes[b][j][k]-=weight.all[k];
        }
        for (int k=0;k<3;++k) {
            remove[a][j][k]+=weight.self[k];
            remove[b][j][k]-=weight.self[k];
        }
    }
    void process(bool outer,bool inner) {
        auto full=colors(0);
        int start=outer ? 0:1, stop=inner ? 2:1;
        int n=int(hits.size());
        for (int v:queue) {
            auto &node=tree.nodes[v];
            if (node.tip) continue;
            PairColors up=colors(v);
            PairVotes sum;
            for (int j=start;j<stop;++j) {
                for (int k=0;k<3;++k) up[j][k]=full[j][k]-up[j][k];
                sum[j]=products(up[j]);
            }
            for (int c=node.first;c>=0;c=tree.nodes[c].next) {
                auto child=colors(c);
                for (int j=start;j<stop;++j) add(sum[j],products(child[j]));
            }
            int a=rank(node.start),b=rank(node.stop);
            if (a>0 || b<n) {
                for (int j=start;j<stop;++j) {
                    auto weight=median(full[j],up[j],sum[j]);
                    if (a>0) scatter(j,0,a,weight);
                    if (b<n) scatter(j,b,n,weight);
                }
            }
            if (a==b) continue;
            for (int c=node.first;c>=0;c=tree.nodes[c].next) {
                int lo=rank(tree.nodes[c].start),hi=rank(tree.nodes[c].stop);
                if (lo==hi) continue;
                auto child=colors(c);
                for (int j=start;j<stop;++j) scatter(j,lo,hi,median(full[j],child[j],sum[j]));
            }
        }
        for (int i=1;i<=n;++i)
            for (int j=start;j<stop;++j) {
                add(changes[i][j],changes[i-1][j]);
                for (int k=0;k<3;++k)
                    remove[i][j][k]+=remove[i-1][j][k];
            }
        need(changes[n]==PairVotes{} && remove[n]==PairColors{});
    }
    void emit(const Request &request) {
        auto &ids=request.ids[3];
        int n=int(ids.size());
        int l=0,r=0,c=0;
        auto present=[&](int tip){return location[tip]>=0;};
        l=int(count_if(request.ids[0].begin(),request.ids[0].end(),present));
        r=int(count_if(request.ids[1].begin(),request.ids[1].end(),present));
        c=int(count_if(request.ids[2].begin(),request.ids[2].end(),present));
        int d=anchors[0]-l-r-c;
        bool o=(l+r)>0 && c>0 && d>0;
        bool i=l>0 && r>0 && c>0;
        hits.clear();
        for (int t=0;t<n;++t) {
            int p=tree.position[ids[t]];
            if (p>=0) hits.emplace_back(p,t);
        }
        batch.resize(2*n);
        if ((o || i) && !hits.empty()) {
            sort(hits.begin(),hits.end());
            changes.assign(hits.size()+1,PairVotes{});
            remove.assign(hits.size()+1,PairColors{});
            prepare(request);
            need(counts[0]==array<int,3>{l,r,c});
            process(o,i);
            for (int v:queue) counts[v]={};
        }
        const PairVotes none{};
        for (int t=0;t<n;++t) if (!present(ids[t])) {
            encode(batch[t],{0,l+r,c,d},none[0]);
            encode(batch[n+t],{l,r,0,c},none[1]);
        }
        for (size_t k=0;k<hits.size();++k) {
            int t=hits[k].second;
            auto tally = (o||i) ? changes[k] : none;
            // If e is in a reference color, only its own component can
            // supply the duplicate. At every median delete that one copy.
            // Over all medians this must remove exactly one term per pair.
            int j=request.role[t];
            int outer=j<2 ? 0 : j-1;
            int inner=j==2 ? 0 : (j<2 ? j+1 : -1);
            auto adjust=[&](int q,int slot,bool active,const Colors &totals) {
                if (slot<0) return;
                Int duplicate=active ? remove[k][q][slot] : 0;
                need(totals[slot]>0 && duplicate==products(totals)[slot]);
                need(tally[q][slot]>=duplicate);
                tally[q][slot]-=duplicate;
            };
            adjust(0,outer,o,Colors{l+r,c,d});
            adjust(1,inner,i,Colors{c,l,r});
            encode(batch[t],{1,l+r-(j<2),c-(j==2),d-(j==3)},tally[0]);
            encode(batch[n+t],{l-(j==0),r-(j==1),1,c-(j==2)},tally[1]);
        }
        need(fwrite(batch.data(),sizeof(Cell),2*n,stdout)==size_t(2*n));
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    const uint64_t little=1;
    need(*reinterpret_cast<const unsigned char*>(&little)==1);
    int n;
    cin>>n;
    need(cin && n>0 && n<MAXTIP);
    vector<bool> anchor(MAXTIP);
    for (int i=0;i<n;++i) {
        int tip;
        cin>>tip;
        need(cin && tip>0 && tip<MAXTIP && !anchor[tip]);
        anchor[tip]=true;
    }
    int q;
    cin>>q;
    need(cin && q>0);
    vector<Request> queries;
    queries.reserve(q);
    for (int i=0;i<q;++i) queries.emplace_back(anchor);
    string locus,text;
    while (cin>>locus) {
        cin>>text;
        need(bool(cin));
        need(printf("%s\n",locus.c_str())>0);
        Tree tree(text);
        Ledger ledger(tree,anchor);
        for (const auto &request:queries) ledger.emit(request);
        need(!ferror(stdout));
    }
    need(cin.eof() && !fflush(stdout));
}

