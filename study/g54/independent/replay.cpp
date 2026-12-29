// G54. Given the removed reference t and the tested unit e, make one a
// singleton colour and orient all contributions by the other endpoint.
// The median of the three colours contributes on disjoint leaf intervals.
// This implementation never follows a path from an e tip to a t tip.
#include "median.hpp"
#include "grade.hpp"

struct Site {
    Tree tree;
    vector<int> location,refs,waiting,queue;
    vector<array<int,3>> counts;
    vector<pair<int,int>> hits;
    vector<Votes> changes;
    explicit Site(const string &s,const vector<bool> &anchor)
        : tree(s),location(MAXTIP,-1),refs(tree.nodes.size()),
          waiting(tree.nodes.size()),counts(tree.nodes.size()) {
        for(int v=int(tree.nodes.size())-1;v>=0;--v) {
            auto &n=tree.nodes[v];
            if (n.tip) {
                location[n.tip]=v;
                refs[v]=anchor[n.tip];
            }
            if(n.parent>=0) refs[n.parent]+=refs[v];
        }
    }
    void mark(int id,int j) {
        int v=location[id];
        if(v<0) return;
        if(j>=0) counts[v][j]=1;
        queue.push_back(v);
        for(int p=tree.nodes[v].parent;p>=0;p=tree.nodes[p].parent)
            if(++waiting[p]>1) break;
    }
    void prepare(const vector<int>* sides,const vector<Profile>& profiles,
                 const vector<int> &active,bool reverse) {
        queue.clear();
        for(int j=0;j<3;++j) for(int tip:sides[j]) mark(tip,j);
        if(reverse) for(int k:active) mark(profiles[k].tip,-1);
        for(size_t i=0;i<queue.size();++i) {
            int v=queue[i], p=tree.nodes[v].parent;
            if(p<0) continue;
            for(int j=0;j<3;++j) counts[p][j]+=counts[v][j];
            if(!--waiting[p]) queue.push_back(p);
        }
        need(!queue.empty() && queue.back()==0);
    }
    void clear() {
        for(int v:queue) counts[v]={};
        queue.clear();
    }
    Colors colors(int v,bool inner,int zone,int pos) const {
        auto [l,r,c]=counts[v];
        Colors x=inner?Colors{c,l,r}:Colors{l+r,c,refs[v]-l-r-c};
        auto &node=tree.nodes[v];
        x[zone]=node.start<=pos && pos<node.stop;
        return x;
    }
    int rank(int i) const {
        if(i<=hits.front().first) return 0;
        if(i>hits.back().first) return int(hits.size());
        return int(lower_bound(hits.begin(),hits.end(),make_pair(i,-1))-hits.begin());
    }
    void scatter(int a,int b,const Votes &v) {
        add(changes[a],v);
        for(int j=0;j<4;++j) changes[b][j]-=v[j];
    }
    // The needed median is always on a path connecting two marked colours.
    // For O with implicit D, these are two of A, C, and the singleton.
    template<class Emit> void scatter_all(int id,bool inner,int zone,bool reverse,Emit emit) {
        int pos=tree.position[id],n=int(hits.size());
        need(pos>=0 && n);
        changes.assign(n+1,Votes{});
        const auto full=colors(0,inner,zone,pos);
        for(int v:queue) {
            const auto &node=tree.nodes[v];
            if(node.tip) continue;
            Colors up=colors(v,inner,zone,pos);
            for(int j=0;j<3;++j) up[j]=full[j]-up[j];
            Votes sum=products(up);
            for(int ch=node.first;ch>=0;ch=tree.nodes[ch].next)
                add(sum,products(colors(ch,inner,zone,pos)));
            int a=rank(node.start),b=rank(node.stop);
            if(a>0||b<n) {
                auto mass=median(full,up,sum);
                if(a>0) scatter(0,a,mass);
                if(b<n) scatter(b,n,mass);
            }
            if(a==b) continue;
            for(int ch=node.first;ch>=0;ch=tree.nodes[ch].next) {
                int l=rank(tree.nodes[ch].start),r=rank(tree.nodes[ch].stop);
                if(l==r) continue;
                scatter(l,r,median(full,colors(ch,inner,zone,pos),sum));
            }
        }
        Votes total{};
        for(int j=0;j<n;++j) {
            add(total,changes[j]);
            Votes result=total;
            // Moving e into t's colour preserves e|t pairing, but swaps
            // the two other possible partners. Polytomies are unchanged.
            if(reverse) swap(result[(zone+1)%3],result[(zone+2)%3]);
            emit(hits[j].second,result);
        }
        add(total,changes[n]);
        need(total==Votes{});
    }
};

struct Batch {
    int w,sites;
    bool inner;
    vector<Profile> profiles;
    vector<Row> data;
    vector<int> sides[3],roles[3];
    Int certified=0,expanded=0,sole=0,uncertain=0,changed=0,measured=0;
    Batch(int width,const vector<bool> &anchor,int count)
        : w(width),sites(count),profiles(w),data(w*sites) {
        int q;
        cin>>q;
        need(cin && (q==0||q==1));
        inner=bool(q);
        vector<bool> used(MAXTIP);
        for(auto &side:sides) {
            int n;
            cin>>n;
            need(cin && n>=0 && n<MAXTIP);
            side.resize(n);
            for(int &tip:side) {
                cin>>tip;
                need(cin && tip>0 && tip<MAXTIP && anchor[tip] && !used[tip]);
                used[tip]=true;
            }
        }
        if(inner) {
            roles[0]=sides[2]; roles[1]=sides[0]; roles[2]=sides[1];
        } else {
            roles[0]=sides[0];
            roles[0].insert(roles[0].end(),sides[1].begin(),sides[1].end());
            roles[1]=sides[2];
            for(int i=1;i<MAXTIP;++i) if(anchor[i]&&!used[i]) roles[2].push_back(i);
        }
        for(auto &e:profiles) {
            e.read();
            need(e.tip>0 && e.tip<MAXTIP && !anchor[e.tip] && !used[e.tip]);
            used[e.tip]=true;
        }
        need(cin.get()=='\n');
        need(bool(cin.read(reinterpret_cast<char*>(data.data()),data.size()*sizeof(Row))));
        for(int i=0;i<w;++i) profiles[i].certify(data,w,i,inner);
    }
    void send(int col,int t,const Verdict &v) {
        cout<<col<<' '<<t;
        v.print();
        if(v.uncertain()) ++uncertain;
        ++changed;
    }
    void one(int col,int zone) {
        const auto &e=profiles[col];
        need(e.singles[zone]==e.base.n[0] && e.base.n[0]>0);
        send(col,roles[zone][0],Verdict{{0,0,0},{'0','0','0'}});
        cout<<'\n';
        ++sole;
    }
    void many(int zone,vector<Site>& trees,const vector<int> &cols) {
        const auto &ids=roles[zone];
        const int m=int(ids.size()),k=int(cols.size());
        vector<Votes> after(sites*m*k);
        vector<int> present,available;
        for(int j=0;j<sites;++j) {
            auto &tree=trees[j];
            present.clear();
            for(int i=0;i<k;++i) {
                auto &r=data[j*w+cols[i]];
                if(!r.total()) continue;
                need(tree.location[profiles[cols[i]].tip]>=0);
                present.push_back(i);
            }
            if(present.empty()) continue;
            available.clear();
            for(int t=0;t<m;++t)
                if(tree.location[ids[t]]>=0) available.push_back(t);
            int seen=int(available.size());
            need(seen>0);
            auto at=[&](int i,int t)->Votes& { return after[(i*m+t)*sites+j]; };
            for(int i:present) {
                auto &cell=data[j*w+cols[i]];
                need(seen==cell.size(zone,inner));
                for(int t=0;t<m;++t) at(i,t)=cell.v;
            }
            if(seen==1) {
                for(int i:present) at(i,available[0])=Votes{};
                continue;
            }
            const bool reverse=present.size()<available.size();
            tree.prepare(sides,profiles,cols,reverse);
            tree.hits.clear();
            auto ep=[&](int i){return profiles[cols[i]].tip;};
            auto deduct=[&](int i,int t,const Votes& gone) {
                auto& v=at(i,t);
                for(int z=0;z<4;++z) {
                    need(gone[z]>=0 && gone[z]<=v[z]);
                    v[z]-=gone[z];
                }
                need(accumulate(gone.begin(),gone.end(),Int(0))*seen==data[j*w+cols[i]].total());
                ++measured;
            };
            if(reverse) {
                for(int t:available) tree.hits.emplace_back(tree.tree.position[ids[t]],t);
                sort(tree.hits.begin(),tree.hits.end());
                for(int i:present)
                    tree.scatter_all(ep(i),inner,zone,true,[&](int t,const Votes &v){deduct(i,t,v);});
            } else {
                for(int i:present) tree.hits.emplace_back(tree.tree.position[ep(i)],i);
                sort(tree.hits.begin(),tree.hits.end());
                for(int t:available)
                    tree.scatter_all(ids[t],inner,zone,false,[&](int i,const Votes &v){deduct(i,t,v);});
            }
            tree.clear();
            for(int i:present) {
                Votes sum{};
                for(int t:available) add(sum,at(i,t));
                const auto &v=data[j*w+cols[i]].v;
                for(int z=0;z<4;++z) need(sum[z]==(seen-1)*v[z]);
            }
        }
        for(int i=0;i<k;++i) for(int t=0;t<m;++t) {
            Window result;
            const Votes *seq=after.data()+(i*m+t)*sites;
            for(int j=0;j<sites;++j) {
                Int total=accumulate(seq[j].begin(),seq[j].end(),Int(0));
                if(total) result.add(j,seq[j],total);
            }
            auto v=result.result();
            if(v.different(profiles[cols[i]].base)) {
                send(cols[i],ids[t],v);
                if(v.uncertain()) for(int j=0;j<sites;++j) for(Int x:seq[j]) cout<<' '<<x;
                cout<<'\n';
            }
        }
    }
    void solve(vector<Site>& trees) {
        for(int z=0;z<3;++z) {
            vector<int> active;
            int m=int(roles[z].size());
            for(int i=0;i<w;++i) {
                if(!profiles[i].expand[z]) {
                    certified+=m;
                    continue;
                }
                need(m>0);
                expanded+=m;
                if(m==1) one(i,z);
                else active.push_back(i);
            }
            int step=4000000/(max(1,m)*sites);
            for(int i=0;i<int(active.size());i+=max(1,step)) {
                int j=min(int(active.size()),i+max(1,step));
                many(z,trees,vector<int>(active.begin()+i,active.begin()+j));
            }
        }
        cout<<"# "<<certified<<' '<<expanded<<' '<<sole<<' '<<measured<<' '
            <<uncertain<<' '<<changed<<'\n'<<flush;
    }
};

int main() try {
    ios::sync_with_stdio(false); cin.tie(nullptr);
    Int little=1;
    need(*reinterpret_cast<unsigned char*>(&little)==1);
    int n,k;
    cin>>n>>k;
    need(cin && n>0 && n<MAXTIP && k>0 && k<=1005);
    vector<bool> anchor(MAXTIP);
    for(int j=0;j<n;++j) {
        int t;
        cin>>t;
        need(cin && t>0 && t<MAXTIP && !anchor[t]);
        anchor[t]=true;
    }
    vector<Site> trees;
    trees.reserve(k);
    for(int i=0;i<k;++i) {
        string raw;
        cin>>raw;
        need(bool(cin));
        trees.emplace_back(raw,anchor);
    }
    for(int w;cin>>w;) {
        need(w>0 && w<=1530);
        Batch group(w,anchor,k);
        group.solve(trees);
    }
    need(cin.eof());
    return 0;
} catch(const exception& e) {
    cerr<<e.what()<<'\n'; return 1;
}
