// Independent G36 enumeration. The numeric tips are G10 left IDs.
// Input and output streams are prepared and checked by replay.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
constexpr int LIMIT=20476;
using Zones=array<vector<int>,4>;
using Histogram=array<uint64_t,256>;

void require(bool ok) {
    if (!ok) throw runtime_error("invalid projected tree, alignment or totals");
}

// A range minimum between first visits on the Euler tour is the depth
// of the most recent common ancestor. Root placements are immaterial.
struct Tree {
    vector<int> parent, first, tip;
    vector<vector<uint16_t>> table;

    explicit Tree(const string& raw):tip(LIMIT,-1) {
        if (raw==".") return;
        vector<uint16_t> level;
        vector<int> path;
        bool next=true;
        require(!raw.empty() && raw.back()==';');
        for (size_t pos=0;pos<raw.size();) {
            char c=raw[pos++];
            if (c=='(' || (c>='0' && c<='9')) {
                require(next && (!path.empty() || parent.empty()));
                int node=int(parent.size());
                parent.push_back(path.empty()?-1:path.back());
                first.push_back(int(level.size()));
                level.push_back(uint16_t(path.size()));
                if (c=='(') {
                    path.push_back(node);
                    continue;
                }
                int x=c-'0';
                while (pos<raw.size() && raw[pos]>='0' && raw[pos]<='9') {
                    require(x<LIMIT);
                    x=x*10+raw[pos++]-'0';
                }
                require(x>0 && x<LIMIT && tip[x]<0);
                tip[x]=node;
                next=false;
            } else if (c==',') {
                require(!next && !path.empty());
                next=true;
                continue;
            } else if (c==')') {
                require(!next && !path.empty());
                path.pop_back();
            } else {
                require(c==';' && !next && path.empty() && pos==raw.size());
                break;
            }
            if (!path.empty()) level.push_back(uint16_t(path.size()-1));
        }
        require(level.size()+1==parent.size()*2);
        int n=int(level.size());
        table.push_back(std::move(level));
        for (int step=1;step*2<=n;step*=2) {
            const auto& prev=table.back();
            vector<uint16_t> layer(n-2*step+1);
            for (size_t i=0;i<layer.size();++i) layer[i]=min(prev[i],prev[i+step]);
            table.push_back(std::move(layer));
        }
    }

    uint16_t depth(int x,int y) const {
        int i=first[tip[x]],j=first[tip[y]];
        if (j<i) swap(i,j);
        int k=31-__builtin_clz(unsigned(j-i+1));
        return min(table[k][i],table[k][j+1-(1<<k)]);
    }

    // For any external tip d, walk up to the first ancestor meeting
    // at least one focal tip. Every LCA(d,f) is at or above that ancestor.
    vector<int> attachment(const vector<int>& focal,const vector<int>& outside) const {
        vector<int> closest(parent.size(),-1);
        for (int f:focal) {
            for (int v=tip[f]; v>=0 && closest[v]<0; v=parent[v]) closest[v]=v;
        }
        require(closest[0]==0);
        for (size_t i=1;i<parent.size();++i)
            if (closest[i]<0) closest[i]=closest[parent[i]];
        vector<int> result;
        result.reserve(outside.size());
        for (int d:outside) result.push_back(closest[tip[d]]);
        return result;
    }
};

template<size_t N>
struct Triple {
    uint16_t xz,xy,zy;
    const uint16_t *xd,*zd,*yd;
    int direction(size_t j) const {
        int a=max(xz,yd[j]),b=max(xy,zd[j]),c=max(zy,xd[j]);
        // The deepest pair forms a cherry. Tied overlapping deepest
        // pairs imply a simultaneous fork (all three maxima tie).
        if (a>b && a>c) return 0;
        if (b>a && b>c) return 1;
        if (c>a && c>b) return 2;
        require(a==b && b==c);
        return 3;
    }
};

template<size_t N>
void emit(const string& mode,const string& gene,const string& test,
          const array<int,4>& sizes,const Histogram& hist) {
    cout << mode << '\t' << gene << '\t' << test;
    uint64_t product=1,total=0;
    for (int n:sizes) {
        cout << '\t' << n;
        product*=n;
    }
    cout << '\t';
    for (int w=0;w<(1<<(2*N));++w) if (hist[w]) {
        if (total) cout << ',';
        for (int j=int(N)-1;j>=0;--j) cout << "ABCU"[(w>>(j*2))&3];
        cout << ':' << hist[w];
        total+=hist[w];
    }
    require(total==product);
    cout << '\n';
}

template<size_t N>
void audit(const string& mode,const string& gene,const string& test,const Zones& input,
           const array<const Tree*,N>& trees,const vector<bool>& revised,bool compress) {
    Zones visible;
    array<int,4> all{},clean{};
    for (int k=0;k<4;++k) for (int id:input[k]) {
        bool shared=true;
        for (const Tree* t:trees) shared=shared && t->tip[id]>=0;
        if (!shared) continue;
        visible[k].push_back(id);
        ++all[k];
        if (!revised[id]) ++clean[k];
    }
    Histogram base{},masked{};
    if (*min_element(all.begin(),all.end())>0) {
        vector<int> f,d,multiplicity,keep;
        for (int k=0;k<3;++k) f.insert(f.end(),visible[k].begin(),visible[k].end());
        if (compress) {
            array<vector<int>,N> attachment;
            for (size_t i=0;i<N;++i) attachment[i]=trees[i]->attachment(f,visible[3]);
            map<array<int,N>,int> groups;
            for (size_t j=0;j<visible[3].size();++j) {
                array<int,N> key;
                for (size_t i=0;i<N;++i) key[i]=attachment[i][j];
                auto result=groups.emplace(key,int(d.size()));
                int v=result.first->second;
                if (result.second) {
                    d.push_back(visible[3][j]);
                    multiplicity.push_back(0);
                    keep.push_back(0);
                }
                ++multiplicity[v];
                if (!revised[visible[3][j]]) ++keep[v];
            }
        } else {
            d=visible[3];
            multiplicity.assign(d.size(),1);
            for (int id:d) keep.push_back(!revised[id]);
        }
        array<vector<vector<uint16_t>>,N> link;
        for (size_t i=0;i<N;++i) {
            link[i].resize(f.size());
            for (size_t a=0;a<f.size();++a) {
                auto& row=link[i][a];
                row.reserve(d.size());
                for (int id:d) row.push_back(trees[i]->depth(f[a],id));
            }
        }
        const bool witness=mode=="1234" && test=="g33-e951c44c1b2590d269b8";
        for (int x=0;x<all[0];++x)
            for (int z=all[0];z<all[0]+all[1];++z)
                for (int y=all[0]+all[1];y<int(f.size());++y) {
                    array<Triple<N>,N> query;
                    for (size_t i=0;i<N;++i) {
                        const auto& t=*trees[i];
                        query[i]={t.depth(f[x],f[z]),t.depth(f[x],f[y]),t.depth(f[z],f[y]),
                                  link[i][x].data(),link[i][z].data(),link[i][y].data()};
                    }
                    const bool allowed=!(revised[f[x]] || revised[f[z]] || revised[f[y]]);
                    for (size_t j=0;j<d.size();++j) {
                        int word=0;
                        for (const auto& q:query) word=word*4+q.direction(j);
                        base[word]+=multiplicity[j];
                        if (allowed) masked[word]+=keep[j];
                        if (witness) {
                            cout<<"w\t"<<gene<<'\t'<<test<<'\t'<<f[x]<<'\t'<<f[z]<<'\t'
                                <<f[y]<<'\t'<<d[j]<<'\t';
                            for (int i=3;i>=0;--i) cout<<"ABCU"[(word>>(i*2))&3];
                            cout<<'\n';
                        }
                    }
                }
    }
    emit<N>(mode,gene,test,all,base);
    if (mode!="134") emit<N>(mode+"x",gene,test,clean,masked);
}

int main(int argc,char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    bool compress=argc==1;
    require(compress || (argc==2 && string(argv[1])=="--direct"));
    int n,m;
    cin>>n>>m;
    require(cin && n==50 && m==37);
    vector<bool> revised(LIMIT,false);
    for (int i=0;i<m;++i) {
        int id;
        cin>>id;
        require(id>0 && id<LIMIT && !revised[id]);
        revised[id]=true;
    }
    vector<pair<string,Zones>> tests(n);
    for (auto& [test,groups]:tests) {
        cin>>test;
        vector<bool> seen(LIMIT,false);
        for (auto& zone:groups) {
            int count;
            cin>>count;
            require(count>0 && count<LIMIT);
            zone.resize(count);
            for (int& id:zone) {
                cin>>id;
                require(id>0 && id<LIMIT && !seen[id]);
                seen[id]=true;
            }
        }
    }
    string gene;
    while (cin>>gene) {
        array<unique_ptr<Tree>,4> data;
        for (auto& t:data) {
            string text;
            cin>>text;
            require(bool(cin));
            t=make_unique<Tree>(text);
        }
        auto a=data[0].get(),b=data[1].get(),c=data[2].get(),d=data[3].get();
        for (const auto& [test,groups]:tests) {
            audit<3>("134",gene,test,groups,{a,c,d},revised,false);
            audit<3>("234",gene,test,groups,{b,c,d},revised,compress);
            audit<4>("1234",gene,test,groups,{a,b,c,d},revised,false);
        }
    }
    return 0;
}
