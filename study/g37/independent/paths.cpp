// Unrooted quartet counts via the order of attachment along an A--B path.
// Input is the restricted numeric Newick form archived by G36.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

using std::array;
using std::vector;
using Count = std::int64_t;
static void check(bool ok) { if (!ok) throw std::runtime_error("inconsistent quartet input or sum"); }

struct Query {
    bool complement;
    array<vector<int>,4> sets;
};

struct Vertex {
    int parent, depth, lo, hi;
    vector<int> neighbors;
    int stamp = 0;
    array<int,2> counts{};
};

struct Tree {
    vector<Vertex> v;
    vector<int> leaf;
    vector<int> position;
    explicit Tree(const std::string& text): position(65536,-1) {
        if (text==".") return;
        int up=-1;
        for (std::size_t i=0; i<text.size(); ++i) {
            char ch=text[i];
            if (ch==',' || ch==';') continue;
            if (ch==')') {
                check(up>=0);
                v[up].hi=static_cast<int>(leaf.size());
                up=v[up].parent;
                continue;
            }
            int node=static_cast<int>(v.size());
            int pos=static_cast<int>(leaf.size());
            v.push_back({up,up<0?0:v[up].depth+1,pos,pos+1,{}});
            if (up>=0) {
                v[up].neighbors.push_back(node);
                v[node].neighbors.push_back(up);
            }
            if (ch=='(') {
                up=node;
                continue;
            }
            int key=0;
            while (i<text.size() && text[i]>='0' && text[i]<='9') {
                key=key*10+text[i++]-'0';
                check(key<65536);
            }
            --i;
            check(key>0 && position[key]==-1);
            position[key]=pos;
            leaf.push_back(node);
        }
        check(up==-1 && !v.empty() && v[0].hi==static_cast<int>(leaf.size()));
    }
};

struct Trial {
    array<int,4> n{};
    array<Count,4> votes{};
    void append(std::string& buffer) const {
        for (auto a:n) {
            check(a>=0 && a<=65535);
            buffer.push_back(static_cast<char>(a&255));
            buffer.push_back(static_cast<char>((a>>8)&255));
        }
        for (auto x:votes) {
            check(x>=0);
            for (int shift=0; shift<64; shift+=8)
                buffer.push_back(static_cast<char>((x>>shift)&255));
        }
    }
};

struct Survey {
    Tree& tree;
    vector<int> eligible, prefix, all;
    array<vector<int>,4> positions;
    array<int,4> order{}, sizes{};
    bool inverse;
    int stamp=0;
    vector<int> front,back;

    Survey(Tree& t, const Tree& third, const Tree& fourth, bool intersection) :
            tree(t), eligible(t.position), prefix(t.leaf.size()+1,0) {
        for (int id=0;id<static_cast<int>(eligible.size());id++) {
            if (eligible[id]<0) continue;
            if (intersection && (third.position[id]<0 || fourth.position[id]<0))
                eligible[id]=-1;
            else
                prefix[eligible[id]+1]=1;
        }
        for (int i=0;i<static_cast<int>(tree.leaf.size());i++) {
            if (prefix[i+1]) all.push_back(i);
            prefix[i+1]+=prefix[i];
        }
        for (auto& node:tree.v) node.stamp=0;
    }

    // Number of C and D leaves in a child subtree. The order of the
    // two larger colours is immaterial, including when a set is implicit.
    array<int,2> down(int node) {
        auto& u=tree.v[node];
        if (u.stamp!=stamp) {
            u.stamp=stamp;
            for (int j=0;j<2;j++) {
                int k=order[j+2];
                const auto& a=positions[k];
                int count=static_cast<int>(std::lower_bound(a.begin(),a.end(),u.hi)-
                                            std::lower_bound(a.begin(),a.end(),u.lo));
                if (inverse && k==3) count=prefix[u.hi]-prefix[u.lo]-count;
                u.counts[j]=count;
            }
        }
        return u.counts;
    }

    array<int,2> toward(int node,int neighbor) {
        if (tree.v[node].parent!=neighbor) return down(neighbor);
        auto local=down(node);
        return {sizes[order[2]]-local[0],sizes[order[3]]-local[1]};
    }

    void attach(int a,int b,array<Count,4>& out) {
        front.clear(); back.clear();
        int i=tree.leaf[a],j=tree.leaf[b];
        while (i!=j) {
            if (tree.v[i].depth>=tree.v[j].depth) {
                front.push_back(i); i=tree.v[i].parent;
            } else {
                back.push_back(j); j=tree.v[j].parent;
            }
        }
        front.push_back(i);
        front.insert(front.end(),back.rbegin(),back.rend());
        Count ab=0,ac=0,ad=0,unresolved=0;
        for (int m=1;m+1<static_cast<int>(front.size());m++) {
            int node=front[m],left=front[m-1],right=front[m+1];
            const auto& neighbors=tree.v[node].neighbors;
            if (neighbors.size()==2) continue;
            auto prior=toward(node,left);
            if (prior[0]==sizes[order[2]] && prior[1]==sizes[order[3]]) break;
            auto after=toward(node,right);
            int c=sizes[order[2]]-prior[0]-after[0];
            int d=sizes[order[3]]-prior[1]-after[1];
            ac+=Count(prior[0])*d;
            ad+=Count(prior[1])*c;
            if (c==0 || d==0) continue;
            // Both project to the same vertex. They must enter the
            // same off-path component for the AB | CD split to exist.
            Count same=Count(c)*d;
            if (neighbors.size()>3) {
                same=0;
                for (int other:neighbors) {
                    if (other==left || other==right) continue;
                    auto h=toward(node,other);
                    same+=Count(h[0])*h[1];
                }
            }
            ab+=same;
            unresolved+=Count(c)*d-same;
        }
        // X,Z,Y,D are 0,1,2,3. Each unordered split has its own XOR.
        out[(order[0]^order[1])-1]+=ab;
        out[(order[0]^order[2])-1]+=ac;
        out[(order[0]^order[3])-1]+=ad;
        out[3]+=unresolved;
    }

    Trial measure(const Query& q) {
        ++stamp;
        inverse=q.complement;
        for (int k=0;k<4;k++) {
            auto& x=positions[k];
            x.clear();
            for (int id:q.sets[k])
                if (eligible[id]>=0) x.push_back(eligible[id]);
            sizes[k]=static_cast<int>(x.size());
        }
        if (inverse) {
            // The fourth area is everything except X,Z,Y and the extra exclusions.
            for (int k=0;k<3;k++)
                positions[3].insert(positions[3].end(),positions[k].begin(),positions[k].end());
            sizes[3]=static_cast<int>(all.size())-static_cast<int>(positions[3].size());
        }
        Trial answer;
        answer.n=sizes;
        Count total=Count(sizes[0])*sizes[1]*sizes[2]*sizes[3];
        if (total==0) return answer;
        order={0,1,2,3};
        std::sort(order.begin(),order.end(),[&](int i,int j) {
            return sizes[i]==sizes[j] ? i<j : sizes[i]<sizes[j];
        });
        if (inverse && (order[0]==3 || order[1]==3)) {
            auto& excluded=positions[3];
            std::sort(excluded.begin(),excluded.end());
            vector<int> selected;
            std::set_difference(all.begin(),all.end(),excluded.begin(),excluded.end(),
                                std::back_inserter(selected));
            excluded.swap(selected);
            inverse=false;
        }
        for (int k=2;k<4;k++) {
            auto& xs=positions[order[k]];
            std::sort(xs.begin(),xs.end());
        }
        for (int x:positions[order[0]]) for (int y:positions[order[1]])
            attach(x,y,answer.votes);
        auto& v=answer.votes;
        check(v[0]+v[1]+v[2]+v[3]==total);
        return answer;
    }
};

int main(int argc,char** argv) {
    bool later=argc==2 && std::string(argv[1])=="--later";
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int queries=0,genes=0;
    std::cin>>queries>>genes;
    check(queries>0 && genes>0);
    vector<Query> questions(queries);
    for (auto& q:questions) {
        std::cin>>q.complement;
        for (auto& s:q.sets) {
            int n; std::cin>>n;
            s.resize(n);
            for (int& x:s) std::cin>>x;
        }
    }
    for (int g=0;g<genes;g++) {
        std::string text[4];
        for (auto& item:text) std::cin>>item;
        check(static_cast<bool>(std::cin));
        Tree third(text[2]),fourth(text[3]);
        for (int i=0;i<2;i++) {
            Tree early(text[i]);
            auto tally=[&](Tree& focal,const Tree& first,const Tree& second,bool joint) {
                Survey panel(focal,first,second,joint);
                std::string buffer;
                buffer.reserve(40*queries);
                for (const auto& q:questions) panel.measure(q).append(buffer);
                std::cout.write(buffer.data(),static_cast<std::streamsize>(buffer.size()));
            };
            if (later) {
                tally(third,early,fourth,true);
                tally(fourth,early,third,true);
            } else {
                tally(early,third,fourth,false);
                tally(early,third,fourth,true);
            }
        }
    }
    check(static_cast<bool>(std::cout));
}
