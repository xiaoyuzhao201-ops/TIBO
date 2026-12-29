// G38. Compare substitution of one of two fixed leaves, with the other
// three roles held exactly constant. Read pre-registered integer panels only.
#include "tricolor.hpp"
#include <numeric>

using namespace tricolor;
using namespace std;

struct Axis {
    const RawTree *tree=nullptr;
    int left=-1,right=-1;
    vector<int> path,order,parent;
    vector<Junction> nodes;

    void orient(const RawTree &t,int a,int b) {
        tree=&t;
        left=a;
        right=b;
        if(a<0 && b<0) return;
        if(a<0) a=b;
        if(b<0) b=a;
        // Vertex numbers increase along each root path. Move the larger
        // preorder number up until the connecting path is complete.
        path.clear();
        vector<int> back;
        while(a!=b) {
            check(a>=0 && b>=0,"disconnected path");
            if(a>b) {path.push_back(a);a=t.parent[a];}
            else {back.push_back(b);b=t.parent[b];}
        }
        path.push_back(a);
        path.insert(path.end(),back.rbegin(),back.rend());
        parent.assign(t.parent.size(),-2);
        order=path;
        for(int k:path) parent[k]=-1;
        for(size_t i=0;i<order.size();++i) {
            int u=order[i];
            t.adjacent(u,[&](int j) {
                if(parent[j]==-2) {
                    parent[j]=u;
                    order.push_back(j);
                }
            });
        }
        check(order.size()==t.parent.size(),"disconnected branch");
        nodes.resize(order.size());
    }

    I4 visit(bool from_left) const {
        Component last;
        for(size_t j=0;j<path.size();++j) {
            Junction p=nodes[path[from_left?path.size()-1-j:j]];
            p.include(last);
            last=p.close();
        }
        return last.votes();
    }

    // In order X,D,Y: a role separated from the other two by its
    // position nearest the selected Z gives XZ, DZ (=XY), YZ.
    array<Int,16> pair_table(const I3 &counts,const I4 &a,const I4 &b) const {
        array<Int,16> joint{};
        I3 before{},after=counts;
        for(int vertex:path) {
            const Junction &p=nodes[vertex];
            for(int i=0;i<3;++i) after[i]-=p.n[i];
            for(int i=0;i<3;++i) {
                int j=(i+1)%3,k=(i+2)%3;
                // Three distinct attachment positions, middle one here.
                joint[i*4+j]+=before[i]*p.n[k]*after[j];
                joint[i*4+k]+=before[i]*p.n[j]*after[k];
                // The two tied positions can only change a resolution
                // if their leaves arrive along different off-axis edges.
                Int split=p.n[j]*p.n[k]-p.pairs[i];
                check(split>=0,"negative split count");
                joint[i*4+3]+=before[i]*split;
                joint[3*4+i]+=after[i]*split;
            }
            for(int i=0;i<3;++i) before[i]+=p.n[i];
        }
        // Every remaining case has the same direction at both endpoints.
        // Recover each diagonal cell from the independent row and column.
        for(int i=0;i<4;++i) {
            Int row=a[i],column=b[i];
            for(int j=0;j<4;++j) if(i!=j) {
                row-=joint[4*i+j];
                column-=joint[4*j+i];
            }
            check(row==column && row>=0,"unequal endpoint margins");
            joint[5*i]=row;
        }
        return joint;
    }

    void count(const vector<int> &present,const vector<int> &at,const vector<signed char> &role) {
        const bool has_a=left>=0,has_b=right>=0;
        I3 counts{};
        for(int k:present) if(role[k]>=0) ++counts[role[k]];
        I4 a{},b{};
        array<Int,16> cells{};
        if(product(counts) && (has_a || has_b)) {
            fill(nodes.begin(),nodes.end(),Junction{});
            for(int k:present) if(role[k]>=0) ++nodes[at[k]].n[role[k]];
            for(size_t pos=order.size();pos>path.size();--pos) {
                int k=order[pos-1];
                nodes[parent[k]].include(nodes[k].close());
            }
            if(has_a) a=visit(true);
            if(has_b) b=visit(false);
            if(has_a && has_b) cells=pair_table(counts,a,b);
        }
        check(accumulate(a.begin(),a.end(),Int(0))==product(counts)*has_a &&
              accumulate(b.begin(),b.end(),Int(0))==product(counts)*has_b,"missing triples");
        cout<<counts[0]<<' '<<int(has_a)<<' '<<int(has_b)<<' '<<counts[2]<<' '<<counts[1];
        for(Int v:a) cout<<' '<<v;
        for(Int v:b) cout<<' '<<v;
        for(Int v:cells) cout<<' '<<v;
        cout<<'\n';
    }
};

struct Mapping {
    int tree;
    vector<pair<int,int>> pairs;
    vector<int> at;
    Axis prepared;
};
struct Scope {
    vector<int> models,questions;
};

int main() {
    try {
        ios::sync_with_stdio(false);
        cin.tie(nullptr);
        int limit=number(5,100000),a=number(1,limit),b=number(1,limit);
        check(a!=b,"duplicate alternative");
        int n=number(1,1024);
        vector<vector<signed char>> plans(n,vector<signed char>(limit+1,-1));
        for(auto &q:plans) for(signed char role=0;role<3;++role) {
            for(int j=number(0,limit);j>0;--j) {
                int id=number(1,limit);
                check(q[id]<0 && id!=a && id!=b,"non-disjoint query");
                q[id]=role;
            }
        }
        int nt=number(1,32);
        vector<int> bounds(nt);
        for(int &k:bounds) k=number(1,100000);
        vector<RawTree> trees(nt);
        vector<Mapping> labels(number(1,64));
        for(auto &panel:labels) {
            panel.tree=number(0,nt-1);
            vector<bool> seen_src(bounds[panel.tree]+1),seen_dest(limit+1);
            for(int j=number(0,limit);j>0;--j) {
                int src=number(1,bounds[panel.tree]),id=number(1,limit);
                check(!seen_src[src] && !seen_dest[id],"mapping is not injective");
                panel.pairs.emplace_back(src,id);
                seen_src[src]=seen_dest[id]=true;
            }
        }
        vector<Scope> groups(number(1,256));
        for(auto &s:groups) {
            for(int j=number(1,int(labels.size()));j>0;--j) s.models.push_back(number(0,int(labels.size())-1));
            for(int j=number(1,n);j>0;--j) s.questions.push_back(number(0,n-1));
        }
        vector<int> present;
        string raw;
        int genes=number(1,10000);
        for(int i=0;i<genes;++i) {
            for(int j=0;j<nt;++j) {
                check(bool(cin>>raw),"missing locus");
                trees[j].read(raw,bounds[j]);
            }
            for(auto &p:labels) {
                auto &t=trees[p.tree];
                p.at.assign(limit+1,-1);
                for(auto [src,id]:p.pairs) p.at[id]=t.leaf[src];
                // Orientation depends on the intersection, not just this tree.
            }
            for(auto &s:groups) {
                present.clear();
                for(int id=1;id<=limit;++id) {
                    bool keep=true;
                    for(int m:s.models) if(labels[m].at[id]<0) {keep=false;break;}
                    if(keep) present.push_back(id);
                }
                bool seen_a=binary_search(present.begin(),present.end(),a);
                bool seen_b=binary_search(present.begin(),present.end(),b);
                for(int m:s.models) {
                    auto &p=labels[m];
                    p.prepared.orient(trees[p.tree],seen_a?p.at[a]:-1,seen_b?p.at[b]:-1);
                    for(int q:s.questions) p.prepared.count(present,p.at,plans[q]);
                }
            }
        }
        check(!(cin>>raw),"excess input");
        check(bool(cout.flush()),"incomplete output");
    } catch(const exception &e) {
        cerr<<e.what()<<'\n';
        return 2;
    }
}
