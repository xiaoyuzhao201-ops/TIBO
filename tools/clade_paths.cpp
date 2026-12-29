// G72. Compiled together with the frozen path and interval types from G54.
// Each intervention is an entire G10 clade projected to one reference panel.
#include "g54_types.hpp"

struct Action {
    int id;
    vector<int> tips;
};
using Plan = vector<Action>;

struct Certificate {
    int count=0;
    Bound scores[3];
    // Bound all deletions of at most 'cap' tips on a single arm at once.
    // 'false' means even the coverage of this marker could change.
    bool add(const Cell &cell, U total, int width, int cap) {
        if (width<=cap) return false;
        U drop=total/width*cap, den=total-drop;
        ++count;
        for (int i=0;i<3;++i) {
            U val=cell.votes[i];
            U low=(max(val,drop)-drop)*SCALE/den;
            U high=(min(val,den)*SCALE+den-1)/den;
            auto &s=scores[i];
            s.l+=low; s.h+=high; s.ml=max(s.ml,low); s.mh=max(s.mh,high);
        }
        return true;
    }
    char decision() const {
        if (count<2) return count?'1':'0';
        U half=(count-1)*(SCALE/2);
        char grade='M';
        for (int i=0;i<3;++i) {
            const auto &s=scores[i];
            if (s.l-s.ml>half) return "ABC"[i];
            if (s.h-s.mh>half) grade='?';
        }
        return grade;
    }
};

struct Baseline {
    int focus, count, even;
    string code;
};

struct Experiment {
    const vector<Tree> &trees;
    const vector<bool> &registered;
    const Plan &actions;
    Field work;
    int limit;
    U fixed=0, disjoint=0, entire=0, traced=0, unmeasured=0, unresolved=0;

    bool certified(const vector<Cell> &cells, int w, int i, const Baseline &base,
                   int q, int axis, int cap) const {
        int arm=q ? array<int,3>{3,0,1}[axis] : axis+1;
        Certificate c[3];
        for (int j=0;j<int(trees.size());++j) {
            const auto &v=cells[j*w+i];
            U n=accumulate(v.votes.begin(),v.votes.end(),U(0));
            if (!n) continue;
            check(n<=U(-1)/(SCALE+1) && v.size[arm] && !(n%v.size[arm]),"unsafe denominator");
            if (!c[0].add(v,n,v.size[arm],cap)) return false;
            c[1+j%2].add(v,n,v.size[arm],cap);
        }
        check(c[0].count==base.count && c[1].count==base.even,"old coverage");
        for (int z=0;z<3;++z) {
            char v=c[z].decision();
            if (v=='?') return false;
            check(v==base.code[z],"grade outside certified interval");
        }
        return true;
    }

    void resolve(const vector<Cell> &cells, int w, int i, const Baseline &base,
                 int q, int axis, const vector<int> arms[3], const vector<int> &ids) {
        // All members of a plan occupy the same role. No sampled quartet can
        // contain two withdrawn tips in that role. Calculate the numerator once.
        using Counts=array<Int,4>;
        vector<array<Group,3>> grades(ids.size());
        vector<Counts> detail(ids.size()*trees.size());
        vector<int> f{base.focus};
        vector<I4> contribution(limit+1);
        for (int j=0;j<int(trees.size());++j) {
            const auto &tree=trees[j];
            const auto &v=cells[j*w+i];
            Int n=accumulate(v.votes.begin(),v.votes.end(),Int(0));
            if (!n) continue;
            work.start(tree,arms,f,!q,axis==2);
            int u=tree.leaf[base.focus];
            I3 counts=q ? I3{v.size[3],v.size[0],v.size[1]} : I3{v.size[1],v.size[2],v.size[3]};
            check(u>=0 && work.marks[0].n==counts && product(counts)==n
                  && U(n)<=U(-1)/(SCALE+1),"changed G40 denominator");
            I4 sums{};
            for (int t:arms[axis]) {
                int vertex=tree.leaf[t];
                if (vertex<0) continue;
                auto x=work.involving(tree,u,vertex,axis);
                check(accumulate(x.begin(),x.end(),Int(0))==n/counts[axis],"tip product");
                for (int k=0;k<4;++k) {
                    check(x[k]>=0 && x[k]<=v.votes[k],"tip contribution");
                    sums[k]+=x[k];
                }
                contribution[t]=x;
            }
            check(sums==v.votes,"path sums differ from G40");
            for (size_t r=0;r<ids.size();++r) {
                I4 y=v.votes;
                Int m=n;
                for (int t:actions[ids[r]].tips) {
                    if (tree.leaf[t]<0) continue;
                    for (int k=0;k<4;++k) y[k]-=contribution[t][k];
                    m-=n/counts[axis];
                }
                check(*min_element(y.begin(),y.end())>=0 &&
                      accumulate(y.begin(),y.end(),Int(0))==m,"multi-tip accounting");
                grades[r][0].add(m,y);
                grades[r][1+j%2].add(m,y);
                detail[r*trees.size()+j]={m,y[0],y[1],y[2]};
            }
            work.end();
        }
        for (size_t r=0;r<ids.size();++r) {
            auto &g=grades[r];
            string code;
            for (auto &a:g) code+=a.result();
            if (code==base.code && g[0].count==base.count && g[1].count==base.even) continue;
            cout<<i<<' '<<actions[ids[r]].id<<' '<<g[0].count<<' '<<g[1].count<<' '<<code;
            if (code.find('?')!=string::npos) {
                ++unresolved;
                for (size_t j=0;j<trees.size();++j) {
                    auto &d=detail[r*trees.size()+j];
                    if (d[0]) cout<<' '<<j<<' '<<d[0]<<' '<<d[1]<<' '<<d[2]<<' '<<d[3];
                }
            }
            cout<<'\n';
        }
    }

    void block(int w,int q) {
        vector<int> arms[3], partial[3], complete;
        vector<int> side(limit+1,-1);
        for (int k=0;k<(q?3:2);++k) {
            for (int r=number(0,limit);r>0;--r) {
                int t=number(1,limit);
                check(registered[t] && side[t]<0,"duplicate or nonreference tip");
                arms[k].push_back(t);
                side[t]=k;
            }
        }
        if (!q) for (int t=1;t<=limit;++t) if (registered[t] && side[t]<0) {
            arms[2].push_back(t);
            side[t]=2;
        }
        vector<Baseline> items(w);
        for (auto &e:items) {
            e.focus=number(1,limit);
            e.count=number(0,int(trees.size()));
            e.even=number(0,e.count);
            check(!registered[e.focus] && bool(cin>>e.code) && e.code.size()==3,"invalid profile");
        }
        check(cin.get()=='\n',"invalid cell separator");
        vector<Cell> cells(w*trees.size());
        check(bool(cin.read(reinterpret_cast<char*>(cells.data()),cells.size()*sizeof(Cell))),"missing cells");
        if (any_of(arms,arms+3,[](const auto &a){return a.empty();})) {
            for (auto &e:items) check(!e.count,"measurement without a role");
            unmeasured+=w*actions.size();
            cout<<"end\n"<<flush;
            return;
        }
        int cap[3]={};
        int outside=0;
        for (int r=0;r<int(actions.size());++r) {
            int lost[3]={};
            for (int tip:actions[r].tips) if (side[tip]>=0) ++lost[side[tip]];
            int k=-1;
            bool full=false;
            for (int j=0;j<3;++j) {
                if (lost[j]) k=j;
                if (lost[j]==int(arms[j].size())) full=true;
            }
            if (k<0) ++outside;
            else if (full) complete.push_back(r);
            else {
                check(lost[k]==int(actions[r].tips.size()),"nonlaminar partial deletion");
                partial[k].push_back(r); cap[k]=max(cap[k],lost[k]);
            }
        }
        for (int i=0;i<w;++i) {
            const auto &e=items[i];
            if (!e.count) {unmeasured+=actions.size(); continue;}
            disjoint+=outside; entire+=complete.size();
            for (int r:complete) cout<<i<<' '<<actions[r].id<<" 0 0 000\n";
            for (int k=0;k<3;++k) if (cap[k]) {
                if (certified(cells,w,i,e,q,k,cap[k])) fixed+=partial[k].size();
                else {
                    traced+=partial[k].size();
                    resolve(cells,w,i,e,q,k,arms,partial[k]);
                }
            }
        }
        cout<<"end\n"<<flush;
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        U little=1;
        check(*reinterpret_cast<unsigned char*>(&little)==1,"little endian required");
        int limit=number(1,65535), count=number(1,1005);
        vector<bool> refs(limit+1);
        for (int j=number(1,limit);j>0;--j) {
            int t=number(1,limit); check(!refs[t],"duplicate reference"); refs[t]=true;
        }
        vector<Tree> trees;
        for (int j=0;j<count;++j) {
            string raw; check(bool(cin>>raw),"missing numerical tree"); trees.emplace_back(raw,limit,refs);
        }
        Plan actions(number(1,20475));
        for (auto &a:actions) {
            a.id=number(1,20475);
            a.tips.resize(number(2,8));
            int prior=0;
            for (int &t:a.tips) {
                t=number(prior+1,limit);
                check(refs[t],"unregistered withdrawal"); prior=t;
            }
        }
        Experiment run{trees,refs,actions,Field(limit),limit};
        int w;
        while ((w=number(0,1530))) run.block(w,number(0,1));
        cout<<run.fixed<<' '<<run.disjoint<<' '<<run.entire<<' '
            <<run.traced<<' '<<run.unmeasured<<' '<<run.unresolved<<'\n';
    } catch (const exception &e) {cerr<<e.what()<<'\n'; return 2;}
}
