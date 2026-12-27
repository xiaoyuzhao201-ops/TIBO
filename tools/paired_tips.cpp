// Compare each registered or hypothetical pair of observations with every
// triple of joint reference observations. The left tree is binary.
// The right tree can have arbitrary multifurcations. See research note 117.
#include "poly_index.hpp"
#include <numeric>
#include <set>

using I=int64_t;
static I two(I x) {return x*(x-1)/2;}
static I three(I x) {return x*(x-1)*(x-2)/6;}

struct Triple {
    I a=0,b=0,c=0;
    void add(const Triple &d) {a+=d.a;b+=d.b;c+=d.c;}
    void subtract(const Triple &d) {a-=d.a;b-=d.b;c-=d.c;}
};

// A tip in direction d agrees if it lies with the selected colour,
// while the two others depart in distinct directions outside d.
static Triple score(const Sides &s,const Sides &sum,const Pairs &same) {
    I a=sum.a-s.a,b=sum.b-s.b,c=sum.c-s.c;
    return {s.a*(b*c-(same.bc-s.b*s.c)),s.b*(a*c-(same.ac-s.a*s.c)),s.c*(a*b-(same.ab-s.a*s.b))};
}

struct Compare {
    const Gene &ref;
    const Unrooted &t;
    const vector<int> &map_to_right,&serial,&lookup_left;
    const int controls;
    SparseTree g;
    vector<int> lo,hi,rank,first,right,active,position,marked,seen;
    vector<I> agree,unresolved;
    vector<Sides> counts;
    vector<Triple> events;

    Compare(const Gene &left,const Unrooted &other,const vector<int> &y,const vector<int> &lookup,const vector<int> &left_ids,int n)
      :ref(left),t(other),map_to_right(y),serial(lookup),lookup_left(left_ids),controls(n),g(t),lo(t.nodes.size()),hi(lo.size()),
       rank(y.size()),first(ref.n.size()),right(ref.n.size()),seen(lo.size()),counts(lo.size()) {
        int order=0;
        for (int k=1;k<int(ref.n.size());k++) {
            auto &v=ref.n[k];
            first[k]=order+1;
            if (v.tip) rank[v.tip]=++order;
            right[k]=first[k]+v.size-1;
        }
        // Only co-observed controls supply colours. Every co-observed
        // pair, including the controls themselves, supplies one query.
        for (int k=1;k<int(t.nodes.size());k++) {
            lo[k]=int(active.size());
            int id=serial[t.nodes[k].rank];
            int x=id ? lookup_left[id]:0;
            bool have=x && rank[x];
            g.size[k]=int(have && id<=controls);
            if (have) {
                active.push_back(id);
                position.push_back(rank[x]);
            }
            hi[k]=int(active.size());
        }
        for (int k=int(t.nodes.size())-1;k>1;k--) {
            int p=t.nodes[k].parent;
            hi[p]=max(hi[p],hi[k]);
            g.size[p]+=g.size[k];
        }
        marked.reserve(lo.size());
        events.resize(active.size()+1);
        agree.resize(active.size());
        unresolved.resize(active.size()+1);
    }

    void stars() {
        // An unresolved quartet has a unique centre with four distinct
        // occupied arms. For each possible target arm exclude that arm.
        const auto &nodes=t.nodes;
        const I n=g.size[1];
        for (int k=1;k<int(nodes.size());k++) {
            if (nodes[k].degree+(k!=1)<4) continue;
            I e1=n-g.size[k],e2=0,e3=0;
            for (int j=nodes[k].first;j;j=nodes[j].next) {
                I z=g.size[j];
                e3+=e2*z;e2+=e1*z;e1+=z;
            }
            auto remaining=[&](I d) {return e3-d*(e2-d*(n-d));};
            I up=remaining(n-g.size[k]);
            unresolved[0]+=up;
            unresolved[lo[k]]-=up;
            unresolved[hi[k]]+=up;
            for (int j=nodes[k].first;j;j=nodes[j].next) {
                I value=remaining(g.size[j]);
                unresolved[lo[j]]+=value;
                unresolved[hi[j]]-=value;
            }
        }
        partial_sum(unresolved.begin(),unresolved.end(),unresolved.begin());
    }

    void compute(int id,const vector<int> &tips,int a,int b) {
        Sides total{a,b,g.size[1]-a-b,0};
        if (!a || !b || !total.c) return;
        const Node &v=ref.n[id];
        int low=first[id],mid=right[v.child[0]],end=right[v.child[1]];
        const auto &nodes=t.nodes;
        // A median of three reference colours lies on an A--B path.
        int top=g.lca(tips.front(),tips.back());
        marked.clear();
        for (int x:tips) {
            auto start=marked.size();
            for (int j=x;seen[j]!=id;j=nodes[j].parent) {
                seen[j]=id;
                marked.push_back(j);
                if (j==top) break;
            }
            reverse(marked.begin()+start,marked.end());
        }
        Triple running;
        for (auto it=marked.rbegin();it!=marked.rend();it++) {
            int k=*it;
            if (nodes[k].rank) {
                int x=lookup_left[serial[nodes[k].rank]];
                counts[k]=rank[x]<=mid ? Sides{1,0,0,0}:Sides{0,1,0,0};
                continue;
            }
            Sides s;
            Pairs same;
            for (int j=nodes[k].first;j;j=nodes[j].next) {
                if (seen[j]!=id) counts[j]={0,0,g.size[j],0};
                s.add(counts[j]);
                same.add(counts[j]);
            }
            counts[k]=s;
            Sides up=total.minus(s);
            same.add(up);
            if (lo[k] || hi[k]!=int(active.size())) {
                Triple inc=score(up,total,same);
                running.add(inc);
                events[lo[k]].subtract(inc);
                events[hi[k]].add(inc);
            }
            for (int j=nodes[k].first;j;j=nodes[j].next) {
                if (lo[j]==hi[j]) continue;
                Triple inc=score(counts[j],total,same);
                events[lo[j]].add(inc);
                events[hi[j]].subtract(inc);
            }
        }
        for (int j=0;j<int(active.size());j++) {
            running.add(events[j]);
            events[j]={};
            int x=position[j];
            agree[j]+=(x<low || x>end) ? running.c:(x<=mid ? running.a:running.b);
        }
        events.back()={};
    }

    void run(const string &locus) {
        const auto &v=ref.n;
        stars();
        vector<vector<int>> lists(v.size());
        for (int i=int(v.size())-1;i>0;i--) {
            auto &here=lists[i];
            if (int x=v[i].tip) {
                int y=map_to_right[x],id=serial[y];
                if (id && id<=controls && g.at[y]) here.push_back(g.at[y]);
            } else {
                auto &a=lists[v[i].child[0]],&b=lists[v[i].child[1]];
                if (a.empty()) here.swap(b);
                else if (b.empty()) here.swap(a);
                else {
                    here.resize(a.size()+b.size());
                    merge(a.begin(),a.end(),b.begin(),b.end(),here.begin());
                    compute(i,here,int(a.size()),int(b.size()));
                    vector<int>().swap(a); vector<int>().swap(b);
                }
            }
        }
        int m=g.size[1];
        // Pair 0 is an explicit empty-locus record. A missing row must never be
        // ambiguous with an omitted locus or an interrupted computation.
        if (active.empty()) cout<<locus<<"\t0\t0\t0\t0\t0\n";
        for (size_t j=0;j<active.size();j++) {
            bool control=active[j]<=controls;
            I n=m-int(control),total=three(n);
            // Self-selection was credited once for each pair of other
            // controls at the two medians and never at a star.
            I good=agree[j]-(control?two(n):0),bad=total-good-unresolved[j];
            require(n>=0 && good>=0 && bad>=0 && unresolved[j]>=0,"invalid conditional counts");
            cout<<locus<<'\t'<<active[j]<<'\t'<<n<<'\t'<<good<<'\t'<<bad<<'\t'<<unresolved[j]<<'\n';
        }
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        int nleft,nright,anchor,pairs;
        require(bool(cin>>nleft>>nright>>anchor>>pairs) && nleft>=3 && nright>=3 &&
                nleft<=32768 && nright<=32768 && 0<=anchor && anchor<=pairs &&
                pairs<=min(nleft,nright) && pairs>0,"bad registry dimensions");
        vector<int> right(nleft+1),serial(nright+1),left(pairs+1),indices(nright+1);
        iota(indices.begin(),indices.end(),0);
        for (int i=1;i<=pairs;i++) {
            int x,y;
            require(bool(cin>>x>>y) && x>0 && x<=nleft && y>0 && y<=nright &&
                    !right[x] && !serial[y],"duplicate or invalid terminal");
            right[x]=y;serial[y]=i;left[i]=x;
        }
        set<string> used;
        string locus,a,b;
        while (cin>>locus) {
            require(bool(cin>>a>>b) && used.insert(locus).second,"invalid locus pair");
            Gene k(a,nleft);
            Unrooted z(indices,b);
            Compare(k,z,right,serial,left,anchor).run(locus);
        }
        require(cin.eof() && !used.empty() && bool(cout),"empty or incomplete input");
    } catch (const exception &e) {
        cerr<<"paired_tips: "<<e.what()<<'\n';
        return 1;
    }
}
