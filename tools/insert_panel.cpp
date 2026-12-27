#include "insert_kernel.hpp"

constexpr I NEG=numeric_limits<I>::min();
constexpr I SCALE=I(1)<<26;

struct Ranked {
    I score=NEG,second=NEG;
    vector<int> edges;
    void offer(int i,I v) {
        if (v>score) {
            second=score; score=v;
            edges.clear();
        } else if (v<score && v>second) second=v;
        if (v==score) edges.push_back(i);
    }
};

string ranges(const vector<int> &v) {
    ostringstream s;
    for (size_t j=0;j<v.size();++j) {
        if (j) s<<',';
        int start=v[j];
        s<<start;
        while (j+1<v.size() && v[j+1]==v[j]+1) ++j;
        if (v[j]!=start) s<<'-'<<v[j];
    }
    return s.str();
}

struct Column {
    int present=0,valid=0,varies=0,changed=0,disjoint=0;
    I total=0,units=NEG;
    Ranked overall,half[2],omitted;
    vector<int> normalized;
};

struct Panel {
    Reference ref;
    int q,ext,anchors;
    vector<Column> meta;
    vector<I> even,odd,normalized;
    vector<int> hits;
    bool full=false;
    explicit Panel(bool complete):ref(false,3),full(complete) {
        anchors=ref.n[1].size;
        require(bool(cin>>ext) && ext>=0 && anchors+ext<ref.bound && anchors>=2 &&
                ref.length==2*anchors-1,"wrong input sizes");
        q=ref.bound-anchors-ext;
        size_t cells=size_t(ref.length+1)*q;
        require(cells<=50000000,"project the reference to the matched material first");
        meta.resize(q);
        even.resize(cells); odd.resize(cells); normalized.resize(cells);
    }

    void add(const Trial &gene,int phase) {
        auto &acc=phase?odd:even;
        for (int k:gene.active) {
            ++meta[k].present;
            if (gene.total) {
                ++meta[k].valid;
                meta[k].total+=gene.total;
            }
        }
        if (!gene.total) return;
        require(gene.total<numeric_limits<I>::max()/SCALE,"unsafe normalized scale");
        const auto &index=gene.active;
        for (int i=1;i<=ref.length;++i) {
            size_t start=size_t(i)*q;
            size_t local=size_t(i)*index.size();
            for (size_t z=0;z<index.size();++z) {
                I delta=gene.cells[local+z];
                require(-gene.total<=delta && delta<=gene.total,"placement outside possible triple total");
                size_t k=start+index[z];
                acc[k]+=delta;
                // Floor for negative arguments as well. Every per-gene
                // normalized difference lies in [rounded,rounded+1)/SCALE.
                I raw=delta*SCALE;
                normalized[k]+=raw>=0 ? raw/gene.total : -1-((-raw-1)/gene.total);
            }
        }
    }

    void rank() {
        for (int i=1;i<=ref.length;++i)
            for (int j=0;j<q;++j) {
                Column &c=meta[j];
                size_t pos=size_t(i)*q+j;
                c.half[0].offer(i,even[pos]);
                c.half[1].offer(i,odd[pos]);
                even[pos]+=odd[pos];
                c.overall.offer(i,even[pos]);
                c.units=max(c.units,normalized[pos]);
            }
        for (int i=1;i<=ref.length;++i)
            for (int j=0;j<q;++j) {
                Column &c=meta[j];
                size_t pos=size_t(i)*q+j;
                if (normalized[pos]+max(1,c.valid)>c.units) c.normalized.push_back(i);
                if (full) cout<<j+1<<'\t'<<i<<'\t'<<even[pos]<<'\t'<<normalized[pos]<<'\n';
            }
        vector<I>().swap(odd);
        vector<I>().swap(normalized);
        hits.resize(even.size());
    }

    void leave_one_out(const Trial &g, size_t locus, ostream *out) {
        if (!g.total || g.active.empty()) return;
        vector<bool> informative(g.active.size());
        for (int j:g.active) meta[j].omitted=Ranked{};
        for (int i=1;i<=ref.length;++i)
            for (size_t z=0;z<g.active.size();++z) {
                I d=g.cells[i*g.active.size()+z];
                int j=g.active[z];
                if (d) informative[z]=true;
                meta[j].omitted.offer(i,even[size_t(i)*q+j]-d);
            }
        for (size_t z=0;z<g.active.size();++z) {
            int j=g.active[z];
            Column &c=meta[j];
            c.varies+=informative[z];
            if (c.overall.edges!=c.omitted.edges) {
                ++c.changed;
                bool common=false;
                for (int e:c.omitted.edges) if (even[size_t(e)*q+j]==c.overall.score) common=true;
                c.disjoint+=!common;
            }
            if (out && (c.normalized.size()>1 || c.overall.edges!=c.omitted.edges)) {
                *out<<j+1<<'\t'<<locus<<'\t'<<g.total<<'\t';
                if (c.normalized.size()>1) {
                    bool first=true;
                    for (int e:c.normalized) {
                        if (!first) *out<<',';
                        *out<<g.cells[size_t(e)*g.active.size()+z];
                        first=false;
                    }
                }
                *out<<'\t';
                if (c.overall.edges!=c.omitted.edges) *out<<ranges(c.omitted.edges);
                *out<<'\n';
            }
            for (int e:c.omitted.edges) ++hits[size_t(e)*q+j];
        }
    }

    void report() const {
        cout<<"query\tpresent\tvalid\tvarying\ttrials\tbest\tgap\toptima\teven\todd\tnormalized_bound\tchanged\tdisjoint\tunion\tintersection\n";
        for (int j=0;j<q;++j) {
            auto &c=meta[j];
            vector<int> any,all;
            for (int i=1;i<=ref.length;++i) {
                int count=hits[size_t(i)*q+j];
                if (count>0) any.push_back(i);
                if (count==c.valid && count) all.push_back(i);
            }
            cout<<j+1<<'\t'<<c.present<<'\t'<<c.valid<<'\t'<<c.varies<<'\t'<<c.total
                <<'\t'<<c.overall.score<<'\t';
            if (c.overall.second!=NEG) cout<<c.overall.score-c.overall.second;
            cout<<'\t'<<ranges(c.overall.edges)<<'\t'<<ranges(c.half[0].edges)<<'\t'
                <<ranges(c.half[1].edges)<<'\t'<<ranges(c.normalized)<<'\t'<<c.changed<<'\t'
                <<c.disjoint<<'\t'<<ranges(any)<<'\t'<<ranges(all)<<'\n';
        }
    }
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        bool full=argc>=2 && string(argv[1])=="--full";
        int next=1+int(full);
        ofstream evidence;
        bool report=argc==next+2 && string(argv[next])=="--records";
        require(argc==next || report,"invalid option");
        if (report) {
            evidence.open(argv[next+1]);
            require(bool(evidence),"cannot write records");
            evidence<<"query\tindex\ttrials\tdeltas\tomitted\n";
        }
        Panel p(full);
        vector<string> genes;
        set<string> ids;
        string id,tree;
        while (cin>>id) {
            require(genes.size()<10000 && ids.insert(id).second && bool(cin>>tree),"missing or repeated tree");
            genes.push_back(tree);
        }
        require(cin.eof() && !genes.empty(),"empty input");
        for (int phase=0;phase<2;++phase) {
            for (size_t j=0;j<genes.size();++j) {
                Unrooted g(p.ref,genes[j]);
                Trial test(p.ref,g,p.ext);
                test.run();
                if (!phase) p.add(test,int(j%2));
                else p.leave_one_out(test,j+1,report? &evidence : nullptr);
            }
            if (!phase) p.rank();
        }
        if (report) { evidence.close(); require(evidence.good(),"cannot finalize records"); }
        p.report();
        require(cout.good(),"output failed");
    } catch (const exception &e) {
        cerr<<"insert_panel: "<<e.what()<<'\n';
        return 1;
    }
}
