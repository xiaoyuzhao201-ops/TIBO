// Deterministic neighbour joining (or average linkage) for initial trees.
// Full NJ criterion; pruning uses a per-row upper bound on older row sums.
// The guides never override the gene-based score or determine eligibility.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;

struct Matrix {
    int n;
    vector<double> d;
    explicit Matrix(int n):n(n),d(size_t(n)*(n-1)/2) {}
    double &operator()(int a,int b) {
        int x=max(a,b),y=min(a,b);
        return d[size_t(x)*(x-1)/2+y];
    }
    void load(istream &input, int scale,const vector<int> &at) {
        vector<uint32_t> row(n);
        vector<pair<int,int>> missing;
        for (int i=1;i<n;i++) {
            input.read(reinterpret_cast<char*>(row.data()),4*i);
            if (!input) throw runtime_error("missing distance cells");
            for (int j=0;j<i;j++) {
                const unsigned count=row[j]&511,sum=row[j]>>9;
                if (!count) {
                    if (sum) throw runtime_error("inconsistent empty cell");
                    (*this)(at[i],at[j])=numeric_limits<double>::quiet_NaN();
                    missing.emplace_back(at[i],at[j]);
                } else {
                    if (sum<count) throw runtime_error("invalid nonempty cell");
                    (*this)(at[i],at[j])=double(sum)/count;
                }
            }
        }
        if (input.peek()!=EOF) throw runtime_error("extra input");
        // Fill only for the purpose of search. All distances used by a
        // two-leg path must be observed; never chain inferred quantities.
        vector<double> fillers;
        vector<double> lengths;
        for (auto [x,y]:missing) {
            lengths.clear();
            for (int i=0;i<n;i++) if (i!=x && i!=y) {
                double t=(*this)(x,i)+(*this)(y,i);
                if (isfinite(t)) lengths.push_back(t);
            }
            if (lengths.empty()) throw runtime_error("no observed bridge to missing pair");
            auto p=lengths.begin()+min(scale-1,int(lengths.size()-1));
            nth_element(lengths.begin(),p,lengths.end());
            fillers.push_back(*p);
        }
        for (size_t k=0;k<missing.size();k++) {
            auto [x,y]=missing[k];
            (*this)(x,y)=fillers[k];
        }
        cerr<<"distance matrix "<<n<<" missing "<<missing.size()<<" bridge order "<<scale<<endl;
    }
};

struct Row {
    int id,weight=1;
    double sum=0;
    string subtree;
    vector<uint16_t> older;
};

struct Joining {
    Matrix &dist;
    int n;
    bool nj;
    vector<Row> row;
    vector<int> index;
    vector<pair<double,int>> work;
    uint64_t considered=0,screened=0;
    Joining(Matrix &m,bool nj,const vector<int> &original):dist(m),n(m.n),nj(nj),row(n),index(2*n,-1) {
        for (int i=0;i<n;++i) {
            index[i]=i;
            row[i].id=i;
            row[i].subtree="x"+to_string(original[i]+1);
            for (int j=0;j<i;++j) {
                double d=dist(i,j);
                row[i].sum+=d;
                row[j].sum+=d;
            }
        }
        for (int i=0;i<n;++i) {
            init(i,i);
            if ((i+1)%4000==0) cerr<<"initialized "<<i+1<<endl;
        }
    }
    void init(int x,int id) {
        auto &r=row[x];
        r.id=id;
        index[id]=x;
        work.clear();
        for (int k=0;k<id;++k)
            if (int y=index[k];y>=0)
                work.emplace_back(dist(x,y),k);
        sort(work.begin(),work.end());
        vector<uint16_t> links;
        links.reserve(work.size());
        for (auto v:work) links.push_back(uint16_t(v.second));
        r.older.swap(links);
    }

    pair<int,int> choose(int m) {
        double best=numeric_limits<double>::infinity();
        double maximum=-best;
        pair<int,int> winner={-1,-1};
        const int coef=nj ? m-2 : 1;
        for (int id=0;id<2*n-m;++id) {
            int x=index[id];
            if (x<0) continue;
            Row &r=row[x];
            const double sx=nj ? r.sum:0;
            size_t dead=0;
            for (int k:r.older) {
                int y=index[k];
                ++screened;
                if (y<0) {++dead;continue;}
                const double a=coef*dist(x,y)-sx;
                // Alive distances in this row have never changed. Older
                // survivors have sum <= maximum. Roundoff can only relax
                // this break condition (one monotone subtraction).
                if (a-maximum>best) break;
                const double q=a-(nj?row[y].sum:0);
                ++considered;
                if (q<best || (q==best && make_pair(k,id)<winner)) {
                    best=q;
                    winner={k,id};
                }
            }
            if (dead>32 && dead*3>r.older.size()) {
                r.older.erase(remove_if(r.older.begin(),r.older.end(),
                    [&](int k){return index[k]<0;}),r.older.end());
            }
            maximum=max(maximum,sx);
        }
        if (!isfinite(best)) throw runtime_error("no joinable pair");
        return {index[winner.first],index[winner.second]};
    }

    string run(bool log) {
        for (int m=n;m>2;--m) {
            auto [x,y]=choose(m);
            Row &a=row[x],&b=row[y];
            if (log) cerr<<"join "<<a.id<<" "<<b.id<<"\n";
            const double xy=dist(x,y);
            index[a.id]=index[b.id]=-1;
            vector<uint16_t>().swap(b.older);
            a.sum=0;
            for (int k=0;k<2*n-m;k++) if (int z=index[k];z>=0) {
                double zx=dist(z,x),zy=dist(z,y);
                double dz=nj ? (zx+zy-xy)/2 : (a.weight*zx+b.weight*zy)/(a.weight+b.weight);
                row[z].sum+=dz-zx-zy;
                a.sum+=dz;
                dist(z,x)=dz;
            }
            a.subtree="("+a.subtree+","+b.subtree+")";
            a.weight+=b.weight;
            b.subtree.clear();
            init(x,2*n-m);
            if (m%1000==0) cerr<<"remaining "<<m<<" visited "<<screened<<" evaluated "<<considered<<endl;
        }
        vector<int> last;
        for (int i:index) if (i>=0) last.push_back(i);
        if (last.size()!=2) throw runtime_error("tree did not converge");
        return "("+row[last[0]].subtree+","+row[last[1]].subtree+");";
    }
};

int main(int argc,char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        if (argc!=4 && !(argc==5 && string(argv[4])=="shuffled"))
            throw runtime_error("usage: join <n> <nj|average> <positive bridge order> [shuffled]");
        int n=stoi(argv[1]),k=stoi(argv[3]),one=1;
        string method=argv[2];
        if (n<3 || n>32768 || k<=0 || (method!="nj" && method!="average") ||
            *reinterpret_cast<const unsigned char*>(&one)!=1) throw runtime_error("invalid options");
        Matrix data(n);
        vector<int> original(n),at(n);
        iota(original.begin(),original.end(),0);
        if (argc==5) {
            // Fixed, reproducible reordering of numeric IDs. Never use
            // the existing traversal for tie-breaking in this control.
            auto scramble=[](uint64_t i) {
                i+=0x9e3779b97f4a7c15ULL;
                i=(i^(i>>30))*0xbf58476d1ce4e5b9ULL;
                i=(i^(i>>27))*0x94d049bb133111ebULL;
                return i^(i>>31);
            };
            sort(original.begin(),original.end(),[&](int a,int b){return scramble(a)<scramble(b);});
        }
        for (int i=0;i<n;++i) at[original[i]]=i;
        data.load(cin,k,at);
        Joining alg(data,method=="nj",original);
        cout<<alg.run(n<=50)<<endl;
    } catch (const exception &e) {
        cerr<<"join: "<<e.what()<<endl;
        return 1;
    }
}
