// Count xy|zw by deleting the vertices of the z--w path. Vertices of
// every remaining connected component can furnish any x,y it contains.
// Likewise delete z--x for xz|yw, and z--y for xw|yz.
// Tree order, child count and outgroup distance do not select a resolution.
#include "numeric_tree.hpp"

using Vec=array<long long,8>;
using Mat=array<long long,15>;
// X, Y0, Y1, Y2, Z, C, D0, D-other; products XYi, XWj, YiWj.
Mat product(const Vec &n) {
    Mat m{};
    for(int i=0;i<3;++i) {
        m[i]=n[0]*n[1+i];
        m[3+i]=n[0]*n[5+i];
        for(int j=0;j<3;++j) m[6+i*3+j]=n[1+i]*n[5+j];
    }
    return m;
}
template<size_t N>
void add(array<long long,N> &a,const array<long long,N> &b,int sign=1){
    for(size_t i=0;i<N;++i) a[i]+=sign*b[i];
}

void census(const Tree &t,const vector<int> &role) {
    int len=int(t.tip.size()),z=-1;
    Vec totals{};
    vector<Vec> mass(len);
    for(int v=0;v<len;++v){
        int k=role[t.tip[v]]-1;
        if (k<0) continue;
        ++totals[k]; mass[v][k]=1;
        if(k==4){ insist(z==-1);z=v; }
    }
    long long ans[3][3][3]{};
    if(z>=0 && totals[0]){
        vector<int> prev(len,-1),sequence{z};
        for(size_t i=0;i<sequence.size();++i) {
            int v=sequence[i];
            for(int other:t.links[v]) if (other!=prev[v]){
                insist(prev[other]==-1 && other!=z);
                prev[other]=v;
                sequence.push_back(other);
            }
        }
        insist(int(sequence.size())==len);
        vector<Mat> off(len);
        for(int i=len-1;i>0;--i){
            int v=sequence[i];
            add(mass[prev[v]],mass[v]);
            add(off[prev[v]],product(mass[v]));
        }
        insist(mass[z]==totals);
        for(int v:sequence){
            if(v==z) continue;
            // Off-path pairs at each vertex are added once on descent.
            add(off[v],off[prev[v]]);
            add(off[v],product(mass[v]),-1);
            int k=role[t.tip[v]]-1;
            if(k<0) continue;
            for(int i=0;i<3;++i)for(int j=0;j<3;++j){
                if(k==5+j) ans[i][j][0]+=off[v][i];
                if(k==0) ans[i][j][1]+=off[v][6+i*3+j];
                if(k==1+i) ans[i][j][2]+=off[v][3+j];
            }
        }
    }
    for(int y=0;y<4;++y)for(int w=0;w<3;++w){
        long long ny=0,nw=0,abc[3]{};
        for(int j=0;j<3;++j) if(w==j || (w==2 && j==1)) nw+=totals[5+j];
        for(int i=0;i<3;++i) if(y==0 || y==1+i){
            ny+=totals[1+i];
            for(int j=0;j<3;++j) if(w==j || (w==2 && j==1))
                for(int a=0;a<3;++a) abc[a]+=ans[i][j][a];
        }
        long long u=totals[0]*ny*totals[4]*nw-abc[0]-abc[1]-abc[2];
        insist(u>=0);
        cout<<totals[0]<<' '<<ny<<' '<<totals[4]<<' '<<nw<<' '
            <<abc[0]<<' '<<abc[1]<<' '<<abc[2]<<' '<<u<<'\n';
    }
}

int main(){
    cin.tie(nullptr); ios::sync_with_stdio(false);
    int n; string text;
    while(cin>>n>>text){
        insist(n>0 && n<=100000);
        Tree tree(n,text);
        string labels;
        while(cin>>labels && labels!="."){
            insist(int(labels.size())==n);
            vector<int> roles(n+1);
            for(int i=1;i<=n;++i){
                roles[i]=labels[i-1]-'0';
                insist(roles[i]>=0 && roles[i]<=8);
            }
            census(tree,roles);
        }
    }
}
