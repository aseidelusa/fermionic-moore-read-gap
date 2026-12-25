// K=17 floating-point laboratory matrices. Search only, not a proof.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>
using namespace std;
namespace {
constexpr int top=1<<17, size_all=top*2;
vector<int> gram[19][154];
const vector<int>& masks(int m,int d){
    static const vector<int> empty;
    return m<0||m>18||d<0||d>153 ? empty:gram[m][d];
}
int degree[size_all], slot[size_all];
double norm[size_all]; // 1/sqrt(g(mask))
double fact[18];
struct Triple { int x,v; double amp; };
vector<Triple> tri[19];
struct Core { int n=0; vector<double> op; };
Core cores[7][40];
const Core* active[size_all]={};
int sign(int x,int r){
    int n=0;
    while(x){int bit=x&-x;n^=__builtin_parity((bit-1)&r);x-=bit;}
    return 1-2*n;
}
struct Label { int a,r; };
struct Sparse { int i,v; };
struct Sector {
    vector<int> rows, where;
    vector<Label> labels;
    vector<int> indices, offsets;
    vector<double> data;
    int n;
    Sector(int m,int d,int N,const int*ix): where(size_all,-1), n(N){
        for(int i=0;i<n;i++){
            int x=masks(m,d).at(ix[i]); rows.push_back(x); where[x]=i;
        }
        offsets.push_back(0);
        generators(17,m,d,[&](int a,int r){
            labels.push_back({a,r});
            for(auto [x,v,amp]:tri[a+3]){
                if(x&r)continue;
                int i=where[x|r]; if(i<0)continue;
                indices.push_back(i);
                data.push_back(sign(x,r)*amp);
            }
            offsets.push_back(indices.size());
        });
    }
    template<class F> static void generators(int k,int m,int d,F emit){
        for(int e=3;e<=k+1;e++){
            for(int r:masks(m-3,d-e)){
                if(r>=(2<<k))break;
                for(auto [x,v,amp]:tri[e]) if(!(x&r)){emit(e-3,r);break;}
            }
        }
    }
    // Store each projected integer column with repeated entries combined.
    vector<vector<Sparse>> project(int k,int m,int d,bool extend,int delta,int count,const int*ix) const {
        vector<Label> all;
        generators(k,m,d,[&](int a,int r){all.push_back({a,r});});
        vector<vector<Sparse>> p(count);
        vector<int> tmp(n),touched;
        vector<char> seen(n);
        for(int j=0;j<count;j++){
            auto [a,r]=all.at(ix[j]);
            auto add=[&](int s,int v){
                int i=where[s]; if(i<0)return;
                if(!seen[i]){seen[i]=1;touched.push_back(i);}
                tmp[i]+=v;
            };
            for(auto [x,v,amp]:tri[a+3]){
                if(x&r)continue;
                int s=x|r;
                if(extend){if(s&top)continue; s|=top;}
                v*=sign(x,r);
                if(!delta){add(s,v);continue;}
                int allowed=delta>0? ((s&~(s>>1))&(top-1)) : ((s>>1)&~s);
                while(allowed){
                    int bit=allowed&-allowed;allowed-=bit;
                    if(delta>0)add(s+bit,v*(1+__builtin_ctz(bit)));
                    else add(s-bit,v);
                }
            }
            for(int i:touched){
                if(tmp[i])p[j].push_back({i,tmp[i]});
                tmp[i]=0;seen[i]=0;
            }
            touched.clear();
        }
        return p;
    }
};
}
extern "C" {
void setup_lab(){
    if(norm[0])return;
    fact[0]=1;for(int i=1;i<=17;i++)fact[i]=i*fact[i-1];
    for(int x=0;x<size_all;x++){
        int m=__builtin_popcount(x);
        if(x){
            int i=__builtin_ctz(x),r=x&(x-1);
            degree[x]=degree[r]+i;norm[x]=norm[r]/sqrt(fact[i]);
        }else norm[x]=1;
        int d=degree[x];
        slot[x]=gram[m][d].size();
        gram[m][d].push_back(x);
        if(m==3&&d<=18){
            int a=__builtin_ctz(x),b=__builtin_ctz(x&(x-1)),c=31-__builtin_clz(x);
            int v=(b-a)*(c-a)*(c-b);
            tri[d].push_back({x,v,v*norm[x]*sqrt(fact[d-3]/(2*pow(3.,d-3)))});
        }
    }
}
void set_core(int m,int d,int n,const double* entries){
    auto&g=gram[m][d];
    assert((int)g.size()==n);
    Core &c=cores[m][d];
    c.n=n;c.op.resize(n*n);
    for(int i=0;i<n;i++){
        active[g[i]]=&c;
        for(int j=0;j<n;j++)c.op[i*n+j]=entries[i*n+j]*(norm[g[i]]*norm[g[j]]);
    }
}
Sector* create_sector(int m,int d,int n,const int*ix){return new Sector(m,d,n,ix);}
void free_sector(Sector*b){delete b;}
void read_frame(Sector*b,int*len,int**labels,int**offsets,int**indices,double**data){
    len[0]=b->labels.size();len[1]=b->indices.size();
    *labels=(int*)b->labels.data();*offsets=b->offsets.data();
    *indices=b->indices.data();*data=b->data.data();
}
void lift_cores(Sector*b,double*out){
    struct Entry {int row,col,sg,prev;};
    vector<int> head(size_all,-1);
    vector<Entry> hist; hist.reserve(b->n*128);
    int n=b->n;
    for(int i=0;i<n;i++){
        int s=b->rows[i];
        double*dst=out+i*n;
        for(int x=s;x;x=(x-1)&s){
            const Core*c=active[x]; if(!c)continue;
            int r=s^x,j=slot[x],sg=sign(x,r);
            auto src=c->op.data()+j*c->n;
            int prev=head[r];
            head[r]=hist.size();
            hist.push_back({i,j,sg,prev});
            dst[i]+=src[j];
            for(int k=prev;k>=0;k=hist[k].prev){
                const auto&t=hist[k];
                dst[t.row]+=sg*t.sg*src[t.col];
            }
        }
    }
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)out[j*n+i]=out[i*n+j];
}
void add_ward(Sector*b,double*out,int j,int e,int ext,int down,int l,const int*low,int h,const int*high,const double*X){
    int n=b->n;
    auto P=b->project(16,j,e-1,ext,1-down,l,low);
    auto Q=b->project(17,j,e,ext,-down,h,high);
    vector<double> work(n);
    double factor=(ext?fact[17]:1.)*(down?-1:1);
    for(int i=0;i<l;i++){
        if(P[i].empty())continue;
        fill(work.begin(),work.end(),0.);
        auto x=X+i*h;
        for(int k=0;k<h;k++){
            double z=x[k];if(z==0.)continue;
            // Match the RC1 truncation to 108 fractional bits.
            if(fabs(z)<0x1p-56)z=trunc(z*0x1p108)*0x1p-108;
            for(auto [r,v]:Q[k])work[r]+=z*v;
        }
        for(auto [r,v]:P[i]){
            double*dst=out+r*n;double a=factor*v;
            for(int k=0;k<n;k++)dst[k]+=a*work[k];
        }
    }
}
void finish_ward(Sector*b,double*out){
    int n=b->n;
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
        double a=(out[i*n+j]+out[j*n+i])*0.5;
        out[i*n+j]=out[j*n+i]=a*(norm[b->rows[i]]*norm[b->rows[j]]);
    }
}
}
