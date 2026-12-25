// Floating-point laboratory search only. No positivity decision relies on this code.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
struct Label {int a, mask;};
// Each edge i -> j has a < b. Signed parameter id includes the minus sign
// in the laboratory potential, times the two exterior-algebra signs.
struct Edge {std::uint16_t j; std::int16_t signed_id;};
constexpr int N=1784;
struct Sector {
    std::vector<Label> labels;
    std::vector<int> start;
    std::vector<Edge> edges;
    Sector(int q,const Label* p):labels(p,p+q), start(q+1) {
        // Since d = 3+a+deg(R) is fixed, a mask occurs at most once.
        static thread_local int where[1<<18];
        static const auto index=[] {
            struct Table{int id[16][16][18]{};} t;
            int c=304;
            for(int a=0;a<16;++a)
              for(int b=a+1;b<16;++b)
                for(int k=b-a;k<18;++k)t.id[a][b][k]=c++;
            return t;
        }();
        for (int i=0;i<q;++i)where[p[i].mask]=i+1;
        edges.reserve(20*q);
        for (int i=0;i<q;++i){
            auto [a,R]=labels[i];
            for(int r=R;r;r &= r-1) {
                int k=__builtin_ctz(r), S=R^(1<<k);
                // Transferring k to l<k raises a to b=a+k-l.
                int low=std::max(0,k+a-15);
                int possible=((1<<k)-(1<<low))&~R;
                for(int t=possible;t;t &= t-1) {
                    int l=__builtin_ctz(t), j=where[S|(1<<l)]-1;
                    if(j<0)continue;
                    int id=index.id[a][a+k-l][k];
                    if(!__builtin_parity(S&((1<<k)-(1<<l))))id=-id;
                    edges.push_back({std::uint16_t(j),std::int16_t(id)});
                }
            }
            start[i+1]=edges.size();
        }
        for(int i=0;i<q;++i)where[p[i].mask]=0;
    }
};
}
extern "C" {
Sector* make_sector(int q,const Label *p){return new Sector(q,p);}
void drop_sector(Sector *s){delete s;}
int edge_count(Sector *s){return s->edges.size();}

void add_potential(const Sector* s,int r,const int* ptr,const int* row,
                   const double* data,const double* x,double* L,bool lower){
    // Build C one panel at a time, adding both orientations to the
    // lower triangle. C = A (diag(z)/2 + a<b links) A^T.
    int q=s->labels.size();
    constexpr int panel=32;
    static thread_local std::vector<double> tmp;
    tmp.resize(panel*r);
    auto* C=tmp.data();
    double sx[2*N];
    bool coupled=false;
    for(int i=304;i<N;++i) {
        sx[N+i]=x[i];
        sx[N-i]=-x[i];
        coupled|=x[i]!=0;
    }
    std::vector<double> z(q);
    std::vector<int> col(ptr[q]);
    std::vector<int> next(ptr[q]),head(r,-1);
    for(int i=q-1;i>=0;--i){
        auto [a,R]=s->labels[i];
        double v=x[a];
        for(int t=R;t;t&=t-1)v-=x[16+18*a+__builtin_ctz(t)];
        z[i]=v*.5;
        for(int h=ptr[i];h<ptr[i+1];++h){
            col[h]=i;next[h]=head[row[h]];head[row[h]]=h;
        }
    }
    for(int b=0;b<r;b+=panel){
       int e=std::min(b+panel,r);
       std::fill(C,C+(e-b)*r,0.);
       for(int u=b;u<e;++u) {
           double* out=C+r*(u-b);
           for(int h=head[u];h!=-1;h=next[h]){
               int i=col[h];
               double c=z[i]*data[h];
               for(int k=ptr[i];k<ptr[i+1];++k)out[row[k]]+=c*data[k];
               if(!coupled)continue;
               for(int t=s->start[i];t<s->start[i+1];++t) {
                   auto [j,id]=s->edges[t];
                   double v=sx[N+id]*data[h];
                   for(int k=ptr[j];k<ptr[j+1];++k)out[row[k]]+=v*data[k];
               }
           }
           for(int k=0;k<b;++k)L[u*r+k]+=out[k];
           for(int k=b;k<=u;++k)L[u*r+k]+=out[k]+C[(k-b)*r+u];
       }
       for(int i=e;i<r;++i) {
           for(int j=b;j<e;++j)L[i*r+j]+=C[(j-b)*r+i];
       }
    }
    if(!lower)for(int b=0;b<r;b+=32){
        int e=std::min(r,b+32);
        for(int i=b;i<r;++i){
            int stop=std::min(i,e);
            for(int j=b;j<stop;++j)L[j*r+i]=L[i*r+j];
        }
    }
}
void slopes(const Sector* s,int m,const double* Y,double* out){
    int q=s->labels.size();
    for(int v=0;v<m;++v){
        auto y=Y+q*v;
        auto z=out+N*v;
        for(int i=0;i<q;++i){
            auto [a,R]=s->labels[i];
            double c=y[i],w=c*c;
            z[a]+=w;
            for(int t=R;t;t&=t-1)z[16+18*a+__builtin_ctz(t)]-=w;
            for(int t=s->start[i];t<s->start[i+1];++t){
                auto [j,id]=s->edges[t];
                z[std::abs(id)]+=(id>0?2*c:-2*c)*y[j];
            }
        }
    }
}
}
