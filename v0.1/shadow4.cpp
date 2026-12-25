// Independent reconstruction by bit-mask inclusion. This translation unit
// shares no code with the Ward optimizer or with the primary integer kernel.
#include <gmpxx.h>
#include <vector>
#include <cassert>
#include <cstring>
#include <cstdint>
#include <utility>
#include <cmath>
using std::vector;
using Big=mpz_class;
static_assert(sizeof(long)==8 && sizeof(double)==8);
// Convert a finite IEEE binary64 number to trunc(2^108 x) by integer shifts.
static inline void coefficient(Big& z,double x){
    uint64_t w;memcpy(&w,&x,8);
    int e=(w>>52)&2047;
    assert(e!=2047);
    if(!e){z=0;return;}
    z=(w&((1UL<<52)-1))+(1UL<<52);
    int a=e-1023-52+108;
    if(a>=0)z<<=a;else z>>=-a;
    if(w>>63)z=-z;
}
static int sign(int x,int y){
    assert((x&y)==0);
    int s=0;
    while(x){int a=x&-x;s^=__builtin_parity((a-1)&y);x-=a;}
    return s?-1:1;
}
struct Operator{
    int n;
    vector<Big> a;
    explicit Operator(int m):n(m),a(m*m){}
};
struct Address {int op=-1,slot=-1;};
struct Table{
    vector<Address> index;
    vector<Operator> ops;
    vector<Big> g;
    explicit Table(int K):index(2<<K),g(2<<K){
        assert(8<=K && K<=18);
        g[0]=1;
        unsigned long f=1;
        for(int j=0;j<=K;j++){
            if(j)f*=j;
            for(int x=0;x<(1<<j);x++)g[x|(1<<j)]=g[x]*f;
        }
    }
};
extern "C" Table* init4(int K){return new Table(K);}
extern "C" void insert4(Table*T,int d,const int*S,int width,const unsigned char*src){
    assert(0<d && d<5000 && 1<width && width<4096);
    int num=T->ops.size();
    T->ops.emplace_back(d);
    Operator&b=T->ops.back();
    for(int i=0;i<d;i++){
        Address&v=T->index.at(S[i]);assert(v.op<0);v={num,i};
        for(int j=0;j<=i;j++){
            Big&z=b.a[i*d+j];assert(*src<=1);
            mpz_import(z.get_mpz_t(),width-1,1,1,1,0,src+1);
            if(*src)z=-z;
            if(j!=i)b.a[j*d+i]=z;
            src+=width;
        }
    }
}
struct Block{
    int n;
    vector<Big> A;
    explicit Block(int r):n(r),A(r*r){assert(n>0 && n<5000);}
};
extern "C" Block* create4(int r){return new Block(r);}
extern "C" void close4(Block*B){delete B;}
static void accumulate(Big&out,const Big&v,long w){
    if(w>=0)mpz_addmul_ui(out.get_mpz_t(),v.get_mpz_t(),w);
    else mpz_submul_ui(out.get_mpz_t(),v.get_mpz_t(),-w);
}
// Feed one column of the low frame, reduce all high columns against
// this multiplier row, then scatter the rank-one update onto selected rows.
extern "C" void column4(Block*b,int n,int m,const int*L,const int*U,const int*R,const int*V,const double*Y,long factor){
    assert(n>0 && m>0 && n<5000 && m<5000);
    int r=b->n;
    vector<Big> row(r);
    Big z;
    for(int h=0;h<n;h++){
        if(L[h]==L[h+1])continue;
        for(Big&x:row)x=0;
        for(int k=0;k<m;k++){
            if(R[k]==R[k+1])continue;
            coefficient(z,Y[h*m+k]);
            if(!mpz_sgn(z.get_mpz_t()))continue;
            for(int t=R[k];t<R[k+1];t++)accumulate(row.at(V[2*t]),z,V[2*t+1]);
        }
        for(Big&x:row)x*=factor;
        for(int t=L[h];t<L[h+1];t++){
            int i=U[2*t];assert(0<=i && i<r);
            for(int j=0;j<r;j++)accumulate(b->A[i*r+j],row[j],U[2*t+1]);
        }
    }
}
struct Lift{int row,local,sg;};
struct Group{int op=-1;vector<Lift> v;};
extern "C" int output4(Block*b,const Table*T,const int*S,unsigned char*dest,int width,int bits){
    int r=b->n;
    vector<Group> groups(T->index.size());
    vector<int> power;
    for(int i=0;i<r;i++){
        // Ward sum with no first floor, in units 2^-109.
        for(int j=0;j<=i;j++)b->A[i*r+j]+=b->A[j*r+i];
        power.push_back((mpz_sizeinbase(T->g.at(S[i]).get_mpz_t(),2)+1)/2);
        for(int a=S[i];a;a=(a-1)&S[i]){
            const auto u=T->index.at(a);if(u.op<0)continue;
            int h=S[i]^a;
            auto&G=groups.at(h);
            if(G.op<0)G.op=u.op;
            assert(G.op==u.op);
            G.v.push_back({i,u.slot,sign(a,h)});
        }
    }
    for(size_t k=0;k<groups.size();k++){
        const auto&G=groups[k];if(G.op<0)continue;
        const auto&z=T->ops.at(G.op);Big g=2*T->g[k];
        for(auto u:G.v)for(auto v:G.v){
            if(v.row>u.row)break;
            const Big&val=z.a[u.local*z.n+v.local];
            Big&w=b->A[u.row*r+v.row];
            if(u.sg==v.sg)w+=val*g;else w-=val*g;
        }
    }
    assert(bits>0 && bits<=80 && width>1);
    for(int i=0;i<r;i++)for(int j=0;j<=i;j++){
        Big&z=b->A[i*r+j];
        mpz_fdiv_q_2exp(z.get_mpz_t(),z.get_mpz_t(),109-bits+power[i]+power[j]);
        if(mpz_sizeinbase(z.get_mpz_t(),2)>size_t(8*(width-1)))return -1;
        *dest++=z<0;
        mpz_export(dest,nullptr,-1,1,0,0,z.get_mpz_t());
        dest+=width-1;
    }
    return 0;
}
