// Numerical search only. Reuse the RC1-derived frame enumeration and
// divided-coordinate ladder operations from the laboratory search code.
#include "matrix.cpp"
namespace {
struct Columns {
    vector<int> rows,ptr{0};
    vector<double> values;
};
}
extern "C" {
Columns* make_columns(int m,int e,int ext,int down,int high,
                      int n,const int*idx,int count,const int*select,
                      int*lens,int**rows,int**ptr,double**values,double*scale) {
    Sector b(m+ext,e+17*ext-down,n,idx);
    auto p=b.project(16+high,m,e-1+high,ext,1-down-high,count,select);
    vector<Label> labels;
    Sector::generators(16+high,m,e-1+high,[&](int a,int r){labels.push_back({a,r});});
    auto cols=new Columns();
    for(int i=0;i<count;i++){
        auto [a,r]=labels.at(select[i]);
        scale[i]=sqrt(fact[a]/(2.*pow(3.,a)))/norm[r];
        double factor=scale[i]*(ext?sqrt(fact[17]):1.);
        for(auto [k,v]:p[i]){
            cols->rows.push_back(k);
            cols->values.push_back(factor*norm[b.rows[k]]*v);
        }
        cols->ptr.push_back(cols->rows.size());
    }
    *lens=cols->rows.size();
    *rows=cols->rows.data();*ptr=cols->ptr.data();*values=cols->values.data();
    return cols;
}
void end_columns(Columns*cols){delete cols;}
}
extern "C" {
int ward_count(int m,int e,int high){
    int count=0;
    Sector::generators(16+high,m,e-1+high,[&](int,int){count++;});
    return count;
}
}
#include <unordered_map>
extern "C" {
// In normalized coordinates the collective center ladder acts on the
// trimer as sqrt(3) times a single oscillator ladder, and on its spectator
// determinant as the ordinary unnormalized sum of oscillator ladders.
Columns* make_ladder(int m,int e,int high,int*lens,int**rows,int**ptr,double**values){
    unordered_map<int,int> ids;
    int d=e-1+high;
    Sector::generators(17,m,d+1-2*high,[&](int a,int r){ids.emplace(a*size_all+r,ids.size());});
    auto cols=new Columns();
    Sector::generators(16+high,m,d,[&](int a,int r){
        auto add=[&](int aa,int rr,int v2){
            auto it=ids.find(aa*size_all+rr);if(it==ids.end())return;
            cols->rows.push_back(it->second);
            cols->values.push_back(sqrt(double(v2)));
        };
        add(a+1-2*high,r,3*(a+1-high));
        int mask=high?((r>>1)&~r):((r&~(r>>1))&(top-1));
        while(mask){
            int bit=mask&-mask;mask-=bit;
            add(a,r+(1-2*high)*bit,1+__builtin_ctz(bit));
        }
        cols->ptr.push_back(cols->rows.size());
    });
    lens[0]=cols->values.size();lens[1]=ids.size();lens[2]=cols->ptr.size()-1;
    *rows=cols->rows.data();*ptr=cols->ptr.data();*values=cols->values.data();
    return cols;
}
}
