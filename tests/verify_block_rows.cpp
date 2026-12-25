/** Independent dense oracle for local rectangular VBR and PETSc BAIJ row packing. */
#include "../src/algebra/linear/block_rows.hpp"
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
void check(bool ok) { if(!ok) throw std::runtime_error("block row oracle mismatch"); }
template<class I>
void verify() {
    using namespace eonsim;
    using namespace eonsim::blocked;
    std::mt19937 rng(42);
    for(int trial=0;trial<300;++trial) {
        const I bs=2+rng()%3, m=bs*(rng()%6), n=bs*(rng()%7);
        std::vector<I> r{0}, c{0}, ia{0}, ja;
        auto cuts=[&](I end,std::vector<I>& parts) {
            while(parts.back()<end) parts.push_back(std::min<I>(end,parts.back()+1+rng()%5));
        };
        cuts(m,r); cuts(n,c);
        std::vector<double> a, dense(m*n), x(n), u(m);
        auto scalar=[&]{return (int(rng()%21)-10)*.25;};
        for(auto& v:x) v=scalar();
        for(auto& v:u) v=scalar();
        for(I i=0;i<m;++i) {
            for(I j=0;j<n;++j) if(rng()%4==0) {
                a.push_back(scalar()); ja.push_back(j);
                dense[i*n+j]=a.back();
            }
            ia.push_back(static_cast<I>(a.size()));
        }
        VariableRows<I> v;
        v.build(r,c,ia.data(),ja.data());
        check(v.ptr.size()==r.size()&&v.ptr.back()==v.column.size()&&v.offset.back()==v.values.size());
        for(int pass=0;pass<2;++pass) {
            if(pass) for(I i=0;i<m;++i) for(I t=ia[i];t<ia[i+1];++t)
                dense[i*n+ja[t]]=a[t]=(t%2)?0.:scalar();
            v.update(a.data());
            std::vector<double> y(m,1.), z(n,-2.);
            v.add(x.data(),y.data());
            v.template add<true>(u.data(),z.data());
            for(I i=0;i<m;++i) for(I j=0;j<n;++j) {
                y[i]-=dense[i*n+j]*x[j];
                z[j]-=dense[i*n+j]*u[i];
            }
            for(auto d:y) check(d==1.);
            for(auto d:z) check(d==-2.);
            FixedRow<I> row;
            for(I b=0;b<m;b+=bs) {
                row.reset();
                for(I i=b;i<b+bs;++i) if(ia[i]!=ia[i+1])
                    row.include(bs,ia[i+1]-ia[i],ja.data()+ia[i]);
                row.allocate(bs);
                std::vector<double> got(bs*n);
                for(I i=b;i<b+bs;++i) {
                    if(ia[i]!=ia[i+1]) row.fill(bs,i-b,ia[i+1]-ia[i],ja.data()+ia[i],a.data()+ia[i]);
                    for(std::size_t k=0;k<row.columns.size();++k) for(I j=0;j<bs;++j)
                        got[(i-b)*n+bs*row.columns[k]+j]=row.slab[((i-b)*row.columns.size()+k)*bs+j];
                }
                for(I i=0;i<bs*n;++i) check(got[i]==dense[b*n+i]);
            }
        }
    }
    std::vector<DofKey> keys(9);
    keys[4].domain=keys[5].domain=keys[6].domain=DofDomain::mesh;
    keys[7].kind=DofEntity::boundary; keys[8].kind=DofEntity::body;
    check(partition(I(9),I(0),keys)==std::vector<I>({0,4,7,8,9}));
    check(partition(I(6),I(3),{})==std::vector<I>({0,3,6}));
    check(partition(I(0),I(0),{})==std::vector<I>({0}));
    bool rejected=false;
    try { VariableRows<I>::check({0,1,1}); } catch(const std::invalid_argument&) {rejected=true;}
    check(rejected);
}
}
int main() {
    verify<std::int32_t>(); verify<std::int64_t>();
    std::cout<<"600 local BSR/VBR matrices, two value sets and transpose passed\n";
}
