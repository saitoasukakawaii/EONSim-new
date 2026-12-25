#include "../src/algebra/linear/nest_product.hpp"
#include <iostream>

// Exercise the actual M5 strip permutation and H4 kernels without MPI setup.
// Dyadic values keep every partial product and sum exactly representable.
int main() {
    using Product=eonsim::nonlinear_detail::NestProduct;
    std::uint64_t packets=0,pairs=0;
    for(int n:{0,1,3,4,5,6,7,8,9,15,16,31,63,64,65,129}) {
        Product::Panel leaves[16];
        for(int row=0;row<n;++row) {
            if(row>7&&row%13==0) continue;
            for(int field=0;field<4;++field) {
                auto& a=leaves[4*((row/8)%4)+field];
                if(a.start.empty()) a.start.push_back(0);
                a.row.push_back(row);
                const int width=row<8?field+1:1+(row*5+field)%11;
                for(int k=0;k<width;++k) {
                    a.col.push_back((row<8?0:row%5)+16*field+k);
                    a.coefficients.push_back((3*field+row-2*k)/32.);
                }
                a.start.push_back(static_cast<PetscInt>(a.col.size()));
            }
        }
        Product::Stream stream;
        stream.build(leaves,n,64,false);
        if(stream.active!=(n>0)) return 1;
        packets+=stream.packets;
        if(!n) continue;
        for(int refresh=0;refresh<2;++refresh) {
            std::vector<double> x(64*4);
            for(int i=0;i<64*4;++i) x[i]=(i%31-15)/16.;
            std::vector<double> y(n+2,0.),h(4*n+2,0.);
            h.front()=h.back()=y.front()=y.back()=123.;
            auto ref=y,href=h;
            for(auto& a:leaves) {
                if(refresh) for(auto& v:a.coefficients) v+=.25;
                for(std::size_t i=0;i<a.row.size();++i)
                    for(auto j=a.start[i];j<a.start[i+1];++j) {
                        ref[1+a.row[i]]+=a.coefficients[j]*x[a.col[j]];
                        for(int k=0;k<4;++k)
                            href[1+4*a.row[i]+k]+=a.coefficients[j]*x[4*a.col[j]+k];
                    }
                pairs+=a.add<4>(x.data(),h.data()+1);
            }
            if(h!=href) return 2;
            stream.refresh(leaves);
            stream.multiply<false>(x.data(),y.data()+1);
            if(y!=ref) return 3;
            stream.multiply<true>(x.data(),y.data()+1);
            for(int j=1;j<=n;++j) ref[j]*=2.;
            if(y!=ref) return 4;
        }
    }
    if(Product::spmv_lanes==8&&(!packets||!pairs)) return 5;
    std::cout<<"PASS M5 spmv_lanes="<<Product::spmv_lanes<<" packets="<<packets<<" h4_pairs="<<pairs<<'\n';
}
