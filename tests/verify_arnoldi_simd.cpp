#include "../src/algebra/linear/arnoldi_panel.hpp"
#include <array>
#include <cmath>
#include <iostream>

// Compile once per target ISA. Dyadic inputs give an exact scalar oracle
// even when the compiler contracts multiply/add or reorders reductions.
int main() {
    using eonsim::nonlinear_detail::ArnoldiPanel;
    ArnoldiPanel panel;
    constexpr int columns=19;
    constexpr double guard=-12345.;
    std::uint64_t vectors=0;
    for(int base:{0,8,16,888,896,1792}) for(int tail=0;tail<8;++tail) {
        const int n=base+tail;
        panel.resize(n,columns);
        std::vector<double> v(n),x(n+2,guard);
        std::array<double,columns> coeff;
        auto entry=[](int i,int j) { return (((i+3)*(j+5))%37-18)/32.; };
        for(int j=0;j<columns;++j) {
            coeff[j]=(j-7)/16.;
            for(int i=0;i<n;++i) v[i]=entry(i,j);
            panel.store(j,v.data());
        }
        for(int i=0;i<n;++i) x[i+1]=((i*13)%29-14)/32.;
        for(int m=0;m<=columns;++m) {
            std::array<double,columns+2> out;
            out.fill(guard);
            auto y=x;
            panel.dots(m,x.data()+1,out.data()+1);
            std::array<double,columns> incremental{};
            std::size_t cursor=0;
            for(int ready=0;ready<n;ready+=13)
                panel.complete_dots(m,x.data()+1,incremental.data(),cursor,ready);
            panel.complete_dots(m,x.data()+1,incremental.data(),cursor,n);
            if(cursor!=static_cast<std::size_t>(n)||!std::equal(incremental.begin(),incremental.begin()+m,out.begin()+1))
                throw std::runtime_error("Incomplete or reordered Arnoldi slab");
            panel.add(m,coeff.data(),y.data()+1);
            if(m) {
                auto z=x;
                const auto sq=panel.add_norm2(m,coeff.data(),z.data()+1);
                double ref=0.;
                for(int i=1;i<=n;++i) ref+=y[i]*y[i];
                if(z!=y||sq!=ref) throw std::runtime_error("Arnoldi fused residual mismatch");
                auto copy=panel;
                copy.normalize_store(0,.5,z.data()+1);
                double dot=0.;
                copy.dots(1,z.data()+1,&dot);
                if(dot!=.25*ref||z.front()!=guard||z.back()!=guard)
                    throw std::runtime_error("Arnoldi normalized store mismatch");
                for(int i=1;i<=n;++i) if(z[i]!=.5*y[i]) throw std::runtime_error("Arnoldi scale mismatch");
            }
            vectors+=panel.dot_vectors(m);
            if(out.front()!=guard || out[m+1]!=guard || y.front()!=guard || y.back()!=guard)
                throw std::runtime_error("Arnoldi SIMD wrote beyond the active span");
            for(int j=0;j<m;++j) {
                double dot=0.;
                for(int i=0;i<n;++i) dot+=x[i+1]*entry(i,j);
                if(out[j+1]!=dot) throw std::runtime_error("Arnoldi SIMD dot mismatch");
            }
            for(int i=0;i<n;++i) {
                double expected=x[i+1];
                for(int j=0;j<m;++j) expected+=coeff[j]*entry(i,j);
                if(y[i+1]!=expected) throw std::runtime_error("Arnoldi SIMD update mismatch");
            }
        }
    }
    if((vectors>0)!=(panel.lanes>1)) throw std::runtime_error("Arnoldi SIMD counter mismatch");
    std::cout<<"Arnoldi PASS lanes="<<panel.lanes<<" dot_vectors="<<vectors<<'\n';
}
