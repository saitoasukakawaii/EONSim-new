#pragma once
#include "../src/algebra/linear/arnoldi_panel.hpp"
#include <cmath>

inline void verify_arnoldi_panel(MPI_Comm comm) {
    eonsim::nonlinear_detail::ArnoldiPanel panel;
    int bad=0;
    for(int n:{0,1,7,8,13,895,896,897,1819,91}) {
        const int capacity=n==1819?91:11;
        panel.resize(n,capacity);
        std::vector<double> basis(n*capacity),coeff(capacity),out(capacity+2);
        std::vector<double> seed(n+2,9.);
        for(int i=0;i<n;++i) seed[i+1]=std::cos(.022*(i+1));
        for(int j=0;j<capacity;++j) {
            coeff[j]=std::sin(.437*(j+1));
            for(int i=0;i<n;++i) basis[n*j+i]=std::sin(.123*(i+1)*(j+1));
            panel.store(j,n?basis.data()+n*j:nullptr);
        }
        // Include an unaligned x, a zero column count, partial tiles, a full
        // restart and overwriting one column while retaining the others.
        for(int count:{0,1,2,3,4,5,7,8,9,capacity,capacity}) {
            auto y=seed;
            std::fill(out.begin(),out.end(),-7.);
            panel.dots(count,n?y.data()+1:nullptr,out.data()+1);
            panel.add(count,coeff.data(),n?y.data()+1:nullptr);
            if(out.front()!=-7.||out[count+1]!=-7.||y.front()!=9.||y.back()!=9.) bad=1;
            for(int j=0;j<count;++j) {
                long double dot=0,scale=0;
                for(int i=0;i<n;++i) {
                    const long double product=static_cast<long double>(basis[n*j+i])*seed[i+1];
                    dot+=product;
                    scale+=std::abs(product);
                }
                if(!(std::abs(out[j+1]-dot)<=1.e-14L*(1+scale))) bad=1;
            }
            for(int i=0;i<n;++i) {
                long double sum=seed[i+1],scale=1;
                for(int j=0;j<count;++j) {
                    const long double product=static_cast<long double>(basis[n*j+i])*coeff[j];
                    sum+=product;
                    scale+=std::abs(product);
                }
                if(!(std::abs(y[i+1]-sum)<=1.e-14L*scale)) bad=1;
            }
            if(count==capacity) {
                for(int i=0;i<n;++i) basis[n+i]*=-2.;
                panel.store(1,n?basis.data()+n:nullptr);
            }
        }
    }
    int any=0;
    if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any)
        throw std::runtime_error("Arnoldi panel product or update disagrees with scalar reference");
}
