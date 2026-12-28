#include "../src/algebra/linear/nest_product.hpp"
#include <cstring>
#include <iostream>

namespace {
using Product=eonsim::nonlinear_detail::NestProduct;
using Blocks=eonsim::nonlinear_detail::NestBlockSpMV;

bool check_blocks() {
    Product::Panel leaves[16];
    // Permuted rows, shared velocity/pressure columns, shifted vector
    // columns and a near-match whose final index requires a scalar row.
    for(int i=15;i>=0;--i) {
        if(i%4==0&&i) continue;
        auto& p=leaves[i==3?4:i<4?0:i<8?10:15];
        if(p.start.empty()) p.start.push_back(0);
        p.row.push_back(i);
        const int count=i<4?24:i<8?21:9;
        for(int j=0;j<count;++j) {
            int c=i<8?7*(7-j/3)+j%3:3*j+(i-9)%4;
            if(i==15&&j+1==count) c=39;
            p.col.push_back(c);
            p.coefficients.push_back((2*i-j+1)/16.);
        }
        p.start.push_back(static_cast<PetscInt>(p.col.size()));
    }
    Blocks b,borrowed;
    b.build(leaves,16);
    borrowed.build(leaves,16,true);
    if(!b.active()||b.groups4!=1||b.groups3!=1||b.shifted!=1||b.triples!=2||
       b.shared_nnz!=96+63+27||b.nnz!=96+63+54) return false;
    std::vector<double> x(52),y(18,.125);
    for(int i=0;i<52;++i) x[i]=(i%19-9)/32.;
    auto ref=y,direct=y;
    for(int refresh=0;refresh<2;++refresh) {
        for(auto& p:leaves) {
            if(refresh) for(auto& a:p.coefficients) a=.25-a;
            for(std::size_t i=0;i<p.row.size();++i)
                for(auto j=p.start[i];j<p.start[i+1];++j)
                    ref[1+p.row[i]]+=p.coefficients[j]*x[p.col[j]];
        }
        b.multiply_add(x.data(),y.data()+1);
        // Each read view has a different base address from the cached graph.
        std::array<std::vector<double>,16> storage;
        const double* values[16];
        for(int k=0;k<16;++k) {
            storage[k]=leaves[k].coefficients;
            values[k]=storage[k].data();
        }
        borrowed.multiply_add<true>(x.data(),direct.data()+1,values);
        if(y!=ref||direct!=ref) return false;
    }
    return true;
}

// Reusing the graph must not retain a skipped coupling or share two
// components that differ by even a single ULP in the next publication.
bool check_publications() {
    Product::Panel p[16];
    const double* v[16]{};
    for(int k:{3,15}) {
        p[k].start.push_back(0);
        for(int d=0;d<3;++d) {
            p[k].row.push_back(k==3?d:3+d);
            for(int j=0;j<7;++j) p[k].col.push_back(k==3?j:3*j+d);
            p[k].start.push_back(7*(d+1));
        }
        p[k].coefficients.resize(21);
        v[k]=p[k].coefficients.data();
    }
    Blocks b;
    b.build(p,6,true,true);
    double x[21]{};
    x[6]=x[19]=1.;
    for(int pass=0;pass<3;++pass) {
        auto& a=p[15].coefficients;
        std::fill(a.begin(),a.end(),.125);
        if(pass==1) a[13]=std::nextafter(.125,1.);
        p[3].coefficients.back()=pass==1?1.e-28:0.;
        b.classify(v);
        if(b.zero_nnz!=(pass==1?0:21)||b.same_nnz!=(pass==1?0:14)) return false;
        double ref[6]{},y[6]{};
        for(int k:{3,15}) p[k].add_values<1>(x,ref,v[k]);
        b.multiply_add<true>(x,y,v,21);
        if(std::memcmp(y,ref,sizeof(y))) return false;
    }
    x[0]=std::numeric_limits<double>::infinity();
    double y[6]{};
    b.multiply_add<true>(x,y,v,21);
    return std::isnan(y[0]);
}

// Exercise the exact 16-bit limit and the first wide column, independent of
// the (much smaller) output size. Both plans borrow new arrays each refresh.
bool check_compact() {
    constexpr int rows=14;
    Blocks compact;
    for(int last:{65535,65536}) {
        std::vector<double> x(last+1);
        for(int j=0;j<=last;++j) x[j]=((j*37)%509-254)/73.;
        for(int tail=0;tail<4;++tail) {
            Product::Panel leaves[16];
            const int xyz=12+3*tail,width=4+tail;
            auto append=[&](int leaf,int row,int n,auto column) {
                auto& a=leaves[leaf];
                if(a.start.empty()) a.start.push_back(0);
                a.row.push_back(row);
                for(int j=0;j<n;++j) a.col.push_back(column(j));
                a.start.push_back(static_cast<PetscInt>(a.col.size()));
            };
            for(int r=0;r<4;++r) {
                append(r==3?4:0,r,xyz,[&](int j){ return last-2-7*(xyz/3-1-j/3)+j%3; });
                append(r==3?5:1,r,width,[&](int j){ return last-11*(width-1-j); });
            }
            for(int k=0;k<3;++k) {
                append(10,5+k,xyz,[&](int j){ return 7*(xyz/3-1-j/3)+j%3; });
                append(15,9+k,width,[&](int j){ return last-2-5*(width-1-j)+k; });
            }
            append(7,13,width,[&](int j){ return last-13*(width-1-j); });
            Blocks direct;
            direct.build(leaves,rows,true);
            compact.build(leaves,rows,true,true);
            const int bits=last==65535?16:8*sizeof(PetscInt);
            const std::size_t indices=2*xyz/3+3*width;
            if(!compact.active()||compact.triples!=2||compact.shifted!=1||compact.groups4!=2||
               compact.groups3!=1||direct.compact_bytes()||compact.compact_index_bits()!=bits||
               compact.compact_bytes()!=indices*(bits/8)) return false;

            std::array<std::vector<double>,16> storage[2];
            std::vector<double> reference(rows+2,1./19.);
            auto original=reference,result=reference;
            for(int pass=0;pass<2;++pass) {
                const double* values[16]{};
                for(int k=0;k<16;++k) {
                    auto& a=storage[pass][k];
                    a.resize(leaves[k].col.size());
                    for(std::size_t j=0;j<a.size();++j)
                        a[j]=(int((17*j+11*k+pass)%43)-21)/(pass?31.:37.);
                    values[k]=a.data();
                    leaves[k].add_values<1>(x.data(),reference.data()+1,values[k]);
                }
                direct.multiply_add<true>(x.data(),original.data()+1,values);
                compact.multiply_add<true>(x.data(),result.data()+1,values);
                // Include the two guard elements in the bitwise comparison.
                const auto bytes=reference.size()*sizeof(double);
                if(std::memcmp(original.data(),result.data(),bytes)||
                   std::memcmp(reference.data(),result.data(),bytes)) return false;
                auto check_batch=[&](auto tag) {
                    constexpr int W=decltype(tag)::value;
                    std::vector<double> input(std::size_t(W)*(last+1));
                    for(std::size_t j=0;j<input.size();++j)
                        input[j]=(int(j%29)-14)/17.;
                    std::vector<double> a(W*(rows+2),1./13.);
                    auto b=a;
                    for(int k=0;k<16;++k)
                        leaves[k].add_values<W>(input.data(),a.data()+W,values[k]);
                    compact.batch<W>(input.data(),b.data()+W,values);
                    return std::memcmp(a.data(),b.data(),a.size()*sizeof(double))==0;
                };
                if(!check_batch(std::integral_constant<int,2>{})||
                   !check_batch(std::integral_constant<int,3>{})||
                   !check_batch(std::integral_constant<int,4>{})||
                   !check_batch(std::integral_constant<int,5>{})||
                   !check_batch(std::integral_constant<int,6>{})) return false;
            }
        }
    }
    return true;
}
}

// Exercise the actual M5 strip permutation and H4 kernels without MPI setup.
// Dyadic values keep every partial product and sum exactly representable.
int main() {
    if(!check_blocks()) return 6;
    if(!check_compact()) return 9;
    if(!check_publications()) return 10;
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
        Blocks blocks,compact;
        blocks.build(leaves,n);
        compact.build(leaves,n,true,true);
        if(blocks.active()!=(n>=3)||compact.active()!=blocks.active()||
           bool(compact.compact_bytes())!=blocks.active()) return 7;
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
            auto blocked=y;
            if(blocks.active()) {
                blocks.multiply_add(x.data(),blocked.data()+1);
                if(blocked!=ref) return 8;
                const double* values[16];
                for(int k=0;k<16;++k) values[k]=leaves[k].coefficients.data();
                blocked=y;
                compact.multiply_add<true>(x.data(),blocked.data()+1,values);
                if(blocked!=ref) return 10;
            }
            stream.refresh(leaves);
            stream.multiply<false>(x.data(),y.data()+1);
            if(y!=ref) return 3;
            stream.multiply<true>(x.data(),y.data()+1);
            for(int j=1;j<=n;++j) ref[j]*=2.;
            if(y!=ref) return 4;
        }
    }
    if(Product::spmv_lanes==8&&(!packets||!pairs)) return 5;
    std::cout<<"PASS M5 spmv_lanes="<<Product::spmv_lanes<<" packets="<<packets<<" h4_pairs="<<pairs
             <<" block_spmv=1 compact_bitwise=1\n";
}
