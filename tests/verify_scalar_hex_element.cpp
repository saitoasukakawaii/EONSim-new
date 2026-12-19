/** Independent polynomial moments, oriented identities and tensor execution. */
#include "eonsim/scalar_hex_element.hpp"
#include "eonsim/scalar_hex_space.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>

namespace {
void require(bool value,const char* message){if(!value)throw std::runtime_error(message);}
std::vector<double> polynomial(int p,int i) {
    std::vector<double> result{1.};const double xi=double(i)/p;
    for(int j=0;j<=p;++j)if(i!=j) {
        const double xj=double(j)/p,scale=1/(xi-xj);std::vector<double> next(result.size()+1);
        for(std::size_t k=0;k<result.size();++k){next[k]-=result[k]*xj*scale;next[k+1]+=result[k]*scale;}result=next;
    }
    return result;
}
std::vector<double> derivative(const std::vector<double>& p) {
    std::vector<double> result(p.size()-1);for(std::size_t i=1;i<p.size();++i)result[i-1]=i*p[i];return result;
}
double integral(const std::vector<double>& a,const std::vector<double>& b) {
    double result=0;for(std::size_t i=0;i<a.size();++i)for(std::size_t j=0;j<b.size();++j)result+=a[i]*b[j]/double(i+j+1);return result;
}
eonsim::Point mapped(double x,double y,double z){return {x+.12*x*y*z,y+.06*x*z,z+.04*x*y};}
}
int main() {
    try {
        using namespace eonsim;double matrix_error=0,apply_error=0,trace_error=0,constant_error=0;int transforms=0;
        for(int p:{1,2,3}) {
            const int n=p+1,count=n*n*n;const auto basis=make_hex_basis(p);std::vector<std::vector<double>> mass(n,std::vector<double>(n)),stiffness=mass;
            for(int i=0;i<n;++i)for(int j=0;j<n;++j) {
                mass[i][j]=integral(polynomial(p,i),polynomial(p,j));stiffness[i][j]=integral(derivative(polynomial(p,i)),derivative(polynomial(p,j)));
            }
            for(bool warped:{false,true}) {
                auto geometry=cell_topology3d(8).reference;if(warped)for(auto& x:geometry)x=mapped(x[0],x[1],x[2]);
                const auto data=make_hex_qdata(geometry,1.7);const auto matrix=hex_matrix(basis,data);const auto diagonal=hex_diagonal(basis,data);
                std::array<double,64> u{},pa{},constant{},ones{};
                for(int i=0;i<count;++i){u[i]=std::sin(.73*(i+1))+.03*i;ones[i]=1.;}
                hex_apply(basis,data,u,pa);hex_apply(basis,data,ones,constant);
                for(int row=0;row<count;++row) {
                    double dense=0;for(int col=0;col<count;++col)dense+=matrix[row*count+col]*u[col];
                    apply_error=std::max(apply_error,std::abs(dense-pa[row]));constant_error=std::max(constant_error,std::abs(constant[row]));
                    require(std::abs(diagonal[row]-matrix[row*count+row])<2e-13,"Tensor diagonal differs from assembled diagonal");
                }
                if(!warped)for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i)
                    for(int c=0;c<n;++c)for(int b=0;b<n;++b)for(int a=0;a<n;++a) {
                        const double target=1.7*(stiffness[i][a]*mass[j][b]*mass[k][c]+mass[i][a]*stiffness[j][b]*mass[k][c]+mass[i][a]*mass[j][b]*stiffness[k][c]);
                        matrix_error=std::max(matrix_error,std::abs(matrix[(i+n*(j+n*k))*count+a+n*(b+n*c)]-target));
                    }
                if(!warped) {
                    std::array<double,64> source{};
                    for(int q=0;q<64;++q) {
                        const auto& x=data.position[q];
                        source[q]=(1+x[0])*(2+x[1])*(3+x[2]);
                    }
                    const auto load=hex_load(basis,data,source);
                    std::array<double,64> nodal{},values{};
                    for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i) {
                        nodal[i+n*(j+n*k)]=(1.+double(i)/p)*(2.+double(j)/p)*(3.+double(k)/p);
                        const double expected=integral(polynomial(p,i),{1.,1.})*
                            integral(polynomial(p,j),{2.,1.})*integral(polynomial(p,k),{3.,1.});
                        require(std::abs(load[i+n*(j+n*k)]-expected)<2e-13,
                                "Volume load differs from exact tensor moments");
                    }
                    hex_values(basis,nodal,values);
                    std::array<std::array<double,64>,3> grad{};
                    hex_reference_gradients(basis,nodal,grad);
                    for(int q=0;q<64;++q) {
                        const auto& x=data.position[q];
                        require(std::abs(values[q]-source[q])<2e-13,"Tensor interpolation lost trilinear exactness");
                        for(int d=0;d<3;++d)
                            require(std::abs(grad[d][q]-source[q]/(1+d+x[d]))<3e-13,
                                    "Tensor reference derivative lost trilinear exactness");
                    }
                }
                for(int face=0;face<6;++face) {
                    const auto trace=make_hex_trace_data(geometry,face,2.3);const auto matrix_trace=hex_trace_matrix(basis,trace);
                    std::array<double,16> x{},y{};for(int i=0;i<n*n;++i)x[i]=std::cos(.23*i);hex_trace_apply(basis,trace,x,y);
                    for(int row=0;row<n*n;++row) {
                        double target=0;for(int col=0;col<n*n;++col)target+=matrix_trace[row*n*n+col]*x[col];
                        trace_error=std::max(trace_error,std::abs(target-y[row]));
                    }
                    if(!warped) {
                        std::array<double,16> constant_source{};constant_source.fill(1.);
                        const auto load=hex_trace_load(basis,trace,constant_source);
                        for(int j=0;j<n;++j)for(int i=0;i<n;++i) {
                            double expected=integral(polynomial(p,i),{1.})*integral(polynomial(p,j),{1.});
                            require(std::abs(load[i+n*j]-expected)<1e-13,
                                    "Face load differs from exact basis moments");
                        }
                    }
                    if(!warped)for(int j=0;j<n;++j)for(int i=0;i<n;++i)for(int b=0;b<n;++b)for(int a=0;a<n;++a)
                        trace_error=std::max(trace_error,std::abs(matrix_trace[(i+n*j)*n*n+a+n*b]-2.3*mass[i][a]*mass[j][b]));
                }
            }
            if(p==1)continue; // The Q1 coarse basis uses mesh vertices, not Qp field identities.
            std::array<GlobalId,8> ids{{101,203,307,409,503,607,709,811}};std::set<HexDofKey> original;
            for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i)original.insert(make_hex_dof_key(ids,9101,p,{i,j,k}));
            require(original.size()==static_cast<std::size_t>(count),"Qp local modes alias");
            std::array<int,3> permutation{{0,1,2}};const auto& ref=cell_topology3d(8).reference;
            do {
                for(int bits=0;bits<8;++bits) {
                    std::array<GlobalId,8> rotated{};
                    for(int v=0;v<8;++v) {
                        Point old{};for(int d=0;d<3;++d)old[d]=(bits&(1<<d))?1-ref[v][permutation[d]]:ref[v][permutation[d]];
                        const auto at=std::find(ref.begin(),ref.end(),old);require(at!=ref.end(),"Invalid independent cube symmetry");rotated[v]=ids[at-ref.begin()];
                    }
                    std::set<HexDofKey> changed;for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i)
                        changed.insert(make_hex_dof_key(rotated,9101,p,{i,j,k}));
                    require(changed==original,"Hex entity identity depends on local orientation");++transforms;
                }
            } while(std::next_permutation(permutation.begin(),permutation.end()));
            const auto interior=make_hex_dof_key(ids,9101,p,{1,1,1}),other=make_hex_dof_key(ids,9102,p,{1,1,1});
            require(!(interior==other),"Distinct source cells share interior field identity");
            std::array<GlobalId,8> neighbor{{203,907,1009,307,607,1103,1201,709}};
            std::set<HexDofKey> left,right;
            for(int k=0;k<n;++k)for(int j=0;j<n;++j){left.insert(make_hex_dof_key(ids,9101,p,{p,j,k}));right.insert(make_hex_dof_key(neighbor,9102,p,{0,j,k}));}
            require(left==right&&left.size()==static_cast<std::size_t>(n*n),"Neighbor Hex face modes fail to identify");
        }
        require(matrix_error<3e-11,"Assembled matrix differs from exact polynomial moments");
        require(apply_error<2e-12&&trace_error<3e-12&&constant_error<2e-13,"Tensor application or trace/reference moments failed");
        std::cout.precision(17);std::cout<<"scalar_hex_element degrees=3 geometries=2 faces=6 orientation_transforms="<<transforms
            <<" matrix_moment_max_abs="<<matrix_error<<" apply_max_abs="<<apply_error<<" trace_max_abs="<<trace_error
            <<" constant_max_abs="<<constant_error<<" status=passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
