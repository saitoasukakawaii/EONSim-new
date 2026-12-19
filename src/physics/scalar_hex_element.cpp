#include "eonsim/scalar_hex_element.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <cmath>
#include <stdexcept>
#include <type_traits>

namespace eonsim {
namespace {
constexpr std::array<double,4> gp{{.0694318442029737124,.330009478207571868,.669990521792428132,.930568155797026288}};
constexpr std::array<double,4> gw{{.173927422568726929,.326072577431273071,.326072577431273071,.173927422568726929}};
int index(int nx,int ny,int i,int j,int k){return i+nx*(j+ny*k);}
template<class Work> void with_nodes(const HexBasis& basis,Work work) {
    switch(basis.nodes) {
    case 2:return work(std::integral_constant<int,2>{});
    case 3:return work(std::integral_constant<int,3>{});
    case 4:return work(std::integral_constant<int,4>{});
    default:throw std::runtime_error("Tensor Hex basis must have 2, 3 or 4 nodes per axis");
    }
}

// The forward and transpose maps read the same 4 x N basis. Fixed strides
// avoid creating a transposed table at each element and each MatMult.
template<int N,bool Transpose> constexpr int entry(int row,int column) {
    return Transpose ? column*N+row : row*N+column;
}
template<int N,bool Transpose=false>
void tensor(const std::array<double,16>& x,const std::array<double,16>& y,const std::array<double,16>& z,
            const std::array<double,64>& u,std::array<double,64>& v) {
    constexpr int in=Transpose?4:N,out=Transpose?N:4;
    std::array<double,out*in*in> first{};
    std::array<double,out*out*in> second{};
    for(int k=0;k<in;++k)for(int j=0;j<in;++j)for(int a=0;a<out;++a)for(int i=0;i<in;++i)
        first[index(out,in,a,j,k)]+=x[entry<N,Transpose>(a,i)]*u[index(in,in,i,j,k)];
    // Traverse contiguous output lanes while preserving the summation
    // order for each lane (i, then j, then k).
    for(int k=0;k<in;++k)for(int b=0;b<out;++b)for(int j=0;j<in;++j)for(int a=0;a<out;++a)
        second[index(out,out,a,b,k)]+=y[entry<N,Transpose>(b,j)]*first[index(out,in,a,j,k)];
    v.fill(0.);
    for(int c=0;c<out;++c)for(int k=0;k<in;++k)for(int b=0;b<out;++b)for(int a=0;a<out;++a)
        v[index(out,out,a,b,c)]+=z[entry<N,Transpose>(c,k)]*second[index(out,out,a,b,k)];
}
template<int N,bool Transpose=false>
void surface(const std::array<double,16>& basis,const std::array<double,16>& u,std::array<double,16>& v) {
    constexpr int in=Transpose?4:N,out=Transpose?N:4;
    std::array<double,out*in> first{};
    for(int j=0;j<in;++j)for(int a=0;a<out;++a)for(int i=0;i<in;++i)
        first[a+out*j]+=basis[entry<N,Transpose>(a,i)]*u[i+in*j];
    v.fill(0.);
    for(int b=0;b<out;++b)for(int j=0;j<in;++j)for(int a=0;a<out;++a)
        v[a+out*b]+=basis[entry<N,Transpose>(b,j)]*first[a+out*j];
}
template<int N>
void reference_gradients(const HexBasis& basis,const std::array<double,64>& input,std::array<std::array<double,64>,3>& output) {
    tensor<N>(basis.derivative,basis.value,basis.value,input,output[0]);
    tensor<N>(basis.value,basis.derivative,basis.value,input,output[1]);
    tensor<N>(basis.value,basis.value,basis.derivative,input,output[2]);
}
Point cross(const Point& a,const Point& b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double product(const Point& a,const Point& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double metric_product(const std::array<double,6>& g,const Point& a,const Point& b) {
    return g[0]*a[0]*b[0]+g[1]*a[1]*b[1]+g[2]*a[2]*b[2]+
        g[3]*(a[0]*b[1]+a[1]*b[0])+g[4]*(a[0]*b[2]+a[2]*b[0])+g[5]*(a[1]*b[2]+a[2]*b[1]);
}
template<class Work>
void visit_gradients(const HexBasis& basis,int n,int qx,int qy,int qz,Work work) {
    for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i)
        work(index(n,n,i,j,k),Point{
            basis.derivative[qx*n+i]*basis.value[qy*n+j]*basis.value[qz*n+k],
            basis.value[qx*n+i]*basis.derivative[qy*n+j]*basis.value[qz*n+k],
            basis.value[qx*n+i]*basis.value[qy*n+j]*basis.derivative[qz*n+k]});
}
}
const std::array<double,4>& hex_gauss_points(){return gp;}
const std::array<double,4>& hex_gauss_weights(){return gw;}
HexBasis make_hex_basis(int degree) {
    if(degree<1||degree>3)throw std::runtime_error("Tensor Hex degree must be 1, 2 or 3");
    HexBasis result;result.degree=degree;result.nodes=degree+1;const int n=result.nodes;
    for(int q=0;q<4;++q)for(int i=0;i<n;++i) {
        const double xi=double(i)/degree;double value=1,derivative=0;
        for(int j=0;j<n;++j)if(j!=i)value*=(gp[q]-double(j)/degree)/(xi-double(j)/degree);
        for(int j=0;j<n;++j)if(j!=i) {
            double term=1/(xi-double(j)/degree);
            for(int k=0;k<n;++k)if(k!=i&&k!=j)term*=(gp[q]-double(k)/degree)/(xi-double(k)/degree);
            derivative+=term;
        }
        result.value[q*n+i]=value;result.derivative[q*n+i]=derivative;
    }
    return result;
}
namespace {
HexMapping map_hex_basis(const std::array<Point,8>& geometry,const Scalar3DBasis& basis) {
    HexMapping result;
    for(int v=0;v<8;++v)for(int a=0;a<3;++a) {
        result.position[a]+=basis.value[v]*geometry[v][a];
        for(int b=0;b<3;++b)result.jacobian[a][b]+=geometry[v][a]*basis.gradient[v][b];
    }
    const auto& j=result.jacobian;
    result.inverse_transpose={cross(j[1],j[2]),cross(j[2],j[0]),cross(j[0],j[1])};
    result.determinant=product(j[0],result.inverse_transpose[0]);
    if(!(result.determinant>0)||!std::isfinite(result.determinant))throw std::runtime_error("Invalid Hex mapping determinant");
    for(auto& row:result.inverse_transpose)for(auto& value:row)value/=result.determinant;
    return result;
}
} // namespace
HexMapping hex_mapping(const std::array<Point,8>& geometry,const Point& ref) {
    return map_hex_basis(geometry,tabulate_scalar3d(8,ref));
}
HexQData make_hex_qdata(const std::array<Point,8>& geometry,double diffusivity) {
    validate_scalar3d_geometry(geometry,8);
    if(!(diffusivity>0)||!std::isfinite(diffusivity))throw std::runtime_error("Hex diffusivity must be positive and finite");
    // The Q1 geometry basis is common to Q2 and Q3. Keep the x-fast index
    // order of the tensor contractions, including on warped elements.
    static const auto reference=[] {
        std::array<Scalar3DBasis,64> table;
        for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i)
            table[index(4,4,i,j,k)]=tabulate_scalar3d(8,{gp[i],gp[j],gp[k]});
        return table;
    }();
    HexQData result;
    for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i) {
        const int q=index(4,4,i,j,k);const auto map=map_hex_basis(geometry,reference[q]);
        result.position[q]=map.position;result.weight[q]=gw[i]*gw[j]*gw[k]*map.determinant;
        const int a[6]{0,1,2,0,0,1},b[6]{0,1,2,1,2,2};
        for(int entry=0;entry<6;++entry) {
            double value=0;for(int physical=0;physical<3;++physical)
                value+=map.inverse_transpose[physical][a[entry]]*map.inverse_transpose[physical][b[entry]];
            result.metric[q][entry]=diffusivity*result.weight[q]*value;
            if(!std::isfinite(result.metric[q][entry]))throw std::runtime_error("Nonfinite Hex quadrature metric");
        }
        if(!(result.weight[q]>0)||!std::isfinite(result.weight[q]))throw std::runtime_error("Invalid Hex quadrature weight");
    }
    return result;
}
HexTraceData make_hex_trace_data(const std::array<Point,8>& geometry,int face,double robin) {
    if(face<0||face>=6||robin<0||!std::isfinite(robin))throw std::runtime_error("Invalid Hex Robin trace");
    HexTraceData result;result.face=face;
    const int first=(face==3||face==5)?1:0,second=face<2?1:2;
    for(int b=0;b<4;++b)for(int a=0;a<4;++a) {
        Point ref{};ref[first]=gp[a];ref[second]=gp[b];
        if(face==1)ref[2]=1;
        if(face==3)ref[0]=1;
        if(face==4)ref[1]=1;
        const auto map=hex_mapping(geometry,ref);Point t1{},t2{};
        for(int d=0;d<3;++d){t1[d]=map.jacobian[d][first];t2[d]=map.jacobian[d][second];}
        Point normal=cross(t1,t2);const double norm=std::sqrt(product(normal,normal));
        if(!(norm>0)||!std::isfinite(norm))throw std::runtime_error("Invalid Hex trace Jacobian");
        const double sign=(face==0||face==4||face==5)?-1:1;
        const int q=a+4*b;result.position[q]=map.position;
        for(int d=0;d<3;++d)result.normal[q][d]=sign*normal[d]/norm;
        result.weight[q]=gw[a]*gw[b]*norm;result.robin_weight[q]=robin*result.weight[q];
        if(!std::isfinite(result.robin_weight[q]))throw std::runtime_error("Nonfinite Hex Robin quadrature");
    }
    return result;
}
void hex_values(const HexBasis& basis,const std::array<double,64>& input,std::array<double,64>& output) {
    with_nodes(basis,[&](auto n){tensor<decltype(n)::value>(basis.value,basis.value,basis.value,input,output);});
}
void hex_reference_gradients(const HexBasis& basis,const std::array<double,64>& input,std::array<std::array<double,64>,3>& output) {
    with_nodes(basis,[&](auto n){reference_gradients<decltype(n)::value>(basis,input,output);});
}
template<int N>
void hex_detail::Tensor<N>::apply(const HexBasis& basis,const HexQData& data,
                                  const std::array<double,64>& input,std::array<double,64>& output) {
    std::array<std::array<double,64>,3> gradient,flux;
    reference_gradients<N>(basis,input,gradient);
    for(int q=0;q<64;++q) {
        const auto& g=data.metric[q];const double x=gradient[0][q],y=gradient[1][q],z=gradient[2][q];
        flux[0][q]=g[0]*x+g[3]*y+g[4]*z;flux[1][q]=g[3]*x+g[1]*y+g[5]*z;flux[2][q]=g[4]*x+g[5]*y+g[2]*z;
    }
    const auto& b=basis.value;
    const auto& d=basis.derivative;
    std::array<double,64> work;
    tensor<N,true>(d,b,b,flux[0],output);
    tensor<N,true>(b,d,b,flux[1],work);
    for(int i=0;i<N*N*N;++i)output[i]+=work[i];
    tensor<N,true>(b,b,d,flux[2],work);
    for(int i=0;i<N*N*N;++i)output[i]+=work[i];
}
void hex_apply(const HexBasis& basis,const HexQData& data,const std::array<double,64>& input,std::array<double,64>& output) {
    with_nodes(basis,[&](auto n){hex_detail::Tensor<decltype(n)::value>::apply(basis,data,input,output);});
}
std::vector<double> hex_matrix(const HexBasis& basis,const HexQData& data) {
    const int n=basis.nodes*basis.nodes*basis.nodes;std::vector<double> result(n*n);
    std::array<Point,64> grad;
    for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i) {
        visit_gradients(basis,basis.nodes,i,j,k,[&](int a,const Point& g){grad[a]=g;});
        const auto& metric=data.metric[index(4,4,i,j,k)];
        for(int a=0;a<n;++a)for(int b=0;b<n;++b)result[a*n+b]+=metric_product(metric,grad[a],grad[b]);
    }
    return result;
}
std::array<double,64> hex_diagonal(const HexBasis& basis,const HexQData& data) {
    std::array<double,64> result{};
    with_nodes(basis,[&](auto size) {
        constexpr int N=decltype(size)::value;
        for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i) {
            const auto& metric=data.metric[index(4,4,i,j,k)];
            visit_gradients(basis,N,i,j,k,[&](int a,const Point& g){result[a]+=metric_product(metric,g,g);});
        }
    });
    return result;
}
std::array<double,64> hex_load(const HexBasis& basis,const HexQData& data,const std::array<double,64>& source) {
    std::array<double,64> weighted{},result{};for(int q=0;q<64;++q)weighted[q]=data.weight[q]*source[q];
    with_nodes(basis,[&](auto n){tensor<decltype(n)::value,true>(basis.value,basis.value,basis.value,weighted,result);});
    return result;
}
template<int N>
void hex_detail::Tensor<N>::trace_apply(const HexBasis& basis,const HexTraceData& data,
                                        const std::array<double,16>& input,std::array<double,16>& output) {
    std::array<double,16> values;
    surface<N>(basis.value,input,values);
    for(int q=0;q<16;++q)values[q]*=data.robin_weight[q];
    surface<N,true>(basis.value,values,output);
}
template struct hex_detail::Tensor<2>;
template struct hex_detail::Tensor<3>;
template struct hex_detail::Tensor<4>;
void hex_trace_apply(const HexBasis& basis,const HexTraceData& data,const std::array<double,16>& input,std::array<double,16>& output) {
    with_nodes(basis,[&](auto n){hex_detail::Tensor<decltype(n)::value>::trace_apply(basis,data,input,output);});
}
std::vector<double> hex_trace_matrix(const HexBasis& basis,const HexTraceData& data) {
    const int n=basis.nodes,count=n*n;std::vector<double> result(count*count);
    for(int b=0;b<4;++b)for(int a=0;a<4;++a)for(int j=0;j<n;++j)for(int i=0;i<n;++i)
        for(int l=0;l<n;++l)for(int k=0;k<n;++k)
            result[(i+n*j)*count+k+n*l]+=data.robin_weight[a+4*b]*basis.value[a*n+i]*basis.value[b*n+j]*basis.value[a*n+k]*basis.value[b*n+l];
    return result;
}
std::array<double,16> hex_trace_diagonal(const HexBasis& basis,const HexTraceData& data) {
    std::array<double,16> result{};const int n=basis.nodes;
    for(int b=0;b<4;++b)for(int a=0;a<4;++a)for(int j=0;j<n;++j)for(int i=0;i<n;++i) {
        const double value=basis.value[a*n+i]*basis.value[b*n+j];result[i+n*j]+=data.robin_weight[a+4*b]*value*value;
    }
    return result;
}
std::array<double,16> hex_trace_load(const HexBasis& basis,const HexTraceData& data,const std::array<double,16>& source) {
    std::array<double,16> values{},result{};for(int q=0;q<16;++q)values[q]=data.weight[q]*source[q];
    with_nodes(basis,[&](auto n){surface<decltype(n)::value,true>(basis.value,values,result);});
    return result;
}
} // namespace eonsim
