#include "nurbs_fsi_detail.hpp"
#include "eonsim/quadrature.hpp"
#include <stdexcept>

namespace eonsim::iga {
namespace detail {
namespace {
using Index=std::size_t;
using Shape=std::array<Index,3>;
using Nodes=std::array<Index,8>;

template<class Visit>
void neighbors(const Shape& n,Index a,Visit visit) {
    const Shape c{a%n[0],(a/n[0])%n[1],a/(n[0]*n[1])};
    const auto lo=[](Index i){return i==0?0:i-1;};
    for(Index k=lo(c[2]);k<std::min(n[2],c[2]+2);++k)
        for(Index j=lo(c[1]);j<std::min(n[1],c[1]+2);++j)
            for(Index i=lo(c[0]);i<std::min(n[0],c[0]+2);++i)
                visit(i+n[0]*(j+n[1]*k));
}

// Stream sorted rows directly. Trace velocity couples into both volumes,
// pressure into the fluid only. Mesh rows have a single component per neighbor.
template<class Row>
void graph(const PatchPair& g,Row emit) {
    std::array<Index,4*27+3*9> columns{};
    Index count=0;
    auto append=[&](Index first,int width) {
        for(int i=0;i<width;++i) columns[count++]=first+i;
    };
    auto finish=[&]() { emit(columns.data(),count); count=0; };
    for(Index a=0;a<g.nf;++a) {
        neighbors(g.fluid.shape,a,[&](Index b){append(4*b,4);});
        const auto fluid_count=count;
        if(a>=g.inner)
            neighbors(g.solid->shape,a-g.inner,[&](Index b){
                if(b>=g.nt) append(g.velocity(b),3);
            });
        for(int i=0;i<3;++i) emit(columns.data(),count);
        count=fluid_count;
        finish();
    }
    for(Index a=0;a<g.inner;++a) for(int i=0;i<3;++i) {
        neighbors(g.fluid.shape,a,[&](Index b){
            append((b<g.inner?g.mesh(b):4*b)+i,1);
        });
        // Neighboring wall columns precede mesh columns in the reduced layout.
        std::sort(columns.begin(),columns.begin()+count);
        finish();
    }
    for(Index a=g.nt;a<g.ns;++a) {
        neighbors(g.solid->shape,a,[&](Index b){append(g.velocity(b),3);});
        for(int i=0;i<3;++i) emit(columns.data(),count);
        count=0;
    }
}

// Use Greville intervals just for the trilinear trial and test functions.
// The control polygon need not have a positive Jacobian. Sample coefficients
// from the certified high-order volume instead of treating it as a Hex8 mesh.
struct Interval {
    double h;
    std::array<Index,2> nearest;
};
struct Axis {
    std::vector<Interval> cells;
    Index spans;
    int width;
    Axis(const Vector& t,int degree,int rule):width(std::max(degree+1,rule)) {
        // Quadrature density changes the frozen sample index, never the
        // Greville intervals or the number of Q1 cells.
        const int controls=degree+1;
        const auto n=t.size()-controls;
        const auto* gauss=width==2?GaussLegendre<2>::points.data():
                          width==3?GaussLegendre<3>::points.data():GaussLegendre<4>::points.data();
        std::vector<long double> samples;
        for(Index i=degree;i<n;++i) if(t[i+1]>t[i]) {
            const long double left=static_cast<long double>(t[i])-t.front();
            for(int q=0;q<width;++q)
                samples.push_back(left+gauss[q]*(static_cast<long double>(t[i+1])-t[i]));
        }
        spans=samples.size()/width;
        Index next=0;
        for(Index i=0;i+1<n;++i) {
            // Difference of adjacent knot averages without subtracting large origins.
            Interval cell{(t[i+controls]-t[i+1])/degree,{}};
            if(!(cell.h>0)) throw std::invalid_argument("Collapsed Greville interval");
            long double start=0;
            for(int k=1;k<=degree;++k) start+=static_cast<long double>(t[i+k])-t.front();
            for(int q=0;q<2;++q) {
                const auto x=start/degree+GaussLegendre<2>::points[q]*cell.h;
                while(next+1<samples.size() && std::abs(samples[next+1]-x)<std::abs(samples[next]-x))
                    ++next;
                cell.nearest[q]=next;
            }
            cells.push_back(cell);
        }
    }
};

struct Cell {
    Nodes nodes;
    Vec3 h;
    std::array<Index,8> sample; // span-major, then u-fast quadrature
};

template<bool fluid,class Visitor>
void cells(const Volume<fluid>& volume,Visitor visit) {
    const auto axis=[&](int i){return Axis(volume.knots[i],volume.degree[i],volume.minimum_rule);};
    const std::array<Axis,3> axes{axis(0),axis(1),axis(2)};
    const auto& n=volume.shape;
    for(Index k=0;k+1<n[2];++k) for(Index j=0;j+1<n[1];++j) for(Index i=0;i+1<n[0];++i) {
        const Shape start{i,j,k};
        Cell c{};
        for(int d=0;d<3;++d) c.h[d]=axes[d].cells[start[d]].h;
        for(int a=0;a<8;++a) {
            Index span=0,q=0,control=0;
            for(int d=2;d>=0;--d) {
                const auto& ax=axes[d];
                const int bit=(a>>d)&1;
                const Index t=ax.cells[start[d]].nearest[bit];
                span=span*ax.spans+t/ax.width;
                q=q*ax.width+t%ax.width;
                control=control*n[d]+start[d]+bit;
            }
            c.nodes[a]=control;
            c.sample[a]=span*volume.spans.front().weights().size()+q;
        }
        visit(c);
    }
}

double dot(const Vec3& a,const Vec3& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

struct Basis {
    double value;
    Vec3 grad{};
    Matrix<double> hess{};
    Vec3 gradient(const Map<double>& map) const {
        Vec3 g{};
        for(int i=0;i<3;++i) for(int d=0;d<3;++d)
            g[i]+=grad[d]*map.inverse[d][i];
        return g;
    }
};

Basis basis(const Vec3& h,int a,int q) {
    Basis r{};
    Vec3 n{},dn{};
    for(int d=0;d<3;++d) {
        const int side=(a>>d)&1;
        const int point=(q>>d)&1;
        n[d]=GaussLegendre<2>::points[side==point?1:0];
        dn[d]=(side?1.:-1.)/h[d];
    }
    r.value=n[0]*n[1]*n[2];
    for(int i=0;i<3;++i) {
        const int j=(i+1)%3,k=(i+2)%3;
        r.grad[i]=dn[i]*n[j]*n[k];
        r.hess[j][k]=r.hess[k][j]=dn[j]*dn[k]*n[i];
    }
    return r;
}

Matrix<double> physical_hessian(const Basis& b,const Vec3& grad,const Flow& f,
                                const Map<double>& map) {
    Matrix<double> left{},result{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        double h=b.hess[i][j];
        const int l=i==j?i:6-i-j;
        for(int k=0;k<3;++k) h-=grad[k]*f.x.curvature[k][l];
        for(int k=0;k<3;++k) left[k][j]+=map.inverse[i][k]*h;
    }
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<3;++k)
        result[i][j]+=left[i][k]*map.inverse[k][j];
    return result;
}

// Scatter one small, fully integrated subcell block at a time. Contiguous
// component ranges in each sorted row only need a single lookup per block.
struct Assembly {
    const LowOrderPattern& pattern;
    Vector values;
    Assembly(const LowOrderPattern& p,const PatchPair& g):pattern(p) {
        if(p.offsets.size()!=g.n+1 || p.offsets.front()!=0 || p.offsets.back()!=p.columns.size())
            throw std::invalid_argument("Invalid low-order CSR extent");
        Index row=0,offset=0;
        graph(g,[&](const Index* columns,Index n){
            if(p.offsets[++row]!=offset+n || offset+n>p.columns.size() ||
               !std::equal(columns,columns+n,p.columns.begin()+offset))
                throw std::invalid_argument("Incompatible low-order CSR graph");
            offset+=n;
        });
        values.resize(offset);
    }
    double* at(Index row,Index column) {
        auto begin=pattern.columns.begin()+pattern.offsets[row];
        auto end=pattern.columns.begin()+pattern.offsets[row+1];
        const auto pos=std::lower_bound(begin,end,column);
        if(pos==end || *pos!=column) throw std::logic_error("Missing low-order column");
        return values.data()+(pos-pattern.columns.begin());
    }
};

law::Coefficients stabilization(const Flow& f,const Map<double>& map,const FsiParameters& p,
                                 const Vec3& span_length) {
    // Freeze tau and grad-div, using the same knot-scale metric as the high-order operator.
    law::Fields<double> fields{};
    fields.relative=f.relative;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int a=0;a<3;++a)
        fields.metric[i][j]+=(map.inverse[a][i]/span_length[a])*(map.inverse[a][j]/span_length[a]);
    struct Data {
        FluidParameters fluid;
        double metric_dt,grad_div_dt;
        bool vms;
    };
    const Data data{{p.fluid_density,p.viscosity,p.dt,0.,true,0.},p.metric_time_step(),0.,false};
    law::Coefficients c{};
    law::point_response(data,fields,c);
    return c;
}

// Oseen velocity/pressure block plus SUPG, PSPG and grad-div. Drop geometry
// and advector derivatives and additional VMS cross stresses only from P.
void fluid_cell(const Frozen& data,const Cell& cell,Assembly& out) {
    const auto& p=data.p;
    const auto& g=*data.pair;
    const auto& vol=g.fluid;
    const double mu=p.viscosity,rho=p.fluid_density;
    const double measure=cell.h[0]*cell.h[1]*cell.h[2]/8;
    double flow[8][8][4][4]{},mesh[8][8]{};
    for(int q=0;q<8;++q) {
        const Index s=cell.sample[q];
        const auto& f=data.flow[s];
        const auto& ref=vol.maps[s];
        const Map<double> map(f.x.jac);
        const auto& span=vol.spans[s/vol.spans.front().weights().size()];
        const auto c=stabilization(f,map,p,span.lengths());
        const double dv=measure*map.det,dm=measure*ref.det*p.mesh_stiffness;
        Vec3 grad[8],reference[8];
        double n[8],stream[8];
        Matrix<double> visc[8];
        for(int a=0;a<8;++a) {
            const auto shape=basis(cell.h,a,q);
            n[a]=shape.value;
            grad[a]=shape.gradient(map);
            reference[a]=shape.gradient(ref);
            stream[a]=rho*dot(f.relative,grad[a]);
            auto& h=visc[a];
            h=physical_hessian(shape,grad[a],f,map);
            const double lap=h[0][0]+h[1][1]+h[2][2];
            for(int i=0;i<3;++i) h[i][i]+=lap;
        }
        for(int a=0;a<8;++a) for(int b=0;b<8;++b) {
            const double adv=rho*n[b]/p.dt+stream[b];
            const double gg=dot(grad[a],grad[b]);
            const double supg=c.tau*stream[a];
            auto& block=flow[a][b];
            for(int i=0;i<3;++i) {
                block[i][i]+=dv*((n[a]+supg)*adv+mu*gg);
                for(int j=0;j<3;++j)
                    block[i][j]+=dv*(mu*grad[a][j]*grad[b][i]+c.grad_div*grad[a][i]*grad[b][j]
                                         -supg*mu*visc[b][i][j]);
                block[i][3]+=dv*(-grad[a][i]*n[b]+supg*grad[b][i]);
                block[3][i]+=dv*(n[a]*grad[b][i]+c.tau*(adv*grad[a][i]-mu*dot(grad[a],visc[b][i])));
            }
            block[3][3]+=dv*c.tau*gg;
            mesh[a][b]+=dm*dot(reference[a],reference[b]);
        }
    }
    for(int a=0;a<8;++a) for(int b=0;b<8;++b) {
        const auto row=cell.nodes[a],col=cell.nodes[b];
        for(int i=0;i<4;++i) {
            auto* r=out.at(4*row+i,4*col);
            for(int j=0;j<4;++j) r[j]+=flow[a][b][i][j];
        }
        if(row>=g.inner) continue;
        // Only the column is lifted. Interface mesh rows would feed an
        // artificial force back to the shared momentum equation.
        const auto slot=col<g.inner?g.mesh(col):4*col;
        const double scale=col<g.inner?1.:p.dt;
        for(int i=0;i<3;++i) *out.at(g.mesh(row)+i,slot+i)+=scale*mesh[a][b];
    }
}

void solid_cell(const Frozen& data,const Cell& cell,Assembly& out) {
    const auto& g=*data.pair;
    const auto& p=data.p;
    const double measure=cell.h[0]*cell.h[1]*cell.h[2]/8;
    double block[8][8][3][3]{};
    for(int q=0;q<8;++q) {
        const auto s=cell.sample[q];
        const auto& ref=g.solid->maps[s];
        const double dv=measure*ref.det;
        Vec3 grad[8];
        double n[8];
        for(int a=0;a<8;++a) {
            const auto shape=basis(cell.h,a,q);
            grad[a]=shape.gradient(ref);
            n[a]=shape.value;
        }
        for(int b=0;b<8;++b) for(int j=0;j<3;++j) {
            Tensor h{};
            for(int k=0;k<3;++k) h[3*j+k]=p.dt*grad[b][k];
            const auto dp=piola_action(data.material[s],h);
            for(int a=0;a<8;++a) {
                block[a][b][j][j]+=dv*p.solid_density*n[a]*n[b]/p.dt;
                for(int i=0;i<3;++i) for(int k=0;k<3;++k)
                    block[a][b][i][j]+=dv*grad[a][k]*dp[3*i+k];
            }
        }
    }
    for(int a=0;a<8;++a) for(int b=0;b<8;++b) for(int i=0;i<3;++i) {
        auto* r=out.at(g.velocity(cell.nodes[a])+i,g.velocity(cell.nodes[b]));
        for(int j=0;j<3;++j) r[j]+=block[a][b][i][j];
    }
}
} // namespace
} // namespace detail

LowOrderPattern FsiPatch::low_order_pattern() const {
    LowOrderPattern p;
    p.offsets.reserve(size()+1);
    p.offsets.push_back(0);
    detail::graph(*pair_,[&](const std::size_t* columns,std::size_t n){
        p.columns.insert(p.columns.end(),columns,columns+n);
        p.offsets.push_back(p.columns.size());
    });
    return p;
}

std::vector<double> FsiLinearization::low_order_values(const LowOrderPattern& pattern) const {
    detail::Assembly out(pattern,*data_->pair);
    detail::cells(data_->pair->fluid,[&](const auto& cell){detail::fluid_cell(*data_,cell,out);});
    if(data_->pair->solid)
        detail::cells(*data_->pair->solid,[&](const auto& cell){detail::solid_cell(*data_,cell,out);});
    for(double v:out.values)
        if(!std::isfinite(v)) throw StepRejected("Nonfinite NURBS low-order preconditioner");
    return std::move(out.values);
}
} // namespace eonsim::iga
