#include "eonsim/valve/shell.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::valve;

void require(bool ok,const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

double sample(const Shell& shell,const Points& x) {
    Points g(x.size());
    return shell.assemble(x,g);
}

// Check all columns including membrane prestress and variations of the
// dihedral normal on a bent, nonuniform, initially curved patch.
void linearization() {
    Points X{{0,0,0},{1,.1,.02},{.01,.7,.1},{1.1,.85,-.17},{.7,1.4,.3}};
    Faces faces{{0,1,2},{1,3,2},{3,4,2}};
    const Shell shell(X,faces,1200,.34,.23);
    Points x=X;
    x[3]={1,.7,.35};
    x[1][0]+=.07;
    constexpr int n=15;
    double K[n][n]{};
    Points gradient(X.size());
    const double U=shell.assemble(x,gradient,[&](int i,int j,double v){ K[i][j]+=v; });
    require(U>0,"deformed patch has zero energy");
    const double h=1.e-6;
    double errG=0,errK=0,gnorm=0,knorm=0;
    for (int i=0;i<n;++i) {
        auto a=x,b=x;
        a[i/3][i%3]+=h;
        b[i/3][i%3]-=h;
        Points ga(x.size()),gb(x.size());
        const double du=(shell.assemble(a,ga)-shell.assemble(b,gb))/(2*h);
        errG=std::max(errG,std::abs(du-gradient[i/3][i%3]));
        gnorm=std::max(gnorm,std::abs(du));
        for (int j=0;j<n;++j) {
            const double dg=(ga[j/3][j%3]-gb[j/3][j%3])/(2*h);
            errK=std::max(errK,std::abs(dg-K[j][i]));
            knorm=std::max(knorm,std::abs(dg));
            require(std::abs(K[i][j]-K[j][i])<1.e-10,"nonsymmetric shell tangent");
        }
    }
    std::cout<<"relative energy derivative "<<errG/gnorm<<", tangent "<<errK/knorm<<'\n';
    require(errG<1.e-8*gnorm && errK<1.e-8*knorm,"shell variation failed");

    // Flipping a single face changes its local angle signs in pairs.
    auto mixed=faces;
    std::swap(mixed[1][0],mixed[1][1]);
    std::reverse(mixed.begin(),mixed.end());
    const Shell reordered(X,mixed,1200,.34,.23);
    require(std::abs(sample(reordered,x)-U)<1.e-12*U,"face winding changed shell energy");

    const auto rotate=[](Points& p) {
        for (auto& v:p) v={-v[1]+1.2,-v[2]-2.1,v[0]+.37};
    };
    rotate(x);
    rotate(X);
    require(std::abs(sample(shell,x)-U)<1.e-12*U,"rigid rotation changed energy");
    require(sample(shell,X)<1.e-24,"rigid rotation strained a shell");
    x[1]=x[2];
    bool rejected=false;
    try { sample(shell,x); } catch(const std::domain_error&) { rejected=true; }
    require(rejected,"collapsed face accepted");
}

struct Strip {
    Points X;
    Faces faces;
    explicit Strip(int n,double width) {
        for (int i=0;i<=n;++i) {
            X.push_back({double(i)/n,0,0});
            X.push_back({double(i)/n,width,0});
            if (i==0) continue;
            const int a=2*(i-1);
            faces.push_back({a,a+2,a+1});
            faces.push_back({a+1,a+2,a+3});
        }
    }
};

// Tiny, symmetric positive definite reference systems in these tests.
void solve_spd(std::vector<std::vector<double>>& K,std::vector<double>& w) {
    const int m=static_cast<int>(w.size());
    for (int k=0;k<m;++k) {
        require(K[k][k]>0,"cantilever stiffness lost positivity");
        for (int i=k+1;i<m;++i) {
            const double s=K[i][k]/K[k][k];
            for (int j=k+1;j<m;++j) K[i][j]-=s*K[k][j];
            w[i]-=s*w[k];
        }
    }
    for (int i=m-1;i>=0;--i) {
        for (int j=i+1;j<m;++j) w[i]-=K[i][j]*w[j];
        w[i]/=K[i][i];
    }
}

// Cylindrical bending: tie transverse displacements on each section so a
// one-cell-wide triangular mesh cannot twist. The first two sections are
// clamped. Compare the incremental end shear response with FL³/(3EI).
double cantilever(int n) {
    const double width=.1,t=.01,E=1.2e8;
    const Strip mesh(n,width);
    const Shell shell(mesh.X,mesh.faces,E,0,t);
    const int m=n-1;
    std::vector<std::vector<double>> K(m,std::vector<double>(m));
    Points g(mesh.X.size());
    shell.assemble(mesh.X,g,[&](int i,int j,double a){
        if (i%3==2 && j%3==2 && i>=12 && j>=12) K[i/6-2][j/6-2]+=a;
    });
    std::vector<double> w(m);
    w[m-1]=1;
    solve_spd(K,w);
    const double EI=E*width*t*t*t/12;
    // Clamp represented by the first segment, i.e. half a cell offset.
    const double L=1-.5/n;
    const double relative=std::abs(w[m-1]/(L*L*L/(3*EI))-1);
    std::cout<<"cantilever "<<n<<" tip relative "<<relative<<'\n';
    return relative;
}

// Flat 1 x 0.5 plate with a transverse tip line load q. For nu=0 the
// Kirchhoff-Love solution w=q*x²*(3L-x)/(6D) satisfies the free side
// moment and shear conditions. This is an incremental bending test.
enum class Split { alternating, aligned, mirrored };
double free_plate(int n,Split split) {
    const int ny=n/2, stride=ny+1;
    const double L=1,width=.5,t=.01,E=1.2e7,q=.01;
    const double dx=L/(n-.5),dy=width/ny,D=E*t*t*t/12;
    Points X;
    Faces faces;
    for (int i=0;i<=n;++i) for (int j=0;j<=ny;++j) {
        // The clamp is at x=0, midway between the two fixed rows.
        X.push_back({(i-.5)*dx,j*dy,0});
        if (!i || !j) continue;
        const int a=(i-1)*stride+j-1,b=a+stride,c=b+1,d=a+1;
        if (split==Split::mirrored || (split==Split::alternating && j%2)) {
            faces.push_back({a,b,d});
            faces.push_back({d,b,c});
        } else {
            faces.push_back({a,b,c});
            faces.push_back({a,c,d});
        }
    }
    const Shell shell(X,faces,E,0,t);
    const int fixed=2*stride, free=(n-1)*stride;
    std::vector<std::vector<double>> K(free,std::vector<double>(free));
    std::vector<std::vector<double>> support(fixed,std::vector<double>(free));
    Points g(X.size());
    shell.assemble(X,g,[&](int i,int j,double value){
        // Every free node has its own w. In-plane motion is unforced
        // and decouples exactly at the flat, stress-free configuration.
        if ((i%3==2)!=(j%3==2)) require(value==0,"unexpected bending/stretch coupling");
        if (i%3!=2 || j%3!=2 || j/3<fixed) return;
        const int row=i/3,col=j/3-fixed;
        if (row<fixed) support[row][col]+=value;
        else K[row-fixed][col]+=value;
    });
    std::vector<double> w(free);
    for (int j=0;j<=ny;++j) w[free-stride+j]=q*dy*((j==0 || j==ny)?.5:1.);
    solve_spd(K,w);
    double force=q*width,moment=force*L;
    for (int i=0;i<fixed;++i) for (int j=0;j<free;++j) {
        const double reaction=support[i][j]*w[j];
        force+=reaction;
        moment+=X[i][0]*reaction;
    }
    require(std::abs(force)<1.e-8*q*width && std::abs(moment)<1.e-8*q*width*L,
            "free plate support imbalance");
    const double exact=q*L*L*L/(3*D);
    double worst=0,mirror=0,mean=0;
    for (int j=0;j<=ny;++j) {
        const double tip=w[free-stride+j];
        require(std::isfinite(tip) && tip>0,"invalid free plate response");
        worst=std::max(worst,std::abs(tip/exact-1));
        mirror=std::max(mirror,std::abs(tip-w[free-1-j])/exact);
        mean+=tip*dy*((j==0 || j==ny)?.5:1.)/width;
    }
    const char* label=split==Split::alternating?" alternating":split==Split::aligned?" aligned":" mirrored";
    std::cout<<"free plate "<<n<<"x"<<ny<<label
             <<" mean tip "<<mean<<" worst relative "<<worst<<" mirror "<<mirror<<'\n';
    require(mirror<1.e-8,"free plate lost reflection symmetry");
    return worst;
}

// A quadratic deflection w on a unit-area sheared parallelogram probes
// twist, both principal curvatures and Poisson coupling. Compare w^T K w
// to twice the continuum energy. Only boundary triangles lack neighbours.
double skew_patch(int n) {
    const double E=1.2e7,nu=.27,t=.01,D=E*t*t*t/(12*(1-nu*nu));
    const double a=.7,b=-.41,c=-.35;
    Points X;
    Faces faces;
    std::vector<double> w;
    for (int i=0;i<=n;++i) for (int j=0;j<=n;++j) {
        const double x=(i+.28*j)/n,y=double(j)/n;
        X.push_back({x,y,0});
        w.push_back(.5*(a*x*x+2*b*x*y+c*y*y));
        if (i && j) {
            const int p=i*(n+1)+j;
            faces.push_back({p-n-2,p-1,p});
            faces.push_back({p-n-2,p,p-n-1});
        }
    }
    const Shell shell(X,faces,E,nu,t);
    Points g(X.size());
    std::vector<double> Kw(w.size());
    shell.assemble(X,g,[&](int i,int j,double value){
        if (i%3==2 && j%3==2) Kw[i/3]+=value*w[j/3];
    });
    double energy=0;
    for (std::size_t i=0;i<w.size();++i) energy+=w[i]*Kw[i];
    const double exact=D*(a*a+c*c+2*nu*a*c+2*(1-nu)*b*b);
    const double error=std::abs(energy/exact-1);
    std::cout<<"skew patch "<<n<<"x"<<n<<" energy relative "<<error<<'\n';
    return error;
}

// Exact discrete isometry winding a strip by 150 degrees. Each interior
// cross-section turns by theta; the diagonal edges remain coplanar.
void bending() {
    const int n=24;
    const double width=.1,E=2.7e6,nu=.3,theta=std::acos(-1.)*5/(6*(n-1));
    const Strip mesh(n,width);
    auto x=mesh.X;
    for (int i=1;i<=n;++i) for (int k=0;k<2;++k) {
        x[2*i+k][0]=x[2*i+k-2][0]+std::cos((i-1)*theta)/n;
        x[2*i+k][2]=x[2*i+k-2][2]+std::sin((i-1)*theta)/n;
    }
    for (double t:{.01,.001,.0001}) {
        const Shell shell(mesh.X,mesh.faces,E,nu,t);
        const double D=E*t*t*t/(12*(1-nu*nu));
        const double expected=.5*D*width*n*theta*theta*(n-1);
        const double relative=std::abs(sample(shell,x)/expected-1);
        std::cout<<"bend t="<<t<<" relative "<<relative<<'\n';
        require(relative<1.e-10,"finite rotation energy or thickness scaling failed");
    }
}

} // namespace
int main() {
    try {
        std::cout<<std::setprecision(9);
        linearization();
        bending();
        const double coarse=cantilever(8),fine=cantilever(24);
        require(fine<.001 && fine<coarse/6,"cantilever refinement failed");
        for (auto split:{Split::alternating,Split::aligned,Split::mirrored}) {
            const double a=free_plate(8,split),b=free_plate(16,split),c=free_plate(24,split);
            require(c<.001 && c<b && b<a && c<a/6,"free plate refinement failed");
        }
        const double a=skew_patch(8),b=skew_patch(16),c=skew_patch(32);
        require(c<.05 && c<.6*b && b<.6*a,"skew plate energy refinement failed");
        return 0;
    } catch(const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
