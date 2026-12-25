// Offline comparison for legacy ASCII VTK pairs written by eonsim_valve.
// Default: integrate relative normal slip on the Tri3 midsurfaces.
// --gaps: reconstruct generated root openings, check topology and integrate
// the two triangulations separately using the independent long-double clipper.
#include "flux_audit.hpp"
#include <set>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string>
using namespace eonsim::valve;

void token(std::istream& in,const std::string& name) {
    std::string s;
    while(in>>s) if(s==name) return;
    throw std::runtime_error("missing "+name);
}
template<class C>
std::pair<int,double> read(const std::string& path,Points& x,C& cells,Points& v) {
    std::ifstream file(path);
    if(!file) throw std::runtime_error("cannot read "+path);
    int step=0,count=0,size=0;
    double t=0.;
    token(file,"TIME");token(file,"double");file>>t;
    token(file,"CYCLE");token(file,"int");file>>step;
    token(file,"POINTS");file>>count;token(file,"double");
    if(!file||count<1) throw std::runtime_error("invalid point count");
    if(!std::isfinite(t)) throw std::runtime_error("invalid time");
    x.resize(count);v.resize(count);
    for(auto& p:x) for(double& z:p) file>>z;
    token(file,"CELLS");file>>count>>size;
    if(!file||count<1) throw std::runtime_error("invalid cell count");
    cells.resize(count);
    for(auto& c:cells) {
        file>>size;
        if(!file||size!=int(c.size())) throw std::runtime_error("unexpected cell type");
        for(int& j:c) {
            if(!(file>>j) || j<0 || std::size_t(j)>=x.size())
                throw std::runtime_error("invalid vertex index");
        }
    }
    if(cells.front().size()==4) {
        token(file,"domain");token(file,"LOOKUP_TABLE");token(file,"default");
        int m=0;
        for(int i=0;i<count;++i) {
            int d=0;file>>d;
            if(!file || (d!=1&&d!=2)) throw std::runtime_error("invalid domain");
            if(d==1) cells[m++]=cells[i];
        }
        cells.resize(m);
    }
    token(file,"velocity");token(file,"double");
    for(auto& p:v) for(double& z:p) file>>z;
    if(!file || cells.empty()) throw std::runtime_error("bad VTK");
    for(const auto* field:{&x,&v})
        for(const auto& p:*field) for(double z:p)
            if(!std::isfinite(z)) throw std::runtime_error("nonfinite VTK field");
    return {step,t};
}

void require(bool ok, const std::string& why) {
    if(!ok) throw std::runtime_error(why);
}
struct Completion {
    Faces outer,inner,central;
    std::vector<int> boundary;
    double projected=0.;
    double closure_error=0.;
    // Check incidence, orientation, connectivity and projected annular area.
    void check(const Faces& leaflet,const Points& x) {
        using namespace clip_detail;
        using Edge=std::pair<int,int>;
        std::set<Edge> directed,margin;
        std::set<int> vertices;
        for(int j=0;j<int(boundary.size());++j)
            margin.insert({boundary[j],boundary[(j+1)%boundary.size()]});
        int F=0;
        Real rz=0;
        for(const auto* sheet:std::array<const Faces*,4>{&leaflet,&outer,&inner,&central}){
            for(const auto& tri:*sheet) {
                ++F;
                const V a=extend(x.at(tri[0])),b=extend(x.at(tri[1])),c=extend(x.at(tri[2]));
                const V grad=cross(sub(b,a),sub(c,a));
                require(norm(grad)>1.e-15,"collapsed triangle");
                rz+=grad[2]/2;
                if(sheet!=&leaflet) projected+=double(grad[2]/2);
                for(int j=0;j<3;++j) {
                    vertices.insert(tri[j]);
                    require(directed.insert({tri[j],tri[(j+1)%3]}).second,"repeated oriented edge");
                }
            }
        }
        require(vertices.size()==x.size(),"missing vertex");
        for(auto e:directed)
            require(directed.count({e.second,e.first})+margin.count(e)==1,"nonmanifold or detached edge");
        Real annulus=0;
        for(auto e:margin){
            require(directed.count(e)==1,"missing perimeter edge");
            annulus+=cross(extend(x.at(e.first)),extend(x.at(e.second)))[2]/2;
        }
        const int E=(int(directed.size())+int(margin.size()))/2;
        require(int(x.size())-E+F==1,"Euler disk check");
        std::set<int> connected{0};
        std::size_t previous;
        do {
            previous=connected.size();
            for(auto e:directed) if(connected.count(e.first)) connected.insert(e.second);
        } while(connected.size()>previous);
        require(connected.size()==x.size(),"disconnected surface");
        closure_error=double(std::abs(rz-annulus));
        require(closure_error<1.e-12,"incorrect projected area closure");
    }
};

Completion build(const Points& g,const Points& u,const Faces& leaf,Points& x,Points& v) {
    using namespace clip_detail;
    const int count=3, n=int(leaf.size())/3;
    const int width=n/3, stride=width*2+3;
    require(leaf.size()==3u*n && n>=6 && n%3==0 && x.size()==std::size_t(3*stride) && int(g.size())==6*(3*n+1),"expected elastic root layout");
    Tri tips{};
    Completion out;
    auto quad=[](Faces& section,int p,int q,int r,int s) {
        section.push_back({p,q,r});
        section.push_back({p,r,s});
    };
    for (int j=0;j<count;++j) {
        const int first=stride*j,next=stride*((j+1)%3);
        const int a0=first+width,b0=a0+width+1,t0=first+stride-1;
        const int a1=next,b1=a1+width+1,t1=next+stride-1;
        const int annulus=2*(2*n+1)+n+1;
        const int ray=((j+1)*width)%n, anchor=annulus+ray;
        const int w=int(x.size());
        x.push_back(g.at(anchor));
        v.push_back(u.at(anchor));
        for (int y=first;y<=a0;++y) out.boundary.push_back(y);
        out.boundary.push_back(w);
        // Frames must use matching orientation and the actual moving wall.
        for(int side:{-1,1}) {
            const int neighbor=annulus+(ray+n+side)%n;
            const int pt=side<0?a0:a1;
            const V dx=sub(extend(g[neighbor]),extend(x[w])),dv=sub(extend(u[neighbor]),extend(v[w]));
            const V px=sub(extend(x[pt]),extend(x[w])),pv=sub(extend(v[pt]),extend(v[w]));
            const Real q=dot(px,dx)/dot(dx,dx);
            require(0<q && q<1,"outside seam");
            for(int k=0;k<3;++k)
              require(std::abs(px[k]-q*dx[k])<1.e-11 && std::abs(pv[k]-q*dv[k])<1.e-11,"wrong commissure");
        }
        out.outer.push_back({a0,w,a1});
        quad(out.outer,a0,a1,b1,b0);
        quad(out.inner,b0,b1,t1,t0);
        tips[j]=t0;
    }
    out.central.push_back(tips);
    out.check(leaf,x);
    return out;
}
// q is ordered counterclockwise viewed from +z. Subdivide a bilinear ruled
// patch in its reference square, interpolating coordinates and physical
// velocities with the same material weights at each generated point.
void refine(Points& x,Points& v,Faces& f,std::array<int,4> q,int n,bool flip) {
    const int start=int(x.size());
    auto interpolate=[&](const Points& z,long double a,long double b) -> Vec {
        Vec point{};
        for(int d=0;d<3;++d)
            point[d]=double((1-b)*((1-a)*z[q[0]][d]+a*z[q[1]][d])+b*((1-a)*z[q[3]][d]+a*z[q[2]][d]));
        return point;
    };
    for(int j=0;j<=n;++j) for(int i=0;i<=n;++i) {
        const long double a=i/(long double)n,b=j/(long double)n;
        x.push_back(interpolate(x,a,b));v.push_back(interpolate(v,a,b));
    }
    for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
        const int a=start+j*(n+1)+i,b=a+1,c=b+n+1,d=c-1;
        if(flip) {
            f.push_back({a,b,d}); f.push_back({b,c,d});
        } else {
            f.push_back({a,b,c}); f.push_back({a,c,d});
        }
    }
}
int main(int argc,char** argv) try {
    const bool gaps=argc>1 && std::string(argv[1])=="--gaps";
    const int first=gaps?2:1;
    require(argc>first,"usage: audit_vtk [--gaps] *volume_*.vtk");
    if(!gaps)
        std::cout<<"step,t,pieces,area,max_coverage_error,flux,abs_flux,face_abs_flux,max_face_flux,max_linear_moment\n";
    else std::cout<<"case,step,t,n,flip,pieces,coverage_error,area,gap_projected,gap_flux,gap_abs_flux,outer_flux,outer_abs,inner_flux,inner_abs,center_flux,center_abs\n";
    std::cout<<std::setprecision(16);
    for(int k=first;k<argc;++k) {
        std::string a=argv[k],b=a;
        require(b.rfind("_volume_")!=std::string::npos,"expected a volume path");
        b.replace(b.rfind("_volume_"),8,"_leaflets_");
        Points x,v,g,u;Faces f;Tets t;
        auto [step,time]=read(a,g,t,u);
        if(read(b,x,f,v)!=std::make_pair(step,time)) throw std::runtime_error("frame mismatch");
        auto tag=a.substr(0,a.rfind("_volume_"));
        tag=tag.substr(tag.rfind('/')+1);
        require(tag.find_first_of(",\r\n\"")==std::string::npos,"invalid CSV tag");
        if(!gaps) {
            const auto q=audit_flux(g,t,u,x,f,v);
            double worst=0.;
            for(double z:q.face_flux) worst=std::max(worst,std::abs(z));
            std::cout<<step<<','<<time<<','<<q.pieces<<','<<q.area<<','<<q.max_coverage_error
                     <<','<<q.flux<<','<<q.abs_flux<<','<<q.face_abs_flux<<','<<worst
                     <<','<<q.max_linear_moment<<'\n';
            continue;
        }
        auto base=build(g,u,f,x,v);
        auto center=audit_flux(g,t,u,x,base.central,v);
        for (int n:{1,4,8}) for (bool flip:{false,true}) {
            Points xx=x,vv=v;
            Faces outer,inner;
            for (int i=0;i<3;++i) {
                // Leave the three wall-commissure triangles and the one tip
                // triangle on their original affine maps.
                outer.push_back(base.outer.at(3*i));
                auto p=base.outer.at(3*i+1),q=base.outer.at(3*i+2);
                refine(xx,vv,outer,{p[0],p[1],p[2],q[2]},n,flip);
                p=base.inner.at(2*i);q=base.inner.at(2*i+1);
                refine(xx,vv,inner,{p[0],p[1],p[2],q[2]},n,flip);
            }
            auto edge=audit_flux(g,t,u,xx,outer,vv);
            auto mid=audit_flux(g,t,u,xx,inner,vv);
            const auto error=std::max({edge.max_coverage_error,mid.max_coverage_error,center.max_coverage_error});
            const auto np=edge.pieces+mid.pieces+center.pieces;
            const auto area=edge.area+mid.area+center.area;
            const auto flux=edge.flux+mid.flux+center.flux;
            const auto af=edge.abs_flux+mid.abs_flux+center.abs_flux;
            using namespace clip_detail;
            Real projected=0;
            for(auto* side:{&outer,&inner,&base.central}) for(auto tri:*side) {
                const V start=extend(xx.at(tri[0]));
                Real jac=cross(sub(extend(xx.at(tri[1])),start),sub(extend(xx.at(tri[2])),start))[2];
                require(jac>0,"nonpositive projected subtriangle");
                projected+=jac/2;
            }
            require(std::abs(projected-base.projected)<1e-12,"incorrect projected area");
            std::cout<<tag<<','<<step<<','<<time<<','<<n<<','<<flip<<','<<np<<','<<error<<','<<area<<','<<projected<<','<<flux<<','<<af<<','<<edge.flux<<','<<edge.abs_flux<<','<<mid.flux<<','<<mid.abs_flux<<','<<center.flux<<','<<center.abs_flux<<'\n';
        }
    }
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
