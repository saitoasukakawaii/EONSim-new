#include "eonsim/valve/output.hpp"

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <system_error>

namespace eonsim::valve {
namespace {

bool finite_points(const Points& X) {
    for (const auto& x:X) for (const double a:x)
        if (!std::isfinite(a)) return false;
    return true;
}

template<class Cells>
void check_indices(const Cells& cells,std::size_t count) {
    for (const auto& c:cells) for (const int i:c)
        if (i<0 || static_cast<std::size_t>(i)>=count)
            throw std::invalid_argument("Valve VTK: cell references an unavailable point");
}

void triples(std::ostream& out,const Points& values) {
    for (const auto& v:values) out<<v[0]<<' '<<v[1]<<' '<<v[2]<<'\n';
}

void header(std::ostream& out,int step,double time,const Points& x) {
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"# vtk DataFile Version 3.0\nEONSim valve\nASCII\nDATASET UNSTRUCTURED_GRID\n"
       <<"FIELD FieldData 2\nTIME 1 1 double\n"<<time<<"\nCYCLE 1 1 int\n"<<step
       <<"\nPOINTS "<<x.size()<<" double\n";
    triples(out,x);
}

void write_new(const std::string& name,const std::string& contents) {
    // Exclusive create avoids both an existence-check race and truncating
    // a previous frame if the user restarts with the same series prefix.
    auto* file=std::fopen(name.c_str(),"wbx");
    if (!file) throw std::system_error(errno,std::generic_category(),"Create "+name);
    const bool written=std::fwrite(contents.data(),1,contents.size(),file)==contents.size();
    if (std::fclose(file)!=0 || !written) {
        std::remove(name.c_str());
        throw std::runtime_error("Valve VTK: failed writing "+name);
    }
}

} // namespace

void write_frame(const std::string& prefix,int step,double time,
                 const Points& grid,const Tets& fluid,const Tets& wall,
                 const Points& velocity,const std::vector<double>& pressure,
                 const Points& displacement,const Points& x,const Faces& faces,
                 const Points& v,const std::vector<int>& leaflet) {
    if (prefix.empty() || prefix.find('\0')!=std::string::npos || step<0 || !std::isfinite(time))
        throw std::invalid_argument("Valve VTK: invalid output prefix, step or time");
    const auto n=grid.size(), ne=fluid.size()+wall.size();
    constexpr auto limit=static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (n>limit || x.size()>limit || ne>limit/5 || faces.size()>limit/4
        || velocity.size()!=n || displacement.size()!=n || pressure.size()>n
        || v.size()!=x.size() || leaflet.size()!=faces.size())
        throw std::invalid_argument("Valve VTK: invalid field size or legacy format capacity exceeded");
    check_indices(fluid,pressure.size());
    check_indices(wall,n);
    check_indices(faces,x.size());
    if (!finite_points(grid) || !finite_points(velocity) || !finite_points(displacement)
        || !finite_points(x) || !finite_points(v))
        throw std::invalid_argument("Valve VTK: nonfinite positions or vector fields");
    for (const double p:pressure) if (!std::isfinite(p))
        throw std::invalid_argument("Valve VTK: nonfinite pressure");

    std::ostringstream volume,surface,suffix;
    header(volume,step,time,grid);
    volume<<"CELLS "<<ne<<' '<<5*ne<<'\n';
    for (const auto* part:{&fluid,&wall}) for (const Tet& t:*part)
        volume<<"4 "<<t[0]<<' '<<t[1]<<' '<<t[2]<<' '<<t[3]<<'\n';
    volume<<"CELL_TYPES "<<ne<<'\n';
    for (std::size_t i=0;i<ne;++i) volume<<"10\n";
    volume<<"CELL_DATA "<<ne<<"\nSCALARS domain int 1\nLOOKUP_TABLE default\n";
    for (std::size_t i=0;i<ne;++i) volume<<(i<fluid.size()?1:2)<<'\n';
    volume<<"POINT_DATA "<<n<<"\nVECTORS velocity double\n";
    triples(volume,velocity);
    volume<<"VECTORS displacement double\n";
    triples(volume,displacement);
    volume<<"SCALARS pressure double 1\nLOOKUP_TABLE default\n";
    for (std::size_t i=0;i<n;++i) volume<<(i<pressure.size()?pressure[i]:0.)<<'\n';
    volume<<"SCALARS pressure_valid int 1\nLOOKUP_TABLE default\n";
    for (std::size_t i=0;i<n;++i) volume<<(i<pressure.size()?1:0)<<'\n';

    header(surface,step,time,x);
    surface<<"CELLS "<<faces.size()<<' '<<4*faces.size()<<'\n';
    for (const Tri& f:faces) surface<<"3 "<<f[0]<<' '<<f[1]<<' '<<f[2]<<'\n';
    surface<<"CELL_TYPES "<<faces.size()<<'\n';
    for (std::size_t i=0;i<faces.size();++i) surface<<"5\n";
    surface<<"CELL_DATA "<<faces.size()<<"\nSCALARS leaflet int 1\nLOOKUP_TABLE default\n";
    for (const int id:leaflet) surface<<id<<'\n';
    surface<<"POINT_DATA "<<x.size()<<"\nVECTORS velocity double\n";
    triples(surface,v);

    suffix.imbue(std::locale::classic());
    suffix<<std::setfill('0')<<std::setw(6)<<step<<".vtk";
    const auto file=prefix+"_volume_"+suffix.str();
    write_new(file,volume.str());
    try {
        write_new(prefix+"_leaflets_"+suffix.str(),surface.str());
    } catch (...) {
        std::remove(file.c_str());
        throw;
    }
}

} // namespace eonsim::valve
