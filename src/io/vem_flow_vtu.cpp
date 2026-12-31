#include "eonsim/vem_flow_vtu.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>

namespace eonsim::vem_flow {
namespace {
void validate(VemPoint v) {
    if(!std::isfinite(v[0])||!std::isfinite(v[1]))
        throw std::runtime_error("Non-finite VEM flow output vector");
}
} // namespace

void write_vtu(const std::filesystem::path& path,const Problem& problem,const Result& r) {
    const auto& mesh=problem.mesh;
    const auto nc=mesh.cells.size(),np=mesh.points.size();
    if(path.extension()!=".vtu"||r.velocity.size()!=np||r.pressure.size()!=nc||r.divergence.size()!=nc)
        throw std::runtime_error("Expected .vtu path and compatible VEM flow fields");
    const auto geometry=prepare_vem_mesh(mesh);
    for(const auto& v:r.velocity) validate(v);
    std::map<VemEdge,std::size_t> ids;
    std::vector<VemPoint> gradients;
    // Match the element diameter used to scale the two linear pressure modes.
    for(std::size_t k=0;k<nc;++k) {
        const auto& cell=mesh.cells[k];
        double h=0;
        for(std::size_t j=0;j<cell.size();++j) {
            const auto i=cell[j];
            const VemEdge edge=std::minmax(i,cell[(j+1)%cell.size()]);
            ids.emplace(edge,0);
            for(auto other:cell) {
                const auto& a=mesh.points[i];
                const auto& b=mesh.points[other];
                h=std::max(h,std::hypot(a[0]-b[0],a[1]-b[1]));
            }
        }
        if(!(h>0)||!std::isfinite(h)||!std::isfinite(r.pressure[k][0])||
           !std::isfinite(r.divergence[k])||r.divergence[k]<0)
            throw std::runtime_error("Invalid VEM flow cell data");
        gradients.push_back({r.pressure[k][1]/h,r.pressure[k][2]/h});
        validate(gradients.back());
    }
    if(r.midpoints.size()!=ids.size()) throw std::runtime_error("VEM flow midpoint count mismatch");
    std::size_t count=np;
    for(auto& [edge,id]:ids) {
        validate(r.midpoints.at(edge));
        id=count++;
    }

    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.open(path);
    out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
       <<"<UnstructuredGrid><Piece NumberOfPoints=\""<<count<<"\" NumberOfCells=\""<<nc<<"\">\n";
    auto array=[&](const char* type,const char* name,int width) {
        out<<"<DataArray type=\""<<type<<"\" Name=\""<<name<<"\" NumberOfComponents=\""<<width<<"\" format=\"ascii\">\n";
    };
    auto vector=[&](VemPoint x) { out<<x[0]<<' '<<x[1]<<" 0\n"; };
    out<<"<PointData Vectors=\"velocity\">\n";
    array("Float64","velocity",3);
    for(auto v:r.velocity) vector(v);
    for(const auto& entry:r.midpoints) vector(entry.second);
    out<<"</DataArray>\n</PointData>\n<CellData Scalars=\"pressure\">\n";
    array("Float64","pressure",1);
    for(const auto& p:r.pressure) out<<p[0]<<'\n';
    out<<"</DataArray>\n";
    array("Float64","pressure_gradient",3);
    for(auto g:gradients) vector(g);
    out<<"</DataArray>\n";
    array("Float64","divergence_l2",1);
    for(double d:r.divergence) out<<d<<'\n';
    out<<"</DataArray>\n</CellData>\n<Points>\n";
    array("Float64","Points",3);
    for(auto x:mesh.points) vector(x);
    for(const auto& entry:ids) {
        const auto& a=mesh.points[entry.first.first];
        const auto& b=mesh.points[entry.first.second];
        vector({a[0]+(b[0]-a[0])/2,a[1]+(b[1]-a[1])/2});
    }
    out<<"</DataArray>\n</Points>\n<Cells>\n";
    array("Int64","connectivity",1);
    for(std::size_t k=0;k<nc;++k) {
        const auto& cell=mesh.cells[k];
        const auto n=cell.size();
        const bool ccw=geometry.projections[k].counterclockwise;
        for(std::size_t j=0;j<n;++j) {
            const auto a=cell[ccw?j:n-1-j], b=cell[ccw?(j+1)%n:(2*n-2-j)%n];
            out<<a<<' '<<ids.at(std::minmax(a,b))<<' ';
        }
        out<<'\n';
    }
    out<<"</DataArray>\n";
    array("Int64","offsets",1);
    std::size_t offset=0;
    for(const auto& cell:mesh.cells) { offset+=2*cell.size(); out<<offset<<'\n'; }
    out<<"</DataArray>\n";
    array("UInt8","types",1);
    for(std::size_t i=0;i<nc;++i) out<<"7\n"; // VTK_POLYGON
    out<<"</DataArray>\n</Cells>\n</Piece></UnstructuredGrid></VTKFile>\n";
    out.close();
}
} // namespace eonsim::vem_flow
