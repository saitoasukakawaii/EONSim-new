#include "eonsim/vem_problem.hpp"
#include "vtu_arrays.hpp"
#include <fstream>
#include <iomanip>
#include <locale>

namespace eonsim {

void write_vem_vtu(const std::filesystem::path& path,const VemProblem& p,const VemResult& result) {
    const auto& mesh=p.mesh;
    const auto n=mesh.points.size(),ne=mesh.cells.size(),d=p.field.components();
    if(result.values.size()!=n*d||result.cell_field.size()!=ne||
       result.temperature.size()!=(p.thermal?n:0))
        throw std::runtime_error("VEM output field size mismatch");
    std::uint64_t count=0;
    for(const auto& cell:mesh.cells)count+=cell.size();
    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.open(path);
    out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
       <<"<UnstructuredGrid><Piece NumberOfPoints=\""<<n<<"\" NumberOfCells=\""<<ne<<"\">\n";
    output_detail::ArrayWriter w(out,false);
    w.markup("<PointData>\n");
    const int width=d==1?1:3;
    w.array<double>("Float64",d==1?"u":"displacement",width,n*width,[&](auto emit) {
        for(std::size_t i=0;i<n;++i) {
            for(std::size_t k=0;k<d;++k)emit(result.values[i*d+k]);
            if(d==2)emit(0.);
        }
    });
    if(p.thermal)w.array<double>("Float64","temperature",1,n,[&](auto emit) {
        for(double t:result.temperature)emit(t);
    });
    w.markup("</PointData>\n<CellData>\n");
    w.array<double>("Float64",d==1?"gradient":"stress",3,ne*3,[&](auto emit) {
        for(const auto& entry:result.cell_field)for(double x:entry)emit(x);
    });
    w.markup("</CellData>\n<Points>\n");
    w.array<double>("Float64","",3,n*3,[&](auto emit) {
        for(const auto& point:mesh.points) { emit(point[0]); emit(point[1]); emit(0.); }
    });
    w.markup("</Points>\n<Cells>\n");
    w.array<std::int64_t>("Int64","connectivity",1,count,[&](auto emit) {
        for(const auto& cell:mesh.cells)for(auto id:cell)emit(id);
    });
    w.array<std::int64_t>("Int64","offsets",1,ne,[&](auto emit) {
        std::int64_t offset=0;
        for(const auto& cell:mesh.cells) { offset+=cell.size(); emit(offset); }
    });
    w.array<unsigned char>("UInt8","types",1,ne,[&](auto emit) {
        for(std::size_t e=0;e<ne;++e)emit(7); // VTK_POLYGON
    });
    w.markup("</Cells>\n</Piece></UnstructuredGrid></VTKFile>\n");
    out.close();
}
} // namespace eonsim
