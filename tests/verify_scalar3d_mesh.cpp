#include "eonsim/mesh.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

using namespace eonsim;
int main(int argc,char** argv) {
    try {
        if(argc!=3)throw std::runtime_error("usage: verify_scalar3d_mesh mesh.msh partition-directory");
        const auto global=read_gmsh3d(argv[1]);
        prepare_partitions(global,2,argv[2]);
        const std::array<MeshPartition,2> parts{{read_partition(argv[2],0,2),read_partition(argv[2],1,2)}};
        std::map<GlobalId,GlobalId> algebra;
        std::set<GlobalId> cells,faces,owned;
        for(const auto& mesh:parts) {
            if(!mesh.general3d||mesh.topological_dimension!=3||mesh.fingerprint!=parts[0].fingerprint)
                throw std::runtime_error("Mixed partition metadata mismatch");
            for(std::size_t i=0;i<mesh.nodes.size();++i) {
                const auto id=mesh.nodes[i].global_id;
                const auto found=algebra.emplace(id,mesh.algebra_ids[i]);
                if(!found.second&&found.first->second!=mesh.algebra_ids[i])throw std::runtime_error("Ghost algebra ID mismatch");
                if(i<mesh.owned_nodes&&!owned.insert(id).second)throw std::runtime_error("Duplicated owner");
            }
            for(const auto& cell:mesh.cells3)if(!cells.insert(cell.global_id).second)throw std::runtime_error("Duplicated cell producer");
            for(const auto& face:mesh.faces3)if(!faces.insert(face.global_id).second)throw std::runtime_error("Duplicated face producer");
        }
        if(owned.size()!=global.nodes.size()||cells.size()!=global.cells3.size()||faces.size()!=global.faces3.size())
            throw std::runtime_error("Incomplete 3D partition coverage");
        std::map<GlobalId,std::set<GlobalId>> rows;
        for(const auto& cell:global.cells3)for(int a=0;a<cell.vertices;++a)for(int b=0;b<cell.vertices;++b)
            rows[global.nodes[cell.nodes[a]].global_id].insert(algebra.at(global.nodes[cell.nodes[b]].global_id));
        double volume=0;
        for(const auto& mesh:parts) {
            for(std::size_t i=0;i<mesh.owned_nodes;++i) {
                const std::set<GlobalId> columns(mesh.row_columns.begin()+mesh.row_offsets[i],mesh.row_columns.begin()+mesh.row_offsets[i+1]);
                if(columns!=rows.at(mesh.nodes[i].global_id))throw std::runtime_error("Owned row omitted remote-cell support");
            }
            for(const auto& cell:mesh.cells3) {
                std::array<Point,8> x{};for(int a=0;a<cell.vertices;++a)x[a]=mesh.nodes[cell.nodes[a]].position;
                for(const auto& point:make_scalar3d_quadrature(x,cell.vertices).points)volume+=point.weight;
            }
        }
        if(std::abs(volume-2)>1e-11)throw std::runtime_error("Partition volume differs from analytic box");
        std::cout<<"scalar3d mesh and partition checks passed cells="<<cells.size()<<" volume="<<volume<<'\n';
    } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
