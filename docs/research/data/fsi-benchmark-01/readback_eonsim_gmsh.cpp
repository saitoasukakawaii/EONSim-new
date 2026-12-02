// Read the converted mesh through the EONSim importer and report what it saw.
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/mesh_import.hpp"
#include "eonsim/tet4.hpp"

#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

int main(int argc, char** argv)
{
    using namespace eonsim;
    try {
        if (argc != 2) throw std::runtime_error("Usage: readback_eonsim_gmsh MESH.msh");
        const auto input = read_gmsh(argv[1]);
        if (input.topological_dimension != 3 || input.coordinate_dimension != 3)
            throw std::runtime_error("Expected a 3D Tet4 mesh");

        MeshPartition mesh;
        mesh.nodes = input.nodes;
        for (const auto& element : input.elements) {
            if (element.physical_tags.size() != 1 || element.physical_tags[0] != element.entity_tag)
                throw std::runtime_error("Expected one physical tag and matching entity tag");
            const auto& n = element.nodes;
            const auto tag = element.physical_tags[0];
            if (element.type == CellType::tet4) {
                (void)tet4_geometry({mesh.nodes[n[0]].position, mesh.nodes[n[1]].position,
                                     mesh.nodes[n[2]].position, mesh.nodes[n[3]].position});
                mesh.cells.push_back({element.source_id, {n[0], n[1], n[2], n[3]}, tag});
            } else if (element.type == CellType::tri3) {
                mesh.boundary.push_back({element.source_id, {n[0], n[1], n[2]}, tag});
            } else {
                throw std::runtime_error("Expected only Tet4 and Tri3 elements");
            }
        }
        const auto facets = build_boundary_facets(mesh);
        std::cout << input.physical_names.size() << ' ' << mesh.nodes.size() << ' '
                  << mesh.cells.size() << ' ' << mesh.boundary.size() << '\n';
        for (const auto& [key, name] : input.physical_names)
            std::cout << key.first << ' ' << key.second << ' ' << name << '\n';
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (const auto& node : mesh.nodes) {
            std::cout << node.global_id;
            for (const auto x : node.position) std::cout << ' ' << x;
            std::cout << '\n';
        }
        for (const auto& cell : mesh.cells) {
            std::cout << cell.global_id << ' ' << cell.physical_tag;
            for (const auto n : cell.nodes) std::cout << ' ' << mesh.nodes[n].global_id;
            std::cout << '\n';
        }
        for (std::size_t i = 0; i < mesh.boundary.size(); ++i) {
            const auto& triangle = mesh.boundary[i];
            const auto& facet = facets[i];
            (void)boundary_geometry(mesh, i, facet);
            std::cout << triangle.global_id << ' ' << triangle.physical_tag << ' ' << mesh.cells[facet.cell].global_id;
            for (const auto n : triangle.nodes) std::cout << ' ' << mesh.nodes[n].global_id;
            std::cout << '\n';
        }
        if (!std::cout) throw std::runtime_error("Failed to write readback records");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
