#pragma once
/** @file Oriented three-dimensional traces. Geometry and quadrature are independent
 * of the selected physics. Each visitor receives only active nodes in cyclic order. */
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/quadrature.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim {
struct SurfacePoint3D {
    double weight=0;
    Point position{},normal{};
    std::array<double,4> value{};
};

inline std::array<SurfacePoint3D,16> quad_surface_quadrature(const MeshPartition& mesh,const BoundaryFace3D& face)
{
    if(face.vertices!=4) throw std::runtime_error("Expected a Quad4 face");
    std::array<Point,4> x;
    for(int a=0;a<4;++a) x[a]=mesh.nodes.at(face.nodes[a]).position;
    using Line=GaussLegendre<4>;
    std::array<SurfacePoint3D,16> rule{};
    for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
        const double r=Line::points[i],s=Line::points[j];
        auto& q=rule[4*i+j];
        q.value={(1-r)*(1-s),r*(1-s),r*s,(1-r)*s};
        Point dr{},ds{};
        // Edge differences keep derivatives independent of a large coordinate offset.
        q.position=x[0];
        for(int c=0;c<3;++c) {
            dr[c]=(1-s)*(x[1][c]-x[0][c])+s*(x[2][c]-x[3][c]);
            ds[c]=(1-r)*(x[3][c]-x[0][c])+r*(x[2][c]-x[1][c]);
            for(int a=1;a<4;++a) q.position[c]+=q.value[a]*(x[a][c]-x[0][c]);
            if(!std::isfinite(q.position[c])) throw std::runtime_error("Nonfinite Quad4 position");
        }
        const Point area{dr[1]*ds[2]-dr[2]*ds[1],dr[2]*ds[0]-dr[0]*ds[2],dr[0]*ds[1]-dr[1]*ds[0]};
        const double measure=std::hypot(area[0],area[1],area[2]);
        q.weight=Line::weights[i]*Line::weights[j]*measure;
        if(!(q.weight>0)||!std::isfinite(q.weight)) throw std::runtime_error("Invalid Quad4 surface measure");
        for(int c=0;c<3;++c) q.normal[c]=area[c]/measure;
    }
    return rule;
}

inline auto triangle_surface_quadrature(const MeshPartition& mesh,const BoundaryTriangle& face,
                                        const TriangleGeometry& g) {
    std::array<SurfacePoint3D,BoundaryQuadrature::size> rule{};
    for(int i=0;i<BoundaryQuadrature::size;++i) {
        const auto& q=BoundaryQuadrature::points[i];
        rule[i].weight=g.area*q.weight;
        rule[i].normal=g.normal;
        for(int a=0;a<3;++a) {
            rule[i].value[a]=q.shape[a];
            for(int c=0;c<3;++c)rule[i].position[c]+=q.shape[a]*mesh.nodes[face.nodes[a]].position[c];
        }
    }
    return rule;
}

/// Legacy triangles need owner-cell orientation. General3d faces are already
/// oriented by volume incidence during import and retain that order in partitions.
template<class Work> void visit_mechanics_faces(const MeshPartition& mesh,Work&& work) {
    if(!mesh.general3d) {
        const auto facets=build_boundary_facets(mesh);
        for(std::size_t i=0;i<mesh.boundary.size();++i) {
            const auto& face=mesh.boundary[i];
            work(face,triangle_surface_quadrature(mesh,face,boundary_geometry(mesh,i,facets[i])));
        }
        return;
    }
    for(const auto& face:mesh.faces3) {
        if(face.vertices==4) {
            work(face,quad_surface_quadrature(mesh,face));
        } else if(face.vertices==3) {
            const auto& n=face.nodes;
            BoundaryTriangle tri{face.global_id,{n[0],n[1],n[2]},face.physical_tag};
            const auto& origin=mesh.nodes.at(n[0]).position;
            Point a{},b{};
            for(int c=0;c<3;++c) {
                a[c]=mesh.nodes.at(n[1]).position[c]-origin[c];
                b[c]=mesh.nodes.at(n[2]).position[c]-origin[c];
            }
            Point normal{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
            const double measure=std::hypot(normal[0],normal[1],normal[2]);
            if(!(measure>0)||!std::isfinite(measure))throw std::runtime_error("Invalid Tri3 surface measure");
            for(double& v:normal)v/=measure;
            work(tri,triangle_surface_quadrature(mesh,tri,{.5*measure,normal}));
        } else throw std::runtime_error("Expected a Tri3 or Quad4 volume trace");
    }
}
} // namespace eonsim
