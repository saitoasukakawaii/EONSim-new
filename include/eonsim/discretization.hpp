#pragma once
/** @file
 * @brief 编译期几何拓扑、节点优先场布局与行优先张量索引；不依赖 MPI/PETSc。
 */
#include <array>
#include <stdexcept>
#include <type_traits>
namespace eonsim {
/// 维数及二/四阶张量尺寸。模板只表达存储语义，不自动提供任意维数的物理模型。
template<int Dimension> struct CartesianSpace {
    static_assert(Dimension>0,"Space dimension must be positive");
    static constexpr int dimension=Dimension;
    static constexpr int tensor_size=dimension*dimension;
    static constexpr int tangent_size=tensor_size*tensor_size;
    template<class T> using Vector=std::array<T,dimension>;
    template<class T> using Tensor=std::array<T,tensor_size>;
    static constexpr int index(int row,int column) { return row*dimension+column; }
    static constexpr int derivative(int i,int j,int k,int l) { return index(i,j)*tensor_size+index(k,l); }
};
/// P1 单纯形拓扑及解析积分矩；平均值与质量权重均相对于物理体积/面积归一化。
template<int Dimension> struct Simplex {
    static constexpr bool affine=true;
    using Space=CartesianSpace<Dimension>;
    static constexpr int dimension=Dimension, nodes=dimension+1, face_nodes=dimension, faces=nodes;
    static constexpr int jacobian_scale=[] { int n=1; for(int i=2;i<=dimension;++i) n*=i; return n; }();
    static constexpr double mean_weight=1.0/nodes;
    static constexpr double mass_weight(int a,int b) { return double(a==b?2:1)/(nodes*(nodes+1)); }
    template<class T> using Nodal=std::array<T,nodes>;
};
/// node-major DoF，矩阵 row-major；索引保留调用者的整数宽度。
template<class Element,int Components> struct NodalLayout {
    static_assert(Components>0,"Field needs at least one component");
    using Topology=Element;
    static constexpr int dimension=Element::dimension, nodes=Element::nodes, components=Components;
    static constexpr int dofs=nodes*components, matrix_size=dofs*dofs;
    template<class T> using State=std::array<T,dofs>;
    template<class T> using Matrix=std::array<T,matrix_size>;
    template<class Index> static constexpr auto dof(Index node,int component=0) { return node*components+component; }
    template<class Index> static constexpr auto matrix(Index row,int column) { return row*dofs+column; }
    static constexpr int node(int dof_index) { return dof_index/components; }
    static constexpr int component(int dof_index) { return dof_index%components; }
};
template<class Element> struct FluidLayout : NodalLayout<Element,Element::dimension+1> {
    static constexpr int pressure=Element::dimension;
};
/// Physical slots of one FSI node. Interface projection and field numbering
/// depend on these offsets, independently of the adjoining cells' topology.
template<int Dimension,bool Elastic> struct CoupledComponents {
    static constexpr int dimension=Dimension;
    static constexpr int pressure=dimension;
    static constexpr int mesh_offset=pressure+1;
    static constexpr int structure_offset=mesh_offset+dimension;
    static constexpr int components=structure_offset+(Elastic?dimension:0);
    static constexpr bool elastic=Elastic;
    template<class Index> static constexpr auto dof(Index node,int component=0) {
        return node*components+component;
    }
    static constexpr bool is_mesh(int c) { return c>=mesh_offset && c<structure_offset; }
};
template<class Element,bool Elastic> struct CoupledLayout
    : NodalLayout<Element,CoupledComponents<Element::dimension,Elastic>::components> {
    using Fields=CoupledComponents<Element::dimension,Elastic>;
    static constexpr int pressure=Fields::pressure;
    static constexpr int mesh_offset=Fields::mesh_offset;
    static constexpr int structure_offset=Fields::structure_offset;
    static constexpr bool elastic=Elastic;
    static constexpr bool is_mesh(int c) { return Fields::is_mesh(c); }
};
using Space3=CartesianSpace<3>;
using AleComponents=CoupledComponents<Space3::dimension,false>;
using ElasticComponents=CoupledComponents<Space3::dimension,true>;
using Tet4Topology=Simplex<Space3::dimension>;
using Tri3Topology=Simplex<Space3::dimension-1>;
template<int Nodes> struct MappedCell3D {
    static constexpr bool affine=false;
    static constexpr int dimension=3,nodes=Nodes;
    template<class T> using Nodal=std::array<T,nodes>;
};
using Pyramid5Topology=MappedCell3D<5>;
using Prism6Topology=MappedCell3D<6>;
using Hex8Topology=MappedCell3D<8>;
struct Quad4Topology {
    static constexpr bool affine=false;
    static constexpr int dimension=2,nodes=4;
    template<class T> using Nodal=std::array<T,nodes>;
};
// Geometry and field interpolation have independent cardinalities. A P2
// triangle has three geometry vertices but six scalar basis functions.
template<class Cell,int Degree=1,int Dimension=Cell::dimension>
struct FiniteElement {
    static_assert(Dimension==Cell::dimension,"Cell dimension does not match the physical space");
    static_assert(std::is_same_v<Cell,Tri3Topology>||std::is_same_v<Cell,Quad4Topology>||
                  std::is_same_v<Cell,Tet4Topology>||std::is_same_v<Cell,Pyramid5Topology>||
                  std::is_same_v<Cell,Prism6Topology>||std::is_same_v<Cell,Hex8Topology>,
                  "Unsupported finite element geometry");
    static_assert(Degree==1||(Degree==2&&std::is_same_v<Cell,Tri3Topology>),"Unsupported interpolation");
    using Geometry=Cell;
    using Space=CartesianSpace<Dimension>;
    static constexpr int dimension=Dimension,degree=Degree,vertices=Cell::nodes;
    static constexpr int nodes=Degree==2?6:vertices;
    struct QuadraticTriangle {
        static constexpr int dimension=2,nodes=6;
        template<class T> using Nodal=std::array<T,nodes>;
    };
    using Basis=std::conditional_t<Degree==1,Cell,QuadraticTriangle>;
    template<int Components> using Field=NodalLayout<Basis,Components>;
    using Scalar=Field<1>;
    using Vector=Field<dimension>;
    using Flow=FluidLayout<Basis>;
    template<bool Elastic> using Coupled=CoupledLayout<Basis,Elastic>;
};
template<int D,class Work>
decltype(auto) visit_element(int vertices,int degree,Work&& work) {
    static_assert(D==2||D==3);
    if constexpr(D==2) {
        if(vertices==3&&degree==1) return work(FiniteElement<Tri3Topology>{});
        if(vertices==3&&degree==2) return work(FiniteElement<Tri3Topology,2>{});
        if(vertices==4&&degree==1) return work(FiniteElement<Quad4Topology>{});
    } else if(degree==1) {
        switch(vertices) {
        case 4:return work(FiniteElement<Tet4Topology>{});
        case 5:return work(FiniteElement<Pyramid5Topology>{});
        case 6:return work(FiniteElement<Prism6Topology>{});
        case 8:return work(FiniteElement<Hex8Topology>{});
        }
    }
    throw std::runtime_error("Unsupported scalar element: incompatible dimension, geometry or degree");
}
using Tet4Scalar=FiniteElement<Tet4Topology>::Scalar;
using Tet4Vector=FiniteElement<Tet4Topology>::Vector;
using Tet4Flow=FiniteElement<Tet4Topology>::Flow;
using Tet4Ale=FiniteElement<Tet4Topology>::Coupled<false>;
using Tet4Elastic=FiniteElement<Tet4Topology>::Coupled<true>;
}
