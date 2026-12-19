#pragma once
/** @file Tensor Qp quadrature and sum-factorized diffusion on Q1 Hex geometry. */
#include "eonsim/mesh.hpp"

namespace eonsim {
struct HexBasis {
    int degree=2,nodes=3;
    /// Four-point Gauss rule on [0,1], row-major q x local one-dimensional node.
    std::array<double,16> value{},derivative{};
};
struct HexMapping {
    Point position{};
    std::array<std::array<double,3>,3> jacobian{},inverse_transpose{};
    double determinant=0;
};
struct HexQData {
    std::array<Point,64> position{};
    std::array<double,64> weight{};
    /// Weighted symmetric reference metric (xx,yy,zz,xy,xz,yz).
    std::array<std::array<double,6>,64> metric{};
};
struct HexTraceData {
    int face=0;
    std::array<Point,16> position{},normal{};
    std::array<double,16> weight{},robin_weight{};
};
const std::array<double,4>& hex_gauss_points();
const std::array<double,4>& hex_gauss_weights();
HexBasis make_hex_basis(int degree);
HexMapping hex_mapping(const std::array<Point,8>& geometry,const Point& reference);
HexQData make_hex_qdata(const std::array<Point,8>& geometry,double diffusivity);
HexTraceData make_hex_trace_data(const std::array<Point,8>& geometry,int face,double robin);
namespace hex_detail {
/// For a uniform operator batch with exactly N nodes per axis. The caller
/// validates the basis and connectivity once before entering the batch.
template<int N> struct Tensor {
    static_assert(N>=2 && N<=4,"Expected Q1, Q2 or Q3");
    static void apply(const HexBasis&,const HexQData&,const std::array<double,64>&,std::array<double,64>&);
    static void trace_apply(const HexBasis&,const HexTraceData&,const std::array<double,16>&,std::array<double,16>&);
};
} // namespace hex_detail
/// Only tensor contractions and pointwise metric products; no dense local matrix.
void hex_apply(const HexBasis&,const HexQData&,const std::array<double,64>& input,std::array<double,64>& output);
void hex_values(const HexBasis&,const std::array<double,64>& input,std::array<double,64>& output);
void hex_reference_gradients(const HexBasis&,const std::array<double,64>& input,std::array<std::array<double,64>,3>& output);
std::vector<double> hex_matrix(const HexBasis&,const HexQData&);
std::array<double,64> hex_diagonal(const HexBasis&,const HexQData&);
std::array<double,64> hex_load(const HexBasis&,const HexQData&,const std::array<double,64>& source);
/// Face arrays follow hex_face_dofs: first variable coordinate fastest.
void hex_trace_apply(const HexBasis&,const HexTraceData&,const std::array<double,16>& input,std::array<double,16>& output);
std::vector<double> hex_trace_matrix(const HexBasis&,const HexTraceData&);
std::array<double,16> hex_trace_diagonal(const HexBasis&,const HexTraceData&);
std::array<double,16> hex_trace_load(const HexBasis&,const HexTraceData&,const std::array<double,16>& source);
} // namespace eonsim
