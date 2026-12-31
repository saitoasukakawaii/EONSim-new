#pragma once
/** @file 固定网格强制对流传热的局部温度方程。 */
#include "eonsim/volume_fe.hpp"

namespace eonsim {
template<class T> struct FlowHeatElement {
    std::array<double,T::nodes*T::nodes> matrix{}; ///< 行主序，测试节点在前。
    std::array<double,T::nodes> load{};
    // Integrated shape and transport coefficients for the stage power balance.
    std::array<double,T::nodes> capacity_weight{},advection_weight{};
};

/** 返回体积分 A、b，局部残量为 A T - b。冻结本步速度 (m/s)，
 * capacity = rho cp (J/(m³ K))，conductivity = k (W/(m K))，source 为体积产热 (W/m³)。
 * dt > 0 时导数为 (T - previous) / dt，previous 和 dt 为时间格式给定的
 * 参考场与有效步长。dt = 0 时忽略历史。
 * 输入几何须已验证。无通信、不写历史，边界项由调用方另加。
 */
template<class T>
FlowHeatElement<T> flow_heat_element(const VolumeGeometry<T>& geometry,
    const std::array<Point,T::nodes>& velocity,const std::array<double,T::nodes>& previous,
    double capacity,double conductivity,double source,double dt,bool supg,bool lump_capacity=false)
{
    if(!(capacity>0) || !(conductivity>0) || !(dt>=0) || !std::isfinite(capacity) ||
       !std::isfinite(conductivity) || !std::isfinite(source) || !std::isfinite(dt))
        throw std::runtime_error("Invalid flow heat element parameters");
    const double rate=dt>0 ? 1/dt : 0;
    FlowHeatElement<T> element;
    for_each_volume_point<T>(geometry,[&](const auto& q) {
        Point u{};
        double old=0;
        for(int a=0;a<T::nodes;++a) {
            for(int c=0;c<3;++c)u[c]+=q.value[a]*velocity[a][c];
            if(dt>0)old+=q.value[a]*previous[a];
        }
        std::array<double,T::nodes> adv{},laplacian{};
        for(int a=0;a<T::nodes;++a)adv[a]=volume_dot(u,q.gradient[a]);
        double tau=0;
        if(supg) {
            const double inverse_time=volume_inverse_time<T>(geometry,u,1.,conductivity/capacity,true);
            tau=1/std::hypot(2*rate,inverse_time);
            if constexpr(!T::affine) {
                // 三维中 div(2 eps(N e_j)) 的列矩阵为 I ΔN + Hess(N)，
                // 迹为 4 ΔN。沿用流体的非仿射映射曲率修正。
                const auto op=viscous_operators<T>(geometry,q);
                for(int a=0;a<T::nodes;++a)
                    laplacian[a]=.25*(op[a][0][0]+op[a][1][1]+op[a][2][2]);
            }
        }
        for(int i=0;i<T::nodes;++i) {
            element.capacity_weight[i]+=q.weight*capacity*q.value[i];
            element.advection_weight[i]+=q.weight*capacity*adv[i];
            const double streamline=tau*adv[i];
            const double test=q.value[i]+streamline;
            // Row-sum only the Galerkin time term on BOTH sides. Retain
            // the interpolated strong time derivative in the SUPG residual.
            const bool lump=lump_capacity&&dt>0;
            const double time_test=lump?streamline:test;
            if(lump) {
                const double diagonal=q.weight*q.value[i]*capacity*rate;
                element.matrix[i*T::nodes+i]+=diagonal;
                element.load[i]+=diagonal*previous[i];
            }
            element.load[i]+=q.weight*(test*source+time_test*capacity*rate*old);
            for(int j=0;j<T::nodes;++j) {
                const double transport=capacity*(time_test*rate*q.value[j]+test*adv[j]);
                const double diffusion=volume_dot(q.gradient[i],q.gradient[j])-streamline*laplacian[j];
                element.matrix[i*T::nodes+j]+=q.weight*(transport+conductivity*diffusion);
            }
        }
    });
    for(double v:element.matrix)if(!std::isfinite(v))throw std::runtime_error("Nonfinite flow heat matrix");
    for(double v:element.load)if(!std::isfinite(v))throw std::runtime_error("Nonfinite flow heat load");
    return element;
}
} // namespace eonsim
