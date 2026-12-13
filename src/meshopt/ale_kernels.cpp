#include "eonsim/meshopt_ale_kernels.hpp"
#include "eonsim/time_step.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim::meshopt {
namespace {
using State=Tet4Vector::State<double>;
SolidParameters parameters(const AleMaterial& m) {
    if(!(m.young>0)||!std::isfinite(m.young)||!(m.poisson>=0&&m.poisson<.49)||
       !(m.min_relative_volume>0&&m.min_relative_volume<=1))
        throw std::invalid_argument("Invalid artificial ALE material");
    SolidParameters p;p.young=m.young;p.poisson=m.poisson;p.law=SolidLaw::nhk_m94;
    return p;
}
State relative(const State& x) {
    State d{};
    for(double v:x)if(!std::isfinite(v))throw StepRejected("Nonfinite ALE increment");
    for(int a=1;a<4;++a)for(int c=0;c<3;++c)d[3*a+c]=x[3*a+c]-x[c];
    return d;
}
void check_mapping(const Tet4Geometry& g,const State& x,double floor) {
    Space3::Tensor<double> f{{1,0,0,0,1,0,0,0,1}};
    for(int a=1;a<4;++a)for(int i=0;i<3;++i)for(int j=0;j<3;++j)
        f[3*i+j]+=x[3*a+i]*g.gradients[a][j];
    const auto j=f[0]*(f[4]*f[8]-f[5]*f[7])-f[1]*(f[3]*f[8]-f[5]*f[6])+f[2]*(f[3]*f[7]-f[4]*f[6]);
    if(!std::isfinite(j)||j<floor)throw StepRejected("ALE relative Jacobian floor");
}
}
SolidElement ale_hyperelastic_element(const Tet4Geometry& g,const State& increment,
                                       const AleMaterial& m,bool tangent) {
    const auto p=parameters(m);const auto d=relative(increment);State zero{};
    check_mapping(g,d,m.min_relative_volume);
    const auto e=solid_element(g,p,d,zero,zero,tangent);
    if(!std::isfinite(e.strain_energy))throw StepRejected("Nonfinite ALE energy");
    for(double v:e.residual)if(!std::isfinite(v))throw StepRejected("Nonfinite ALE residual");
    for(double v:e.tangent)if(!std::isfinite(v))throw StepRejected("Nonfinite ALE tangent");
    return e;
}
State ale_hyperelastic_action(const Tet4Geometry& g,const State& increment,const State& direction,
                              const AleMaterial& m) {
    const auto p=parameters(m);const auto d=relative(increment);State zero{};
    check_mapping(g,d,m.min_relative_volume);
    return solid_element_action(g,p,d,relative(direction),zero);
}
SolidElementLinearization ale_hyperelastic_prepare(const Tet4Geometry& g,const State& increment,
                                                     const AleMaterial& m) {
    const auto p=parameters(m);const auto d=relative(increment);State zero{};
    check_mapping(g,d,m.min_relative_volume);
    return solid_prepare_action(g,p,d,zero);
}
State ale_hyperelastic_action(const SolidElementLinearization& cache,const State& direction) {
    return solid_element_action(cache,relative(direction));
}
}
