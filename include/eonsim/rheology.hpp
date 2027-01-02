#pragma once
/** @file 无材料历史的广义牛顿黏度，供宿主端流体积分核使用。 */
#include <cmath>
#include <stdexcept>

namespace eonsim {
enum class ViscosityModel { constant, carreau_yasuda, casson };

/// 与 svFSI 的输入系数约定一致。剪切率单位为 s⁻¹。
struct Rheology {
    ViscosityModel model=ViscosityModel::constant;
    double mu0=0,mu_inf=0; ///< 低剪切和高剪切极限动力黏度，Pa·s。
    double lambda=0,a=0,n=0; ///< Carreau–Yasuda 时间常数（s）和两个无量纲指数。
    double asymptotic_viscosity=0,yield_stress=0; ///< Casson 系数 A、B，单位分别为 √(Pa·s)、√Pa。
    double shear_threshold=0.5; ///< Casson 低剪切截断，s⁻¹。

    // The immutable configuration owns the coefficients for the whole solve.
    // Constant cells need no host material pointer (also for device transfers).
    const Rheology* variable_ptr() const & noexcept {
        return model==ViscosityModel::constant ? nullptr : this;
    }
    const Rheology* variable_ptr() const &&=delete;
};

struct ViscosityResponse {
    double mu,first,second; ///< 动力黏度、对标量剪切率的一阶和二阶导数。
};

inline void validate_rheology(const Rheology& r,double constant_mu) {
    if(!(constant_mu>0 && std::isfinite(constant_mu)))
        throw std::runtime_error("Fluid viscosity must be positive and finite");
    switch(r.model) {
    case ViscosityModel::constant: return;
    case ViscosityModel::carreau_yasuda:
        if(!(std::isfinite(r.mu0) && r.mu0>=r.mu_inf && r.mu_inf>0 &&
             std::isfinite(r.lambda) && r.lambda>=0 && std::isfinite(r.a) && r.a>0 &&
             r.n>0 && r.n<=1))
            throw std::runtime_error("Carreau-Yasuda requires finite mu0 >= mu_inf > 0, lambda >= 0, a > 0, 0 < n <= 1");
        return;
    case ViscosityModel::casson: {
        const double A=r.asymptotic_viscosity,B=r.yield_stress;
        if(!(A>0 && B>=0 && r.shear_threshold>0 && std::isfinite(r.shear_threshold)))
            throw std::runtime_error("Casson requires A > 0, B >= 0 and a positive finite shear threshold");
        const double peak=A+B/std::sqrt(r.shear_threshold);
        if(!(A*A>0 && std::isfinite(peak*peak)))
            throw std::runtime_error("Casson limiting viscosities must be positive and finite");
        return;
    }
    }
    throw std::runtime_error("Invalid fluid viscosity model");
}

/** 在当前构形的 γ = √(2 D:D) 处求值，D 为流体速度梯度的对称部分。
 * Casson 截断点取平台侧导数。Carreau–Yasuda 在 γ=0 的有限右导数按极限计算，
 * 发散的标量导数用 0 占位。此时应力 2μD 的切线为 2μ₀δD，勿对零范数求商。
 */
inline ViscosityResponse apparent_viscosity(const Rheology& r,double constant_mu,double shear_rate) {
    validate_rheology(r,constant_mu);
    if(!(shear_rate>=0 && std::isfinite(shear_rate)))
        throw std::runtime_error("Invalid fluid shear rate");
    if(r.model==ViscosityModel::constant) return {constant_mu,0,0};
    const double g=shear_rate;
    ViscosityResponse v{};
    if(r.model==ViscosityModel::casson) {
        const double A=r.asymptotic_viscosity;
        const double t=r.yield_stress/std::sqrt(g<=r.shear_threshold?r.shear_threshold:g);
        v.mu=(A+t)*(A+t);
        if(g>r.shear_threshold) {
            // 截断以上 dt/dγ = -t/(2γ)，故 dμ/dγ 为负。
            v.first=-t*(A+t)/g;
            v.second=(-1.5*v.first+0.5*t*t/g)/g;
        }
    } else {
        const double delta=r.mu0-r.mu_inf,m=r.n-1;
        if(delta==0 || m==0 || r.lambda==0) return {r.mu0,0,0};
        if(g==0) {
            v.mu=r.mu0;
            if(r.a==1) {
                v.first=delta*m*r.lambda;
                v.second=v.first*(m-1)*r.lambda;
            } else if(r.a==2) v.second=delta*m*r.lambda*r.lambda;
        } else {
            // 设 t=(λγ)^a。用 min(t,1/t) 避免高剪切下 t 溢出。
            const double x=r.lambda*g;
            const bool low=x<=1;
            const double w=std::pow(low?x:1/x,r.a);
            const double h=(low?1:std::pow(x,m))*std::exp((m/r.a)*std::log1p(w));
            const double fraction=(low?w:1)/(1+w); // t/(1+t)
            v.mu=r.mu_inf+delta*h;
            // 极低剪切下先约掉 γ，避免 (λγ)^2 下溢使二阶导数被误置零。
            const double ratio=low && r.a==2 ? r.lambda*x/(1+w) : fraction/g;
            v.first=delta*m*h*ratio;
            v.second=v.first*((r.a-1)*(low?1:w)/(1+w)+(m-1)*fraction)/g;
        }
    }
    if(!(v.mu>0 && std::isfinite(v.mu) && std::isfinite(v.first) && std::isfinite(v.second)))
        throw std::runtime_error("Nonfinite fluid viscosity or shear derivative");
    return v;
}
} // namespace eonsim
