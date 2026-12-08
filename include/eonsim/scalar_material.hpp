#pragma once
/** @file Physical-XY scalar coefficients; reaction and Robin may carry known time factors. */
#include "eonsim/scalar_time_series.hpp"
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>

namespace eonsim {

/** A validated K=[[xx,xy],[xy,yy]] in physical XY coordinates.
 * Construction is the validation boundary. Read-only access and flux evaluation
 * allocate nothing and do not repeat material checks. Assigning a scalar creates
 * a validated kI value; there is deliberately no conversion back to double.
 */
class ScalarDiffusion2D {
public:
    ScalarDiffusion2D(double isotropic=1) : ScalarDiffusion2D(isotropic,0,isotropic) {}
    ScalarDiffusion2D(double xx,double xy,double yy) : xx_(xx),xy_(xy),yy_(yy) {
        if(!std::isfinite(xx)||!std::isfinite(xy)||!std::isfinite(yy))
            throw std::runtime_error("Scalar diffusivity tensor must be finite");
        if(!(xx>0&&yy>0&&positive_determinant(xx,xy,yy)))
            throw std::runtime_error("Scalar diffusivity tensor must be positive definite");
    }

    double xx() const noexcept { return xx_; }
    double xy() const noexcept { return xy_; }
    double yy() const noexcept { return yy_; }
    bool is_isotropic() const noexcept { return xy_==0&&xx_==yy_; }

    /// K grad(u), the conormal-flux convention used by scalar Neumann data.
    std::array<double,2> flux(const std::array<double,2>& gradient) const noexcept {
        if(is_isotropic())return {xx_*gradient[0],xx_*gradient[1]};
        return {xx_*gradient[0]+xy_*gradient[1],xy_*gradient[0]+yy_*gradient[1]};
    }
    /// n.K.grad(u); isotropic data retains the original k*(grad(u).n) order.
    double normal_flux(const std::array<double,2>& gradient,
                       const std::array<double,2>& normal) const noexcept {
        if(is_isotropic())return xx_*(gradient[0]*normal[0]+gradient[1]*normal[1]);
        const auto value=flux(gradient);
        return value[0]*normal[0]+value[1]*normal[1];
    }
private:
    static bool positive_determinant(double xx,double xy,double yy) noexcept {
        if(xy==0)return true;
        // Compare xx*yy with xy^2 using normalized mantissas. Products of the
        // physical coefficients could overflow or underflow even for a valid K.
        int ex=0,ey=0,ec=0;
        const double x=std::frexp(xx,&ex),y=std::frexp(yy,&ey);
        const double c=std::frexp(std::abs(xy),&ec);
        const int difference=ex+ey-2*ec;
        if(difference>=2)return true;
        if(difference<=-2)return false;
        const double scaled_x=std::ldexp(x,difference);
        const double diagonal=scaled_x*y,off_diagonal=c*c;
        if(diagonal!=off_diagonal)return diagonal>off_diagonal;
        // Each FMA recovers its rounded product's remainder. Comparing them
        // rejects exact singularity without rounding a tiny positive determinant
        // to zero, including differently scaled diagonal coefficients.
        return std::fma(scaled_x,y,-diagonal)>std::fma(c,c,-off_diagonal);
    }
    double xx_,xy_,yy_;
};

/** Static K(x,y)=K0+x*Gx+y*Gy in physical XY coordinates.
 * Each symmetric coefficient is stored as (xx,xy,yy). Construction checks
 * finite coefficients and normalizes signed zeros for material identity. Only
 * a zero-gradient law must be SPD at construction: an affine intercept or
 * derivative need not be SPD. Actual cell vertices and integration points are
 * evaluated and validated during assembly preparation before collectives.
 * The constant branch returns its validated point value without coordinate
 * arithmetic or repeated SPD checks, preserving the historical kernel input.
 */
class ScalarDiffusionLaw2D {
public:
    using Coefficients=std::array<double,3>;
    using Gradient=std::array<Coefficients,2>;

    ScalarDiffusionLaw2D(double isotropic=1) : ScalarDiffusionLaw2D(ScalarDiffusion2D(isotropic)) {}
    ScalarDiffusionLaw2D(const ScalarDiffusion2D& constant)
        :constant_(canonical({constant.xx(),constant.xy(),constant.yy()})),constant_value_(constant) {}
    ScalarDiffusionLaw2D(Coefficients constant,Gradient gradient)
        :constant_(canonical(constant)),gradient_{canonical(gradient[0]),canonical(gradient[1])} {
        if(is_constant())constant_value_=ScalarDiffusion2D(constant[0],constant[1],constant[2]);
    }

    const Coefficients& constant() const noexcept { return constant_; }
    const Gradient& gradient() const noexcept { return gradient_; }
    bool is_constant() const noexcept {
        for(const auto& derivative:gradient_)for(double value:derivative)if(value!=0)return false;
        return true;
    }
    /// Whether the complete law is k(x,y)I, not merely its intercept.
    bool is_isotropic() const noexcept {
        const auto isotropic=[](const Coefficients& value) {return value[1]==0&&value[0]==value[2];};
        return isotropic(constant_)&&isotropic(gradient_[0])&&isotropic(gradient_[1]);
    }
    ScalarDiffusion2D evaluate(double x,double y) const {
        if(is_constant())return constant_value_;
        Coefficients value{};
        for(int i=0;i<3;++i)value[i]=constant_[i]+gradient_[0][i]*x+gradient_[1][i]*y;
        return ScalarDiffusion2D(value[0],value[1],value[2]);
    }
    /// div(K) used only by manufactured forcing. Finite inputs can overflow
    /// these sums; its consumer must check the result in a local error stage.
    std::array<double,2> divergence() const noexcept {
        return {gradient_[0][0]+gradient_[1][1],gradient_[0][1]+gradient_[1][2]};
    }
private:
    static Coefficients canonical(Coefficients values) {
        for(double& value:values) {
            if(!std::isfinite(value))throw std::runtime_error("Scalar diffusivity coefficients must be finite");
            if(value==0)value=0;
        }
        return values;
    }
    Coefficients constant_;
    Gradient gradient_{};
    ScalarDiffusion2D constant_value_; ///< Used only when both derivatives vanish.
};

/** Static c(x,y)=constant+gradient[0]*x+gradient[1]*y.
 * Construction validates each coefficient and normalizes signed zeros. A zero
 * gradient is the historical positive constant, including its evaluation order.
 * Nonconstant laws may have a nonpositive intercept: positivity is checked on
 * their actual cell support during assembly preparation, not at the XY origin.
 */
class ScalarCapacity2D {
public:
    ScalarCapacity2D(double constant=1) : ScalarCapacity2D(constant,0,0) {}
    ScalarCapacity2D(double constant,double gx,double gy)
        :constant_(constant==0?0:constant),gradient_{gx==0?0:gx,gy==0?0:gy} {
        if(!std::isfinite(constant)||!std::isfinite(gx)||!std::isfinite(gy))
            throw std::runtime_error("Scalar capacity coefficients must be finite");
        if(is_constant()&&!(constant_>0))
            throw std::runtime_error("Scalar capacity must be positive and finite");
    }

    double constant() const noexcept { return constant_; }
    const std::array<double,2>& gradient() const noexcept { return gradient_; }
    bool is_constant() const noexcept { return gradient_[0]==0&&gradient_[1]==0; }
    double evaluate(double x,double y) const noexcept {
        if(is_constant())return constant_;
        return constant_+gradient_[0]*x+gradient_[1]*y;
    }
private:
    double constant_;
    std::array<double,2> gradient_;
};

/** Spatial base r(x,y)=constant+gradient[0]*x+gradient[1]*y.
 * Construction checks finite coefficients and canonicalizes signed zeros. A
 * zero-gradient law is the historical nonnegative constant, including zero.
 * For nonconstant laws the intercept may be negative: nonnegativity is checked
 * on actual geometry vertices and quadrature points during solve preparation.
 * An optional validated, nonnegative time table scales this base at the solve
 * stage. Shared immutable samples avoid deep copies in per-cell material data.
 * This coefficient contributes to the reaction matrix, never the history load.
 */
class ScalarReaction2D {
public:
    ScalarReaction2D(double constant=0) : ScalarReaction2D(constant,0,0) {}
    ScalarReaction2D(double constant,double gx,double gy,
                     std::shared_ptr<const ScalarTimeSeries> time_series={})
        :constant_(constant==0?0:constant),gradient_{gx==0?0:gx,gy==0?0:gy},time_series_(std::move(time_series)) {
        if(!std::isfinite(constant)||!std::isfinite(gx)||!std::isfinite(gy))
            throw std::runtime_error("Scalar reaction coefficients must be finite");
        if(is_constant()&&!(constant_>=0))
            throw std::runtime_error("Scalar reaction must be nonnegative and finite");
    }

    double constant() const noexcept { return constant_; }
    const std::array<double,2>& gradient() const noexcept { return gradient_; }
    bool is_constant() const noexcept { return gradient_[0]==0&&gradient_[1]==0; }
    double evaluate(double x,double y) const noexcept {
        if(is_constant())return constant_;
        return constant_+gradient_[0]*x+gradient_[1]*y;
    }
    const std::shared_ptr<const ScalarTimeSeries>& time_series() const noexcept { return time_series_; }
    double time_factor(double time) const {
        return time_series_?evaluate_scalar_time_series(*time_series_,time):1;
    }
private:
    double constant_;
    std::array<double,2> gradient_;
    std::shared_ptr<const ScalarTimeSeries> time_series_;
};

/** Spatial base alpha(x,y)=constant+gradient[0]*x+gradient[1]*y on Robin edges.
 * The default constructor alone creates the unused zero sentinel for a
 * non-Robin boundary. Explicit constant input must be positive and finite.
 * Nonconstant laws may have a nonpositive intercept; their actual closed edge
 * support is checked during geometry preparation, not at the physical origin.
 * Signed zeros are canonical and constant evaluation preserves old arithmetic.
 * An optional validated nonnegative time table scales the positive base at the
 * solve stage. A zero factor disables the Robin sink, retaining its prescribed
 * natural load. Immutable samples have no trial or accepted state of their own.
 */
class ScalarRobinCoefficient2D {
public:
    ScalarRobinCoefficient2D()=default;
    ScalarRobinCoefficient2D(double constant) : ScalarRobinCoefficient2D(constant,0,0) {}
    ScalarRobinCoefficient2D(double constant,double gx,double gy,
                             std::shared_ptr<const ScalarTimeSeries> time_series={})
        :constant_(constant==0?0:constant),gradient_{gx==0?0:gx,gy==0?0:gy},time_series_(std::move(time_series)) {
        if(!std::isfinite(constant)||!std::isfinite(gx)||!std::isfinite(gy))
            throw std::runtime_error("Scalar Robin coefficients must be finite");
        if(is_constant()&&!(constant_>0))
            throw std::runtime_error("Scalar Robin coefficient must be positive and finite");
    }

    double constant() const noexcept { return constant_; }
    const std::array<double,2>& gradient() const noexcept { return gradient_; }
    bool is_constant() const noexcept { return gradient_[0]==0&&gradient_[1]==0; }
    double evaluate(double x,double y) const noexcept {
        if(is_constant())return constant_;
        return constant_+gradient_[0]*x+gradient_[1]*y;
    }
    const std::shared_ptr<const ScalarTimeSeries>& time_series() const noexcept { return time_series_; }
    double time_factor(double time) const {
        return time_series_?evaluate_scalar_time_series(*time_series_,time):1;
    }
private:
    double constant_=0;
    std::array<double,2> gradient_{};
    std::shared_ptr<const ScalarTimeSeries> time_series_;
};

} // namespace eonsim
