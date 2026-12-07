#pragma once
/** @file Static diffusion, capacity and reaction coefficients in physical XY coordinates. */
#include <array>
#include <cmath>
#include <stdexcept>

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

/** Static r(x,y)=constant+gradient[0]*x+gradient[1]*y.
 * Construction checks finite coefficients and canonicalizes signed zeros. A
 * zero-gradient law is the historical nonnegative constant, including zero.
 * For nonconstant laws the intercept may be negative: nonnegativity is checked
 * on actual geometry vertices and quadrature points during solve preparation.
 * This coefficient contributes to the reaction matrix, never the history load.
 */
class ScalarReaction2D {
public:
    ScalarReaction2D(double constant=0) : ScalarReaction2D(constant,0,0) {}
    ScalarReaction2D(double constant,double gx,double gy)
        :constant_(constant==0?0:constant),gradient_{gx==0?0:gx,gy==0?0:gy} {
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
private:
    double constant_;
    std::array<double,2> gradient_;
};

} // namespace eonsim
