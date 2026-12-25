#include "eonsim/valve/contact.hpp"
#include "eonsim/valve/model.hpp"
#include "eonsim/valve/shell.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

extern "C" void dgesv_(const int*,const int*,double*,const int*,int*,double*,const int*,int*);

namespace {
using namespace eonsim::valve;
constexpr double tolerance=1e-10;

// Unit dead pressure in the inward reference normal, integrated exactly against
// Tri3 shape functions. The load is fixed in space throughout Newton iterations.
Points inward(const Anatomy& m) {
    Points f(m.leaf.size());
    for (const auto& t : m.faces) {
        Vec u{},v{};
        for (int i=0;i<3;++i) {
            u[i]=m.leaf[t[1]][i]-m.leaf[t[0]][i];
            v[i]=m.leaf[t[2]][i]-m.leaf[t[0]][i];
        }
        for (int i=0;i<3;++i) {
            const int j=(i+1)%3, k=(i+2)%3;
            for (int a : t) f[a][i]-=(u[j]*v[k]-u[k]*v[j])/6;
        }
    }
    return f;
}

struct Equilibrium {
    ContactResult contact;
    double energy=0, residual=0;
    std::vector<double> rhs;
};

void run(Case model, double maximum) {
    Parameters p;
    p.model=model;
    p.sectors=12;
    p.thickness=.04;
    p.young=110.;
    p.contact_k=8.;
    const Anatomy m=anatomy(p);
    const Shell shell(m.leaf,m.faces,p.young,.4,p.thickness);
    const Points force=inward(m);
    Points x=m.leaf;
    std::vector<int> dof(x.size(),-1);
    int n=0;
    for (size_t i=0;i<x.size();++i) if (m.seam[i].left<0) {
        dof[i]=n;
        n+=3;
    }
    auto evaluate=[&](const Points& y,double pressure,const Add& add={}) {
        Equilibrium s;
        Points g(x.size());
        s.energy=shell.assemble(y,g,add);
        s.contact=contact(y,m.faces,m.label,p.thickness,p.contact_k,g,add);
        s.energy+=s.contact.energy;
        s.rhs.resize(n);
        for (size_t i=0;i<x.size();++i) if (dof[i]>=0) for (int j=0;j<3;++j) {
            const double load=pressure*force[i][j];
            s.energy-=load*(y[i][j]-m.leaf[i][j]);
            const double r=load-g[i][j];
            if (!std::isfinite(r)) throw std::runtime_error("nonfinite equilibrium residual");
            s.residual=std::max(s.residual,std::abs(r));
            s.rhs[dof[i]+j]=r;
        }
        return s;
    };
    auto solve=[&](double pressure) {
        std::vector<double> H(n*n);
        std::vector<int> piv(n);
        auto add=[&](int i,int j,double a) {
            const int r=dof[i/3], c=dof[j/3];
            if (r>=0 && c>=0) H[(c+j%3)*n+r+i%3]+=a;
        };
        for (int it=0;it<45;++it) {
            std::fill(H.begin(),H.end(),0.);
            auto s=evaluate(x,pressure,add);
            if (s.residual<tolerance) return s;
            const int one=1;
            int info=0;
            auto delta=s.rhs;
            dgesv_(&n,&one,H.data(),&n,piv.data(),delta.data(),&n,&info);
            if (info) throw std::runtime_error("dry equilibrium solve failed");
            Points dx(x.size());
            double decrease=0;
            for (size_t i=0;i<x.size();++i) if (dof[i]>=0) for (int j=0;j<3;++j) {
                const int k=dof[i]+j;
                dx[i][j]=delta[k];
                decrease+=delta[k]*s.rhs[k];
            }
            double a=contact_step_limit(x,dx,m.faces,m.label);
            for (;;a*=.5) {
                if (a<1e-11) throw std::runtime_error("dry equilibrium line search failed");
                Points trial=x;
                for (size_t i=0;i<x.size();++i) for (int j=0;j<3;++j) trial[i][j]+=a*dx[i][j];
                const auto t=evaluate(trial,pressure);
                if ((decrease>0 && t.energy < s.energy-1e-4*a*decrease) ||
                    t.residual < (1-1e-4*a)*s.residual) {
                    x.swap(trial);
                    break;
                }
            }
        }
        throw std::runtime_error("dry equilibrium did not converge");
    };
    constexpr int steps=12;
    std::vector<Points> loading;
    double worst_residual=0,peak_penetration=0;
    bool engaged=false;
    for (int l=0;l<=2*steps;++l) {
        const double pressure=maximum*std::min(l,2*steps-l)/steps;
        const auto s=solve(pressure);
        worst_residual=std::max(worst_residual,s.residual);
        peak_penetration=std::max(peak_penetration,s.contact.penetration);
        if (peak_penetration>=.01*p.thickness)
            throw std::runtime_error("excessive contact compression");
        if (l<=steps) loading.push_back(x);
        double max_displacement=0,inward_tip=0;
        for (size_t i=0;i<x.size();++i) {
            double u2=0;
            for (int j=0;j<3;++j) {
                const double d=x[i][j]-m.leaf[i][j];
                if (dof[i]<0 && d!=0.) throw std::runtime_error("moving seam");
                if (l>steps && std::abs(x[i][j]-loading[2*steps-l][i][j])>1e-7)
                    throw std::runtime_error("irreversible dry loading path");
                u2+=d*d;
            }
            max_displacement=std::max(max_displacement,std::sqrt(u2));
        }
        for (int i : m.tips)
            inward_tip+=std::hypot(m.leaf[i][0],m.leaf[i][1])-std::hypot(x[i][0],x[i][1]);
        inward_tip/=m.tips.size();
        const bool active=s.contact.active>0;
        if ((l==0 || l==2*steps) && (active || max_displacement>1e-8))
            throw std::runtime_error("leaflets did not return to their unloaded rest state");
        if (l==steps) {
            if (!active || !(s.contact.energy>0 && inward_tip>1e-3 && max_displacement>.01))
                throw std::runtime_error("expected dry coaptation at peak load");
            Points reaction(x.size());
            contact(x,m.faces,m.label,p.thickness,p.contact_k,reaction);
            std::vector<double> net(m.tips.size());
            // The fan meshes are disjoint. Sum the magnitude of the contact
            // residual on free nodes once, using each node's leaflet label.
            std::vector<int> label(x.size(),-1);
            for (size_t j=0;j<m.faces.size();++j)
                for (int a : m.faces[j]) label[a]=m.label[j];
            for (size_t i=0;i<x.size();++i)
                if (dof[i]>=0) for (double v : reaction[i]) net.at(label[i])+=std::abs(v);
            for (double r : net) if (!(r>1e-6))
                throw std::runtime_error("a leaflet has no contact reaction");
        }
        if (l==0 || l==steps || l==2*steps || active!=engaged)
            std::cout<<"dry n="<<m.tips.size()<<" p="<<pressure<<" max_disp="<<max_displacement
                     <<" tip_inward="<<inward_tip<<" pairs="<<s.contact.active
                     <<" penetration="<<s.contact.penetration<<" residual="<<s.residual<<'\n';
        engaged=active;
    }
    std::cout<<"peak_penetration="<<peak_penetration<<" worst_residual="<<worst_residual<<'\n';
}
} // namespace

int main() {
    try {
        run(Case::double_valve,.01);
        run(Case::triple,.01);
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"Dry contact failed: "<<e.what()<<'\n';
        return 1;
    }
}
