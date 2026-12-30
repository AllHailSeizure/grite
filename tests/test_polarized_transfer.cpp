#include "simularity/polarized_transfer.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace simularity;
namespace {
void close(double x, double y, double tol, const char* name) {
    if (!std::isfinite(x) || std::abs(x-y) > tol) {
        std::cerr << name << ": got " << x << ", expected " << y << '\n';
        throw std::runtime_error("polarized slab mismatch");
    }
}
void close_vec(const Vec4& x, const Vec4& y, double tol, const char* name) {
    for (int i=0;i<4;++i) close(x[i],y[i],tol,name);
}
}

int main() {
    const PolarizedCoefficients empty{};
    close_vec(integrate_polarized_slab(empty,1e6,{1,0.1,0.2,-0.5}),{1,0.1,0.2,-0.5},0,"vacuum");
    const PolarizedCoefficients scalar{{2,0,0,0},{3,0,0,0},{0,0,0}};
    const double s=0.6;
    close_vec(integrate_polarized_slab(scalar,s),{2.0/3.0*(-std::expm1(-3*s)),0,0,0},2e-14,"scalar absorption");
    close_vec(integrate_polarized_slab(scalar,1e6),{2.0/3.0,0,0,0},2e-10,"thick slab");
    const PolarizedCoefficients rotation{{},{},{0,0,2}};
    close_vec(integrate_polarized_slab(rotation,0.5,{1,1,0,0}),{1,std::cos(1.),std::sin(1.),0},2e-14,"positive rho_V");
    const PolarizedCoefficients conversion{{},{},{2,0,0}};
    close_vec(integrate_polarized_slab(conversion,0.5,{1,0,1,0}),{1,0,std::cos(1.),std::sin(1.)},2e-14,"positive rho_Q");
    close_vec(integrate_polarized_slab(rotation,5e5,{1,1,0,0}),{1,std::cos(1e6),std::sin(1e6),0},5e-9,"large depth rho_V");
    close_vec(integrate_polarized_slab(rotation,5e6,{1,1,0,0}),{1,std::cos(1e7),std::sin(1e7),0},5e-12,"very large Faraday phase");
    const PolarizedCoefficients dichroism{{},{1,1,0,0},{}};
    const double transmitted=1e20*std::exp(-40.);
    close_vec(integrate_polarized_slab(dichroism,20.,{1e20,1e20,0,0}),
              {transmitted,transmitted,0,0},1e-10,"strongly attenuated mode");
    const double aweak=std::nextafter(1.,2.);
    const PolarizedCoefficients weak{{},{aweak,1,0,0},{}};
    const double tw=std::exp(-(aweak-1.)*1e16);
    close_vec(integrate_polarized_slab(weak,1e16,{1.,-1.,0.,0.}),
              {tw,-tw,0,0},1e-14,"nearly transparent eigenmode");
    // Prather et al. 2023 Table 1 Eq. 1. The coefficients deliberately
    // violate passive absorption/emission cone constraints; formal mode
    // is explicitly reserved for these math benchmarks.
    const PolarizedCoefficients paper1{{2,1,0,0},{1,1.2,0,0},{}};
    bool rejected=false;
    try { integrate_polarized_slab(paper1,1); }
    catch (const std::invalid_argument&) { rejected=true; }
    if (!rejected) throw std::runtime_error("nonpassive benchmark must require explicit domain");
    for (double t : {1e-8,0.02,0.1,1.,10.}) {
        const double plus=3*(-std::expm1(-2.2*t))/2.2;
        const double minus=std::expm1(0.2*t)/0.2;
        close_vec(integrate_polarized_slab(paper1,t,{},PolarizedDomain::formal_benchmark),
                  {0.5*(plus+minus),0.5*(plus-minus),0,0},5e-12,"published EA solution");
    }
    const PolarizedCoefficients mixed{{2.,0.4,-0.2,0.1},{1.3,0.2,-0.2,0.4},{3,-4,1}};
    const Vec4 incoming{1.,-0.2,0.4,-0.1};
    const auto result=integrate_polarized_slab(mixed,1.2,incoming);
    auto two=integrate_polarized_slab(mixed,0.4,incoming);
    two=integrate_polarized_slab(mixed,0.8,two);
    close_vec(result,two,4e-13,"homogeneous composition");
    const auto rotated=integrate_polarized_slab(rotate_polarized_basis(mixed,.73),1.2,rotate_stokes_basis(incoming,.73));
    close_vec(rotated,rotate_stokes_basis(result,.73),3e-13,"basis covariance");
    if (!in_stokes_cone(result)) throw std::runtime_error("passive cone failed");
    close_vec(integrate_polarized_slab(mixed,0,incoming),incoming,0,"zero path");
}
