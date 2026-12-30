#include "simularity/polarized_transfer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace simularity {
namespace {
using Mat5 = std::array<std::array<double, 5>, 5>;

Mat5 multiply(const Mat5& a, const Mat5& b) {
    Mat5 result{};
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            for (int k = 0; k < 5; ++k)
                result[i][j] += a[i][k] * b[k][j];
    return result;
}

Mat5 identity() {
    Mat5 m{};
    for (int i = 0; i < 5; ++i) m[i][i] = 1.0;
    return m;
}

double max_norm(const Mat5& a) {
    double r = 0.0;
    for (const auto& row : a)
        for (double value : row) {
            if (!std::isfinite(value)) throw std::runtime_error("nonfinite polarized matrix");
            r = std::max(r, std::abs(value));
        }
    return r;
}

// Scaling/squaring Taylor exponential. Max-entry norm <= 1/32 means the
// induced infinity norm <= 5/32; 18 terms have truncation error below
// 2e-32 before rounding. Squaring propagates both transmission and source
// together, avoiding K^-1 (K is singular in vacuum and at pure Faraday depth).
Mat5 exponential(Mat5 a) {
    const double magnitude = max_norm(a);
    int squarings = 0;
    if (magnitude > 0.03125) {
        const int exponent = std::ilogb(magnitude);
        squarings = std::max(0, exponent + 6);
        if (squarings > 32)
            throw std::runtime_error("polarized step exceeds numerical depth domain");
        for (auto& row : a)
            for (double& value : row) value = std::ldexp(value, -squarings);
    }
    Mat5 sum = identity(), term = sum;
    for (int n = 1; n <= 18; ++n) {
        term = multiply(term, a);
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) {
                term[i][j] /= n;
                sum[i][j] += term[i][j];
            }
    }
    for (int i = 0; i < squarings; ++i) sum = multiply(sum, sum);
    max_norm(sum);
    return sum;
}

void require_finite_vector(const Vec4& v) {
    for (double x : v) if (!std::isfinite(x))
        throw std::invalid_argument("Stokes vector and coefficients must be finite");
}
void validate(const PolarizedCoefficients& c, double path, PolarizedDomain domain) {
    require_finite_vector(c.j);
    require_finite_vector(c.alpha);
    for (double x : c.rho) if (!std::isfinite(x))
        throw std::invalid_argument("Faraday coefficients must be finite");
    if (!std::isfinite(path) || path < 0.0)
        throw std::invalid_argument("polarized path must be finite and nonnegative");
    if (domain == PolarizedDomain::passive_physical) {
        if (!in_stokes_cone(c.j) || !in_stokes_cone(c.alpha))
            throw std::invalid_argument("nonphysical emissivity or passive absorption cone");
    } else if (domain != PolarizedDomain::formal_benchmark) {
        throw std::invalid_argument("unknown polarized coefficient domain");
    }
}

double checked_product(double a, double b) {
    const double c = a * b;
    if (!std::isfinite(c)) throw std::runtime_error("polarized coefficient-depth overflow");
    return c;
}

}  // namespace

bool in_stokes_cone(const Vec4& stokes, double relative_tolerance) {
    if (!std::isfinite(relative_tolerance) || relative_tolerance < 0.0) return false;
    for (double v : stokes) if (!std::isfinite(v)) return false;
    if (stokes[0] < 0.0) return false;
    const double p = std::hypot(stokes[1], stokes[2], stokes[3]);
    // Avoid adding tiny absolute tolerances to intensities expressed in cgs.
    return std::isfinite(p) && (p <= stokes[0] ||
        (p - stokes[0]) <= relative_tolerance * stokes[0]);
}

StokesStep polarized_step(const PolarizedCoefficients& c, double path,
                          PolarizedDomain domain) {
    validate(c, path, domain);
    // Augmented matrix [ -K*path, j*path ; 0, 0 ]; normalization of the
    // source column does not alter attenuation or the physical error scale.
    Mat5 a{};
    const auto& al = c.alpha;
    const auto& rho = c.rho;
    const Mat4 k{{
        {{al[0], al[1], al[2], al[3]}},
        {{al[1], al[0], rho[2], -rho[1]}},
        {{al[2], -rho[2], al[0], rho[0]}},
        {{al[3], rho[1], -rho[0], al[0]}}
    }};
    double emission_scale = 0.0;
    Vec4 source{};
    for (int i = 0; i < 4; ++i) {
        source[i] = checked_product(c.j[i], path);
        emission_scale = std::max(emission_scale, std::abs(source[i]));
        for (int j = 0; j < 4; ++j) a[i][j] = checked_product(-k[i][j], path);
    }
    if (emission_scale > 0.0)
        for (int i = 0; i < 4; ++i) a[i][4] = source[i] / emission_scale;
    const Mat5 e = exponential(a);
    StokesStep result;
    for (int i = 0; i < 4; ++i) {
        result.emission[i] = checked_product(e[i][4], emission_scale);
        for (int j = 0; j < 4; ++j) result.attenuation[i][j] = e[i][j];
    }
    return result;
}

Vec4 apply_stokes_step(const StokesStep& step, const Vec4& incident) {
    require_finite_vector(incident);
    Vec4 result = matvec(step.attenuation, incident);
    for (int i = 0; i < 4; ++i) {
        result[i] += step.emission[i];
        if (!std::isfinite(result[i])) throw std::runtime_error("nonfinite emergent Stokes vector");
    }
    return result;
}

Vec4 integrate_polarized_slab(const PolarizedCoefficients& c, double path,
                              const Vec4& incident, PolarizedDomain domain) {
    if (domain == PolarizedDomain::passive_physical && !in_stokes_cone(incident))
        throw std::invalid_argument("nonphysical incident Stokes vector");
    const Vec4 result = apply_stokes_step(polarized_step(c, path, domain), incident);
    if (domain == PolarizedDomain::passive_physical && !in_stokes_cone(result, 1e-8))
        throw std::runtime_error("polarized integration violated the physical Stokes cone");
    return result;
}

Vec4 rotate_stokes_basis(const Vec4& s, double psi) {
    require_finite_vector(s);
    if (!std::isfinite(psi)) throw std::invalid_argument("basis angle must be finite");
    const double angle = 2.0 * std::remainder(psi, std::acos(-1.0));
    const double c = std::cos(angle), a = std::sin(angle);
    return {s[0], c*s[1] + a*s[2], -a*s[1] + c*s[2], s[3]};
}

PolarizedCoefficients rotate_polarized_basis(const PolarizedCoefficients& coeffs,
                                            double psi) {
    const Vec4 rho = rotate_stokes_basis({0.0, coeffs.rho[0], coeffs.rho[1], coeffs.rho[2]}, psi);
    return {rotate_stokes_basis(coeffs.j, psi), rotate_stokes_basis(coeffs.alpha, psi),
            {rho[1], rho[2], rho[3]}};
}
}  // namespace simularity
