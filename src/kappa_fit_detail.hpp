#pragma once

// Private arithmetic kernels for the Pandya Stokes-I fit. They deliberately
// allow mathematical stress tests outside the admitted physical kappa range.
// Not installed, not bound to Python, not a public model or extrapolation API.
// Production callers must go through the public checked synchrotron functions.
namespace simularity::detail {
double finite_kappa_fit_emissivity(double nu_hz, double n_e, double theta_e,
    double b_gauss, double sin_theta_b, double kappa, double kappa_width);
double finite_kappa_fit_absorptivity(double nu_hz, double n_e, double theta_e,
    double b_gauss, double sin_theta_b, double kappa, double kappa_width);
}
