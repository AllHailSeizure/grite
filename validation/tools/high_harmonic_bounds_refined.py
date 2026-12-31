"""Research-only positive rectangle envelopes for thermal j_I and alpha_I.

Extends the contour inequality in high_harmonic_bounds.py, NOT the native
coefficient domain. This implements real-arithmetic inequalities in binary64,
not directed-rounding intervals or a whole-ray certificate. Faraday terms are
not bounded. Never use a small bound here as a vacuum/skip criterion.

For the Bessel contour shift a=atanh(delta), n>0 and 0<q<1,
exp[-n(a-delta)] multiplies an integrand exp[-n delta(1-cos t)].
Since 1-cos t >= 2t^2/pi^2 on [-pi,pi], the normalized integral
is <= F=min(1,sqrt(pi/(8*n*delta))). Also
|sin(t+ia)| <= |t| + delta/q and the normalized Gaussian integral of
|t| is <= pi/(4*n*delta). Using N/q=d/s and q<=1 gives
|N J'_n| <= d/s*(pi/(4*n*delta)+delta*F)*exp[-n*delta^3/3].
Here y=beta*mu-c, d=s^2-c*y and s=sqrt(1-c^2).
|M|=|y|/s, n*delta=R*gamma*sqrt(y^2+s^2/gamma^2), and
n*delta^3=R*gamma*(y^2+s^2/gamma^2)^(3/2)/d^2.

Partition gamma and y into rectangles, bounding positive factors above and
the suppression exponent below on each rectangle. At each fixed gamma the
number of integer resonances in a y interval of width w is <= R*gamma*c*w+1.
The +1 is essential; refinement need not be monotone when more bins count
more potentially occupied harmonics. The tail uses an analytic upper moment
with the global kernel envelope and no harmonic suppression. The scaled
K_2 normalizer is bounded below by positive rectangular sums. See Pandya
et al. (2016), arXiv:1602.08749v1, eqs. 3--15 and 22--23.
"""
import math

import numpy as np
from scipy.special import logsumexp

from high_harmonic_bounds import C_LIGHT, E, H, ME, log_bounds as original_bounds


def _check_bins(n, name, maximum):
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or not 1 <= n <= maximum:
        raise ValueError(f"{name} must be an integer in [1,{maximum}]")


def log_k2_lower(theta, bins=1024):
    """Lower log envelope for exp(1/theta)*K_2(1/theta), positive t integral."""
    _check_bins(bins, "normalizer bins", 16384)
    if not math.isfinite(theta) or not .001 <= theta <= 100:
        raise ValueError("outside research temperature range")
    # Integral exp[-(cosh(t)-1)/theta] cosh(2t) dt, t in [0,infinity).
    # On each positive t interval, bound both factors below separately.
    # Omitting t>20 only lowers the result.
    edges = 20 * np.linspace(0., 1., bins+1)**2
    lo, hi = edges[:-1], edges[1:]
    logs = (np.log(hi-lo) - (np.cosh(hi)-1)/theta
            + np.logaddexp(2*lo, -2*lo) - math.log(2))
    return max(-1 + min(0., math.log(theta)/2), float(logsumexp(logs)))


def _tail_log_moment(power, top, theta):
    return float(logsumexp([
        math.log(math.comb(power, j)*math.factorial(j))
        + (power-j)*math.log(top) + (j+1)*math.log(theta)
        for j in range(power+1)
    ]) - (top-1)/theta)


def log_bounds_refined(theta, ratio, cosine, frequency_hz, density_cm3,
                       gamma_bins=512, resonance_bins=128):
    """Natural-log CGS pointwise envelopes, explicit research domain.

    Near-equatorial nonzero |cosine| down to 1e-6 is supported for this
    diagnostic only. Exactly equatorial and near-axis states still reject.
    Resolution controls affect the tightness of the envelope, not physics.
    """
    _check_bins(gamma_bins, "gamma bins", 4096)
    _check_bins(resonance_bins, "resonance bins per side", 1024)
    theta, ratio, cosine, nu, ne = map(float, (theta, ratio, cosine, frequency_hz, density_cm3))
    if not all(math.isfinite(v) for v in (theta, ratio, cosine, nu, ne)):
        raise ValueError("nonfinite research state")
    c = abs(cosine)
    if not (.001 <= theta <= 100 and 1 <= ratio <= 1e13 and
            1e-6 <= c <= .99 and nu > 0 and ne > 0):
        raise ValueError("outside refined diagnostic domain")
    x = H*nu/(theta*ME*C_LIGHT**2)
    if nu/(math.sqrt(ne)*E/math.sqrt(math.pi*ME)) < 100 or not 0 < x <= .001:
        raise ValueError("weak-dispersion/classical regime not established")
    s = math.sqrt((1-c)*(1+c))
    corr = 2*c*c/(3*s*s)
    top = max(8., 1+100*theta, 5*(ratio*theta)**(1/3))
    g = np.geomspace(1., top, gamma_bins+1)
    lo, hi = g[:-1, None], g[1:, None]
    # Cover complete physical y range, clustering toward y=0. At fixed gamma
    # the actually allowed interval is narrower; including more is conservative.
    f = np.linspace(0., 1., resonance_bins+1)**2
    y = np.r_[-(1+c)*f[:0:-1], (1-c)*f]
    yl, yu = y[:-1][None, :], y[1:][None, :]
    width = yu-yl
    y_min = np.where(yl*yu <= 0, 0., np.minimum(np.abs(yl), np.abs(yu)))
    y_max = np.maximum(np.abs(yl), np.abs(yu))
    d_max, d_min = s*s-c*yl, s*s-c*yu
    nd = np.maximum(ratio*s, ratio*lo*np.sqrt(y_min**2+s*s/hi**2))
    nd3 = np.maximum(ratio/(s*hi**2)/(1+corr/lo**2)**2,
                     ratio*lo*(y_min**2+s*s/hi**2)**1.5/d_max**2)
    delta_upper = np.minimum(1., np.sqrt(y_max**2+s*s/lo**2)/d_min)
    gaussian = np.minimum(1., np.sqrt(np.pi/(8*nd)))
    derivative = d_max/s*(np.pi/(4*nd)+delta_upper*gaussian)
    global_kernel = 2*((1+c)/s)**2*min(1., np.pi/(8*ratio*s))
    kernel = np.minimum((y_max/s*gaussian)**2+derivative**2, global_kernel)
    count = ratio*hi*c*width+1
    rectangles = (np.log(hi-lo)+2*np.log(hi)-(lo-1)/theta
                  +np.log(kernel)+np.log(count)-2*nd3/3)
    tail = math.log(global_kernel)+float(logsumexp([
        math.log(2*ratio*c)+_tail_log_moment(3, top, theta),
        _tail_log_moment(2, top, theta)]))
    log_integral = float(logsumexp(np.r_[rectangles.ravel(), tail]))
    j = (math.log(math.pi)+2*math.log(E)+math.log(nu)+math.log(ne)
         - math.log(C_LIGHT)-math.log(c)-math.log(theta)
         - log_k2_lower(theta, gamma_bins)+log_integral)
    planck = math.log(2*H)+3*math.log(nu)-2*math.log(C_LIGHT)-math.log(math.expm1(x))
    result = j, j-planck
    if c >= .01:
        # The minimum of independently valid envelopes is still an envelope.
        result = tuple(min(a, b) for a, b in zip(result, original_bounds(theta, ratio, c, nu, ne)))
    if not all(math.isfinite(v) for v in result):
        raise ArithmeticError("nonfinite refined envelope")
    return result
