"""Development-only conservative thermal harmonic j_I/alpha_I log bounds.

This is NOT a coefficient evaluator or a request to skip a plasma cell.
It assumes an isotropic classical Maxwell-Juettner electron distribution,
weak dispersion, and thermal Kirchhoff absorption. No Faraday term is
bounded by it. See Pandya et al. (2016), arXiv:1602.08749v1, eqs 3-15.

For positive R=nu/nu_c, gamma>=1, mu=cos(electron pitch), absolute
c=|cos(photon pitch)| in (0,1) (reverse mu for negative photon cosine),
s=sqrt(1-c^2), beta=sqrt(1-gamma^-2), harmonic resonance n=R*gamma*(1-beta*mu*c):

 q=z/n=beta*sqrt(1-mu^2)*s/(1-beta*mu*c)<1
 delta=sqrt(1-q^2)
 |J_n(z)| <= exp[-n(atanh(delta)-delta)]
 |J'_n(z)| <= exp[-n(atanh(delta)-delta)]/q

These inequalities follow by shifting the integrals for integer-order Bessel
J_n and its derivative onto Im(t)=atanh(delta); bound the complex derivative
factor by cosh(Im(t))=1/q. atanh(delta)-delta >= delta^3/3. At q=0 use
the continuous limit in the weighted kernel. Since |M| <= (1+c)/s and
N/q=(1-beta*mu*c)/s <= (1+c)/s, Pandya's K_I obeys

 K_I <= 2*((1+c)/s)^2 * exp[-2*n*delta^3/3].

For y=beta*mu-c and D=s^2/gamma^2,
 n*delta^3 = R*gamma*(y^2+D)^(3/2)/(s^2-c*y)^2.
Its unconstrained minimum on y<s^2/c is at
 y_min=-4*c*D/(3*s^2+sqrt(9*s^4+8*c^2*D)) >= -2*c/(3*gamma^2).
Use numerator >=D^(3/2), denominator <=(s^2+2*c^2/(3*gamma^2))^2
at the minimum: n*delta^3 >= R/(s*gamma^2)*
 (1+2*c^2/(3*s^2*gamma^2))^-2. This is a lower bound for all mu.
For gamma in [g0,infinity), substitute g0 in the correction factor.

After the resonance delta integral over mu, the total number of allowed
integer n at fixed gamma is <=2*R*gamma*c+1. The remaining emissivity
integral is bounded by

 pi*e^2*nu*ne/(c_light*c*Theta*K2_scaled) * 2*((1+c)/s)^2 *
 integral_1^infty gamma^2*(2*R*c*gamma+1)
   *exp[-(gamma-1)/Theta - 2*n*delta^3/3] dgamma,

where K2_scaled=exp(1/Theta)*K_2(1/Theta). This avoids summing 10^12+
harmonics or underflow in the Maxwell-Juettner normalization.

For gamma in [1,g0=8], use the lower bound n*delta^3 at gamma<=g0
with correction at gamma=1. Over gamma>=g0 use correction at g0 and
split 90% of the thermal exponent into F(g)=.9*(g-1)/Theta+D2/g^2.
Its minimum is at max(g0,(2*D2*Theta/.9)^(1/3)). The remaining
10% exponential integrates a polynomial exactly (positive log-space sum).
Extend both resulting polynomial integrals down/up to [1,infinity)
for an upper, not lower, bound. K2_scaled>=exp(-1)*min(1,sqrt(Theta))
follows from its positive integral representation, integrated over
t<=min(1,sqrt(Theta)), since cosh(t)-1<=t^2 and cosh(2t)>=1.
All |j_{Q,U,V}| <= j_I and thermal |alpha_{Q,U,V}| <= alpha_I.
Use the Planck function as in the engine (conservative relative to RJ).

The analytical inequalities are not interval-arithmetic certified in this
binary64 implementation; retain a generous margin in interpretations,
explicitly record unsupported states. Local coefficient bounds do NOT
certify the cumulative ray integral, especially for nonzero Faraday terms.
"""
import math
from scipy.special import logsumexp

E = 4.80320471257e-10
ME = 9.1093837139e-28
C_LIGHT = 2.99792458e10
H = 6.62607015e-27
G_SPLIT = 8.
THERMAL_FRACTION = .9


def _log_moment(power, scale):
    # Integral_1^infty gamma^power exp(-(gamma-1)/scale) dgamma.
    return float(logsumexp([
        math.log(math.comb(power, k) * math.factorial(k)) +
        (k+1)*math.log(scale) for k in range(power+1)
    ]))


def _log_polynomial_moment(scale, ratio, cosine):
    return float(logsumexp([
        math.log(2.)+math.log(ratio)+math.log(cosine)+_log_moment(3, scale),
        _log_moment(2, scale)
    ]))


def log_bounds(theta, ratio, cosine, frequency_hz, density_cm3):
    """Return natural-log CGS bounds for j_I and alpha_I (research only).

    Restrict to finite well-dispersed classical states, non-axis/non-equator
    pitch; no special treatment of unsupported regimes or arbitrary zero.
    """
    theta, ratio, cosine, nu, ne = map(float, (theta, ratio, cosine, frequency_hz, density_cm3))
    if not all(math.isfinite(v) for v in (theta, ratio, cosine, nu, ne)):
        raise ValueError("nonfinite state")
    co = abs(cosine)
    if not (0 < theta <= 100 and 1 <= ratio <= 1e13 and
            0.01 <= co <= .99 and nu > 0 and ne > 0):
        raise ValueError("outside research diagnostic domain")
    if theta < .001:
        raise ValueError("outside research diagnostic temperature range")
    plasma_frequency = math.sqrt(ne)*E/math.sqrt(math.pi*ME)
    x = H*nu/(theta*ME*C_LIGHT**2)
    if nu/plasma_frequency < 100 or not 0 < x <= .001:
        raise ValueError("weak-dispersion/classical regime not established")
    si = math.sqrt((1-co)*(1+co))
    corr = 2*co*co/(3*si*si)
    d1 = 2*ratio/(3*si)/(1+corr)**2
    d2 = 2*ratio/(3*si)/(1+corr/G_SPLIT**2)**2
    gmin = max(G_SPLIT, (2*d2*theta/THERMAL_FRACTION)**(1/3))
    minimum = (THERMAL_FRACTION*(gmin-1)/theta + d2/gmin**2)
    low = -d1/G_SPLIT**2 + _log_polynomial_moment(theta, ratio, co)
    high = -minimum + _log_polynomial_moment(theta/(1-THERMAL_FRACTION), ratio, co)
    log_normalizer_lower = -1 + min(0., math.log(theta)/2)
    log_kernel_prefactor = math.log(2.)+2*(math.log1p(co)-math.log(si))
    log_j = (math.log(math.pi)+2*math.log(E)+math.log(nu)+math.log(ne)
             -math.log(C_LIGHT)-math.log(co)-math.log(theta)-log_normalizer_lower
             +log_kernel_prefactor+float(logsumexp([low, high])))
    log_planck = math.log(2*H)+3*math.log(nu)-2*math.log(C_LIGHT)-math.log(math.expm1(x))
    return log_j, log_j-log_planck


def density_from_plasma_frequency_ratio(nu, nu_over_plasma):
    """Scale a state with fixed nu/nu_p to an explicit comoving frequency."""
    return (nu/nu_over_plasma)**2*math.pi*ME/E**2
