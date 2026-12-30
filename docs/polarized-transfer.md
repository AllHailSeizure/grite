# Full-Stokes transfer (M2)

The constant-coefficient slab is a separate entry point; the scalar GRRT path
is unchanged. Use a single fixed, oriented screen basis and comoving cgs
units. The coefficients are four emissivities j (intensity per cm), four absorptivities alpha and three rotativities rho (both inverse cm), indexed by Stokes order I,Q,U,V (rho has only Q,U,V). The convention is equation 1 of
[Prather et al. 2023](https://arxiv.org/abs/2303.12004): dS/ds = j - K S,
where s goes from the source to the observer. Positive rho_V rotates +Q
toward +U; positive rho_Q rotates +U toward +V. Changing basis by psi
rotates Q,U by -2 psi; I,V are unchanged.

The native algorithm exponentiates the augmented [ -K, j ; 0,0 ] system by
scaling/squaring of a Taylor series, without inverting a potentially singular
K or restricting the step to optically thin conditions. It rejects
nonfinite inputs and coefficient-depth products beyond its numerical domain.
For pure dichroism or pure Faraday mixing (scalar absorption allowed), analytic modes preserve extremely attenuated signals and large rotation angles. The noncommuting path rejects integrated dichroism >12 or integrated Faraday depth >10000 rather than accept ill-conditioned dense propagation. The commuting Faraday phase is bounded at 1e8 radians. It does not clip optical depth or Stokes parameters. Physical mode requires
the incident and emissivity Stokes cone and passive absorption
alpha_I >= norm(alpha_Q,alpha_U,alpha_V); formal-benchmark mode is only
for synthetic mathematical tests. Both rows of Prather et al. Table 1
contain deliberately nonphysical coefficients (one dichroism greater than
total absorption, the other polarization emission without intensity).
Their equations are verified separately from physical plasma checks.

```sh
grite polarized-slab --j-i 2 --alpha-i 3 --path-cm 0.6
grite polarized-slab --j-i 0 --alpha-i 0 --rho-v 2 --incident-i 1 --incident-q 1 --path-cm 0.5
grite polarized-slab --domain formal-benchmark --j-i 2 --j-q 1 --alpha-i 1 --alpha-q 1.2 --path-cm 1
```

Optional validation compares with SciPy's independently implemented matrix
exponential and closed-form scalar, dichroism and Faraday solutions. No
claim of full polarized ray imaging or astrophysical coefficients follows
from the slab verification.

## Polarization screen transport

The two screen vectors are transported alongside the null Hamiltonian ray in Cartesian Kerr-Schild coordinates using the Levi-Civita connection. The observer-to-source traversal reverses the affine derivative, not the physical photon momentum. The e1 axis is the observer's projected azimuthal axis and e2 completes a right-handed screen with the photon propagation direction. A fluid-frame gauge transform adds only a multiple of the null momentum. It changes neither the physical polarization nor the screen orientation. No intermediate renormalization or hidden rotation is performed; excessive Gram or momentum orthogonality drift is an explicit failure. This is finite affine transport, not a claim of an asymptotic polarization tail.

## Thermal polarized coefficient fit (provisional)

This explicitly named fit uses [Marszewski et al. 2021](https://arxiv.org/abs/2108.10359), Eqs. 30-37. It preserves GRITE's strict scalar Stokes-I route, uses the published ratios for Q/I and V/I, enforces Kirchhoff's law by the same scalar normalization, and computes both Faraday terms with separate modified-Bessel factors. The provisional engineering domain is 3 <= theta_e <= 100, 100 <= nu/nu_c <= 1e6, sin(pitch) >= 0.3, nu/nu_p >= 100, and X=4.5*(nu/nu_c)/(sin(pitch)*theta_e^2) >= 20, inside the weakly dispersive, thermal regime. This is a guard, **not a new independently validated accuracy region**. Out-of-domain nonvacuum cells fail explicitly; zero density or field is the zero-coefficient limit. No cold fallback or nonthermal model is substituted.

The IEEE/IAU circular sign follows the positive V fit for positive signed cos(pitch), consistent with the authors' explicitly corrected [numerical harmonic integrand](https://github.com/AFD-Illinois/symphony/blob/a869c6bc2ee31ce5e211f8d201523c6c8f0c87c9/src/integrator/integrands.c). The minus sign printed in Appendix A2 conflicts with that implementation and the paper's Eq. 30; this is documented in issue #28, not inferred from image orientation. The fit basis e1 is along the magnetic projection (hence negative Q emissivity); coefficients rotate once into the transported screen.

Independent SciPy evaluation of the published fit is distinct from numerical magnetobremsstrahlung and susceptibility-integral verification. The [direct susceptibility diagnostic and known conversion-sign failure](polarized-thermal-validation.md) explain why X<20 is rejected. An unresolved physics accuracy/domain check remains open as #28; the CLI identifies the coefficient model as provisional.

    grite polarized-coefficients --nu-hz 2.3e11 --n-e 1e5 --theta-e 10 --b-gauss 30 --cos-pitch 0.5

## Polarized imaging (provisional)

The separate polarized ray entry point traces the null ray and screen toward the source, resolves the radial emitting boundaries, then traverses its dense history backward in array order, applying the polarized transfer solution in the physical source-to-observer direction. The covariant transfer is evaluated in the invariant Stokes scaled by the fixed observer frequency cubed: observer-specific intensity. In a comoving path ds=nu_em*d(lambda_CGS), the local absorption and Faraday terms retain their original units and observer source is (nu_obs/nu_em)^3*j_em. This mathematically equivalent scaling prevents unnecessary underflow/overflow from separately dividing and multiplying by absolute frequency powers. Numerical range failures are explicit. The scalar optical-depth cutoff is not used, because low-dichroism modes may remain transmissive even when total optical depth is large. Nonconvergence, unresolved rays and unsupported nonvacuum thermal states fail without partial image output. Refine max-step and n-sub separately before interpreting an image.

The manufactured flat ray with rear-shell polarized emission and foreground Faraday rotation measures the transfer ordering; reversing the ordering would produce zero U. A scalar absorbing shell and one/two-worker parity are additional controls. Native RIAF and KHARMA-compatible portable snapshots are exposed as polarized-riaf and polarized-grmhd, with the same model options as their unpolarized commands except --tau-cut is unsupported and --max-step controls maximum affine spacing. The returned Stokes pixels retain physical cgs units and camera basis, not detector response or observational normalization. The provisional coefficient domain remains a strict guard, and a real KHARMA render or matched EHT benchmark is not established merely by adding these entry points.

## Polarized thin disk
The separate thin-disc benchmark uses the Page-Thorne radial flux with
zero torque at the ISCO, computed by converged quadrature of the circular
orbit conserved-energy/angular-momentum integral (verified against its
analytic Schwarzschild reduction). The atmosphere is the Chandrasekhar
Table 24 limb-darkening and linear polarization data, with hardening factor
1.8 by default and no circular polarization. The disk boundary is the first
equatorial hit within the stable annulus; subsequent vacuum transport preserves
Stokes V=0. The accretion-rate fraction is explicitly relative to L_Edd/c^2,
not an assumed efficiency. The library/CLI returns incident intensities without
instrument or distance normalization. The frozen 80x80 configuration and sky orientation have been independently compared with pinned ipole; see [the benchmark report](polarized-thin-disc-benchmark.md). The native SANE benchmark is still open.

    grite polarized-thin-disc --size 8
