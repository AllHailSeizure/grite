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
