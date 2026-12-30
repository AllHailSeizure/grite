"""Independent Kerr screen transport oracle: complex-step metric derivatives.

Metric from Cartesian Kerr-Schild algebra, independent scipy solve_ivp.
No GRITE metric derivative, Hamiltonian RHS, or transport implementation is
called when calculating the reference.
"""
import numpy as np
import pytest
from scipy.integrate import solve_ivp
native=pytest.importorskip("grite_reference.ks._native")

def metric(x,m,a):
    X,Y,Z=x
    s=X*X+Y*Y+Z*Z-a*a
    r2=(s+np.sqrt(s*s+4*a*a*Z*Z))/2
    r=np.sqrt(r2)
    ell=np.array([1,(r*X+a*Y)/(r2+a*a),(r*Y-a*X)/(r2+a*a), Z/r])
    return np.diag([-1,1,1,1])+2*m*r**3/(r**4+a*a*Z*Z)*np.outer(ell,ell)

def rhs(t,y,m,a):
    x=y[1:4]
    g=metric(x,m,a)
    gi=np.linalg.inv(g)
    dg=np.zeros((4,4,4))
    for i in range(3):
        xc=x.astype(complex)
        xc[i]+=1e-24j
        dg[i+1]=metric(xc,m,a).imag/1e-24
    k=gi@y[4:8]
    # Covariant momenta: dp_a/dlambda = 0.5 k^b k^c dg_a,bc
    p_dot=.5*np.einsum("abc,b,c->a",dg,k,k)
    # Explicit index construction avoids dependence on tensor permutation shortcuts.
    gamma=np.zeros((4,4,4))
    for mu in range(4):
        for i in range(4):
            for j in range(4):
                gamma[mu,i,j]=.5*sum(gi[mu,n]*(dg[i,n,j]+dg[j,n,i]-dg[n,i,j]) for n in range(4))
    return -np.r_[k,p_dot,-np.einsum("mab,a,b->m",gamma,k,y[8:12]),
                  -np.einsum("mab,a,b->m",gamma,k,y[12:16])]

@pytest.mark.parametrize("a,theta,look",[(0.,np.pi/2,[-.96,.2,.2]),(.94,.7,[-.95,.2,.24]),(-.75,0.,[-.91,.3,.28]),(.94,2.1,[-.94,-.3,.16])])
def test_transport(a,theta,look):
    look=np.array(look);look/=np.linalg.norm(look)
    seed,got=native.transport_polarization(1.,a,12.,theta,.3,look,4.,1e-11,1e-13)
    expected=solve_ivp(rhs,(0.,4.),seed,args=(1.,a),rtol=2.3e-14,atol=1e-15,method="DOP853")
    assert expected.success
    np.testing.assert_allclose(got,expected.y[:,-1],rtol=2e-9,atol=5e-10)
    g=metric(np.asarray(got)[1:4],1.,a)
    screen=np.asarray(got)[8:].reshape(2,4)
    np.testing.assert_allclose(screen@g@screen.T,np.eye(2),atol=2e-10)
    np.testing.assert_allclose(screen@np.asarray(got)[4:8],np.zeros(2),atol=2e-10)
