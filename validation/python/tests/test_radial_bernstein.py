from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"validation/tools"))
from fractions import Fraction as Q
from radial_bernstein import add,mul,dense_component,radial_polynomial,isolate

def assert_enclosed(result,roots):
    assert not result.unresolved
    assert len(result.roots)==len(roots)
    for interval,root in zip(result.roots,roots):
        assert interval.lo<=root<=interval.hi

def test_flat_double_crossing():
    # x=2u-1, radius=.25; same-sign endpoints, two roots.
    p=radial_polynomial([Q(-1),Q(2)],[Q(0)],[Q(0)],0,Q(1,4))
    assert_enclosed(isolate(p),(Q(3,8),Q(5,8)))

def test_narrow_double_crossing():
    # A physical grazing path whose two crossings lie within 2^-35 of one another.
    center=Q(3,7);width=Q(1,2**36)
    # x=(u-center); threshold width -> two mathematically distinct positive-radius crossings.
    p=radial_polynomial([-center,1],[0],[0],0,width)
    assert_enclosed(isolate(p),(center-width,center+width))

def test_repeated_irrational_tangent_not_skipped():
    # (u²-1/2)^2 has a repeated irrational interior root, sign never changes.
    p=mul([-Q(1,2),0,1],[-Q(1,2),0,1])
    result=isolate(p,bits=18,max_depth=24)
    assert result.unresolved and not result.roots

def test_exact_tangent_endpoint_and_identically_zero():
    # An exact dyadic tangent root retained once.
    p=mul([-Q(1,2),1],[-Q(1,2),1])
    assert_enclosed(isolate(p),(Q(1,2),))
    assert_enclosed(isolate([0,-1,1]),(Q(0),Q(1)))
    assert isolate([0,0]).unresolved[0][2]=="identically_zero"

def test_dense_recurrence_and_fabricated_kerr_radial_crossings():
    # F0=4, all other dense coefficients zero -> x=-2+4u.
    x=dense_component(-2,[4,0,0,0,0,0,0])
    assert x[:2]==[-2,4] and not any(x[2:])
    # z=0 physical Kerr fixed positive radius: rho²=r²+a².
    # 3-4-5 triangle: a=.6, r=.8, rho=1.
    p=radial_polynomial(x,[0],[0],Q(3,5),Q(4,5))
    assert_enclosed(isolate(p),(Q(1,4),Q(3,4)))

def test_budget_fail_closed():
    p=radial_polynomial([-1,2],[Q(1,8)],[0],0,Q(1,4))
    assert isolate(p,max_nodes=1).unresolved
