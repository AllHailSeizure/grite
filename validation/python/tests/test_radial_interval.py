from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"validation/tools"))
from fractions import Fraction as Q
from random import Random
import math
import pytest
from radial_bernstein import dense_component as exact_dense, radial_polynomial as exact_poly, bernstein as exact_bernstein, isolate as oracle
from radial_interval import I, ZERO, ONE, dense_component, radial_polynomial, bernstein, isolate

def enclosed(iv, exact): return Q(iv.lo)<=exact<=Q(iv.hi)
def covered(result, a, b):
    ranges=[(Q(r.lo),Q(r.hi)) for r in result.roots]+[(Q(l),Q(h)) for l,h,_ in result.unresolved]
    # Exact oracle intervals are tiny; they must be inside the union of
    # reported certified and unresolved regions.
    end=a
    for lo,hi in sorted(ranges):
        if lo<=end<=hi:end=max(end,hi)
    return end>=b

def test_arithmetic_fraction_oracle():
    rng=Random(117)
    vals=[0.,1.,-1.,math.nextafter(0.,1.),1e-300,1e150,-1e150]
    vals.extend(rng.uniform(-1000,1000) for _ in range(250))
    for x,y in zip(vals,vals[::-1]):
        a,b=I.point(x),I.point(y)
        assert enclosed(a+b,Q(x)+Q(y))
        assert enclosed(a*b,Q(x)*Q(y))
    for x,y in [(1.,3.),(-1.,3.),(1.,-3.),(900.,.07)]:
        assert enclosed(I.point(x)/I.point(y),Q(x)/Q(y))

def test_coefficients_contain_exact_polynomial():
    rng=Random(19)
    for _ in range(30):
        inputs=[(rng.uniform(-3,3),[rng.uniform(-1,1) for _ in range(7)]) for _ in range(3)]
        p=[dense_component(*x) for x in inputs];q=[exact_dense(*x) for x in inputs]
        a,r=rng.random(),rng.uniform(.1,5.)
        pc=radial_polynomial(*p,a,r);qc=exact_poly(*q,a,r)
        assert all(enclosed(i,e) for i,e in zip(pc,qc))
        b,exact=bernstein(pc),exact_bernstein(qc)
        assert len(b)==len(exact)
        assert all(enclosed(i,e) for i,e in zip(b,exact))
        res=isolate(pc);ref=oracle(qc)
        assert all(covered(res,t.lo,t.hi) for t in ref.roots)
        for certified in res.roots:
            assert sum(Q(certified.lo)<=t.lo<=t.hi<=Q(certified.hi) for t in ref.roots)==1

def test_double_crossing_and_tangency():
    p=radial_polynomial([I.point(-1.),I.point(2.)],[ZERO],[ZERO],0.,.27)
    r=isolate(p)
    assert not r.unresolved and len(r.roots)==2
    for got,true in zip(r.roots,((Q(1)-Q(.27))/2,(Q(1)+Q(.27))/2)):
        assert Q(got.lo)<=true<=Q(got.hi)
    t=isolate([I.point(.25),I.point(-1.),ONE])
    assert t.unresolved and not t.roots
    assert covered(t,Q(.5),Q(.5))
    assert isolate([ZERO,ZERO]).unresolved
    limited=isolate(p,max_nodes=1)
    assert limited.unresolved and limited.visited<=1

def test_exact_dyadic_root_is_not_dropped():
    r=isolate([I.point(-.25),ONE])
    assert not r.unresolved and len(r.roots)==1
    assert covered(r,Q(.25),Q(.25))

def test_overflow_fails_closed():
    with pytest.raises(ArithmeticError):I.point(1e308)*I.point(2.)

def test_native_fixture_matches_exact_oracle():
    import json
    from generate_radial_cases import generate
    path=Path(__file__).resolve().parent.parent/"fixtures"
    fixture=path/"radial-dense-fixture.json"
    assert generate(fixture)==(path/"radial-native-cases.txt").read_text(encoding="utf-8")
    report=json.loads(fixture.read_text())
    assert report["snapshot_sha256"]=="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
    assert report["ray"]==[22,24]
    assert report["null"]<3e-11
    counts=[]
    for row in report["records"]:
        y,f=row["dense_y_old"],row["dense_F"]
        a,r=row["spin"],row["threshold"]
        ref=oracle(exact_poly(*[exact_dense(y[j],[v[j] for v in f]) for j in range(3)],a,r))
        result=isolate(radial_polynomial(*[dense_component(y[j],[v[j] for v in f]) for j in range(3)],a,r))
        assert not result.unresolved and len(result.roots)==2
        assert len(ref.roots)==2 and not ref.unresolved
        for root,exact,stored in zip(result.roots,ref.roots,row["exact_normalized_root_intervals"]):
            assert [exact.lo,exact.hi]==[Q(s) for s in stored]
            assert Q(root.lo)<=exact.lo<=exact.hi<=Q(root.hi)
        # Re-evaluate the exact mathematical polynomial at the 13 sample
        # points rather than merely trusting the report's scan count.
        power=exact_poly(*[exact_dense(y[j],[v[j] for v in f]) for j in range(3)],a,r)
        samples=[sum(c*Q(i,12)**k for k,c in enumerate(power)) for i in range(13)]
        scan=sum(a*b<0 for a,b in zip(samples[:-1],samples[1:]))
        assert scan==row["native_sample_12_sign_crossings"]
        counts.append(scan)
    assert counts==[2,0]

def test_exact_dyadic_sign_fixture_matches_rational_oracle():
    from generate_dyadic_sign_cases import generate
    path=Path(__file__).resolve().parent.parent/"fixtures"
    assert generate(path/"radial-emitter-endpoints.json")==(
        path/"radial-dyadic-signs.txt").read_text(encoding="utf-8")
