"""Research-only positive scalar transfer maps on explicitly split affine intervals.

Given nonnegative observer-frame source j and opacity k per geometric affine
unit, (J,tau) is the transfer contribution starting at zero optical depth.
The ordered map composition is (J_a+exp(-tau_a) J_b,tau_a+tau_b). This module
uses nested positive Gauss quadrature for the attenuation and source and an
embedded 2/4-point difference indicator. It allocates a global, not per-panel,
estimated error budget. Indicators are NOT certified error bounds: sampling can
miss narrow features, and a caller must independently resolve material and
stencil transitions and validate convergence. No use in native routing. A separate estimated panel optical-depth cap prevents
embedded rules from both under-resolving a smooth attenuated source.
"""
from dataclasses import dataclass
from functools import lru_cache
import heapq
import math

import numpy as np
from numpy.polynomial.legendre import leggauss


@dataclass(frozen=True)
class TransferMapResult:
    source: float
    tau: float
    estimated_source_error: float
    estimated_tau_error: float
    unique_samples: int
    initial_panels: int
    accepted_panels: int
    maximum_depth: int


def integrate_maps(sample, breakpoints, *, max_panel, rtol, atol_source, atol_tau,
                   max_depth=20, max_panels=50000, max_panel_tau=1.0):
    """Integrate source/opacity on ordered supplied breakpoints.

    sample(t) returns nonnegative finite (j,k) per affine unit. Breakpoints must
    include every known jump/kink, including disjoint material boundaries.
    All intervals are evaluated, even if vacuum. A finite sampled zero is not
    a mathematical guarantee of vacuum. There is no optical-depth clipping;
    users testing cutoff physics must independently handle the cutoff event. The
    estimated panel optical depth must not exceed max_panel_tau before an
    indicator is accepted. This does not bound unseen opacity spikes.
    """
    edges = np.asarray(breakpoints, float)
    controls = (max_panel, rtol, atol_source, atol_tau, max_panel_tau)
    if (edges.ndim != 1 or edges.size < 2 or not np.isfinite(edges).all()
            or not np.all(np.diff(edges) > 0)
            or not all(math.isfinite(x) and x > 0 for x in controls)
            or isinstance(max_depth, bool) or not isinstance(max_depth, int)
            or max_depth < 0 or isinstance(max_panels, bool)
            or not isinstance(max_panels, int) or max_panels < 1):
        raise ValueError("invalid scalar quadrature controls")
    atol = np.array([atol_source, atol_tau])
    rules = {order: leggauss(order) for order in (2, 4)}

    @lru_cache(maxsize=None)
    def checked(t):
        values = np.asarray(sample(float(t)), float)
        if values.shape != (2,) or not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError(f"invalid scalar coefficients at affine {t}")
        return values

    def panel(a, b, order):
        nodes, weights = rules[order]
        half = (b-a)/2
        points = a + half*(1+nodes)
        values = np.asarray([checked(t) for t in points])
        tau = half*np.dot(weights, values[:, 1])
        source = 0.
        for t, w, j in zip(points, weights, values[:, 0]):
            if j == 0:
                continue
            inner = a + (t-a)/2*(1+nodes)
            tau_here = (t-a)/2*np.dot(weights, [checked(q)[1] for q in inner])
            source += w*j*np.exp(-tau_here)
        result = np.array([half*source, tau])
        if not np.isfinite(result).all():
            raise ArithmeticError("nonfinite scalar transfer map")
        return result

    def evaluate(a, b, depth):
        lo, hi = panel(a,b,2), panel(a,b,4)
        return a,b,depth,hi,np.abs(hi-lo),max(lo[1],hi[1])>max_panel_tau

    # Ordered leaf intervals and a priority queue. Priority scaling is fixed
    # from the initial approximations; acceptance uses current total indicators.
    leaves = {}
    serial = 0
    for a,b in zip(edges[:-1],edges[1:]):
        count = max(1,math.ceil((b-a)/max_panel))
        if count > max_panels-serial:
            raise RuntimeError("initial panel budget exceeded")
        grid = np.linspace(a,b,count+1)
        for lo,hi in zip(grid[:-1],grid[1:]):
            if hi <= lo:
                raise ArithmeticError("affine partition cannot advance")
            leaves[serial] = evaluate(lo,hi,0)
            serial += 1
    initial = len(leaves)

    def totals():
        source=tau=source_indicator=tau_indicator=0.
        priority={}
        for i,record in sorted(leaves.items(),key=lambda pair:pair[1][0]):
            a,b,d,v,e,thick=record
            # If e were rigorous local enclosures, the accumulated tau
            # lower bound would be max(0,tau-tau_indicator). The exponential
            # Lipschitz argument yields this attenuated source envelope.
            # Here e is only an embedded pair difference, so this remains
            # an error indicator, not a proof.
            weight=math.exp(-max(0.,tau-tau_indicator))
            contribution=weight*(e[0]+v[0]*tau_indicator)
            source_indicator+=contribution
            priority[i]=(weight*e[0],e[1])
            source+=math.exp(-tau)*v[0]
            tau+=v[1];tau_indicator+=e[1]
        indicators=np.array([source_indicator,tau_indicator])
        vals=np.array([source,tau])
        if not np.isfinite(vals).all() or not np.isfinite(indicators).all():
            raise ArithmeticError("nonfinite composed map or error indicator")
        return vals,indicators,priority

    values,errors,weights=totals()
    scales=np.maximum(values,atol/rtol)
    heap=[]
    thick_count=0
    def put(i, record, weight=None):
        nonlocal thick_count
        leaves[i]=record
        if record[5]:thick_count+=1
        e=record[4] if weight is None else weight
        score=math.inf if record[5] else e[0]/scales[0]+e[1]/scales[1]
        heapq.heappush(heap,(-score,i))
    for i,record in list(leaves.items()):put(i,record,weights[i])
    def refresh(weights):
        heap.clear()
        for i,r in leaves.items():
            e=weights[i]
            score=math.inf if r[5] else e[0]/scales[0]+e[1]/scales[1]
            heap.append((-score,i))
        heapq.heapify(heap)
    iterations=maximum_depth=0
    while True:
        # Refresh full ordered composition periodically. Also check whenever
        # the panel budget is exhausted, rather than reject converged results.
        if (thick_count==0 and iterations%16==0) or len(leaves)>=max_panels:
            values,errors,weights=totals()
            if thick_count==0 and np.all(errors <= atol + rtol*values):
                return TransferMapResult(*map(float,values),*map(float,errors),
                                         checked.cache_info().misses,initial,len(leaves),maximum_depth)
            refresh(weights)
        if len(leaves)>=max_panels:
            raise RuntimeError("global panel budget exceeded")
        _,i=heapq.heappop(heap)
        a,b,d,_,_,was_thick=leaves[i]
        if d>=max_depth:
            # The budget may have been reached since the last periodic check.
            values,errors,weights=totals()
            if thick_count==0 and np.all(errors <= atol + rtol*values):
                return TransferMapResult(*map(float,values),*map(float,errors),
                                         checked.cache_info().misses,initial,len(leaves),maximum_depth)
            raise RuntimeError(f"unresolved scalar panel [{a:.17g},{b:.17g}]")
        leaves.pop(i)
        thick_count-=int(was_thick)
        mid=a+(b-a)/2
        if not a < mid < b:
            raise ArithmeticError("affine subdivision cannot advance")
        for lo,hi in ((a,mid),(mid,b)):
            put(serial,evaluate(lo,hi,d+1));serial+=1
        maximum_depth=max(maximum_depth,d+1)
        iterations+=1
