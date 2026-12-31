#pragma once
// Internal positive scalar transfer quadrature. Callers must independently
// resolve every known material/stencil transition before supplying edges.
// Embedded indicators are estimates, not certified error bounds.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <queue>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace scalar_transfer_map {
struct Coefficients { double j, k; };
struct Controls {
    double max_panel, rtol, atol_source, atol_tau, max_panel_tau;
    std::size_t max_depth, max_panels, max_samples;
};
struct Result {
    double source, tau, estimated_source_error, estimated_tau_error;
    std::size_t unique_samples, initial_panels, accepted_panels, maximum_depth;
};
namespace detail {
inline double nonnegative(double v) {
    if (!std::isfinite(v) || v < 0)
        throw std::runtime_error("invalid or nonfinite scalar transfer arithmetic");
    return v;
}
// Avoid losing a representable attenuated contribution solely because the
// exponential itself underflows or is subnormal.
inline double attenuate(double x,double tau) {
    if (x==0) return 0;
    const double w=std::exp(-tau);
    if (w>=std::numeric_limits<double>::min()) return w*x;
    return std::exp(std::log(x)-tau);
}
inline void validate(std::span<const double> edges, const Controls& c) {
    if (edges.size() < 2 || c.max_panels == 0 || c.max_samples == 0)
        throw std::invalid_argument("invalid scalar quadrature controls");
    for (double x : {c.max_panel, c.rtol, c.atol_source, c.atol_tau, c.max_panel_tau})
        if (!std::isfinite(x) || x <= 0)
            throw std::invalid_argument("invalid scalar quadrature controls");
    for (std::size_t i=0;i<edges.size();++i)
        if (!std::isfinite(edges[i]) ||
            (i && (!std::isfinite(edges[i]-edges[i-1]) || edges[i]<=edges[i-1])))
            throw std::invalid_argument("invalid scalar quadrature edges");
}
struct Map { double source=0, tau=0; };
struct Leaf {
    double hi;
    std::size_t depth;
    Map value, error;
    bool thick;
};
struct Priority {
    bool thick;
    double score, lo;
    bool operator<(const Priority& b) const {
        if (thick != b.thick) return !thick;
        if (score != b.score) return score < b.score;
        return lo > b.lo;
    }
};
template <class Sample>
class Quadrature {
    Sample& sample_;
    const Controls& c_;
    std::unordered_map<double,Coefficients> cache_;
    std::map<double,Leaf> leaves_;
    std::priority_queue<Priority> heap_;
    std::size_t thick_=0;
    double scale_j_=0, scale_tau_=0;

    Coefficients checked(double t) {
        if (auto found=cache_.find(t); found!=cache_.end()) return found->second;
        if (cache_.size()>=c_.max_samples)
            throw std::runtime_error("scalar sample budget exceeded");
        const auto v=sample_(t);
        nonnegative(v.j); nonnegative(v.k);
        cache_.emplace(t,v);
        return v;
    }
    static double point(double a,double b,double n) {
        const double t=a+(b-a)*(.5*(1+n));
        if (!(a<t && t<b))
            throw std::runtime_error("scalar quadrature point not interior");
        return t;
    }
    template<std::size_t N>
    Map panel(double a,double b,const std::array<double,N>& nodes,
              const std::array<double,N>& weights) {
        Map r;
        const double half=(b-a)/2;
        if (!(half>0)) throw std::runtime_error("scalar panel cannot advance");
        for (std::size_t i=0;i<N;++i) {
            const double t=point(a,b,nodes[i]), w=half*weights[i];
            const auto v=checked(t);
            if (!(w>0)) throw std::runtime_error("scalar quadrature weight underflow");
            r.tau=nonnegative(r.tau+w*v.k);
            if (v.j==0) continue;
            double tau_here=0;
            for (std::size_t q=0;q<N;++q) {
                const auto inner=checked(point(a,t,nodes[q]));
                tau_here=nonnegative(tau_here+((t-a)/2*weights[q])*inner.k);
            }
            r.source=nonnegative(r.source+w*attenuate(v.j,tau_here));
        }
        return r;
    }
    Leaf evaluate(double a,double b,std::size_t depth) {
        static constexpr std::array<double,2> n2{-0.57735026918962576451,0.57735026918962576451};
        static constexpr std::array<double,2> w2{1,1};
        static constexpr std::array<double,4> n4{-0.86113631159405257522,-0.33998104358485626480,
                                                0.33998104358485626480,0.86113631159405257522};
        static constexpr std::array<double,4> w4{0.34785484513745385737,0.65214515486254614263,
                                                0.65214515486254614263,0.34785484513745385737};
        const auto low=panel(a,b,n2,w2), high=panel(a,b,n4,w4);
        return {b,depth,high,{std::abs(high.source-low.source),std::abs(high.tau-low.tau)},
                std::max(low.tau,high.tau)>c_.max_panel_tau};
    }
    void push(double lo,const Leaf& l,double weight) {
        // A thick panel always outranks a thin panel, even if its indicator
        // vanishes. Unsplittable thin leaves may be left in place while other
        // error contributions are reduced.
        if (l.thick && l.depth>=c_.max_depth)
            throw std::runtime_error("scalar panel optical-depth limit unresolved");
        if (l.depth<c_.max_depth) {
            const double score=weight*l.error.source/scale_j_+l.error.tau/scale_tau_;
            heap_.push({l.thick,score,lo});
        }
    }
    void insert(double a,double b,std::size_t depth,bool queue) {
        auto l=evaluate(a,b,depth);
        if (!leaves_.emplace(a,l).second)
            throw std::runtime_error("duplicate scalar panel endpoint");
        thick_+=l.thick;
        if (queue) push(a,l,1);
    }
    std::pair<Map,Map> totals(bool refresh) {
        Map v,e;
        if (refresh) heap_={};
        for (const auto& [a,l]:leaves_) {
            // Conditional attenuation envelope if local errors were bounds;
            // here they are embedded differences and remain estimates.
            const double lower_tau=std::max(0.,v.tau-e.tau);
            const double weight=std::exp(-lower_tau);
            e.source=nonnegative(e.source+attenuate(l.error.source,lower_tau)+attenuate(l.value.source,lower_tau)*e.tau);
            if (refresh) push(a,l,weight);
            v.source=nonnegative(v.source+attenuate(l.value.source,v.tau));
            v.tau=nonnegative(v.tau+l.value.tau);
            e.tau=nonnegative(e.tau+l.error.tau);
        }
        return {v,e};
    }
    bool passes(Map v,Map e) const {
        return !thick_ &&
            e.source<=nonnegative(c_.atol_source+c_.rtol*v.source) &&
            e.tau<=nonnegative(c_.atol_tau+c_.rtol*v.tau);
    }
public:
    Quadrature(Sample& sample,const Controls& c):sample_(sample),c_(c){}
    Result run(std::span<const double> edges) {
        validate(edges,c_);
        for (std::size_t i=1;i<edges.size();++i) {
            const double a=edges[i-1],b=edges[i],width=b-a;
            const double requested=std::max(1.,std::ceil(width/c_.max_panel));
            // Refuse impossible counts before conversion to an integer.
            if (!std::isfinite(requested) || requested>=static_cast<double>(std::numeric_limits<std::size_t>::max()) ||
                requested>static_cast<double>(c_.max_panels-leaves_.size()))
                throw std::runtime_error("initial scalar panel budget exceeded");
            const auto count=static_cast<std::size_t>(requested);
            if (count>c_.max_panels-leaves_.size())
                throw std::runtime_error("initial scalar panel budget exceeded");
            double lo=a;
            for (std::size_t j=1;j<=count;++j) {
                const double hi=j==count?b:a+width*(static_cast<double>(j)/static_cast<double>(count));
                if (!(lo<hi)) throw std::runtime_error("scalar partition cannot advance");
                insert(lo,hi,0,false);
                lo=hi;
            }
        }
        const std::size_t initial=leaves_.size();
        auto [v,e]=totals(false);
        scale_j_=std::max({v.source,c_.atol_source/c_.rtol,std::numeric_limits<double>::min()});
        scale_tau_=std::max({v.tau,c_.atol_tau/c_.rtol,std::numeric_limits<double>::min()});
        nonnegative(scale_j_); nonnegative(scale_tau_);
        std::size_t iterations=0,maximum_depth=0;
        for (;;) {
            // Do not repeatedly scan all leaves while resolving thick panels.
            if (iterations==0 || (!thick_ && iterations%16==0) ||
                leaves_.size()>=c_.max_panels || heap_.empty()) {
                auto [value,error]=totals(true);
                if (passes(value,error))
                    return {value.source,value.tau,error.source,error.tau,cache_.size(),
                            initial,leaves_.size(),maximum_depth};
            }
            if (leaves_.size()>=c_.max_panels)
                throw std::runtime_error("global scalar panel budget exceeded");
            if (heap_.empty())
                throw std::runtime_error("scalar quadrature depth exhausted");
            const double a=heap_.top().lo;
            heap_.pop();
            const auto l=leaves_.at(a);
            const double mid=a+(l.hi-a)/2;
            if (!(a<mid && mid<l.hi))
                throw std::runtime_error("scalar subdivision cannot advance");
            leaves_.erase(a);
            thick_-=l.thick;
            insert(a,mid,l.depth+1,true);
            insert(mid,l.hi,l.depth+1,true);
            maximum_depth=std::max(maximum_depth,l.depth+1);
            ++iterations;
        }
    }
};
} // namespace detail

// No cutoff or native tracing/routing is provided here. Coefficients must be
// deterministic, finite, nonnegative observer-frame quantities per affine unit.
template<class Sample>
Result integrate(Sample&& sample,std::span<const double> edges,const Controls& controls) {
    detail::Quadrature<Sample> q(sample,controls);
    return q.run(edges);
}
} // namespace scalar_transfer_map
