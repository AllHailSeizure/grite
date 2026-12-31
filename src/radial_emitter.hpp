#pragma once
#include "simularity/dop853.hpp"
#include "radial_monotone_exact.hpp"
namespace simularity::radial_emitter {
struct Plan {
    std::vector<double> roots;
    int side=0; // strict constant sign if nonzero
    std::array<double,3> y{};
    std::array<std::array<double,7>,3> f{};
    double spin=0,radius=0,t0=0,t1=0;
    bool inside(double t)const{
        if(side)return side>0;
        double u=std::clamp((t-t0)/(t1-t0),0.,1.);
        return radial_exact::sign(y,f,spin,radius,u)>=0;
    }
};
inline Plan cuts(const DenseSegment& seg,double spin,double radius,double retained_end) {
    using namespace radial_interval;
    require_ieee();
    if(!(radius>0)||!std::isfinite(radius)||!std::isfinite(seg.t_old)||
       !std::isfinite(seg.t)||!(seg.t>seg.t_old)||!std::isfinite(retained_end)||
       retained_end<seg.t_old||retained_end>seg.t||seg.n<4||
       seg.y_old.size()!=std::size_t(seg.n)||seg.F.size()!=std::size_t(7)*seg.n)
        throw std::invalid_argument("invalid emitting radius or dense interpolant");
    Plan plan;plan.spin=spin;plan.radius=radius;plan.t0=seg.t_old;plan.t1=seg.t;
    auto& y=plan.y;auto& f=plan.f;
    for(int j=0;j<3;++j){
        y[j]=seg.y_old[j+1];for(int k=0;k<7;++k)f[j][k]=seg.F[k*seg.n+j+1];
    }
    // Cheap conservative range across the dense recurrence. It is allowed
    // to overestimate, never exclude a crossing on sampled signs alone.
    std::array<I,3> box;
    for(int j=0;j<3;++j){
        I p;
        for(int k=6;k>=0;--k)p=(p+I(f[j][k]))*I(0,1);
        box[j]=p+I(y[j]);
    }
    I a2=I(spin)*I(spin),r2=I(radius)*I(radius);
    I z2=box[2]*box[2];
    I q=r2*r2+r2*a2+-(r2*(box[0]*box[0]+box[1]*box[1]+z2))+-(a2*z2);
    if(q.sign()==1||q.sign()==-1){plan.side=q.sign();return plan;}
    std::array<P,3> coords{dense_component(y[0],f[0]),dense_component(y[1],f[1]),dense_component(y[2],f[2])};
    auto result=isolate(radial(coords,spin,radius),28,48,10000);
    // Capture can truncate the accepted interpolant. Discard an unresolved
    // region only when its entire normalized interval is strictly beyond
    // the conservative retained endpoint, never when it straddles it.
    double retained_hi=1.;
    if(retained_end<seg.t)retained_hi=std::min(1.,((I(retained_end)+-I(seg.t_old))/(I(seg.t)+-I(seg.t_old))).hi);
    auto relevant=[&](const Result& ans){
        return std::any_of(ans.unresolved.begin(),ans.unresolved.end(),
                           [&](Region q){return q.lo<=retained_hi;});
    };
    if(relevant(result))result=radial_exact::monotone(y,f,spin,radius,50,128);
    if(relevant(result))throw std::runtime_error("emitting radius crossing cannot be resolved");
    auto& roots=plan.roots;
    for(auto region:result.roots){
        if(region.lo>retained_hi)continue;
        double lo=region.lo,hi=region.hi;
        if(!region.exact){
            int left=radial_exact::sign(y,f,spin,radius,lo),right=radial_exact::sign(y,f,spin,radius,hi);
            if(left==0||right==0||left==right)throw std::runtime_error("emitting radius root bracket ambiguous");
            for(int j=0;j<52&&hi-lo>std::ldexp(1.,-52);++j){
                double mid=(lo+hi)*.5;
                int s=radial_exact::sign(y,f,spin,radius,mid);
                if(s==0){lo=hi=mid;break;}
                if(s==left)lo=mid;else hi=mid;
            }
        }
        double t=seg.t_old+(seg.t-seg.t_old)*((lo+hi)*.5);
        if(!roots.empty()&&t<=roots.back())throw std::runtime_error("emitting radius roots not distinguishable in affine coordinates");
        roots.push_back(t);
    }
    if(roots.empty()){
        const double mid=.5*((retained_end-seg.t_old)/(seg.t-seg.t_old));
        plan.side=radial_exact::sign(y,f,spin,radius,mid);
    }
    return plan;
}
}
