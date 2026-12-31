#pragma once
// Bounded, outward-rounded elementary functions for strict binary64 research.
// Uses explicit positive/alternating series remainder bounds, not an assumed
// ulp quality of libm transcendental functions. No general-purpose domain.
#include "radial_interval.hpp"
#include <numbers>
#include <array>
namespace interval_elementary {
using radial_interval::I;
using radial_interval::down;
using radial_interval::up;
inline I sub(I a,I b){return a+(-b);}
inline I abs_range(I a){
    return I(a.lo<=0&&a.hi>=0?0.:std::min(std::abs(a.lo),std::abs(a.hi)),
             std::max(std::abs(a.lo),std::abs(a.hi)));
}
inline I square(I a){
    auto x=abs_range(a);double lo=x.lo==0?0.:down(x.lo*x.lo),hi=x.hi==0?0.:up(x.hi*x.hi);
    return I(std::max(0.,lo),hi);
}
inline I sqrt(I a){
    if(a.lo<0)throw std::domain_error("negative interval square root");
    double l=a.lo==0?0.:std::max(0.,down(std::sqrt(a.lo)));
    double h=a.hi==0?0.:up(std::sqrt(a.hi));
    // Do not rely on libm sqrt rounding: establish endpoint inequalities
    // with the outward product, or expand a bounded number of ulps.
    for(int i=0;i<8&&l>0&&square(I(l)).hi>a.lo;++i)l=std::max(0.,down(l));
    for(int i=0;i<8&&square(I(h)).lo<a.hi;++i)h=up(h);
    if(square(I(l)).hi>a.lo||square(I(h)).lo<a.hi)
        throw std::domain_error("square root enclosure could not be verified");
    return I(l,h);
}
inline I pi(){return I(0x1.921fb54442d18p+1,0x1.921fb54442d19p+1);}
inline I halfpi(){static const I value=[](){radial_interval::require_ieee();return pi()*I(.5);}();return value;}
inline I quarterpi(){static const I value=[](){radial_interval::require_ieee();return pi()*I(.25);}();return value;}
inline I log_series(I w){
    if(w.lo<0||w.hi>0.334)throw std::domain_error("log series outside bounded domain");
    I w2=square(w),term=w,total;
    for(int k=0;k<24;++k){total=total+term/I(2*k+1);term=term*w2;}
    I rem=(I(2)*term)/(I(49)*sub(I(1),w2));
    return I(2)*total+I(0,rem.hi);
}
inline I log_positive(double x){
    if(!(x>0)||!std::isfinite(x))throw std::domain_error("log domain");
    int e;double m=std::frexp(x,&e)*2.;--e;
    I w=sub(I(m),I(1))/(I(m)+I(1));
    // w is nonnegative mathematically for exact m >= 1. Exact zero special.
    if(m==1.)w=I(0);
    static const I log2=log_series(I(1)/I(3));
    return log_series(w)+I(e)*log2;
}
inline I log(I a){return I(log_positive(a.lo).lo,log_positive(a.hi).hi);}
inline I exp_pos(double x){
    if(x<0||x>1)throw std::domain_error("exp series bounded to [0,1]");
    I term(1),s(1);
    for(int k=1;k<=24;++k){term=(term*I(x))/I(k);s=s+term;}
    I rem=I(3)*term*I(x)/I(25);
    return s+I(0,rem.hi);
}
inline I exp_scalar(double x){return x>=0?exp_pos(x):I(1)/exp_pos(-x);}
inline I exp(I a){return I(exp_scalar(a.lo).lo,exp_scalar(a.hi).hi);}
inline std::pair<I,I> small_sincos(I x){
    if(abs_range(x).hi>.8)throw std::domain_error("trig reduction not in series range");
    I x2=square(x),st=x,ct(1),ss=x,cc(1);
    for(int n=1;n<=12;++n){
        st=-(st*x2/I((2*n)*(2*n+1)));
        ct=-(ct*x2/I((2*n-1)*(2*n)));
        ss=ss+st;cc=cc+ct;
    }
    // Lagrange remainder <= |x|^(N+1)/(N+1)!; next omitted term
    // is a conservative bound for |x| < 1 and alternating magnitudes.
    double es=abs_range(st*x2/I(26*27)).hi;
    double ec=abs_range(ct*x2/I(25*26)).hi;
    return {ss+I(-es,es),cc+I(-ec,ec)};
}
inline const std::array<I,49>& quadrant_boundaries(){
    // Same outward interval construction, cached within strict IEEE mode.
    static const auto value=[](){
        // Never poison a process-wide cache on its first call under a
        // non-admitted floating-point mode. A failed init can be retried.
        radial_interval::require_ieee();
        std::array<I,49> q;
        for(int k=-24;k<=24;++k)q[k+24]=I(k)*halfpi();
        return q;
    }();
    return value;
}
inline std::pair<I,I> sincos_scalar(double x){
    if(!std::isfinite(x)||std::abs(x)>32)throw std::domain_error("trig domain bounded");
    int k=int(std::nearbyint(x/(std::numbers::pi/2)));
    auto [s,c]=small_sincos(sub(I(x),quadrant_boundaries()[k+24]));
    switch((k%4+4)%4){case 0:return {s,c};case 1:return {c,-s};case 2:return {-s,-c};default:return {-c,s};}
}
inline I trig(I x,bool cosine){
    if(std::abs(x.lo)>32||std::abs(x.hi)>32||x.hi-x.lo>=6.28318530717958)return I(-1,1);
    auto [ls,lc]=sincos_scalar(x.lo);auto [rs,rc]=sincos_scalar(x.hi);
    I l=cosine?lc:ls,h=cosine?rc:rs;
    double lo=std::min(l.lo,h.lo),hi=std::max(l.hi,h.hi);
    for(int k=-24;k<=24;++k){
        if(cosine?(k%2!=0):(k%2==0))continue;
        const I& p=quadrant_boundaries()[k+24];
        if(p.hi<x.lo||p.lo>x.hi)continue;
        int q=(k%4+4)%4;
        bool pos=cosine?q==0:q==1;
        if(pos)hi=1;else lo=-1;
    }
    return I(std::max(-1.,lo),std::min(1.,hi));
}
inline I sin(I x){return trig(x,false);}
inline I cos(I x){return trig(x,true);}
inline I atan_small(I x){
    if(abs_range(x).hi>.43)throw std::domain_error("atan series outside reduced domain");
    I x2=square(x),t=x,s=x;
    for(int k=1;k<32;++k){t=-(t*x2);s=s+t/I(2*k+1);}
    double rem=abs_range(t*x2/I(65)).hi;
    return s+I(-rem,rem);
}
inline I atan_unit(I x){
    // x within [0,1], reduce the positive upper part through pi/4.
    if(x.hi<=.4)return atan_small(x);
    if(x.lo>=.4)return quarterpi()+atan_small(sub(x,I(1))/(x+I(1)));
    // In the tiny overlap from reciprocal rounding, split precisely.
    I a=atan_small(I(x.lo,.4)),b=quarterpi()+atan_small(sub(I(.4,x.hi),I(1))/(I(.4,x.hi)+I(1)));
    return I(a.lo,b.hi);
}
inline I atan_scalar(double x){
    if(!std::isfinite(x))throw std::domain_error("atan finite input");
    if(x<0)return -atan_scalar(-x);
    if(x<=1)return atan_unit(I(x));
    return sub(halfpi(),atan_unit(I(1)/I(x)));
}
inline I atan(I x){return I(atan_scalar(x.lo).lo,atan_scalar(x.hi).hi);}
}
