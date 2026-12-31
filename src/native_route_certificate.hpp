#pragma once
// Sufficient approximate-fit route proof on an interval, not a general cold/table solver.
#include "native_sigma_interval.hpp"
#include "simularity/transfer_units.hpp"
namespace route_certificate {
using namespace sigma_interval;
struct Result{bool certified=false;bool vacuum=false;double theta_lower=0,ratio_lower=0,guard_lower=0,source_upper=0,tau_upper=0;bool all_fit=false;};
// Positive mathematical Leung bound; not a certification of the native
// approximate Bessel/libm routine. K2(x) >= 2 exp(-x)/x^2 by its
// positive integral representation, (s^2+2s)^(3/2)>=s^3.
// For y=x_ratio^(1/3), y(y+c)^2 exp(-y) <= 6 for c<2,
// since each y^k exp(-y) has maximum (k/e)^k and e>2.7.
inline I exp_upper(I a){
    if(a.lo<0||a.hi>64)throw std::domain_error("exponential bound outside range");
    int n=std::max(1,int(std::ceil(a.hi))+1);
    return ipow(interval_elementary::exp(a/I(n)),n);
}
// Mathematical sufficient guard for the pinned scalar thermal fit, not
// a native floating-point routing guarantee. Pitch zero is vacuum under
// the thermal model; otherwise omitting -log(sine) gives a lower guard.
inline bool fit_guard(I theta,I ratio,double& guard_lower){
    if(theta.lo<=0||ratio.lo<=0)return false;
    constexpr double tt=1e-12;
    const bool outside=theta.lo>up(.2+tt)||theta.hi<down(.002-tt)||
        ratio.lo>up(20+20*tt)||ratio.hi<down(13-13*tt);
    guard_lower=(interval_elementary::log(theta)+I(.2)*interval_elementary::log(ratio)).lo;
    return outside&&guard_lower>=0;
}
struct Upper{double source,tau;};
inline Upper coefficient_upper(I theta,I ne,I nc,I nu_em,I om,I rg){
    if(theta.lo<=0||ne.lo<0||nc.lo<=0||nu_em.lo<=0||om.lo<=0||rg.lo<0)
        throw std::domain_error("coefficient bound outside positive domain");
    const I pref=interval_elementary::sqrt(I(2))*I(std::numbers::pi)*
        square(I(simularity::kEEsu))/(I(3)*I(simularity::kCCmS));
    // j <= ne pref nc * 6/9 * exp(1/theta), after cancellation of theta^2.
    const I j=ne*pref*nc*(I(6)/I(9))*exp_upper(I(1)/theta);
    const I x=I(simularity::kPlanck)*nu_em/(theta*I(simularity::kMElectronG)*square(I(simularity::kCCmS)));
    // exp(x)-1 <= x exp(x), therefore Bnu >= 2 theta me nu^2 exp(-x).
    const I planck=I(2)*theta*I(simularity::kMElectronG)*square(nu_em)/exp_upper(x);
    return {(j*rg/square(om)).hi,(j*rg*om/planck).hi};
}
inline Result cell(const Context&ctx,const std::array<D,8>&p,Box b,const std::array<I,3>&xyz,
                   const std::array<I,4>&k,double nu,double rg=0){
    D ss=event(ctx,p,b);
    if(ss.v.lo>0)return {true,true,0,0,0};
    if(p[1].v.hi<=0)return {true,true,0,0,0};
    if(p[1].v.lo<=0||p[0].v.lo<=0)return {};
    auto t=ctx.theta(b.x2);
    I th1=(D(-.5)*b.blend*(t.J-t.G)).v;
    I th2=((1-b.blend)*t.Gp+b.blend*t.Jp).v;
    I r=b.r.v,ct=b.ct.v,s2=b.s2.v,a(ctx.c.a),a2=square(a),
      Sigma=square(r)+a2*square(ct),A=I(1)+I(2)*r/Sigma;
    auto transform=[&](int i){
        return std::array<I,3>{r*p[i].v,th1*p[i].v+th2*p[i+1].v,p[i+2].v};
    };
    auto U=transform(2),B=transform(5);
    auto dot=[&](const std::array<I,3>&v,const std::array<I,3>&w){
        return A*sub(v[0],a*s2*v[2])*sub(w[0],a*s2*w[2])+Sigma*v[1]*w[1]+Sigma*s2*v[2]*w[2];
    };
    auto norm=[&](const std::array<I,3>&v){
        return A*square(sub(v[0],a*s2*v[2]))+Sigma*square(v[1])+Sigma*s2*square(v[2]);
    };
    I U2=norm(U),b2=(norm(B)+square(dot(U,B)))/(A*(I(1)+U2));
    if(b2.hi<=0)return {true,true,0,0,0};
    if(b2.lo<=0)return {};
    I beta=I(2)*sub(I(ctx.grid.gamma),I(1))*p[1].v/b2;
    I ratioT=sub(I(ctx.r_high),sub(I(ctx.r_high),I(ctx.r_low))/(I(1)+square(beta)));
    I ge=I(ctx.gamma_e)+I(-1),gp=I(ctx.gamma_p)+I(-1);
    if(ratioT.lo<=0||ge.lo<=0||gp.lo<=0)return {};
    I theta=I(simularity::kMProtonG)/I(simularity::kMElectronG)*ge*gp*p[1].v/(p[0].v*(ge*ratioT+gp));
    if(theta.lo<=0||s2.lo<=0)return {};
    I sine=interval_elementary::sqrt(s2);
    I kr=(k[1]*(r*xyz[0]+a*xyz[1])+k[2]*sub(r*xyz[1],a*xyz[0]))/(square(r)+a2)+k[3]*ct;
    I kth=sub((k[1]*xyz[0]+k[2]*xyz[1])*ct/sine,k[3]*r*sine);
    I kphi=sub(k[2]*xyz[0],k[1]*xyz[1]);
    I ufac=interval_elementary::sqrt((I(1)+U2)/A),ut=ufac*A,ur=sub(U[0],ufac*sub(A,I(1)));
    I om=-(k[0]*ut+kr*ur+kth*U[1]+kphi*U[2]);
    if(om.lo<=0)return {};
    I Bmag=interval_elementary::sqrt(b2)*I(ctx.b_unit);
    I nc=I(simularity::kEEsu)*Bmag/(I(2)*I(std::numbers::pi)*I(simularity::kMElectronG)*I(simularity::kCCmS));
    I ratio=om*I(nu)/nc;
    if(ratio.lo<=0)return {};
    double guard_lower=0;
    const bool fit=fit_guard(theta,ratio,guard_lower);
    Result out{fit,false,theta.lo,ratio.lo,guard_lower};
    out.all_fit=out.certified&&ss.v.hi<0;
    if(rg>0&&out.certified){
        const I ne=p[0].v*I(ctx.rho_unit)/I(simularity::kMProtonG);
        auto upper=coefficient_upper(theta,ne,nc,om*I(nu),om,I(rg));
        out.source_upper=upper.source;
        out.tau_upper=upper.tau;
    }
    return out;
}
inline Result bound(const Context&ctx,const std::array<radial_interval::P,7>& p,
                    double lo,double hi,const simularity::Vec3&mid,double nu,bool clip_domain,double rg=0){
    if(!std::isfinite(nu)||nu<=0||!std::isfinite(rg)||rg<0||
       !std::isfinite(ctx.grid.gamma)||ctx.grid.gamma<=1||
       !std::isfinite(ctx.b_unit)||ctx.b_unit<=0||
       !std::isfinite(ctx.rho_unit)||ctx.rho_unit<=0)
        throw std::invalid_argument("unsupported route certificate controls");
    std::array<radial_interval::P,3> pos{p[0],p[1],p[2]};
    Box b=coordinate_box(ctx,pos,lo,hi,mid);
    double start=ctx.grid.startx[0],stop=ctx.grid.stopx()[0];
    if(b.x1.v.hi<start||b.x1.v.lo>stop)return {true,true,0,0,0};
    const bool clipped=b.x1.v.lo<start||b.x1.v.hi>stop;
    if(clipped){
        if(!clip_domain)throw std::domain_error("radial grid boundary");
        b.x1.v=I(std::max(start,b.x1.v.lo),std::min(stop,b.x1.v.hi));
    }
    auto X=groups(b.x1,ctx.grid.startx[0],ctx.grid.dx[0]);
    auto Y=groups(b.x2,ctx.grid.startx[1],ctx.grid.dx[1]);
    auto Z=azimuth_groups(b.x3,ctx.grid);
    D u(I(lo,hi),I(1));std::array<I,3> xyz;std::array<I,4> k;
    for(int j=0;j<3;++j)xyz[j]=hd(p[j],u).v;
    for(int j=0;j<4;++j)k[j]=hd(p[j+3],u).v;
    Result out{true,true,0,0,0};out.all_fit=!clipped;bool any=false;
    for(auto x:X)for(auto y:Y)for(auto z:Z){
        auto q=cell(ctx,primitive_box(ctx.grid,x,y,z),b,xyz,k,nu,rg);
        out.certified&=q.certified;out.vacuum&=q.vacuum;out.all_fit&=q.all_fit;out.source_upper=std::max(out.source_upper,q.source_upper);out.tau_upper=std::max(out.tau_upper,q.tau_upper);
        if(!q.vacuum){
            if(!any){out.theta_lower=q.theta_lower;out.ratio_lower=q.ratio_lower;out.guard_lower=q.guard_lower;any=true;}
            else {out.theta_lower=std::min(out.theta_lower,q.theta_lower);out.ratio_lower=std::min(out.ratio_lower,q.ratio_lower);out.guard_lower=std::min(out.guard_lower,q.guard_lower);}
        }
    }
    if(X.empty()||Y.empty()||Z.empty())throw std::domain_error("empty stencil");
    return out;
}
}
