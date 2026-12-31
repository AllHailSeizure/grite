#include "native_grid_transitions.hpp"
#include <random>
#include <iostream>
#include <bit>
#include <cstdint>
#include <cfenv>
#include <stdexcept>
using namespace sigma_interval;
using namespace grid_transitions;
using namespace simularity;
void require(bool condition,const char* message){if(!condition)throw std::runtime_error(message);}
bool same(I a,I b){return std::bit_cast<std::uint64_t>(a.lo)==std::bit_cast<std::uint64_t>(b.lo)&&std::bit_cast<std::uint64_t>(a.hi)==std::bit_cast<std::uint64_t>(b.hi);}
bool same(D a,D b){return same(a.v,b.v)&&same(a.d,b.d);}
GrmhdPlasma plasma(double spin){
    GrmhdGrid grid;grid.n1=4;grid.n2=4;grid.n3=8;grid.startx={0.,0.,0.};grid.dx={.4,.25,std::numbers::pi/4};grid.r_in=1.;grid.r_out=std::exp(1.6);
    std::vector<double> data;for(int n=0;n<4*4*8;++n)for(double x:{9.,1.,0.,0.,0.,1.,0.,0.})data.push_back(x);
    grid.bind_owned(std::move(data));
    return GrmhdPlasma(GrmhdCoordinateMap("fmks",spin,.3,0.,0.,.82,14.,.5,1.),std::move(grid),Geometry(1.,spin,0.),6.5e9,3e25,10.,1.,1.,4./3.,std::nullopt,5./3.);
}
int main(){
    radial_interval::require_ieee();
    // The new process-wide caches must not initialize under a bad mode.
    require(std::fesetround(FE_UPWARD)==0,"cannot set wrong-rounding test mode");
    auto rejects=[](auto operation){
        bool rejected=false;
        try{operation();}catch(const std::domain_error&){rejected=true;}
        return rejected;
    };
    const bool half_bad=rejects([]{(void)interval_elementary::halfpi();});
    const bool quarter_bad=rejects([]{(void)interval_elementary::quarterpi();});
    const bool quadrant_bad=rejects([]{(void)interval_elementary::quadrant_boundaries();});
    require(std::fesetround(FE_TONEAREST)==0,"cannot restore strict rounding mode");
    require(half_bad&&quarter_bad&&quadrant_bad,"bad rounding poisoned static cache");
    radial_interval::require_ieee();
    require(same(interval_elementary::halfpi(),pi()*I(.5))&&
            same(interval_elementary::quarterpi(),pi()*I(.25)),"cached pi fractions changed");
    for(int k=-24;k<=24;++k)
        require(same(interval_elementary::quadrant_boundaries()[k+24],I(k)*(pi()*I(.5))),
                "cached quadrant endpoint differs");
    // Deterministic binary64 random inputs, independent of the standard
    // library's uniform_real_distribution implementation.
    std::mt19937_64 rng(15118);
    auto unif=[&](){return 2.*std::ldexp(static_cast<double>(rng()>>11),-53)-1.;};
    int n[4]={0,0,0,0},reject=0;
    for(double spin:{0.,.9375,-.9375}){
        auto pl=plasma(spin);Context ctx(pl);
        const auto theta_equal=[](Theta a,Theta b){return same(a.G,b.G)&&same(a.J,b.J)&&same(a.Gp,b.Gp)&&same(a.Jp,b.Jp);};
        require(theta_equal(ctx.theta_at_zero,ctx.theta(D(0)))&&theta_equal(ctx.theta_at_one,ctx.theta(D(1))),"theta endpoint cache changed");
        for(int i=0;i<400;++i){
            double phi=unif()*2.6,r=3.0+.6*unif(),theta=std::numbers::pi/2+.7*unif();
            auto p=grmhd_ks_spherical_to_cartesian(spin,r,theta,phi);
            // A branch event is admissible only with T<0. Choose a
            // distinct negative-real-axis-side anchor for that event.
            auto branch_p=grmhd_ks_spherical_to_cartesian(spin,r,theta,
                std::copysign(2.1+.5*std::abs(phi)/2.6,phi));
            std::array<std::array<double,7>,3> f{};
            for(int j=0;j<3;++j){f[j][0]=.1*unif();f[j][1]=.01*unif();}
            for(double lo:{0.,.3,.7}){
                double hi=lo+.02;
                for(int k:{0,1,2,3}){
                    Curve opt(ctx,k==3?branch_p:p,f),ref(ctx,k==3?branch_p:p,f);
                    Event e{k==3?2:k,k==3?3:0,0};
                    D expected;
                    try {ref.box(lo,hi);expected=ref.value(lo,hi,e);}
                    catch(const std::domain_error&){++reject;continue;}
                    D actual=opt.value(lo,hi,e);
                    if(!same(expected.v,actual.v)||!same(expected.d,actual.d))throw std::runtime_error("cached component differs from full enclosure");
                    const auto calls=opt.evaluations;
                    require(same(opt.value(lo,hi,e),actual)&&opt.evaluations==calls,"axis cache missed identical request");
                    ++n[k];
                }
            }
        }
    }
    std::cout<<"attempted/admitted counts "<<n[0]<<","<<n[1]<<","<<n[2]<<","<<n[3]<<" rejected "<<reject<<std::endl;
    require(reject==0&&n[0]==3600&&n[1]==3600&&n[2]==3600&&n[3]==3600,
            "reference comparison did not exercise all 14400 events");
    // Partial radial evaluation must never bypass full-box admission by
    // locate(), even if the component formula itself has a finite value.
    auto pl=plasma(0.);Context ctx(pl);
    std::array<std::array<double,7>,3> f{};
    Curve unsupported(ctx,{.8,0.,0.},f);unsupported.max_evaluations=32;
    auto unresolved=locate(unsupported,1.,1e-8);
    require(unresolved.hits.empty()&&!unresolved.unresolved.empty(),"full box failure was bypassed");
    Curve positive_axis(ctx,{3.,0.,0.},f);
    require(rejects([&]{(void)positive_axis.value(0.,.1,Event{2,3,0});}),
            "positive axis misclassified as principal branch");
    Curve exhausted(ctx,{3.,0.,0.},f);exhausted.max_evaluations=0;
    bool limited=false;
    try{(void)exhausted.value(0.,.1,Event{0,0,0});}
    catch(const std::overflow_error&){limited=true;}
    require(limited,"component work budget was bypassed");
    std::cout<<"identical interval endpoints/derivatives radial "<<n[0]<<", polar "<<n[1]<<", azimuth "<<n[2]<<", branch "<<n[3]<<"; full-reference domain rejects "<<reject<<"\n";
}
