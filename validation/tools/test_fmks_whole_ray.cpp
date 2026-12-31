#include "native_adaptive_ray.hpp"

#include <cmath>
#include <bit>
#include <cfenv>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace simularity;
using namespace adaptive_ray_diag;
void require(bool condition,const char* message){if(!condition)throw std::runtime_error(message);}
void close(double got,double ref,double rel,double abs=0){
    require(std::abs(got-ref)<=abs+rel*std::abs(ref),"manufactured whole-ray comparison failed");
}
template<class F> void rejects(F f,const char* msg){
    try{f();}catch(const std::exception& e){
        require(std::string(e.what()).find(msg)!=std::string::npos,e.what());return;
    }
    throw std::runtime_error("expected diagnostic rejection");
}
const double camera=std::exp(1.6);
constexpr double stop=3.,rg=9.6e14,nu=230e9;
GrmhdMedium make_medium(bool vacuum,double camera_radius=camera,bool crossing=false){
    GrmhdGrid grid;
    grid.n1=4;grid.n2=4;grid.n3=8;grid.startx={0.,0.,0.};
    grid.dx={.4,.25,std::numbers::pi/4};grid.r_in=1.;grid.r_out=camera_radius;
    std::vector<double> values;
    for(int i=0;i<4*4*8;++i)
        for(double p:{crossing?22.:9.,3.,0.,0.,0.,crossing?1.:(vacuum?10.:0.),0.,(crossing||vacuum)?0.:.01})values.push_back(p);
    grid.bind_owned(std::move(values));
    return GrmhdMedium(GrmhdPlasma(GrmhdCoordinateMap("fmks",0.,.3,0.,0.,.82,14.,.5,1.),
        std::move(grid),Geometry(1.,0.,0.),6.5e9,3e25,10.,1.,1.,4./3.,std::nullopt,5./3.));
}
std::array<double,8> launch_at(double camera_radius,bool outward_future=true){
    // Independent Schwarzschild ingoing KS radial null covector.
    const double theta=1.3,phi=.3,E=std::sqrt(1-2/camera_radius);
    const Vec3 direction{std::sin(theta)*std::cos(phi),std::sin(theta)*std::sin(phi),std::cos(theta)};
    const double pr=outward_future?E*(1+2/camera_radius)/(1-2/camera_radius):-E;
    return {0.,camera_radius*direction[0],camera_radius*direction[1],camera_radius*direction[2],-E,
            pr*direction[0],pr*direction[1],pr*direction[2]};
}
std::array<double,8> launch(bool outward_future=true){return launch_at(camera,outward_future);}
void check_dense_polynomial_cache(){
    DensePolynomialCache cache(3);
    auto construct=[](std::size_t seed){
        DensePolynomials p;
        for(std::size_t j=0;j<p.size();++j){
            std::array<double,7> f{};
            for(std::size_t k=0;k<f.size();++k)
                f[k]=std::ldexp(double((seed+1)*(j+1)*(k+1)), -int(k+4))*(k%2?-1.:1.);
            p[j]=radial_interval::dense_component(-double(seed+j),f);
        }
        return p;
    };
    cache.store(0,construct(0));
    cache.store(2,construct(2));
    rejects([&]{(void)cache.get(1);},"missing dense polynomial segment");
    rejects([&]{cache.store(0,construct(0));},"invalid dense polynomial cache insertion");
    rejects([&]{cache.store(1,DensePolynomials{});},"invalid dense polynomial cache insertion");
    auto compare=[&](std::size_t i){
        const auto fresh=construct(i);
        const auto& cached=cache.get(i);
        require(&cached==&cache.get(i),"dense segment lookup reconstructs storage");
        for(std::size_t j=0;j<fresh.size();++j){
            require(cached[j].size()==fresh[j].size(),"dense polynomial degree changed");
            for(std::size_t k=0;k<fresh[j].size();++k){
                require(std::bit_cast<std::uint64_t>(cached[j][k].lo)==std::bit_cast<std::uint64_t>(fresh[j][k].lo)
                    &&std::bit_cast<std::uint64_t>(cached[j][k].hi)==std::bit_cast<std::uint64_t>(fresh[j][k].hi),
                    "cached dense coefficient endpoint changed");
            }
        }
    };
    compare(2);compare(0);compare(2); // nonmonotone access across segments
    const int saved=std::fegetround();
    require(std::fesetround(FE_UPWARD)==0,"cannot set floating rounding control");
    bool guarded=false;
    try{(void)cache.get(0);}catch(const std::domain_error&){guarded=true;}
    require(std::fesetround(saved)==0,"cannot restore floating rounding control");
    require(guarded,"cached polynomial lookup skipped IEEE guard");
    compare(0);
}
int main(){
    check_dense_polynomial_cache();
    auto m=make_medium(false),v=make_medium(true);
    const auto state=launch();
    const auto check=validate_static_launch(m.plasma.geometry,state,camera);
    require(check.radius_error<=check.radius_tolerance&&check.normalized_null_residual<1e-13&&
            check.static_frequency_error<1e-13&&check.inward_radial_ratio>0,"static launch guard failed");
    auto scaled=state;for(std::size_t i=4;i<8;++i)scaled[i]*=2;
    rejects([&]{validate_static_launch(m.plasma.geometry,scaled,camera);},"unit static-camera");
    rejects([&]{validate_static_launch(m.plasma.geometry,launch(false),camera);},"camera-inward");
    auto nonnull=state;nonnull[5]+=.1;
    rejects([&]{validate_static_launch(m.plasma.geometry,nonnull,camera);},"not null");
    auto other_radius=state;other_radius[1]+=.01;
    rejects([&]{validate_static_launch(m.plasma.geometry,other_radius,camera);},"camera radius");
    auto vacuum=run(v,state,stop,camera,rg,nu,1e-8,.1,1e-7,1e-11,1e-13,.1);
    const double exact=(camera-stop)/std::sqrt(1-2/camera);
    require(vacuum.stop=="capture"&&vacuum.map.source==0&&vacuum.map.tau==0&&
            vacuum.native_vacuum_samples>0&&vacuum.native_fit_samples==0,"legitimate native sigma vacuum control failed");
    close(vacuum.terminal,exact,2e-9);
    auto coarse=run(m,state,stop,camera,rg,nu,1e-8,.1,1e-7,1e-11,1e-13,.1);
    auto fine=run(m,state,stop,camera,rg,nu,5e-9,.05,1e-8,1e-11,1e-13,.05);
    require(coarse.stop=="capture"&&fine.stop=="capture"&&fine.map.source>0&&
            fine.map.tau>0&&fine.map.tau<25&&fine.native_fit_samples>0,"manufactured emitting ray failed");
    close(fine.terminal,exact,2e-9);
    close(coarse.map.source,fine.map.source,2e-6,1e-14);
    close(coarse.map.tau,fine.map.tau,2e-6,1e-10);
    rejects([&]{run(m,state,stop,camera,rg*26./fine.map.tau,nu,5e-9,.05,1e-8,1e-11,1e-13,.05);},"below-cutoff diagnostic scope");
    // No grid-center/domain crossing on this short ray (camera 4.8,
    // stop 4.6), but the analytic sigma event r=sqrt(22) is crossed.
    // An unrepresentably tight root tolerance must exhaust subdivision,
    // not accept a silently truncated uncertainty window.
    auto crossing=make_medium(false,4.8,true);
    // Isolate a manufactured sigma crossing after a complete grid inventory
    // whose separately bounded work allowance is deliberately exhausted.
    // The former redundant curve.box() inside sigma would throw at an
    // uncached subinterval, regardless of the remaining sigma allowance.
    sigma_interval::Context ctx(crossing.plasma);
    std::array<std::array<double,7>,3> F{}; F[0][0]=-.2;
    grid_transitions::Curve curve(ctx,{4.8,0.,0.},F);
    auto inventory=grid_transitions::locate(curve,1.,1e-8);
    require(inventory.unresolved.empty()&&inventory.hits.empty(),"manufactured sigma path has grid transitions");
    curve.max_evaluations=curve.evaluations;
    std::size_t sigma_evals=0;
    std::vector<std::pair<double,double>> windows;
    locate_sigma_windows(curve,{0.,1.},1e-8,sigma_evals,0,[&](double lo,double hi){windows.emplace_back(lo,hi);});
    const double sigma_root=(4.8-std::sqrt(22.))/.2;
    require(!windows.empty()&&sigma_evals>1&&curve.evaluations==inventory.evaluations,"sigma phase consumed grid allowance or failed to subdivide");
    bool found=false;
    for(auto [lo,hi]:windows){require(hi-lo<=1e-8,"wide synthetic sigma window");found|=lo<=sigma_root&&hi>=sigma_root;}
    require(found,"analytic sigma crossing missing");
    rejects([&]{curve.box(.125,.375);},"grid transition evaluation budget");
    std::size_t exhausted=200000;
    rejects([&]{locate_sigma_windows(curve,{0.,1.},1e-8,exhausted,0,[](double,double){throw std::runtime_error("unexpected window");});},"sigma budget");
    rejects([&]{run(crossing,launch_at(4.8),4.6,4.8,rg,nu,1e-100,.05,1e-7,1e-11,1e-13,.05);},
            "sigma subdivision exhausted");
    std::cout<<"manufactured static-camera ray: source "<<fine.map.source<<" tau "<<fine.map.tau
             <<"; analytic terminal, legitimate vacuum, invalid state and cutoff controls passed\n";
}
