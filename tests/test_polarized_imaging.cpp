#include "simularity/polarized_imaging.hpp"
#include <cmath>
#include <stdexcept>
#include <iostream>

using namespace simularity;
namespace{
void cmp(const Vec4& a,const Vec4& b,double tol){
    for(int i=0;i<4;++i)if(!std::isfinite(a[i])||std::abs(a[i]-b[i])>tol){
        std::cerr<<"Stokes "<<i<<" got "<<a[i]<<" expected "<<b[i]<<'\n';
        throw std::runtime_error("polarized manufactured ray mismatch");
    }
}
}
int main(){
    const auto cam=CartesianObserver::from_bl(0,0,5,std::acos(0.),0);
    PolarizedImageOptions o;
    o.nu_obs_hz=1.;o.r_g_cm=1.;o.r_escape=6.;o.r_stop=0.;o.r_emit=3.;o.r_emit_inner=2.;
    o.lam_max=20.;o.max_step=.2;o.n_sub=2;
    const auto state=launch_polarized_ray(cam,{-1.,0.,0.});
    // Rear shell emits Q, foreground shell rotates it; mapping the
    // slabs in the wrong order leaves U=0. Shells are each exactly 1 cm.
    const PolarizedSampler sample=[](const PolarizedRayState& state,double nu){
        if(state.ray.x<0)return PolarizedSample{nu,{{1,1,0,0},{},{}}};
        return PolarizedSample{nu,{{},{},{0,0,1}}};
    };
    auto result=integrate_polarized_ray(cam.geometry,state,sample,o);
    if(result.stop!="escape")throw std::runtime_error("flat manufactured path failed");
    cmp(result.stokes_nu_cgs,{1,std::cos(1.),std::sin(1.),0},1e-9);
    o.max_step=.1;o.n_sub=4;
    cmp(integrate_polarized_ray(cam.geometry,state,sample,o).stokes_nu_cgs,result.stokes_nu_cgs,1e-9);
    const PolarizedSampler scalar=[](const PolarizedRayState&,double nu){return PolarizedSample{nu,{{2,0,0,0},{.5,0,0,0},{}}};};
    const auto scalar_result=integrate_polarized_ray(cam.geometry,state,scalar,o);
    cmp(scalar_result.stokes_nu_cgs,{4*(-std::expm1(-1.)),0,0,0},1e-9);
    if(std::abs(scalar_result.optical_depth_I-1.)>1e-9)throw std::runtime_error("scalar opacity mismatch");
    const std::vector<std::pair<double,double>> pixels{{0,0},{.05,0},{.05,.05},{0,.05}};
    const auto one=integrate_polarized_camera_batch(cam,pixels,scalar,o,1);
    const auto two=integrate_polarized_camera_batch(cam,pixels,scalar,o,2);
    for(std::size_t i=0;i<one.size();++i)cmp(one[i].stokes_nu_cgs,two[i].stokes_nu_cgs,0);
}
