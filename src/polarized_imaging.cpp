#include "simularity/polarized_imaging.hpp"
#include "simularity/polarized_synchrotron.hpp"
#include "simularity/transfer_units.hpp"
#include "simularity/riaf.hpp"
#include "simularity/grmhd.hpp"
#include "simularity/batch.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace simularity {
namespace {

void validate(const Geometry& g,const PolarizedImageOptions& o,const PolarizedRayState& initial) {
    require_finite({o.r_g_cm,o.nu_obs_hz,o.r_stop,o.r_escape,o.lam_max,o.max_step,o.rtol,o.atol});
    if(o.r_g_cm<=0||o.nu_obs_hz<=0||o.r_stop<0||o.r_escape<=o.r_stop||
       o.lam_max<=0||o.max_step<=0||o.rtol<=0||o.atol<=0||o.n_sub<1||o.n_sub>1024)
        throw std::invalid_argument("invalid polarized image options");
    if((!g.flat()&&o.r_stop<=g.outer_horizon()) ||
       kerr_radius_of(g,initial.ray)<=o.r_stop ||
       kerr_radius_of(g,initial.ray)>=o.r_escape)
        throw std::invalid_argument("polarized ray must start strictly between exterior stopping boundaries");
    if(o.r_emit && (!std::isfinite(*o.r_emit)||*o.r_emit<=o.r_stop||*o.r_emit>o.r_escape))
        throw std::invalid_argument("invalid polarized emission boundary");
    if(o.r_emit_inner && (!std::isfinite(*o.r_emit_inner)||*o.r_emit_inner<o.r_stop||
        *o.r_emit_inner>=o.r_emit.value_or(o.r_escape)))
        throw std::invalid_argument("invalid polarized inner emission boundary");
}
EventSpec radial_event(const Geometry& g,double radius,double direction,
                       const std::string& name,bool terminal){
    EventSpec e;
    e.name=name;e.direction=direction;e.terminal=terminal;e.scan_dense=true;
    e.fn=[g,radius](double,const double* y){return kerr_radius_of(g,HamiltonianState::from_array(y))-radius;};
    return e;
}

}  // namespace

PolarizedRayResult integrate_polarized_ray(const Geometry& g,const PolarizedRayState& start,
    const PolarizedSampler& sampler,const PolarizedImageOptions& o){
    validate(g,o,start);
    Dop853Options dop;dop.rtol=o.rtol;dop.atol=o.atol;dop.t_bound=o.lam_max;
    dop.max_step=o.max_step;dop.dense_output=true;dop.emit_initial=true;
    std::vector<EventSpec> events;
    if(!g.flat())events.push_back(radial_event(g,o.r_stop,-1.,"capture",true));
    events.push_back(radial_event(g,o.r_escape,1.,"escape",true));
    if(o.r_emit && *o.r_emit<o.r_escape)events.push_back(radial_event(g,*o.r_emit,0.,"emit_outer",false));
    if(o.r_emit_inner && *o.r_emit_inner>o.r_stop)events.push_back(radial_event(g,*o.r_emit_inner,0.,"emit_inner",false));
    const auto solution=integrate_polarization_segment(g,start,0.,dop,true,events);
    if(!solution.success || (solution.event!="capture"&&solution.event!="escape"))
        throw std::runtime_error("unresolved polarized geodesic: "+solution.failure);
    if(solution.interpolants.size()+1!=solution.t_history.size())
        throw std::runtime_error("polarized geodesic dense history unavailable");
    // Split the dense intervals on resolved emitting-boundary events.
    // Physical source-to-observer propagation applies the time-reversed
    // ordering of the sampled slab maps; multiplication is noncommuting.
    std::vector<double> boundary_times;
    for(const auto& root:solution.roots)
        if(root.name=="emit_outer"||root.name=="emit_inner")boundary_times.push_back(root.t);
    std::sort(boundary_times.begin(),boundary_times.end());
    const double dlam_scale=affine_step_cgs(1.,o.r_g_cm,g.M>0?g.M:1.,o.nu_obs_hz);
    if(!std::isfinite(dlam_scale)||dlam_scale<=0.)
        throw std::runtime_error("invalid polarized affine physical scale");
    Vec4 invariant{};
    PolarizedRayResult result;
    result.stop=solution.event;
    for(std::size_t index=solution.interpolants.size();index>0;--index){
        const auto& dense=solution.interpolants[index-1];
        const double t0=solution.t_history[index-1],t1=solution.t_history[index];
        std::vector<double> split{t0};
        for(auto it=std::upper_bound(boundary_times.begin(),boundary_times.end(),t0);
            it!=boundary_times.end()&&*it<t1;++it)
            if(*it>split.back())split.push_back(*it);
        split.push_back(t1);
        for(std::size_t j=split.size()-1;j>0;--j){
            for(int sub=o.n_sub;sub>0;--sub){
                const double a=split[j-1]+(split[j]-split[j-1])*static_cast<double>(sub-1)/o.n_sub;
                const double b=split[j-1]+(split[j]-split[j-1])*static_cast<double>(sub)/o.n_sub;
                if(b<=a)throw std::runtime_error("unresolved polarized transfer substep");
                double y[16];dense.evaluate(a+.5*(b-a),y);
                const auto state=PolarizedRayState::from_array(y);
                const double r=kerr_radius_of(g,state.ray);
                if((o.r_emit&&r>*o.r_emit)||(o.r_emit_inner&&r<*o.r_emit_inner))continue;
                auto sample=sampler(state,o.nu_obs_hz);
                const double nu=sample.nu_em_hz;
                if(!std::isfinite(nu)||nu<=0.)throw std::runtime_error("invalid polarized plasma frequency");
                // I/nu^3, j/nu^2 and nu*(alpha,rho) invariant transport scalings.
                auto c=sample.coefficients;
                for(int i=0;i<4;++i){c.j[i]/=nu;c.j[i]/=nu;c.alpha[i]*=nu;}
                for(double& v:c.rho)v*=nu;
                const double dl=(b-a)*dlam_scale;
                invariant=integrate_polarized_slab(c,dl,invariant);
                result.optical_depth_I+=c.alpha[0]*dl;
                ++result.transfer_steps;
                if(!std::isfinite(result.optical_depth_I))throw std::runtime_error("nonfinite polarized optical depth");
            }
        }
    }
    for(int i=0;i<4;++i){
        result.stokes_nu_cgs[i]=invariant[i]*o.nu_obs_hz*o.nu_obs_hz*o.nu_obs_hz;
        if(!std::isfinite(result.stokes_nu_cgs[i]))throw std::runtime_error("nonfinite Stokes image");
    }
    return result;
}

std::vector<PolarizedRayResult> integrate_polarized_camera_batch(const CartesianObserver& camera,
    const std::vector<std::pair<double,double>>& pixels,const PolarizedSampler& sampler,
    const PolarizedImageOptions& options,int workers){
    require_workers(workers);
    std::vector<PolarizedRayResult> results(pixels.size());
    parallel_for(pixels.size(),workers,[&](std::size_t i){
        const auto [x,y]=pixels[i];
        const double norm=std::hypot(1.,x,y);
        if(!std::isfinite(norm))throw std::invalid_argument("nonfinite polarized pixel");
        const Vec3 look{-1./norm,-y/norm,x/norm};
        results[i]=integrate_polarized_ray(camera.geometry,launch_polarized_ray(camera,look),sampler,options);
    });
    return results;
}

PolarizedSampler thermal_polarized_sampler(const Geometry& g,const TransferMedium& medium){
    const auto match=[&](const Geometry& other){
        if(g.M!=other.M||g.a!=other.a||g.charge!=other.charge)
            throw std::invalid_argument("polarized medium and propagation geometry do not match");
    };
    if(const auto* riaf=dynamic_cast<const RiafMedium*>(&medium)){
        match(riaf->plasma.geometry);match(riaf->emission.geometry);
        if(riaf->kappa_emission)throw std::invalid_argument("nonthermal polarized RIAF unsupported");
    }else if(const auto* grmhd=dynamic_cast<const GrmhdMedium*>(&medium)){
        match(grmhd->plasma.geometry);match(grmhd->emission.geometry);
        if(grmhd->kappa_emission)throw std::invalid_argument("nonthermal polarized GRMHD unsupported");
    }else throw std::invalid_argument("unsupported thermal polarized medium");
    return [g,&medium](const PolarizedRayState& state,double nu_obs){
        const auto& ray=state.ray;
        const auto fluid=medium.fluid_state(ray.x,ray.y,ray.z);
        if(fluid.n_e==0.)return PolarizedSample{nu_obs,{}};
        const Vec4 cov{ray.p_T,ray.p_x,ray.p_y,ray.p_z};
        const double nu_em=nu_obs*(-dot4(cov,fluid.u_up));
        if(!std::isfinite(nu_em)||nu_em<=0.)throw std::runtime_error("invalid polarized fluid-frame frequency");
        return PolarizedSample{nu_em,polarized_thermal_fit_in_screen(g,state,fluid,nu_em)};
    };
}

}  // namespace simularity
