#pragma once
// Experimental selected-route whole-ray diagnostic. Not a production API.
#include "native_grid_transitions.hpp"
#include "native_route_certificate.hpp"
#include "scalar_transfer_map.hpp"
#include "radial_emitter.hpp"
#include "simularity/dop853.hpp"
#include "simularity/hamiltonian.hpp"
#include "simularity/grmhd.hpp"
#include "simularity/transfer_units.hpp"
#include "simularity/synchrotron.hpp"
#include "simularity/thermal_table.hpp"
#include <functional>
#include <sstream>
#include <iomanip>
#include <optional>
namespace adaptive_ray_diag {
using namespace simularity;
// Validate the fixed static, inward-looking camera launch. This is a
// numerical input admission check, not a bound on later geodesic error.
struct LaunchCheck {
    double radius_error, radius_tolerance, normalized_null_residual,
           static_frequency_error, inward_radial_ratio;
};
inline LaunchCheck validate_static_launch(const Geometry& g,const std::array<double,8>& y,double r_obs){
    radial_interval::require_ieee();
    if(g.M!=1||g.charge!=0||!std::isfinite(r_obs)||r_obs<=g.outer_horizon())
        throw std::invalid_argument("unsupported static camera geometry");
    for(double v:y)if(!std::isfinite(v))throw std::invalid_argument("nonfinite initial ray");
    constexpr double eps=std::numeric_limits<double>::epsilon();
    const double r=kerr_radius(y[1],y[2],y[3],g.a);
    const double radius_tol=64*eps*std::max(1.,std::abs(r_obs));
    const double radius_error=std::abs(r-r_obs);
    if(!(std::isfinite(r)&&radius_error<=radius_tol))
        throw std::invalid_argument("initial ray is not on diagnostic camera radius");
    const auto cov=metric(g,y[1],y[2],y[3]);
    if(!(std::isfinite(cov[0][0])&&cov[0][0]<0))
        throw std::invalid_argument("diagnostic camera is not static timelike");
    const double frequency=-y[4]/std::sqrt(-cov[0][0]);
    const double frequency_error=std::abs(frequency-1.);
    if(!(std::isfinite(frequency)&&frequency_error<=256*eps))
        throw std::invalid_argument("initial ray is not future-directed unit static-camera frequency");
    double pscale=0.;
    for(int j=4;j<8;++j)pscale=std::max(pscale,std::abs(y[j]));
    if(!(pscale>0))throw std::invalid_argument("zero initial momentum");
    const Vec4 p{y[4]/pscale,y[5]/pscale,y[6]/pscale,y[7]/pscale};
    const auto inv=inverse_metric(g,y[1],y[2],y[3]);
    double contraction=0.,absolute=0.;
    for(int j=0;j<4;++j)for(int k=0;k<4;++k){
        const double term=(inv[j][k]*p[j])*p[k];
        contraction+=term;absolute+=std::abs(term);
    }
    if(!(std::isfinite(contraction)&&std::isfinite(absolute)&&absolute>0))
        throw std::invalid_argument("invalid initial null contraction");
    const double null_error=std::abs(contraction)/absolute;
    if(null_error>256*eps)throw std::invalid_argument("initial ray is not null within diagnostic tolerance");
    const auto kup=matvec(inv,p);
    if(!(std::isfinite(kup[0])&&kup[0]>0))
        throw std::invalid_argument("initial ray is not future-directed");
    // Differentiate r^4-S*r^2-a^2*z^2=0. For backward integration,
    // a future-outward momentum gives a camera-inward spatial trajectory.
    const double a2=g.a*g.a,r2=r*r;
    const double S=y[1]*y[1]+y[2]*y[2]+y[3]*y[3]-a2;
    const double denom=2*r2-S;
    if(!(std::isfinite(denom)&&denom>0))throw std::invalid_argument("invalid initial radial derivative");
    const std::array<double,3> grad{r*y[1]/denom,r*y[2]/denom,y[3]*(r2+a2)/(r*denom)};
    double dr=0.,drabs=0.;
    for(int j=0;j<3;++j){const double part=grad[j]*kup[j+1];dr+=part;drabs+=std::abs(part);}
    if(!(std::isfinite(dr)&&std::isfinite(drabs)&&drabs>0&&dr>64*eps*drabs))
        throw std::invalid_argument("initial ray is not backward camera-inward");
    return {radius_error,radius_tol,null_error,frequency_error,dr/drabs};
}
struct Result {
    scalar_transfer_map::Result map;
    std::string stop;
    double terminal;
    std::size_t segments=0,grid_roots=0,grid_possible=0,sigma_windows=0,
        branch_roots=0,branch_possible=0,sigma_evals=0,route_evals=0,route_vacuum=0,route_fit=0,grid_evals=0,edges=0;
    double max_sigma_window=0,max_grid_possible=0,coalesced_width=0,max_coalesced_width=0;
    std::size_t coalesced_clusters=0,window_bound_segments=0,native_vacuum_samples=0,native_transition_samples=0,native_point_checks=0,native_emission_point_checks=0,native_fit_samples=0;
    double window_source_upper=0,window_tau_upper=0,window_total_width=0;
};
// Dense segment coefficients are immutable after construction. Reuse their
// exact binary64 interval expansion in window and point-route certificates;
// never cache a bound, alter the grid/sigma budgets, or change the sampling.
// Missing/skipped segments fail closed instead of yielding empty polynomials.
using DensePolynomials=std::array<radial_interval::P,7>;
class DensePolynomialCache {
    std::vector<std::optional<DensePolynomials>> by_segment_;
public:
    explicit DensePolynomialCache(std::size_t segments):by_segment_(segments){}
    void store(std::size_t i,DensePolynomials&& p){
        radial_interval::require_ieee();
        auto& entry=by_segment_.at(i);
        if(entry||std::any_of(p.begin(),p.end(),[](const auto& q){return q.empty();}))
            throw std::runtime_error("invalid dense polynomial cache insertion");
        entry.emplace(std::move(p));
    }
    const DensePolynomials& get(std::size_t i)const{
        // Retain the original reconstruction's floating-environment guard.
        radial_interval::require_ieee();
        const auto& entry=by_segment_.at(i);
        if(!entry)throw std::runtime_error("missing dense polynomial segment");
        return *entry;
    }
};
// The grid inventory has a separate per-segment budget and mutable cache.
// The sigma phase uses only its immutable represented curve and its own
// global recursion budget. The const reference enforces that separation.
template<class OnWindow>
inline void locate_sigma_windows(const grid_transitions::Curve& curve,const std::vector<double>& gridcuts,
                                 double tol,std::size_t& sigma_evals,std::size_t segment,OnWindow&& on_window){
    const auto& ctx=curve.ctx;
    // Retain all possible sigma root windows down to the requested width;
    // the interval enclosure prunes only proven nonzero events.
    std::function<void(double,double,int)> sigma;
    sigma=[&](double lo,double hi,int depth){
        if(++sigma_evals>200000)throw std::runtime_error("sigma budget");
        bool valid=false;
        try{
            auto q=sigma_interval::bound(ctx,curve.p,lo,hi,curve.mid(lo+.5*(hi-lo)),true);
            if(q.outside||q.bound.v.sign()==1||q.bound.v.sign()==-1)return;
            valid=true;
            // bound() has already evaluated the same mathematical box.
            // Its derivative flag excludes clipped/branch-ambiguous ranges;
            // never use a second grid-inventory lookup in the sigma phase.
            if(!q.clipped&&q.derivative_valid&&!q.branch_possible&&
               (q.bound.d.sign()==1||q.bound.d.sign()==-1)){
                double m=lo+.5*(hi-lo);
                auto qm=sigma_interval::bound(ctx,curve.p,m,m,curve.mid(m),true);
                if(!qm.outside){
                    auto n=radial_interval::I(m)+-(qm.bound.v/q.bound.d);
                    double a=std::max(lo,n.lo),b=std::min(hi,n.hi);
                    if(a>b)return;
                    if(depth<48&&b-a<.7*(hi-lo)){sigma(a,b,depth+1);return;}
                }
            }
        }catch(const std::domain_error&){}
        if(hi-lo<=tol){
            if(!valid)throw std::runtime_error("sigma invalid narrow window segment "+std::to_string(segment));
            on_window(lo,hi);return;
        }
        double m=lo+.5*(hi-lo);
        if(depth>=48||!(lo<m&&m<hi))throw std::runtime_error("sigma subdivision exhausted");
        sigma(lo,m,depth+1);sigma(m,hi,depth+1);
    };
    for(std::size_t j=1;j<gridcuts.size();++j)sigma(gridcuts[j-1],gridcuts[j],0);
}
inline Result run(const GrmhdMedium& medium, const std::array<double,8>& y0,
                  double r_stop,double r_obs,double rg,double nu,double root_tol,
                  double max_panel,double quad_rtol,double ode_rtol,double ode_atol,double ode_max_step){
    if(medium.kappa_emission||medium.plasma.sheath||medium.plasma.sigma_cut!=1.)
        throw std::invalid_argument("diagnostic scope: thermal, sigma=1, no sheath");
    const auto& g=medium.plasma.geometry;
    if(g.M!=1||g.charge!=0||medium.r_max().value()!=r_obs)
        throw std::invalid_argument("diagnostic scope: mass=1, uncharged, camera at grid outer radius");
    for(double v:{r_stop,r_obs,rg,nu,root_tol,max_panel,quad_rtol,ode_rtol,ode_atol,ode_max_step})
        if(!(std::isfinite(v)&&v>0))throw std::invalid_argument("nonpositive or nonfinite diagnostic control");
    for(double v:y0)if(!std::isfinite(v))throw std::invalid_argument("nonfinite initial ray");
    if(!(r_stop>g.outer_horizon()&&r_obs>r_stop))
        throw std::invalid_argument("diagnostic domain");
    (void)validate_static_launch(g,y0,r_obs);
    const OdeRhs rhs=[&](double,const double*s,double*out){
        const auto f=hamiltonian_rhs(g,s[1],s[2],s[3],s[4],s[5],s[6],s[7]);
        std::array<double,8> d{-f.dT,-f.dx,-f.dy,-f.dz,-f.dp_T,-f.dp_x,-f.dp_y,-f.dp_z};
        std::copy(d.begin(),d.end(),out);
    };
    auto radius=[&](const double*y){return kerr_radius(y[1],y[2],y[3],g.a);};
    EventSpec cap,esc;cap.name="capture";cap.direction=-1;cap.terminal=true;
    cap.fn=[&](double,const double*y){return radius(y)-r_stop;};
    esc.name="escape";esc.direction=1;esc.terminal=true;
    esc.fn=[&](double,const double*y){return radius(y)-r_obs;};
    esc.terminal_if=[&](double t,const double*){return t>1e-5;};
    Dop853Options dop;dop.rtol=ode_rtol;dop.atol=ode_atol;dop.max_step=ode_max_step;
    dop.t_bound=4*r_obs;dop.dense_output=true;dop.nfev_max=1000000;
    const auto sol=integrate_dop853(rhs,0.,std::vector<double>(y0.begin(),y0.end()),dop,{cap,esc});
    if(!sol.success||(sol.event!="escape"&&sol.event!="capture")||sol.t<=0)
        throw std::runtime_error("geodesic terminal failure: "+sol.failure+" "+sol.event);
    Result result;result.stop=sol.event;result.terminal=sol.t;
    sigma_interval::Context ctx(medium.plasma);
    DensePolynomialCache polynomials(sol.interpolants.size());
    std::vector<double> edges{0.,sol.t};
    std::vector<std::pair<double,double>> windows;
    struct RouteRegion {double lo,hi;bool vacuum,all_fit;};
    std::vector<RouteRegion> regions;
    auto window=[&](double l,double h){
        l=std::max(0.,std::nextafter(l,-INFINITY));h=std::min(sol.t,std::nextafter(h,INFINITY));
        if(h>l)windows.emplace_back(l,h);
    };
    auto add=[&](double t){if(t>0&&t<sol.t)edges.push_back(t);};
    for(std::size_t i=0;i<sol.interpolants.size();++i){
        const auto& seg=sol.interpolants[i];
        double dt=seg.t-seg.t_old,end=std::min(seg.t,sol.t);
        if(end<=seg.t_old)continue;
        ++result.segments;
        double limit=std::min(1.,std::nextafter((end-seg.t_old)/dt,INFINITY));
        double tol=std::min(std::ldexp(1.,-24),root_tol/dt);
        auto affine_window=[&](double lo,double hi){
            const auto box=radial_interval::I(seg.t_old)+radial_interval::I(dt)*radial_interval::I(lo,hi);
            window(std::max(seg.t_old,box.lo),std::min(end,box.hi));
        };
        std::array<double,3> pos;std::array<std::array<double,7>,3> f;
        DensePolynomials p;
        for(int j=0;j<7;++j){
            std::array<double,7> row;
            for(int k=0;k<7;++k)row[k]=seg.F[k*8+j+1];
            p[j]=radial_interval::dense_component(seg.y_old[j+1],row);
            if(j<3){pos[j]=seg.y_old[j+1];f[j]=row;}
        }
        grid_transitions::Curve curve(ctx,pos,f);
        auto gr=grid_transitions::locate(curve,limit,tol);result.grid_evals+=gr.evaluations;
        if(!gr.unresolved.empty())throw std::runtime_error("unresolved grid transitions segment "+std::to_string(i));
        std::vector<double> cuts{0.,limit};
        auto root=[&](double lo,double hi){cuts.push_back(lo);cuts.push_back(hi);};
        for(auto h:gr.hits){
            if(h.e.kind==3){
                if(h.proved_unique)++result.branch_roots;else ++result.branch_possible;
            }else if(h.proved_unique)++result.grid_roots;
            else{++result.grid_possible;result.max_grid_possible=std::max(result.max_grid_possible,(h.hi-h.lo)*dt);}
            root(h.lo,h.hi);
            if(h.e.kind!=0)affine_window(h.lo,h.hi);
        }
        // Actual r_emit boundary, separate from represented grid coordinate edge.
        auto emit=radial_emitter::cuts(seg,g.a,r_obs,end);
        for(double t:emit.roots)if(t>=seg.t_old&&t<=end){
            if(t>seg.t_old&&t<end)cuts.push_back((t-seg.t_old)/dt);
            // radial_emitter::cuts resolves normalized bracket to <=2^-52;
            // include conservative affine conversion rounding envelope.
            double pad=8.*(std::nextafter(std::max(std::abs(t),std::abs(end)),INFINITY)-std::max(std::abs(t),std::abs(end)))+dt*std::ldexp(1.,-51);
            window(std::max(seg.t_old,t-pad),std::min(end,t+pad));
        }
        auto sort_cuts=[&](){std::sort(cuts.begin(),cuts.end());cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());};
        sort_cuts();auto gridcuts=cuts;
        locate_sigma_windows(curve,gridcuts,tol,result.sigma_evals,i,[&](double lo,double hi){
            ++result.sigma_windows;result.max_sigma_window=std::max(result.max_sigma_window,(hi-lo)*dt);root(lo,hi);affine_window(lo,hi);
        });
        sort_cuts();
        std::function<void(double,double,int)> route;
        route=[&](double lo,double hi,int depth){
            if(++result.route_evals>250000)throw std::runtime_error("route budget");
            try {
                auto q=route_certificate::bound(ctx,p,lo,hi,curve.mid(lo+.5*(hi-lo)),nu,true);
                if(q.certified){
                    if(q.vacuum)++result.route_vacuum;else ++result.route_fit;
                    using radial_interval::I;
                    const I left=I(seg.t_old)+I(dt)*I(lo),right=I(seg.t_old)+I(dt)*I(hi);
                    // Membership is restricted to the inward-rounded range.
                    if(left.hi<=right.lo)regions.push_back({left.hi,right.lo,q.vacuum,q.all_fit});
                    return;
                }
            }catch(const std::domain_error&){}
            double m=lo+.5*(hi-lo);
            if(depth>=48||(hi-lo)*dt<1e-10||!(lo<m&&m<hi)){
                std::ostringstream msg;msg<<std::setprecision(17)<<"uncertified coefficient route segment "<<i<<" t="<<seg.t_old+lo*dt<<" width="<<(hi-lo)*dt;
                throw std::runtime_error(msg.str());
            }
            route(lo,m,depth+1);route(m,hi,depth+1);
        };
        for(std::size_t j=1;j<cuts.size();++j)route(cuts[j-1],cuts[j],0);
        // Continuous stencil knots use midpoint edges; sigma/domain
        // discontinuities retain envelopes where representable. Tiny
        // nonrepresentable subpanels cannot be quadratured and fail closed.
        for(auto h:gr.hits)if(h.e.kind==0)add(seg.t_old+.5*(h.lo+h.hi)*dt);
        for(auto h:gr.hits)if(h.e.kind!=0){add(seg.t_old+h.lo*dt);add(seg.t_old+h.hi*dt);}
        for(double c:cuts)if(std::find(gridcuts.begin(),gridcuts.end(),c)==gridcuts.end())add(seg.t_old+c*dt);
        for(double t:emit.roots)add(t);
        add(end);
        polynomials.store(i,std::move(p));
    }
    std::sort(edges.begin(),edges.end());edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    // Preserve clustered transition endpoints in a small encompassing
    // interval. Near-coincident endpoints can have no representable Gauss
    // abscissa in global affine time; neither silently drop those windows
    // nor pretend to integrate the sub-ULP intervals independently.
    const double eps=512.*(std::nextafter(sol.t,INFINITY)-sol.t);
    std::vector<double> wide;
    for(std::size_t a=0;a<edges.size();){
        std::size_t b=a+1;
        while(b<edges.size()&&edges[b]-edges[b-1]<=4*eps)++b;
        if(b==a+1)wide.push_back(edges[a]);
        else{
            const double l=std::max(0.,edges[a]-eps),h=std::min(sol.t,edges[b-1]+eps);
            if(!(h>l&&h-l<=root_tol))throw std::runtime_error("transition cluster exceeds requested affine tolerance");
            ++result.coalesced_clusters;result.coalesced_width+=h-l;
            result.max_coalesced_width=std::max(result.max_coalesced_width,h-l);
            wide.push_back(l);wide.push_back(h);window(l,h);
        }
        a=b;
    }
    edges=std::move(wide);
    result.edges=edges.size();
    // Mathematical coefficient envelope on the union of transition
    // uncertainty windows; applies to Leung+Planck on the represented
    // dense path, not to libm/approximate Bessel or geodesic errors.
    std::sort(windows.begin(),windows.end());
    std::vector<std::pair<double,double>> merged;
    for(auto w:windows){
        if(!merged.empty()&&w.first<=merged.back().second)
            merged.back().second=std::max(merged.back().second,w.second);
        else merged.push_back(w);
    }
    using radial_interval::I;
    I s_upper(0),t_upper(0),width(0);
    std::size_t seg_index=0;
    for(auto [l,h]:merged){
        width=width+(I(h)+(-I(l)));
        while(seg_index+1<sol.t_history.size()&&sol.t_history[seg_index+1]<=l)++seg_index;
        for(std::size_t i=seg_index;i<sol.interpolants.size()&&sol.t_history[i]<h;++i){
            const auto& seg=sol.interpolants[i];
            const double left=std::max(l,seg.t_old),right=std::min(h,sol.t_history[i+1]);
            if(!(right>left))continue;
            ++result.window_bound_segments;
            const double dt=seg.t-seg.t_old;
            const double lo=std::max(0.,((I(left)+(-I(seg.t_old)))/I(dt)).lo);
            const double hi=std::min(1.,((I(right)+(-I(seg.t_old)))/I(dt)).hi);
            std::array<double,3> yy;std::array<std::array<double,7>,3> ff;
            const auto& pp=polynomials.get(i);
            for(int j=0;j<3;++j){
                yy[j]=seg.y_old[j+1];
                for(int k=0;k<7;++k)ff[j][k]=seg.F[k*8+j+1];
            }
            grid_transitions::Curve curve(ctx,yy,ff);
            auto q=route_certificate::bound(ctx,pp,lo,hi,curve.mid(lo+.5*(hi-lo)),nu,true,rg);
            if(!q.certified)throw std::runtime_error("transition-window coefficient envelope failed");
            const I w=I(right)+(-I(left));
            s_upper=s_upper+I(q.source_upper)*w;t_upper=t_upper+I(q.tau_upper)*w;
        }
    }
    result.window_source_upper=s_upper.hi;result.window_tau_upper=t_upper.hi;result.window_total_width=width.hi;
    auto sample=[&](double t)->scalar_transfer_map::Coefficients{
        auto it=std::upper_bound(sol.t_history.begin(),sol.t_history.end(),t);
        std::size_t i=std::size_t(it-sol.t_history.begin()-1);
        if(i>=sol.interpolants.size())throw std::runtime_error("sample outside path");
        double y[8];sol.interpolants[i].evaluate(t,y);
        if(radius(y)>r_obs)return {0.,0.};
        const auto fluid=medium.fluid_state(y[1],y[2],y[3]);
        auto wi=std::upper_bound(merged.begin(),merged.end(),t,[](double t,const auto&w){return t<w.first;});
        const bool transition=wi!=merged.begin()&&t<=std::prev(wi)->second;
        auto ri=std::upper_bound(regions.begin(),regions.end(),t,[](double t,const RouteRegion&r){return t<r.lo;});
        const RouteRegion* reg=ri!=regions.begin()&&t<=std::prev(ri)->hi?&*std::prev(ri):nullptr;
        if(transition)++result.native_transition_samples;
        auto point_route=[&](){
            const auto& seg=sol.interpolants[i];
            const double dt=seg.t-seg.t_old;
            const auto norm=(I(t)+(-I(seg.t_old)))/I(dt);
            const double lo=std::max(0.,norm.lo),hi=std::min(1.,norm.hi);
            return route_certificate::bound(ctx,polynomials.get(i),lo,hi,{y[1],y[2],y[3]},nu,true);
        };

        if(fluid.n_e<=0){
            ++result.native_vacuum_samples;
            // fluid_state catches invalid chart/vector reconstruction and
            // returns vacuum; distinguish legitimate native domain or sigma
            // masks without silently accepting those failures.
            const auto coordinates=grmhd_cartesian_to_native(medium.plasma.coords,g,y[1],y[2],y[3]);
            const auto& grid=medium.plasma.grid;
            if(grid.contains_native(coordinates[0],coordinates[1],coordinates[2])){
                const auto primitives=grmhd_interpolate_primitives(grid,coordinates[0],coordinates[1],coordinates[2]);
                if(primitives.size()<8||!std::all_of(primitives.begin(),primitives.end(),[](double x){return std::isfinite(x);})||!(primitives[0]>0))
                    throw std::runtime_error("unexplained native vacuum: invalid primitives");
                Vec4 U{},B{};double b2=0;
                grmhd_cartesian_four_vectors(medium.plasma.coords,g,coordinates[0],coordinates[1],coordinates[2],primitives.data(),U,B,b2);
                if(!(std::isfinite(b2)&&grmhd_magnetization(primitives[0],b2)>medium.plasma.sigma_cut))
                    throw std::runtime_error("unexplained native vacuum: not a sigma mask");
            }
            if(transition||(reg&&reg->vacuum))return {0.,0.};
            if(reg&&reg->all_fit)throw std::runtime_error("native vacuum in mathematically positive plasma");
            ++result.native_point_checks;
            const auto q=point_route();
            if(!q.certified||!q.vacuum)throw std::runtime_error("unexplained native vacuum outside transition window");
            return {0.,0.};
        }
        const Vec4 k{y[4],y[5],y[6],y[7]};
        double om=-dot4(k,fluid.u_up);
        if(!(om>0&&std::isfinite(om)))throw std::runtime_error("nonpositive frequency");
        const double nu_em=om*nu;
        if(!(std::isfinite(nu_em)&&nu_em>0))throw std::runtime_error("nonfinite emitted frequency");
        // Check the actual rounded native classifier before coefficient
        // evaluation, not just the mathematical interval sufficient route.
        const double B=magnetic_field_gauss(g,fluid.x,fluid.y,fluid.z,fluid.b_up);
        const double sine=pitch_angle_sine(g,fluid.x,fluid.y,fluid.z,k,fluid.u_up,fluid.b_up);
        if(!(std::isfinite(fluid.theta_e)&&std::isfinite(B)&&std::isfinite(sine)))
            throw std::runtime_error("nonfinite native emission state");
        if(fluid.theta_e<=0||B<=0){
            if(!transition&&!(reg&&reg->vacuum)){
                ++result.native_point_checks;const auto q=point_route();
                if(!q.certified||!q.vacuum)throw std::runtime_error("unexpected nonpositive native emission state");
            }
            return {0.,0.};
        }
        if(sine==0)return {0.,0.}; // legitimate zero pitch
        if(thermal_fit_status(fluid.theta_e,nu_em/cyclotron_frequency_hz(B),sine)!="approximate_fit")
            throw std::runtime_error("native coefficient route is not approximate fit");
        ++result.native_fit_samples;
        const auto [j,kappa]=thermal_synchrotron_coefficients(nu_em,fluid.n_e,fluid.theta_e,B,sine);
        if(!transition&&(j>0||kappa>0)){
            if(reg&&reg->vacuum)throw std::runtime_error("native emission in mathematically vacuum region");
            if(!reg||!reg->all_fit){
                ++result.native_emission_point_checks;const auto q=point_route();
                if(!q.certified||!q.all_fit)throw std::runtime_error("unexplained native emission outside transition window");
            }
        }
        return {j*rg/(om*om),kappa*rg*om};
    };
    result.map=scalar_transfer_map::integrate(sample,edges,{max_panel,quad_rtol,1e-14,1e-10,1.,40,250000,2000000});
    // The embedded tau indicator is not a rigorous total-error bound.
    // Nonetheless reject rather than claim below-cutoff scope when even
    // this estimate + mathematical window bound reaches cutoff.
    if(result.map.tau+result.map.estimated_tau_error+result.window_tau_upper>=25.)
        throw std::runtime_error("optical depth or uncertainty outside below-cutoff diagnostic scope");
    return result;
}
}
