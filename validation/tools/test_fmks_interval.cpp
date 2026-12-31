#include "native_grid_transitions.hpp"

#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>

using namespace sigma_interval;
using namespace grid_transitions;
using namespace simularity;
void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
void encloses(I got,double lo,double hi) {
    if (!(got.lo<=lo && got.hi>=hi)) {
        std::cerr.precision(17);
        std::cerr<<"got ["<<got.lo<<", "<<got.hi<<"] vs ["<<lo<<", "<<hi<<"]\n";
        throw std::runtime_error("interval did not contain independent reference");
    }
}
template<class F>
void rejects(F f,const char* what) {
    try { f(); }
    catch (const std::exception& e) {
        require(std::string(e.what()).find(what)!=std::string::npos,e.what());
        return;
    }
    throw std::runtime_error("expected unsupported-domain rejection");
}
GrmhdPlasma plasma(bool varying=false,int n2=4,double angular_start=0) {
    GrmhdGrid grid;
    grid.n1=4;grid.n2=n2;grid.n3=8;
    grid.startx={0.,angular_start,0.};
    grid.dx={.4,1./n2,std::numbers::pi/4};
    grid.r_in=1.;grid.r_out=std::exp(1.6);
    std::vector<double> data;
    for(int i=0;i<grid.n1;++i)for(int j=0;j<grid.n2;++j)for(int k=0;k<grid.n3;++k) {
        // Positive constant density; a purely radial primitive B1 and no
        // primitive spatial velocity. Independent Schwarzschild sigma event:
        // A *(r^2 * B1^2 - sigma_cut*rho), A=1+2/r.
        const double rho=varying ? 10.+i+2*j+3*k : 9.;
        for(double x:{rho,1.,0.,0.,0.,1.,0.,0.})data.push_back(x);
    }
    grid.bind_owned(std::move(data));
    return GrmhdPlasma(GrmhdCoordinateMap("fmks",0.,.3,0.,0.,.82,14.,.5,1.),
                      std::move(grid),Geometry(1.,0.,0.),6.5e9,3e25,10.,1.,1.,4./3.,std::nullopt,5./3.);
}
int main(int argc,char** argv) {
    require(argc==2,"missing elementary reference fixture");
    radial_interval::require_ieee();
    std::ifstream file(argv[1]);require(bool(file),"missing elementary reference file");
    int count=0;char op;double a,b,low,high;
    std::map<int,I> roots,phi_roots,theta_roots;
    while(file>>op>>a>>b>>low>>high) {
        if(op=='r'){roots.emplace(int(a),I(low,high));continue;}
        if(op=='p'){phi_roots.emplace(int(a),I(low,high));continue;}
        if(op=='t'){theta_roots.emplace(int(a),I(low,high));continue;}
        I interval(a,b),got;
        switch(op) {
            case 'l':got=interval_elementary::log(interval);break;
            case 'e':got=interval_elementary::exp(interval);break;
            case 's':got=interval_elementary::sin(interval);break;
            case 'c':got=interval_elementary::cos(interval);break;
            case 'a':got=interval_elementary::atan(interval);break;
            case 'q':got=interval_elementary::sqrt(interval);break;
            default:throw std::runtime_error("unknown elementary function");
        }
        encloses(got,low,high);
        if(a==b)require((got.hi-got.lo)/std::max({1.,std::abs(low),std::abs(high)})<1e-12,
                         "elementary point enclosure unexpectedly wide");
        ++count;
    }
    require(file.eof()&&count==1210&&roots.size()==3&&phi_roots.size()==2&&theta_roots.size()==2,"reference fixture count");
    rejects([]{interval_elementary::log(I(-1,2));},"log domain");
    rejects([]{interval_elementary::exp(I(-1,1.0001));},"bounded");
    rejects([]{interval_elementary::sqrt(I(-1,1));},"negative");
    auto p=plasma();Context ctx(p);
    std::array<std::array<double,7>,3> f{};f[0][0]=2.8;
    Curve curve(ctx,{1.8,0.,0.},f);
    auto events=locate(curve,1.,1e-8);
    require(events.unresolved.empty(),"synthetic radial curve unresolved");
    std::size_t radial_count=0;
    for(auto hit:events.hits){
        require(hit.e.axis==0 && hit.e.kind==0 && roots.count(hit.e.index),"unexpected synthetic event");
        encloses(I(hit.lo,hit.hi),roots.at(hit.e.index).lo,roots.at(hit.e.index).hi);
        require(hit.hi-hit.lo<=1e-8,"wide root window");
        ++radial_count;
    }
    require(radial_count==roots.size(),"missing radial center crossings");
    // Independent angular center crossing controls in the equatorial and
    // meridional planes. All root identities/windows must match the oracle.
    for(int axis:{1,2}) {
        std::array<std::array<double,7>,3> angular_f{};
        angular_f[axis==2?1:2][0]=4.;
        Curve angular(ctx,{3.,axis==2?-2.:0.,axis==1?-2.:0.},angular_f);
        const auto found=locate(angular,1.,1e-8);
        const auto& expected=axis==2?phi_roots:theta_roots;
        require(found.unresolved.empty()&&found.hits.size()==expected.size(),"angular center count");
        for(const auto& hit:found.hits) {
            require(hit.e.axis==axis&&hit.e.kind==0&&expected.count(hit.e.index),"angular identity");
            encloses(I(hit.lo,hit.hi),expected.at(hit.e.index).lo,expected.at(hit.e.index).hi);
            require(hit.hi-hit.lo<=1e-8,"wide angular root window");
        }
    }
    // Outer radial boundary must be reported as clipped, not a derivative
    // proof over the entire interval. Outside and strict rejection separate.
    std::array<std::array<double,7>,3> outer_f{};outer_f[0][0]=.4;
    Curve outer(ctx,{4.8,0,0},outer_f);
    rejects([&]{bound(ctx,outer.p,.35,.45,outer.mid(.4));},"radial grid boundary");
    const auto clipped=bound(ctx,outer.p,.35,.45,outer.mid(.4),true);
    require(!clipped.outside&&clipped.clipped,"missing clipped-domain flag");
    const auto outside=bound(ctx,outer.p,.9,.91,outer.mid(.905),true);
    require(outside.outside&&!outside.clipped,"missing outside-domain flag");
    for(double t:{.1,.35,.5,.8}) {
        const double r=1.8+2.8*t,A=1.+2./r;
        auto v=bound(ctx,curve.p,t-1e-6,t+1e-6,curve.mid(t));
        require(!v.outside&&!v.clipped,"unexpected sigma domain clipping");
        double exact=A*(r*r-9.);
        double derivative=2.8*(2.*r*A-2.*(r*r-9.)/(r*r));
        encloses(v.bound.v,exact,exact);
        encloses(v.bound.d,derivative,derivative);
        if(t!=.5)require(v.bound.v.sign()==(exact>0?1:-1),"expected sigma sign was lost");
    }
    // Narrow quadratic radial double crossing of r=3 in a single dense step.
    // Dense form y0+u*(F0+F1*(1-u)); its maximum crosses r=3 at two points.
    std::array<std::array<double,7>,3> double_f{};double_f[0][1]=.400004;
    Curve double_curve(ctx,{2.9,0,0},double_f);
    auto below=bound(ctx,double_curve.p,.49,.49,double_curve.mid(.49));
    auto above=bound(ctx,double_curve.p,.5,.5,double_curve.mid(.5));
    auto after=bound(ctx,double_curve.p,.51,.51,double_curve.mid(.51));
    require(below.bound.v.sign()==-1&&above.bound.v.sign()==1&&after.bound.v.sign()==-1,
            "narrow double crossing signs incorrect");
    auto all=bound(ctx,double_curve.p,.49,.51,double_curve.mid(.5));
    require(all.bound.v.lo<0&&all.bound.v.hi>0,"double crossing lost");
    // Primitive interpolation control in a varying grid: independent affine
    // trilinear density 10+i+2j+3k and known derivative of each weight.
    auto v=plasma(true);Context varying(v);
    auto primitive=primitive_box(varying.grid,{0,D(I(.2),I(.1))},{1,D(I(.4),I(.2))},{2,D(I(.6),I(.3))});
    encloses(primitive[0].v,10+.2+2*1.4+3*2.6,10+.2+2*1.4+3*2.6);
    encloses(primitive[0].d,.1+2*.2+3*.3,.1+2*.2+3*.3);
    // Conservative unresolved result at principal branch; cannot prune the
    // crossing by treating the true 2*pi and represented period as equal.
    std::array<std::array<double,7>,3> branch_f{};branch_f[1][0]=.2;
    Curve branch(ctx,{-3.,-.1,0},branch_f);
    rejects([&]{coordinate_box(ctx,branch.p,.49,.51,branch.mid(.5));},"azimuth");
    auto seam=locate(branch,1.,1e-7);
    bool covered=false;for(auto u:seam.unresolved)covered|=u.first<=.5&&u.second>=.5;
    require(covered,"principal branch not marked unresolved");
    Curve exhausted(ctx,{1.8,0,0},f);exhausted.max_evaluations=0;
    auto limited=locate(exhausted,1.,1e-8);
    require(limited.hits.empty()&&limited.unresolved.size()==1&&limited.unresolved[0]==std::pair{0.,1.},
            "budget exhaustion not marked unresolved");
    auto singleton=plasma(false,1);rejects([&]{Context invalid(singleton);},"grid layout");
    auto shifted=plasma(false,4,.1);rejects([&]{Context invalid(shifted);},"grid layout");
    std::cout<<count<<" independent elementary enclosures; "<<radial_count
             <<" radial centers, 4 angular centers; sigma, domain, branch, singleton and budget controls passed\n";
}
