#pragma once
// Experimental, strict binary64 enclosures for fixed actual FMKS coordinate
// family. Not enabled in native transfer routing. Domain failure is explicit.
#include "interval_elementary.hpp"
#include "simularity/grmhd.hpp"
#include <array>
#include <bit>
#include <limits>
#include <vector>
namespace sigma_interval {
using namespace interval_elementary;
struct D {
    I v,d;
    D(double x=0):v(x),d(0){}
    D(I x,I y=I()):v(x),d(y){}
};
inline D operator+(D a,D b){return {a.v+b.v,a.d+b.d};}
inline D operator-(D a){return {-a.v,-a.d};}
inline D operator-(D a,D b){return a+(-b);}
inline D operator*(D a,D b){return {a.v*b.v,a.d*b.v+a.v*b.d};}
inline D operator/(D a,D b){return {a.v/b.v,sub(a.d*b.v,a.v*b.d)/square(b.v)};}
inline I ipow(I a,unsigned n){
    if(n==0)return I(1);
    if(n==1)return a;
    if(n%2==0)return ipow(square(a),n/2);
    return a*ipow(a,n-1);
}
inline D pow(D a,unsigned n){
    if(n==0)return D(1);
    return {ipow(a.v,n),I(n)*ipow(a.v,n-1)*a.d};
}
inline D sq(D a){return {square(a.v),I(2)*a.v*a.d};}
inline D sqrt(D a){
    if(a.v.lo<=0)throw std::domain_error("nonpositive dual sqrt");
    auto b=interval_elementary::sqrt(a.v);return {b,a.d/(I(2)*b)};
}
inline D log(D a){return {interval_elementary::log(a.v),a.d/a.v};}
inline D sin(D a){return {interval_elementary::sin(a.v),interval_elementary::cos(a.v)*a.d};}
inline D cos(D a){return {interval_elementary::cos(a.v),-interval_elementary::sin(a.v)*a.d};}
inline I hull(I a,I b){return I(std::min(a.lo,b.lo),std::max(a.hi,b.hi));}
inline D hull(D a,D b){return {hull(a.v,b.v),hull(a.d,b.d)};}
inline D hd(const radial_interval::P&p,D u){
    D z;for(auto i=p.rbegin();i!=p.rend();++i)z=z*u+D(*i);return z;
}
struct Theta{D G,J,Gp,Jp;};
struct Context{
    const simularity::GrmhdCoordinateMap& c;
    const simularity::Geometry& g;
    const simularity::GrmhdGrid& grid;
    double sigma_cut,r_high,r_low,gamma_e,gamma_p,b_unit,rho_unit;
    I norm, e_start, slope;
    Theta theta_at_zero,theta_at_one;
    Context(const simularity::GrmhdPlasma&p):
        c(p.coords),g(p.geometry),grid(p.grid),sigma_cut(p.sigma_cut),r_high(p.r_high),r_low(p.r_low),gamma_e(p.gamma_electron),gamma_p(p.gamma_proton),b_unit(p.units.b_unit),rho_unit(p.units.rho_unit){
        radial_interval::require_ieee();
        p.validate();
        // The first bounded diagnostic covers full polar/azimuthal uniform
        // grids with exact power-of-two angular spacing. Single-cell axes
        // follow a different interpolation rule in native grmhd.cpp.
        const bool full_angular = grid.nprim==8 && grid.n1>=2 && grid.n2>=2 && grid.n3>=2 &&
            std::has_single_bit(static_cast<unsigned>(grid.n2)) &&
            std::has_single_bit(static_cast<unsigned>(grid.n3)) &&
            grid.startx[1]==0. && grid.startx[2]==0. &&
            grid.dx[1]==std::ldexp(1.,-int(std::countr_zero(static_cast<unsigned>(grid.n2)))) &&
            grid.dx[2]==std::ldexp(2*std::numbers::pi,-int(std::countr_zero(static_cast<unsigned>(grid.n3))));
        if (!full_angular || !std::isfinite(grid.dx[0]) || grid.dx[0]<=0 ||
            grid.startx[0]!=c.startx1 || !std::isfinite(grid.stopx()[0]) ||
            grid.stopx()[0]<=grid.startx[0] || grid.n1>100000000 ||
            grid.n2>100000000 || grid.n3>100000000)
            throw std::invalid_argument("sigma enclosure unsupported grid layout");
        if(c.system!="fmks"||c.r0!=0.||c.mks_smooth!=.5||c.poly_alpha!=14.
           ||c.mass!=1.||g.M!=1.||g.charge!=0.||c.a!=g.a||p.sheath.has_value()||
           !(sigma_cut>0)||c.hslope<=0||c.hslope>1)
            throw std::invalid_argument("sigma enclosure unsupported coordinate/plasma config");
        // Mathematical formula uses represented binary64 pi in the existing chart.
        norm=I(std::numbers::pi)*I(.5)/(I(1)+I(1)/(I(15)*ipow(I(c.poly_xt),14)));
        e_start=interval_elementary::exp(I(.5)*I(c.startx1));
        slope=I(std::min((I(std::numbers::pi)*I(c.hslope)).lo,(I(2)*norm).lo));
        if(slope.lo<=0)throw std::domain_error("colatitude map slope not positive");
        theta_at_zero=theta(D(0));theta_at_one=theta(D(1));
    }
    Theta theta(D t)const{
        D pi0(std::numbers::pi),y=2*t-1,w=pow(y/c.poly_xt,14);
        D G=pi0*t+.5*(D(1)-c.hslope)*sin(2*pi0*t);
        D J=D(norm)*y*(1+w/15)+.5*pi0;
        D Gp=pi0+(D(1)-c.hslope)*pi0*cos(2*pi0*t);
        D Jp=2*D(norm)*(1+w);
        return {G,J,Gp,Jp};
    }
};
inline I angle_point(double y,double x){
    if(x==0){if(y>0)return halfpi();if(y<0)return -halfpi();throw std::domain_error("undefined azimuth anchor");}
    I q=interval_elementary::atan(I(y)/I(x));
    if(x>0)return q;
    return y>=0?q+pi():sub(q,pi());
}
struct RadialCoordinates{D X,Y,Z,r;};
inline RadialCoordinates radial_coordinates(const Context& ctx,const std::array<radial_interval::P,3>& p,double lo,double hi){
    if (!(0<=lo && lo<=hi && hi<=1))
        throw std::invalid_argument("invalid dense interval");
    D u(I(lo,hi),I(1));D X=hd(p[0],u),Y=hd(p[1],u),Z=hd(p[2],u);
    double a=ctx.c.a;
    D S;
    // spin is a represented double; compute its square with enclosing arithmetic.
    D a2= sq(D(a));S=sq(X)+sq(Y)+sq(Z)-a2;
    D r=sqrt(.5*(S+sqrt(sq(S)+4*a2*sq(Z))));
    return {X,Y,Z,r};
}
inline std::pair<D,D> azimuth_components(const Context&ctx,const RadialCoordinates& raw){
    return {raw.r*raw.X+ctx.c.a*raw.Y,raw.r*raw.Y-ctx.c.a*raw.X};
}
inline D azimuth_coordinate(D T,D O,double pm){
    double c=std::cos(pm),s=std::sin(pm);
    D Tr=T*c+O*s,Or=O*c-T*s;
    if(Tr.v.lo<=0)throw std::domain_error("azimuth enclosure crosses rotated branch");
    I phi=interval_elementary::atan(Or.v/Tr.v)+angle_point(s,c);
    return D(phi,sub(T.v*O.d,O.v*T.d)/(square(T.v)+square(O.v)));
}
struct Box {D x1,x2,x3,r,ct,s2,blend,azimuth_T,azimuth_O;};
inline Box coordinate_box(const Context&ctx,const std::array<radial_interval::P,3>&p,
                          double lo,double hi,const simularity::Vec3&mid){
    auto raw=radial_coordinates(ctx,p,lo,hi);
    auto [X,Y,Z,r]=raw;const D a2=sq(D(ctx.c.a));
    D x1=log(r),ct=Z/r,s2=(sq(X)+sq(Y))/(sq(r)+a2);
    D blend=D(ctx.e_start)/sqrt(r);
    if(blend.v.lo<0||blend.v.hi>1)throw std::domain_error("FMKS blend outside proved domain");
    auto anchor=simularity::grmhd_cartesian_to_native(ctx.c,ctx.g,mid[0],mid[1],mid[2]);
    double xm=std::clamp(anchor[1],0.,1.),pm=anchor[2];
    auto th=ctx.theta(D(xm));
    I actual=sub(halfpi(),interval_elementary::atan(ct.v/interval_elementary::sqrt(s2.v)));
    // Prove the inverse exists in the monotone interval [0,1].
    // Near either axis the represented chart endpoints may differ from true pi.
    const auto& th0=ctx.theta_at_zero;const auto& th1end=ctx.theta_at_one;
    I domain0=th0.G.v+blend.v*sub(th0.J.v,th0.G.v);
    I domain1=th1end.G.v+blend.v*sub(th1end.J.v,th1end.G.v);
    if(actual.lo<domain0.hi||actual.hi>domain1.lo)
        throw std::domain_error("colatitude outside proved inverse domain");
    I delta=sub(actual,th.G.v+blend.v*sub(th.J.v,th.G.v))/ctx.slope;
    double low=std::max(0.,(I(xm)+I(std::min(0.,delta.lo))).lo);
    double high=std::min(1.,(I(xm)+I(std::max(0.,delta.hi))).hi);
    I xv(low,high);
    auto parts=ctx.theta(D(xv));
    I th1=I(-.5)*blend.v*sub(parts.J.v,parts.G.v);
    I th2=sub(I(1),blend.v)*parts.Gp.v+blend.v*parts.Jp.v;
    if(th2.lo<=0)throw std::domain_error("colatitude derivative enclosure");
    D x2(xv,sub(-ct.d/interval_elementary::sqrt(s2.v),th1*x1.d)/th2);
    auto [T,O]=azimuth_components(ctx,raw);
    D x3=azimuth_coordinate(T,O,pm);
    return {x1,x2,x3,r,ct,s2,blend,T,O};
}
// Local angle is continuous within the rotated chart, but the exact
// mathematical atan2 returns principal values. A conservative alternative
// includes both sides when the branch itself is possible. The period here
// is a true-pi enclosure, not the grid's represented binary64 period.
inline std::vector<D> principal_angles(D local){
    std::vector<D> result;
    const I P=I(2)*pi();
    for(int shift=-1;shift<=1;++shift){
        I shifted=local.v+I(shift)*P;
        const double lo=std::max(shifted.lo,-pi().hi);
        const double hi=std::min(shifted.hi,pi().hi);
        if(lo<=hi)result.emplace_back(I(lo,hi),local.d);
    }
    if(result.empty())throw std::domain_error("no principal azimuth alternative");
    return result;
}
inline bool principal_branch_possible(const Box& b){
    return b.azimuth_T.v.lo<0 && b.azimuth_O.v.lo<=0 && b.azimuth_O.v.hi>=0;
}
struct Group{int index;D weight;};
inline std::vector<Group> groups(D q,double start,double dx){
    if(!(dx>0))throw std::domain_error("invalid grid spacing");
    D f=(q-(start+.5*dx))/dx; // represented center0, matches source chart definition
    if(f.v.lo < -1e8||f.v.hi>1e8)throw std::domain_error("stencil index range");
    int lo=int(std::floor(f.v.lo)),hi=int(std::floor(f.v.hi));
    if(hi-lo>2)throw std::domain_error("wide trilinear stencil enclosure");
    std::vector<Group> v;
    for(int k=lo;k<=hi;++k){
        I qv=sub(f.v,I(k));
        double l=std::max(0.,qv.lo),h=std::min(1.,qv.hi);
        if(l<=h)v.push_back({k,D(I(l,h),f.d)});
    }
    return v;
}
// Native grid uses represented P=dx*n3, exactly representable by Context's
// power-of-two condition. Principal-angle alternatives are wrapped with P,
// independently of the true 2*pi used above. For a box spanning zero retain
// both wrapped sides; mathematical periodic interpolation is continuous there.
inline std::vector<Group> azimuth_groups(D local,const simularity::GrmhdGrid& grid){
    const double period=grid.dx[2]*grid.n3;
    std::vector<Group> result;
    auto add=[&](I v,I derivative){
        I bounded(std::max(0.,v.lo),std::min(period,v.hi));
        auto q=groups(D(bounded,derivative),0.,grid.dx[2]);
        result.insert(result.end(),q.begin(),q.end());
    };
    for(D principal:principal_angles(local)){
        if(principal.v.lo<=0)
            add(I(principal.v.lo,std::min(0.,principal.v.hi))+I(period),principal.d);
        if(principal.v.hi>=0)
            add(I(std::max(0.,principal.v.lo),principal.v.hi),principal.d);
    }
    if(result.empty())throw std::domain_error("no wrapped azimuth groups");
    return result;
}
inline std::array<double,8> corner(const simularity::GrmhdGrid&g,int i,int j,int k){
    i=std::clamp(i,0,g.n1-1);int s=1;
    while(j<0||j>=g.n2){j=j<0?-1-j:2*g.n2-1-j;s=-s;}
    k%=g.n3;if(k<0)k+=g.n3;
    const double* p=g.primitive(i,j,k);std::array<double,8> out;
    for(int m=0;m<8;++m){
        if(!std::isfinite(p[m]))throw std::domain_error("nonfinite corner primitive");
        out[m]=p[m];
    }
    if(s<0){out[3]=-out[3];out[6]=-out[6];}return out;
}
inline std::array<D,8> primitive_box(const simularity::GrmhdGrid&g,Group x,Group y,Group z){
    std::array<std::array<double,8>,8> corners;
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)for(int k=0;k<2;++k)
        corners[4*i+2*j+k]=corner(g,x.index+i,y.index+j,z.index+k);
    auto mix=[](D a,D b,D w){return a+(b-a)*w;};
    std::array<D,8> p;
    for(int m=0;m<8;++m){
        std::array<D,8> v;
        double lo=corners[0][m],hi=lo;
        for(int j=0;j<8;++j){double t=corners[j][m];v[j]=D(t);lo=std::min(lo,t);hi=std::max(hi,t);}
        D q=mix(mix(mix(v[0],v[1],z.weight),mix(v[2],v[3],z.weight),y.weight),
                mix(mix(v[4],v[5],z.weight),mix(v[6],v[7],z.weight),y.weight),x.weight);
        p[m]=D(I(std::max(lo,q.v.lo),std::min(hi,q.v.hi)),q.d);
    }
    return p;
}
inline D event(const Context&ctx,const std::array<D,8>&p,Box b){
    if(p[0].v.lo<=0)throw std::domain_error("density sign unresolved");
    auto t=ctx.theta(b.x2);
    D theta1=-.5*b.blend*(t.J-t.G);
    D theta2=(1-b.blend)*t.Gp+b.blend*t.Jp;
    D a(ctx.c.a),Sigma=sq(b.r)+sq(a)*sq(b.ct),A=1+2*b.r/Sigma;
    auto transform=[&](int i){
        return std::array<D,3>{b.r*p[i],theta1*p[i]+theta2*p[i+1],p[i+2]};
    };
    auto U=transform(2),B=transform(5);
    auto dot=[&](const std::array<D,3>&v,const std::array<D,3>&w){
        return A*(v[0]-a*b.s2*v[2])*(w[0]-a*b.s2*w[2])+Sigma*v[1]*w[1]+Sigma*b.s2*v[2]*w[2];
    };
    auto norm=[&](const std::array<D,3>&v){
        return A*sq(v[0]-a*b.s2*v[2])+Sigma*sq(v[1])+Sigma*b.s2*sq(v[2]);
    };
    return norm(B)+sq(dot(U,B))-ctx.sigma_cut*p[0]*A*(1+norm(U));
}
struct Result{bool outside=false;D bound;bool clipped=false;bool derivative_valid=true;bool branch_possible=false;};
inline Result bound(const Context&ctx,const std::array<radial_interval::P,3>& p,
                    double lo,double hi,const simularity::Vec3& mid,bool clip_domain=false){
    auto b=coordinate_box(ctx,p,lo,hi,mid);
    double start=ctx.grid.startx[0],stop=ctx.grid.stopx()[0];
    if(b.x1.v.hi<start||b.x1.v.lo>stop)return {true,{}};
    bool clipped=b.x1.v.lo<start||b.x1.v.hi>stop;
    if(clipped){
        if(!clip_domain)throw std::domain_error("radial grid boundary");
        b.x1.v=I(std::max(start,b.x1.v.lo),std::min(stop,b.x1.v.hi));
    }
    auto X=groups(b.x1,ctx.grid.startx[0],ctx.grid.dx[0]);
    auto Y=groups(b.x2,ctx.grid.startx[1],ctx.grid.dx[1]);
    auto Z=azimuth_groups(b.x3,ctx.grid);
    bool first=true;D v;
    for(auto x:X)for(auto y:Y)for(auto z:Z){
        D q=event(ctx,primitive_box(ctx.grid,x,y,z),b);
        v=first?q:hull(v,q);first=false;
    }
    if(first)throw std::domain_error("empty stencil");
    const bool branch=principal_branch_possible(b) || principal_angles(b.x3).size()!=1;
    return {false,v,clipped,!clipped&&!branch,branch};
}
}
