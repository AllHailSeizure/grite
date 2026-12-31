#pragma once
// Experimental native enclosure of represented FMKS stencil/domain crossings.
// Each possible root is retained; no finite sign scan is used to prune.
#include "native_sigma_interval.hpp"
#include <map>
#include <tuple>
namespace grid_transitions {
using namespace sigma_interval;
struct Event {int axis,kind,index;}; // kind 0 center, 1 start, 2 stop, 3 principal azimuth branch
struct Hit{Event e;double lo,hi;bool proved_unique;};
struct Result{std::vector<Hit> hits;std::vector<std::pair<double,double>> unresolved;std::size_t evaluations=0;};
struct Curve{
    const Context&ctx;
    std::array<double,3> y;
    std::array<std::array<double,7>,3> f;
    std::array<radial_interval::P,3> p;
    std::map<std::pair<double,double>,Box> cache;
    std::map<std::tuple<double,double,int>,D> axis_cache;
    std::size_t evaluations=0,max_evaluations=20000;
    Curve(const Context& c,const std::array<double,3>& yy,const std::array<std::array<double,7>,3>& ff)
      :ctx(c),y(yy),f(ff),p{radial_interval::dense_component(y[0],f[0]),radial_interval::dense_component(y[1],f[1]),radial_interval::dense_component(y[2],f[2])}{}
    simularity::Vec3 mid(double u)const{
        simularity::Vec3 x{};
        for(int j=0;j<3;++j){
            double z=0;for(int k=6;k>=0;--k)z=(z+f[j][k])*(((6-k)%2==0)?u:(1-u));
            x[j]=z+y[j];
        }
        return x;
    }
    const Box& box(double a,double b){
        auto key=std::pair{a,b};auto it=cache.find(key);
        if(it!=cache.end())return it->second;
        if(evaluations>=max_evaluations)throw std::overflow_error("grid transition evaluation budget");
        ++evaluations;return cache.emplace(key,coordinate_box(ctx,p,a,b,mid(a+.5*(b-a)))).first->second;
    }
    D coord(const Box&b,int axis)const{return axis==0?b.x1:axis==1?b.x2:b.x3;}
    D value(double a,double b,Event e){
        // Candidate inventory still checks a full coordinate box. Component
        // evaluation is only for event refinement inside a parent box that
        // passed that admission check; this is not a general inverse or
        // route-classification oracle. Reuse the exact component formulas.
        D x;
        const auto full=cache.find({a,b});
        if(full!=cache.end()||e.axis==1){
            const auto& b0=full!=cache.end()?full->second:box(a,b);
            if(e.kind==3){
                if(b0.azimuth_T.v.hi>=0)throw std::domain_error("principal branch relevance unresolved");
                return b0.azimuth_O;
            }
            x=coord(b0,e.axis);
        }else{
            const int component=e.kind==3?3:e.axis;
            auto key=std::tuple{a,b,component};auto found=axis_cache.find(key);
            if(found!=axis_cache.end())x=found->second;
            else{
                if(evaluations>=max_evaluations)throw std::overflow_error("grid transition evaluation budget");
                ++evaluations;auto raw=radial_coordinates(ctx,p,a,b);
                if(component==0)x=log(raw.r);
                else{
                    auto [T,O]=azimuth_components(ctx,raw);
                    if(component==3){
                        if(T.v.hi>=0)throw std::domain_error("principal branch relevance unresolved");
                        x=O;
                    }else{
                        auto m=mid(a+.5*(b-a));
                        auto anchor=simularity::grmhd_cartesian_to_native(ctx.c,ctx.g,m[0],m[1],m[2]);
                        x=azimuth_coordinate(T,O,anchor[2]);
                    }
                }
                axis_cache.emplace(key,x);
            }
            if(e.kind==3)return x;
        }
        if(e.kind==1)return x-ctx.grid.startx[e.axis];
        if(e.kind==2)return x-ctx.grid.stopx()[e.axis];
        if(e.axis==2){
            auto principal=principal_angles(x);
            if(principal.size()!=1)
                throw std::domain_error("azimuth center across branch");
            x=principal.front();
        }
        D f0=(x-(ctx.grid.startx[e.axis]+.5*ctx.grid.dx[e.axis]))/ctx.grid.dx[e.axis];
        return f0-e.index;
    }
    std::vector<Event> candidates(const Box&b){
        std::vector<Event> ev;
        const int ns[3]={ctx.grid.n1,ctx.grid.n2,ctx.grid.n3};
        for(int axis=0;axis<3;++axis){
            D q=coord(b,axis);
            if(axis<2){
                if(q.v.lo<=ctx.grid.startx[axis]&&q.v.hi>=ctx.grid.startx[axis])ev.push_back({axis,1,0});
                if(q.v.lo<=ctx.grid.stopx()[axis]&&q.v.hi>=ctx.grid.stopx()[axis])ev.push_back({axis,2,0});
            }
            if(ns[axis]==1)continue;
            // Principal branch itself is O=0 with T<0. O is a continuous
            // mathematical function even though principal phi jumps. Split
            // broad ambiguous boxes before trying to assert branch relevance.
            std::vector<D> alternatives{q};
            if(axis==2){
                alternatives=principal_angles(q);
                if(principal_branch_possible(b)){
                    if(b.azimuth_T.v.hi>=0)
                        throw std::domain_error("principal branch relevance unresolved");
                    ev.push_back({2,3,0});
                }
            }
            for(D angle:alternatives){
            I f0=(angle-(ctx.grid.startx[axis]+.5*ctx.grid.dx[axis])).v/I(ctx.grid.dx[axis]);
            if(f0.lo < -1e8||f0.hi>1e8||f0.hi-f0.lo>512)throw std::domain_error("too many potential stencil thresholds");
            int lo=int(std::ceil(f0.lo)),hi=int(std::floor(f0.hi));
            if(axis<2){lo=std::max(0,lo);hi=std::min(ns[axis]-1,hi);}
            if(axis==2&&alternatives.size()!=1&&lo<=hi)
                throw std::domain_error("azimuth center across possible branch");
            for(int k=lo;k<=hi;++k)ev.push_back({axis,0,k});
            }
        }
        return ev;
    }
};
inline void refine(Curve& curve,Event e,double lo,double hi,double tol,Result& res,int depth=0){
    bool unique=false;
    try{
        // Contract by interval Newton when derivative is bounded away from
        // zero. Any root must lie in the contracted range by mean value theorem.
        for(int k=0;k<12;++k){
            D h=curve.value(lo,hi,e);
            if(h.v.sign()==1||h.v.sign()==-1){if(unique)res.unresolved.push_back({lo,hi});return;}
            if(h.d.sign()!=1&&h.d.sign()!=-1)break;
            int l=curve.value(lo,lo,e).v.sign(),r=curve.value(hi,hi,e).v.sign();
            if(l&&l!=2&&r==l){if(unique)res.unresolved.push_back({lo,hi});return;}
            if(l!=2&&r!=2&&l==-r&&l!=0)unique=true;
            if(l==0){res.hits.push_back({e,lo,lo,true});return;}
            if(r==0){res.hits.push_back({e,hi,hi,true});return;}
            if(hi-lo<=tol)break;
            double m=lo+.5*(hi-lo);
            I n=I(m)+-(curve.value(m,m,e).v/h.d);
            double a=std::max(lo,n.lo),b=std::min(hi,n.hi);
            if(a>b){if(unique)res.unresolved.push_back({lo,hi});return;}
            if(b-a>=.85*(hi-lo))break;
            lo=a;hi=b;
        }
        D h=curve.value(lo,hi,e);
        if(h.v.sign()==1||h.v.sign()==-1){if(unique)res.unresolved.push_back({lo,hi});return;}
        if(hi-lo<=tol){res.hits.push_back({e,lo,hi,unique});return;}
    }catch(const std::domain_error&){
        // Broad coordinate/enclosure failures are subdivided rather than
        // assumed empty. The global work/depth guards remain strict.
    }catch(const std::overflow_error&){
        res.unresolved.push_back({lo,hi});return;
    }
    if(depth>=48||hi-lo<=tol){res.unresolved.push_back({lo,hi});return;}
    double m=lo+.5*(hi-lo);
    if(!(lo<m&&m<hi)){res.unresolved.push_back({lo,hi});return;}
    refine(curve,e,lo,m,tol,res,depth+1);
    refine(curve,e,m,hi,tol,res,depth+1);
}
inline void inventory(Curve& curve,double lo,double hi,double tol,Result&res,int depth=0){
    std::vector<Event> candidates;
    try{candidates=curve.candidates(curve.box(lo,hi));}
    catch(const std::overflow_error&){res.unresolved.push_back({lo,hi});return;}
    catch(const std::domain_error&){
        if(depth>=48||hi-lo<=tol){res.unresolved.push_back({lo,hi});return;}
        double m=lo+.5*(hi-lo);
        if(!(lo<m&&m<hi)){res.unresolved.push_back({lo,hi});return;}
        inventory(curve,lo,m,tol,res,depth+1);inventory(curve,m,hi,tol,res,depth+1);return;
    }
    for(Event e:candidates)refine(curve,e,lo,hi,tol,res);
}
inline Result locate(Curve&curve,double end,double tol){
    if(!(end>0&&end<=1&&tol>0&&tol<=1))throw std::invalid_argument("invalid transition interval controls");
    Result out;inventory(curve,0,end,tol,out);
    for(auto& h:out.hits)if(h.e.axis==2&&h.e.kind==0){h.e.index%=curve.ctx.grid.n3;if(h.e.index<0)h.e.index+=curve.ctx.grid.n3;}
    std::sort(out.hits.begin(),out.hits.end(),[](const Hit&a,const Hit&b){
        return std::tie(a.e.axis,a.e.kind,a.e.index,a.lo,a.hi)<std::tie(b.e.axis,b.e.kind,b.e.index,b.lo,b.hi);
    });
    std::vector<Hit> merged;
    for(auto h:out.hits){
        if(!merged.empty()){
            auto& m=merged.back();
            if(std::tie(h.e.axis,h.e.kind,h.e.index)==std::tie(m.e.axis,m.e.kind,m.e.index)&&h.lo<=m.hi){
                m.hi=std::max(m.hi,h.hi);m.proved_unique=false;continue;
            }
        }
        merged.push_back(h);
    }
    out.hits=std::move(merged);out.evaluations=curve.evaluations;return out;
}
}
