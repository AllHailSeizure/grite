#include "../../src/radial_monotone_exact.hpp"
#include "../../src/radial_emitter.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>
static void require(bool ok){if(!ok)throw std::runtime_error("exact radial sign verification failed");}
int main(int argc,char**argv){
    require(argc==2);
    std::ifstream f(argv[1]);require(bool(f));
    int count=0;require(bool(f>>count));require(count==150);
    std::array<double,3> y;
    std::array<std::array<double,7>,3> dense;
    double a,r;
    auto read_state=[&](){
        for(auto& x:y)require(bool(f>>x));
        for(auto& row:dense)for(auto& x:row)require(bool(f>>x));
        require(bool(f>>a>>r));
    };
    for(int i=0;i<count;++i){
        read_state();double u;int expected;require(bool(f>>u>>expected));
        require(radial_exact::sign(y,dense,a,r,u)==expected);
    }
    require(bool(f>>count));require(count==3);
    for(int i=0;i<count;++i){
        read_state();double lo,hi;require(bool(f>>lo>>hi));
        auto ans=radial_exact::monotone(y,dense,a,r);
        require(ans.unresolved.empty()&&ans.roots.size()==1);
        require(ans.roots[0].lo<=lo&&hi<=ans.roots[0].hi);
        require(!radial_exact::monotone(y,dense,a,r,50,1).unresolved.empty());
    }
    std::string extra;require(!(f>>extra));
    std::array<double,3> start{-2,0,0};
    std::array<std::array<double,7>,3> crossing{};
    crossing[0][0]=4.;
    require(!radial_exact::monotone(start,crossing,0.,1.).unresolved.empty());
    // A mathematically tangent dense segment must not be silently declared
    // empty merely because all finite samples have the same sign.
    simularity::DenseSegment tangent;
    tangent.t_old=0.;tangent.t=1.;tangent.n=8;
    tangent.y_old={0.,-1.,10.,0.,-1.,1.,0.,0.};
    tangent.F.assign(56,0.);tangent.F[1]=2.;
    bool handled=false;
    try{
        auto plan=simularity::radial_emitter::cuts(tangent,0.,10.,1.);
        handled=!plan.roots.empty();
    }catch(const std::runtime_error& e){
        handled=std::string(e.what()).find("emitting radius")!=std::string::npos;
    }
    require(handled);
    auto clipped=simularity::radial_emitter::cuts(tangent,0.,10.,.25);
    require(clipped.roots.empty()&&!clipped.inside(.125));
    std::cout<<"exact radial dyadic tests passed\n";
}
