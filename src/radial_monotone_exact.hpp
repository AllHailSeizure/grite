#pragma once
// Exact dyadic sign fallback ONLY after interval Bernstein monotonicity proof.
#include "radial_interval.hpp"
#include "radial_exact_dyadic.hpp"
namespace radial_exact {
inline radial_interval::Result monotone(const std::array<double,3>& y,
    const std::array<std::array<double,7>,3>& f,double a,double r,int bits=50,int budget=128){
    using namespace radial_interval;
    if(bits<1||bits>52||budget<1)throw std::invalid_argument("root budget");
    std::array<P,3> c{dense_component(y[0],f[0]),dense_component(y[1],f[1]),dense_component(y[2],f[2])};
    auto b=bernstein(radial(c,a,r));
    Result result;bool ascending=true,descending=true;
    for(std::size_t i=1;i<b.size();++i){
        auto s=(b[i]+-b[i-1]).sign();
        ascending&=s==1;descending&=s==-1;
    }
    if(b.size()<2||(!ascending&&!descending)){
        result.unresolved.push_back({0,1,false});return result;
    }
    // Bisection decisions use the integer-evaluated real polynomial.
    auto eval=[&](double u){
        if(result.visited>=budget)throw std::runtime_error("exact sign budget");
        ++result.visited;
        return sign(y,f,a,r,u);
    };
    double lo=0,hi=1;
    try{
        int left=eval(lo),right=eval(hi);
        if(left==0){result.roots.push_back({0,0,true});return result;}
        if(right==0){result.roots.push_back({1,1,true});return result;}
        if(left==right)return result;
        const double eps=std::ldexp(1.,-bits);
        while(hi-lo>eps){
            double mid=(lo+hi)*.5;int s=eval(mid);
            if(s==0){result.roots.push_back({mid,mid,true});return result;}
            if(s==left)lo=mid;else hi=mid;
        }
        result.roots.push_back({lo,hi,false});return result;
    }catch(const std::runtime_error&){
        result.unresolved.push_back({lo,hi,false});return result;
    }
}
}
