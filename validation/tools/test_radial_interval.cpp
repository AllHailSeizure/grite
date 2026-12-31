// Generated deterministic controls from exact-rational DOP853 polynomial oracle.
#include "radial_interval.hpp"
#include <array>
#include <iostream>
#include <fstream>
#include <stdexcept>
using namespace radial_interval;
static void require(bool b){if(!b)throw std::runtime_error("radial interval verification failed");}
void check(std::array<double,3> y,std::array<std::array<double,7>,3> f,double a,double r,
           const std::vector<Region>&oracle,bool required_complete){
    std::array<P,3> coords{dense_component(y[0],f[0]),dense_component(y[1],f[1]),dense_component(y[2],f[2])};
    auto result=isolate(radial(coords,a,r));
    if(required_complete)require(result.unresolved.empty());
    // Every exact oracle bracket enclosed by a certified or unresolved region.
    std::vector<Region> all=result.roots;all.insert(all.end(),result.unresolved.begin(),result.unresolved.end());
    std::sort(all.begin(),all.end(),[](Region x,Region y){return x.lo<y.lo;});
    for(auto o:oracle){
        double progressed=o.lo;bool seen=false;
        for(auto x:all)if(x.lo<=progressed&&x.hi>=progressed){seen=true;progressed=std::max(progressed,x.hi);}
        require(seen&&progressed>=o.hi);
    }
    // No invented roots; each certified bracket must include one oracle root.
    for(auto x:result.roots){
        int n=0;for(auto o:oracle)if(x.lo<=o.lo&&x.hi>=o.hi)++n;
        require(n==1);
    }
    if(result.unresolved.empty())require(result.roots.size()==oracle.size());
}
int main(int argc,char**argv){
require(argc==2);std::ifstream input(argv[1]);require(bool(input));
int cases=0,total_roots=0;require(bool(input>>cases));require(cases==66);
for(int i=0;i<cases;++i){
    std::array<double,3> y;std::array<std::array<double,7>,3> f;
    double a,r;int count,complete;
    for(double& x:y)require(bool(input>>x));
    for(auto& row:f)for(double& x:row)require(bool(input>>x));
    require(bool(input>>a>>r>>count>>complete));
    require(count>=0&&count<=14&&(complete==0||complete==1));
    std::vector<Region> oracle;for(int j=0;j<count;++j){
        double lo,hi;int exact;require(bool(input>>lo>>hi>>exact));
        require(lo>=0&&hi<=1&&lo<=hi&&(exact==0||exact==1));
        oracle.push_back({lo,hi,bool(exact)});
    }
    total_roots+=count;check(y,f,a,r,oracle,bool(complete));
}
std::string extra;require(!(input>>extra));require(total_roots==30);
auto dyadic=isolate({I(-.25),I(1)});require(dyadic.unresolved.empty()&&dyadic.roots.size()==1&&dyadic.roots[0].lo<=.25&&dyadic.roots[0].hi>=.25);
auto tangent=isolate({I(.25),I(-1),I(1)});
require(tangent.roots.empty()&&!tangent.unresolved.empty());
require(!isolate({I(-.3),I(1)},24,48,1).unresolved.empty());
require(isolate({I(0),I(0)}).roots.empty());
const int saved=std::fegetround();
if(std::fesetround(FE_UPWARD)==0){bool rejected=false;try{(void)isolate({I(-.3),I(1)});}catch(const std::domain_error&){rejected=true;}std::fesetround(saved);require(rejected);}
std::cout<<"native interval controls passed\n";
}
