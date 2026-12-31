#include "scalar_transfer_map.hpp"
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace scalar_transfer_map;
void require(bool cond,const char* msg) {
    if (!cond) throw std::runtime_error(msg);
}
void close(double actual,double desired,double rel,double abs=0) {
    if (!(std::abs(actual-desired)<=abs+rel*std::abs(desired))) {
        std::cerr.precision(17);
        std::cerr<<"comparison: "<<actual<<" expected "<<desired<<"\n";
        throw std::runtime_error("scalar reference comparison failed");
    }
}
template<class F> void rejects(F f,const char* msg) {
    try { f(); }
    catch (const std::exception& e) {
        require(std::string(e.what()).find(msg)!=std::string::npos,e.what());
        return;
    }
    throw std::runtime_error("expected scalar quadrature failure");
}
int main(int argc,char** argv) {
    require(argc==2,"missing native scalar fixture");
    std::ifstream file(argv[1]);
    require(bool(file),"missing scalar fixture file");
    const Controls c{1.,1e-8,1e-12,1e-12,1.,20,50000,1500000};
    using Fn=std::function<Coefficients(double)>;
    struct Case {std::string name; Fn fn; std::vector<double> edges;};
    constexpr double root=.3141592653;
    const std::vector<Case> cases{
        {"slab",[](double){return Coefficients{2.,.3};},{0,4}},
        {"variable",[](double t){return Coefficients{.2+std::pow(std::sin(t),2),.1+.25*t*t};},{0,3}},
        {"disjoint",[](double t){
            if (.2<t && t<.3) return Coefficients{2.,.4};
            if (.8<t && t<.800001) return Coefficients{3e4,5e4};
            return Coefficients{0,0};
        },{0,.2,.3,.8,.800001,1}},
        {"kink",[=](double t){return Coefficients{1+500*std::abs(t-root),.2};},{0,root,1}},
        {"crossing",[](double t){return .53491001<t&&t<.53491002?
            Coefficients{1e6,2e7}:Coefficients{0,0};},{0,.53491001,.53491002,1}},
        {"vacuum",[](double){return Coefficients{0,0};},{0,1}}
    };
    for (const auto& test:cases) {
        std::string name;
        double ref_j,ref_tau,py_j,py_tau;
        require(bool(file>>name>>ref_j>>ref_tau>>py_j>>py_tau) && name==test.name,"bad fixture");
        for (double cap:{1.,.5}) {
            auto controls=c;
            controls.max_panel=cap;
            const auto r=integrate(test.fn,test.edges,controls);
            close(r.source,ref_j,2e-9,1e-13);
            close(r.tau,ref_tau,2e-12,1e-13);
            close(r.source,py_j,2e-9,1e-13);
            close(r.tau,py_tau,2e-12,1e-13);
            require(r.estimated_source_error<=c.atol_source+c.rtol*r.source,"global source budget");
            require(r.estimated_tau_error<=c.atol_tau+c.rtol*r.tau,"global optical-depth budget");
            require(r.unique_samples>0 && r.unique_samples<=c.max_samples,"sample accounting");
            require(r.accepted_panels>=r.initial_panels && r.maximum_depth<=c.max_depth,"panel accounting");
            std::cout<<name<<" cap "<<cap<<" source "<<r.source<<" tau "<<r.tau
                     <<" panels "<<r.accepted_panels<<" samples "<<r.unique_samples<<"\n";
        }
    }
    std::string extra;
    require(!(file>>extra),"unexpected fixture data");
    const std::vector<double> one{0,1};
    auto thick=[](double){return Coefficients{1.,10000.};};
    auto r=integrate(thick,one,c);
    close(r.source,1e-4,1e-8,1e-12);
    close(r.tau,10000.,1e-12);
    require(r.accepted_panels>=10000,"optical-depth guard failed");
    std::cout<<"thick panels "<<r.accepted_panels<<" samples "<<r.unique_samples<<" source "<<r.source<<"\n";
    auto controls=c;
    controls.max_panels=32;
    rejects([&]{integrate(thick,one,controls);},"budget");
    controls=c; controls.max_depth=0;
    rejects([&]{integrate(thick,one,controls);},"unresolved");
    rejects([&]{integrate([](double t){return Coefficients{std::exp(10*t),.1};},one,controls);},"depth");
    controls=c; controls.max_samples=10;
    rejects([&]{integrate(thick,one,controls);},"sample budget");
    controls=c; controls.max_panel=.1; controls.max_panels=1;
    rejects([&]{integrate(thick,one,controls);},"initial scalar panel budget");
    for (auto bad: {Coefficients{-1.,1.},Coefficients{1.,-1.},
                    Coefficients{std::numeric_limits<double>::quiet_NaN(),1.},
                    Coefficients{1.,std::numeric_limits<double>::infinity()}})
        rejects([&]{integrate([=](double){return bad;},one,c);},"nonfinite");
    const std::vector<double> duplicate{0,0};
    rejects([&]{integrate(thick,duplicate,c);},"edges");
    const std::vector<double> unadvanceable{1,std::nextafter(1.,2.)};
    rejects([&]{integrate(thick,unadvanceable,c);},"interior");
    controls=c; controls.atol_source=0;
    rejects([&]{integrate(thick,one,controls);},"controls");
    // At tau ~800 exp(-tau) underflows; a large but finite next source
    // must still contribute a representable amount, no implicit cutoff.
    const std::vector<double> late{0,1,2};
    const auto attenuated=integrate([](double t){
        return t<1?Coefficients{0,800}:Coefficients{1e300,0};
    },late,c);
    close(attenuated.source,std::exp(std::log(1e300)-800),2e-11);
    close(attenuated.tau,800.,1e-12);
}
