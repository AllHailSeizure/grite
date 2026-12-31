#pragma once
// Internal radial-event enclosure. Strict IEEE-754 binary64, FE_TONEAREST, no FTZ/DAZ,
// no fast-math/FMA contraction. Polynomial enclosure, not physical path error.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <utility>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include <string>
#include <cstddef>
namespace radial_interval {
inline void require_ieee(){
    static_assert(sizeof(double)==sizeof(std::uint64_t));
    // Volatile operands force actual runtime arithmetic, not constant-folded
    // subnormal results; inspect bits so DAZ cannot alter comparisons.
    volatile double tiny=std::numeric_limits<double>::denorm_min();
    volatile double normal=std::numeric_limits<double>::min();
    volatile double half=.5;
    double doubled=tiny+tiny;
    double halved=normal*half;
    if(std::fegetround()!=FE_TONEAREST||!std::numeric_limits<double>::is_iec559
       ||std::numeric_limits<double>::digits!=53
       ||std::bit_cast<std::uint64_t>(doubled)!=2
       ||std::bit_cast<std::uint64_t>(halved)!=0x0008000000000000ULL)
        throw std::domain_error("requires round-to-nearest binary64 with gradual underflow");
}
struct I {
    double lo, hi;
    I(double l, double h):lo(l),hi(h) {
        if (!std::isfinite(l)||!std::isfinite(h)||l>h)
            throw std::domain_error("invalid interval");
    }
    explicit I(double x=0):I(x,x){}
    int sign() const { return lo>0?1:hi<0?-1:lo==0&&hi==0?0:2; }
};
inline I operator-(I a){return I(-a.hi,-a.lo);}
inline double down(double x){return std::nextafter(x,-std::numeric_limits<double>::infinity());}
inline double up(double x){return std::nextafter(x,std::numeric_limits<double>::infinity());}
inline I operator+(I a,I b) {
    if(a.sign()==0)return b;
    if(b.sign()==0)return a;
    if(a.lo==a.hi&&b.lo==b.hi&&a.lo==-b.lo)return I();
    return I(down(a.lo+b.lo),up(a.hi+b.hi));
}
inline I operator*(I a,I b) {
    if(a.sign()==0||b.sign()==0)return I();
    if(a.lo==1&&a.hi==1)return b;
    if(b.lo==1&&b.hi==1)return a;
    std::array<double,4> q={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
    for(auto v:q)if(!std::isfinite(v))throw std::domain_error("interval overflow");
    auto [mn,mx]=std::minmax_element(q.begin(),q.end());
    return I(down(*mn),up(*mx));
}
inline I operator/(I a,I b){
    if(b.lo<=0&&b.hi>=0)throw std::domain_error("interval division through zero");
    return a*I(down(1/b.hi),up(1/b.lo));
}
using P=std::vector<I>;
inline P add(const P&a,const P&b) {
    P p(std::max(a.size(),b.size()));
    for(std::size_t i=0;i<p.size();++i)p[i]=(i<a.size()?a[i]:I())+(i<b.size()?b[i]:I());
    return p;
}
inline P mul(const P&a,const P&b) {
    P p(a.size()+b.size()-1);
    for(std::size_t i=0;i<a.size();++i)for(std::size_t j=0;j<b.size();++j)p[i+j]=p[i+j]+a[i]*b[j];
    return p;
}
inline P scale(P a,I s){for(auto&v:a)v=v*s;return a;}
inline P dense_component(double y,const std::array<double,7>&f){
    require_ieee();
    P p{I()};
    for(int j=6;j>=0;--j)p=mul(add(p,{I(f[j])}),((6-j)%2==0)?P{I(),I(1)}:P{I(1),I(-1)});
    return add(p,{I(y)});
}
inline P radial(const std::array<P,3>&p,double a,double r){
    require_ieee();
    if(!(r>0))throw std::invalid_argument("radius");
    I a2=I(a)*I(a),r2=I(r)*I(r);
    auto sq=add(add(mul(p[0],p[0]),mul(p[1],p[1])),mul(p[2],p[2]));
    return add(add({r2*r2+r2*a2},scale(sq,-r2)),scale(mul(p[2],p[2]),-a2));
}
inline int choose(int n,int k){
    int z=1;for(int j=1;j<=k;++j)z=z*(n-j+1)/j;return z;
}
inline P bernstein(P p){
    while(p.size()>1&&p.back().sign()==0)p.pop_back();
    int n=int(p.size())-1;
    if(n<0||n>14)throw std::invalid_argument("degree");
    P b(n+1);
    for(int i=0;i<=n;++i)for(int k=0;k<=i;++k)b[i]=b[i]+p[k]*(I(choose(i,k))/I(choose(n,k)));
    return b;
}
inline std::pair<P,P> split(P a){
    P l{a.front()},r{a.back()};
    while(a.size()>1){
        for(std::size_t j=0;j+1<a.size();++j)a[j]=a[j]*I(.5)+a[j+1]*I(.5);
        a.pop_back();l.push_back(a.front());r.push_back(a.back());
    }
    std::reverse(r.begin(),r.end());return {l,r};
}
inline int variations(const P&p){
    int v=0,prev=0;
    for(auto i:p){int s=i.sign();if(s==2)return -1;if(s){if(prev&&prev!=s)++v;prev=s;}}
    return v;
}
struct Region{double lo,hi; bool exact;};
struct Result {std::vector<Region> roots,unresolved; int visited=0;};
inline I evaluate(P a,double u){
    I v(u),w(1-u);
    while(a.size()>1){
        for(std::size_t j=0;j+1<a.size();++j)a[j]=a[j]*w+a[j+1]*v;
        a.pop_back();
    }
    return a.front();
}
struct Bracket{double lo,hi;bool complete;};
inline Bracket shrink_single(const P&co,double lo,double hi,int bits,int max_depth,int d,int& visited,int max_nodes){
    double a=0,b=1,width=hi-lo,eps=std::ldexp(1.,-bits),grid=std::ldexp(1.,max_depth-d);
    int left=co.front().sign();
    auto exact_grid=[grid](double u){return std::floor(u*grid)==u*grid;};
    for(int i=0;i<max_depth-d;++i){
        if((b-a)*width<=eps)return {lo+width*a,lo+width*b,true};
        double m=(a+b)*.5;
        if(!exact_grid(m))break;
        if(visited>=max_nodes)break;
        ++visited;int s=evaluate(co,m).sign();
        if(s==left)a=m;
        else if(s==-left)b=m;
        else if(s==0)return {lo+width*m,lo+width*m,true};
        else{
            if((b-a)*width<=std::ldexp(1.,1-max_depth))break;
            const double old_a=a,old_b=b;
            for(double u:{(a+m)*.5,(m+b)*.5}){
                if(!(a<u&&u<b)||!exact_grid(u))continue;
                if(visited>=max_nodes)break;
                ++visited;s=evaluate(co,u).sign();
                if(s==left)a=u;
                else if(s==-left)b=u;
                else if(s==0)return {lo+width*u,lo+width*u,true};
            }
            if(a==old_a&&b==old_b)break;
        }
    }
    return {lo+width*a,lo+width*b,(b-a)*width<=eps};
}
inline Result isolate(P p,int bits=24,int max_depth=48,int max_nodes=10000){
    if(bits<1||bits>max_depth||max_depth>52||max_nodes<1)throw std::invalid_argument("budget");
    require_ieee();
    P b=bernstein(std::move(p));Result out;
    if(std::all_of(b.begin(),b.end(),[](I a){return a.sign()==0;})){
        out.unresolved.push_back({0,1,false});return out;
    }
    struct Node{double lo,hi; P b; int d;};
    std::vector<Node> stack{{0,1,std::move(b),0}};
    double eps=std::ldexp(1.,-bits);
    while(!stack.empty()){
        Node n=std::move(stack.back());stack.pop_back();
        if(out.visited>=max_nodes){out.unresolved.push_back({n.lo,n.hi,false});
            for(auto&x:stack)out.unresolved.push_back({x.lo,x.hi,false});
            break;
        }
        ++out.visited;
        if(n.b.front().sign()==0)out.roots.push_back({n.lo,n.lo,true});
        if(n.b.back().sign()==0)out.roots.push_back({n.hi,n.hi,true});
        int v=variations(n.b);
        if(v==0)continue;
        int s0=n.b.front().sign(),s1=n.b.back().sign();
        if((s0==1||s0==-1)&&s1==-s0){
            bool positive=true,negative=true;
            for(std::size_t i=1;i<n.b.size();++i){
                int s=(n.b[i]+-n.b[i-1]).sign();positive&=s==1;negative&=s==-1;
            }
            if(positive||negative)v=1;
        }
        if(v==1&&(s0==1||s0==-1)&&s1==-s0){
            auto q=shrink_single(n.b,n.lo,n.hi,bits,max_depth,n.d,out.visited,max_nodes);
            if(q.complete)out.roots.push_back({q.lo,q.hi,q.lo==q.hi});
            else out.unresolved.push_back({q.lo,q.hi,false});
            continue;
        }
        if(v==1&&n.hi-n.lo<=eps){out.roots.push_back({n.lo,n.hi,false});continue;}
        if(n.d>=max_depth||(v==-1&&n.hi-n.lo<=eps)){
            out.unresolved.push_back({n.lo,n.hi,false});continue;}
        auto [l,r]=split(n.b);double mid=(n.lo+n.hi)*.5;
        if(v==1&&l.back().sign()==2){out.unresolved.push_back({n.lo,n.hi,false});continue;}
        stack.push_back({mid,n.hi,std::move(r),n.d+1});
        stack.push_back({n.lo,mid,std::move(l),n.d+1});
    }
    auto order=[](Region a,Region b){return a.lo==b.lo?a.hi<b.hi:a.lo<b.lo;};
    std::sort(out.roots.begin(),out.roots.end(),order);
    out.roots.erase(std::unique(out.roots.begin(),out.roots.end(),[](Region a,Region b){return a.lo==b.lo&&a.hi==b.hi&&a.exact==b.exact;}),out.roots.end());
    std::sort(out.unresolved.begin(),out.unresolved.end(),order);return out;
}
}
