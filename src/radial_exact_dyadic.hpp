#pragma once
// Exact dyadic signs for finite binary64 inputs, internal bounded fallback.
// Bounded dynamic unsigned limbs, no external multiprecision dependency.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>
#include <utility>
namespace radial_exact {
using Words=std::vector<std::uint32_t>;
constexpr std::size_t max_words=512; // 16384 bits, fail closed
inline void trim(Words& w){while(!w.empty()&&!w.back())w.pop_back();}
inline void check(std::size_t n){if(n>max_words)throw std::overflow_error("exact dyadic word budget");}
inline Words shifted(const Words& a,int n) {
    if(n<0)throw std::logic_error("negative shift");
    if(a.empty())return {};
    std::size_t k=static_cast<std::size_t>(n/32);int b=n%32;
    check(a.size()+k+1);Words out(a.size()+k+1);
    std::uint64_t carry=0;
    for(std::size_t i=0;i<a.size();++i){
        std::uint64_t t=(std::uint64_t(a[i])<<b)|carry;
        out[i+k]=std::uint32_t(t);carry=t>>32;
    }
    out[a.size()+k]=std::uint32_t(carry);trim(out);return out;
}
inline int compare(const Words&a,const Words&b){
    if(a.size()!=b.size())return a.size()<b.size()?-1:1;
    for(std::size_t i=a.size();i>0;--i)if(a[i-1]!=b[i-1])return a[i-1]<b[i-1]?-1:1;
    return 0;
}
inline Words plus(const Words&a,const Words&b){
    std::size_t n=std::max(a.size(),b.size());check(n+1);Words out(n+1);
    std::uint64_t carry=0;
    for(std::size_t i=0;i<n;++i){
        std::uint64_t t=carry+(i<a.size()?std::uint64_t(a[i]):0)+(i<b.size()?std::uint64_t(b[i]):0);
        out[i]=std::uint32_t(t);carry=t>>32;
    }
    out[n]=std::uint32_t(carry);trim(out);return out;
}
inline Words minus(const Words&a,const Words&b){
    if(compare(a,b)<0)throw std::logic_error("negative magnitude subtraction");
    Words out(a.size());std::uint64_t borrow=0;
    for(std::size_t i=0;i<a.size();++i){
        std::uint64_t sub=borrow+(i<b.size()?std::uint64_t(b[i]):0);
        std::uint64_t ai=a[i];
        out[i]=std::uint32_t(ai-sub);borrow=ai<sub;
    }
    if(borrow)throw std::logic_error("invalid borrow");
    trim(out);return out;
}
inline Words times(const Words&a,const Words&b){
    if(a.empty()||b.empty())return {};
    check(a.size()+b.size());Words out(a.size()+b.size());
    for(std::size_t i=0;i<a.size();++i){
        std::uint64_t carry=0;
        for(std::size_t j=0;j<b.size();++j){
            std::uint64_t t=std::uint64_t(a[i])*b[j]+out[i+j]+carry;
            out[i+j]=std::uint32_t(t);carry=t>>32;
        }
        out[i+b.size()]=std::uint32_t(carry);
    }
    trim(out);return out;
}
struct D {
    Words mag;
    int exponent=0;
    bool negative=false;
    D()=default;
    explicit D(double x){
        auto u=std::bit_cast<std::uint64_t>(x);
        auto e=(u>>52)&0x7ff;auto m=u&0x000fffffffffffffULL;
        if(e==0x7ff)throw std::domain_error("nonfinite exact input");
        if(e)m|=0x0010000000000000ULL;
        if(!m)return;
        exponent=e?int(e)-1023-52:-1074;
        negative=(u>>63)!=0;
        mag={std::uint32_t(m),std::uint32_t(m>>32)};trim(mag);normalize();
    }
    D(Words w,int e,bool n):mag(std::move(w)),exponent(e),negative(n){normalize();}
    void normalize(){
        trim(mag);
        if(mag.empty()){exponent=0;negative=false;return;}
        std::size_t i=0;while(i<mag.size()&&mag[i]==0)++i;
        if(i){
            if(i>=mag.size())throw std::logic_error("invalid exact magnitude");
            const std::size_t remaining=mag.size()-i;
            for(std::size_t j=0;j<remaining;++j)mag[j]=mag[j+i];
            mag.resize(remaining);exponent+=int(32*i);
        }
        int b=std::countr_zero(mag[0]);
        if(b){
            for(std::size_t j=0;j<mag.size();++j)
                mag[j]=(mag[j]>>b)|((j+1<mag.size()?mag[j+1]:0)<<(32-b));
            exponent+=b;trim(mag);
        }
        if(exponent < -16384 || exponent>16384)throw std::overflow_error("exact dyadic exponent budget");
    }
    int sign()const{return mag.empty()?0:negative?-1:1;}
};
inline D operator-(D d){if(d.sign())d.negative=!d.negative;return d;}
inline D operator+(const D&a,const D&b){
    if(a.sign()==0)return b;
    if(b.sign()==0)return a;
    int e=std::min(a.exponent,b.exponent);
    auto x=shifted(a.mag,a.exponent-e),y=shifted(b.mag,b.exponent-e);
    if(a.negative==b.negative)return D(plus(x,y),e,a.negative);
    int c=compare(x,y);
    if(c==0)return {};
    return c>0?D(minus(x,y),e,a.negative):D(minus(y,x),e,b.negative);
}
inline D operator*(const D&a,const D&b){
    if(!a.sign()||!b.sign())return {};
    return D(times(a.mag,b.mag),a.exponent+b.exponent,a.negative!=b.negative);
}
inline D dense(double y,const std::array<double,7>&f,double u){
    if(!(u>=0&&u<=1))throw std::domain_error("invalid normalized parameter");
    D z,du(u),v=D(1)+-du;
    for(int i=6;i>=0;--i)z=(z+D(f[i]))*(((6-i)%2==0)?du:v);
    return z+D(y);
}
inline int sign(const std::array<double,3>&y,const std::array<std::array<double,7>,3>&f,double a,double r,double u){
    if(!(r>0))throw std::invalid_argument("positive radius");
    D x=dense(y[0],f[0],u),yy=dense(y[1],f[1],u),z=dense(y[2],f[2],u);
    D a2=D(a)*D(a),r2=D(r)*D(r),z2=z*z;
    return (r2*r2 + r2*a2 + -(r2*(x*x+yy*yy+z2)) + -(a2*z2)).sign();
}
}
