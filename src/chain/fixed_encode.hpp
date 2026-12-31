#pragma once
#include <mpfr.h>

// Included after r2_engine.hpp. Fixed-point inverse canonical embedding for
// the two scales 2^56 and q2*q3/2^56. See review/chain_method.md.
namespace g3chain {
using namespace r2;
using SignedWide = __int128_t;
constexpr size_t Degree = 16384;
constexpr size_t Slots = Degree/2;
constexpr U Delta = U(1)<<56;
constexpr U prime_c(U c) { return (U(1)<<60)+1-(c<<15); }
constexpr U qs[] = {prime_c(5),prime_c(8),prime_c(248),prime_c(440),prime_c(3)};
constexpr Wide ONE = Wide(1)<<112;
constexpr Wide MaskNumerator = Wide(qs[2])*qs[3];
constexpr Real MaskScale = Real(MaskNumerator)/Delta;
constexpr Real ChildScale = Real(Delta)*Delta/qs[3];
constexpr Real OutputScale = Real(Delta)*Delta/qs[1];
struct Fixed {
    SignedWide re,im;
};
inline Wide mag(SignedWide a) { return Wide(a<0?-a:a); }
// floor(a*b / 2^112). The arguments are <2^114 and <=2^120. Each
// cross term fits below 2^120, so the middle sum cannot overflow.
inline Wide shifted_product(Wide a,Wide b) {
    const U a0=U(a),a1=U(a>>64),b0=U(b),b1=U(b>>64);
    const Wide mid=((Wide(a0)*b0)>>64)+Wide(a0)*b1+Wide(a1)*b0;
    const Wide high=Wide(a1)*b1+(mid>>64);
    return (high<<16)|(U(mid)>>48);
}
inline SignedWide fmul(SignedWide x,SignedWide y) {
    const SignedWide z=SignedWide(shifted_product(mag(x),mag(y)));
    return (x<0)!=(y<0)?-z:z;
}
inline Fixed cmul(Fixed x,Fixed y) {
    return {fmul(x.re,y.re)-fmul(x.im,y.im),fmul(x.re,y.im)+fmul(x.im,y.re)};
}
struct Encoder {
    std::vector<Fixed> roots;
    std::vector<size_t> order;
    U min_margin=Delta;
    Encoder():roots(Degree),order(Slots) {
        mpfr_t pi_,theta,s,c;
        mpfr_inits2(192,pi_,theta,s,c,(mpfr_ptr)nullptr);
        mpz_t z;
        mpz_init(z);
        mpfr_const_pi(pi_,MPFR_RNDN);
        auto to_fixed=[&](mpfr_t x)->SignedWide{
            mpfr_mul_2ui(x,x,112,MPFR_RNDN);
            mpfr_get_z(z,x,MPFR_RNDN);
            require(mpz_sizeinbase(z,2)<=113,"twiddle magnitude");
            U limbs[2]={0,0};
            mpz_export(limbs,nullptr,-1,sizeof(U),0,0,z);
            const SignedWide value=(SignedWide(limbs[1])<<64)+limbs[0];
            return mpz_sgn(z)<0?-value:value;
        };
        for(size_t i=0;i<Degree;++i) {
            mpfr_mul_ui(theta,pi_,i,MPFR_RNDN);
            mpfr_div_2ui(theta,theta,14,MPFR_RNDN);
            mpfr_sin_cos(s,c,theta,MPFR_RNDN);
            roots[i]={to_fixed(c),-to_fixed(s)};
        }
        mpz_clear(z);
        mpfr_clears(pi_,theta,s,c,(mpfr_ptr)nullptr);
        U g=1;
        for(size_t j=0;j<Slots;++j){
            order[j]=bitrev((g-1)/2,14);
            g=g*5%(2*Degree);
        }
    }
    std::vector<S> encode(const std::vector<Complex>& slots,bool mask) {
        require(slots.size()==Slots,"slot count");
        std::vector<Fixed> x(Degree);
        for(size_t i=0;i<Slots;++i){
            // Inputs are dyadics on the 2^-14 grid, or binary masks.
            const SignedWide a=SignedWide(slots[i].real()*Real(ONE));
            const SignedWide b=SignedWide(slots[i].imag()*Real(ONE));
            x[order[i]]={a,b};
            x[Degree-1-order[i]]={a,-b};
        }
        for(size_t len=2;len<=Degree;len*=2) {
            const size_t step=2*Degree/len;
            for(size_t i=0;i<Degree;i+=len)for(size_t j=0;j<len/2;++j) {
                const auto a=x[i+j], b=cmul(x[i+j+len/2],roots[j*step]);
                x[i+j]={(a.re+b.re)/2,(a.im+b.im)/2};
                x[i+j+len/2]={(a.re-b.re)/2,(a.im-b.im)/2};
            }
        }
        std::vector<S> out(Degree);
        for(size_t i=0;i<Degree;++i) {
            const Fixed a=cmul(x[i],roots[i]);
            if(mag(a.im)>128)throw std::runtime_error("imaginary coefficient residual");
            const Wide numerator=mask?shifted_product(mag(a.re),MaskNumerator):mag(a.re);
            const U frac=U(numerator)&(Delta-1);
            const U margin=frac>Delta/2?frac-Delta/2:Delta/2-frac;
            min_margin=std::min(min_margin,margin);
            // Unscaled FFT error <128*2^-112 and both scales <2^64.
            // Even including the last truncation the absolute error is <2^-40.
            if(margin<=(U(1)<<16))throw std::runtime_error("ambiguous half-integer rounding");
            const Wide value=(numerator+Delta/2)>>56;
            if(value>INT64_MAX)throw std::runtime_error("encoded value exceeds int64");
            out[i]=a.re<0?-S(value):S(value);
        }
        return out;
    }
};
} // namespace g3chain
