#pragma once
#include "r2_engine.hpp"

// GL26, §§2.1, 3.1–3.5 and 5.1. n in that paper is d here.
// The GL ring differs from the univariate CKKS ring. Keep the same prime
// chain, Montgomery backend and shared 2d-by-d-by-2d Strassen kernel.
// Std adaptation: use only the automorphism and square keys (see eval).
namespace r2 {
namespace gl_detail {

inline size_t conductor(size_t N, size_t d) {
    require(d>=8 && d<=256 && power2(d) && power2(N) && N%(2*d)==0,
            "GL shape");
    switch(N/(2*d)) {
        case 32: return 51;
        case 64: return 85;
        case 128: return 255;
        default: throw std::runtime_error("GL: no transform for requested capacity");
    }
}

// For M=r*17 (r=3 or 5), write W=UV, U of order r, V of order 17.
// The units modulo M need not be cyclic. Enumerate the primitive roots as
// all pairs (U^a,V^b), a=1..r-1 and b=1..16. Negation reverses this list.
// Switch integral bases *inside* each transform: sampling, rounding and
// digit decomposition always use W^0,...,W^(C-1), never the tensor basis.
struct Basis {
    const size_t M, A, C;
    using Sparse = std::vector<std::vector<std::pair<size_t,int>>>;
    Sparse to_tensor, to_power;
    explicit Basis(size_t conductor)
        : M(conductor), A(M==255?8:M/17-1), C(A*16), to_tensor(C), to_power(C) {
        if(M==255) {
            // Phi_255 via the divisor product; compute through degree 128.
            std::vector<int> phi(C+1);phi[0]=1;
            for(size_t e:{3,5,17,255})for(size_t k=C+1;k-->e;)phi[k]-=phi[k-e];
            for(size_t e:{1,15,51,85})for(size_t k=e;k<=C;++k)phi[k]+=phi[k-e];
            require(phi[C]==1,"Phi_255 leading coefficient");
            for(size_t t=0;t<C;++t){
                const size_t a=t/64,b=t/16%4,c=t%16;
                for(size_t k=0;k<C;++k){
                    int x=k%3==2 ? -1 : int(k%3==a);
                    int y=k%5==4 ? -1 : int(k%5==b);
                    int z=k%17==16 ? -1 : int(k%17==c);
                    if(x*y*z)to_tensor[t].emplace_back(k,x*y*z);
                }
                size_t e=c;
                while(e%3!=a || e%5!=b)e+=17;
                require(e<M,"CRT-255 exponent");
                std::vector<int> p(M);p[e]=1;
                for(size_t k=M;k-->C;){
                    const int lead=p[k];
                    for(size_t i=0;i<=C;++i)p[k-C+i]-=lead*phi[i];
                }
                for(size_t i=0;i<C;++i)if(p[i])to_power[i].emplace_back(t,p[i]);
            }
        } else {
        const size_t r=A+1;
        // (1+...+W^(r-1)) Phi_M(W) = 1+W^17+...+W^(17*(r-1)).
        std::vector<int> phi(C+1);
        for(size_t k=0;k<=C;++k) {
            phi[k]=(k%17==0);
            for(size_t j=1;j<r && j<=k;++j) phi[k]-=phi[k-j];
        }
        require(phi[C]==1,"GL cyclotomic polynomial");
        for(size_t k=0;k<C;++k) {
            for(size_t u=0;u<A;++u) for(size_t v=0;v<16;++v) {
                const int x=k%r==A ? -1 : int(k%r==u);
                const int y=k%17==16 ? -1 : int(k%17==v);
                if(x*y!=0) to_tensor[16*u+v].emplace_back(k,x*y);
            }
        }
        for(size_t t=0;t<C;++t) {
            // U^(t/16) V^(t%16) = W^e by CRT. Reduce modulo Phi_M.
            size_t e=t%16;
            while(e%r!=t/16) e+=17;
            require(e<M,"GL tensor exponent");
            std::vector<int> p(M);
            p[e]=1;
            for(size_t k=M;k-->C;) {
                const int lead=p[k];
                for(size_t j=0;j<=C;++j) p[k-C+j]-=lead*phi[j];
            }
            for(size_t k=0;k<C;++k) if(p[k]) to_power[k].emplace_back(t,p[k]);
        }
        }
        for(size_t i=0;i<C;++i) {
            std::vector<int> row(C);
            for(auto [k,v]:to_power[i])
                for(auto [j,w]:to_tensor[k]) row[j]+=v*w;
            for(size_t j=0;j<C;++j) require(row[j]==int(i==j),"GL basis inverse");
        }
    }
};

// Both primes r,17 use a length-(p-1) evaluation matrix. Reconstruct
// coefficients from the inverse p-point transform by subtracting the last
// coefficient, which cancels the unknown evaluation at 1.
template<class T> struct Weights { std::vector<T> fw, iv; };
inline Weights<Complex> complex_weights(size_t p) {
    Weights<Complex> out;
    auto root=[p](size_t k){return std::polar(1.0L,2*pi*Real(k%p)/Real(p));};
    for(size_t j=0;j<p-1;++j) for(size_t k=0;k<p-1;++k) {
        out.fw.push_back(root((j+1)*k));
        out.iv.push_back((root((p-j)*(k+1))-root(k+1))/Real(p));
    }
    return out;
}

template<class T,class Mul> Weights<T> product35(const Weights<T>& a,const Weights<T>& b,Mul mul){
    Weights<T> w;
    for(size_t i=0;i<8;++i)for(size_t j=0;j<8;++j){
        const size_t x=2*(i/4)+j/4,y=4*(i%4)+j%4;
        w.fw.push_back(mul(a.fw[x],b.fw[y]));
        w.iv.push_back(mul(a.iv[x],b.iv[y]));
    }
    return w;
}
struct Embedding {
    const Basis& basis;
    const size_t d, plane;
    const Weights<Complex> u, v;
    const ClientTables tab;
    std::vector<Complex> twist;
    std::vector<size_t> order;
    Embedding(const Basis& b,size_t side)
        : basis(b), d(side), plane(d*d), u(b.M==255 ? product35(complex_weights(3),complex_weights(5),[](Complex a,Complex b){return a*b;}) : complex_weights(b.A+1)), v(complex_weights(17)),
          tab(d,delta) {
        U g=1;
        for(size_t j=0;j<d;++j) {
            twist.push_back(std::polar(1.0L,pi*Real(j)/Real(2*d)));
            order.push_back((g-1)/4);
            g=(g*5)%(4*d);
        }
    }
    // Each matrix axis is evaluated at zeta^(5^j) with zeta^d = i.
    void xy(Complex* ptr,bool inv) const {
        ClientTableScope scope(tab);
        std::vector<Complex> row(d);
        for(size_t stride:{size_t(1),d}) for(size_t i=0;i<d;++i) {
            Complex* base=ptr+i*(d/stride);
            if(inv) {
                for(size_t j=0;j<d;++j) row[order[j]]=base[j*stride];
                fft(row,true);
                for(size_t j=0;j<d;++j) base[j*stride]=row[j]*std::conj(twist[j]);
            } else {
                for(size_t j=0;j<d;++j) row[j]=base[j*stride]*twist[j];
                fft(row,false);
                for(size_t j=0;j<d;++j) base[j*stride]=row[order[j]];
            }
        }
    }
    void w(std::vector<Complex>& a,bool inv) const {
        const auto& mat=inv?basis.to_power:basis.to_tensor;
        const auto& mu=inv?u.iv:u.fw;
        const auto& mv=inv?v.iv:v.fw;
        const size_t A=basis.A,C=basis.C;
        std::vector<Complex> x(C),y(C);
        auto convert=[&]{
            for(size_t j=0;j<C;++j) {
                Complex z=0;
                for(auto [k,weight]:mat[j]) z+=x[k]*Real(weight);
                y[j]=z;
            }
            x.swap(y);
        };
        for(size_t t=0;t<plane;++t) {
            for(size_t j=0;j<C;++j) x[j]=a[j*plane+t];
            if(!inv) convert();
            for(size_t i=0;i<A;++i) for(size_t j=0;j<16;++j) {
                Complex z=0;
                for(size_t k=0;k<A;++k) z+=mu[i*A+k]*x[16*k+j];
                y[16*i+j]=z;
            }
            for(size_t i=0;i<A;++i) for(size_t j=0;j<16;++j) {
                Complex z=0;
                for(size_t k=0;k<16;++k) z+=mv[16*j+k]*y[16*i+k];
                x[16*i+j]=z;
            }
            if(inv) convert();
            for(size_t j=0;j<C;++j) a[j*plane+t]=x[j];
        }
    }
};

// Generalization of gl_ntt.hpp for a composite W conductor. Natural
// coefficient order (W^k, real/imaginary, X^i, Y^j), bit-reversed X,Y
// evaluations. The smaller secret/ordinary relinearization key omits Y.
struct Transform {
    const Basis& basis;
    const size_t d, lg;
    Mont m;
    const U I;
    const Weights<U> u,v;
    Vec tw[2];

    static U root(size_t order,U q) {
        require((q-1)%order==0,"GL splitting modulus");
        const U check=power2(order)?order/2:1;
        for(U a=2;a<q;++a) {
            const U x=powmod(a,(q-1)/order,q);
            if(powmod(x,check,q)!=1) return x; // order is prime or 2^k
        }
        throw std::runtime_error("GL primitive root");
    }
    Weights<U> weights(size_t p) const {
        const U eta=root(p,m.q), ip=powmod(p,m.q-2,m.q);
        Weights<U> out;
        for(size_t j=0;j<p-1;++j) for(size_t k=0;k<p-1;++k) {
            out.fw.push_back(m.in(powmod(eta,(j+1)*k,m.q)));
            U x=m.sub(powmod(eta,(p-j)*(k+1),m.q),powmod(eta,k+1,m.q));
            out.iv.push_back(m.in(mulmod(x,ip,m.q)));
        }
        return out;
    }
    Transform(const Basis& b,size_t side,U q)
        : basis(b),d(side),lg(log2_exact(d)),m(q),I(powmod(root(4*d,q),d,q)),
          u(b.M==255 ? product35(weights(3),weights(5),[this](U a,U b){return m.mul(a,b);}) : weights(b.A+1)),v(weights(17)) {
        const U zeta=root(4*d,q);
        for(auto& t:tw) t.resize(d);
        for(size_t level=0;level<lg;++level) {
            const size_t blocks=size_t(1)<<level;
            for(size_t j=0;j<blocks;++j) {
                const U exponent=(1+4*bitrev(j,level))*(d/(2*blocks));
                const U w=powmod(zeta,exponent,q);
                tw[0][blocks+j]=m.in(w);
                tw[1][blocks+j]=m.in(powmod(w,q-2,q));
            }
        }
    }
    template<bool inv> void axis(U* ptr,size_t width,const U* twiddle) const {
        for(size_t step=0;step<lg;++step) {
            const size_t blocks=size_t(1)<<(inv?lg-1-step:step);
            const size_t half=d*width/(2*blocks);
            for(size_t j=0;j<blocks;++j) {
                const U w=twiddle[blocks+j];
                U* lo=ptr+2*half*j;
                U* hi=lo+half;
                for(size_t t=0;t<half;++t) {
                    const U x=lo[t],y=hi[t];
                    if constexpr(inv) {
                        lo[t]=m.add(x,y); hi[t]=m.mul(m.sub(x,y),w);
                    } else {
                        const U z=m.mul(y,w);
                        lo[t]=m.add(x,z); hi[t]=m.sub(x,z);
                    }
                }
            }
        }
    }
    // Tile both Gaussian components, keeping each short W dot product
    // contiguous in cache. At most 16 terms, q<2^60, one REDC suffices.
    static constexpr size_t B=8, row=2*B;
    template<size_t len> void product(U* dst,const U* src,size_t stride,const U* wt) const {
        for(size_t j=0;j<row;++j) {
            Wide acc=0;
            for(size_t k=0;k<len;++k) acc+=Wide(wt[k])*src[k*stride+j];
            dst[j]=m.reduce(acc);
        }
    }
    void change(U* dst,const U* src,const Basis::Sparse& op) const {
        for(size_t i=0;i<basis.C;++i) {
            U* z=dst+i*row;
            std::fill_n(z,row,U(0));
            for(auto [k,w]:op[i]) {
                const U* x=src+k*row;
                if(w>0) {
                    for(int a=0;a<w;++a) for(size_t j=0;j<row;++j) z[j]=m.add(z[j],x[j]);
                } else {
                    for(int a=w;a<0;++a) for(size_t j=0;j<row;++j) z[j]=m.sub(z[j],x[j]);
                }
            }
        }
    }
    template<bool inv> void wi(U* ptr,size_t plane) const {
        const size_t C=basis.C,A=basis.A;
        const U half=m.in((m.q+1)/2), ih=m.mul(half,m.in(m.q-I));
        const U ir2=mulmod(I,m.r2,m.q);
        const auto& mu=inv?u.iv:u.fw;
        const auto& mv=inv?v.iv:v.fw;
        alignas(64) U x[128*row],y[128*row];
        for(size_t off=0;off<plane;off+=B) {
            for(size_t i=0;i<C;++i) {
                const U* a=ptr+2*i*plane+off;
                const U* b=a+plane;
                for(size_t j=0;j<B;++j) {
                    if constexpr(inv) {
                        x[i*row+j]=m.mul(half,m.add(a[j],b[j]));
                        x[i*row+B+j]=m.mul(ih,m.sub(a[j],b[j]));
                    } else {
                        y[i*row+j]=a[j]; y[i*row+B+j]=b[j];
                    }
                }
            }
            if constexpr(!inv) change(x,y,basis.to_tensor);
            for(size_t i=0;i<A;++i) for(size_t j=0;j<16;++j) {
                U* dest=y+(16*i+j)*row;
                if(A==2) product<2>(dest,x+j*row,16*row,mu.data()+i*A);
                else if(A==4) product<4>(dest,x+j*row,16*row,mu.data()+i*A);
                else product<8>(dest,x+j*row,16*row,mu.data()+i*A);
            }
            for(size_t i=0;i<A;++i) for(size_t j=0;j<16;++j)
                product<16>(x+(16*i+j)*row,y+16*i*row,row,mv.data()+j*16);
            if constexpr(inv) change(y,x,basis.to_power);
            for(size_t i=0;i<C;++i) {
                U* a=ptr+2*i*plane+off;
                U* b=a+plane;
                for(size_t j=0;j<B;++j) {
                    if constexpr(inv) {
                        a[j]=y[i*row+j]; b[j]=y[i*row+B+j];
                    } else {
                        const U h=m.mul(x[i*row+j],m.r2), k=m.mul(x[i*row+B+j],ir2);
                        a[j]=m.add(h,k); b[j]=m.sub(h,k);
                    }
                }
            }
        }
    }
    // Standard residues in coefficient form, Montgomery in evaluation form.
    template<bool inv> void transform(Vec& a) const {
        const size_t plane=a.size()/(2*basis.C);
        require((plane==d || plane==d*d) && a.size()==plane*2*basis.C,"GL NTT size");
        if constexpr(!inv) wi<false>(a.data(),plane);
        const U scale=inv ? powmod(plane,m.q-2,m.q) : 1;
        for(size_t lane=0;lane<2*basis.C;++lane) {
            U* base=a.data()+lane*plane;
            const U* roots=tw[(lane&1)^size_t(inv)].data();
            if(plane!=d) for(size_t i=0;i<d;++i) axis<inv>(base+i*d,1,roots);
            axis<inv>(base,plane/d,roots);
            if constexpr(inv) for(size_t j=0;j<plane;++j) base[j]=m.mul(base[j],scale);
        }
        if constexpr(inv) wi<true>(a.data(),plane);
    }
    void forward(Vec& a) const { transform<false>(a); }
    void inverse(Vec& a) const { transform<true>(a); }
};
} // namespace gl_detail

inline Vec gl_primes(size_t N,size_t d) {
    const size_t M=gl_detail::conductor(N,d);
    std::set<U> used;
    auto take=[&](unsigned bits){
        const U q=find_prime(bits,N*M,used);
        require(q>=(U(1)<<(bits-1)) && q<(U(1)<<bits) &&
                (q-1)%(2*N*M)==0 && prime(q) && used.insert(q).second,
                "GL modulus contract");
        return q;
    };
    const U P=take(60);
    Vec out{take(60),take(40),take(40),P};
    require(P>out[0] && out[0]>out[1] && out[1]>out[2],"GL modulus order");
    return out;
}

class Table4GL {
public:
    const Vec primes;
    static size_t capacity(size_t N,size_t d,bool /*real*/) {
        gl_detail::conductor(N,d);
        return N/(2*d);
    }
    Table4GL(const Flint& fl,size_t degree,size_t side,bool is_real)
        : primes(gl_primes(degree,side)), N(degree), d(side), C(N/(2*d)), D(N*d),
          real(is_real), basis(gl_detail::conductor(N,d)), embedding(basis,d) {
        backend_mode();
        require(basis.C==C && D==2*C*d*d,"GL ranks");
        for(size_t l=0;l<4;++l) {
            nt.emplace_back(basis,d,primes[l]);
            if(l<3) matrices[l]=std::make_unique<FlintScratch>(fl,2*d,d,2*d,primes[l]);
        }
        // Verify the small-ring transforms and lane reversal at setup.
        // The monomial i*W*X evaluates to I*eta*zeta, involving all axes.
        for(const auto& t:nt) {
            Vec mono(N);
            mono[3*d+1]=1;
            Vec eval=mono;
            t.forward(eval);
            const U q=t.m.q;
            const U u=t.root(basis.M==255?3:basis.A+1,q),v=t.root(17,q),z=t.root(4*d,q);
            for(size_t lane=0;lane<2*C;++lane) {
                const size_t j=lane/2;
                U w=mulmod(powmod(u,j/16+1,q),powmod(v,j%16+1,q),q);
                if(basis.M==255)w=mulmod(mulmod(powmod(u,j/64+1,q),powmod(t.root(5,q),j/16%4+1,q),q),powmod(v,j%16+1,q),q);
                U x=powmod(z,1+4*bitrev(1,t.lg),q);
                if(lane&1) x=powmod(x,q-2,q);
                U want=mulmod(mulmod(lane&1?q-t.I:t.I,w,q),x,q);
                require(t.m.out(eval[lane*d+1])==want,"GL NTT monomial evaluation");
                require(t.m.mul(eval[lane*d+1],eval[(2*C-1-lane)*d+1])==t.m.R,
                        "GL conjugate lane");
            }
            t.inverse(eval);
            require(eval==mono,"GL NTT roundtrip");
        }
        Rng sk_rng{202612130001ULL}, key_rng{202612130002ULL};
        sk=secret(sk_rng);
        ExtraTimer built(keygen);
        auto_key=key(sk,false,key_rng);
        square_key=key(sk,true,key_rng);
    }
    Table4GL(const Table4GL&)=delete;
    Table4GL& operator=(const Table4GL&)=delete;

    double ppmm=0,ks=0,gemm=0;
    mutable double reorder=0,embedding_in=0,encryption=0,decryption=0,recon=0,keygen=0,upmac=0,down=0,tail=0;
    const size_t N,d,C,D;
    const bool real;
    gl_detail::Basis basis;
    gl_detail::Embedding embedding;
    std::vector<gl_detail::Transform> nt;
    std::array<std::unique_ptr<FlintScratch>,3> matrices;
    Poly sk;
    Key auto_key,square_key;

    // Client operations. The key is sampled in R, never independently in R'.
    Poly secret(Rng& rng) const {
        std::vector<S> coeff(N);
        for(S& x:coeff) x=S(rng.uniform(3))-1;
        Poly s(4,N);
        for(size_t l=0;l<4;++l) {
            for(size_t j=0;j<N;++j) s.v[l][j]=signed_mod(coeff[j],primes[l]);
            nt[l].forward(s.v[l]);
        }
        return s;
    }
    Key key(const Poly& s,bool square,Rng& rng) const {
        // CRT gadget g_j is one on limb j and zero on all other main
        // limbs. Encrypt P*g_j*s' + e under s at modulus QP. Switchbig
        // uses s'=conj(s)(Y^-1,W^-1), Switchsmall uses s'=s(X,W)^2.
        Key out;
        const size_t n=square?N:D;
        for(size_t digit=0;digit<3;++digit) {
            Ct k{Poly(4,n),Poly(4,n)};
            std::vector<S> noise(n);
            for(S& x:noise) x=rng.error();
            for(size_t l=0;l<4;++l) {
                const Mont& m=nt[l].m;
                Vec& b=k.b.v[l]; Vec& a=k.a.v[l];
                for(size_t j=0;j<n;++j) {
                    a[j]=m.in(rng.uniform(m.q));
                    b[j]=signed_mod(noise[j],m.q);
                }
                nt[l].forward(b);
                const U P=m.in(primes[3]%m.q);
                const Vec& sv=s.v[l];
                if(square) {
                    for(size_t j=0;j<n;++j) {
                        b[j]=m.sub(b[j],m.mul(a[j],sv[j]));
                        if(l==digit) b[j]=m.add(b[j],m.mul(P,m.mul(sv[j],sv[j])));
                    }
                } else {
                    for(size_t lane=0;lane<2*C;++lane) for(size_t x=0;x<d;++x) {
                        const U sx=sv[lane*d+x];
                        const size_t off=(lane*d+x)*d;
                        for(size_t y=0;y<d;++y) {
                            const size_t j=off+y;
                            b[j]=m.sub(b[j],m.mul(a[j],sx));
                            if(l==digit)
                                b[j]=m.add(b[j],m.mul(P,sv[(2*C-1-lane)*d+y]));
                        }
                    }
                }
            }
            out.digits.push_back(std::move(k));
        }
        return out;
    }
    Ct encrypt(const Dense& in,bool right,const Poly& s,Rng& rng) const {
        // §3.1 Eq. (3). The right input is B* so that A(B*)*=AB.
        const size_t plane=d*d;
        std::vector<Complex> z(C*plane);
        for(size_t batch=0;batch<in.batches;++batch) {
            ExtraTimer copy(reorder);
            Complex* data=z.data()+batch*plane;
            for(size_t x=0;x<d;++x) for(size_t y=0;y<d;++y)
                data[x*d+y]=right?std::conj(in.at(batch,y,x)):in.at(batch,x,y);
            copy.end();ExtraTimer axes(embedding_in);embedding.xy(data,true);
        }
        ExtraTimer lanes(embedding_in);embedding.w(z,true);lanes.end();ExtraTimer enc(encryption);
        std::vector<S> coeff(D);
        auto quantize=[&](Real val) {
            const Real t=val*delta;
            if(!std::isfinite(t) || std::abs(t)>=std::ldexp(1.0L,62))
                throw std::runtime_error("GL encoding range");
            return S(std::llround(t))+rng.error();
        };
        for(size_t k=0;k<C;++k) for(size_t j=0;j<plane;++j) {
            const Complex val=z[k*plane+j];
            coeff[(2*k)*plane+j]=quantize(val.real());
            coeff[(2*k+1)*plane+j]=quantize(val.imag());
        }
        Ct out{Poly(3,D),Poly(3,D),delta};
        for(size_t l=0;l<3;++l) {
            const Mont& m=nt[l].m;
            Vec& b=out.b.v[l]; Vec& a=out.a.v[l];
            for(size_t j=0;j<D;++j) {
                b[j]=signed_mod(coeff[j],m.q);
                a[j]=m.in(rng.uniform(m.q));
            }
            nt[l].forward(b);
            for(size_t i=0;i<N;++i) for(size_t y=0;y<d;++y) {
                const size_t j=i*d+y;
                b[j]=m.sub(b[j],m.mul(a[j],s.v[l][i]));
            }
        }
        return out;
    }
    Dense decode(Ct& out,const Poly& s,size_t h) const {
        ExtraTimer dec(decryption);
        require(out.b.v.size()==2 && out.a.v.size()==2 &&
                out.scale==delta*delta/Real(primes[2]),"GL final scale/level");
        for(size_t l=0;l<2;++l) {
            const Mont& m=nt[l].m;
            Vec& b=out.b.v[l];
            const Vec& a=out.a.v[l];
            for(size_t i=0;i<N;++i) for(size_t y=0;y<d;++y) {
                const size_t j=i*d+y;
                b[j]=m.add(b[j],m.mul(a[j],s.v[l][i]));
            }
            nt[l].inverse(b);
        }
        dec.end();const Mont& m=nt[1].m;
        const U q0=primes[0],inv=m.in(powmod(q0%m.q,m.q-2,m.q));
        const Wide Q=Wide(q0)*m.q;
        auto read=[&](size_t j) {
            const U x=out.b.v[0][j],y=out.b.v[1][j];
            const Wide r=x+Wide(q0)*m.mul(m.sub(y,m.barrett(x)),inv);
            return (r>Q/2 ? -Real(Q-r) : Real(r))/out.scale;
        };
        const size_t plane=d*d;
        std::vector<Complex> z(C*plane);
        for(size_t k=0;k<C;++k) for(size_t j=0;j<plane;++j)
            z[k*plane+j]={read(2*k*plane+j),read((2*k+1)*plane+j)};
        embedding.w(z,false);
        Dense result(h,d,real);
        for(size_t batch=0;batch<h;++batch){
            Complex* data=z.data()+batch*plane;
            embedding.xy(data,false);
            ExtraTimer reconstruct(recon);std::copy_n(data,plane,result.x.begin()+batch*plane);
        }
        return result;
    }

    // Server-only path. The normalized trace of §3.4 gives AB*/d
    // (Thm. 3.8). Contracting the inner NTT axis computes d times that
    // trace (Lemma 3.3), so the product has scale delta^2 before rescale.
    // Plane 2C-1-lane inverts W, i and both matrix roots in place.
    void trace(Ct& left,Ct& right) {
        const U before=r2_fmm_counts.multiplications;
        for(size_t l=0;l<3;++l) {
            auto& mm=*matrices[l];
            Vec w0(D),w1(D),w2(D),w3(D);
            for(size_t lane=0;lane<2*C;++lane) {
                const size_t start=lane*d*d,rev=(2*C-1-lane)*d*d;
                for(size_t i=0;i<d;++i) for(size_t j=0;j<d;++j) {
                    const size_t t=i*d+j;
                    mm.a.at(i,j)=left.b.v[l][start+t];
                    mm.a.at(d+i,j)=left.a.v[l][start+t];
                    mm.b.at(j,i)=right.b.v[l][rev+t];
                    mm.b.at(j,d+i)=right.a.v[l][rev+t];
                }
                gemm+=mm.run();
                for(size_t i=0;i<d;++i) for(size_t j=0;j<d;++j) {
                    const size_t t=start+i*d+j;
                    w0[t]=mm.c.at(i,j);   w1[t]=mm.c.at(i,d+j);
                    w2[t]=mm.c.at(d+i,j); w3[t]=mm.c.at(d+i,d+j);
                }
            }
            left.b.v[l].swap(w0);  right.b.v[l].swap(w1);
            left.a.v[l].swap(w2);  right.a.v[l].swap(w3);
        }
        require(r2_fmm_counts.multiplications-before==24*C*F(d),"GL FMM ledger");
        left.scale*=right.scale;
    }
    // Add an external product at QP. Matching CRT digit is already in
    // evaluation form. Center-lift its coefficients into the other limbs.
    void external(Ct& dst,Poly& src,const Key& k,bool small) const {
        ExtraTimer timer(upmac);
        Vec buf(D);
        for(size_t digit=0;digit<3;++digit) {
            auto mac=[&](size_t l,const Vec& a) {
                const Mont& m=nt[l].m;
                Vec& b0=dst.b.v[l]; Vec& b1=dst.a.v[l];
                const Vec& k0=k.digits[digit].b.v[l];
                const Vec& k1=k.digits[digit].a.v[l];
                if(small) {
                    // §3.2: a small key has zero Y degree and can be
                    // broadcast across the whole Y transform.
                    for(size_t i=0;i<N;++i) for(size_t y=0;y<d;++y) {
                        const size_t j=i*d+y;
                        b0[j]=m.add(b0[j],m.mul(a[j],k0[i]));
                        b1[j]=m.add(b1[j],m.mul(a[j],k1[i]));
                    }
                } else {
                    for(size_t j=0;j<D;++j) {
                        b0[j]=m.add(b0[j],m.mul(a[j],k0[j]));
                        b1[j]=m.add(b1[j],m.mul(a[j],k1[j]));
                    }
                }
            };
            Vec& a=src.v[digit];
            mac(digit,a);
            nt[digit].inverse(a);
            for(size_t l=0;l<4;++l) if(l!=digit) {
                lift2(a.data(),primes[digit],nt[l].m,buf.data(),D);
                nt[l].forward(buf);
                mac(l,buf);
            }
            Vec().swap(a);
        }
    }
    void moddown(Poly& p) const {
        ExtraTimer timer(down);
        const U P=primes[3];
        nt[3].inverse(p.v[3]);
        Vec tmp(D);
        for(size_t l=0;l<3;++l) {
            const Mont& m=nt[l].m;
            lift2(p.v[3].data(),P,m,tmp.data(),D);
            nt[l].forward(tmp);
            const U inv=m.in(powmod(P%m.q,m.q-2,m.q));
            for(size_t j=0;j<D;++j) p.v[l][j]=m.mul(m.sub(p.v[l][j],tmp[j]),inv);
        }
        p.v.pop_back();
    }
    // Fused only in the implementation: round by P, then by q2. With
    // x=P*base+ext, a=[x]_P and b=[(x-a)/P]_q2 centered, subtract a+P*b.
    void finish(Poly& base,Poly& ext) const {
        ExtraTimer timer(tail);
        const U P=primes[3],r=primes[2];
        Vec& a=ext.v[3]; Vec& b=ext.v[2];
        const Mont& mr=nt[2].m;
        const U pr=mr.in(P%r),ip=mr.in(powmod(P%r,r-2,r));
        for(size_t j=0;j<D;++j) b[j]=mr.add(b[j],mr.mul(pr,base.v[2][j]));
        nt[3].inverse(a); nt[2].inverse(b);
        Vec x(D),y(D);
        lift2(a.data(),P,mr,x.data(),D);
        for(size_t j=0;j<D;++j) b[j]=mr.mul(mr.sub(b[j],x[j]),ip);
        for(size_t l=0;l<2;++l) {
            const Mont& m=nt[l].m;
            lift2(a.data(),P,m,x.data(),D);
            lift2(b.data(),r,m,y.data(),D);
            const U p=m.in(P%m.q);
            const U inv=m.in(powmod(mulmod(P%m.q,r,m.q),m.q-2,m.q));
            for(size_t j=0;j<D;++j) x[j]=m.add(x[j],m.mul(p,y[j]));
            nt[l].forward(x);
            Vec& z=base.v[l];
            for(size_t j=0;j<D;++j) {
                U t=m.add(m.mul(p,z[j]),ext.v[l][j]);
                z[j]=m.mul(m.sub(t,x[j]),inv);
            }
        }
        base.v.pop_back();
    }
    void eval(Ct& left,Ct& right,const Key& automorphism,const Key& square) {
        gemm=0;auto t=Clock::now();trace(left,right);ppmm=elapsed(t);t=Clock::now();
        // Thm. 3.12 phase = w0+w2*s+w1*t+w3*s*t, t=conj(s)(Y^-1,W^-1).
        // Replace the mixed key in GL26 §3.5 by the manuscript's Std path
        // (Alg. 2 lines 10-13). H3+s*F3 encrypts P*w3*t. Multiply by s
        // by adding H3 to F1 and relinearizing D(F3) with the square key.
        Ct e1{Poly(4,D),Poly(4,D)};
        external(e1,right.b,automorphism,false);
        Ct e3{Poly(4,D),Poly(4,D)};
        external(e3,right.a,automorphism,false);
        for(size_t l=0;l<4;++l) {
            const Mont& m=nt[l].m;
            for(size_t j=0;j<D;++j) e1.a.v[l][j]=m.add(e1.a.v[l][j],e3.b.v[l][j]);
        }
        e3.b=Poly();
        moddown(e3.a);
        external(e1,e3.a,square,true);
        finish(left.b,e1.b);
        finish(left.a,e1.a);
        left.scale/=Real(primes[2]);ks=elapsed(t);
    }
};
} // namespace r2
