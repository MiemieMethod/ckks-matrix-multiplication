// Adapted from ../legacy_gl/include/gl_shared.hpp. The original source is
// retained separately. GLNT and the matrix kernel are shared with G2.
#pragma once
namespace gl {
using namespace std;
using namespace unified;
#include "../paper/code/impl/gl_ntt.hpp"
constexpr int d=256, B=16,L=3;
constexpr size_t area=d*d, len=2*B*area;
constexpr Real delta=1099511627776.L;
using Signed=vector<S>;
using RPoly=vector<Vec>;
using Pair=array<RPoly,2>;
using BigKey=array<Pair,L>;
using CM=vector<Complex>;

struct Basis {
    vector<GLNT> nt;
    explicit Basis(const Context& c){
        require(c.n==8192&&c.L==L,"GL domain");
        nt.reserve(4);
        for(auto& x:c.nt){
            require((x.m.q-1)%17==0&&(x.m.q-1)%1024==0,"split");
            nt.emplace_back(x.m.q);
        }
    }
    Vec transform(const Signed& a,int l)const{
        const auto &m=nt[l].m;Vec v(len);
        for(size_t i=0;i<len;i++)v[i]=m.in(signed_mod(a[i],m.q));
        nt[l].forward(v);return v;
    }
    Vec coeff(Vec a,int l)const{
        nt[l].inverse(a);const auto&m=nt[l].m;
        for(auto& x:a)x=m.out(x);
        return a;
    }
    Vec lift(const Vec& a,int src,int l)const{
        const auto&m=nt[l].m;Vec v(len);
        lift_centered_mod(a.data(),nt[src].m.q,m,v.data(),len);
        for(auto& x:v)x=m.in(x);
        nt[l].forward(v);return v;
    }
    // Rounded quotient in the Gaussian coefficient basis, independently
    // per real and imaginary coordinate. Inputs are in full CRT transform.
    void drop(RPoly& a)const{
        int last=int(a.size())-1;
        const U p=nt[last].m.q;auto r=coeff(std::move(a[last]),last);
        a.pop_back();
        for(int l=0;l<last;l++){
            const auto&m=nt[l].m;
            auto off=lift(r,last,l);auto inv=m.in(powmod(p%m.q,m.q-2,m.q));
            for(size_t i=0;i<len;i++)a[l][i]=m.mul(m.sub(a[l][i],off[i]),inv);
        }
    }
    // Switch_big (one RNS prime per digit). Public data only.
    Pair extended(const RPoly& a,const BigKey& k)const{
        FmmSpan t(meters.ks);
        Pair res;for(auto& r:res)r.assign(L+1,Vec(len));
        for(int j=0;j<L;j++){
            auto u=coeff(a[j],j);
            for(int l=0;l<=L;l++){
                const auto&m=nt[l].m;
                Vec tmp;if(l!=j)tmp=lift(u,j,l);
                const Vec& h=(l==j)?a[j]:tmp;
                for(int z=0;z<2;z++){
                    const auto &key=k[j][z][l];auto& v=res[z][l];
                    for(size_t i=0;i<len;i++)v[i]=m.add(v[i],m.mul(h[i],key[i]));
                }
            }
        }
        return res;
    }
    Pair sw(const RPoly& a,const BigKey& k)const{
        auto res=extended(a,k);
        for(auto& v:res)drop(v);
        return res;
    }
    // Untimed reference. Adapt both sides to the current Montgomery kernel.
    Pair evaluate_gl(const Flint& fl,const Pair& a,const Pair& b,
                     const array<BigKey,2>& keys)const{
        // order = (b_u*b_v, b_u*a_v, a_u*b_v, a_u*a_v)
        array<RPoly,4> acc;
        for(auto& r:acc)r.assign(L,Vec(len));
        for(int l=0;l<L;l++){
            const auto& t=nt[l];const auto&m=t.m;
            array<Vec,4> val{a[0][l],a[1][l],b[0][l],b[1][l]};
            for(auto& r:val)t.xy(r,true);
            FlintScratch x(fl,2*d,d,2*d,m.q);
            for(int g=0;g<32;g++){
                auto *left=x.a.a->entries,*right=x.b.a->entries;
                for(int s=0;s<2;s++)copy_n(val[s].data()+g*area,area,left+s*area);
                // gamma flips W (a to 17-a) and I (sign), hence 31-g.
                // Coordinates of X^-k yield -i for k>0, followed by transpose.
                const U minus_i=m.in(g%2?t.I:m.q-t.I);
                for(int s=0;s<2;s++)for(int j=0;j<d;j++)for(int k=0;k<d;k++){
                    U v=val[2+s][(31-g)*area+((d-k)%d)*d+j];
                    right[j*(2*d)+s*d+k]=k?m.mul(v,minus_i):v;
                }
                x.run();
                // The coefficient product is a normalized trace with slot
                // value AB/d. Restore AB before key switching, no extra level.
                const U f=m.in(d);
                for(int u=0;u<2;u++)for(int v=0;v<2;v++){
                    auto *dst=acc[2*u+v][l].data()+g*area;
                    for(int i=0;i<d;i++)for(int k=0;k<d;k++)
                       dst[i*d+k]=m.mul(x.c.a->entries[(u*d+i)*2*d+v*d+k],f);
                }
            }
            for(auto& r:acc)t.xy(r[l],false);
        }
        // The linear term with the original secret is W, not V.
        Pair out{std::move(acc[0]),std::move(acc[2])};
        for(int j=0;j<2;j++){
            auto extra=sw(acc[1+2*j],keys[j]);
            for(int l=0;l<L;l++)for(int z=0;z<2;z++){
                const auto&m=nt[l].m;
                for(size_t i=0;i<len;i++)out[z][l][i]=m.add(out[z][l][i],extra[z][l][i]);
            }
        }
        {FmmSpan t(meters.rescale);for(auto& r:out)drop(r);}
        return out;
    }
};
struct GLClient {
    const Basis &basis;
    RPoly sk;
    explicit GLClient(const Basis &c):basis(c){
        Rng rng{202612130001ULL};
        Signed w(len);
        for(size_t i=0;i<len;i+=d)w[i]=S(rng.uniform(3))-1;
        for(int l=0;l<=L;l++){
            sk.push_back(basis.transform(w,l));
            for(size_t i=0;i<len;++i)require(sk[l][i]==sk[l][i-i%d],"small secret depends on Y");
        }
    }
    Pair sample(Rng& rng,const Signed* plain,int digit=-1,bool mixed=false)const{
        const int bound=plain?L:L+1;
        Pair r;for(auto& v:r)v.resize(bound);
        for(int l=0;l<bound;l++){
            const auto&m=basis.nt[l].m;
            r[1][l].resize(len);
            for(U &v:r[1][l])v=m.in(rng.uniform(m.q));
        }
        Signed w(len);for(size_t i=0;i<len;i++)w[i]=rng.error()+(plain?(*plain)[i]:0);
        for(int l=0;l<bound;l++){
            const auto&m=basis.nt[l].m;
            r[0][l]=basis.transform(w,l);
            U f=m.in(basis.nt[L].m.q%m.q);
            for(size_t i=0;i<len;i++){
                U v=m.sub(r[0][l][i],m.mul(r[1][l][i],sk[l][i]));
                if(l==digit){
                    // Opposite-sign Y point equals inverse of this Y point.
                    U target=sk[l][(31-i/area)*area+(i%d)*d];
                    if(mixed)target=m.mul(target,sk[l][i]);
                    v=m.add(v,m.mul(f,target));
                }
                r[0][l][i]=v;
            }
        }
        return r;
    }
    array<BigKey,2> keygen()const{
        unified::ExtraTimer duration(unified::extra.keygen);
        Rng rng{202612130002ULL};
        array<BigKey,2> keys;
        for(int j=0;j<2;j++)for(int l=0;l<L;l++)keys[j][l]=sample(rng,nullptr,l,j==1);
        return keys;
    }
};
} // namespace gl
