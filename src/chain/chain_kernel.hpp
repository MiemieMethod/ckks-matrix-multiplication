#pragma once
#include "../paper/code/impl/r2_engine.hpp"
#include "fixed_encode.hpp"

namespace g3chain {
using pj::J;
using v5::Axes;
using v5::num;
using v5::real;
using v5::integers;
using v5::ErrorStats;
using Values=std::vector<Complex>;
constexpr size_t H=16,D=64,M=16,D2=D/M;
constexpr Axes root_axes{0,1,2};

inline Context context(size_t ell) {
    require(ell==4||ell==2,"unexpected chain level");
    Context c(Degree,std::vector<unsigned>(ell,60),60);
    // Explicit thesis tuple. The default consecutive-prime rule is not used.
    for(size_t i=0;i<=ell;++i){
        const U q=qs[i==ell?4:i];
        require(q%(2*Degree)==1&&q>=15*Delta&&q<(U(1)<<60)&&prime(q),"invalid prime");
        if(c.nt[i].m.q!=q)c.nt[i]=Ntt(Degree,q);
    }
    for(size_t i=0;i<ell;++i){
        auto &m=c.nt[i].m;
        c.inv_p_mont[i]=m.in(powmod(qs[4]%m.q,m.q-2,m.q));
        for(size_t j=i+1;j<ell;++j)c.inv_q_mont[j][i]=m.in(powmod(qs[j]%m.q,m.q-2,m.q));
    }
    return c;
}
inline S stride(size_t k,int axis) { return axis==0?1:axis==1?S(k):S(k*k); }
inline std::array<S,2> shifts(const Geometry& g,bool right,size_t alpha) {
    const S low=right?1:S(g.k);
    const S high=S(g.k*g.k*g.k)*(right?1:S(g.K));
    if(g.K==1)return {-low,-2*low};
    return {-low,(2*S(alpha)-1)*high};
}
inline KeyPlan plan(const Context& c,const Geometry& g) {
    KeyPlan p;
    p.products.insert(1);
    for(size_t t=1;t<M;++t)p.autos.insert(sigma(c,S(t*g.S)));
    if(c.L==4) {
        for(size_t j=1;j<g.k;++j)
            for(S step:{S(1),S(g.k)})p.autos.insert(sigma(c,step*S(j)));
    } else {
        for(size_t j=1;j<g.k;++j)p.autos.insert(sigma(c,S(g.k*g.k*j)));
        for(bool r:{false,true})for(size_t a=0;a<g.K;++a)
            for(S s:shifts(g,r,a))p.autos.insert(sigma(c,s));
    }
    return p;
}
inline S noise(Rng& rng,U& maximum) {
    const Real u=rng.unit(),v=rng.unit();
    const S e=std::llround(3.2L*std::sqrt(-2*std::log(u))*std::cos(2*pi*v));
    maximum=std::max(maximum,U(std::abs(e)));
    return e;
}
struct Level {
    Context c;
    Secret s;
    KeyPlan required;
    U max_noise=0,bytes=0,digits=0;
    J key_hashes=J::obj();
    Keys keys;
    Engine engine;
    Level(const Flint& fl,const Geometry& g,size_t ell,U sk_seed,U key_seed):
        c(context(ell)),s(client_secret(c,sk_seed)),required(plan(c,g)),
        keys(build_keys(key_seed)),engine(c,fl,keys) {
        const U expected_keys=c.L==4?(g.K==2?18:22):23;
        require(required.autos.size()+1==expected_keys&&digits==ell*expected_keys&&
                bytes==16*Degree*digits*(ell+1),"level-specific key size");
    }
private:
    Keys build_keys(U seed) {
        unified::ExtraTimer duration(unified::extra.keygen);
        Keys out;
        auto generate=[&](U id,const Poly& target) {
            // Common keys use the same seed at a fixed (level,automorphism),
            // irrespective of the positions of other keys in the bank.
            Rng rng{mix(seed^mix((U(c.L)<<32)+id))};
            Key key;
            for(size_t i=0;i<c.L;++i){
                Ct x{Poly(c.L+1,Degree),random_poly(c,rng,c.L+1)};
                std::vector<S> ec(Degree);
                for(S& v:ec)v=noise(rng,max_noise);
                const Poly err=coefficients(c,ec,c.L+1);
                for(size_t l=0;l<=c.L;++l) {
                    const auto& m=c.nt[l].m;
                    const U factor=m.in(l==i?qs[4]%m.q:0);
                    for(size_t j=0;j<Degree;++j) {
                        const U ct=m.mul(x.a.v[l][j],s.full.v[l][j]);
                        x.b.v[l][j]=m.add(m.sub(m.mul(factor,target.v[l][j]),ct),err.v[l][j]);
                    }
                }
                key.digits.push_back(std::move(x));
            }
            return key;
        };
        for(U id:required.autos)out.autos.emplace(id,generate(id,raw(c,s.full,id)));
        out.products.emplace(1,generate(1,multiply(c,s.full,s.full)));
        reformat(c,out);
        duration.end();
        for(const auto* bank:{&out.autos,&out.products})for(const auto& kv:*bank){
            v5::StreamHash digest;
            digits+=kv.second.digits.size();
            for(const Ct& x:kv.second.digits)for(const Poly* p:{&x.a,&x.b})
                for(const auto& v:p->v){
                    bytes+=v.size()*sizeof(U);
                    digest.add(v.data(),v.size()*sizeof(U));
                }
            key_hashes[std::to_string(kv.first)]=J(digest.digest());
        }
        return out;
    }
};
inline Ct encrypt(Level& high,const std::vector<S>& coeff,U seed,U& maximum) {
    unified::ExtraTimer duration(unified::extra.encrypt_coeff);
    const Context& c=high.c;
    Rng rng{seed};
    Ct ct{Poly(c.L,Degree),random_poly(c,rng,c.L),Real(Delta)};
    std::vector<S> noisy=coeff;
    for(S& x:noisy)x+=noise(rng,maximum);
    ct.b=coefficients(c,noisy,c.L);
    for(size_t i=0;i<c.L;++i) {
        const auto& m=c.nt[i].m;
        for(size_t j=0;j<Degree;++j)ct.b.v[i][j]=m.sub(ct.b.v[i][j],m.mul(ct.a.v[i][j],high.s.full.v[i][j]));
    }
    return ct;
}
struct Position {
    size_t beta,interval,row_hi,col_hi;
    std::array<size_t,3> a;
    Position(const Geometry& g,size_t x,size_t base) {
        interval=x/g.S;
        beta=base+(x%g.S)/g.V0;
        size_t p=x%g.V0;
        for(auto& v:a){v=p%g.k;p/=g.k;}
        row_hi=p%g.K; col_hi=p/g.K;
    }
    size_t row(const Geometry& g,Axes ax)const {return row_hi*g.k+a[ax.row];}
    size_t col(const Geometry& g,Axes ax)const {return col_hi*g.k+a[ax.col];}
};
inline Values operand(const Dense& a,const Geometry& g,size_t base,Axes ax,bool right,size_t group,size_t t) {
    Values slots(Slots);
    for(size_t x=0;x<Slots;++x) {
        const Position pos(g,x,base);
        const size_t I=pos.interval,q=right?(I+M-t)%M:(I+t)%M;
        const size_t p=q*D2+group*g.k+pos.a[ax.zero];
        slots[x]=right?a.at(pos.beta,p,I*D2+pos.col(g,ax)):a.at(pos.beta,I*D2+pos.row(g,ax),p);
    }
    return slots;
}
inline Pack encode_leaf(Level& level,Encoder& enc,const Geometry& g,const Dense& a,
                        size_t base,Axes ax,bool right,U seed,U& maximum) {
    Pack result;
    for(size_t alpha=0;alpha<g.K;++alpha)for(size_t j=0;j<M;++j) {
        auto slots=operand(a,g,base,ax,right,alpha,j);
        unified::ExtraTimer duration(unified::extra.encode_coeff);
        auto coeff=enc.encode(slots,false);
        duration.end();
        result.push_back(encrypt(level,coeff,mix(seed^mix(alpha*M+j)),maximum));
    }
    return result;
}
inline Options opts(const Geometry& g,Axes ax) {
    Options o;
    o.half_key=false;
    o.inner_stride=stride(g.k,ax.zero);
    return o;
}
inline void check_pack(const Pack& p,size_t count,size_t ell,Real scale) {
    require(p.size()==count,"pack size");
    for(const Ct& x:p)require(x.a.v.size()==ell&&x.b.v.size()==ell&&x.scale==scale,"pack scale or level");
}
// Same orbit kernel as Engine::four. Column scatter is applied to every
// diagonal of CD, so there is no post-product outer shift on that edge.
inline Pack product(Engine& e,const Pack& a,const Pack& b,const Geometry& g,Axes ax,bool column) {
    const size_t ell=e.c.L;
    check_pack(a,g.K*M,ell,Delta);
    check_pack(b,g.K*M,ell,Delta);
    std::vector<std::array<Poly,4>> w(M);
    for(auto& d:w)for(auto& p:d)p=Poly(ell,Degree);
    {
        PhaseTimer timer(Phase::PPMM);
        const auto& orbits=e.orbits(M);
        for(size_t l=0;l<ell;++l){
            auto& mm=e.matrix(M,g.K,e.c.nt[l].m.q);
            for(const auto& orbit:orbits) {
                for(size_t group=0;group<g.K;++group)for(size_t i=0;i<M;++i)
                    for(size_t j=0;j<M;++j)for(size_t p=0;p<2;++p) {
                        const size_t d=group*M+(j+M-i)%M;
                        mm.a.at(p*M+i,group*M+j)=part(a[d],p).v[l][orbit[i]];
                        mm.b.at(group*M+i,p*M+j)=part(b[d],p).v[l][orbit[j]];
                    }
                mm.run();
                for(size_t i=0;i<M;++i)for(size_t j=0;j<M;++j)
                    for(size_t p=0;p<2;++p)for(size_t q=0;q<2;++q)
                        w[(j+M-i)%M][column?2*q+p:2*p+q].v[l][orbit[column?j:i]]=mm.c.at(p*M+i,q*M+j);
            }
        }
    }
    const auto o=opts(g,ax);
    Pack output(M);
    for(size_t t=0;t<M;++t) {
        const U id=sigma(e.c,(column?-1:1)*S(t*g.S));
        output[t]=e.post(w[t],id,g,o,Real(Delta)*Delta);
    }
    check_pack(output,M,ell-1,ell==4?ChildScale:OutputScale);
    return output;
}
inline bool selected(const Position& p,bool right,size_t alpha) {
    return right?(p.row_hi==alpha&&p.a[0]==0):(p.col_hi==alpha&&p.a[1]==0);
}
struct Edge {
    Pack pre; // scale lambda*B
    std::array<Pack,3> stage; // mask after rescale, spread 1, spread 2
    std::vector<Poly> plain;
};
struct Spans {
    double encode=0,decode=0,server=0,cpu=0,conversion=0,mask=0,broadcast=0;
    double ppmm=0,ks=0,product_ks=0,rotation_ks=0,server_rss=0,scale_reset_error=0;
    U actual_masks=0,actual_rots=0;
};
inline void convert(const Context& high,Engine& low,Encoder& enc,const Geometry& g,const Pack& child,
                    bool right,Edge& edge,Spans& spans) {
    const auto start=Clock::now();
    for(size_t alpha=0;alpha<g.K;++alpha) {
        Values mask(Slots);
        for(size_t x=0;x<Slots;++x)mask[x]=selected(Position(g,x,0),right,alpha)?1:0;
        edge.plain.push_back(coefficients(high,enc.encode(mask,true),3));
        for(const auto& ct:child){
            edge.pre.push_back(v5::ptmul(high,ct,edge.plain.back(),MaskScale));
            Ct z=rescale(high,edge.pre.back());
            const Real err=std::abs(z.scale/Delta-1);
            require(err<8*std::numeric_limits<Real>::epsilon(),"mask scale mismatch");
            spans.scale_reset_error=std::max(spans.scale_reset_error,double(err));
            z.scale=Delta;
            edge.stage[0].push_back(std::move(z));
        }
    }
    spans.mask+=elapsed(start);
    const auto split=Clock::now();
    for(size_t step=0;step<2;++step) {
        for(size_t a=0;a<g.K;++a)for(size_t t=0;t<M;++t) {
            const Ct& source=edge.stage[step][a*M+t];
            Ct z=low.rotate(source,shifts(g,right,a)[step]);
            add_into(low.c,z,source);
            edge.stage[step+1].push_back(std::move(z));
        }
    }
    spans.broadcast+=elapsed(split);
    spans.conversion+=elapsed(start);
    check_pack(edge.pre,g.K*M,3,MaskScale*ChildScale);
    for(const auto& stage:edge.stage)check_pack(stage,g.K*M,2,Delta);
}
} // namespace g3chain
