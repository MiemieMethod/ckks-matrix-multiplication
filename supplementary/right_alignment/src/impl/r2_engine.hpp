#pragma once
#include "v5_types.hpp"
namespace v5 {
using namespace std;
#include "v5_ops.hpp"
#include "v5_client.hpp"
#include "v5_workflow.hpp"
inline constexpr U seed=202612110001ULL;
#include "s12_core.hpp"
}

namespace r2 {
using namespace unified;
using v5::Pack;
using v5::S12Perm;
using v5::S12Workspace;
using v5::s12_tail;
using v5::add_into_ext;
using v5::s12_add_raw;
inline Real delta=1099511627776.0L; // set once by main, before constructing the context
inline const auto flint_path = resolve_flint_path();

// Coarse panel spans. These are disjoint from each other, and include
// work (e.g. scatter/trace) outside the fine-grained backend meters.
enum class Phase { PPMM, KS };
struct PanelTimes { double ppmm=0,ks=0; };
inline thread_local PanelTimes* panel_times=nullptr;
struct PhaseTimer {
    double* dest=nullptr;
    Clock::time_point start{};
    explicit PhaseTimer(Phase phase) {
        if(panel_times) {
            dest=phase==Phase::PPMM?&panel_times->ppmm:&panel_times->ks;
            start=Clock::now();
        }
    }
    ~PhaseTimer() { if(dest)*dest+=elapsed(start); }
};

struct Geometry {
    size_t N,d,m,k,K,r_pack,n,S,r_in,c_in,V0,B;
    Geometry(size_t degree,size_t dimension,size_t outer,size_t inner,size_t slabs,size_t packing):
        N(degree),d(dimension),m(outer),k(inner),K(slabs),r_pack(packing),n(N/2),S(0),r_in(0),c_in(0),V0(0),B(0) {
        require(power2(N)&&N>=4&&d>=2&&power2(m)&&k>=1&&K>=1&&
                (r_pack==1||r_pack==2)&&m<=d/r_pack&&d%(r_pack*m)==0&&n%m==0,
                "v6 geometry domain");
        require(r_pack==2?d%2==0:power2(d),"v6 matrix dimension domain");
        require(k<=std::numeric_limits<size_t>::max()/m,"v6 padded span overflow");
        const size_t mk=m*k;
        require(K==d/mk+size_t(d%mk!=0),"K must be ceil(d/(m*k))");
        S=n/m;r_in=d/(r_pack*m);c_in=d/m;
        require(r_in<=S/c_in&&k<=S/(r_in*c_in),"v6 infeasible box (B=0)");
        V0=r_in*c_in*k;B=S/V0;
    }
    size_t slot(size_t I,size_t batch,size_t w,size_t row,size_t col)const {
        return I*S+batch*V0+w+k*row+k*r_in*col;
    }
};
struct Options {
    bool prod=false,half_key=true,use_merged_doubling_trace=true;
    bool segmented=false,early_rescale=false;
    S inner_stride=1;
};
struct Ledger {
    U MU=0,MAC=0,MD=0,Fused=0,RS=0,NTT=0,iNTT=0,Partial=0,FMM=0;
    std::set<U> galois,products,relin;
    void event(const char* name,U g,size_t) {
        const std::string s(name);
        if(s=="ModUp") ++MU;
        else if(s=="EvkMac"||s=="EvkMacPerm") ++MAC;
        else if(s=="ModDownPoly") ++MD;
        else if(s=="ModDownPoly.fused") ++Fused;
        else if(s=="Rescale.end") ++RS;
        else if(s=="NTT") ++NTT;
        else if(s=="iNTT") ++iNTT;
        else if(s=="PartialNTT") ++Partial;
        else if(s=="GaloisKeyRequest") galois.insert(g);
        else if(s=="ProductKeyRequest") products.insert(g);
        else if(s=="RelinKeyRequest") relin.insert(g);
    }
};
inline U F(size_t w) { return w<=16?U(w)*w*w:7*F(w/2); }
inline U expected_fmm(const Geometry& g,size_t ell) {
    return g.m==1?3*ell*g.N*g.K:ell*g.N/g.m*((g.K/2)*F(2*g.m)+(g.K%2)*4*F(g.m));
}
inline Ledger expected(const Geometry& g,const Options& o,size_t ell) {
    if((o.segmented||o.early_rescale)&&g.k>1) {
        require(!(o.segmented&&o.early_rescale),"isolated ablation ledger");
        Geometry base_geometry=g;base_geometry.k=1;
        Options base_options=o;base_options.segmented=false;base_options.early_rescale=false;
        Ledger base=expected(base_geometry,base_options,ell);
        if(o.early_rescale) {
            const U low=ell-1;
            base.MU+=g.m;base.MAC+=(g.k-1)*g.m;base.MD+=2*g.m;
            base.NTT+=(low*low+2*low)*g.m;base.iNTT+=(low+2)*g.m;
        } else {
            require(g.k==8,"segmented ledger requires 4 x 2");
            base.MU+=2*g.m;base.MAC+=4*g.m;base.MD+=2*g.m;
            base.NTT+=(2*ell*ell+2*ell)*g.m;base.iNTT+=(2*ell+2)*g.m;
        }
        return base;
    }
    Ledger x;const U m=g.m,k=g.k;
    U V;
    if(m==1) { x.MU=k==1?1:2;x.MAC=k;V=k==1?2:3; }
    else if(k==1) { x.MU=x.MAC=o.prod?2*m-1:3*m-2;V=o.prod?2*m:3*m-1; }
    else { x.MU=o.prod?3*m-1:4*m-2;x.MAC=o.prod?(k+1)*m-1:(k+2)*m-2;V=o.prod?3*m:4*m-1; }
    x.RS=m;x.Fused=2*m;x.MD=V-x.Fused;
    x.NTT=ell*ell*x.MU+ell*x.MD+2*(ell-1)*x.RS;
    x.iNTT=ell*x.MU+V+2*x.RS;x.FMM=expected_fmm(g,ell);
    return x;
}
inline void assert_counts(const Ledger& got,const Ledger& want) {
    require(std::tie(got.MU,got.MAC,got.MD,got.Fused,got.RS,got.NTT,got.iNTT,got.Partial,got.FMM)==
            std::tie(want.MU,want.MAC,want.MD,want.Fused,want.RS,want.NTT,want.iNTT,want.Partial,want.FMM),
            "R2 actual operation ledger mismatch");
}
inline void assert_keys(const Ledger& got,const KeyPlan& plan) {
    auto products=plan.products;const bool relin=products.erase(1)!=0;
    require(got.galois==plan.autos&&got.products==products&&
            got.relin==(relin?std::set<U>{1}:std::set<U>{}),"R2 actual used-key set mismatch");
}
inline KeyPlan key_plan(const Context& c,const Geometry& g,const Options& o) {
    KeyPlan p;p.products.insert(1);
    const size_t last=o.half_key?g.m/2:g.m-1;
    for(size_t t=1;t<=last;++t) {
        const U a=sigma(c,S(t*g.S));p.autos.insert(a);if(o.prod)p.products.insert(a);
    }
    const size_t count=o.segmented?4:g.k-1;
    for(size_t t=1;t<=count;++t)p.autos.insert(sigma(c,S(t)*o.inner_stride));
    require(!p.autos.count(1),"identity inner rotation is not a key");
    return p;
}
inline void reformat(const Context& c,Keys& keys) {
    require(!keys.k_format,"evaluation keys already in K-format");
    for(auto* family:{&keys.autos,&keys.products}) for(auto& entry:*family)
        for(size_t d=0;d<entry.second.digits.size();++d) for(size_t l=0;l<=c.L;++l) {
            const auto& m=c.nt[l].m;
            const U gamma=l==c.L?m.R:c.inv_p_mont[l];
            const U weight=d==l?gamma:m.mul(gamma,m.r2);
            for(auto* p:{&entry.second.digits[d].b,&entry.second.digits[d].a})
                for(U& x:p->v[l])x=m.mul(x,weight);
        }
    keys.k_format=true;
}
inline void backend_mode() { lazy_keys=true;mont_tile=true;r2_fmm_enabled=true;v5::reduce_three=true;leaf_width=16; }
inline void pin_cpu0() {
    cpu_set_t mask;CPU_ZERO(&mask);CPU_SET(0,&mask);
    require(sched_setaffinity(0,sizeof(mask),&mask)==0,"CPU 0 affinity failed");
    omp_set_dynamic(0);omp_set_num_threads(1);omp_set_max_active_levels(1);
    require(sched_getcpu()==0&&omp_get_max_threads()==1,"CPU 0/single-thread contract");
}
struct Capture {
    Ledger& out;AuditHook previous;U fmm_begin;
    explicit Capture(Ledger& x):out(x),previous(precision_hook),fmm_begin(r2_fmm_counts.multiplications) {
        require(!previous,"nested measurement");
        precision_hook=[this](const char* s,U g,size_t ell){out.event(s,g,ell);};
    }
    ~Capture() { out.FMM+=r2_fmm_counts.multiplications-fmm_begin;precision_hook=previous; }
};

struct Engine {
    const Context& c;const Flint& fl;Evaluator ev;
    std::map<size_t,std::unique_ptr<S12Workspace>> work;
    std::map<U,S12Perm> perms;
    std::map<size_t,std::vector<std::vector<size_t>>> orbit_cache;
    std::map<std::tuple<size_t,size_t,U>,std::unique_ptr<FlintScratch>> matrix_cache;
    Engine(const Context& ctx,const Flint& lib,const Keys& keys):c(ctx),fl(lib),ev{ctx,keys} {
        require(c.n>=16&&keys.k_format,"R2 engine requires supported N and reformatted K-format keys");
        backend_mode();
    }
    S12Workspace& workspace(size_t ell) {
        auto& p=work[ell];if(!p)p=std::make_unique<S12Workspace>(ev,ell);return *p;
    }
    FlintScratch& matrix(size_t m,size_t K,U modulus) {
        auto& p=matrix_cache[std::make_tuple(m,K,modulus)];
        if(!p)p=std::make_unique<FlintScratch>(fl,2*m,K*m,2*m,modulus);
        return *p;
    }
    const S12Perm& perm(S shift) {
        const U a=sigma(c,shift);
        auto it=perms.find(a);if(it==perms.end())it=perms.emplace(a,S12Perm(c,a)).first;
        return it->second;
    }
    void prepare(const Geometry& g,const Options& o,size_t ell) {
        workspace(ell);
        if(o.early_rescale)workspace(ell-1);
        for(size_t j=1;j<g.k;++j)perm(S(j)*o.inner_stride);
        orbits(g.m);
        if(g.m>1)for(size_t l=0;l<ell;++l)matrix(g.m,g.K,c.nt[l].m.q);
    }
    const std::vector<std::vector<size_t>>& orbits(size_t m) {
        auto it=orbit_cache.find(m);if(it!=orbit_cache.end())return it->second;
        std::vector<std::vector<size_t>> result;std::vector<bool> seen(c.n);
        const U a=sigma(c,S(c.n/2/m));
        for(size_t start=0;start<c.n;++start) if(!seen[start]) {
            size_t j=start;std::vector<size_t> orbit;
            for(size_t t=0;t<m;++t) {
                require(!seen[j],"R2 orbit overlap");seen[j]=true;orbit.push_back(c.nt[0].br[j]);
                j=((2*j+1)*a%(2*c.n)-1)/2;
            }
            require(j==start,"R2 orbit closure");result.push_back(std::move(orbit));
        }
        return orbit_cache.emplace(m,std::move(result)).first->second;
    }
    std::vector<std::array<Poly,4>> four(const Pack& a,const Pack& b,const Geometry& g,bool half) {
        require(a.size()==g.K*g.m&&b.size()==a.size(),"macro input ciphertext count");
        const size_t ell=a.at(0).b.v.size();
        for(const auto* pack:{&a,&b})for(const auto& x:*pack)
            require(x.b.v.size()==ell&&x.a.v.size()==ell&&x.scale==pack->front().scale,
                    "macro common level/scale contract");
        std::vector<std::array<Poly,4>> w(g.m);
        for(auto& block:w)for(auto& p:block)p=Poly(ell,c.n);
        PhaseTimer timer(Phase::PPMM);
        if(g.m==1) {
            std::array<Vec,4> in;for(auto& v:in)v.resize(g.K);
            for(size_t l=0;l<ell;++l)for(size_t j=0;j<c.n;++j) {
                for(size_t slab=0;slab<g.K;++slab) {
                    in[0][slab]=a[slab].b.v[l][j];in[1][slab]=a[slab].a.v[l][j];
                    in[2][slab]=b[slab].b.v[l][j];in[3][slab]=b[slab].a.v[l][j];
                }
                const auto z=r2_karatsuba(in[0].data(),in[1].data(),in[2].data(),in[3].data(),g.K,c.nt[l].m);
                w[0][0].v[l][j]=z[0];w[0][2].v[l][j]=z[1];w[0][3].v[l][j]=z[2];
            }
            return w;
        }
        const auto& orbit_list=orbits(g.m);
        for(size_t l=0;l<ell;++l) {
            auto& mm=matrix(g.m,g.K,c.nt[l].m.q);
            for(const auto& orbit:orbit_list) {
                for(size_t slab=0;slab<g.K;++slab)for(size_t i=0;i<g.m;++i)
                    for(size_t j=0;j<g.m;++j)for(size_t p=0;p<2;++p) {
                        mm.a.at(p*g.m+i,slab*g.m+j)=part(a[slab*g.m+(j+g.m-i)%g.m],p).v[l][orbit[i]];
                        mm.b.at(slab*g.m+i,p*g.m+j)=part(b[slab*g.m+(j+g.m-i)%g.m],p).v[l][orbit[j]];
                    }
                mm.run();
                for(size_t i=0;i<g.m;++i)for(size_t j=0;j<g.m;++j) {
                    const size_t t=(j+g.m-i)%g.m;const bool col=half&&t>g.m/2;
                    for(size_t p=0;p<2;++p)for(size_t q=0;q<2;++q)
                        w[t][col?2*q+p:2*p+q].v[l][orbit[col?j:i]]=mm.c.at(p*g.m+i,q*g.m+j);
                }
            }
        }
        return w;
    }
    Poly trace(const Poly& z,size_t k,S stride,size_t ell,bool ext,bool chain) {
        if(k==1)return z;
        if(!chain) {
            Poly out=z;for(size_t j=1;j<k;++j)s12_add_raw(c,out,z,perm(S(j)*stride),ell,ext);
            return out;
        }
        const size_t half=k/2;
        Poly out=trace(z,half,stride,ell,ext,true),copy=out;
        s12_add_raw(c,out,copy,perm(S(half)*stride),ell,ext);
        if(k%2)s12_add_raw(c,out,z,perm(S(2*half)*stride),ell,ext);
        return out;
    }
    void embed(Poly& ext,const Poly& z,size_t ell) {
        require(ext.v.size()==ell+1&&z.v.size()==ell,"K-format embedding shape");
        for(size_t l=0;l<ell;++l)for(size_t j=0;j<c.n;++j)
            ext.v[l][j]=c.nt[l].m.add(ext.v[l][j],z.v[l][j]);
        // Deliberately do not touch ext.v[ell] (prime P).
    }
    Ct linear(Ct x,U g) {
        if(g==1)return x;
        PhaseTimer timer(Phase::KS);
        auto& ws=workspace(x.b.v.size());ws.clear(ws.B);ws.clear(ws.A);
        ws.modup(x.a);ws.mac(ws.B,ws.A,ev.keys.autos.at(g),g);
        add_into(c,x.b,ws.pmd(ws.B));x.a=ws.pmd(ws.A);return x;
    }
    Ct rotate(const Ct& x,S shift) { const U a=sigma(c,shift);return a==1?x:linear(raw(c,x,a),a); }
    Ct post(std::array<Poly,4>& w,U g,const Geometry& geometry,const Options& o,Real scale) {
        PhaseTimer timer(Phase::KS);
        ExtraTimer phase1(extra.outer);
        const size_t ell=w[0].v.size();auto& ws=workspace(ell);
        ws.clear(ws.B);ws.clear(ws.A);Poly a=std::move(w[2]);
        if(g==1) {
            ws.modup(w[3]);ws.mac(ws.B,ws.A,ev.keys.products.at(1),1);add_into(c,a,w[1]);
        } else if(o.prod) {
            ws.modup(w[1]);ws.mac(ws.B,ws.A,ev.keys.autos.at(g),g);
            ws.modup(w[3]);ws.mac(ws.B,ws.A,ev.keys.products.at(g),g,nullptr,true);
        } else {
            ws.clear(ws.Btmp);ws.clear(ws.Atmp);
            ws.modup(w[1]);ws.modup_second(w[3]);
            ws.mac_pair(ws.B,ws.A,ws.Btmp,ws.Atmp,ev.keys.autos.at(g),g);
            add_into_ext(c,ws.A,ws.Btmp,ell);
            ws.modup(ws.pmd(ws.Atmp));ws.mac(ws.B,ws.A,ev.keys.products.at(1),1);
        }
        if(geometry.k==1){phase1.end();return s12_tail(c,Ct{std::move(w[0]),std::move(a),scale},ws.B,ws.A,ws.coeff);}
        if(o.early_rescale) {
            Ct x=s12_tail(c,Ct{std::move(w[0]),std::move(a),scale},ws.B,ws.A,ws.coeff);
            auto& low=workspace(ell-1);low.clear(low.B);low.clear(low.A);
            low.modup(x.a);
            Poly b=trace(x.b,geometry.k,o.inner_stride,ell-1,false,false);
            for(size_t j=1;j<geometry.k;++j) {
                const auto& p=perm(S(j)*o.inner_stride);
                low.mac(low.B,low.A,ev.keys.autos.at(p.g),p.g,&p);
            }
            add_into(c,b,low.pmd(low.B));add_into(c,x.a,low.pmd(low.A));
            return {std::move(b),std::move(x.a),x.scale};
        }
        add_into(c,a,ws.pmd(ws.A));
        phase1.end();ExtraTimer phase2(extra.inner);
        const std::vector<size_t> stages=o.segmented?std::vector<size_t>{4,2}:std::vector<size_t>{geometry.k};
        require(!o.segmented||geometry.k==8,"segmented option is exactly 4 x 2 at k=8");
        Poly base=w[0];S stride=o.inner_stride;
        for(size_t stage=0;stage<stages.size();++stage) {
            const size_t radix=stages[stage];
            if(o.use_merged_doubling_trace) {
                embed(ws.B,base,ell);base=Poly(ell,c.n);
                ws.Btmp=trace(ws.B,radix,stride,ell,true,true);
            } else {
                base=trace(base,radix,stride,ell,false,false);
                ws.Btmp=trace(ws.B,radix,stride,ell,true,false);
            }
            ws.clear(ws.Atmp);ws.modup(a);
            for(size_t j=1;j<radix;++j) {
                const auto& p=perm(S(j)*stride);
                ws.mac(ws.Btmp,ws.Atmp,ev.keys.autos.at(p.g),p.g,&p);
            }
            if(stage+1==stages.size()){phase2.end();return s12_tail(c,Ct{std::move(base),std::move(a),scale},ws.Btmp,ws.Atmp,ws.coeff);}
            add_into(c,a,ws.pmd(ws.Atmp));ws.B=ws.Btmp;stride*=S(radix);
        }
        throw std::logic_error("empty Stage-2 plan");
    }
    Pack product(const Pack& a,const Pack& b,const Geometry& g,const Options& o) {
        require(g.N==c.n,"engine ring geometry mismatch");
        require(!(o.segmented&&o.early_rescale),"ablations must be isolated");
        auto w=four(a,b,g,o.half_key);Pack out(g.m);
        for(size_t t=0;t<g.m;++t) {
            const size_t u=o.half_key&&t>g.m/2?g.m-t:t;
            out[t]=post(w[t],sigma(c,S(u*g.S)),g,o,a[0].scale*b[0].scale);
        }
        return out;
    }
};

struct ClientTimes { double fft_s=0,prng_s=0,enc_ntt_s=0; };
struct ClientFftScope {
    double* previous;
    explicit ClientFftScope(double& seconds):previous(client_fft_seconds) { client_fft_seconds=&seconds; }
    ~ClientFftScope() { client_fft_seconds=previous; }
};
struct ClientTableScope {
    const ClientTables* previous;
    explicit ClientTableScope(const ClientTables& tables):previous(client_tables) { client_tables=&tables; }
    ~ClientTableScope() { client_tables=previous; }
};
struct Dense {
    size_t batches,d;bool real;std::vector<Complex> x;
    Dense(size_t b,size_t dim,bool is_real):batches(b),d(dim),real(is_real),x(b*dim*dim) {}
    Complex& at(size_t b,size_t i,size_t j) { return x[(b*d+i)*d+j]; }
    Complex at(size_t b,size_t i,size_t j)const { return x[(b*d+i)*d+j]; }
};
inline Dense input(size_t batches,size_t d,bool real,U seed,U side,ClientTimes* times=nullptr,size_t first=0) {
    const auto start=Clock::now();Dense a(batches,d,real);
    const Real bound=1/std::sqrt(Real(real?d:2*d));
    for(size_t b=0;b<batches;++b) {
        Rng rng{mix(seed^mix(UINT64_C(0x494e505554)+2*(first+b)+side))};
        for(size_t i=0;i<d;++i)for(size_t j=0;j<d;++j) {
            const Real re=(2*rng.unit()-1)*bound;
            const Real im=real?0:(2*rng.unit()-1)*bound;a.at(b,i,j)={re,im};
        }
    }
    if(times)times->prng_s+=elapsed(start);
    return a;
}
inline Dense oracle(const Dense& a,const Dense& b) {
    require(a.batches==b.batches&&a.d==b.d&&a.real==b.real,"oracle shape");
    Dense out(a.batches,a.d,a.real);
    for(size_t bs=0;bs<a.batches;++bs)for(size_t i=0;i<a.d;++i)for(size_t j=0;j<a.d;++j) {
        if(a.real) {
            Real sum=0,cor=0;
            for(size_t t=0;t<a.d;++t) { const Real y=a.at(bs,i,t).real()*b.at(bs,t,j).real()-cor,z=sum+y;cor=(z-sum)-y;sum=z; }
            out.at(bs,i,j)=sum;
        } else {
            Complex sum=0,cor=0;
            for(size_t t=0;t<a.d;++t) { const Complex y=a.at(bs,i,t)*b.at(bs,t,j)-cor,z=sum+y;cor=(z-sum)-y;sum=z; }
            out.at(bs,i,j)=sum;
        }
    }
    return out;
}
inline std::string input_digest(const Dense& a,const Dense& b) {
    std::ostringstream s;s.imbue(std::locale::classic());s<<std::hexfloat;
    s<<a.batches<<','<<a.d<<','<<a.real<<';';
    for(const Dense* p:{&a,&b})for(const auto& z:p->x)s<<z.real()<<','<<z.imag()<<';';
    const auto bytes=s.str();return sha256_bytes(std::vector<uint8_t>(bytes.begin(),bytes.end()));
}
inline std::string ciphertext_digest(const Pack& pack) {
    // Use the backend byte hash below: no long-double object padding is hashed.
    std::vector<uint8_t> bytes;
    auto word=[&](U x){for(unsigned j=0;j<8;++j)bytes.push_back(uint8_t(x>>(8*j)));};
    word(pack.size());
    for(const auto& x:pack) {
        word(x.b.v.size());
        const std::string scale=v5::decimal(x.scale);word(scale.size());bytes.insert(bytes.end(),scale.begin(),scale.end());
        for(const auto* p:{&x.b,&x.a})for(const auto& limb:p->v)for(U v:limb)word(v);
    }
    return sha256_bytes(bytes);
}
struct Client {
    const Context& c;Secret secret;ClientTables tables;mutable ClientTimes times;mutable double decrypt_seconds=0;
    Client(const Context& ctx,U seed):c(ctx),secret(client_secret(c,seed)),tables(c.n,delta) {}
    Ct encrypt_coeffs(std::vector<S> coeff,U seed,Real scale=delta) {
        ExtraTimer elapsed_encrypt(extra.encrypt_coeff);
        require(coeff.size()==c.n,"coefficient vector size");
        Rng rng{seed};Ct ct{Poly(c.L,c.n),Poly(c.L,c.n),scale};
        auto start=Clock::now();
        for(size_t l=0;l<c.L;++l)for(U& x:ct.a.v[l])x=c.nt[l].m.in(rng.uniform(c.nt[l].m.q));
        for(S& x:coeff) { const __int128 z=__int128(x)+rng.error();require(z>=INT64_MIN&&z<=INT64_MAX,"encoding plus error overflow");x=S(z); }
        times.prng_s+=elapsed(start);start=Clock::now();
        for(size_t l=0;l<c.L;++l) {
            const auto& nt=c.nt[l];
            for(size_t j=0;j<c.n;++j)ct.b.v[l][j]=signed_mod(coeff[j],nt.m.q);
            nt.forward(ct.b.v[l]);
            for(size_t j=0;j<c.n;++j)ct.b.v[l][j]=nt.m.sub(ct.b.v[l][j],nt.m.mul(ct.a.v[l][j],secret.full.v[l][j]));
        }
        times.enc_ntt_s+=elapsed(start);return ct;
    }
    Ct encrypt(const std::vector<Complex>& slots,U seed,Real scale=delta) {
        require(scale==tables.scale,"client cached encoding scale");ClientTableScope table_scope(tables);
        ClientFftScope fft_scope(times.fft_s);
        auto coeff=client_encode_coefficients(c.n,slots,scale);
        return encrypt_coeffs(std::move(coeff),seed,scale);
    }
    Pack encode(const Dense& a,const Geometry& g,bool left,U seed,bool unaligned=false) {
        require(a.d==g.d&&a.batches<=g.B&&(g.r_pack==1||a.real),"client input shape");Pack out;
        for(size_t slab=0;slab<g.K;++slab)for(size_t t=0;t<g.m;++t) {
            std::vector<Complex> slots(g.n,Complex(0));
            for(size_t I=0;I<g.m;++I)for(size_t bs=0;bs<a.batches;++bs)
                for(size_t w=0;w<g.k;++w)for(size_t u=0;u<g.r_in;++u)for(size_t v=0;v<g.c_in;++v) {
                    const size_t p=slab*g.m*g.k+(left?(I+t)%g.m:(I+g.m-t)%g.m)*g.k+w;
                    if(p>=g.d)continue;
                    Complex z=left?a.at(bs,I*g.c_in+u,p):a.at(bs,p,I*g.c_in+v);
                    if(left&&g.r_pack==2)z={z.real(),a.at(bs,I*g.c_in+u+g.r_in,p).real()};
                    slots[g.slot(!left&&unaligned?(I+g.m-t)%g.m:I,bs,w,u,v)]=z;
                }
            out.push_back(encrypt(slots,mix(seed^mix(slab*g.m+t))));
        }
        return out;
    }
    std::vector<Complex> decrypt(const Ct& x)const {
        ClientTableScope table_scope(tables);
        const auto start=Clock::now();ClientFftScope fft_scope(times.fft_s);
        auto out=client_decode(c,client_decrypt(c,secret,x),x.scale);decrypt_seconds+=elapsed(start);return out;
    }
    v5::ErrorStats check(const Pack& out,const Dense& reference,const Geometry& g,bool half)const {
        require(out.size()==g.m,"output ciphertext count");v5::ErrorStats error;
        for(size_t t=0;t<g.m;++t) {
            const auto slots=decrypt(out[t]);
            for(size_t I=0;I<g.m;++I)for(size_t bs=0;bs<reference.batches;++bs)
                for(size_t u=0;u<g.r_in;++u)for(size_t v=0;v<g.c_in;++v) {
                    const size_t J=(I+t)%g.m;const Complex z=slots[g.slot(half&&t>g.m/2?J:I,bs,0,u,v)];
                    if(g.r_pack==1)error.add(z,reference.at(bs,I*g.c_in+u,J*g.c_in+v));
                    else {
                        error.add(z.real(),reference.at(bs,I*g.c_in+u,J*g.c_in+v));
                        error.add(z.imag(),reference.at(bs,I*g.c_in+u+g.r_in,J*g.c_in+v));
                    }
                }
        }
        return error;
    }
};
} // namespace r2
