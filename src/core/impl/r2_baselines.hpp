#pragma once
#include "r2_engine.hpp"
#include "r2_chameleon.hpp"
namespace r2 {
// Native L/LP retain the frozen separate pMD boundaries. The two Std
// Galois switches share a key traversal, without silently substituting X.
inline Pack native_l(Engine& e,const Pack& left,Pack col,const Geometry& g,bool prod) {
    require(g.k==1&&g.K==1&&g.r_pack==1&&g.m==g.d,"native L geometry");
    for(size_t t=1;t<g.m;++t)col[t]=e.rotate(col[t],-S(t*g.S));
    auto w=e.four(left,col,g,false);Pack out(g.m);
    auto& ws=e.workspace(left[0].b.v.size());
    for(size_t t=0;t<g.m;++t) {
        const U galois=sigma(e.c,S(t*g.S));const Real scale=left[0].scale*col[0].scale;
        if(prod||t==0) { Options o;o.prod=prod;o.half_key=false;out[t]=e.post(w[t],galois,g,o,scale);continue; }
        PhaseTimer timer(Phase::KS);
        ws.clear(ws.B);ws.clear(ws.A);ws.clear(ws.Btmp);ws.clear(ws.Atmp);
        ws.modup(w[t][1]);ws.modup_second(w[t][3]);
        ws.mac_pair(ws.B,ws.A,ws.Btmp,ws.Atmp,e.ev.keys.autos.at(galois),galois);
        Ct beta{std::move(w[t][0]),ws.pmd(ws.A),scale};add_into(e.c,beta.b,ws.pmd(ws.B));
        Poly alpha_b=std::move(w[t][2]);add_into(e.c,alpha_b,ws.pmd(ws.Btmp));
        Poly alpha_a=ws.pmd(ws.Atmp);add_into(e.c,beta.a,alpha_b);
        ws.clear(ws.B);ws.clear(ws.A);ws.modup(alpha_a);ws.mac(ws.B,ws.A,e.ev.keys.products.at(1),1);
        out[t]=s12_tail(e.c,std::move(beta),ws.B,ws.A,ws.coeff);
    }
    return out;
}
inline Pack encode_native_right(Client& client,const Dense& a,const Geometry& g,U seed) {
    require(g.k==1&&g.K==1&&g.m==g.d&&a.batches<=g.B,"native right client geometry");
    Pack out;
    for(size_t t=0;t<g.m;++t) {
        std::vector<Complex> slots(g.n,Complex(0));
        for(size_t I=0;I<g.m;++I)for(size_t bs=0;bs<a.batches;++bs)
            slots[I*g.S+bs]=a.at(bs,I,(I+t)%g.m);
        out.push_back(client.encrypt(slots,mix(seed^mix(t))));
    }
    return out;
}
struct RealBlocks { Pack a;std::array<Pack,2> b; };
inline RealBlocks encode_rc(Client& client,const Dense& a,const Dense& b,const Geometry& g,U seed) {
    require(a.real&&b.real&&a.d==g.d&&b.d==g.d&&a.batches==b.batches&&
            g.m==g.d/2&&g.k==1&&g.K==2&&a.batches<=g.S,"X-RC client domain");
    RealBlocks out;
    for(size_t slab=0;slab<2;++slab)for(size_t t=0;t<g.m;++t) {
        std::vector<Complex> slots(g.n,Complex(0));
        for(size_t I=0;I<g.m;++I)for(size_t bs=0;bs<a.batches;++bs) {
            const size_t p=slab*g.m+(I+t)%g.m;
            slots[I*g.S+bs]={a.at(bs,I,p).real(),a.at(bs,I+g.m,p).real()};
        }
        out.a.push_back(client.encrypt(slots,mix(seed^mix(slab*g.m+t))));
        for(size_t block=0;block<2;++block) {
            std::fill(slots.begin(),slots.end(),Complex(0));
            for(size_t J=0;J<g.m;++J)for(size_t bs=0;bs<a.batches;++bs)
                slots[J*g.S+bs]=b.at(bs,slab*g.m+(J+g.m-t)%g.m,block*g.m+J);
            out.b[block].push_back(client.encrypt(slots,mix(seed^mix(UINT64_C(0x5249474854)+block*2*g.m+slab*g.m+t))));
        }
    }
    return out;
}
inline v5::ErrorStats check_rc(const Client& cl,const std::array<Pack,2>& out,const Dense& ref,const Geometry& g) {
    v5::ErrorStats error;
    for(size_t block=0;block<2;++block)for(size_t t=0;t<g.m;++t) {
        const auto slots=cl.decrypt(out[block][t]);
        for(size_t I=0;I<g.m;++I)for(size_t bs=0;bs<ref.batches;++bs) {
            const size_t J=(I+t)%g.m;const Complex z=slots[(t>g.m/2?J:I)*g.S+bs];
            error.add(z.real(),ref.at(bs,I,block*g.m+J));
            error.add(z.imag(),ref.at(bs,I+g.m,block*g.m+J));
        }
    }
    return error;
}

// =========================================================================
// Faithful SinC (CKL26) baselines: C (native 3-CMT), Y (row-prep 2-CMT),
// and Y-RC (real row-lifted 2-block subring width d/2, B = 2n/d, 30d partial).
// Shares the exact same Strassen-Winograd r2_fmm, K-format KS, and C2 tail.
// =========================================================================
struct Read2 {
    const Context& c;
    const Mont& m;
    U p,inv;Wide Q;
    explicit Read2(const Context& ctx):c(ctx),m(ctx.nt[1].m),p(ctx.nt[0].m.q),
        inv(m.in(powmod(p%m.q,m.q-2,m.q))),Q(Wide(p)*m.q){}
    Real center(U x,U y)const{
        const U u=m.mul(m.sub(y,m.barrett(x)),inv);
        const Wide z=x+Wide(u)*p;
        const bool neg=z>Q/2;
        const Wide a=neg?Q-z:z;
        const Real v=std::ldexp(Real(U(a>>64)),64)+Real(U(a));
        return neg?-v:v;
    }
};

inline KeyPlan sinc_key_plan(const Context& c,size_t w) {
    KeyPlan p;
    for(size_t j=1;j<w;++j)p.autos.insert(2*(c.n/w)*j+1);
    p.products.insert(1);
    require(p.autos.size()==w-1&&p.autos.count(1)==0,"SinC key plan");
    return p;
}

struct SincRunner {
    Engine& e;const Context& c;
    std::vector<Vec> powers;
    std::map<size_t,std::unique_ptr<ClientTables>> sub_tables_cache;
    explicit SincRunner(Engine& eng):e(eng),c(eng.c) {
        powers.reserve(c.L);
        for(size_t l=0;l<c.L;++l) {
            const auto& nt=c.nt[l];const auto& m=nt.m;
            const U step=m.in(nt.psi);Vec p(2*c.n);p[0]=m.R;
            for(size_t j=1;j<2*c.n;++j)p[j]=m.mul(p[j-1],step);
            powers.push_back(std::move(p));
        }
    }
    const ClientTables& sub_tables(size_t n_sub) {
        auto& ptr=sub_tables_cache[n_sub];
        if(!ptr)ptr=std::make_unique<ClientTables>(n_sub,delta);
        return *ptr;
    }
    void act(Ct& a,S exp,Ct* even=nullptr)const {
        const U ex=U(exp)&(2*c.n-1);
        if(!ex&&!even)return;
        for(size_t l=0;l<c.L;++l) {
            const auto& nt=c.nt[l];const auto& m=nt.m;
            auto& y=a.b.v[l];auto& z=a.a.v[l];
            for(size_t j=0;j<c.n;++j) {
                const U h=powers[l][((2*nt.br[j]+1)*ex)&(2*c.n-1)];
                const U r=ex?m.mul(y[j],h):y[j],s=ex?m.mul(z[j],h):z[j];
                if(even) {
                    U& u=even->b.v[l][j];U& v=even->a.v[l][j];
                    y[j]=m.sub(u,r);z[j]=m.sub(v,s);u=m.add(u,r);v=m.add(v,s);
                } else { y[j]=r;z[j]=s; }
            }
        }
    }
    void tweak(Pack& a,int sign)const {
        const size_t w=a.size();const unsigned lg=log2_exact(w);
        for(size_t i=0;i<w;++i) { const size_t j=bitrev(i,lg);if(i<j)std::swap(a[i],a[j]); }
        for(size_t len=2;len<=w;len*=2)
            for(size_t j=0;j<w;j+=len)for(size_t i=0;i<len/2;++i)
                act(a[j+i+len/2],sign*S(2*(c.n/len)*i),&a[j+i]);
    }
    Pack cmt(Pack a)const {
        ExtraTimer elapsed_cmt(extra.cmt);
        const size_t w=a.size(),k=c.n/w;
        for(size_t i=0;i<w;++i)act(a[i],S(i));
        tweak(a,1);
        Pack out(w);
        for(size_t t=0;t<w;++t) {
            const U h=2*k*t+1;U inv=1;
            for(unsigned j=0;j<6;++j)inv*=2-h*inv;
            inv%=2*c.n;
            require((inv-1)%(2*k)==0&&(inv*h)%(2*c.n)==1,"SinC CMT inverse");
            Ct x=std::move(a[(inv-1)/(2*k)]);
            auto inv_w=[w](U p){return powmod(w,p-2,p);};
            scalar_multiply(c,x.b,inv_w);scalar_multiply(c,x.a,inv_w);
            out[t]=t?e.linear(raw(c,x,h),h):std::move(x);
        }
        tweak(out,-1);
        for(size_t i=0;i<w;++i)act(out[i],-S(i));
        return out;
    }
#include "unified_cmt.hpp"
    void subring(Ct& x,size_t w,bool to_small)const {
        ExtraTimer elapsed_subring(extra.subring);
        const unsigned lg=log2_exact(w);
        for(auto* v:{&x.a,&x.b})for(size_t l=0;l<c.L;++l) {
            const auto& nt=c.nt[l];const auto& m=nt.m;
            U* p=v->v[l].data();const size_t stop=nt.e-lg;
            if(to_small) {
                for(size_t i=nt.e;i>stop;--i)nt.gs_stage_lazy(p,i-1);
                const U factor=m.in(powmod(w,m.q-2,m.q));
                for(size_t j=0;j<c.n;++j)p[j]=m.mul(p[j],factor);
            } else {
                for(size_t i=stop;i<nt.e;++i)nt.ct_stage_lazy(p,i);
                for(size_t j=0;j<c.n;++j) { U r=p[j];if(r>=m.q2)r-=m.q2;if(r>=m.q)r-=m.q;p[j]=r; }
            }
            precision_event("PartialNTT",0,c.L);
        }
    }
    Ct finish(Ct left,Ct right)const {
        PhaseTimer timer(Phase::KS);
        require(left.scale==right.scale,"SinC finish scale");
        auto& ws=e.workspace(c.L);ws.clear(ws.B);ws.clear(ws.A);
        ws.modup(right.a);ws.mac(ws.B,ws.A,e.ev.keys.products.at(1),1);
        add_into(c,left.a,right.b);
        return s12_tail(c,std::move(left),ws.B,ws.A,ws.coeff);
    }
    Pack eval_complex(Pack a,Pack b,size_t d,bool rows) {
        require(a.size()==d&&b.size()==d,"SinC input width");
        const Real scale=a[0].scale*b[0].scale;
        if(!rows)b=cmt(std::move(b));
        Pack lo(d),hi(d);
        for(size_t j=0;j<d;++j) {
            lo[j]=Ct{Poly(c.L,c.n),Poly(c.L,c.n),scale};
            hi[j]=Ct{Poly(c.L,c.n),Poly(c.L,c.n),scale};
            subring(a[j],d,true);subring(b[j],d,true);
        }
        {
            PhaseTimer timer(Phase::PPMM);
            for(size_t l=0;l<c.L;++l) {
                auto& s=e.matrix(d,1,c.nt[l].m.q);
                for(size_t t=0;t<c.n/d;++t) {
                    for(size_t i=0;i<d;++i)for(size_t j=0;j<d;++j) {
                        s.a.at(i,j)=a[j].b.v[l][t*d+i];s.a.at(d+i,j)=a[j].a.v[l][t*d+i];
                        s.b.at(i,j)=b[i].b.v[l][t*d+j];s.b.at(i,d+j)=b[i].a.v[l][t*d+j];
                    }
                    s.run();
                    for(size_t i=0;i<d;++i)for(size_t j=0;j<d;++j) {
                        lo[i].b.v[l][t*d+j]=s.c.at(i,j);lo[i].a.v[l][t*d+j]=s.c.at(i,d+j);
                        hi[i].b.v[l][t*d+j]=s.c.at(d+i,j);hi[i].a.v[l][t*d+j]=s.c.at(d+i,d+j);
                    }
                }
            }
        }
        Pack().swap(a);Pack().swap(b);
        for(size_t j=0;j<d;++j) { subring(lo[j],d,false);subring(hi[j],d,false); }
        output_cmt(lo,hi);auto& p=lo;auto& q=hi;
        for(size_t j=0;j<d;++j)p[j]=finish(std::move(p[j]),std::move(q[j]));
        return lo;
    }
    std::array<Pack,2> eval_rc(RealBlocks in,size_t d) {
        const size_t w=d/2;
        require(in.a.size()==d&&in.b[0].size()==d&&in.b[1].size()==d,"Y-RC input counts");
        const Real scale=in.a[0].scale*in.b[0][0].scale;
        Pack& a=in.a;auto& b=in.b;
        for(size_t j=0;j<d;++j) { subring(a[j],w,true);subring(b[0][j],w,true);subring(b[1][j],w,true); }
        std::array<Pack,2> out;
        for(size_t blk=0;blk<2;++blk) {
            Pack lo(w),hi(w);
            for(size_t j=0;j<w;++j) {
                lo[j]=Ct{Poly(c.L,c.n),Poly(c.L,c.n),scale};
                hi[j]=Ct{Poly(c.L,c.n),Poly(c.L,c.n),scale};
            }
            {
                PhaseTimer timer(Phase::PPMM);
                for(size_t l=0;l<c.L;++l) {
                    auto& s=e.matrix(w,2,c.nt[l].m.q);
                    for(size_t t=0;t<c.n/w;++t) {
                        for(size_t slab=0;slab<2;++slab)for(size_t i=0;i<w;++i)for(size_t u=0;u<w;++u) {
                            s.a.at(i,slab*w+u)=a[slab*w+u].b.v[l][t*w+i];
                            s.a.at(w+i,slab*w+u)=a[slab*w+u].a.v[l][t*w+i];
                            s.b.at(slab*w+u,i)=b[blk][slab*w+u].b.v[l][t*w+i];
                            s.b.at(slab*w+u,w+i)=b[blk][slab*w+u].a.v[l][t*w+i];
                        }
                        s.run();
                        for(size_t i=0;i<w;++i)for(size_t j=0;j<w;++j) {
                            lo[i].b.v[l][t*w+j]=s.c.at(i,j);lo[i].a.v[l][t*w+j]=s.c.at(i,w+j);
                            hi[i].b.v[l][t*w+j]=s.c.at(w+i,j);hi[i].a.v[l][t*w+j]=s.c.at(w+i,w+j);
                        }
                    }
                }
            }
            for(size_t j=0;j<w;++j) { subring(lo[j],w,false);subring(hi[j],w,false); }
            output_cmt(lo,hi);auto& p=lo;auto& q=hi;
            for(size_t j=0;j<w;++j)p[j]=finish(std::move(p[j]),std::move(q[j]));
            out[blk]=std::move(p);
        }
        return out;
    }
    // Both SinC layouts use the same coefficient interleaving and CKKS
    // encryption. A column (or row) contains w interleaved slot vectors.
    template<class Fill>
    Pack encode_square(Client& cl,size_t w,bool rows,U seed,Fill fill) {
        const size_t n_sub=c.n/w;
        const auto& tab=sub_tables(n_sub);ClientTableScope ts(tab);ClientFftScope fs(cl.times.fft_s);
        Pack out;out.reserve(w);
        std::vector<Complex> z(n_sub/2,Complex(0)); // inactive suffix stays zero
        for(size_t j=0;j<w;++j) {
            std::vector<S> u(c.n);
            for(size_t i=0;i<w;++i) {
                fill(rows?j:i,rows?i:j,z);
                const auto v=client_encode_coefficients(n_sub,z,delta);
                for(size_t p=0;p<n_sub;++p)u[p*w+i]=v[p];
            }
            out.push_back(cl.encrypt_coeffs(std::move(u),mix(seed^mix(j))));
        }
        return out;
    }
    Pack encode_complex(Client& cl,const Dense& a,size_t d,bool rows,U seed) {
        require(d>0&&c.n%d==0&&a.d==d&&a.batches<=c.n/d/2,"SinC encode shape");
        return encode_square(cl,d,rows,seed,[&](size_t i,size_t j,std::vector<Complex>& z) {
            for(size_t bs=0;bs<a.batches;++bs)z[bs]=a.at(bs,i,j);
        });
    }
    Pack encode_adaptive(Client& cl,const Dense& a,const ChameleonPlan& p,bool left,bool rows,U seed) {
        require(p.N==c.n&&p.d==a.d&&p.batches==a.batches&&p.real==a.real&&!(left&&rows),
                "Chameleon operand shape or orientation");
        const bool pair_a=p.pairing=="rows"&&left;
        const bool pair_b=p.pairing=="cols"&&!left;
        return encode_square(cl,p.w,rows,seed,[&](size_t i,size_t j,std::vector<Complex>& z) {
            for(size_t s=0;s<p.slots.size();++s) {
                const auto& slot=p.slots[s];
                const size_t row=(left?slot.alpha:slot.gamma)*p.w+i;
                const size_t col=(left?slot.gamma:slot.beta)*p.w+j;
                z[s]=a.at(slot.batch,row,col);
                // The other operand is common and remains real.
                if(pair_a)z[s].imag(a.at(slot.batch,row+p.w,col).real());
                if(pair_b)z[s].imag(a.at(slot.batch,row,col+p.w).real());
            }
        });
    }
    RealBlocks encode_rc(Client& cl,const Dense& a,const Dense& b,size_t d,U seed) {
        const size_t w=d/2,n_sub=c.n/w;
        require(a.real&&b.real&&a.d==d&&b.d==d&&a.batches==b.batches&&a.batches<=n_sub/2,"Y-RC encode shape");
        const auto& tab=sub_tables(n_sub);ClientTableScope ts(tab);ClientFftScope fs(cl.times.fft_s);
        RealBlocks out;out.a.reserve(d);out.b[0].reserve(d);out.b[1].reserve(d);
        std::vector<Complex> z(n_sub/2,Complex(0));
        for(size_t slab=0;slab<2;++slab)for(size_t u_idx=0;u_idx<w;++u_idx) {
            std::vector<S> ua(c.n,0);
            for(size_t i=0;i<w;++i) {
                std::fill(z.begin(),z.end(),Complex(0));
                for(size_t bs=0;bs<a.batches;++bs)
                    z[bs]={a.at(bs,i,slab*w+u_idx).real(),a.at(bs,i+w,slab*w+u_idx).real()};
                auto v=client_encode_coefficients(n_sub,z,delta);
                for(size_t p=0;p<n_sub;++p)ua[p*w+i]=v[p];
            }
            out.a.push_back(cl.encrypt_coeffs(std::move(ua),mix(seed^mix(slab*w+u_idx))));
            for(size_t blk=0;blk<2;++blk) {
                std::vector<S> ub(c.n,0);
                for(size_t j=0;j<w;++j) {
                    std::fill(z.begin(),z.end(),Complex(0));
                    for(size_t bs=0;bs<b.batches;++bs)z[bs]=b.at(bs,slab*w+u_idx,blk*w+j);
                    auto v=client_encode_coefficients(n_sub,z,delta);
                    for(size_t p=0;p<n_sub;++p)ub[p*w+j]=v[p];
                }
                out.b[blk].push_back(cl.encrypt_coeffs(std::move(ub),mix(seed^mix(UINT64_C(0x59524342)+blk*d+slab*w+u_idx))));
            }
        }
        return out;
    }
    // Decode one SinC column at a time. Keep the same two-limb CRT and
    // local 5-power ordering as check_complex. For the comparison panel
    // only logical output placement/reduction is charged to recon_s.
    template<class Scatter>
    void decode_columns(const Client& cl,const Pack& out,size_t w,size_t used,
                        double& recon_s,Scatter scatter) {
        require(w>0&&out.size()==w&&c.n%w==0&&used>0&&used<=c.n/w/2,
                "SinC column decode shape");
        const size_t k=c.n/w;
        const auto& tab=sub_tables(k);
        ClientTableScope ts(tab);ClientFftScope fs(cl.times.fft_s);
        Read2 read(c);
        std::vector<Complex> z(k),column(used*w);
        std::vector<size_t> order(k/2);
        U gp=1;
        for(auto& index:order) { index=(gp-1)/2;gp=(gp*5)%(2*k); }
        for(size_t j=0;j<w;++j) {
            Poly r=client_decrypt(c,cl.secret,out[j]);
            require(r.v.size()==2,"SinC panel output limbs");
            for(size_t l=0;l<2;++l)c.nt[l].inverse(r.v[l]);
            for(size_t i=0;i<w;++i) {
                for(size_t h=0;h<k;++h)
                    z[h]=(read.center(r.v[0][h*w+i],r.v[1][h*w+i])/out[j].scale)*tab.dec[h];
                fft(z,false);
                for(size_t s=0;s<used;++s)column[s*w+i]=z[order[s]];
            }
            const auto start=Clock::now();
            for(size_t s=0;s<used;++s)
                for(size_t i=0;i<w;++i)scatter(s,i,j,column[s*w+i]);
            recon_s+=elapsed(start);
        }
    }
    Dense decode_complex(const Client& cl,const Pack& out,size_t batches,size_t d,double& recon_s) {
        const auto start=Clock::now();
        Dense result(batches,d,false);
        decode_columns(cl,out,d,batches,recon_s,[&](size_t s,size_t i,size_t j,Complex val) {
            result.at(s,i,j)=val;
        });
        cl.decrypt_seconds+=elapsed(start);
        return result;
    }
    Dense decode_rc(const Client& cl,const std::array<Pack,2>& out,size_t batches,size_t d,double& recon_s) {
        require(d>=2&&d%2==0,"Y-RC decode dimension");
        const auto start=Clock::now();
        Dense result(batches,d,true);
        const size_t w=d/2;
        for(size_t b=0;b<2;++b) {
            decode_columns(cl,out[b],w,batches,recon_s,[&](size_t s,size_t i,size_t j,Complex val) {
                result.at(s,i,b*w+j)=val.real();
                result.at(s,i+w,b*w+j)=val.imag();
            });
        }
        cl.decrypt_seconds+=elapsed(start);
        return result;
    }
    Dense decode_adaptive(const Client& cl,const Pack& out,const ChameleonPlan& p,double& recon_s) {
        require(p.N==c.n,"Chameleon decode ring");
        const auto start=Clock::now();
        Dense result(p.batches,p.d,p.real);
        const bool pair_a=p.pairing=="rows",pair_b=p.pairing=="cols";
        // Logical client reconstruction (section 10.3). Each destination
        // receives one contribution per gamma. The server returns packed
        // partial products, so these are visible to the decrypting party.
        decode_columns(cl,out,p.w,p.slots.size(),recon_s,[&](size_t s,size_t i,size_t j,Complex val) {
            const auto& slot=p.slots[s];
            const size_t row=slot.alpha*p.w+i,col=slot.beta*p.w+j;
            if(pair_a||pair_b) {
                result.at(slot.batch,row,col)+=val.real();
                result.at(slot.batch,row+(pair_a?p.w:0),col+(pair_b?p.w:0))+=val.imag();
            } else {
                result.at(slot.batch,row,col)+=val;
            }
        });
        cl.decrypt_seconds+=elapsed(start);
        return result;
    }
    v5::ErrorStats check_adaptive(const Client& cl,const Pack& out,const Dense& ref,
                                  const ChameleonPlan& p,double& recon_s) {
        require(ref.batches==p.batches&&ref.d==p.d&&ref.real==p.real,"Chameleon reference shape");
        const auto result=decode_adaptive(cl,out,p,recon_s);
        v5::ErrorStats error;
        for(size_t i=0;i<ref.x.size();++i)error.add(result.x[i],ref.x[i]);
        return error;
    }
    v5::ErrorStats check_complex(const Client& cl,const Pack& out,const Dense& ref,size_t d) {
        const size_t n_sub=c.n/d;require(out.size()==d,"SinC output width");
        const auto& tab=sub_tables(n_sub);Read2 read(c);
        v5::ErrorStats error;std::vector<Complex> z(n_sub);
        const auto start=Clock::now();ClientFftScope fs(cl.times.fft_s);
        for(size_t t=0;t<d;++t) {
            Poly r=client_decrypt(c,cl.secret,out[t]);require(r.v.size()==2,"SinC output limbs");
            for(size_t l=0;l<2;++l)c.nt[l].inverse(r.v[l]);
            for(size_t i=0;i<d;++i) {
                for(size_t p=0;p<n_sub;++p)z[p]=(read.center(r.v[0][p*d+i],r.v[1][p*d+i])/out[t].scale)*tab.dec[p];
                fft(z,false);U gp=1;
                for(size_t bs=0;bs<ref.batches;++bs) { error.add(z[(gp-1)/2],ref.at(bs,i,t));gp=(gp*5)%(2*n_sub); }
            }
        }
        cl.decrypt_seconds+=elapsed(start);return error;
    }
    v5::ErrorStats check_rc(const Client& cl,const std::array<Pack,2>& out,const Dense& ref,size_t d) {
        const size_t w=d/2,n_sub=c.n/w;require(out[0].size()==w&&out[1].size()==w,"Y-RC output width");
        const auto& tab=sub_tables(n_sub);Read2 read(c);
        v5::ErrorStats error;std::vector<Complex> z(n_sub);
        const auto start=Clock::now();ClientFftScope fs(cl.times.fft_s);
        for(size_t blk=0;blk<2;++blk)for(size_t t=0;t<w;++t) {
            Poly r=client_decrypt(c,cl.secret,out[blk][t]);require(r.v.size()==2,"Y-RC output limbs");
            for(size_t l=0;l<2;++l)c.nt[l].inverse(r.v[l]);
            for(size_t i=0;i<w;++i) {
                for(size_t p=0;p<n_sub;++p)z[p]=(read.center(r.v[0][p*w+i],r.v[1][p*w+i])/out[blk][t].scale)*tab.dec[p];
                fft(z,false);U gp=1;
                for(size_t bs=0;bs<ref.batches;++bs) {
                    const Complex val=z[(gp-1)/2];
                    error.add(val.real(),ref.at(bs,i,blk*w+t));
                    error.add(val.imag(),ref.at(bs,i+w,blk*w+t));
                    gp=(gp*5)%(2*n_sub);
                }
            }
        }
        cl.decrypt_seconds+=elapsed(start);return error;
    }
};

inline Ledger baseline_ledger(const Context& c,const Geometry& g,const std::string& route,bool prod) {
    Ledger x;const U d=g.d;
    if(route=="X-RC"||route=="XP-RC") {
        Options o;o.prod=prod;x=expected(g,o,c.L);
        x.MU*=2;x.MAC*=2;x.MD*=2;x.Fused*=2;x.RS*=2;x.NTT*=2;x.iNTT*=2;x.FMM*=2;return x;
    }
    if(route=="C"||route=="Y") {
        const bool rows=route=="Y";
        x.MU=x.MAC=rows?3*d-2:4*d-3;const U V=rows?6*d-4:8*d-6;
        x.RS=d;x.Fused=2*d;x.MD=V-x.Fused;x.Partial=8*d*c.L;
        x.NTT=c.L*c.L*x.MU+c.L*x.MD+2*(c.L-1)*d;x.iNTT=c.L*x.MU+V+2*d;
        x.FMM=expected_fmm(g,c.L);return x;
    }
    if(route=="Y-RC") {
        x.MU=x.MAC=3*d-4;const U V=6*d-8;
        x.RS=d;x.Fused=2*d;x.MD=V-x.Fused;x.Partial=10*d*c.L;
        x.NTT=c.L*c.L*x.MU+c.L*x.MD+2*(c.L-1)*d;x.iNTT=c.L*x.MU+V+2*d;
        x.FMM=4*c.L*c.n*F(d)/d;return x;
    }
    require(route=="L"||route=="LP","baseline ledger is not implemented for this route");
    const U V=prod?4*d-2:8*d-6;
    x.MU=x.MAC=prod?3*d-2:4*d-3;x.RS=d;x.Fused=2*d;x.MD=V-x.Fused;
    x.NTT=c.L*c.L*x.MU+c.L*x.MD+2*(c.L-1)*d;x.iNTT=c.L*x.MU+V+2*d;
    x.FMM=expected_fmm(g,c.L);return x;
}
inline void require_available_route(const std::string& route) {
    require(route=="U"||route=="X"||route=="XP"||route=="L"||route=="LP"||
            route=="X-RC"||route=="XP-RC"||route=="C"||route=="Y"||route=="Y-RC","unknown R2 route");
}
} // namespace r2
