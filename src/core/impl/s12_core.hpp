#pragma once
// Include inside namespace v5 after including the unmodified R1 driver.
// One Std product, a Row root and one thread. All server helpers take only
// public parameters, evaluation keys and ciphertexts. Driver owns the client.
enum class S12Mode { Base, S1b, Flat, BSGS, Fused };

inline bool s12_fused(S12Mode m){ return m==S12Mode::Flat || m==S12Mode::BSGS || m==S12Mode::Fused; }
inline KeyPlan s12_plan(const Config& f,const Route& route,const Tree& t,S12Mode m){
    require(route.unsupported.empty() && route.family=="R1" && route.key_mode=="Std" &&
            route.operation=="product" && route.output_mode=="anchor_only" &&
            route.scale_mode=="lambda1" && f.H==2 && t.H==2 && t.axes==Axes{} &&
            f.threads==1, "single-thread R1 Std single hop required");
    require(m!=S12Mode::BSGS || f.q==8,"BSGS 4x2 requires d2=8");
    auto p=route_plan(f,route,t);
    if(s12_fused(m)){
        const size_t n=m==S12Mode::BSGS?4:f.q-1;
        for(size_t i=1;i<=n;++i)p.autos.insert(element(f,S(i*f.q*f.q)));
    }
    return p;
}

// A single elapsed interval is charged to the KS meter and one subcategory.
// No FmmSpan is active inside these sections. Raw b gathers have their own
// disjoint FmmSpan, including the modular add. The MAC includes digit gather.
struct S12Times { double mu=0,mac=0,md=0,setup=0; };
inline thread_local S12Times s12_times;
struct S12Span {
    double& sub;
    Clock::time_point start=Clock::now();
    explicit S12Span(double& dst):sub(dst){}
    ~S12Span(){const double dt=elapsed(start); sub+=dt; meters.ks+=dt;}
};

// A second observer supplements Audit::validate() without altering ks().
// Declare the complete expected trace in advance. Every event, key type,
// Galois element, active level, transform and multiplicity must match in order.
// Independent closed forms and hardware counter deltas are checked at exit.
struct S12Audit {
    enum Tag { MU,IP,PMD,OLD,RS,NT,IT,RAW,EXT,PERM,GR,RR,PR,GEMM,ADD,OTHER,JOINT_MD,END };
    struct Event {const char* name; U g; size_t ell; Tag tag;};
    vector<Event> trace;
    array<U,END> seen{};
    size_t cursor=0;
    Counters start{};
    const U D,q,L,N;
    const S12Mode mode;
    const bool fallback;
    S12Audit(const Context& c,const Config& f,const KeyPlan& plan,S12Mode m,bool row_right=false)
        :D(f.D),q(f.q),L(f.L),N(f.N),mode(m),fallback(row_right && m!=S12Mode::Base){
        require(L==c.L && N==c.n && f.threads==1 && f.H==2 && (m!=S12Mode::BSGS || q==8),
                "audit context, schedule or width");
        set<U> keys;
        auto push=[&](const char* name,Tag tag=OTHER,U g=0){trace.push_back({name,g,L,tag});};
        auto transforms=[&](U groups,U width){
            while(groups--){
                trace.push_back({"iNTT",0,0,IT});
                for(U i=0;i<width;++i)trace.push_back({"NTT",0,0,NT});
            }
        };
        auto key=[&](U g){
            if(g==1)push("RelinKeyRequest",RR,1);
            else {keys.insert(g); push("GaloisKeyRequest",GR,g);}
        };
        auto ks=[&](U g){
            key(g); push("KS.begin"); transforms(L+2,L); push("KS.end",OLD);
        };
        auto untwist=[&](U g){push("Untwist",OTHER,g); if(g!=1)ks(g);};
        auto raw_ct=[&](U g){push("RawPolynomial",RAW,g); push("RawPolynomial",RAW,g);};
        auto mu=[&](){transforms(L,L); push("ModUp",MU);};
        auto md=[&](){transforms(1,L); push("ModDownPoly",PMD);};
        auto mac=[&](U g){mu(); key(g); push("EvkMac",IP,g);};
        const S outer=S(N/2/D),stride=S(q*q);
        if(m==S12Mode::Base || fallback)for(U k=1;k<D;++k){
            U inv=sigma(c,-S(k)*outer);
            raw_ct(inv); untwist(inv);
            if(m==S12Mode::Base)raw_ct(sigma(c,S(k)*outer));
        }
        for(U i=0;i<L*(N/D);++i)trace.push_back({"PPMM_ORBIT",0,0,GEMM});
        for(U t=0;t<D;++t){
            U g=sigma(c,S(t)*outer);
            if(!s12_fused(m)){
                untwist(g); untwist(g); push("Relinearize",OTHER,1); ks(1);
                for(U r=1;r<q;r*=2){
                    U h=sigma(c,S(r)*stride); raw_ct(h); untwist(h);
                }
            } else {
                if(t){mac(g); mac(g); push("AddExtended",ADD); md();}
                mac(1); md();
                mu();
                for(U r=1;r<=(m==S12Mode::BSGS?4:q-1);++r){
                    if(m==S12Mode::BSGS && r==4){md(); mu();}
                    U h=sigma(c,S(r)*stride);
                    push("RawPolynomial",RAW,h); push("RawExtended",EXT,h);
                    key(h); push("EvkMacPerm",PERM,h);
                }
                if(m==S12Mode::Fused){
                    push("Rescale.begin");
                    for(U part=0;part<2;++part){
                        transforms(1,0); transforms(1,L-1);
                        push("ModDownPoly.fused",JOINT_MD,part);
                    }
                    push("Rescale.end",RS);
                    continue;
                }
                md(); md();
            }
            push("Rescale.begin"); transforms(2,L-1); push("Rescale.end",RS);
        }
        require(plan.autos==keys && plan.products==set<U>{1},"resident G/P/R plan mismatch");
    }
    void reset(){seen.fill(0); cursor=0; start=tl_hw; s12_times={};}
    void hook(const char* e,U g,size_t l){
        if(cursor>=trace.size())throw runtime_error(string("excess event ")+e);
        const auto& x=trace[cursor];
        if(g!=x.g || l!=x.ell || strcmp(e,x.name)!=0)
            throw runtime_error("S12 audit #"+str(cursor)+" expected "+x.name+"("+str(x.g)+","+str(x.ell)+
                                ") got "+e+"("+str(g)+","+str(l)+")");
        ++seen[x.tag]; ++cursor;
    }
    J validate(const Audit& original)const{
        require(cursor==trace.size() && original.next==1,"missing audit events");
        auto v=original.sum(0);
        const bool fused=s12_fused(mode),bsgs=mode==S12Mode::BSGS,base=mode==S12Mode::Base;
        const U pre=(base||fallback)?D-1:0,inner=D*(fused?(bsgs?4:q-1):log2_exact(q));
        const U old=seen[OLD],mu=seen[MU]+old,ip=seen[IP]+seen[PERM]+old,md=seen[PMD]+2*old+seen[JOINT_MD];
        const U joint=mode==S12Mode::Fused?2*D:0;
        require(seen[JOINT_MD]==joint && md>=joint,"terminal pMD count");
        const U tail_nt=2*D*(L-1),tail_it=2*D+joint;
        const U saved=joint*L;
        const U nt=mu*L*L+(md-joint)*L,it=mu*L+md-joint,raw_ct=(base?2*pre:pre)+(fused?0:inner);
        require(old==(fused?pre:pre+3*D-2+inner) && ip==pre+3*D-2+inner &&
                mu==(fused?pre+(bsgs?5:4)*D-2:old) && md==(fused?2*pre+(bsgs?5:4)*D-1:2*old) &&
                seen[ADD]==(fused?D-1:0) && seen[PERM]==(fused?inner:0) &&
                seen[EXT]==seen[PERM] && seen[RAW]==2*raw_ct+seen[PERM],"KS/rotation ledger");
        require(seen[RR]==D && seen[PR]==0 && seen[GR]==ip-D && seen[RS]==D &&
                seen[IT]==it+tail_it && seen[NT]==nt+tail_nt && seen[GEMM]==L*(N/D),
                "key and transform ledger");
        require(v[Audit::KS]==old && v[Audit::RS]==D && v[Audit::IT]==seen[IT] &&
                v[Audit::NT]==seen[NT] && v[Audit::GEMM]==seen[GEMM] &&
                tl_hw.ks_count-start.ks_count==old && tl_hw.rescale_count-start.rescale_count==D &&
                tl_hw.ntt_calls-start.ntt_calls==seen[NT] && tl_hw.intt_calls-start.intt_calls==seen[IT] &&
                tl_hw.flint_gemm_calls-start.flint_gemm_calls==seen[GEMM],"legacy audit / counter mismatch");
        J j=J::obj(); j["MU"]=num(mu); j["EvkMAC"]=num(ip); j["pMD"]=num(md);
        j["KS_calls"]=num(old); j["KS_equiv"]=num(ip); j["RS"]=num(D);
        j["KS_NTT"]=num(nt); j["KS_iNTT"]=num(it); j["NTT"]=num(seen[NT]); j["iNTT"]=num(seen[IT]);
        j["Raw"]=num(seen[RAW]); j["RawExt"]=num(seen[EXT]); j["Raw_ct"]=num(raw_ct);
        j["Perm"]=num(seen[PERM]); j["G_requests"]=num(seen[GR]); j["R_requests"]=num(seen[RR]);
        j["P_requests"]=num(seen[PR]); j["events"]=num(cursor); j["pass"]=J::boolean(true);
        j["MU_s"]=fused?real(s12_times.mu):J(); j["EvkMAC_s"]=fused?real(s12_times.mac):J();
        j["pMD_s"]=fused?real(s12_times.md):J(); j["KS_setup_s"]=fused?real(s12_times.setup):J();
        j["pMD_fused"]=num(joint); j["pMD_separate"]=num(md-joint);
        j["Tail_NTT"]=num(tail_nt); j["Tail_iNTT"]=num(tail_it); j["NTT_saved"]=num(saved);
        j["FusedTail_s"]=real(joint?meters.rescale:0);
        j["KS_plus_Rescale_s"]=real(meters.ks+meters.rescale);
        return j;
    }
};

struct S12Perm {
    U g;
    vector<uint32_t> src;
    S12Perm(const Context& c,U h):g(h),src(c.n){
        require((g&1) && g<2*c.n && c.n<=UINT32_MAX,"NTT automorphism index");
        const auto& br=c.nt[0].br;
        for(size_t j=0;j<c.n;++j)src[j]=uint32_t(br[(((2*br[j]+1)*g)%(2*c.n)-1)/2]);
    }
};

// Physical slot ell of a compact extended vector is ALWAYS prime P at c.L.
// Slot ell of a resident key is used only when ell==c.L.
inline void add_into_ext(const Context& c,Poly& dst,const Poly& src,size_t ell){
    require(ell<=c.L && dst.v.size()==ell+1 && src.v.size()==ell+1,"extended add level");
    for(size_t l=0;l<=ell;++l){
        const auto& m=c.nt[l==ell?c.L:l].m;
        for(size_t j=0;j<c.n;++j)dst.v[l][j]=m.add(dst.v[l][j],src.v[l][j]);
    }
    precision_event("AddExtended",0,ell);
}
inline void s12_add_raw(const Context& c,Poly& dst,const Poly& src,const S12Perm& p,size_t ell,bool ext){
    FmmSpan span(meters.raw);
    require(&dst!=&src && ell<=c.L && dst.v.size()==ell+size_t(ext) && src.v.size()==dst.v.size()
            && p.src.size()==c.n,"raw add level or alias");
    for(size_t l=0;l<dst.v.size();++l){
        const auto& m=c.nt[l==ell?c.L:l].m;
        auto* __restrict d=dst.v[l].data();
        const auto* __restrict a=src.v[l].data();
        for(size_t j=0;j<c.n;++j)d[j]=m.add(d[j],a[p.src[j]]);
    }
    precision_event(ext?"RawExtended":"RawPolynomial",p.g,ell);
}

// Reuse one digit table, one coefficient buffer and four extended polynomials.
// The temporary pair in Phase I becomes the final accumulator in Phase II.

// X = P*base + ext. First center X mod P, then center (X-rP)/P mod p.
// All lifts below are coefficient-domain, standard residues. No 120-bit
// signed correction is formed. mul(standard,Montgomery) stays standard.
inline void s12_tail_poly(const Context& c,Poly& base,Poly& ext,Vec& lift,U component){
    const size_t ell=base.v.size();
    require(ell>=2 && ell<=c.L && ext.v.size()==ell+1 && lift.size()==c.n &&
            &base!=&ext && component<=1,"joint tail shapes");
    const auto old=tl_hw;
    const size_t last=ell-1;
    const auto& pm=c.nt[last].m;
    const U P=c.nt[c.L].m.q,p=pm.q;
    Vec& aux=ext.v[ell];
    Vec& tail=base.v[last];
    c.nt[c.L].inverse(aux); // rP represented modulo P
    const U Pp=pm.in(P%p);
    for(size_t j=0;j<c.n;++j)
        tail[j]=pm.add(lazy_keys?tail[j]:pm.mul(tail[j],Pp),ext.v[last][j]);
    c.nt[last].inverse(tail); // X mod p
    (lazy_keys?lift2:lift_centered_mod)(aux.data(),P,pm,lift.data(),c.n);
    const U invP=c.inv_p_mont[last];
    for(size_t j=0;j<c.n;++j)
        tail[j]=lazy_keys?pm.sub(tail[j],pm.mul(lift[j],invP)):pm.mul(pm.sub(tail[j],lift[j]),invP); // rp mod p
    for(size_t i=0;i<last;++i){
        const auto& nt=c.nt[i];
        const auto& m=nt.m;
        require(m.q>p,"descending Q chain");
        const U Pq=m.in(P%m.q),delta=m.q-p;
        const U invPp=lazy_keys?c.inv_q_mont[last][i]:m.mul(c.inv_p_mont[i],c.inv_q_mont[last][i]);
        (lazy_keys?lift2:lift_centered_mod)(aux.data(),P,m,lift.data(),c.n);
        for(size_t j=0;j<c.n;++j){
            const U y=tail[j];
            const U rp=y<=p/2?y:y+delta;
            lift[j]=lazy_keys?m.add(m.mul(lift[j],c.inv_p_mont[i]),rp):m.add(lift[j],m.mul(rp,Pq));
        }
        nt.forward(lift); // one NTT of rP+P*rp
        U* __restrict b=base.v[i].data();
        const U* __restrict e=ext.v[i].data();
        for(size_t j=0;j<c.n;++j){
            const U x=m.add(lazy_keys?b[j]:m.mul(b[j],Pq),e[j]);
            b[j]=m.mul(m.sub(x,lift[j]),invPp);
        }
    }
    base.v.resize(last);
    precision_event("ModDownPoly.fused",component,ell);
    require(tl_hw.intt_calls-old.intt_calls==2 && tl_hw.ntt_calls-old.ntt_calls==last,
            "joint polynomial transform contract");
}

// Only one timed interval. The entire joint tail goes to the rescale meter.
inline Ct s12_tail(const Context& c,Ct x,Poly& ext_b,Poly& ext_a,Vec& lift){
    unified::ExtraTimer elapsed_tail(unified::extra.tail);
    FmmSpan span(meters.rescale);
    const auto before=meters;
    const size_t ell=x.b.v.size();
    require(x.a.v.size()==ell && &ext_b!=&ext_a,"joint ciphertext shape");
    precision_event("Rescale.begin",0,ell);
    const auto old=tl_hw;
    s12_tail_poly(c,x.b,ext_b,lift,0);
    s12_tail_poly(c,x.a,ext_a,lift,1);
    x.scale/=static_cast<Real>(c.nt[ell-1].m.q);
    ++tl_hw.rescale_count;
    precision_event("Rescale.end",0,ell);
    require(tl_hw.intt_calls-old.intt_calls==4 && tl_hw.ntt_calls-old.ntt_calls==2*(ell-1) &&
            tl_hw.rescale_count-old.rescale_count==1,"joint ciphertext transform contract");
    require(meters.ks==before.ks && meters.gemm==before.gemm && meters.raw==before.raw &&
            meters.rescale==before.rescale,"nested joint tail timer");
    return x;
}

inline thread_local bool reduce_three=false;
inline thread_local U grouped_calls=0;
struct S12Workspace {
    const Evaluator& ev;
    const Context& c;
    size_t ell;
    vector<Poly> digits,digits2;
    Vec coeff;
    Poly B,A,Btmp,Atmp;
    S12Workspace(const Evaluator& e,size_t l):ev(e),c(e.c),ell(l),
        digits(l,Poly(l+1,c.n)),digits2(l,Poly(l+1,c.n)),coeff(c.n),B(l+1,c.n),A(l+1,c.n),Btmp(l+1,c.n),Atmp(l+1,c.n){
        require(l>=2 && l<=c.L,"invalid workspace level");
    }
    static void clear(Poly& x){for(auto& v:x.v)fill(v.begin(),v.end(),U(0));}
    void modup(const Poly& a){
        S12Span span(s12_times.mu);
        require(a.v.size()==ell,"ModUp level");
        const auto old=tl_hw;
        for(size_t d=0;d<ell;++d){
            coeff=a.v[d]; c.nt[d].inverse(coeff); // coefficients, standard residues
            for(size_t l=0;l<=ell;++l){
                auto& v=digits[d].v[l];
                if(l==d){v=a.v[d]; continue;}
                const auto& nt=c.nt[l==ell?c.L:l];
                if(lazy_keys){
                    lift2(coeff.data(),c.nt[d].m.q,nt.m,v.data(),c.n);
                    nt.raw_forward(v); ++raw_digit_calls; continue;
                }
                lift_centered_mod(coeff.data(),c.nt[d].m.q,nt.m,v.data(),c.n);
                nt.forward(v); // bit-reversed NTT, Montgomery residues
            }
        }
        precision_event("ModUp",0,ell);
        require(tl_hw.intt_calls-old.intt_calls==ell && tl_hw.ntt_calls-old.ntt_calls==ell*ell,
                "ModUp transform contract");
    }
    Poly pmd(const Poly& x)const{
        S12Span span(s12_times.md);
        require(x.v.size()==ell+1,"pMD input level");
        const auto old=tl_hw;
        Poly out=ev.moddown(x,ell);
        precision_event("ModDownPoly",0,ell);
        require(tl_hw.intt_calls-old.intt_calls==1 && tl_hw.ntt_calls-old.ntt_calls==ell,
                "pMD transform contract");
        return out;
    }
    void mac(Poly& b,Poly& a,const Key& key,U g,const S12Perm* perm=nullptr,bool product=false)const{
        S12Span span(s12_times.mac);
        const auto& resident=(g==1||product)?ev.keys.products:ev.keys.autos;
        const auto it=resident.find(g);
        require(it!=resident.end() && &it->second==&key,"audit: KS key not in resident key maps");
        require(&a!=&b && b.v.size()==ell+1 && a.v.size()==ell+1 && key.digits.size()>=ell &&
                (!perm || (perm->g==g && g!=1 && perm->src.size()==c.n)),"EvkMAC shape/rotation");
        precision_event(g==1?"RelinKeyRequest":product?"ProductKeyRequest":"GaloisKeyRequest",g,ell);
        if(reduce_three){
            for(size_t d=0;d<ell;++d){
                const auto& k=key.digits[d];
                require(k.b.v.size()==c.L+1 && k.a.v.size()==c.L+1,"resident key limbs");
            }
            for(size_t l=0;l<=ell;++l) {
                const auto kl=l==ell?c.L:l;
                const auto& m=c.nt[kl].m;
                require(m.q < (U(1)<<60),"unsafe wide sum");
                U* __restrict db=b.v[l].data();U* __restrict da=a.v[l].data();
                for(size_t j=0;j<c.n;++j){
                    const auto k=perm?perm->src[j]:j;
                    // Each group has <=4 digits. Source limbs remain canonical;
                    // raw-forward non-source limbs are below 4q. Thus 4*r*q
                    // is below 2^64 and each Montgomery REDC is valid.
                    for(size_t first=0;first<ell;first+=4){
                        Wide sb=0,sa=0;
                        for(size_t d=first;d<std::min(first+4,ell);++d){
                            const Wide x=digits[d].v[l][k];
                            sb+=x*key.digits[d].b.v[kl][j];
                            sa+=x*key.digits[d].a.v[kl][j];
                        }
                        db[j]=m.add(db[j],m.reduce(sb));
                        da[j]=m.add(da[j],m.reduce(sa));
                    }
                }
            }
            ++grouped_calls;
        }else for(size_t d=0;d<ell;++d){
            const auto& k=key.digits[d];
            require(k.b.v.size()==c.L+1 && k.a.v.size()==c.L+1,"resident key limbs");
            for(size_t l=0;l<=ell;++l){
                const size_t kl=l==ell?c.L:l;
                const auto& m=c.nt[kl].m;
                const U* __restrict v=digits[d].v[l].data();
                const U* __restrict kb=k.b.v[kl].data();
                const U* __restrict ka=k.a.v[kl].data();
                U* __restrict ab=b.v[l].data();
                U* __restrict aa=a.v[l].data();
                // Keep all operands canonical. Never sum unreduced wide products.
                for(size_t j=0;j<c.n;++j){
                    const U x=v[perm?perm->src[j]:j];
                    ab[j]=m.add(ab[j],m.mul(x,kb[j]));
                    aa[j]=m.add(aa[j],m.mul(x,ka[j]));
                }
            }
        }
        precision_event(perm?"EvkMacPerm":"EvkMac",g,ell);
    }
    void modup_second(const Poly& x){
        digits.swap(digits2);
        try { modup(x); } catch(...) { digits.swap(digits2); throw; }
        digits.swap(digits2);
    }
    // Two logical MACs, one traversal of the same resident key bytes.
    void mac_pair(Poly& b,Poly& a,Poly& b2,Poly& a2,const Key& key,U g)const{
        S12Span span(s12_times.mac);
        require(g!=1&&ev.keys.autos.count(g)&&&ev.keys.autos.at(g)==&key&&
                key.digits.size()>=ell,"shared key resident/level contract");
        require(&b!=&a&&&b!=&b2&&&b!=&a2&&&a!=&b2&&&a!=&a2&&&b2!=&a2,
                "shared MAC outputs must be distinct");
        for(size_t l=0;l<=ell;++l){
            const size_t kl=l==ell?c.L:l;
            const auto& m=c.nt[kl].m;
            require(m.q<(U(1)<<60),"shared MAC REDC bound");
            for(size_t j=0;j<c.n;++j) for(size_t first=0;first<ell;first+=4){
                Wide sb=0,sa=0,sb2=0,sa2=0;
                for(size_t d=first;d<std::min(first+4,ell);++d){
                    const U kb=key.digits[d].b.v[kl][j],ka=key.digits[d].a.v[kl][j];
                    const Wide x=digits[d].v[l][j],y=digits2[d].v[l][j];
                    sb+=x*kb;sa+=x*ka;sb2+=y*kb;sa2+=y*ka;
                }
                b.v[l][j]=m.add(b.v[l][j],m.reduce(sb));a.v[l][j]=m.add(a.v[l][j],m.reduce(sa));
                b2.v[l][j]=m.add(b2.v[l][j],m.reduce(sb2));a2.v[l][j]=m.add(a2.v[l][j],m.reduce(sa2));
            }
        }
        precision_event("GaloisKeyRequest",g,ell);
        precision_event("EvkMac",g,ell);precision_event("EvkMac",g,ell);
        precision_event("SharedKeyStream",g,ell);
    }
    Ct post(array<Poly,4>& w,U g,const vector<S12Perm>& perm,bool bsgs,Real scale,bool joint=false,bool prod=false){
        {S12Span span(s12_times.setup); clear(B); clear(A);}
        Poly a=std::move(w[2]);
        if(g==1){
            modup(w[3]); mac(B,A,ev.keys.products.at(1),1);
            add_into(c,a,w[1]);
        } else {
            const auto& k=ev.keys.autos.at(g);
            modup(w[1]); mac(B,A,k,g);
            {S12Span span(s12_times.setup); clear(Btmp); clear(Atmp);}
            if(prod){
                modup(w[3]);mac(B,A,ev.keys.products.at(g),g,nullptr,true);
            } else {
            modup(w[3]); mac(Btmp,Atmp,k,g);
            // Btmp multiplies s, Atmp multiplies s^2. Only Atmp must be
            // rounded here. After relinearization B stays at P*Q_ell.
            {S12Span span(s12_times.setup); add_into_ext(c,A,Btmp,ell);}
            modup(pmd(Atmp)); mac(B,A,ev.keys.products.at(1),1);
            }
        }
        add_into(c,a,pmd(A));
        Poly b=w[0];
        {S12Span span(s12_times.setup); Btmp=B; clear(Atmp);}
        modup(a);
        for(size_t i=0;i<perm.size();++i){
            if(bsgs && i==3){
                // Freeze the width-four subtotal before applying the giant step.
                add_into(c,a,pmd(Atmp));
                w[0]=b;
                {S12Span span(s12_times.setup); B=Btmp; clear(Atmp);}
                modup(a);
            }
            const auto& h=perm[i];
            s12_add_raw(c,b,w[0],h,ell,false);
            s12_add_raw(c,Btmp,B,h,ell,true);
            mac(Btmp,Atmp,ev.keys.autos.at(h.g),h.g,&h);
        }
        if(joint){
            require(!bsgs,"joint tail requires Flat");
            return s12_tail(c,Ct{std::move(b),std::move(a),scale},Btmp,Atmp,coeff);
        }
        add_into(c,b,pmd(Btmp)); add_into(c,a,pmd(Atmp));
        return Ct{std::move(b),std::move(a),scale};
    }
};

// Same four-block kernel and Row scatter as Server::dense_four. Right
// diagonals are read at the output column (orbit[k]) in standard residues.
inline vector<array<Poly,4>> s12_four(Server& s,const Pack& a,const Pack& b,const string& name){
    const auto wall=Clock::now();
    const auto& c=s.c;
    const size_t D=s.f.D,ell=a[0].b.v.size();
    vector<Server::R1WorkerTiming> timing(1);
    vector<array<Poly,4>> w(D);
    for(auto& p:w)for(auto& x:p)x=Poly(ell,c.n);
    const auto orbits=s.top_orbits();
    auto& sample=timing[0];
    for(size_t l=0;l<ell;++l){
        auto setup=Clock::now();
        const auto& m=c.nt[l].m;
        FlintScratch gemm(s.flint,2*D,D,2*D,m.q);
        sample.pack+=elapsed(setup);
        for(const auto& orbit:orbits){
            auto pack_begin=Clock::now();
            for(size_t i=0;i<D;++i)for(size_t j=0;j<D;++j)for(size_t p=0;p<2;++p)
                gemm.a.at(p*D+i,j)=part(a[mont_tile?((j+D-i)&(D-1)):(j+D-i)%D],p).v[l][orbit[i]];
            for(size_t j=0;j<D;++j)for(size_t k=0;k<D;++k)for(size_t eta=0;eta<2;++eta)
                {const auto x=part(b[mont_tile?((k+D-j)&(D-1)):(k+D-j)%D],eta).v[l][orbit[k]];gemm.b.at(j,eta*D+k)=mont_tile?x:m.out(x);}
            sample.pack+=elapsed(pack_begin);
            const auto gemm_begin=Clock::now();
            gemm.run();
            sample.flint+=elapsed(gemm_begin);
            pack_begin=Clock::now();
            for(size_t p=0;p<2;++p)for(size_t eta=0;eta<2;++eta)
                for(size_t i=0;i<D;++i)for(size_t k=0;k<D;++k)
                    w[mont_tile?((k+D-i)&(D-1)):(k+D-i)%D][2*p+eta].v[l][orbit[i]]=gemm.c.at(p*D+i,eta*D+k);
            sample.pack+=elapsed(pack_begin);
        }
    }
    s.attribute_r1(timing,elapsed(wall),name+".PPMM",true);
    return w;
}

inline Value s12_evaluate(Server& s,const Tree& t,const EncryptedInputs& in,S12Mode m){
    const auto begin=Clock::now();
    const auto& f=s.f;
    const auto& c=s.c;
    const auto& ev=s.ev;
    require(s.audit.enabled && precision_hook && (leaf_width==16 || (m==S12Mode::Flat && leaf_width==f.D)) && c.L==f.L && c.n==f.N,
            "audit, context or FMM width");
    const auto plan=s12_plan(f,s.route,t,m);
    const auto& left=in.leaves.at(t.l->name);
    const auto& right=in.leaves.at(t.r->name);
    require(left.axes==t.axes.left() && right.axes==t.axes.right() && left.role==Role::Left &&
            right.role==Role::Right && left.state=="expanded" &&
            (right.state=="expanded" || (right.state=="expanded_col" && m!=S12Mode::Base)),
            "R1 expanded axes/anchors");
    for(const auto* x:{&left,&right}){
        require(x->route=="R1" && x->ct.size()==f.D && x->payload_factor==1,"R1 input pack");
        for(const auto& ct:x->ct)
            require(ct.b.v.size()==f.L && ct.a.v.size()==f.L && ct.scale==f.delta(),"input level/scale");
    }
    if(m==S12Mode::Fused)
        require(right.state=="expanded_col" && !s.capture_pre_rescale,"joint Std Flat, no pre-rescale capture");
    if(m==S12Mode::Base)return evaluate(s,t,in);
    const string name=t.name+".product";
    Operation op(s.audit,name);
    const S outer=S(c.n/2/f.D),stride=S(f.q*f.q);
    Pack converted;
    const bool fallback=right.state=="expanded";
    if(fallback){
        // A Row right input must ALREADY have the Right inner axes.
        // This conversion changes only the outer block anchor.
        converted=right.ct;
        for(size_t k=1;k<f.D;++k)
            converted[k]=auto_ct(ev,right.ct[k],-S(k)*outer);
    }
    auto w=s12_four(s,left.ct,fallback?converted:right.ct,name);
    const Real scale=left.ct[0].scale*right.ct[0].scale;
    Value out; out.route="R1"; out.axes=t.axes; out.state="anchor"; out.ct.resize(f.D);
    s.prepare_capture(out,f.D);
    unique_ptr<S12Workspace> ws;
    vector<S12Perm> perm;
    if(s12_fused(m)){
        ws=make_unique<S12Workspace>(ev,c.L);
        for(size_t i=1;i<=(m==S12Mode::BSGS?4:f.q-1);++i)
            perm.emplace_back(c,sigma(c,S(i)*stride));
    }
    for(size_t i=0;i<f.D;++i){
        U g=sigma(c,S(i)*outer);
        Ct x;
        if(m==S12Mode::Fused){
            out.ct[i]=ws->post(w[i],g,perm,false,scale,true);
            continue;
        }
        if(ws)x=ws->post(w[i],g,perm,m==S12Mode::BSGS,scale);
        else {
            // S1b-only ablation retains the original Std untwists and doubling.
            Ct beta=ev.untwist({std::move(w[i][0]),std::move(w[i][1]),scale},g);
            Ct alpha=ev.untwist({std::move(w[i][2]),std::move(w[i][3]),scale},g);
            x=ev.relin(beta,alpha);
            for(size_t j=1;j<f.q;j*=2)add_into(c,x,auto_ct(ev,x,S(j)*stride));
        }
        if(s.capture_pre_rescale)s.last_pre_rescale.ct[i]=x;
        out.ct[i]=rescale(c,x);
    }
    const U pre=fallback?f.D-1:0;
    op.finish(pre+(ws?0:f.D*(3+log2_exact(f.q))-2),f.D);
    op.keys(plan.autos,true);
    s.product_scales(left,right,out,name);
    s.base_product_s=elapsed(begin);
    return out;
}

// Client-side, TEST_ONLY. Call in a separate untimed process. Tests the
// arithmetic and key contracts at a truncated level. No Config guard changes.

// Small-ring oracle at full and truncated levels. Compare every Montgomery
// residue and scale with the unmodified two-step backend and, for crafted
// inputs, an independently prescribed signed quotient.
inline void s12_tail_tests(const Context& c){
    require(!precision_hook,"tail oracle must run outside benchmark");
    Keys none;
    Evaluator ev{c,none};
    Rng rng{seed+17};
    const U P=c.nt[c.L].m.q;
    for(size_t ell=2;ell<=c.L;++ell){
        const U p=c.nt[ell-1].m.q;
        for(bool crafted:{true,false}){
            Ct base{random_poly(c,rng,ell),random_poly(c,rng,ell),std::ldexp(1.0L,80)};
            auto extended=[&](){
                Poly ext=random_poly(c,rng,c.L+1);
                if(ell<c.L)ext.v[ell]=std::move(ext.v[c.L]);
                ext.v.resize(ell+1);
                return ext;
            };
            Poly eb=extended(),ea=extended();
            Ct expected{Poly(ell-1,c.n),Poly(ell-1,c.n),base.scale/static_cast<Real>(p)};
            if(crafted){
                const S HP=S(P/2),hp=S(p/2);
                const S aP[]={-HP,-HP+1,-1,0,1,HP-1,HP};
                const S ap[]={-hp,-hp+1,-1,0,1,hp-1,hp};
                // ext = rP + P*(rp + p*target - base). Build its residues
                // directly so even maximal negative corrections cannot overflow.
                auto synth=[&](Poly& b,Poly& ext,Poly& target,size_t offset){
                    for(size_t l=0;l<=ell;++l){
                        const auto& nt=c.nt[l==ell?c.L:l];
                        const U m=nt.m.q;
                        for(size_t j=0;j<c.n;++j){
                            const size_t k=j+offset;
                            const S z=S((k/49)%11)-5, v=S(k%17)-8;
                            if(l<ell)b.v[l][j]=signed_mod(v,m);
                            if(l+1<ell)target.v[l][j]=signed_mod(z,m);
                            const U t=(signed_mod(ap[k/7%7]-v,m)+mulmod(p%m,signed_mod(z,m),m))%m;
                            ext.v[l][j]=(signed_mod(aP[k%7],m)+mulmod(P%m,t,m))%m;
                        }
                        if(l<ell)nt.forward(b.v[l]);
                        if(l+1<ell)nt.forward(target.v[l]);
                        nt.forward(ext.v[l]);
                    }
                };
                synth(base.b,eb,expected.b,0); synth(base.a,ea,expected.a,31);
            }
            Ct ref=base;
            add_into(c,ref.b,ev.moddown(eb,ell));
            add_into(c,ref.a,ev.moddown(ea,ell));
            ref=rescale(c,ref);
            Vec work(c.n);
            Audit a(c,KeyPlan{},1); Operation op(a,"test-only-joint-tail");
            a.enabled=true;
            using Entry=tuple<string,U,size_t>;
            vector<Entry> events{{"Rescale.begin",0,ell}};
            for(U part=0;part<2;++part){
                events.emplace_back("iNTT",0,0); events.emplace_back("iNTT",0,0);
                for(size_t i=1;i<ell;++i)events.emplace_back("NTT",0,0);
                events.emplace_back("ModDownPoly.fused",part,ell);
            }
            events.emplace_back("Rescale.end",0,ell);
            size_t pos=0;
            precision_hook=[&](const char* name,U id,size_t level){
                require(pos<events.size() && events[pos]==Entry(name,id,level),"tail oracle event order");
                ++pos; a.hook(name,id,level);
            };
            struct Reset {~Reset(){precision_hook={};}} reset;
            const auto got=s12_tail(c,std::move(base),eb,ea,work);
            a.enabled=false;
            op.finish(0,1); op.keys({}); a.validate();
            require(pos==events.size(),"tail oracle incomplete events");
            auto same=[&](const Ct& y){
                return got.b.v==y.b.v && got.a.v==y.a.v && got.scale==y.scale;
            };
            require(same(ref) && (!crafted || same(expected)),"joint pMD and Rescale bit mismatch");
        }
    }
}

inline bool s12_unit_tests(){
    require(!precision_hook,"unit checks outside any benchmark audit");
    const Context c(1024,{60,40,40,40},60);
    const size_t ell=2;
    const U g=sigma(c,128),h=sigma(c,1);
    const Secret sk=client_secret(c,seed);
    KeyPlan p; p.autos.insert(g); p.products.insert(1);
    vector<S12Perm> shifts;
    for(S r=1;r<=7;++r){shifts.emplace_back(c,sigma(c,r)); p.autos.insert(shifts.back().g);}
    const vector<S12Perm> giant(shifts.begin(),shifts.begin()+4);
    for(bool exact:{false,true}){
        const Keys keys=client_keys(c,sk,p,exact,seed+1);
        const Evaluator ev{c,keys};
        S12Workspace ws(ev,ell),rotated(ev,ell);
        Audit audit(c,p,1); Operation op(audit,"test-only-primitives");
        audit.enabled=true;
        precision_hook=[&](const char* e,U id,size_t l){audit.hook(e,id,l);};
        struct ResetHook {~ResetHook(){precision_hook={};}} reset_hook;
        Rng rng{seed+2};
        const Poly a=random_poly(c,rng,ell);
        ws.modup(a);
        for(const auto& shift:shifts){
            const Poly ar=raw(c,a,shift.g);
            rotated.modup(ar);
            for(size_t d=0;d<ell;++d)
                require(raw(c,ws.digits[d],shift.g).v==rotated.digits[d].v,"ModUp automorphism");
        }
        for(U k:{g,h}){
            const Key& key=keys.autos.at(k);
            const Ct orig=ev.ks(k==g?a:raw(c,a,h),key);
            ws.clear(ws.A); ws.clear(ws.B);
            ws.mac(ws.B,ws.A,key,k,k==g?nullptr:&shifts.front());
            require(ws.pmd(ws.B).v==orig.b.v && ws.pmd(ws.A).v==orig.a.v,"split KS residue mismatch");
            require(ws.pmd(raw(c,ws.B,h)).v==raw(c,orig.b,h).v,"pMD automorphism");
        }
        Key copy=keys.autos.at(h);
        bool rejected=false;
        try{ws.mac(ws.B,ws.A,copy,h);}
        catch(const runtime_error& e){rejected=string(e.what())=="audit: KS key not in resident key maps";}
        require(rejected,"nonresident key accepted");

        // Values near P force a carry at the true auxiliary modulus.
        Poly u(ell+1,c.n),v(ell+1,c.n);
        for(size_t l=0;l<=ell;++l){
            U q=c.nt[l<ell?l:c.L].m.q;
            for(size_t j=0;j<c.n;++j){u.v[l][j]=q-1-j; v.v[l][j]=q-2-j;}
        }
        Poly sum=u,persum=u;
        add_into_ext(c,sum,v,ell);
        s12_add_raw(c,persum,v,shifts.front(),ell,true);
        Poly vr=raw(c,v,h);
        for(size_t l=0;l<=ell;++l){
            U q=c.nt[l<ell?l:c.L].m.q;
            for(size_t j=0;j<c.n;++j)
                require(sum.v[l][j]==(u.v[l][j]+v.v[l][j])%q &&
                        persum.v[l][j]==(u.v[l][j]+vr.v[l][j])%q,"auxiliary prime add");
        }
        if(exact){
            // In the backend's exact test mode all evaluation keys are zero
            // at P. Check full pre-rescale phase in the ring, including t=0.
            Poly x=random_poly(c,rng,c.L),y=random_poly(c,rng,c.L);
            Ct left=drop(client_encrypt(c,sk,x,true,rng),ell);
            Ct right=drop(client_encrypt(c,sk,y,true,rng),ell);
            x.v.resize(ell); y.v.resize(ell);
            for(U id:{U(1),g}){
                Ct rhs=raw(c,right,id);
                array<Poly,4> w{multiply(c,left.b,rhs.b),multiply(c,left.b,rhs.a),
                                multiply(c,left.a,rhs.b),multiply(c,left.a,rhs.a)};
                Poly z=multiply(c,x,raw(c,y,id)),expected=z;
                for(S r=1;r<=7;++r)add_into(c,expected,raw(c,z,sigma(c,r)));
                Ct beta=ev.untwist({w[0],w[1],1},id);
                Ct alpha=ev.untwist({w[2],w[3],1},id);
                Ct base=ev.relin(beta,alpha);
                for(S r=1;r<8;r*=2)add_into(c,base,auto_ct(ev,base,r));
                require(client_decrypt(c,sk,base).v==expected.v,"exact doubling phase");
                for(bool bsgs:{false,true}){
                    auto test=w;
                    Ct result=ws.post(test,id,bsgs?giant:shifts,bsgs,1);
                    require(client_decrypt(c,sk,result).v==expected.v,"exact fused phase");
                }
            }
        }
        op.finish(exact?12:2,0);
        op.keys(exact?p.autos:set<U>{g,h},exact);
        audit.enabled=false; audit.validate();
    }
    s12_tail_tests(c);
    return true;
}
