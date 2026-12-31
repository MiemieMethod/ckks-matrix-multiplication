#pragma once
#include "../paper/code/impl/unified_decode.hpp"

namespace stage_control {
using namespace r2;
using pj::J;
using v5::num;
using v5::real;
using v5::integers;
constexpr size_t N=8192,D=64,M=16,K=2,Inner=2,H=8,L=3;
constexpr U key_seed=202612130002ULL,secret_seed=202612130001ULL;
using Quad=std::array<Poly,4>;
using Partial=std::array<std::array<Quad,M>,K>;

// Same test streams as the block driver from scripts/build_panel.py.
inline Keys evaluation_keys(const Context& c,const Secret& s,const KeyPlan& p) {
    unified::ExtraTimer duration(unified::extra.keygen);
    Keys keys;
    for(U g:p.autos) {
        Rng rng{mix(key_seed^(2*g))};
        keys.autos.emplace(g,client_key(c,s,raw(c,s.full,g),false,rng));
    }
    require(p.products==std::set<U>{1},"Std requires a single relinearization key");
    Rng rng{mix(key_seed^U(3))};
    keys.products.emplace(1,client_key(c,s,multiply(c,s.full,s.full),false,rng));
    reformat(c,keys);
    return keys;
}
inline void add_hash(v5::StreamHash& h,const Poly& p) {
    for(const Vec& v:p.v)h.add(v.data(),v.size()*sizeof(U));
}
inline std::string key_digest(const Keys& keys,size_t& bytes) {
    v5::StreamHash h;
    bytes=0;
    for(const auto* bank:{&keys.autos,&keys.products})for(const auto& [g,key]:*bank) {
        h.add(&g,sizeof(g));
        for(const auto& ct:key.digits)for(const Poly* z:{&ct.b,&ct.a}){
            add_hash(h,*z);
            for(const auto& v:z->v)bytes+=sizeof(U)*v.size();
        }
    }
    return h.digest();
}
inline std::string input_ct_digest(const Pack& a,const Pack& b) {
    v5::StreamHash h;
    for(const Pack* p:{&a,&b})for(const auto& x:*p) {
        add_hash(h,x.b);add_hash(h,x.a);
    }
    return h.digest();
}
inline std::string partial_digest(const Partial& w) {
    v5::StreamHash h;
    for(const auto& group:w)for(const auto& diag:group)for(const auto& p:diag)add_hash(h,p);
    return h.digest();
}
inline std::string output_digest(const Pack& out) {
    const std::string s=ciphertext_digest(out);
    v5::StreamHash h;h.add(s.data(),s.size());return h.digest();
}
// Both arms take identical group PPMMs and Half-Key scatter. Retain
// unmodified four-component results for an untimed cross-process digest.
inline void partial_products(Engine& e,const Pack& a,const Pack& b,Partial& w) {
    require(a.size()==M*K&&b.size()==M*K,"input cardinality");
    for(const Pack* p:{&a,&b})for(const Ct& ct:*p)
        require(ct.a.v.size()==L&&ct.b.v.size()==L&&ct.scale==delta,"input level/scale");
    for(auto& group:w)for(auto& diag:group)for(auto& z:diag)z=Poly(L,N);
    PhaseTimer ppmm(Phase::PPMM);
    const auto& orbits=e.orbits(M);
    for(size_t group=0;group<K;++group)for(size_t l=0;l<L;++l) {
        auto& mm=e.matrix(M,1,e.c.nt[l].m.q);
        for(const auto& orbit:orbits) {
            for(size_t i=0;i<M;++i)for(size_t j=0;j<M;++j)for(size_t p=0;p<2;++p){
                const size_t idx=group*M+(j+M-i)%M;
                mm.a.at(p*M+i,j)=part(a[idx],p).v[l][orbit[i]];
                mm.b.at(i,p*M+j)=part(b[idx],p).v[l][orbit[j]];
            }
            mm.run();
            for(size_t i=0;i<M;++i)for(size_t j=0;j<M;++j) {
                const size_t t=(j+M-i)%M;
                const bool col=t>M/2;
                for(size_t p=0;p<2;++p)for(size_t q=0;q<2;++q)
                    w[group][t][col?2*q+p:2*p+q].v[l][orbit[col?j:i]]=mm.c.at(p*M+i,q*M+j);
            }
        }
    }
}
// Stage 1 retains (w[0], w[2]=z) over Q, and (Hext,Fext) over PQ.
// Its internal D(F3) for a nonzero diagonal must be taken here. D(Fext)
// below must be taken only once after accumulating all groups.
inline void stage_one(Engine& e,Quad& w,U id,Poly& Hext,Poly& Fext) {
    auto& ws=e.workspace(L);
    ws.clear(Hext);ws.clear(Fext);
    if(id==1) {
        ws.modup(w[3]);ws.mac(Hext,Fext,e.ev.keys.products.at(1),1);
        add_into(e.c,w[2],w[1]);
    } else {
        ws.clear(ws.Btmp);ws.clear(ws.Atmp);
        ws.modup(w[1]);ws.modup_second(w[3]);
        ws.mac_pair(Hext,Fext,ws.Btmp,ws.Atmp,e.ev.keys.autos.at(id),id);
        add_into_ext(e.c,Fext,ws.Btmp,L);
        ws.modup(ws.pmd(ws.Atmp));
        ws.mac(Hext,Fext,e.ev.keys.products.at(1),1);
    }
}
// The sole Stage 2 is identical on both schedules. Embedding w0 in the
// K-format constant component adds P*w0 before the inner rotation sum.
inline Ct stage_two(Engine& e,const Poly& w0,Poly& z) {
    auto& ws=e.workspace(L);
    add_into(e.c,z,ws.pmd(ws.A));
    e.embed(ws.B,w0,L);
    ws.Btmp=e.trace(ws.B,Inner,1,L,true,true);
    ws.clear(ws.Atmp);ws.modup(z);
    const auto& rot=e.perm(1);
    ws.mac(ws.Btmp,ws.Atmp,e.ev.keys.autos.at(rot.g),rot.g,&rot);
    return s12_tail(e.c,Ct{Poly(L,N),std::move(z),delta*delta},ws.Btmp,ws.Atmp,ws.coeff);
}
struct StageAudit {
    PanelTimes spans;
    Ledger all;
    U stage1_mac=0,stage2_mac=0;
    double stage1_seconds=0,stage2_seconds=0;
    void check(const KeyPlan& plan,bool late)const {
        Ledger want;
        want.MU=want.MAC=late?108:62;
        want.MD=late?46:31;
        want.Fused=32;want.RS=16;
        want.NTT=late?1174:715;want.iNTT=late?434:281;
        want.FMM=50331648;
        assert_counts(all,want);assert_keys(all,plan);
        require(stage1_mac==(late?92:46)&&stage2_mac==16,"unexpected Stage 1 or Stage 2 MAC count");
        require(r2_fmm_counts.shared_nodes==0&&r2_fmm_counts.square_nodes==0&&
                r2_fmm_counts.leaves==3072&&meters.calls==3072,"PPMM must use 3072 classical leaves");
    }
};
inline Pack evaluate(Engine& e,const Geometry& g,const Pack& a,const Pack& b,bool late,
                     Partial& partials,StageAudit& audit) {
    require(!panel_times,"nested timing");
    panel_times=&audit.spans;
    Capture capture(audit.all);
    partial_products(e,a,b,partials);
    Pack out(M);
    auto& ws=e.workspace(L);
    // Identical temporary capacity, including a second extended pair.
    Poly Hnext(L+1,N),Fnext(L+1,N);
    {
        PhaseTimer post(Phase::KS);
        for(size_t t=0;t<M;++t) {
            auto begin=Clock::now();
            const U id=sigma(e.c,S((t>M/2?M-t:t)*g.S));
            // Both copies are charged on both routes. Keep originals
            // for a component fingerprint outside the measured spans.
            Quad first=partials[0][t],second=partials[1][t];
            const U before=audit.all.MAC;
            if(!late) {
                for(size_t j=0;j<4;++j)add_into(e.c,first[j],second[j]);
                stage_one(e,first,id,ws.B,ws.A);
            } else {
                stage_one(e,first,id,ws.B,ws.A);
                stage_one(e,second,id,Hnext,Fnext);
                add_into(e.c,first[0],second[0]);add_into(e.c,first[2],second[2]);
                add_into_ext(e.c,ws.B,Hnext,L);add_into_ext(e.c,ws.A,Fnext,L);
            }
            const U mid=audit.all.MAC;
            audit.stage1_mac+=mid-before;
            audit.stage1_seconds+=elapsed(begin);
            begin=Clock::now();
            out[t]=stage_two(e,first[0],first[2]);
            audit.stage2_seconds+=elapsed(begin);
            audit.stage2_mac+=audit.all.MAC-mid;
        }
    }
    panel_times=nullptr;
    return out;
}
} // namespace stage_control
