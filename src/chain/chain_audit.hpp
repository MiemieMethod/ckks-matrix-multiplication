#pragma once
#include "chain_kernel.hpp"

namespace g3chain {
using Leaves=std::array<Pack,4>;
using Factors=std::array<Dense,4>;
struct Tree {
    Leaves leaves;
    std::array<Pack,2> child;
    std::array<Edge,2> edges;
    Pack root;
};
inline Dense factor(U seed,size_t index) {
    Dense out(H,D,false);
    Rng r{mix(seed^mix(0x46414300+index))};
    for(auto& v:out.x){
        const S re=S(r.uniform(2897))-1448;
        const S im=S(r.uniform(2897))-1448;
        v=Complex(Real(re)/16384,Real(im)/16384);
    }
    return out;
}
inline Values decrypt(const Level& level,const ClientTables& tables,const Ct& x) {
    ClientTableScope tab(tables);
    return client_decode(level.c,client_decrypt(level.c,level.s,x),x.scale);
}
// Timed output decoding visits all requested matrix entries once.
inline void decode_root(const Level& low,const ClientTables& tables,const Geometry& g,
                        const Pack& out,size_t base,Dense& decoded) {
    for(size_t t=0;t<M;++t) {
        Values slots=decrypt(low,tables,out[t]);
        unified::ExtraTimer duration(unified::extra.recon);
        for(size_t I=0;I<M;++I)for(size_t b=0;b<g.B;++b)
            for(size_t i=0;i<D2;++i)for(size_t j=0;j<D2;++j){
                const size_t off=(i/g.k+g.K*(j/g.k))*g.k*g.k*g.k+i%g.k+(j%g.k)*g.k;
                decoded.at(base+b,D2*I+i,D2*((I+t)%M)+j)=slots[I*g.S+b*g.V0+off];
            }
    }
}
struct Diagnostic {
    std::map<std::string,ErrorStats> errors;
    void leaves(const Level& level,const ClientTables& tables,const Geometry& g,size_t base,
                const Factors& in,const Leaves& leaf) {
        for(size_t f=0;f<4;++f){
            auto& stats=errors[std::string(1,char('A'+f))];
            const Axes ax=f<2?root_axes.left():root_axes.right();
            for(size_t a=0;a<g.K;++a)for(size_t t=0;t<M;++t) {
                const Values obs=decrypt(level,tables,leaf[f][a*M+t]);
                const Values want=operand(in[f],g,base,ax,f%2,a,t);
                for(size_t x=0;x<Slots;++x)stats.add(obs[x],want[x]);
            }
        }
    }
    void product_node(const Level& level,const ClientTables& tables,const Geometry& g,size_t base,
                      const Dense& left,const Dense& right,const Dense& ref,Axes ax,bool col,
                      const Pack& out,const std::string& tag) {
        auto &anchors=errors[tag], &nonanchors=errors[tag+"_nonanchors"],&all=errors[tag+"_full"];
        for(size_t t=0;t<M;++t){
            const Values obs=decrypt(level,tables,out[t]);
            Values z(Slots);
            auto row=[&](const Position& p){return (col?(p.interval+M-t)%M:p.interval)*D2+p.row(g,ax);};
            auto column=[&](const Position& p){return (col?p.interval:(p.interval+t)%M)*D2+p.col(g,ax);};
            for(size_t x=0;x<Slots;++x) {
                const Position p(g,x,base);
                const size_t i=row(p),j=column(p);
                // Independent partial sum in increasing matrix-index order.
                for(size_t h=p.a[ax.zero];h<D;h+=g.k)
                    z[x]+=left.at(p.beta,i,h)*right.at(p.beta,h,j);
            }
            for(size_t x=0;x<Slots;++x) {
                const Position p(g,x,base);
                Complex expected=0;
                // Reduce the circular vector, including crossings at nonanchors.
                for(size_t r=0;r<g.k;++r)expected+=z[(x+r*stride(g.k,ax.zero))%Slots];
                all.add(obs[x],expected);
                if(p.a[ax.zero]==0) {
                    const Complex dense=ref.at(p.beta,row(p),column(p));
                    if(expected!=dense)throw std::runtime_error("anchor reference disagrees with dense product");
                    anchors.add(obs[x],dense);
                } else nonanchors.add(obs[x],expected);
            }
        }
    }
    void edge(const Level& high,const Level& low,const ClientTables& tables,const Geometry& g,
              size_t base,const Dense& ref,bool right,const Edge& e) {
        const std::string side=right?"right":"left";
        const std::array<std::string,4> labels={"pre","b0","b1","b2"};
        for(size_t a=0;a<g.K;++a){
            ClientTableScope tab(tables);
            const Values mask=client_decode(high.c,e.plain[a],MaskScale);
            auto& plain=errors[side+"_plain_mask"];
            for(size_t x=0;x<Slots;++x){
                const Position p(g,x,base);
                const size_t idx=right?p.row(g,root_axes):p.col(g,root_axes);
                plain.add(mask[x],idx==a*g.k?1:0);
            }
            for(size_t t=0;t<M;++t) {
                const size_t d=a*M+t;
                const Values target=operand(ref,g,base,root_axes,right,a,t);
                for(size_t stage=0;stage<4;++stage){
                    const size_t bits=stage?stage-1:0;
                    const Values obs=stage?decrypt(low,tables,e.stage[bits][d]):decrypt(high,tables,e.pre[d]);
                    auto& stats=errors[side+"_"+labels[stage]];
                    auto& per_group=errors[side+"_"+labels[stage]+"_group"+std::to_string(a)];
                    ErrorStats* off=bits<2?&errors[side+"_"+labels[stage]+"_masked_out"]:nullptr;
                    for(size_t x=0;x<Slots;++x){
                        const Position p(g,x,base);
                        const size_t idx=right?p.row(g,root_axes):p.col(g,root_axes);
                        const bool active=(idx>>bits)==((a*g.k)>>bits);
                        const Complex expected=active?target[x]:Complex(0);
                        stats.add(obs[x],expected);
                        per_group.add(obs[x],expected);
                        if(!active)off->add(obs[x],0);
                    }
                }
            }
        }
    }
    J report()const {
        J out=J::obj();
        for(const auto& kv:errors)out[kv.first]=kv.second.json();
        return out;
    }
};
inline void sum(Ledger& a,const Ledger& z){
    a.MU+=z.MU;a.MAC+=z.MAC;a.MD+=z.MD;a.Fused+=z.Fused;
    a.RS+=z.RS;a.NTT+=z.NTT;a.iNTT+=z.iNTT;a.Partial+=z.Partial;a.FMM+=z.FMM;
    a.galois.insert(z.galois.begin(),z.galois.end());
    a.relin.insert(z.relin.begin(),z.relin.end());
    a.products.insert(z.products.begin(),z.products.end());
}
inline J ledger(const Ledger& x) {
    J j=J::obj();
    j["MU"]=num(x.MU);j["MAC"]=num(x.MAC);j["MD"]=num(x.MD);j["Fused"]=num(x.Fused);
    j["RS"]=num(x.RS);j["NTT"]=num(x.NTT);j["iNTT"]=num(x.iNTT);j["FMM"]=num(x.FMM);
    j["G"]=integers(x.galois);j["R"]=integers(x.relin);j["P"]=integers(x.products);
    return j;
}
struct CountersByStage {
    Ledger children,roots,conversion;
    template<class F> void record(Ledger& dest,Spans& spans,F&& f) {
        const bool edge=&dest==&conversion;
        const U before=r2_fmm_counts.multiplications;
        PanelTimes phases;
        require(!precision_hook&&!panel_times,"nested instrumentation");
        panel_times=&phases;
        precision_hook=[&](const char* event,U id,size_t l){
            dest.event(event,id,l);
            if(!std::strcmp(event,"PlainMultiply")) {
                require(edge&&l==3,"mask applied at unexpected level");
                ++spans.actual_masks;
            }
            if(!std::strcmp(event,"GaloisKeyRequest")||!std::strcmp(event,"RelinKeyRequest")) {
                require(l==(&dest==&children?4:2),"key at wrong level");
                if(edge)++spans.actual_rots;
            }
        };
        f();
        panel_times=nullptr;
        precision_hook={};
        dest.FMM+=r2_fmm_counts.multiplications-before;
        spans.ppmm+=phases.ppmm;
        spans.ks+=phases.ks;
        (edge?spans.rotation_ks:spans.product_ks)+=phases.ks;
    }
    Ledger validate(const Geometry& g,const Level& high,const Level& low,const Spans& spans)const {
        Ledger hi,lo,edge,lower,total;
        for(size_t p=0;p<H/g.B;++p){
            sum(hi,expected(g,opts(g,root_axes.left()),4));
            sum(hi,expected(g,opts(g,root_axes.right()),4));
            sum(lo,expected(g,opts(g,root_axes),2));
        }
        // 64 plaintext applications and rescalings, four distinct or
        // repeatedly built public masks per request, 128 rotations at level 2.
        edge.RS=64;edge.MU=edge.MAC=128;edge.MD=256;
        edge.NTT=3*4+4*64+8*128;edge.iNTT=2*64+4*128;
        assert_counts(children,hi);
        assert_counts(roots,lo);
        assert_counts(conversion,edge);
        assert_keys(children,high.required);
        sum(lower,roots);sum(lower,conversion);
        assert_keys(lower,low.required);
        sum(total,children);sum(total,lower);
        require(spans.actual_masks==64&&spans.actual_rots==128&&total.MAC==(g.K==2?314:692),
                "key and mask totals");
        require(total.FMM==(g.K==2?293601280:335544320),"recursive products");
        return total;
    }
};
} // namespace g3chain
