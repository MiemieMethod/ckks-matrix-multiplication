#pragma once
// Included after Runner in r2_bench.cpp. A panel job is one complete
// request in one pack. Keep the historical E1-E4 row format independent.
struct PanelCapture {
    Capture capture;
    PanelCapture(Ledger& actual,PanelTimes& times):capture(actual) {
        require(!panel_times,"nested panel timing");
        panel_times=&times;
    }
    ~PanelCapture() { panel_times=nullptr; }
};

U retained_bytes(const Keys& keys) {
    U bytes=0;
    for(const auto* bank:{&keys.autos,&keys.products})
        for(const auto& entry:*bank)for(const auto& digit:entry.second.digits)
            for(const Poly* p:{&digit.b,&digit.a})for(const auto& v:p->v)
                bytes+=sizeof(U)*v.size();
    return bytes;
}

// Materialize the logical outputs of U/L/X before doing any comparisons.
// This charges slot gathering to the client on every route.
Dense legacy_diagonals(const Runner& r,const Geometry& g,size_t h,
                       const std::array<Pack,2>& out,double& recon) {
    Dense result(h,g.d,r.real);
    const size_t blocks=r.rc?2:1;
    for(size_t block=0;block<blocks;++block) {
        require(out[block].size()==g.m,"panel output count");
        for(size_t t=0;t<g.m;++t) {
            const auto slots=r.client.decrypt(out[block][t]);
            const auto begin=Clock::now();
            for(size_t i=0;i<g.m;++i) {
                const size_t j=(i+t)%g.m;
                const size_t origin=r.options.half_key&&t>g.m/2?j:i;
                for(size_t b=0;b<h;++b) {
                    if(r.rc) {
                        const Complex z=slots[origin*g.S+b];
                        result.at(b,i,block*g.m+j)=z.real();
                        result.at(b,i+g.m,block*g.m+j)=z.imag();
                        continue;
                    }
                    for(size_t u=0;u<g.r_in;++u)for(size_t v=0;v<g.c_in;++v) {
                        const Complex z=slots[g.slot(origin,b,0,u,v)];
                        const size_t row=i*g.c_in+u,col=j*g.c_in+v;
                        if(g.r_pack==1)result.at(b,row,col)=z;
                        else {
                            result.at(b,row,col)=z.real();
                            result.at(b,row+g.r_in,col)=z.imag();
                        }
                    }
                }
            }
            recon+=elapsed(begin);
        }
    }
    return result;
}

Dense decode_diagonals(const Runner& r,const Geometry& g,size_t h,
                       const std::array<Pack,2>& out,double& recon) {
    Dense result(h,g.d,r.real);
    const auto order=slot_order(r.c.n);
    ClientFftScope fs(r.client.times.fft_s);
    const Read2 read(r.c);
    std::vector<Complex> zbuf(r.c.n);
    const size_t blocks=r.rc?2:1;
    for(size_t block=0;block<blocks;++block) {
        require(out[block].size()==g.m,"panel output count");
        for(size_t t=0;t<g.m;++t) {
            const auto& ct=out[block][t];
            auto poly=client_decrypt(r.c,r.client.secret,ct);
            decode_two(r.c,poly,ct.scale,r.client.tables,read,zbuf);
            const auto begin=Clock::now();
            for(size_t i=0;i<g.m;++i) {
                const size_t j=(i+t)%g.m;
                const size_t origin=r.options.half_key&&t>g.m/2?j:i;
                for(size_t b=0;b<h;++b) {
                    if(r.rc) {
                        const Complex z=zbuf[order[origin*g.S+b]];
                        result.at(b,i,block*g.m+j)=z.real();
                        result.at(b,i+g.m,block*g.m+j)=z.imag();
                        continue;
                    }
                    for(size_t u=0;u<g.r_in;++u)for(size_t v=0;v<g.c_in;++v) {
                        const Complex z=zbuf[order[g.slot(origin,b,0,u,v)]];
                        const size_t row=i*g.c_in+u,col=j*g.c_in+v;
                        if(g.r_pack==1)result.at(b,row,col)=z;
                        else {
                            result.at(b,row,col)=z.real();
                            result.at(b,row+g.r_in,col)=z.imag();
                        }
                    }
                }
            }
            recon+=elapsed(begin);
        }
    }
    return result;
}

J panel_description(const Runner& r,const Geometry& g,size_t h,double setup) {
    const auto& c=r.c;
    const bool blocks=r.rc||r.sinc_rc;
    const size_t per_side=g.m*g.K;
    const size_t packs=(h+r.capacity()-1)/r.capacity();
    const auto bytes=retained_bytes(r.keys);
    require(bytes==16*c.n*c.L*(c.L+1)*(r.plan.autos.size()+r.plan.products.size()),
            "retained evaluation key payload");
    J j=J::obj();
    j["suite"]=J("Panel");j["route"]=J(r.route);
    j["method"]=J(r.tiles?"Chameleon-SinC (reimpl.)":r.sinc||r.sinc_rc?"Original SinC":
                  r.native||r.rc||r.route=="X"?"LHJ26":"R2");
    j["contract"]=J(r.real?"real":"complex");j["mode"]=J(r.options.prod?"Prod":"Std");
    j["variant"]=J(r.args.text("--variant","standard"));
    j["policies"]=J(r.args.text("--policies",""));
    j["N"]=v5::num(c.n);j["d"]=v5::num(r.dimension);j["h"]=v5::num(h);
    j["L"]=v5::num(c.L);j["P"]=v5::num(c.nt[c.L].m.q);j["Q"]=J::arr();
    for(size_t l=0;l<c.L;++l)j["Q"].a.push_back(v5::num(c.nt[l].m.q));
    j["scale_in"]=v5::real(delta);j["scale_out"]=v5::real(delta*delta/c.nt[c.L-1].m.q);
    j["secret"]=J("uniform_ternary");j["error_sigma"]=v5::real(3.2L);
    j["key_seed"]=v5::num(202612130002ULL);j["secret_seed"]=v5::num(202612130001ULL);
    j["right_preordered"]=J::boolean(!r.native&&r.route!="C"&&r.route!="Chameleon-C");
    j["setup_ms"]=v5::real(1000*setup);j["evk_bytes"]=v5::num(bytes);
    j["evk_mib"]=v5::real(Real(bytes)/1048576);
    j["keys_G"]=v5::num(r.keys.autos.size());j["keys_R"]=v5::num(1);j["keys_P"]=v5::num(r.keys.products.size()-1);
    j["m"]=v5::num(g.m);j["k"]=v5::num(g.k);j["K"]=v5::num(g.K);
    j["r_pack"]=v5::num(g.r_pack);
    if(r.sinc||r.sinc_rc) {
        j["subring_degree"]=v5::num(c.n/g.m);j["local_width"]=v5::num(g.m);
        j["cmt_count"]=v5::num(r.sinc_rc?4:r.route=="C"||r.route=="Chameleon-C"?3:2);
    } else {
        j["d1"]=v5::num(g.m);j["d2"]=v5::num(g.c_in);
    }
    if(r.tiles) {
        const auto& p=*r.tiles;
        j["t"]=v5::num(p.t);j["pairing"]=J(p.pairing);
        j["requested_pairing"]=J(r.args.text("--pairing","auto"));
        j["slots_used"]=v5::num(p.slots.size());j["slots_available"]=v5::num(p.k/2);
        j["gamma"]=v5::num(1);j["gamma0"]=v5::num(1);
        j["B"]=v5::num((p.k/2)/(p.slots.size()/h));
    } else j["B"]=v5::num(blocks?g.S:g.B);
    j["server_output"]=J(r.tiles&&r.tiles->t>1?"packed_tile_partials":"packed_outputs");
    j["reconstruction_location"]=J("client");
    j["entries_checked"]=v5::num(h*r.dimension*r.dimension);
    j["max_abs_err_limit"]=v5::real(1e-6L);
    j["in_ct_count"]=v5::num(packs*(blocks?3:2)*per_side);
    j["out_ct_count"]=v5::num(packs*(blocks?2:1)*g.m);
    j["orbit_rows"]=v5::num(2*g.m);j["orbit_inner"]=v5::num(per_side);
    j["orbit_cols"]=v5::num(2*g.m);j["orbit_limb_count"]=v5::num(packs*(blocks?2:1)*c.L*c.n/g.m);
    j["ppmm_kernel"]=J(g.m==1?"karatsuba":"r2_fmm");
    return j;
}

using Timings=std::map<std::string,double>;
#include "unified_trial.hpp"

void panel_counts(J& j,const Ledger& x) {
    j["counters"]=ledger_json(x);
    j["ppmm_ops"]=v5::num(x.FMM);j["ks_modup"]=v5::num(x.MU);j["ks_evkmac"]=v5::num(x.MAC);
    j["ks_moddown"]=v5::num(x.MD);j["ks_moddown_fused"]=v5::num(x.Fused);j["ks_c2"]=v5::num(x.RS);
}
double quantile(const std::vector<double>& sorted,double p) {
    const double index=p*(sorted.size()-1);
    const size_t lo=size_t(index),hi=size_t(std::ceil(index));
    return sorted[lo]+(sorted[hi]-sorted[lo])*(index-lo);
}
void run_panel(const Flint& fl,const Args& args) {
    const auto h=args.number("--h",1),warm=args.number("--warmups",2),trials=args.number("--trials",3);
    require(h>=1&&warm>=1&&warm<=20&&trials>=1&&trials<=100,"panel demand or repetition count");
    const auto begin=Clock::now();
    Runner r(fl,args);
    require(!r.options.prod||r.route=="U"||r.adaptive,"Prod restricted to U ablations");
    const auto& g=r.select(h);
    require(h<=r.capacity()||(r.route=="U"&&!r.tiles),"multipacks only on grouped path");
    const size_t packs=(h+r.capacity()-1)/r.capacity();
    J desc=panel_description(r,g,h,elapsed(begin));
    desc["evk_setup_ms"]=v5::real(1000*extra.keygen);
    desc["packs"]=v5::num(packs);
    desc["worker_B"]=v5::num(r.capacity());
    desc["block"]=v5::num(args.number("--block",0));
    desc["evk_sha256"]=J(audit29::hash(r.keys));
    desc["key_residency"]=J("fixed_both_entries");
    desc["alignment_location"]=J(r.at_server?"server":"client");
    desc["right_preordered"]=J::boolean(!r.at_server);
    desc["prealignment_keys"]=v5::integers(r.preplan.autos);
    desc["additional_keys_vs_product"]=v5::num(r.plan.autos.size()-r.productplan.autos.size());
    desc["prealignment_rotations"]=v5::num(r.at_server&&!r.sinc?(g.m-1)*g.K:0);
    desc["prealignment_CMT"]=v5::num(r.at_server&&r.sinc?1:0);
    desc["cmt_count"]=v5::num(r.sinc?2+size_t(r.at_server):0);
    desc["additional_levels"]=v5::num(0);
    desc["right_mapping"]=J(r.sinc?(r.at_server?"columns":"rows"):(r.at_server?"source_interval_q":"target_interval_J"));
    desc["physical_slots"]=v5::num(g.n);
    desc["g3_packs"]=J::arr();
    size_t inputs=0,outputs=0;
    if(r.route=="U"){
      for(size_t i=0;i<h;i+=r.capacity()){
        const auto& z=i>0&&r.args.text("--policies","")=="mixed"?r.modes.at(1):g;
        J item=J::obj();item["k"]=v5::num(z.k);item["K"]=v5::num(z.K);item["h"]=v5::num(std::min(h-i,r.capacity()));
        desc["g3_packs"].a.push_back(item);
        inputs+=2*z.m*z.K;outputs+=z.m;
      }
      desc["in_ct_count"]=v5::num(inputs);desc["out_ct_count"]=v5::num(outputs);
    }
    desc["warmups"]=v5::num(warm);desc["trials"]=v5::num(trials);
    std::map<std::string,std::vector<double>> series;
    Real worst=0;
    for(int rep=-int(warm);rep<int(trials);++rep) {
        const U seed=U(INT64_C(202612190101)+args.number("--block",0)+1000*rep);
        const auto beginutc=audit29::iso();const auto totalproc=audit29::cpu();
        const auto obs=panel_trial(r,g,h,seed);
        J j=desc;
        j["kind"]=J("run");j["rep"]=J::num(std::to_string(rep));j["warmup"]=J::boolean(rep<0);
        j["seed"]=v5::num(seed);j["input_sha256"]=J(obs.input_hash);j["ciphertext_sha256"]=J(obs.output_hash);
        j["rms_abs_err"]=v5::real(std::sqrt(obs.squared/(h*r.dimension*r.dimension)));j["max_abs_err"]=v5::real(obs.error);j["gate_pass"]=J::boolean(obs.error<=1e-6L);
        panel_counts(j,obs.counts);
        j["alignment_ledger"]=ledger_json(obs.pre);j["product_ledger"]=ledger_json(obs.product);
        j["left_ciphertext_sha256"]=J(obs.left_hash);j["right_ciphertext_sha256"]=J(obs.right_hash);
        j["encrypted_input_sha256"]=J(obs.enc_hash);audit29::worst(j,obs.where,g.d);
        j["input_bytes"]=v5::num(j.at("in_ct_count").u()*16*g.N*r.c.L);
        j["output_bytes"]=v5::num(j.at("out_ct_count").u()*16*g.N*(r.c.L-1));
        audit29::timing(j,beginutc,totalproc);
        for(const auto& kv:obs.ms) {
            j[kv.first]=v5::real(kv.second);
            if(rep>=0)series[kv.first].push_back(kv.second);
        }
        emit(std::move(j));
        require(obs.error<=1e-6L,"panel hard precision gate; failing metrics emitted");
        if(rep==0)panel_counts(desc,obs.counts);
        if(rep>=0)worst=std::max(worst,obs.error);
    }
    if(trials==1)return;
    desc["kind"]=J("summary");desc["max_abs_err"]=v5::real(worst);desc["gate_pass"]=J::boolean(true);
    for(auto& kv:series) {
        auto& v=kv.second;
        J stat=J::obj();stat["runs"]=J::arr();
        for(double x:v)stat["runs"].a.push_back(v5::real(x));
        std::sort(v.begin(),v.end());
        stat["min"]=v5::real(v.front());stat["max"]=v5::real(v.back());
        stat["median"]=v5::real(quantile(v,0.5));stat["iqr"]=v5::real(quantile(v,0.75)-quantile(v,0.25));
        desc[kv.first]=stat.at("median");desc["timings"][kv.first]=std::move(stat);
    }
    emit(std::move(desc));
}
