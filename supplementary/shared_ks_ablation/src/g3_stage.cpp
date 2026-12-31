#include "stage_kernel.hpp"
#include "../telemetry.hpp"
#include <ctime>

namespace stage_control {
inline double cpu_seconds() {
    timespec t{};
    if(clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t))throw std::runtime_error("CPU clock");
    return t.tv_sec+1e-9*t.tv_nsec;
}
inline double rss_mib() {
    rusage r{};
    if(getrusage(RUSAGE_SELF,&r))throw std::runtime_error("getrusage");
    return r.ru_maxrss/1024.;
}
inline J counts(const Ledger& x) {
    J j=J::obj();
    j["MU"]=num(x.MU);j["MAC"]=num(x.MAC);j["MD"]=num(x.MD);
    j["Fused"]=num(x.Fused);j["RS"]=num(x.RS);
    j["NTT"]=num(x.NTT);j["iNTT"]=num(x.iNTT);
    j["Partial"]=num(x.Partial);j["FMM"]=num(x.FMM);
    j["used_galois"]=integers(x.galois);j["used_product"]=integers(x.products);
    j["used_relin"]=integers(x.relin);
    return j;
}
inline Dense decode(Client& cl,const Geometry& g,const Pack& out,double& recon) {
    Dense result(H,D,false);
    const auto order=slot_order(N);
    ClientFftScope fs(cl.times.fft_s);
    const Read2 read(cl.c);
    std::vector<Complex> z(N);
    for(size_t t=0;t<M;++t) {
        const Ct& ct=out.at(t);
        auto poly=client_decrypt(cl.c,cl.secret,ct);
        decode_two(cl.c,poly,ct.scale,cl.tables,read,z);
        const auto start=Clock::now();
        for(size_t i=0;i<M;++i) {
            const size_t j=(i+t)%M;
            const size_t interval=t>M/2?j:i;
            for(size_t b=0;b<H;++b)for(size_t u=0;u<g.r_in;++u)
                for(size_t v=0;v<g.c_in;++v)
                    result.at(b,i*g.c_in+u,j*g.c_in+v)=z[order[g.slot(interval,b,0,u,v)]];
        }
        recon+=elapsed(start);
    }
    return result;
}
struct Session {
    Geometry g{N,D,M,Inner,K,1};
    Context c{N,{60,40,40},60};
    Client cl{c,secret_seed};
    Options opts;
    KeyPlan plan=key_plan(c,g,opts);
    Keys keys=evaluation_keys(c,cl.secret,plan);
    Engine e;
    size_t bytes=0;
    std::string key_hash;
    explicit Session(const Flint& fl):e(c,fl,keys) {
        require(g.B==H&&g.S==256&&g.c_in==4&&opts.half_key&&!opts.prod&&opts.inner_stride==1,
                "fixed stage geometry");
        require(plan.autos.size()==9&&keys.products.size()==1,"Std half-key set");
        e.workspace(L);e.orbits(M);e.perm(1);
        for(size_t l=0;l<L;++l)e.matrix(M,1,c.nt[l].m.q);
    }
    void fingerprint() {
        key_hash=key_digest(keys,bytes);
        require(bytes==15*(size_t(1)<<20),"key payload");
    }
    J trial(bool late,size_t block,bool warmup,double setup) {
        const auto beginutc=audit29::iso();const auto totalproc=audit29::cpu();
        const U seed=202612190101ULL+block-(warmup?1000:0);
        const int cpu=sched_getcpu();
        const double key_seconds=unified::extra.keygen;
        unified::extra={};unified::extra.keygen=key_seconds;
        const auto sample0=Clock::now();
        const auto a=input(H,D,false,seed,0),b=input(H,D,false,seed,1);
        const double sample_sec=elapsed(sample0);
        const auto tref=Clock::now();
        const auto ref=oracle(a,b);
        const double ref_sec=elapsed(tref);
        const auto hash=input_digest(a,b);
        const U sa=mix(seed^UINT64_C(0x4c454654)),sb=mix(seed^UINT64_C(0x5249474854));
        cl.times={};meters={};v5::s12_times={};r2_fmm_counts={};
        StageAudit audit;
        Partial w;
        double recon=0;
        const double total_cpu=cpu_seconds();
        const auto start=Clock::now();
        Pack left=cl.encode(a,g,true,sa),right=cl.encode(b,g,false,sb);
        const double enc=elapsed(start);
        const double cpu_start=cpu_seconds();
        const auto server_start=Clock::now();
        Pack out=evaluate(e,g,left,right,late,w,audit);
        const double server=elapsed(server_start);
        const double cpu_server=cpu_seconds()-cpu_start;
        const auto dec_start=Clock::now();
        const Dense observed=decode(cl,g,out,recon);
        const double dec=elapsed(dec_start),wall=elapsed(start);
        const double cpu_all=cpu_seconds()-total_cpu;
        audit.check(plan,late);
        const auto& ledger=audit.all;
        const auto& spans=audit.spans;
        require(spans.ppmm+spans.ks<=server&&audit.stage1_seconds+audit.stage2_seconds<=spans.ks,
                "overlapping timers");
        require(out.size()==M&&observed.x.size()==H*D*D&&sched_getcpu()==cpu,"output shape or affinity");
        for(const Ct& ct:out)
            require(ct.b.v.size()==L-1&&ct.a.v.size()==L-1&&ct.scale==delta*delta/c.nt[L-1].m.q,
                    "result level/scale");
        v5::ErrorStats err;
        for(size_t j=0;j<ref.x.size();++j)err.add(observed.x[j],ref.x[j]);
        J row=J::obj();
        row["kind"]=J("run");row["warmup"]=J::boolean(warmup);
        row["rep"]=J::num(warmup?"-1":"0");
        row["warmups"]=num(1);row["trials"]=num(1);
        row["suite"]=J("Stage");row["route"]=J(late?"late":"early");row["mode"]=J("Std");
        row["contract"]=J("complex");row["right_preordered"]=J::boolean(true);
        row["pid"]=num(getpid());row["cpu"]=num(cpu);row["block"]=num(block);
        row["N"]=num(N);row["d"]=num(D);row["h"]=num(H);row["m"]=num(M);
        row["K"]=num(K);row["k"]=num(Inner);row["r_pack"]=num(1);row["B"]=num(H);
        row["packs"]=num(1);row["d1"]=num(M);row["d2"]=num(g.c_in);
        row["L"]=num(L);row["level_out"]=num(2);row["P"]=num(c.nt[L].m.q);
        row["Q"]=J::arr();
        for(size_t i=0;i<L;++i)row["Q"].a.push_back(num(c.nt[i].m.q));
        row["scale_in"]=real(delta);row["scale_out"]=real(out.front().scale);
        row["secret"]=J("uniform_ternary");row["error_sigma"]=real(3.2L);
        row["seed"]=num(seed);row["secret_seed"]=num(secret_seed);row["key_seed"]=num(key_seed);
        row["evk_bytes"]=num(bytes);row["evk_mib"]=real(Real(bytes)/1048576);
        row["keys_G"]=num(keys.autos.size());row["keys_R"]=num(1);row["keys_P"]=num(0);
        row["in_ct_count"]=num(left.size()+right.size());row["out_ct_count"]=num(out.size());
        row["input_sha256"]=J(hash);row["evk_sha256"]=J(key_hash);
        row["encrypted_input_sha256"]=J(input_ct_digest(left,right));
        row["group_ppmm_sha256"]=J(partial_digest(w));
        row["ciphertext_sha256"]=J(output_digest(out));
        row["entries_checked"]=num(err.n);row["max_abs_err"]=real(err.maximum);
        row["rms_abs_err"]=real(err.rms());row["max_abs_err_limit"]=real(1e-6L);
        row["gate_pass"]=J::boolean(err.n==H*D*D&&err.maximum<=1e-6L);
        row["ppmm_kernel"]=J("per_group_classical_tile_mm_16");
        row["orbit_rows"]=num(32);row["orbit_inner"]=num(16);row["orbit_cols"]=num(32);
        row["orbit_limb_count"]=num(meters.calls);row["ppmm_ops"]=num(ledger.FMM);
        row["counters"]=counts(ledger);row["ks_modup"]=num(ledger.MU);
        row["ks_evkmac"]=num(ledger.MAC);row["ks_moddown"]=num(ledger.MD);
        row["ks_moddown_fused"]=num(ledger.Fused);row["ks_c2"]=num(ledger.RS);
        row["stage1_evkmac"]=num(audit.stage1_mac);row["stage2_evkmac"]=num(audit.stage2_mac);
        const auto& qmeter=unified::extra;
        row["input_sampling_ms"]=v5::real(1000*(sample_sec));
        row["reference_ms"]=v5::real(1000*(ref_sec));
        row["pack_copy_excluded_ms"]=v5::real(1000*(0));
        row["evk_setup_ms"]=v5::real(1000*(key_seconds));
        row["to_coeff_ms"]=v5::real(1000*(qmeter.encode_coeff));
        row["encryption_ms"]=v5::real(1000*(qmeter.encrypt_coeff));
        row["preorder_pack_ms"]=v5::real(1000*(enc-(qmeter.encode_coeff)-qmeter.encrypt_coeff));
        row["decryption_ms"]=v5::real(1000*(qmeter.decrypt_poly));
        row["from_coeff_ms"]=v5::real(1000*(dec-recon-qmeter.decrypt_poly));
        row["tail_nested_ms"]=v5::real(1000*(qmeter.tail));
        row["client_cpu_ms"]=v5::real(1000*(cpu_all-cpu_server));
        row["setup_ms"]=real(1000*setup);row["encode_ms"]=real(1000*enc);
        row["decode_ms"]=real(1000*dec);row["client_ms"]=real(1000*(enc+dec));
        row["e2e_ms"]=real(1000*(enc+server+dec));row["e2e_wall_ms"]=real(1000*wall);
        row["e2e_cpu_ms"]=real(1000*cpu_all);row["server_ms"]=real(1000*server);
        row["server_cpu_ms"]=real(1000*cpu_server);
        row["ppmm_ms"]=real(1000*spans.ppmm);row["ks_ms"]=real(1000*spans.ks);
        row["server_other_ms"]=real(1000*(server-spans.ppmm-spans.ks));
        row["stage1_merge_ms"]=real(1000*audit.stage1_seconds);
        row["stage2_tail_ms"]=real(1000*audit.stage2_seconds);
        row["modup_ms"]=real(1000*v5::s12_times.mu);row["evkmac_ms"]=real(1000*v5::s12_times.mac);
        row["moddown_ms"]=real(1000*v5::s12_times.md);row["c2_ms"]=real(1000*meters.rescale);
        row["gemm_ms"]=real(1000*meters.gemm);row["output_recon_ms"]=real(1000*recon);
        row["peak_rss_mib"]=real(rss_mib());
        size_t worstidx=0;for(size_t i=0;i<ref.x.size();++i)if(std::abs(observed.x[i]-ref.x[i])==err.maximum){worstidx=i;break;}
        audit29::worst(row,worstidx,D);audit29::timing(row,beginutc,totalproc);
        return row;
    }
};
} // namespace stage_control

int main(int argc,char** argv) try {
    using namespace stage_control;
    require(argc==3,"usage: g3_stage early|late 0..4");
    const std::string method=argv[1],block=argv[2];
    require((method=="early"||method=="late")&&block.size()>=1&&block.size()<=3&&block.find_first_not_of("0123456789")==std::string::npos&&std::stoul(block)<1000,
            "usage: g3_stage early|late 0..4");
    cpu_set_t mask;CPU_ZERO(&mask);
    require(sched_getaffinity(0,sizeof(mask),&mask)==0&&CPU_COUNT(&mask)==1,"pin to one CPU with taskset");
    omp_set_dynamic(0);omp_set_num_threads(1);omp_set_max_active_levels(1);backend_mode();
    Flint fl(flint_path);
    require(fl.symbol<int(*)()>("flint_get_num_threads")()==1&&omp_get_max_threads()==1,"thread count");
    const auto start=Clock::now();
    Session session(fl);
    const double setup=elapsed(start);
    session.fingerprint();
    for(bool warmup:{true,false}){
        auto row=session.trial(method=="late",size_t(std::stoul(block)),warmup,setup);
        std::cout<<pj::dump(row)<<std::endl;
        require(row.at("gate_pass").boolean(),"precision gate");
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"stage: "<<e.what()<<'\n';return 1;
}
