#include "chain_audit.hpp"
#include "../telemetry.hpp"
#include <ctime>

namespace g3chain {
constexpr Real MAX_ERROR=1.0L/8192;
inline double cpu_seconds() {
    timespec t{};
    if(clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t)!=0)throw std::runtime_error("process CPU clock");
    return t.tv_sec+1e-9*t.tv_nsec;
}
inline double peak_rss(){
    rusage u{};
    if(getrusage(RUSAGE_SELF,&u))throw std::runtime_error("getrusage");
    return u.ru_maxrss/1024.0;
}
inline std::string hash_list(const std::string& list) {
    return sha256_bytes(std::vector<uint8_t>(list.begin(),list.end()));
}
struct Run {
    const size_t K,block;
    const U block_seed,secret_seed,key_seed;
    const Geometry g;
    Level high,low;
    Encoder enc;
    ClientTables tables;
    Run(const Flint& fl,size_t groups,size_t index):
        K(groups),block(index),block_seed(202612190101ULL+index),
        secret_seed(mix(block_seed^0x53454352)),key_seed(mix(block_seed^0x45564b53)),
        g(Degree,D,M,D2/K,K,1),high(fl,g,4,secret_seed,key_seed),low(fl,g,2,secret_seed,key_seed),
        tables(Degree,Delta) {
        require(g.V0*g.B==g.S&&g.B==128&&K==1,"full geometry");
        for(size_t i=0;i<3;++i)require(high.s.full.v[i==2?4:i]==low.s.full.v[i],"inconsistent secret");
        for(Axes ax:{root_axes.left(),root_axes.right()})high.engine.prepare(g,opts(g,ax),4);
        low.engine.prepare(g,opts(g,root_axes),2);
    }
    void encode(Tree& tree,const Factors& in,size_t base,U seed,U& maximum) {
        for(size_t f=0;f<4;++f) {
            const U stream=mix(seed^mix(f*H+base));
            const Axes ax=f<2?root_axes.left():root_axes.right();
            tree.leaves[f]=encode_leaf(high,enc,g,in[f],base,ax,f%2,stream,maximum);
        }
    }
    // No secret or decryption operations in the evaluator. Ciphertexts used
    // as evidence are retained by move and read only after local timing.
    static void serve(Engine& e4,Engine& e2,Encoder& encoder,const Geometry& layout,
                      Tree& tree,Spans& spans,CountersByStage& counters) {
        for(size_t r=0;r<2;++r){
            const Axes ax=r?root_axes.right():root_axes.left();
            counters.record(counters.children,spans,[&]{
                tree.child[r]=product(e4,tree.leaves[2*r],tree.leaves[2*r+1],layout,ax,r);
            });
            counters.record(counters.conversion,spans,[&]{
                convert(e4.c,e2,encoder,layout,tree.child[r],r,tree.edges[r],spans);
            });
        }
        counters.record(counters.roots,spans,[&]{
            tree.root=product(e2,tree.edges[0].stage[0],tree.edges[1].stage[0],layout,root_axes,false);
        });
    }
    J execute(bool warmup,double setup_ms) {
        const auto beginutc=audit29::iso();const auto totalproc=audit29::cpu();
        const U seed=block_seed+(warmup?1000000:0);
        const U enc_seed=mix(seed^mix(0x454e4300+K));
        const int cpu=sched_getcpu();
        const double key_seconds=unified::extra.keygen;
        unified::extra={};unified::extra.keygen=key_seconds;
        const auto sample0=Clock::now();
        Factors in{factor(seed,0),factor(seed,1),factor(seed,2),factor(seed,3)};
        const double sample_sec=elapsed(sample0);
        Real input_max=0;
        for(const auto& a:in)for(const auto& z:a.x)input_max=std::max(input_max,std::abs(z));
        require(input_max<=0.125L,"input amplitude");
        const std::string input_hash=hash_list(input_digest(in[0],in[1])+input_digest(in[2],in[3]));
        const auto tref=Clock::now();
        const Dense left=oracle(in[0],in[1]),right=oracle(in[2],in[3]),reference=oracle(left,right);
        const double ref_sec=elapsed(tref);
        Spans spans;
        enc.min_margin=Delta;
        U enc_max=0;
        CountersByStage counters;
        meters={};v5::s12_times={};
        std::vector<Tree> evidence(((H+g.B-1)/g.B));
        const double cpu_start=cpu_seconds();
        const auto all_start=Clock::now();
        auto start=all_start;
        Dense decoded(H,D,false);
        for(size_t i=0;i<evidence.size();++i)encode(evidence[i],in,i*g.B,enc_seed,enc_max);
        spans.encode=elapsed(start);
        const double cpu_server=cpu_seconds();
        start=Clock::now();
        for(auto& tree:evidence)serve(high.engine,low.engine,enc,g,tree,spans,counters);
        spans.server=elapsed(start);
        spans.cpu=cpu_seconds()-cpu_server;
        start=Clock::now();
        for(size_t i=0;i<evidence.size();++i)decode_root(low,tables,g,evidence[i].root,i*g.B,decoded);
        spans.decode=elapsed(start);
        const double wall=elapsed(all_start);
        const double cpu_total=cpu_seconds()-cpu_start;
        const auto snapshot=unified::extra;
        spans.server_rss=peak_rss();
        const double evk_ms=1000*v5::s12_times.mac;
        const Ledger total=counters.validate(g,high,low,spans);
        require(spans.conversion+spans.ppmm+spans.product_ks<=spans.server&&
                spans.mask+spans.broadcast<=spans.conversion,"overlapping spans");
        ErrorStats accuracy;
        for(size_t j=0;j<reference.x.size();++j)accuracy.add(decoded.x[j],reference.x[j]);
        Diagnostic diag;
        std::string output_hashes;
        for(size_t i=0;i<evidence.size();++i) {
            const auto& tree=evidence[i];
            const size_t base=i*g.B;
            output_hashes+=ciphertext_digest(tree.root);
            diag.leaves(high,tables,g,base,in,tree.leaves);
            diag.product_node(high,tables,g,base,in[0],in[1],left,root_axes.left(),false,tree.child[0],"AB");
            diag.product_node(high,tables,g,base,in[2],in[3],right,root_axes.right(),true,tree.child[1],"CD");
            diag.edge(high,low,tables,g,base,left,false,tree.edges[0]);
            diag.edge(high,low,tables,g,base,right,true,tree.edges[1]);
            diag.product_node(low,tables,g,base,left,right,reference,root_axes,false,tree.root,"root");
        }
        const U key_max=std::max(high.max_noise,low.max_noise);
        bool pass=accuracy.n==H*D*D&&accuracy.maximum==diag.errors.at("root").maximum&&
                   key_max<=48&&enc_max<=48&&accuracy.maximum<MAX_ERROR;
        for(const auto& kv:diag.errors)pass=pass&&kv.second.n>0&&kv.second.maximum<MAX_ERROR;
        for(const char* tag:{"root","AB","CD"})pass=pass&&diag.errors.at(tag).n==H*D*D;
        require(cpu==sched_getcpu(),"CPU affinity changed");
        J j=J::obj();
        j["suite"]=J("Chain");j["kind"]=J(warmup?"warmup":"trial");
        j["warmup"]=J::boolean(warmup);j["block"]=num(block);j["pid"]=num(getpid());j["cpu"]=num(cpu);
        j["route"]=J("LHJ26-chain");j["calibration"]=J("rounded_scalar_one");j["mode"]=J("Std");j["shape"]=J("(AB)(CD)");
        j["N"]=num(Degree);j["d"]=num(D);j["m"]=num(M);j["d2"]=num(D2);j["h"]=num(H);
        j["K"]=num(K);j["k"]=num(g.k);j["B"]=num(g.B);j["packs"]=num(((H+g.B-1)/g.B));
        j["Q"]=integers(std::vector<U>{qs[0],qs[1],qs[2],qs[3]});j["P"]=num(qs[4]);
        j["seed"]=num(seed);j["block_seed"]=num(block_seed);j["key_seed"]=num(key_seed);
        j["secret_seed"]=num(secret_seed);j["encryption_seed"]=num(enc_seed);
        j["input_distribution"]=J("independent complex dyadic components on [-1448,1448] * 2^-14");
        j["input_max_modulus"]=real(input_max);
        j["secret"]=J("uniform_ternary");j["error_sigma"]=real(3.2L);
        j["input_sha256"]=J(input_hash);j["ciphertext_sha256"]=J(hash_list(output_hashes));
        j["evk_sha256"]["4"]=high.key_hashes;j["evk_sha256"]["2"]=low.key_hashes;
        j["key_error_max"]=num(key_max);j["encryption_error_max"]=num(enc_max);
        j["min_encoding_margin"]=real(Real(enc.min_margin)/Delta);
        j["keys_level4"]=num(high.required.autos.size()+1);j["keys_level2"]=num(low.required.autos.size()+1);
        j["evk_digits"]=num(high.digits+low.digits);j["evk_bytes"]=num(high.bytes+low.bytes);
        j["evk_mib"]=real(Real(high.bytes+low.bytes)/(1<<20));
        j["in_ct_count"]=num(((H+g.B-1)/g.B)*4*K*M);j["out_ct_count"]=num(((H+g.B-1)/g.B)*M);
        j["mask_products"]=num(spans.actual_masks);j["edge_rotations"]=num(spans.actual_rots);
        j["product_depth"]=num(2);j["levels_consumed"]=num(3);
        j["counters"]=ledger(total);j["child_counts"]=ledger(counters.children);
        j["root_counts"]=ledger(counters.roots);j["edge_counts"]=ledger(counters.conversion);
        j["ks_evkmac"]=num(total.MAC);j["ppmm_ops"]=num(total.FMM);
        const Tree& sample=evidence.at(0);
        auto state=[&](const std::string& tag,const Ct& x) {
            j["states"][tag]["level"]=num(x.a.v.size());
            j["states"][tag]["scale"]=real(x.scale);
        };
        state("leaf",sample.leaves[0][0]);state("AB",sample.child[0][0]);state("CD",sample.child[1][0]);
        state("pre",sample.edges[0].pre[0]);
        for(size_t i=0;i<1;++i)state("b"+std::to_string(i),sample.edges[0].stage[i][0]);
        state("root",sample.root[0]);
        j["mask_scale"]=real(MaskScale);j["scale_reset_max_relative"]=real(spans.scale_reset_error);
        j["scale_in"]=real(Delta);j["scale_out"]=real(OutputScale);
        j["level_out"]=num(1);j["entries_checked"]=num(accuracy.n);
        j["max_abs_err"]=real(accuracy.maximum);j["rms_abs_err"]=real(accuracy.rms());
        j["precision_bits"]=accuracy.json().at("precision_bits");
        j["max_abs_err_limit"]=real(MAX_ERROR);j["gate_pass"]=J::boolean(pass);
        j["errors"]=diag.report();
        const auto& qmeter=snapshot;
        j["input_sampling_ms"]=v5::real(1000*(sample_sec));
        j["reference_ms"]=v5::real(1000*(ref_sec));
        j["pack_copy_excluded_ms"]=v5::real(1000*(0));
        j["evk_setup_ms"]=v5::real(1000*(key_seconds));
        j["to_coeff_ms"]=v5::real(1000*(qmeter.encode_coeff));
        j["encryption_ms"]=v5::real(1000*(qmeter.encrypt_coeff));
        j["preorder_pack_ms"]=v5::real(1000*(spans.encode-(qmeter.encode_coeff)-qmeter.encrypt_coeff));
        j["decryption_ms"]=v5::real(1000*(qmeter.decrypt_poly));
        j["output_recon_ms"]=v5::real(1000*(qmeter.recon));
        j["from_coeff_ms"]=v5::real(1000*(spans.decode-qmeter.recon-qmeter.decrypt_poly));
        j["tail_nested_ms"]=v5::real(1000*(qmeter.tail));
        j["client_cpu_ms"]=v5::real(1000*(cpu_total-spans.cpu));
        j["outer_nested_ms"]=v5::real(1000*(qmeter.outer));
        j["inner_nested_ms"]=v5::real(1000*(qmeter.inner));
        j["modup_ms"]=v5::real(1000*(v5::s12_times.mu));
        j["moddown_ms"]=v5::real(1000*(v5::s12_times.md));
        j["setup_ms"]=real(setup_ms);j["encode_ms"]=real(1000*spans.encode);
        j["decode_ms"]=real(1000*spans.decode);j["client_ms"]=real(1000*(spans.encode+spans.decode));
        j["server_ms"]=real(1000*spans.server);j["server_cpu_ms"]=real(1000*spans.cpu);
        j["e2e_ms"]=real(1000*(spans.encode+spans.server+spans.decode));
        j["e2e_wall_ms"]=real(1000*wall);j["e2e_cpu_ms"]=real(1000*cpu_total);
        j["conversion_ms"]=real(1000*spans.conversion);j["mask_ms"]=real(1000*spans.mask);
        j["broadcast_ms"]=real(1000*spans.broadcast);j["ppmm_ms"]=real(1000*spans.ppmm);
        j["ks_ms"]=real(1000*spans.ks);j["evkmac_ms"]=real(evk_ms);
        j["product_ks_ms"]=real(1000*spans.product_ks);j["edge_ks_ms"]=real(1000*spans.rotation_ks);
        j["server_other_ms"]=real(1000*(spans.server-spans.conversion-spans.product_ks-spans.ppmm));
        j["rss_through_timing_mib"]=real(spans.server_rss);j["peak_rss_mib"]=real(peak_rss());
        size_t worstidx=0;for(size_t i=0;i<reference.x.size();++i)if(std::abs(decoded.x[i]-reference.x[i])==accuracy.maximum){worstidx=i;break;}
        audit29::worst(j,worstidx,D);audit29::Sha encrypted;for(auto& t:evidence)encrypted.add(t.leaves);
        j["encrypted_input_sha256"]=J(encrypted.finish());
        j["input_bytes"]=num(j.at("in_ct_count").u()*16*Degree*4);
        j["output_bytes"]=num(j.at("out_ct_count").u()*16*Degree);
        audit29::timing(j,beginutc,totalproc);
        return j;
    }
};
inline size_t parse_number(const std::string& s) {
    require(!s.empty()&&s.find_first_not_of("0123456789")==std::string::npos,"unsigned argument");
    return std::stoull(s);
}
} // namespace g3chain
int main(int argc,char** argv) try {
    using namespace g3chain;
    require(argc==5&&std::string(argv[1])=="--K"&&std::string(argv[3])=="--block",
            "usage: g3_chain --K 1|2 --block INDEX");
    const size_t k_groups=parse_number(argv[2]),index=parse_number(argv[4]);
    require(k_groups==1&&index<1000000,"group count or block index");
    cpu_set_t mask;
    CPU_ZERO(&mask);
    require(sched_getaffinity(0,sizeof(mask),&mask)==0&&CPU_COUNT(&mask)==1,"pin to a single CPU with taskset");
    omp_set_dynamic(0);omp_set_num_threads(1);omp_set_max_active_levels(1);
    const auto start=Clock::now();
    Flint fl(flint_path);
    require(fl.symbol<int(*)()>("flint_get_num_threads")()==1&&omp_get_max_threads()==1,"thread count");
    Run test(fl,k_groups,index);
    const double setup_ms=1000*elapsed(start);
    for(bool warmup:{true,false}) {
        auto record=test.execute(warmup,setup_ms);
        std::cout<<pj::dump(record)<<std::endl;
        require(record.at("gate_pass").boolean(),"chain accuracy gate failed");
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"chain: "<<e.what()<<'\n';return 1;
}
