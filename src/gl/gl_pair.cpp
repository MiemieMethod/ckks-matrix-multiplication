// One executable, one process per route/block. See review/gl_method.md.
#include "../paper/code/impl/unified_decode.hpp"
#include "gl_eval.hpp"
#include "../telemetry.hpp"
#include <ctime>

namespace {
using namespace std;
using namespace r2;
using pj::J;
using v5::num;
constexpr size_t N=8192,D=256;
constexpr U sk_seed=202612130001ULL,ev_seed=202612130002ULL;

struct Request {
    string route;
    size_t h,block;
};
size_t number(const string& in){
    require(!in.empty()&&in.size()<=5&&in.find_first_not_of("0123456789")==string::npos,"invalid unsigned argument");
    return stoul(in);
}
int core(){
    cpu_set_t mask;CPU_ZERO(&mask);
    int cpu=sched_getcpu();
    require(cpu>=0&&!sched_getaffinity(0,sizeof mask,&mask)&&CPU_COUNT(&mask)==1&&CPU_ISSET(cpu,&mask),
            "use taskset -c CPU to select one logical CPU");
    require(omp_get_max_threads()==1,"single-thread OpenMP");
    size_t count=0;
    for(const auto& f:filesystem::directory_iterator("/proc/self/task")){(void)f;++count;}
    require(count==1,"unexpected process threads");
    return cpu;
}
U peak_kib(){rusage r{};require(!getrusage(RUSAGE_SELF,&r),"getrusage");return r.ru_maxrss;}
Real scale_of(const Context& c){return delta*delta/c.nt[c.L-1].m.q;}
U payload(const gl::Pair& x){
    U n=0;for(const auto& p:x)for(const auto& v:p){
        require(v.size()==gl::len,"large-ring limb shape");n+=sizeof(U)*v.size();
    }
    return n;
}
U payload(const Pack& x){
    U n=0;for(const auto& z:x)for(auto p:{&z.b,&z.a})for(const auto& v:p->v){
        require(v.size()==N,"standard-ring limb shape");n+=sizeof(U)*v.size();
    }
    return n;
}
struct Large {
    using In=array<gl::Pair,2>;
    using Out=gl::Pair;
    const Context& c;
    const Flint& fl;
    gl::BatchCodec codec;
    gl::Basis basis;
    gl::GLClient client;
    array<gl::BigKey,2> keys;
    gl::PublicServer server;
    Large(const Context& ctx,const Flint& f,const Request&):c(ctx),fl(f),basis(c),
        client(basis),keys(client.keygen()),server(basis,keys,fl){}
    void describe(J& j)const{
        U bytes=0;
        for(const auto& key:keys)for(const auto& digit:key)bytes+=payload(digit);
        require(bytes==32*gl::len*c.L*(c.L+1),"GL key payload");
        j["mode"]=J("Switch_big");j["method"]=J("GL26 local port");
        j["poly_rank"]=num(gl::len);j["p_GL"]=num(17);j["B"]=num(gl::B);
        j["in_ct_count"]=num(2);j["out_ct_count"]=num(1);
        j["evk_bytes"]=num(bytes);j["keys_big"]=num(keys.size());
        j["orbit_rows"]=num(2*D);j["orbit_cols"]=num(2*D);j["orbit_inner"]=num(D);
        j["orbit_limb_count"]=num(c.L*2*gl::B);
        j["ciphertext_type"]=J("large_ring_pair");j["client_transform"]=J("twisted_fft_xy_direct_w");
    }
    In encode(const Dense& a,const Dense& b,U seed){
        In in;
        for(size_t z=0;z<2;++z){
            Rng rng{mix(seed^(z?UINT64_C(0x5249474854):UINT64_C(0x4c454654)))};
            unified::ExtraTimer embedding(unified::extra.encode_coeff);
            auto plain=codec.encode(z?b:a,z);
            embedding.end();unified::ExtraTimer encryption(unified::extra.encrypt_coeff);
            in[z]=client.sample(rng,&plain);
        }
        return in;
    }
    Out eval(const In& input){return server.evaluate(input[0],input[1]);}
    Dense decode(const Out& out,size_t h)const{return codec.decrypt(client,c,out,h);}
    void validate(J& j,const Ledger& ops,const Out& out)const{
        require(ops.FMM==c.L*2*gl::B*4*F(D),"GL operation ledger");
        require(out[0].size()==c.L-1&&out[1].size()==c.L-1,"GL output level");
        j["ks_big"]=num(2);j["ks_evkmac"]=num(2);
        j["ks_ring_rank"]=num(gl::len);
        v5::StreamHash hash;
        const auto sc=v5::decimal(scale_of(c))+"\n";hash.add(sc.data(),sc.size());
        for(const auto& z:out)for(const auto& v:z)hash.add(v.data(),v.size()*sizeof(U));
        j["ciphertext_sha256"]=J(hash.digest());
    }
    bool reference(const Dense& a,const Dense& b,U seed,const Out& out){
        auto in=encode(a,b,seed);
        auto old=basis.evaluate_gl(fl,in[0],in[1],keys);
        return old==out;
    }
};

// Key streams match build_panel.py, so unchanged key labels keep their data.
Keys make_keys(const Context& c,const Secret& sk,const KeyPlan& plan){
    unified::ExtraTimer duration(unified::extra.keygen);
    Keys keys;
    for(U g:plan.autos){
        Rng rng{mix(ev_seed^(2*g))};
        keys.autos.emplace(g,client_key(c,sk,raw(c,sk.full,g),false,rng));
    }
    for(U g:plan.products){
        Rng rng{mix(ev_seed^(2*g+1))};
        keys.products.emplace(g,client_key(c,sk,multiply(c,sk.full,raw(c,sk.full,g)),false,rng));
    }
    reformat(c,keys);return keys;
}
Geometry geometry(const Request& p){
    if(p.route=="U1")return Geometry(N,D,64,4,1,1);
    const size_t m=p.h==1?32:p.h==4?64:128;
    return Geometry(N,D,m,D/(2*m),2,2);
}
struct Grouped {
    using In=array<Pack,2>;
    using Out=Pack;
    const Context& c;
    Geometry g;
    Options o;
    Client client;
    KeyPlan plan;
    Keys keys;
    Engine engine;
    Grouped(const Context& ctx,const Flint& f,const Request& p):c(ctx),g(geometry(p)),
        client(c,sk_seed),plan(key_plan(c,g,o)),keys(make_keys(c,client.secret,plan)),engine(c,f,keys){
        require(g.B==p.h&&!o.prod&&o.half_key,"G2 capacity and key contract");engine.prepare(g,o,c.L);
    }
    void describe(J& j)const{
        U bytes=0;
        for(auto family:{&keys.autos,&keys.products})for(const auto& kv:*family)
            bytes+=payload(kv.second.digits);
        require(bytes==16*c.n*c.L*(c.L+1)*(g.m/2+g.k),"G2 key payload");
        j["mode"]=J("Std");j["method"]=J("Grouped dot products");
        j["poly_rank"]=num(c.n);j["B"]=num(g.B);j["m"]=num(g.m);j["k"]=num(g.k);
        j["K"]=num(g.K);j["r_pack"]=num(g.r_pack);j["d1"]=num(g.m);j["d2"]=num(g.c_in);
        j["in_ct_count"]=num(2*g.K*g.m);j["out_ct_count"]=num(g.m);
        j["evk_bytes"]=num(bytes);j["keys_G"]=num(keys.autos.size());j["keys_R"]=num(1);j["keys_P"]=num(0);
        j["orbit_rows"]=num(2*g.m);j["orbit_cols"]=num(2*g.m);j["orbit_inner"]=num(g.K*g.m);
        j["orbit_limb_count"]=num(c.L*c.n/g.m);
        j["ciphertext_type"]=J("standard_ring_pair");j["client_transform"]=J("ckks_fft");
    }
    In encode(const Dense& a,const Dense& b,U seed){
        client.times={};
        return {client.encode(a,g,true,mix(seed^UINT64_C(0x4c454654))),
                client.encode(b,g,false,mix(seed^UINT64_C(0x5249474854)))};
    }
    Out eval(const In& input){return engine.product(input[0],input[1],g,o);}
    Dense decode(const Out& out,size_t h)const{
        // Same two-prime client and diagonal gather as G2 decode_diagonals.
        Dense result(h,g.d,true);const auto order=slot_order(c.n);
        ClientFftScope scope(client.times.fft_s);
        const Read2 read(c);vector<Complex> zbuf(c.n);
        for(size_t t=0;t<g.m;++t){
            const auto& ct=out.at(t);
            auto poly=client_decrypt(c,client.secret,ct);
            decode_two(c,poly,ct.scale,client.tables,read,zbuf);
            unified::ExtraTimer duration(unified::extra.recon);
            for(size_t i=0;i<g.m;++i){
                const size_t j=(i+t)%g.m,origin=t>g.m/2?j:i;
                for(size_t b=0;b<h;++b)for(size_t u=0;u<g.r_in;++u)for(size_t v=0;v<g.c_in;++v){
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
        return result;
    }
    void validate(J& j,const Ledger& ops,const Out& out)const{
        assert_counts(ops,expected(g,o,c.L));assert_keys(ops,plan);
        require(out.size()==g.m,"G2 output size");
        for(const auto& ct:out)
            require(ct.a.v.size()==c.L-1&&ct.b.v.size()==c.L-1&&ct.scale==scale_of(c),"G2 output level and scale");
        j["ks_modup"]=num(ops.MU);j["ks_evkmac"]=num(ops.MAC);j["ks_moddown"]=num(ops.MD);
        j["ks_moddown_fused"]=num(ops.Fused);j["ks_c2"]=num(ops.RS);j["ks_ring_rank"]=num(c.n);
        j["ciphertext_sha256"]=J(ciphertext_digest(out));
    }
};
struct TimingCapture {
    Capture ledger;
    TimingCapture(Ledger& ops,PanelTimes& t):ledger(ops){
        require(!panel_times,"nested timing");panel_times=&t;
    }
    ~TimingCapture(){panel_times=nullptr;}
};
template<class Path>
void measure(Path& path,const Request& p,double setup){
    const auto& c=path.c;
    const int cpu=core();
    J common=J::obj();path.describe(common);common["evk_sha256"]=J(audit29::hash(path.keys));
    common["suite"]=J("GL");common["kind"]=J("run");common["route"]=J(p.route);
    common["contract"]=J("real");common["N"]=num(c.n);common["d"]=num(D);common["h"]=num(p.h);
    common["block"]=num(p.block);common["L"]=num(c.L);common["Q"]=J::arr();
    for(size_t i=0;i<c.L;++i)common["Q"].a.push_back(num(c.nt[i].m.q));
    common["P"]=num(c.nt[c.L].m.q);common["scale_in"]=v5::real(delta);common["scale_out"]=v5::real(scale_of(c));
    common["secret_seed"]=num(sk_seed);common["key_seed"]=num(ev_seed);
    common["secret"]=J("uniform_ternary");common["error_sigma"]=v5::real(3.2L);
    common["cpu"]=num(cpu);common["pid"]=num(getpid());common["threads"]=num(1);
    common["warmups"]=num(1);common["trials"]=num(1);common["packs"]=num(1);
    common["right_preordered"]=J::boolean(true);common["ppmm_kernel"]=J("r2_fmm");
    common["server_output"]=J("packed_outputs");common["reconstruction_location"]=J("client");
    common["includes_validation"]=J::boolean(false);common["includes_input_release"]=J::boolean(true);
    common["evk_mib"]=v5::real(Real(common.at("evk_bytes").u())/1048576);
    common["setup_ms"]=v5::real(1000*setup);
    for(int rep=-1;rep<=0;++rep){
        const auto beginutc=audit29::iso();const auto totalproc=audit29::cpu();
        const U seed=202612190101ULL+p.block-(rep<0?1000:0);
        J j=common;
        j["seed"]=num(seed);j["rep"]=J::num(to_string(rep));j["warmup"]=J::boolean(rep<0);
        const double key_seconds=unified::extra.keygen;
        unified::extra={};unified::extra.keygen=key_seconds;
        const auto sample0=Clock::now();
        const auto a=input(p.h,D,true,seed,0),b=input(p.h,D,true,seed,1);
        const double sample_sec=elapsed(sample0);
        j["input_sha256"]=J(input_digest(a,b));
        const auto tref=Clock::now();
        const auto ref=oracle(a,b);
        const double ref_sec=elapsed(tref);
        const double c0=audit29::cpu();auto t=Clock::now();
        auto in=path.encode(a,b,seed);
        const double encode=elapsed(t);
        const double enc_cpu=audit29::cpu()-c0;
        j["encrypted_input_sha256"]=J(audit29::hash(in));
        const U bytes=payload(in[0])+payload(in[1]);
        const auto rank=j.at("poly_rank").u();
        require(bytes==j.at("in_ct_count").u()*16*c.L*rank,"input payload");
        j["input_bytes"]=num(bytes);
        PanelTimes times;Ledger ops;typename Path::Out out;
        meters={};v5::s12_times={};r2_fmm_counts={};
        require(cpu==core(),"thread or affinity changed before server");
        const auto before=std::clock();t=Clock::now();
        {
            TimingCapture timing(ops,times);
            out=path.eval(in);
            in=typename Path::In{};
        }
        const double server=elapsed(t);
        const double cpu_s=double(std::clock()-before)/CLOCKS_PER_SEC;
        const auto fine=meters;
        const double c1=audit29::cpu();
        t=Clock::now();
        const auto decoded=path.decode(out,p.h);
        const double decode=elapsed(t);j["client_cpu_ms"]=v5::real(1000*(enc_cpu+audit29::cpu()-c1));
        require(cpu==core(),"thread or affinity changed after server");
        require(fine.calls==j.at("orbit_limb_count").u()&&times.ppmm+times.ks<=server,"kernel count and clock");
        const auto output_bytes=payload(out);
        require(output_bytes==j.at("out_ct_count").u()*16*(c.L-1)*rank,"output payload");
        j["output_bytes"]=num(output_bytes);
        path.validate(j,ops,out);
        require(decoded.x.size()==ref.x.size(),"logical cardinality");
        size_t where=0;Real max_abs=0,max_full=0,sq=0,imag=0;
        for(size_t i=0;i<ref.x.size();++i){
            auto e=decoded.x[i]-ref.x[i];
            if(!isfinite(abs(e)))throw runtime_error("non-finite result");
            if(abs(e.real())>max_abs)where=i;
            max_abs=max(max_abs,abs(e.real()));max_full=max(max_full,abs(e));
            sq+=e.real()*e.real();imag=max(imag,abs(e.imag()));
        }
        j["max_abs_err_limit"]=v5::real(1e-6L);j["max_abs_err"]=v5::real(max_abs);
        j["rms_abs_err"]=v5::real(sqrt(sq/ref.x.size()));j["entries_checked"]=num(ref.x.size());
        j["max_complex_residual"]=v5::real(max_full);j["max_unused_imag"]=v5::real(imag);
        j["server_ms"]=v5::real(1000*server);j["server_cpu_ms"]=v5::real(1000*cpu_s);
        const auto& qmeter=unified::extra;
        j["input_sampling_ms"]=v5::real(1000*(sample_sec));
        j["reference_ms"]=v5::real(1000*(ref_sec));
        j["pack_copy_excluded_ms"]=v5::real(1000*(0));
        j["evk_setup_ms"]=v5::real(1000*(key_seconds));
        j["to_coeff_ms"]=v5::real(1000*((p.route=="GL26"?qmeter.encode_coeff-qmeter.reorder:qmeter.encode_coeff)));
        j["encryption_ms"]=v5::real(1000*(qmeter.encrypt_coeff));
        j["preorder_pack_ms"]=v5::real(1000*(encode-((p.route=="GL26"?qmeter.encode_coeff-qmeter.reorder:qmeter.encode_coeff))-qmeter.encrypt_coeff));
        j["decryption_ms"]=v5::real(1000*(qmeter.decrypt_poly));
        j["output_recon_ms"]=v5::real(1000*(qmeter.recon));
        j["from_coeff_ms"]=v5::real(1000*(decode-qmeter.recon-qmeter.decrypt_poly));
        j["tail_nested_ms"]=v5::real(1000*(qmeter.tail));
        j["up_mac_nested_ms"]=v5::real(1000*(qmeter.upmac));
        j["outer_nested_ms"]=v5::real(1000*(qmeter.outer));
        j["inner_nested_ms"]=v5::real(1000*(qmeter.inner));
        j["modup_ms"]=v5::real(1000*(v5::s12_times.mu));
        j["moddown_ms"]=v5::real(1000*(v5::s12_times.md));
        j["evkmac_ms"]=v5::real(1000*(v5::s12_times.mac));
        j["encode_ms"]=v5::real(1000*encode);j["decode_ms"]=v5::real(1000*decode);
        j["client_ms"]=v5::real(1000*(encode+decode));j["e2e_ms"]=v5::real(1000*(encode+server+decode));
        j["gemm_ms"]=v5::real(1000*fine.gemm);j["ppmm_ms"]=v5::real(1000*times.ppmm);
        j["ks_ms"]=v5::real(1000*times.ks);j["server_other_ms"]=v5::real(1000*(server-times.ppmm-times.ks));
        j["ppmm_ops"]=num(ops.FMM);j["peak_rss_mib"]=v5::real(Real(peak_kib())/1024);
        j["peak_RSS_MiB"]=j.at("peak_rss_mib");
        bool parity=true;
        if constexpr(is_same_v<Path,Large>){
            if(p.block==0&&p.h==4&&rep==0){
                t=Clock::now();parity=path.reference(a,b,seed,out);
                j["parity_check_ms"]=v5::real(1000*elapsed(t));
                j["coefficient_path_equal"]=J::boolean(parity);
            }
        }
        const bool pass=max_full<=1e-6L&&parity;
        j["gate_pass"]=J::boolean(pass);
        audit29::worst(j,where,D);audit29::timing(j,beginutc,totalproc);
        if constexpr(!is_same_v<Path,Large>){j["NTT"]=num(ops.NTT);j["iNTT"]=num(ops.iNTT);j["fft_ms"]=v5::real(1000*path.client.times.fft_s);j["prng_ms"]=v5::real(1000*path.client.times.prng_s);j["enc_ntt_ms"]=v5::real(1000*path.client.times.enc_ntt_s);}
        cout<<pj::dump(j)<<endl;
        require(pass,"accuracy gate or coefficient route parity failed; metrics emitted");
    }
}
} // namespace

int main(int argc,char** argv){
    using namespace std;
    using namespace r2;
    try{
        require(argc==4,"gl_pair {GL26|U|U1} H BLOCK");
        const Request p{argv[1],number(argv[2]),number(argv[3])};
        require(p.route=="GL26"||p.route=="U"||(p.route=="U1"&&p.h==1),"unknown route or unsupported U1 point");
        require(p.h==1||p.h==4||p.h==16,"h must be 1, 4 or 16");
        omp_set_dynamic(0);omp_set_num_threads(1);omp_set_max_active_levels(1);
        core();backend_mode();Flint fl(flint_path);
        const auto start=Clock::now();
        Context c(N,{60,40,40},60);
        const U primes[]={1152921504559562753ULL,1099507384321ULL,1099502370817ULL,1152921504592429057ULL};
        for(size_t l=0;l<=c.L;++l)
            require(c.nt[l].m.q==primes[l]&&(primes[l]-1)%(17*2*N)==0,"common primes");
        if(p.route=="GL26"){Large path(c,fl,p);measure(path,p,elapsed(start));}
        else {Grouped path(c,fl,p);measure(path,p,elapsed(start));}
        return 0;
    }catch(const exception& e){
        cerr<<"gl_pair failed: "<<e.what()<<endl;return 1;
    }
}
