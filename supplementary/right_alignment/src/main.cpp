#include "impl/r2_tree.hpp"
#include "impl/r2_baselines.hpp"
#include "impl/r2_microbench.hpp"
#include "unified_orbit.hpp"
#include <ctime>
#include "../telemetry.hpp"
#include "impl/table4_ls.hpp"
#include "impl/table4_gl.hpp"
namespace {
using namespace r2;
using pj::J;
struct Args {
    std::map<std::string,std::string> values;
    Args(int argc,char** argv) {
        int start=1;
        if(argc>1&&std::string(argv[1])=="--microbench") {
            values.emplace("--suite","Micro");++start;
        }
        require((argc-start)%2==0,"CLI requires --name value pairs");
        for(int i=start;i<argc;i+=2)require(values.emplace(argv[i],argv[i+1]).second,"duplicate CLI argument");
        const std::set<std::string> allowed{"--suite","--route","--N","--d","--m","--k","--K","--r-pack","--h","--mode","--contract","--trace","--sla-ms","--L","--shape","--variant","--pairing","--warmups","--trials","--policies","--block","--scale-bits"};
        for(const auto& kv:values)require(allowed.count(kv.first)!=0,"unknown CLI argument: "+kv.first);
    }
    std::string text(const std::string& name,const std::string& fallback)const {
        auto it=values.find(name);return it==values.end()?fallback:it->second;
    }
    size_t number(const std::string& name,size_t fallback)const {
        auto it=values.find(name);if(it==values.end())return fallback;
        size_t used=0;const auto n=std::stoull(it->second,&used);
        require(used==it->second.size()&&!it->second.empty()&&it->second[0]!='-',"invalid integer: "+name);return size_t(n);
    }
};
J ledger_json(const Ledger& x) {
    J j=J::obj();
    j["MU"]=v5::num(x.MU);j["MAC"]=v5::num(x.MAC);j["MD"]=v5::num(x.MD);
    j["Fused"]=v5::num(x.Fused);j["RS"]=v5::num(x.RS);j["NTT"]=v5::num(x.NTT);
    j["iNTT"]=v5::num(x.iNTT);j["Partial"]=v5::num(x.Partial);j["FMM"]=v5::num(x.FMM);
    j["used_galois"]=v5::integers(x.galois);j["used_product"]=v5::integers(x.products);j["used_relin"]=v5::integers(x.relin);return j;
}
void accumulate(Ledger& a,const Ledger& b) {
    a.MU+=b.MU;a.MAC+=b.MAC;a.MD+=b.MD;a.Fused+=b.Fused;a.RS+=b.RS;a.NTT+=b.NTT;a.iNTT+=b.iNTT;a.Partial+=b.Partial;a.FMM+=b.FMM;
    a.galois.insert(b.galois.begin(),b.galois.end());a.products.insert(b.products.begin(),b.products.end());a.relin.insert(b.relin.begin(),b.relin.end());
}
U peak_kib() { rusage usage{};require(getrusage(RUSAGE_SELF,&usage)==0,"getrusage");return U(usage.ru_maxrss); }
void emit(J j) {
    cpu_set_t cpus; CPU_ZERO(&cpus); require(!sched_getaffinity(0,sizeof(cpus),&cpus) && CPU_COUNT(&cpus)==1 && omp_get_max_threads()==1,"one pinned CPU and one thread");
    j["cpu"]=v5::num(sched_getcpu());j["pid"]=v5::num(getpid());
    const auto rss=v5::real(Real(peak_kib())/1024);
    j["peak_RSS_MiB"]=rss;j["peak_rss_mib"]=rss;
    std::cout<<pj::dump(j)<<std::endl;
}
Dense slice(const Dense& source,size_t first,size_t count) {
    require(first+count<=source.batches,"slice bounds");Dense out(count,source.d,source.real);
    std::copy_n(source.x.begin()+first*source.d*source.d,out.x.size(),out.x.begin());return out;
}
struct Sample {
    double encode=0,eval=0,decode=0;ClientTimes client;Ledger counts;v5::ErrorStats error;
    std::string input_sha,cipher_sha;
};
std::vector<Geometry> ladder(size_t N,size_t d,bool real) {
    const size_t a=d/8;std::vector<Geometry> g;
    const bool short_ladder=N==8192&&d==128;
    if(real) {
        if(!short_ladder)g.emplace_back(N,d,a/2,8,2,2);
        g.emplace_back(N,d,a,8,1,2);g.emplace_back(N,d,a,4,2,2);
        g.emplace_back(N,d,2*a,4,1,2);g.emplace_back(N,d,2*a,2,2,2);g.emplace_back(N,d,4*a,2,1,2);g.emplace_back(N,d,4*a,1,2,2);
    } else {
        if(!short_ladder)g.emplace_back(N,d,a,8,1,1);
        g.emplace_back(N,d,a,4,2,1);g.emplace_back(N,d,2*a,4,1,1);
        g.emplace_back(N,d,2*a,2,2,1);g.emplace_back(N,d,4*a,2,1,1);g.emplace_back(N,d,4*a,1,2,1);g.emplace_back(N,d,8*a,1,1,1);
    }
    for(size_t j=0;j<g.size();++j)require(g[j].B==(size_t(1)<<j),"capacity ladder");
    return g;
}
inline Context common_context(size_t N,size_t d) {
    if(N==8192&&d==256)return Context(N,{60,40,40},60); // original M=17 GL26 primes
    return table4_context(N,gl_primes(N,d));
}
#include "gl_worker.hpp"
struct Runner {
    bool at_server=false;KeyPlan preplan,productplan;
    const Flint& fl;const Args& args;std::string route;bool adaptive,real,rc,native,sinc,sinc_rc;
    std::unique_ptr<ChameleonPlan> tiles;
    size_t dimension=0;
    Context c;Client client;Options options;std::vector<Geometry> modes;KeyPlan plan;Keys keys;std::unique_ptr<Engine> engine;std::unique_ptr<SincRunner> sinc_runner;
    Runner(const Flint& library,const Args& a):fl(library),args(a),route(a.text("--route","U")),
        adaptive(route=="U-Adapt-C"||route=="U-Adapt-R"),real(a.text("--contract","complex")=="real"),
        rc(route=="X-RC"||route=="XP-RC"),native(route=="L"||route=="LP"),
        sinc(route=="C"||route=="Y"||route=="Chameleon"||route=="Chameleon-C"),sinc_rc(route=="Y-RC"),
        c(common_context(a.number("--N",8192),a.number("--d",64))),client(c,202612130001ULL) {
        const size_t d=args.number("--d",c.n==8192?64:c.n==16384?128:256);
        dimension=d;
        const auto suite=a.text("--suite","E1");
        require(((c.n==8192||c.n==16384)&&d==64)||((c.n==8192||c.n==32768)&&d==256)||
                ((c.n==8192||c.n==16384)&&d==128&&(suite=="Panel"||suite=="E1")),"unsupported point");
        require(args.text("--contract","complex")=="complex"||real,"input contract");
        options.prod=args.text("--mode","Std")=="Prod"||route=="XP"||route=="LP"||route=="XP-RC";
        require(args.text("--mode","Std")=="Std"||args.text("--mode","Std")=="Prod","key mode");
        options.half_key=!native&&!sinc&&!sinc_rc;
        if(route=="Chameleon"||route=="Chameleon-C") {
            require(suite=="Panel"&&!options.prod,"Chameleon requires Panel/Std");
            tiles=std::make_unique<ChameleonPlan>(c.n,d,a.number("--h",1),real,a.text("--pairing","auto"));
            modes.emplace_back(c.n,tiles->w,tiles->w,1,1,1);
        } else if(adaptive) {
            require(real==(route=="U-Adapt-R"),"adaptive contract mismatch");modes=ladder(c.n,d,real);
        } else {
            require_available_route(route);
            if(route=="U") {
                const size_t m=args.number("--m",d/8);
                const size_t k=args.number("--k",c.n==8192&&d==128&&!real?4:8);
                require(m&&m<=d&&k&&k<=c.n,"invalid m or k");
                modes.emplace_back(c.n,d,m,k,args.number("--K",(d+m*k-1)/(m*k)),args.number("--r-pack",real?2:1));
            }
            else if(rc||sinc_rc) { require(real,"RC/Y-RC needs real inputs");modes.emplace_back(c.n,d,d/2,1,2,2); }
            else modes.emplace_back(c.n,d,d,1,1,1);
        }
        if(suite=="Panel") {
            const auto v=a.text("--variant","standard");
            if(v=="flat")options.use_merged_doubling_trace=false;
            else if(v=="split")options.segmented=true;
            else if(v=="early")options.early_rescale=true;
            else require(v=="standard"||v=="copies"||v=="generic"||v=="separate"||v=="phase-off","bad variant");
        }
        if(a.text("--policies","")=="mixed"){
            require(route=="U" && !real && c.n==8192 && d==64 && modes[0].m==32 && modes[0].k==1 && a.number("--h",0)==48,"mixed point");
            modes.emplace_back(c.n,d,32,2,1,1);
            adaptive=true;
        }
        const size_t width=modes.front().m;
        if(sinc||sinc_rc) {
            plan=sinc_key_plan(c,width);
        } else {
            for(const auto& g:modes) {
                const auto p=key_plan(c,g,options);plan.autos.insert(p.autos.begin(),p.autos.end());plan.products.insert(p.products.begin(),p.products.end());
            }
        }
        ExtraTimer create_keys(extra.keygen);
        require(!adaptive&&!real&&c.n==8192&&dimension==64&&
            (route=="U"||route=="X"||route=="Y"),"C1 registered shape");
        at_server=args.text("--policies","")=="server";
        require(at_server||args.text("--policies","")=="client","C1 placement");
        productplan=plan;
        const auto& layout=modes.front();
        if(sinc)preplan.autos=plan.autos;
        else for(size_t t=1;t<layout.m;++t)
            preplan.autos.insert(sigma(c,-S(t*layout.S)));
        plan.autos.insert(preplan.autos.begin(),preplan.autos.end());
        keys=client_keys(c,client.secret,plan,false,202612130002ULL);reformat(c,keys);create_keys.end();engine=std::make_unique<Engine>(c,fl,keys);
        if(sinc||sinc_rc) {
            sinc_runner=std::make_unique<SincRunner>(*engine);
            sinc_runner->optimized=suite=="Panel" && a.text("--variant","standard")!="separate";
            sinc_runner->sub_tables(c.n/width);
            if(suite=="Panel")engine->workspace(c.L);
            for(size_t l=0;l<c.L;++l)engine->matrix(width,sinc_rc?2:1,c.nt[l].m.q);
        } else {
            for(const auto& g:modes)engine->prepare(g,options,c.L);
        }
    }
    size_t capacity()const { return args.text("--policies","")=="mixed"?32:adaptive?modes.back().B:(rc||sinc_rc)?modes[0].S:modes[0].B; }
    const Geometry& select(size_t remaining)const {
        if(!adaptive)return modes[0];
        const size_t demand=std::min(capacity(),remaining);
        for(const auto& g:modes)if(g.B>=demand)return g;
        throw std::runtime_error("adaptive capacity lookup");
    }
    Sample execute(const Dense& a,const Dense& b,U seed,Options opts) {
        require(a.batches==b.batches&&a.batches>=1,"request input count");
        Sample result;result.input_sha=input_digest(a,b);const auto ref=oracle(a,b); // outside timed spans
        client.times={};v5::StreamHash digest;
        for(size_t first=0;first<a.batches;) {
            const auto& g=select(a.batches-first);const size_t count=std::min((rc||sinc_rc)?g.S:g.B,a.batches-first);
            const auto aa=slice(a,first,count),bb=slice(b,first,count),rr=slice(ref,first,count);
            auto start=Clock::now();Pack left,right;RealBlocks blocks;
            if(rc)blocks=encode_rc(client,aa,bb,g,mix(seed^first));
            else if(sinc_rc)blocks=sinc_runner->encode_rc(client,aa,bb,g.d,mix(seed^first));
            else if(sinc) {
                left=sinc_runner->encode_complex(client,aa,g.d,false,mix(seed^first));
                right=sinc_runner->encode_complex(client,bb,g.d,route=="Y",mix(seed^first^1));
            } else {
                left=client.encode(aa,g,true,mix(seed^first));
                right=native?encode_native_right(client,bb,g,mix(seed^first^1)):client.encode(bb,g,false,mix(seed^first^1));
            }
            result.encode+=elapsed(start);Ledger actual;Pack out;std::array<Pack,2> rc_out;
            start=Clock::now();
            { Capture capture(actual);
              if(rc)for(size_t j=0;j<2;++j)rc_out[j]=engine->product(blocks.a,blocks.b[j],g,opts);
              else if(sinc_rc)rc_out=sinc_runner->eval_rc(blocks,g.d);
              else if(sinc)out=sinc_runner->eval_complex(left,right,g.d,route=="Y");
              else out=native?native_l(*engine,left,right,g,opts.prod):engine->product(left,right,g,opts);
            }
            result.eval+=elapsed(start);
            assert_counts(actual,(rc||native||sinc||sinc_rc)?baseline_ledger(c,g,route,opts.prod):expected(g,opts,c.L));
            assert_keys(actual,(sinc||sinc_rc)?plan:key_plan(c,g,opts));
            accumulate(result.counts,actual);const double decode_before=client.decrypt_seconds;
            v5::ErrorStats error;
            if(rc)error=check_rc(client,rc_out,rr,g);
            else if(sinc_rc)error=sinc_runner->check_rc(client,rc_out,rr,g.d);
            else if(sinc)error=sinc_runner->check_complex(client,out,rr,g.d);
            else error=client.check(out,rr,g,opts.half_key);
            result.decode+=client.decrypt_seconds-decode_before;result.error.n+=error.n;result.error.squared+=error.squared;result.error.maximum=std::max(result.error.maximum,error.maximum);
            result.error.relative=std::max(result.error.relative,error.relative);result.error.nearzero+=error.nearzero;
            const std::string sha=(rc||sinc_rc)?ciphertext_digest(rc_out[0])+ciphertext_digest(rc_out[1]):ciphertext_digest(out);digest.add(sha.data(),sha.size());
            first+=count;
        }
        result.client=client.times;result.cipher_sha=digest.digest();return result;
    }
};
J sample_json(const Sample& s) {
    J j=J::obj();j["input_sha256"]=J(s.input_sha);j["ciphertext_sha256"]=J(s.cipher_sha);
    j["encode_s"]=v5::real(s.encode);j["eval_s"]=v5::real(s.eval);j["decode_s"]=v5::real(s.decode);j["e2e_s"]=v5::real(s.encode+s.eval+s.decode);
    j["fft_s"]=v5::real(s.client.fft_s);j["prng_s"]=v5::real(s.client.prng_s);j["enc_ntt_s"]=v5::real(s.client.enc_ntt_s);
    j["counters"]=ledger_json(s.counts);j["error"]=s.error.json();j["gate_pass"]=J::boolean(s.error.maximum<=1e-6L);return j;
}
#include "impl/r2_panel.hpp"
struct Arrival { double at;size_t demand; };
std::vector<Arrival> trace(const std::string& name) {
    std::vector<Arrival> out;
    if(name=="T1"||name=="T2") {
        const std::vector<size_t> demand=name=="T1"?std::vector<size_t>{1,2,4,8,3,1}:std::vector<size_t>{1,2,1,8,32,4,64,1,16,3};
        for(size_t h:demand)out.push_back({0,h});
        return out;
    }
    if(name=="W-Bursty") { for(size_t b=0;b<8;++b)for(size_t j=0;j<4;++j)out.push_back({double(150*b+10*j),size_t(1)<<j});return out; }
    require(name=="W-Poisson","unknown E3 trace");Rng rng{UINT64_C(0x534c415155455545)};
    // Explicit one-based arrival convention: u_i uses mix(seed+i*golden), i>=1.
    // t0 is fixed and consumes no random variate.
    double at=0;out.push_back({0,1});
    for(size_t i=1;i<32;++i) { at-=25*std::log(double(rng.unit()));out.push_back({at,1}); }return out;
}
void replay(Runner& r,const std::string& name,size_t sla,int rep,U seed,double setup_s) {
    const auto arrivals=trace(name);size_t total=0;for(const auto& x:arrivals)total+=x.demand;
    const auto a=input(total,r.modes[0].d,r.real,seed,0),b=input(total,r.modes[0].d,r.real,seed,1);
    std::vector<size_t> end;size_t prefix=0;for(const auto& x:arrivals){prefix+=x.demand;end.push_back(prefix);}
    std::vector<double> complete(arrivals.size(),-1);double clock=0;size_t done=0,req=0,flush=0;const bool zero=name=="T1"||name=="T2";
    double server_total=0;
    while(done<total) {
        size_t count;
        if(zero) { count=arrivals[req].demand; }
        else {
            while(end[req]<=done)++req;
            clock=std::max(clock,arrivals[req].at);const double deadline=arrivals[req].at+double(sla);
            size_t last=req,available=end[req]-done;
            while(available<r.capacity()&&last+1<arrivals.size()) {
                const double next=arrivals[last+1].at;
                if(next>clock&&next>deadline)break;
                clock=std::max(clock,next);++last;available=end[last]-done;
            }
            if(available<r.capacity()&&clock<deadline)clock=deadline;
            count=std::min(available,r.capacity());
        }
        const auto sample=r.execute(slice(a,done,count),slice(b,done,count),mix(seed^done),r.options);
        const double service_ms=1000*(sample.encode+sample.eval+sample.decode);clock+=service_ms;server_total+=sample.eval;
        done+=count;
        for(size_t i=0;i<end.size();++i)if(complete[i]<0&&end[i]<=done)complete[i]=clock;
        J event=sample_json(sample);event["kind"]=J("flush");event["suite"]=J("E3");event["trace"]=J(name);event["route"]=J(r.route);event["contract"]=J(r.real?"real":"complex");event["sla_ms"]=v5::num(sla);event["rep"]=J::num(std::to_string(rep));event["flush"]=v5::num(flush++);event["batch"]=v5::num(count);event["finish_ms"]=v5::real(clock);emit(event);
        require(sample.error.maximum<=1e-6L,"E3 hard error gate; failing metrics emitted");
        if(zero)++req;
    }
    std::vector<double> latency;double sum=0;
    for(size_t i=0;i<complete.size();++i) { const double x=zero?complete[i]-(i?complete[i-1]:0):complete[i]-arrivals[i].at;latency.push_back(x);sum+=x; }
    std::sort(latency.begin(),latency.end());J summary=J::obj();summary["kind"]=J("trace_summary");summary["suite"]=J("E3");summary["trace"]=J(name);summary["rep"]=J::num(std::to_string(rep));
    summary["route"]=J(r.route);summary["mode"]=J(r.options.prod?"Prod":"Std");summary["m"]=v5::num(r.modes[0].m);summary["k"]=v5::num(r.modes[0].k);summary["K"]=v5::num(r.modes[0].K);summary["r_pack"]=v5::num(r.modes[0].r_pack);summary["B"]=v5::num(r.capacity());summary["setup_s"]=v5::real(setup_s);summary["resident_key_bytes"]=v5::num(16*r.c.n*r.c.L*(r.c.L+1)*(r.plan.autos.size()+r.plan.products.size()));summary["contract"]=J(r.real?"real":"complex");summary["sla_ms"]=v5::num(sla);summary["input_sha256"]=J(input_digest(a,b));summary["mean_latency_ms"]=v5::real(sum/complete.size());summary["p95_latency_ms"]=v5::real(latency[size_t(std::ceil(.95*latency.size()))-1]);summary["makespan_ms"]=v5::real(clock);summary["amortized_ms_matrix"]=v5::real(clock/total);summary["server_s"]=v5::real(server_total);emit(summary);
}
}
int main(int argc,char** argv) {
    try {
        Args args(argc,argv);omp_set_dynamic(0); omp_set_num_threads(1); omp_set_max_active_levels(1); backend_mode();Flint fl(flint_path);const auto suite=args.text("--suite","E1");
        const size_t bits=args.number("--scale-bits",40);
        require(bits==40||bits==44,"registered scale");
        r2::delta=std::ldexp(1.L,int(bits));
        if(args.text("--route","")=="GL26-Std"){gl_worker(fl,args);return 0;}
        if(suite=="Orbit") {
            const r2::Geometry g(args.number("--N",0),args.number("--d",0),args.number("--m",0),
                                 args.number("--k",0),args.number("--K",0),2);
            unified::require(g.m>=2,"indexed calibration shape");
            emit(measure_orbits(g,fl));return 0;
        }
        if(suite=="Micro") { run_microbench(fl,args.number("--N",8192),emit);return 0; }
        if(suite=="Panel") { run_panel(fl,args);return 0; }
        if(suite=="E4d") {
            const size_t N=args.number("--N",32768),L=args.number("--L",6);
            const auto shape=args.text("--shape","balanced");
            require(N==32768&&(shape=="balanced"||shape=="balanced_drop"||shape=="skew"),"tree request");
            require(args.number("--warmups",1)==1&&args.number("--trials",5)==5,"tree repetition count");
            constexpr U secret_seed=202612130001ULL,key_seed=202612130002ULL;
            const auto start=Clock::now();
            TreeSession tree(fl,N,L,shape=="skew",shape=="balanced_drop",true,secret_seed,key_seed);
            const double setup=elapsed(start);
            const U bytes=retained_bytes(tree.keys),rel=tree.plan.relin_level;
            require(bytes==tree.plan.bytes(N)+16*N*(L*(L+1)-rel*(rel+1)),"tree key payload");
            for(int rep=-1;rep<5;++rep) {
                const U seed=U(INT64_C(202612130101)+rep);
                const auto r=tree.run(seed,false);
                const bool gate=r.anchors.maximum<=1e-3L&&(L!=7||r.nonanchors.maximum<=1e-4L);
                J j=J::obj();j["suite"]=J(suite);j["kind"]=J("run");j["shape"]=J(shape);
                j["rep"]=J::num(std::to_string(rep));j["warmup"]=J::boolean(rep<0);
                j["warmups"]=v5::num(1);j["trials"]=v5::num(5);j["seed"]=v5::num(seed);
                j["N"]=v5::num(N);j["L"]=v5::num(L);j["d"]=v5::num(tree.g.d);j["h"]=v5::num(1);
                j["m"]=v5::num(tree.g.m);j["k"]=v5::num(tree.g.k);j["K"]=v5::num(1);j["r_pack"]=v5::num(1);
                j["contract"]=J("real");j["mode"]=J("Std");j["input_distribution"]=J("qr_orthogonal");
                j["P"]=v5::num(tree.c.nt[L].m.q);j["Q"]=J::arr();
                for(size_t i=0;i<L;++i)j["Q"].a.push_back(v5::num(tree.c.nt[i].m.q));
                j["secret_seed"]=v5::num(secret_seed);j["key_seed"]=v5::num(key_seed);
                j["secret"]=J("uniform_ternary");j["error_sigma"]=v5::real(3.2L);
                j["level_out"]=v5::num(r.output_level);j["scale_in"]=v5::real(delta);j["scale_out"]=v5::real(r.scale_out);
                j["keys"]=v5::num(r.keys);j["key_bytes"]=v5::num(r.key_bytes);j["full_L_key_bytes"]=v5::num(r.full_key_bytes);
                j["evk_bytes"]=v5::num(bytes);j["evk_mib"]=v5::real(Real(bytes)/1048576);
                j["setup_ms"]=v5::real(1000*setup);j["encode_ms"]=v5::real(1000*r.encode_s);
                j["server_ms"]=v5::real(1000*r.server_s);j["edge_ms"]=v5::real(1000*r.edge_s);
                j["outer_ms"]=v5::real(1000*r.outer_s);j["conversion_ms"]=v5::real(1000*(r.edge_s+r.outer_s));
                j["cleanup_ms"]=v5::real(1000*r.cleanup_s);j["decode_ms"]=v5::real(1000*r.decode_s);
                j["client_ms"]=v5::real(1000*(r.encode_s+r.decode_s));j["e2e_ms"]=v5::real(1000*(r.eval_s+r.decode_s));
                j["eval_with_client_s"]=v5::real(r.eval_s);j["decode_s"]=v5::real(r.decode_s);j["e2e_s"]=v5::real(r.eval_s+r.decode_s);
                j["ciphertext_sha256"]=J(r.digest);j["input_sha256"]=J(r.input_sha);j["counters"]=ledger_json(r.counts);
                j["entries_checked"]=v5::num(r.anchors.n);j["non_anchor_entries"]=v5::num(r.nonanchors.n);
                j["error"]=r.anchors.json();j["non_anchor_error"]=r.nonanchors.json();
                j["max_abs_err"]=v5::real(r.anchors.maximum);j["max_abs_err_limit"]=v5::real(1e-3L);
                j["non_anchor_max_abs_err"]=L==7?v5::real(r.nonanchors.maximum):J();
                j["gate_pass"]=J::boolean(gate);emit(j);
                require(gate,"E4d hard error gate; failing metrics emitted");
            }
            return 0;
        }
        require(suite=="E1"||suite=="E2"||suite=="E3"||suite=="E4a"||suite=="E4b"||suite=="E4c","suite");
        const auto setup_start=Clock::now();Runner runner(fl,args);const double setup=elapsed(setup_start);
        if(suite=="E3") {
            const size_t sla=args.number("--sla-ms",0);require(sla==0||sla==50||sla==200,"SLA domain");
            for(int rep=-1;rep<5;++rep)replay(runner,args.text("--trace","T1"),sla,rep,202612130100ULL+U(rep+1),setup);
            return 0;
        }
        for(int rep=-1;rep<5;++rep) {
            const U seed=202612130100ULL+U(rep+1);const size_t h=args.number("--h",1);
            ClientTimes input_times;
            const auto a=input(h,runner.modes[0].d,runner.real,seed,0,&input_times),b=input(h,runner.modes[0].d,runner.real,seed,1,&input_times);
            Options opts=runner.options;auto base=runner.execute(a,b,seed,opts);J j=sample_json(base);j["input_sampling_s"]=v5::real(input_times.prng_s);
            bool alt_pass=true;
            if(runner.adaptive&&h<=runner.capacity()) {
                const auto& chosen=runner.select(h);
                j["selected_m"]=v5::num(chosen.m);j["selected_k"]=v5::num(chosen.k);
                j["selected_K"]=v5::num(chosen.K);j["selected_B"]=v5::num(chosen.B);
            }
            if(suite=="E4a"||suite=="E4b") {
                require(runner.route=="U","E4 a/b requires U");
                if(suite=="E4b")opts.early_rescale=true;
                else if(args.text("--variant","flat")=="segmented")opts.segmented=true;
                else opts.use_merged_doubling_trace=false;
                const auto alt=runner.execute(a,b,seed,opts);j["alternative"]=sample_json(alt);j["eval_delta_s"]=v5::real(alt.eval-base.eval);
                if(suite=="E4a"&&!opts.segmented)require(base.cipher_sha==alt.cipher_sha,"E4a SHA-256 parity");
                alt_pass=alt.error.maximum<=1e-6L;
            }
            j["suite"]=J(suite);j["route"]=J(runner.route);j["contract"]=J(runner.real?"real":"complex");j["mode"]=J(runner.options.prod?"Prod":"Std");j["N"]=v5::num(runner.c.n);j["d"]=v5::num(runner.modes[0].d);j["m"]=v5::num(runner.modes[0].m);j["k"]=v5::num(runner.modes[0].k);j["K"]=v5::num(runner.modes[0].K);j["r_pack"]=v5::num(runner.modes[0].r_pack);j["B"]=v5::num(runner.capacity());j["keys_G"]=v5::num(runner.plan.autos.size());j["keys_P"]=v5::num(runner.plan.products.size()-1);j["keys_R"]=v5::num(1);j["rep"]=J::num(std::to_string(rep));j["warmup"]=J::boolean(rep<0);j["h"]=v5::num(h);j["setup_s"]=v5::real(setup);if(rep<0)j["cold_plus_setup_s"]=v5::real(setup+base.encode+base.eval+base.decode);j["resident_key_bytes"]=v5::num(16*runner.c.n*runner.c.L*(runner.c.L+1)*(runner.plan.autos.size()+runner.plan.products.size()));emit(j);
            if(suite!="E4b")require(alt_pass,"E4 diagnostic failed the required hard 1e-6 gate; metrics emitted");
            require(base.error.maximum<=1e-6L,"single-hop hard precision gate");
        }
        return 0;
    } catch(const std::exception& error) { std::cerr<<"R2 FAIL: "<<error.what()<<std::endl;return 1; }
}
