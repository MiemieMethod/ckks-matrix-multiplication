// GL26-Std. All transformations, keys, trace and switching are in table4_gl.hpp.
// Data-independent setup, reference, and all four fingerprints are out of band.
void gl_worker(const Flint& fl,const Args& args) {
    using v5::num;
    const size_t N=args.number("--N",0),d=args.number("--d",0),h=args.number("--h",0);
    const size_t block=args.number("--block",0);
    const bool real_input=args.text("--contract","complex")=="real";
    require(h>0&&h<=N/(2*d)&&args.number("--warmups",1)==1&&args.number("--trials",1)==1,"GL workload bound");
    const auto start=Clock::now();
    Table4GL g(fl,N,d,real_input);
    const double setup=elapsed(start);
    J meta=J::obj();
    meta["suite"]=J("GL-Std");meta["kind"]=J("run");meta["route"]=J("GL26-Std");
    meta["method"]=J("GL26-Std");meta["contract"]=J(real_input?"real":"complex");
    meta["N"]=num(N);meta["d"]=num(d);meta["h"]=num(h);meta["B"]=num(g.C);
    meta["block"]=num(block);meta["L"]=num(3);meta["Q"]=v5::integers(Vec(g.primes.begin(),g.primes.begin()+3));
    meta["P"]=num(g.primes.at(3));meta["M"]=num(g.basis.M);
    meta["scale_in"]=v5::real(delta);meta["scale_out"]=v5::real(delta*delta/g.primes.at(2));
    meta["secret_seed"]=num(202612130001ULL);meta["key_seed"]=num(202612130002ULL);
    meta["secret"]=J("uniform_ternary");meta["error_sigma"]=v5::real(3.2L);
    meta["cpu"]=num(sched_getcpu());meta["pid"]=num(getpid());meta["threads"]=num(omp_get_max_threads());
    meta["warmups"]=num(1);meta["trials"]=num(1);meta["packs"]=num(1);
    meta["right_preordered"]=J::boolean(true);meta["right_mapping"]=J("conjugate_transpose");
    meta["ppmm_kernel"]=J("r2_fmm");meta["server_output"]=J("packed_outputs");
    meta["reconstruction_location"]=J("client");meta["includes_validation"]=J::boolean(false);
    meta["includes_input_release"]=J::boolean(true);
    meta["orbit_rows"]=num(2*d);meta["orbit_inner"]=num(d);meta["orbit_cols"]=num(2*d);
    meta["orbit_limb_count"]=num(6*g.C);
    meta["in_ct_count"]=num(2);meta["out_ct_count"]=num(1);meta["level_out"]=num(2);
    meta["input_bytes"]=num(32*g.D*3);meta["output_bytes"]=num(16*g.D*2);
    meta["poly_rank"]=num(g.D);meta["ks_ring_rank"]=num(g.D);
    meta["keys_big"]=num(1);meta["keys_small"]=num(1);meta["ks_big"]=num(2);meta["ks_small"]=num(1);
    meta["ks_evkmac"]=num(3);meta["ks_modup"]=num(3);meta["ks_moddown"]=num(1);meta["ks_moddown_fused"]=num(2);
    meta["ks_c2"]=num(1);meta["mode"]=J("Std");meta["key_residency"]=J("layout");
    // 3 ModUps: 3 inverse + 9 forward per switch. 1 ordinary ModDown: 1 inverse + 3 forward.
    // 2 fused P/q2 divisions: 2 inverse + 2 forward for each output component.
    meta["NTT"]=num(34);meta["iNTT"]=num(14);meta["transform_rank"]=num(g.D);
    U bytes=0;
    for(const auto* k:{&g.auto_key,&g.square_key})for(const auto& digit:k->digits)
        for(const auto* p:{&digit.b,&digit.a})for(const auto& limb:p->v)bytes+=limb.size()*sizeof(U);
    require(bytes==16*3*4*(g.D+N),"GL resident keys");
    meta["evk_bytes"]=num(bytes);meta["evk_mib"]=v5::real(Real(bytes)/1048576);
    meta["evk_sha256"]=J(audit29::hash(g.auto_key,g.square_key));
    meta["setup_ms"]=v5::real(1000*setup);meta["evk_setup_ms"]=v5::real(1000*g.keygen);
    for(int rep=-1;rep<=0;++rep){
        const auto beginutc=audit29::iso();const auto totalproc=audit29::cpu();
        const bool diagnostic=args.text("--variant","standard")=="diagnostic";
        const U seed=(diagnostic&&rep<0)?202612130099ULL:U(INT64_C(202612190101)+block+rep*1000);
        J j=meta;
        j["seed"]=num(seed);j["rep"]=J::num(std::to_string(rep));j["warmup"]=J::boolean(rep<0);
        g.reorder=g.embedding_in=g.encryption=g.decryption=g.recon=g.upmac=g.down=g.tail=0;
        const auto sample0=Clock::now();const auto a=input(h,d,real_input,seed,0),b=input(h,d,real_input,seed,1);
        j["input_sampling_ms"]=v5::real(1000*elapsed(sample0));
        j["input_sha256"]=J(input_digest(a,b));
        if(diagnostic){
            static_assert(sizeof(Real)==16&&std::numeric_limits<Real>::digits==64,"diagnostic ABI");
            v5::StreamHash legacy;
            const U shape[]={a.batches,a.d,U(a.real)};legacy.add(shape,sizeof(shape));
            for(const Dense* x:{&a,&b})for(const auto& z:x->x){
                Real re=z.real(),im=z.imag();legacy.add(&re,10);legacy.add(&im,10);
            }
            j["R2_input_sha256"]=J(legacy.digest());j["diagnostic_only"]=J::boolean(true);
        }
        auto t=Clock::now();const auto ref=oracle(a,b);
        j["reference_ms"]=v5::real(1000*elapsed(t));
        const double c0=audit29::cpu();t=Clock::now();
        Rng rng{mix(seed^UINT64_C(0x474c3236))};
        Ct left=g.encrypt(a,false,g.sk,rng),right=g.encrypt(b,true,g.sk,rng);
        const double encode=elapsed(t),encpu=audit29::cpu()-c0;
        j["encrypted_input_sha256"]=J(audit29::hash(left,right));
        const U before=r2_fmm_counts.multiplications;
        const double s0=audit29::cpu();t=Clock::now();
        g.eval(left,right,g.auto_key,g.square_key);
        right=Ct{};
        const double server=elapsed(t),cpu=audit29::cpu()-s0;
        j["ppmm_ops"]=num(r2_fmm_counts.multiplications-before);
        j["ciphertext_sha256"]=J(audit29::hash(left));
        const double c1=audit29::cpu();t=Clock::now();
        const auto decoded=g.decode(left,g.sk,h);
        const double decode=elapsed(t),decpu=audit29::cpu()-c1;
        size_t where=0;Real maximum=0,square=0,maxreal=0,maximag=0;
        require(decoded.x.size()==ref.x.size(),"GL checked length");
        for(size_t i=0;i<ref.x.size();++i){
            const Complex diff=decoded.x[i]-ref.x[i];const Real err=std::abs(diff);
            require(std::isfinite(err),"non-finite GL error");
            if(err>maximum){maximum=err;where=i;}
            maxreal=std::max(maxreal,std::abs(diff.real()));maximag=std::max(maximag,std::abs(diff.imag()));square+=err*err;
        }
        audit29::worst(j,where,d);
        j["entries_checked"]=num(ref.x.size());j["max_abs_err"]=v5::real(maximum);
        j["rms_abs_err"]=v5::real(std::sqrt(square/ref.x.size()));
        j["max_re_err"]=v5::real(maxreal);j["max_im_err"]=v5::real(maximag);
        j["max_abs_err_limit"]=v5::real(1e-6L);j["gate_pass"]=J::boolean(maximum<=1e-6L);
        j["encode_ms"]=v5::real(1000*encode);j["decode_ms"]=v5::real(1000*decode);
        j["client_ms"]=v5::real(1000*(encode+decode));j["server_ms"]=v5::real(1000*server);
        j["server_cpu_ms"]=v5::real(1000*cpu);j["client_cpu_ms"]=v5::real(1000*(encpu+decpu));
        j["encode_cpu_ms"]=v5::real(1000*encpu);j["decode_cpu_ms"]=v5::real(1000*decpu);
        j["e2e_ms"]=v5::real(1000*(encode+decode+server));
        j["ppmm_ms"]=v5::real(1000*g.ppmm);j["ks_ms"]=v5::real(1000*g.ks);
        j["server_other_ms"]=v5::real(1000*(server-g.ppmm-g.ks));
        j["gemm_ms"]=v5::real(1000*g.gemm);
        j["pack_copy_excluded_ms"]=v5::real(0);
        j["preorder_pack_ms"]=v5::real(1000*g.reorder);
        j["to_coeff_ms"]=v5::real(1000*g.embedding_in);j["encryption_ms"]=v5::real(1000*g.encryption);
        j["decryption_ms"]=v5::real(1000*g.decryption);j["output_recon_ms"]=v5::real(1000*g.recon);
        j["from_coeff_ms"]=v5::real(1000*(decode-g.decryption-g.recon));
        j["up_mac_nested_ms"]=v5::real(1000*g.upmac);j["moddown_ms"]=v5::real(1000*g.down);
        j["tail_nested_ms"]=v5::real(1000*g.tail);
        j["peak_rss_mib"]=v5::real(Real(peak_kib())/1024);
        audit29::timing(j,beginutc,totalproc);
        emit(j);
        if(args.text("--variant","standard")!="diagnostic")
            require(maximum<=1e-6L,"GL-Std precision gate; observation retained");
    }
}
