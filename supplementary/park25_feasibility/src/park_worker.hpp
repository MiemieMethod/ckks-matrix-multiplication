// Costly full Park25 control. Retain progress from incomplete experiments.
void park_worker(const Flint& fl,const Args& args){
    using v5::num;
    const size_t N=args.number("--N",0),d=args.number("--d",0),h=args.number("--h",0);
    const size_t block=args.number("--block",0);const bool re=args.text("--contract","complex")=="real";
    const size_t w=re?d:2*d,u=h*w,t=Table4Park::tile(u);
    const size_t estimate=Table4Park::bytes(N,d,re,h);
    const bool test=args.text("--variant","standard")=="preflight";
    require((test?(N==1024&&d==16&&h==2):(N==8192||N==32768))&&h>=1&&u<=N&&args.number("--warmups",1)==1&&args.number("--trials",1)==1,"Park shape");
    const auto setup0=Clock::now();park_log("setup",estimate>>20,0);
    Table4Park g(fl,N,d,re);
    for(size_t l=0;l<g.c.L;++l)g.engine->matrix(t,1,g.c.nt[l].m.q);
    const double setup=elapsed(setup0);
    park_log("key_digest");
    J meta=J::obj();
    meta["suite"]=J("Park");meta["kind"]=J("run");meta["route"]=J("Park25");
    meta["preflight_only"]=J::boolean(test);
    meta["method"]=J(re?"Park25-diagonal":"Park25-realified");meta["contract"]=J(re?"real":"complex");
    meta["N"]=num(N);meta["d"]=num(d);meta["h"]=num(h);meta["B"]=num(N/w);
    meta["block"]=num(block);meta["L"]=num(3);meta["Q"]=J::arr();
    for(size_t l=0;l<g.c.L;++l)meta["Q"].a.push_back(num(g.c.nt[l].m.q));
    meta["P"]=num(g.c.nt[3].m.q);
    meta["scale_in"]=v5::real(delta);meta["scale_out"]=v5::real(delta*delta/g.c.nt[2].m.q);
    meta["secret_seed"]=num(202612130001ULL);meta["key_seed"]=num(202612130002ULL);
    meta["secret"]=J("uniform_ternary");meta["error_sigma"]=v5::real(3.2L);
    meta["cpu"]=num(sched_getcpu());meta["pid"]=num(getpid());meta["threads"]=num(omp_get_max_threads());
    meta["warmups"]=num(1);meta["trials"]=num(1);meta["packs"]=num(1);
    meta["right_preordered"]=J::boolean(true);meta["right_mapping"]=J("diagonal_blocks_right_row");
    meta["ppmm_kernel"]=J("r2_fmm");meta["server_output"]=J("coefficient_columns");
    meta["reconstruction_location"]=J("client");meta["includes_validation"]=J::boolean(false);
    meta["includes_input_release"]=J::boolean(true);
    meta["orbit_rows"]=num(2*t);meta["orbit_inner"]=num(t);meta["orbit_cols"]=num(2*t);
    meta["tile"]=num(t);meta["hw"]=num(u);meta["w"]=num(w);meta["CMT_count"]=num(2);meta["estimated_bytes"]=num(estimate);
    const U calls=3*(N/t)*(N/t)*(u/t);
    meta["orbit_limb_count"]=num(calls);
    meta["in_ct_count"]=num(2*u);meta["out_ct_count"]=num(N);meta["level_out"]=num(2);
    meta["input_bytes"]=num(32*u*N*3);meta["output_bytes"]=num(16*N*N*2);
    meta["poly_rank"]=num(N);meta["ks_ring_rank"]=num(N);
    meta["mode"]=J("Std");meta["key_residency"]=J("layout");
    U bytes=0;
    for(const auto* bank:{&g.keys.autos,&g.keys.products})for(const auto& kv:*bank)
        for(const auto& digit:kv.second.digits)for(const auto* p:{&digit.b,&digit.a})
            for(const auto& limb:p->v)bytes+=limb.size()*sizeof(U);
    require(bytes==16*3*4*N*N,"Park evaluation keys");
    meta["keys_G"]=num(N-1);meta["keys_R"]=num(1);meta["keys_P"]=num(0);
    meta["evk_bytes"]=num(bytes);meta["evk_mib"]=v5::real(Real(bytes)/1048576);
    meta["evk_sha256"]=J(audit29::hash(g.keys));meta["setup_ms"]=v5::real(1000*setup);
    meta["evk_setup_ms"]=v5::real(1000*extra.keygen);
    park_log("setup_complete");
    for(int rep=-1;rep<=0;++rep){
        park_log(rep<0?"warmup":"formal");
        const auto beginutc=audit29::iso();const auto totalproc=audit29::cpu();
        const U seed=U(INT64_C(202612190101)+block+rep*1000);
        J j=meta;j["seed"]=num(seed);j["rep"]=J::num(std::to_string(rep));j["warmup"]=J::boolean(rep<0);
        extra={};const auto sample0=Clock::now();
        const auto a=input(h,d,re,seed,0),b=input(h,d,re,seed,1);
        j["input_sampling_ms"]=v5::real(1000*elapsed(sample0));j["pack_copy_excluded_ms"]=v5::real(0);
        j["input_sha256"]=J(input_digest(a,b));
        auto tm=Clock::now();const auto ref=oracle(a,b);
        j["reference_ms"]=v5::real(1000*elapsed(tm));park_log("encode");
        g.client.times={};
        const double c0=audit29::cpu();tm=Clock::now();
        auto left=g.encode(a,true,mix(seed^UINT64_C(0x5041524b41)));
        auto right=g.encode(b,false,mix(seed^UINT64_C(0x5041524b42)));
        const double encode=elapsed(tm),encpu=audit29::cpu()-c0;
        park_log("input_digest");j["encrypted_input_sha256"]=J(audit29::hash(left,right));
        const auto hw=tl_hw;
        Ledger actual;PanelTimes phases;meters={};v5::s12_times={};
        const double s0=audit29::cpu();tm=Clock::now();
        Pack out;
        {
            Capture cap(actual);panel_times=&phases;
            out=g.evaluate(std::move(left),std::move(right),t);
            panel_times=nullptr;
        }
        const double server=elapsed(tm),cpu=audit29::cpu()-s0;
        park_log("server_complete");
        require(tl_hw.flint_gemm_calls-hw.flint_gemm_calls==calls&&actual.FMM==calls*4*F(t)&&
                tl_hw.rescale_count-hw.rescale_count==N,"Park FMM or rescale ledger");
        Ledger want;want.FMM=calls*4*F(t);want.Partial=4*3*(u+N);
        want.MU=want.MAC=3*N-2;want.Fused=2*N;want.MD=4*N-4;want.RS=N;
        want.NTT=9*want.MU+3*want.MD+4*N;want.iNTT=3*want.MU+want.MD+want.Fused+2*N;
        assert_counts(actual,want);assert_keys(actual,sinc_key_plan(g.c,N));
        j["ppmm_ops"]=num(actual.FMM);j["counters"]=ledger_json(actual);
        j["ks_evkmac"]=num(actual.MAC);j["ks_modup"]=num(actual.MU);j["ks_moddown"]=num(actual.MD);
        j["ks_moddown_fused"]=num(actual.Fused);j["ks_c2"]=num(actual.RS);
        j["ciphertext_sha256"]=J(audit29::hash(out));
        park_log("decode");const double c1=audit29::cpu();tm=Clock::now();
        const auto decoded=g.decode(out,h);
        const double decode=elapsed(tm),decpu=audit29::cpu()-c1;
        size_t where=0,view=0;Real maximum=0,square=0,primary=0,secondary=0;
        require(decoded.size()==(re?1:2),"Park output views");
        for(size_t q=0;q<decoded.size();++q){
            require(decoded[q].x.size()==ref.x.size(),"Park checked length");
            for(size_t i=0;i<ref.x.size();++i){
                const Real err=std::abs(decoded[q].x[i]-ref.x[i]);
                require(std::isfinite(err),"nonfinite Park error");
                if(err>maximum){maximum=err;where=i;view=q;}
                if(q)secondary=std::max(secondary,err);else primary=std::max(primary,err);
                square+=err*err;
            }
        }
        audit29::worst(j,where,d);
        j["worst_view"]=num(view);j["views_checked"]=num(decoded.size());
        j["primary_view_max"]=v5::real(primary);if(!re)j["secondary_view_max"]=v5::real(secondary);
        j["entries_checked"]=num(ref.x.size());j["max_abs_err"]=v5::real(maximum);
        j["rms_abs_err"]=v5::real(std::sqrt(square/(ref.x.size()*decoded.size())));
        j["max_abs_err_limit"]=v5::real(1e-6L);j["gate_pass"]=J::boolean(maximum<=1e-6L);
        j["encode_ms"]=v5::real(1000*encode);j["decode_ms"]=v5::real(1000*decode);
        j["client_ms"]=v5::real(1000*(encode+decode));j["server_ms"]=v5::real(1000*server);
        j["server_cpu_ms"]=v5::real(1000*cpu);j["client_cpu_ms"]=v5::real(1000*(encpu+decpu));
        j["fft_ms"]=v5::real(1000*g.client.times.fft_s);j["prng_ms"]=v5::real(1000*g.client.times.prng_s);
        j["enc_ntt_ms"]=v5::real(1000*g.client.times.enc_ntt_s);
        j["encode_cpu_ms"]=v5::real(1000*encpu);j["decode_cpu_ms"]=v5::real(1000*decpu);
        j["e2e_ms"]=v5::real(1000*(encode+decode+server));
        j["ppmm_ms"]=v5::real(1000*g.seconds_ppmm);j["ks_ms"]=v5::real(1000*phases.ks);
        j["server_other_ms"]=v5::real(1000*(server-g.seconds_ppmm-phases.ks));
        j["gemm_ms"]=v5::real(1000*meters.gemm);
        j["to_coeff_ms"]=v5::real(1000*(encode-extra.encrypt_coeff));
        j["preorder_pack_ms"]=v5::real(0);j["preorder_note"]=J("included in diagonal coefficient encoding");
        j["encryption_ms"]=v5::real(1000*extra.encrypt_coeff);j["decryption_ms"]=v5::real(1000*extra.decrypt_poly);
        j["output_recon_ms"]=v5::real(1000*extra.recon);j["from_coeff_ms"]=v5::real(1000*(decode-extra.decrypt_poly-extra.recon));
        j["CMT_nested_ms"]=v5::real(1000*extra.cmt);j["subring_ms"]=v5::real(1000*extra.subring);
        j["modup_ms"]=v5::real(1000*v5::s12_times.mu);j["evkmac_ms"]=v5::real(1000*v5::s12_times.mac);
        j["moddown_ms"]=v5::real(1000*v5::s12_times.md);j["tail_nested_ms"]=v5::real(1000*extra.tail);
        audit29::timing(j,beginutc,totalproc);emit(j);
        park_log("validated");
        require(maximum<=1e-6L,"Park precision gate; observation retained");
    }
}
