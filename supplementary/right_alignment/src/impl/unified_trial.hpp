// Included in the staged Panel implementation. The diagnostic variants
// change exactly one implementation choice and never enter the paper CSV.
struct UnifiedSample {
    Timings ms;
    Ledger counts;
    Real error=0,squared=0;
    std::string input_hash,output_hash,enc_hash,left_hash,right_hash;
    Ledger pre,product;
    size_t where=0,checked=0;
};

void one_pack(Runner& r,const Geometry& g,const Dense& a,const Dense& b,
              U seed,const std::string& variant,UnifiedSample& sample,v5::StreamHash& hash) {
    const auto h=a.batches,d=r.dimension;
    auto ref_t=Clock::now();const auto ref=oracle(a,b);sample.ms["reference_ms"]+=1000*elapsed(ref_t);
    const bool rows=r.route=="Y"||r.route=="Chameleon";
    const bool blocks=r.rc||r.sinc_rc;
    const U sa=mix(seed^UINT64_C(0x4c454654)),sb=mix(seed^UINT64_C(0x5249474854));
    r.client.times={};extra={};
    RealBlocks in;
    std::array<Pack,2> out;
    const double client_cpu0=audit29::cpu();auto start=Clock::now();
    if(r.tiles) {
        in.a=r.sinc_runner->encode_adaptive(r.client,a,*r.tiles,true,false,sa);
        in.b[0]=r.sinc_runner->encode_adaptive(r.client,b,*r.tiles,false,rows,sb);
    } else if(r.rc)in=encode_rc(r.client,a,b,g,sa);
    else if(r.sinc_rc)in=r.sinc_runner->encode_rc(r.client,a,b,d,sa);
    else if(r.sinc) {
        in.a=r.sinc_runner->encode_complex(r.client,a,d,false,sa);
        in.b[0]=r.sinc_runner->encode_complex(r.client,b,d,rows&&!r.at_server,sb);
    } else {
        in.a=r.client.encode(a,g,true,sa);
        in.b[0]=r.native?encode_native_right(r.client,b,g,sb):r.client.encode(b,g,false,sb,r.at_server);
    }
    const double encode=elapsed(start);
    const double encode_cpu=audit29::cpu()-client_cpu0;
    const auto enc_start=Clock::now();
    sample.left_hash=audit29::hash(in.a);sample.right_hash=audit29::hash(in.b);
    sample.enc_hash+=audit29::hash(in.a,in.b);sample.ms["enc_hash_ms"]+=1000*elapsed(enc_start);
    const auto enc_fft=r.client.times.fft_s;
    require(in.a.size()==g.m*g.K && in.b[0].size()==in.a.size() &&
            in.b[1].size()==(blocks?in.a.size():0),"input cardinality");
    PanelTimes times;
    Ledger actual;
    meters={};v5::s12_times={};
    const bool copy=variant=="copies";
    double alignment=0;
    const auto cpu_start=std::clock();
    start=Clock::now();
    {
        if(r.at_server){
            const auto shiftstart=Clock::now();
            {
                PanelCapture prespan(sample.pre,times);
                if(r.sinc)in.b[0]=r.sinc_runner->cmt(std::move(in.b[0]));
                else for(size_t a=0;a<g.K;++a)for(size_t t=1;t<g.m;++t){
                    auto& x=in.b[0][a*g.m+t];x=r.engine->rotate(x,-S(t*g.S));
                }
            }
            alignment=elapsed(shiftstart);
        }
        PanelCapture capture(actual,times);
        if(variant=="phase-off")panel_times=nullptr;
        if(r.sinc_rc)out=r.sinc_runner->eval_rc(copy?RealBlocks(in):std::move(in),d);
        else if(r.sinc)out[0]=r.sinc_runner->eval_complex(
            copy?Pack(in.a):std::move(in.a),copy?Pack(in.b[0]):std::move(in.b[0]),g.m,rows);
        else if(r.native)out[0]=native_l(*r.engine,in.a,copy?Pack(in.b[0]):std::move(in.b[0]),g,false);
        else for(size_t j=0;j<(blocks?2u:1u);++j)
            out[j]=r.engine->product(in.a,in.b[j],g,r.options);
        // The server owns and releases both operands on every route.
        in=RealBlocks{};
    }
    const double server=elapsed(start);
    const double cpu=double(std::clock()-cpu_start)/CLOCKS_PER_SEC;
    const auto fine=meters;const double client_cpu1=audit29::cpu();
    double recon=0;
    start=Clock::now();
    const Dense decoded=[&]() {
        if(r.tiles)return r.sinc_runner->decode_adaptive(r.client,out[0],*r.tiles,recon);
        if(r.sinc)return r.sinc_runner->decode_complex(r.client,out[0],h,d,recon);
        if(r.sinc_rc)return r.sinc_runner->decode_rc(r.client,out,h,d,recon);
        if(variant=="generic")return legacy_diagonals(r,g,h,out,recon);
        return decode_diagonals(r,g,h,out,recon);
    }();
    const double decode=elapsed(start);const double decode_cpu=audit29::cpu()-client_cpu1;
    require(out[0].size()==g.m && out[1].size()==(blocks?g.m:0),"output cardinality");
    for(const auto& pack:out)for(const auto& x:pack)
        require(x.b.v.size()==r.c.L-1&&x.a.v.size()==r.c.L-1&&
                x.scale==delta*delta/r.c.nt[r.c.L-1].m.q,"output limbs or scale");
    const auto route=r.tiles?(rows?"Y":"C"):r.route;
    const bool base=r.rc||r.sinc_rc||r.sinc||r.native;
    assert_counts(actual,base?baseline_ledger(r.c,g,route,false):expected(g,r.options,r.c.L));
    assert_keys(actual,r.productplan);
    sample.product=actual;
    const U extra_ops=r.at_server?g.K*(g.m-1):0;
    Ledger pre_expected;
    pre_expected.MAC=pre_expected.MU=extra_ops;pre_expected.MD=2*extra_ops;
    pre_expected.NTT=(r.c.L*r.c.L+2*r.c.L)*extra_ops;
    pre_expected.iNTT=(r.c.L+2)*extra_ops;
    assert_counts(sample.pre,pre_expected);
    if(r.at_server)assert_keys(sample.pre,r.preplan);
    accumulate(sample.counts,sample.pre);
    sample.ms["alignment_ms"]=1000*alignment;
    accumulate(sample.counts,actual);
    require(g.m==1||fine.calls==(blocks?2:1)*r.c.L*r.c.n/g.m,"orbit count");
    require(times.ppmm+times.ks<=server&&recon<=decode,"overlapping phase timers");
    require(decoded.x.size()==ref.x.size(),"dense cardinality");
    for(size_t i=0;i<ref.x.size();++i) {
        const Real err=std::abs(decoded.x[i]-ref.x[i]);
        require(std::isfinite(err),"non-finite output error");
        if(err>sample.error)sample.where=sample.checked+i;
        sample.error=std::max(sample.error,err);
        sample.squared+=err*err;
    }
    sample.checked+=ref.x.size();
    for(const auto& pack:out)if(!pack.empty()) {
        const auto digest=ciphertext_digest(pack);
        hash.add(digest.data(),digest.size());
    }
    const auto& client=r.client.times;
    // Preorder includes array allocation and interleaving. It is the disjoint
    // residual of client input preparation. FFT and PRNG remain nested meters.
    const Timings spans={{"preorder_pack_ms",encode-extra.encode_coeff-extra.encrypt_coeff},
        {"to_coeff_ms",extra.encode_coeff},{"encryption_ms",extra.encrypt_coeff},
        {"decryption_ms",extra.decrypt_poly},{"from_coeff_ms",decode-extra.decrypt_poly-recon},
        {"outer_post_ms",extra.outer},{"inner_post_ms",extra.inner},{"tail_nested_ms",extra.tail},
        {"CMT_nested_ms",extra.cmt},{"subring_ms",extra.subring},{"client_cpu_ms",encode_cpu+decode_cpu},{"encode_cpu_ms",encode_cpu},{"decode_cpu_ms",decode_cpu},{"encode_fft_ms",enc_fft},{"decode_fft_ms",client.fft_s-enc_fft},{"encode_ms",encode},{"decode_ms",decode},{"server_ms",server},
        {"server_cpu_ms",cpu},{"client_ms",encode+decode},{"e2e_ms",encode+server+decode},
        {"output_recon_ms",recon},{"ppmm_ms",times.ppmm},{"ks_ms",times.ks},
        {"server_other_ms",server-times.ppmm-times.ks},{"gemm_ms",fine.gemm},
        {"modup_ms",v5::s12_times.mu},{"evkmac_ms",v5::s12_times.mac},
        {"moddown_ms",v5::s12_times.md},{"c2_ms",fine.rescale},
        {"fft_ms",client.fft_s},{"prng_ms",client.prng_s},{"enc_ntt_ms",client.enc_ntt_s}};
    for(const auto& kv:spans)sample.ms[kv.first]+=1000*kv.second;
}

// Preserve the same cleartext fingerprint across pack boundaries. All
// G3 jobs allow a partial last pack and different final geometry.
UnifiedSample panel_trial(Runner& r,const Geometry& g,size_t h,U seed) {
    UnifiedSample result;
    auto tp=Clock::now();const auto a=input(h,r.dimension,r.real,seed,0),b=input(h,r.dimension,r.real,seed,1);
    result.ms["input_sampling_ms"]=1000*elapsed(tp);result.ms["pack_copy_excluded_ms"]=0;
    result.input_hash=input_digest(a,b);
    const auto variant=r.args.text("--variant","standard");
    v5::StreamHash hash;
    if(h<=r.capacity())one_pack(r,g,a,b,seed,variant,result,hash);
    else {
        const size_t count=r.capacity();
        for(size_t i=0;i<h;i+=count) {
            const size_t take=std::min(count,h-i);
            const auto& chosen=(i>0 && r.args.text("--policies","")=="mixed") ? r.modes.at(1) : g;
            require(take<=chosen.B,"pack occupancy");
            tp=Clock::now();const auto sa=slice(a,i,take),sb=slice(b,i,take);
            result.ms["pack_copy_excluded_ms"]+=1000*elapsed(tp);
            one_pack(r,chosen,sa,sb,mix(seed^mix(i)),variant,result,hash);
        }
    }
    result.output_hash=hash.digest();
    require(result.checked==h*r.dimension*r.dimension,"complete dense validation");
    result.enc_hash=sha256_bytes(std::vector<uint8_t>(result.enc_hash.begin(),result.enc_hash.end()));return result;
}
