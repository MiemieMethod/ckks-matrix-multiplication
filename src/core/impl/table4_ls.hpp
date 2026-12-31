#pragma once
#include "r2_baselines.hpp"

namespace r2 {
// Keep the archived Context constructor (and its checksum) intact. For a
// GL pair rebuild all modulus-dependent tables before creating the client.
inline Context table4_context(size_t N,const Vec& primes) {
    Context c(N,{60,40,40},60);
    if(primes.empty())return c;
    require(primes.size()==4 && primes[3]>primes[0] && primes[0]>primes[1] &&
            primes[1]>primes[2],"paired chain order");
    c.nt.clear();
    for(U q:primes)c.nt.emplace_back(N,q);
    for(size_t i=0;i<c.L;++i) {
        const auto& m=c.nt[i].m;
        auto inverse=[&](U x){return m.in(powmod(x%m.q,m.q-2,m.q));};
        c.inv_p_mont[i]=inverse(primes.back());
        for(size_t j=i+1;j<c.L;++j)c.inv_q_mont[j][i]=inverse(primes[j]);
    }
    return c;
}
// One pack in every Table 4 invocation of these methods.  Use X for the
// preordered LHJ slot layout (the full-width special case of U), and Y for
// SinC with encrypted right rows.  The caller supplies the same logical
// matrices and independently computed reference to every method.
struct Table4LS {
    const Geometry g;
    Context c;
    Client client;
    const Options options{};  // Std, half-key scatter, final rescale
    KeyPlan plan;
    Keys keys;
    std::unique_ptr<Engine> engine;
    std::unique_ptr<SincRunner> sinc;

    Table4LS(const Flint& fl,const Geometry& geometry,bool use_sinc,const Vec& primes={})
        :g(geometry),c(table4_context(g.N,primes)),client(c,202612130001ULL) {
        require(!use_sinc || (g.m==g.d && g.k==1 && g.K==1 && g.r_pack==1),
                "Table 4 SinC expects one full-width slot or subring channel");
        plan=use_sinc?sinc_key_plan(c,g.d):key_plan(c,g,options);
        keys=client_keys(c,client.secret,plan,false,202612130002ULL);
        reformat(c,keys);
        engine=std::make_unique<Engine>(c,fl,keys);
        if(use_sinc) {
            sinc=std::make_unique<SincRunner>(*engine);
            sinc->sub_tables(c.n/g.d);
            engine->workspace(c.L);
            for(size_t l=0;l<c.L;++l)engine->matrix(g.d,1,c.nt[l].m.q);
        } else {
            engine->prepare(g,options,c.L);
        }
    }
    // References inside Client, Engine and SincRunner depend on this address.
    Table4LS(const Table4LS&)=delete;
    Table4LS& operator=(const Table4LS&)=delete;

    std::pair<double,Real> run(const Dense& a,const Dense& b,const Dense& ref,U seed) {
        require(a.batches>0 && a.batches<=g.B && (g.r_pack==1 || a.real),
                "Table 4 demand exceeds capacity or conflicts with packing");
        for(const Dense* p:{&a,&b,&ref})
            require(p->d==g.d && p->batches==a.batches && p->real==a.real &&
                    p->x.size()==a.batches*g.d*g.d,"Table 4 matrix shape");
        const U sa=mix(seed^UINT64_C(0x4c454654)),sb=mix(seed^UINT64_C(0x5249474854));
        const auto left=sinc?sinc->encode_complex(client,a,g.d,false,sa)
                            :client.encode(a,g,true,sa);
        const auto right=sinc?sinc->encode_complex(client,b,g.d,true,sb)
                             :client.encode(b,g,false,sb);
        require(left.size()==g.m*g.K && right.size()==left.size(),"Table 4 input count");

        Ledger actual;
        Pack out;
        meters={};
        v5::s12_times={};
        const auto start=Clock::now();
        {
            Capture capture(actual);
            out=sinc?sinc->eval_complex(left,right,g.d,true)
                    :engine->product(left,right,g,options);
        }
        const double seconds=elapsed(start);
        assert_counts(actual,sinc?baseline_ledger(c,g,"Y",false):expected(g,options,c.L));
        assert_keys(actual,plan);
        require(g.m==1 || meters.calls==c.L*c.n/g.m,"Table 4 orbit count");
        require(out.size()==g.m,"Table 4 output count");
        for(const auto& ct:out)
            require(ct.a.v.size()==c.L-1 && ct.b.v.size()==c.L-1 &&
                    ct.scale==delta*delta/c.nt[c.L-1].m.q,"Table 4 output level or scale");
        // check() uses the complete complex discrepancy even for a one-channel
        // real baseline. With r_pack=2 it checks both real row destinations.
        const auto stats=sinc?sinc->check_complex(client,out,ref,g.d)
                             :client.check(out,ref,g,options.half_key);
        require(stats.n==ref.x.size() && std::isfinite(stats.maximum) &&
                std::isfinite(stats.squared),"Table 4 incomplete or nonfinite output");
        // The driver enforces the threshold and preserves the actual error.
        return {seconds,stats.maximum};
    }
};
} // namespace r2
