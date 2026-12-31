#include "impl/r2_tree.hpp"
#include "impl/r2_baselines.hpp"
namespace {
using namespace r2;
size_t passed=0;
void pass(const std::string& name) { ++passed;std::cout<<"PASS "<<name<<std::endl; }
void fmm_tests(const Flint& fl) {
    Context c(1024,{60,40,40},60);Rng rng{731};
    for(size_t m:std::vector<size_t>{1,2,4,8,16,32,64,128,256})for(size_t K:std::vector<size_t>{1,2,3,4}) {
        const auto& mod=c.nt[0].m;FlintScratch mm(fl,2*m,K*m,2*m,mod.q);
        FlintMatrix standard_b(fl,K*m,2*m,mod.q),ref(fl,2*m,2*m,mod.q);
        for(int adversarial=0;adversarial<2;++adversarial) {
            for(size_t i=0;i<2*m;++i)for(size_t j=0;j<K*m;++j)
                mm.a.at(i,j)=adversarial?mod.q-1:rng.uniform(mod.q);
            for(size_t i=0;i<K*m;++i)for(size_t j=0;j<2*m;++j) {
                const U x=adversarial?mod.q-1:rng.uniform(mod.q);
                mm.b.at(i,j)=x;standard_b.at(i,j)=mod.out(x);
            }
            r2_fmm_counts={};r2_fmm(mm.c.a,mm.a.a,mm.b.a,mod);
            fl.mul(ref.a,mm.a.a,standard_b.a);
            for(size_t i=0;i<2*m;++i)for(size_t j=0;j<2*m;++j)
                require(mm.c.at(i,j)==ref.at(i,j),"Winograd/classical FLINT mismatch");
            require(r2_fmm_counts.multiplications==(K/2)*F(2*m)+(K%2)*4*F(m),"actual FMM multiply count");
            if(m==32&&K==1)require(r2_fmm_counts.additions==44*16*16,"shared Winograd 44*w_half^2");
        }
    }
    const auto& mod=c.nt[0].m;std::array<Vec,4> a;for(auto& x:a)x.resize(64);
    for(auto& x:a)for(U& y:x)y=rng.uniform(mod.q);
    r2_fmm_counts={};const auto got=r2_karatsuba(a[0].data(),a[1].data(),a[2].data(),a[3].data(),64,mod);
    std::array<U,3> want{};
    for(size_t j=0;j<64;++j) {
        want[0]=mod.add(want[0],mod.mul(a[0][j],a[2][j]));
        want[1]=mod.add(want[1],mod.add(mod.mul(a[0][j],a[3][j]),mod.mul(a[1][j],a[2][j])));
        want[2]=mod.add(want[2],mod.mul(a[1][j],a[3][j]));
    }
    require(got==want&&r2_fmm_counts.multiplications==192,"same-secret Karatsuba oracle");
    pass("FMM shapes, adversarial residues, 44-add schedule, Karatsuba");
}
void redc_tests() {
    Context c(1024,{60,40,40,40,40,40,40},60);Client cl(c,88);KeyPlan p;
    const U g=sigma(c,1);p.autos.insert(g);Keys keys=client_keys(c,cl.secret,p,false,99);reformat(c,keys);
    Evaluator ev{c,keys};Rng rng{31};
    for(size_t ell=2;ell<=7;++ell) {
        S12Workspace ws(ev,ell);Poly x=random_poly(c,rng,ell),y=random_poly(c,rng,ell);
        ws.modup(x);ws.modup_second(y);
        v5::reduce_three=false;ws.mac(ws.B,ws.A,keys.autos.at(g),g);
        ws.digits.swap(ws.digits2);ws.mac(ws.Btmp,ws.Atmp,keys.autos.at(g),g);ws.digits.swap(ws.digits2);
        const std::array<Poly,4> ref{ws.B,ws.A,ws.Btmp,ws.Atmp};
        ws.clear(ws.B);ws.clear(ws.A);ws.clear(ws.Btmp);ws.clear(ws.Atmp);
        ws.mac_pair(ws.B,ws.A,ws.Btmp,ws.Atmp,keys.autos.at(g),g);
        require(ws.B.v==ref[0].v&&ws.A.v==ref[1].v&&ws.Btmp.v==ref[2].v&&ws.Atmp.v==ref[3].v,"shared MAC exact parity");
        ws.clear(ws.B);ws.clear(ws.A);v5::reduce_three=true;ws.mac(ws.B,ws.A,keys.autos.at(g),g);
        require(ws.B.v==ref[0].v&&ws.A.v==ref[1].v,"segmented REDC exact parity");
    }
    pass("ell=2..7 REDC and shared-key MAC exact parity");
}
void product_test(const Flint& fl,const Geometry& g,bool prod,bool merge_test) {
    Context c(g.N,{60,40,40},60);Client cl(c,91);Options options;options.prod=prod;
    const auto plan=key_plan(c,g,options);Keys keys=client_keys(c,cl.secret,plan,false,37);reformat(c,keys);
    require(plan.autos.size()==g.m/2+g.k-1&&plan.products.size()==1+(prod?g.m/2:0),"Half-Key exact typed key counts");
    Engine e(c,fl,keys);e.prepare(g,options,c.L);
    auto a=input(1,g.d,g.r_pack==2,112,0),b=input(1,g.d,g.r_pack==2,112,1);const auto ref=oracle(a,b);
    const auto left=cl.encode(a,g,true,11),right=cl.encode(b,g,false,12);
    Pack out;Ledger actual;
    { Capture capture(actual);out=e.product(left,right,g,options); }
    assert_counts(actual,expected(g,options,c.L));assert_keys(actual,plan);
    require(cl.check(out,ref,g,true).maximum<=1e-6L,"single-hop precision gate");
    if(merge_test) {
        options.use_merged_doubling_trace=false;
        const Pack flat=e.product(left,right,g,options);
        require(ciphertext_digest(out)==ciphertext_digest(flat),"merged trace/Flat ciphertext SHA-256 mismatch");
    }
    pass("U("+std::to_string(g.m)+","+std::to_string(g.k)+","+std::to_string(g.K)+","+std::to_string(g.r_pack)+") "+(prod?"Prod":"Std"));
}
void ablation_tests(const Flint& fl) {
    Context c(8192,{60,40,40},60);Geometry g(8192,64,8,8,1,1);Client cl(c,303);
    Options base;const auto plan=key_plan(c,g,base);Keys keys=client_keys(c,cl.secret,plan,false,307);reformat(c,keys);
    Engine engine(c,fl,keys);auto a=input(1,64,false,311,0),b=input(1,64,false,311,1),ref=oracle(a,b);
    const auto left=cl.encode(a,g,true,313),right=cl.encode(b,g,false,317);
    for(bool early:{false,true}) {
        Options o;o.early_rescale=early;o.segmented=!early;engine.prepare(g,o,c.L);
        Ledger actual;Pack out;
        { Capture capture(actual);out=engine.product(left,right,g,o); }
        assert_counts(actual,expected(g,o,c.L));assert_keys(actual,key_plan(c,g,o));
        require(cl.check(out,ref,g,true).maximum<=1e-6L,"E4 ablation hard precision gate");
        pass(early?"Early-Rescale ell-1 Flat":"segmented 4 x 2 inner reduction");
    }
}
void baseline_tests(const Flint& fl) {
    for(bool prod:{false,true}) {
        Context c(8192,{60,40,40},60);Client cl(c,191);Geometry g(8192,64,32,1,2,2);
        Options o;o.prod=prod;const auto plan=key_plan(c,g,o);
        Keys keys=client_keys(c,cl.secret,plan,false,137);reformat(c,keys);Engine e(c,fl,keys);
        const auto a=input(128,64,true,17,0),b=input(128,64,true,17,1),ref=oracle(a,b);
        const auto packs=encode_rc(cl,a,b,g,99);std::array<Pack,2> out;Ledger actual;
        { Capture capture(actual);for(size_t j=0;j<2;++j)out[j]=e.product(packs.a,packs.b[j],g,o); }
        assert_counts(actual,baseline_ledger(c,g,prod?"XP-RC":"X-RC",prod));assert_keys(actual,plan);
        require(check_rc(cl,out,ref,g).maximum<=1e-6L,"saturated X-RC precision gate");
        pass(prod?"XP-RC h=128":"X-RC h=128");
    }
    for(bool prod:{false,true}) {
        Context c(8192,{60,40,40},60);Client cl(c,43);Geometry g(8192,64,64,1,1,1);
        Options o;o.prod=prod;o.half_key=false;auto plan=key_plan(c,g,o);
        Keys keys=client_keys(c,cl.secret,plan,false,33);reformat(c,keys);Engine e(c,fl,keys);
        auto a=input(1,64,false,19,0),b=input(1,64,false,19,1),ref=oracle(a,b);
        auto left=cl.encode(a,g,true,15),right=encode_native_right(cl,b,g,17);Ledger actual;Pack out;
        { Capture capture(actual);out=native_l(e,left,right,g,prod); }
        assert_counts(actual,baseline_ledger(c,g,prod?"LP":"L",prod));assert_keys(actual,plan);
        require(cl.check(out,ref,g,false).maximum<=1e-6L,"native L precision gate");pass(prod?"LP":"L");
    }
    for(bool rows:{false,true}) {
        Context c(8192,{60,40,40},60);Client cl(c,47);Geometry g(8192,64,64,1,1,1);
        const auto plan=sinc_key_plan(c,64);Keys keys=client_keys(c,cl.secret,plan,false,51);reformat(c,keys);
        Engine e(c,fl,keys);SincRunner sr(e);
        auto a=input(4,64,false,23,0),b=input(4,64,false,23,1),ref=oracle(a,b);
        auto left=sr.encode_complex(cl,a,64,false,25),right=sr.encode_complex(cl,b,64,rows,29);
        Ledger actual;Pack out;
        { Capture capture(actual);out=sr.eval_complex(left,right,64,rows); }
        assert_counts(actual,baseline_ledger(c,g,rows?"Y":"C",false));assert_keys(actual,plan);
        require(sr.check_complex(cl,out,ref,64).maximum<=1e-6L,"SinC precision gate");pass(rows?"Y":"C");
    }
    {
        Context c(8192,{60,40,40},60);Client cl(c,59);Geometry g(8192,64,32,1,2,2);
        const auto plan=sinc_key_plan(c,32);Keys keys=client_keys(c,cl.secret,plan,false,61);reformat(c,keys);
        Engine e(c,fl,keys);SincRunner sr(e);
        auto a=input(128,64,true,67,0),b=input(128,64,true,67,1),ref=oracle(a,b);
        auto blocks=sr.encode_rc(cl,a,b,64,71);Ledger actual;std::array<Pack,2> out;
        { Capture capture(actual);out=sr.eval_rc(blocks,64); }
        assert_counts(actual,baseline_ledger(c,g,"Y-RC",false));assert_keys(actual,plan);
        require(sr.check_rc(cl,out,ref,64).maximum<=1e-6L,"saturated Y-RC precision gate");pass("Y-RC h=128");
    }
    {
        Context c(1024,{60,40,40},60);Client cl(c,73);Geometry g(1024,2,1,1,2,2);
        const auto plan=sinc_key_plan(c,1);Keys keys=client_keys(c,cl.secret,plan,false,79);reformat(c,keys);
        Engine e(c,fl,keys);SincRunner sr(e);
        auto a=input(4,2,true,83,0),b=input(4,2,true,83,1),ref=oracle(a,b);
        auto blocks=sr.encode_rc(cl,a,b,2,89);Ledger actual;std::array<Pack,2> out;
        { Capture capture(actual);out=sr.eval_rc(blocks,2); }
        assert_counts(actual,baseline_ledger(c,g,"Y-RC",false));assert_keys(actual,plan);
        require(sr.check_rc(cl,out,ref,2).maximum<=1e-6L,"Y-RC d=2 boundary precision gate");pass("Y-RC d=2 boundary");
    }
}
void half_full_equivalence_test(const Flint& fl) {
    Context c(8192,{60,40,40},60);Geometry g(8192,64,8,8,1,1);Client cl(c,53);
    Options half,full;full.half_key=false;const auto plan=key_plan(c,g,full);
    Keys keys=client_keys(c,cl.secret,plan,false,67);reformat(c,keys);Engine e(c,fl,keys);
    auto a=input(1,64,false,113,0),b=input(1,64,false,113,1),ref=oracle(a,b);
    const auto left=cl.encode(a,g,true,17),right=cl.encode(b,g,false,19);
    // 1. Bit-exact four-component phase identity between Half-Key and Full-Key scatter
    const auto wh=e.four(left,right,g,true),wf=e.four(left,right,g,false);
    for(size_t t=0;t<g.m;++t) {
        if(t<=g.m/2) {
            for(size_t p=0;p<4;++p)require(wh[t][p].v==wf[t][p].v,"Half/Full Row scatter mismatch");
        } else {
            const U gu=sigma(c,S((g.m-t)*g.S));
            // Col writeback at orbit[j] equals wf at orbit[i]=orbit[j-t]=raw(wf, g^{m-t}) with w[1]<->w[2] swapped
            const size_t map[4]={0,2,1,3};
            for(size_t p=0;p<4;++p)require(wh[t][p].v==raw(c,wf[t][map[p]],gu).v,"Half/Full Col scatter bit-exact identity");
        }
    }
    // 2. End-to-end noisy CKKS verification: both pass <= 1e-6 and agree within <= 1e-7
    const auto h=e.product(left,right,g,half),f=e.product(left,right,g,full);
    require(cl.check(h,ref,g,true).maximum<=1e-6L&&cl.check(f,ref,g,false).maximum<=1e-6L,"Half/Full noisy error gate");
    Real max_diff=0;
    for(size_t t=0;t<g.m;++t) {
        const auto hs=cl.decrypt(h[t]),fs=cl.decrypt(f[t]);
        for(size_t I=0;I<g.m;++I)for(size_t u=0;u<g.r_in;++u)for(size_t v=0;v<g.c_in;++v) {
            const size_t J=(I+t)%g.m;
            max_diff=std::max(max_diff,std::abs(hs[g.slot(t>g.m/2?J:I,0,0,u,v)]-fs[g.slot(I,0,0,u,v)]));
        }
    }
    require(max_diff<=1e-7L,"Half/Full noisy anchor agreement");
    pass("Half-Key vs Full-Key (bit-exact scatter + noisy anchor agreement)");
}
// A shared input pair and an independently accumulated plaintext product.
// The random streams are deterministic test fixtures, never production keys.
struct Panel128 {
    Dense a,b,ref;
    explicit Panel128(size_t h,bool real=true):
        a(input(h,128,real,202612180001ULL,0)),b(input(h,128,real,202612180001ULL,1)),
        ref(oracle(a,b)) {}
    void check(const v5::ErrorStats& error,const std::string& label)const {
        require(error.n==ref.x.size(),label+" incomplete output");
        require(std::isfinite(error.maximum)&&std::isfinite(error.squared)&&error.maximum<=1e-6L,
                label+" failed single-hop precision gate");
        pass(label+" h="+std::to_string(a.batches)+" entries="+std::to_string(error.n)+
             " max_abs_err="+v5::decimal(error.maximum));
    }
};
struct Candidate128 {
    size_t h,m,d2,k,K;
    U mac,fmm;
};
void r2_panel_test(const Flint& fl,Client& cl,const Panel128& data,const Candidate128& p) {
    const auto& c=cl.c;
    const Geometry g(c.n,128,p.m,p.k,p.K,data.a.real?2:1);
    require(g.B==p.h&&p.h==data.a.batches&&g.c_in==p.d2,"d=128 panel capacity");
    const Options options;
    const auto plan=key_plan(c,g,options);
    Keys keys=client_keys(c,cl.secret,plan,false,202612180003ULL);reformat(c,keys);
    Engine e(c,fl,keys);e.prepare(g,options,c.L);
    const auto left=cl.encode(data.a,g,true,211),right=cl.encode(data.b,g,false,223);
    require(left.size()==g.m*g.K&&right.size()==left.size(),"d=128 input count");
    Pack out;Ledger actual;
    { Capture capture(actual);out=e.product(left,right,g,options); }
    assert_counts(actual,expected(g,options,c.L));assert_keys(actual,plan);
    require(actual.MAC==p.mac&&actual.FMM==p.fmm,"d=128 fixed EvkMAC / recursive multiply counts");
    data.check(cl.check(out,data.ref,g,true),"R2 d=128 r_pack="+std::to_string(g.r_pack)+
               " (d1,d2,k,K)=("+std::to_string(p.m)+","+std::to_string(p.d2)+","+
               std::to_string(p.k)+","+std::to_string(p.K)+")");
}
void native_panel_test(const Flint& fl,Client& cl,const Panel128& data,bool sinc) {
    const auto& c=cl.c;
    const Geometry g(c.n,128,128,1,1,1);
    Options options;options.half_key=false;
    const auto plan=sinc?sinc_key_plan(c,g.d):key_plan(c,g,options);
    Keys keys=client_keys(c,cl.secret,plan,false,202612180003ULL);reformat(c,keys);
    Engine e(c,fl,keys);Ledger actual;Pack out;
    if(sinc) {
        SincRunner sr(e);
        const auto left=sr.encode_complex(cl,data.a,g.d,false,211);
        const auto right=sr.encode_complex(cl,data.b,g.d,false,223);
        { Capture capture(actual);out=sr.eval_complex(left,right,g.d,false); }
        assert_counts(actual,baseline_ledger(c,g,"C",false));assert_keys(actual,plan);
        data.check(sr.check_complex(cl,out,data.ref,g.d),"Original SinC (C, 3-CMT) d=128");
    } else {
        const auto left=cl.encode(data.a,g,true,211);
        const auto right=encode_native_right(cl,data.b,g,223);
        { Capture capture(actual);out=native_l(e,left,right,g,false); }
        assert_counts(actual,baseline_ledger(c,g,"L",false));assert_keys(actual,plan);
        data.check(cl.check(out,data.ref,g,false),"LHJ26 (L, Std) d=128");
    }
}
void adaptive_panel_test(const Flint& fl,Client& cl,const Panel128& data,const std::string& pairing,
                         size_t width,bool row_prepared) {
    const auto& c=cl.c;
    const ChameleonPlan p(c.n,128,data.a.batches,data.a.real,pairing);
    const std::string actual_pairing=pairing=="auto"?(data.a.real?"rows":"none"):pairing;
    require(p.pairing==actual_pairing,"adaptive d=128 pairing choice");
    const bool paired=actual_pairing!="none";
    const size_t tiles=128/width;
    const size_t used=data.a.batches*tiles*tiles*tiles/(paired?2:1);
    require(p.w==width&&p.t==tiles&&p.k==c.n/width&&p.slots.size()==used&&used<=p.k/2,
            "adaptive d=128 module rank / occupied slots");
    // Expand the channel assignments independently and check exact coverage.
    std::set<std::array<size_t,4>> tasks;
    for(const auto& slot:p.slots) {
        for(size_t lane=0;lane<(paired?2u:1u);++lane) {
            const size_t alpha=slot.alpha+(actual_pairing=="rows"?lane:0);
            const size_t beta=slot.beta+(actual_pairing=="cols"?lane:0);
            require(slot.batch<data.a.batches&&alpha<tiles&&slot.gamma<tiles&&beta<tiles,
                    "adaptive d=128 task bounds");
            require(tasks.insert(std::array<size_t,4>{slot.batch,alpha,slot.gamma,beta}).second,
                    "duplicate adaptive d=128 task");
        }
    }
    require(tasks.size()==data.a.batches*tiles*tiles*tiles,"missing adaptive d=128 task");
    const Geometry local(c.n,width,width,1,1,1);
    const auto plan=sinc_key_plan(c,width);
    Keys keys=client_keys(c,cl.secret,plan,false,202612180003ULL);reformat(c,keys);
    Engine e(c,fl,keys);SincRunner sr(e);
    const auto left=sr.encode_adaptive(cl,data.a,p,true,false,211);
    const auto right=sr.encode_adaptive(cl,data.b,p,false,row_prepared,223);
    require(left.size()==width&&right.size()==width,"adaptive d=128 input count");
    Pack out;Ledger actual;
    { Capture capture(actual);out=sr.eval_complex(left,right,width,row_prepared); }
    assert_counts(actual,baseline_ledger(c,local,row_prepared?"Y":"C",false));assert_keys(actual,plan);
    require(out.size()==width,"adaptive d=128 output count");
    double recon_s=0;
    const auto error=sr.check_adaptive(cl,out,data.ref,p,recon_s);
    require(std::isfinite(recon_s)&&recon_s>=0,"invalid reconstruction timer");
    data.check(error,"Chameleon-SinC (reimpl.) d=128 N="+std::to_string(c.n)+
               " t="+std::to_string(tiles)+" pairing="+p.pairing+
               (data.a.real?" real":" complex")+(row_prepared?" 2-CMT":" 3-CMT"));
}
void panel_tests(const Flint& fl) {
    // Independent expected values transcribed from counts128.csv (all three primes).
    constexpr Candidate128 fixed[]={
        { 4,32, 4,4, 1,190, 88080384},{ 4,16, 8,2, 4, 62, 88080384},
        { 4, 8,16,1,16, 22,100663296},{ 8,32, 4,2, 2,126,154140672},
        { 8,16, 8,1, 8, 46,176160768},{16,64, 2,2, 1,254,308281344},
        {16,32, 4,1, 4, 94,308281344}
    };
    Context c(8192,{60,40,40},60);Client cl(c,202612180002ULL);
    require(ChameleonPlan(c.n,128,1,true).w==16&&ChameleonPlan(c.n,128,2,true).w==32,
            "adaptive low-demand selection");
    const ChameleonPlan full(c.n,128,32,true);
    require(full.w==128&&full.t==1&&full.pairing=="none"&&full.slots.size()==32,
            "adaptive fallback to conventional SinC");
    for(size_t h:std::vector<size_t>{4,8,16}) {
        const Panel128 data(h);
        for(const auto& p:fixed)if(p.h==h)r2_panel_test(fl,cl,data,p);
        native_panel_test(fl,cl,data,true);
        native_panel_test(fl,cl,data,false);
        adaptive_panel_test(fl,cl,data,"auto",h==4?32:64,true);
        if(h==4) {
            adaptive_panel_test(fl,cl,data,"cols",32,false);
            adaptive_panel_test(fl,cl,data,"none",64,true);
        }
        if(h==8) {
            Context big(16384,{60,40,40},60);Client other(big,202612180002ULL);
            adaptive_panel_test(fl,other,data,"rows",32,true);
        }
    }
    const Panel128 complex_data(4,false);
    r2_panel_test(fl,cl,complex_data,{4,32,4,2,2,126,154140672});
    adaptive_panel_test(fl,cl,complex_data,"auto",64,true);
}
void legacy_tests(const Flint& fl) {
        fmm_tests(fl);redc_tests();
        for(size_t k:std::vector<size_t>{2,3,4,5,6,7,8})for(bool prod:{false,true})
            product_test(fl,Geometry(8192,64,8,k,(64+8*k-1)/(8*k),1),prod,true);
        for(bool prod:{false,true}) {
            product_test(fl,Geometry(8192,64,4,6,3,2),prod,false);
            product_test(fl,Geometry(8192,64,1,1,64,1),prod,false);
            product_test(fl,Geometry(8192,64,32,1,2,2),prod,false);
            product_test(fl,Geometry(8192,64,64,1,1,1),prod,false);
        }
        baseline_tests(fl);ablation_tests(fl);half_full_equivalence_test(fl);
        for(size_t N:std::vector<size_t>{1024,32768})for(size_t L:std::vector<size_t>{6,7})for(int mode=0;mode<3;++mode)for(U trial=0;trial<5;++trial) {
            const bool skew=(mode==1),drop=(mode==2);
            const auto result=run_tree(fl,N,L,skew,202612130001ULL+trial,true,true,drop);
            require(result.keys!=0,"tree empty key bank");
            pass("tree N="+std::to_string(N)+" L="+std::to_string(L)+(skew?" skew":(drop?" balanced_drop":" balanced"))+" seed="+std::to_string(trial));
        }
}
}
int main(int argc,char** argv) {
    try {
        const bool stage_only=argc==2&&std::string(argv[1])=="--stage1-only";
        require(argc==1||stage_only,"usage: r2_unit_tests [--stage1-only]");
        pin_cpu0();backend_mode();Flint fl(flint_path);
        if(!stage_only) {
            legacy_tests(fl);
            require(passed==95,"incomplete original suite");
        }
        const size_t legacy=passed;
        panel_tests(fl);
        require(passed-legacy==21,"incomplete d=128 suite");
        // Preserve the legacy runner's exact marker only on full success.
        if(!stage_only)std::cout<<"LEGACY_SUITE\nALL_PASS "<<legacy<<std::endl;
        std::cout<<"STAGE1_PASS "<<passed-legacy<<"\nTOTAL_PASS "<<passed<<std::endl;
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<"FAIL after "<<passed<<" tests: "<<error.what()<<std::endl;return 1;
    }
}
