// Included in SincRunner. Both output CMTs use the same automorphism for
// each t but operate on distinct ciphertexts. Only key reads are shared.
bool optimized=false;

void output_cmt(Pack& lo,Pack& hi)const {
    if(!optimized) {
        lo=cmt(std::move(lo));
        hi=cmt(std::move(hi));
        return;
    }
    ExtraTimer elapsed_cmt(extra.cmt);
    const size_t w=lo.size();
    require(w&&hi.size()==w&&c.n%w==0,"paired CMT geometry");
    const size_t k=c.n/w;
    for(Pack* pack:{&lo,&hi}) {
        for(size_t i=0;i<w;++i)act((*pack)[i],S(i));
        tweak(*pack,1);
    }
    Pack p(w),q(w);
    for(size_t t=0;t<w;++t) {
        const U h=2*k*t+1;
        U inv=1;
        for(unsigned j=0;j<6;++j)inv*=2-h*inv;
        inv%=2*c.n;
        require((inv-1)%(2*k)==0&&(inv*h)%(2*c.n)==1,"paired CMT inverse");
        const size_t source=(inv-1)/(2*k);
        for(Ct* ct:{&lo[source],&hi[source]}) {
            auto inv_w=[w](U modulus){return powmod(w,modulus-2,modulus);};
            scalar_multiply(c,ct->b,inv_w);
            scalar_multiply(c,ct->a,inv_w);
        }
        if(!t) {
            p[t]=std::move(lo[source]);
            q[t]=std::move(hi[source]);
            continue;
        }
        p[t]=raw(c,lo[source],h);
        q[t]=raw(c,hi[source],h);
        lo[source]=Ct{};
        hi[source]=Ct{};
        PhaseTimer timer(Phase::KS);
        auto& ws=e.workspace(c.L);
        ws.clear(ws.B);ws.clear(ws.A);ws.clear(ws.Btmp);ws.clear(ws.Atmp);
        ws.modup(p[t].a);
        ws.modup_second(q[t].a);
        ws.mac_pair(ws.B,ws.A,ws.Btmp,ws.Atmp,e.ev.keys.autos.at(h),h);
        add_into(c,p[t].b,ws.pmd(ws.B));p[t].a=ws.pmd(ws.A);
        add_into(c,q[t].b,ws.pmd(ws.Btmp));q[t].a=ws.pmd(ws.Atmp);
    }
    for(Pack* pack:{&p,&q}) {
        tweak(*pack,-1);
        for(size_t i=0;i<w;++i)act((*pack)[i],-S(i));
    }
    lo=std::move(p);
    hi=std::move(q);
}
