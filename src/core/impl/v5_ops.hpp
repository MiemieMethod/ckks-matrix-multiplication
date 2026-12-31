#pragma once
// Derived from pinned r3 public operators. Included inside namespace v5.
#include "old_diagonals.hpp"

Ct empty_ct(const Context& c,std::size_t ell,Real scale){return {Poly(ell,c.n),Poly(ell,c.n),scale};}
Ct auto_ct(const Evaluator& ev,const Ct& x,S shift){
    const U g=sigma(ev.c,shift);if(g==1)return x;return ev.untwist(raw(ev.c,x,g),g);
}
Ct drop(Ct x,std::size_t ell){require(ell>=1&&ell<=x.b.v.size(),"moddrop level");precision_event("ModDrop",0,ell);x.b.v.resize(ell);x.a.v.resize(ell);return x;}
Poly public_plain(const Context& c,const std::vector<Complex>& slots,Real scale,std::size_t ell){
    precision_event("PublicEncode",0,ell);Poly p=client_encode(c,slots,scale);p.v.resize(ell);return p;
}
Ct ptmul(const Context& c,const Ct& x,const Poly& p,Real scale){
    precision_event("PlainMultiply",0,x.b.v.size());return {multiply(c,x.b,p),multiply(c,x.a,p),x.scale*scale};
}
void integer_times(const Context& c,Ct& x,S k){
    precision_event("IntegerMultiply",0,x.b.v.size());
    scalar_multiply(c,x.b,[k](U p){return signed_mod(k,p);});scalar_multiply(c,x.a,[k](U p){return signed_mod(k,p);});
}
Ct ctproduct(const Evaluator& ev,const Ct& x,const Ct& y){
    require(x.b.v.size()==y.b.v.size(),"product levels");precision_event("CiphertextMultiply",0,x.b.v.size());
    Real sc=x.scale*y.scale;return ev.relin({multiply(ev.c,x.b,y.b),multiply(ev.c,x.b,y.a),sc},
                                         {multiply(ev.c,x.a,y.b),multiply(ev.c,x.a,y.a),sc});
}
void monomial(const Context& c,Ct& x,S exponent){
    precision_event("UnitMonomial",0,x.b.v.size());
    const S order=2*static_cast<S>(c.n);U e=static_cast<U>((exponent%order+order)%order);
    for(std::size_t l=0;l<x.b.v.size();++l){const auto& nt=c.nt[l];
        U factor=nt.m.in(powmod(nt.psi,e,nt.m.q));const U step=nt.m.mul(factor,factor);
        // br reverses exactly log2(N) bits, hence br[br[r]]=r. At j=br[r],
        // induction gives factor=Mont(psi^(e*(2*r+1))): start psi^e and
        // multiply by psi^(2e). Since psi has order 2N, this is exactly the
        // former powmod value, including normalized negative exponents.
        // Only modular scalar evaluation changes; ring operation/key cost does not.
        for(std::size_t r=0;r<c.n;++r){const std::size_t j=nt.br[r];
            x.b.v[l][j]=nt.m.mul(x.b.v[l][j],factor);x.a.v[l][j]=nt.m.mul(x.a.v[l][j],factor);
            factor=nt.m.mul(factor,step);}}
}
std::set<S> bsgs_steps(S q,S g){std::set<S> r;for(S b=1;b<g;++b)r.insert(b);for(S i=-q/g;i<q/g;++i)if(i)r.insert(g*i);return r;}
void add_steps(KeyPlan& p,const Context& c,const std::set<S>& steps,S stride){for(S s:steps)p.autos.insert(sigma(c,s*stride));p.autos.erase(1);}
U e_bsgs(std::size_t q){U g=q==8?4:2;return g+2*q/g-2;}
std::set<U> expected_bsgs(const Context& c,S q,S width,S stride,bool oldleft=false){
    std::set<U> keys;for(S r=1;r<width;++r)keys.insert(sigma(c,r*stride));
    S radius=oldleft?q*q:q;
    for(S t=1-radius;t<radius;++t){if(oldleft&&t!=0&&t%q==0)continue;S giant=t-(t%width+width)%width;if(giant)keys.insert(sigma(c,giant*stride));}
    keys.erase(1);return keys;
}
std::set<U> expected_folded_product(const Context& c,const Config& f,bool native=false){
    std::set<U> keys;S b=c.n/2/(f.D*f.q);
    if(!native)for(std::size_t j=1;j<f.D;++j)keys.insert(sigma(c,-static_cast<S>(j)*b));
    for(std::size_t j=1;j<2*f.D-1;++j)keys.insert(sigma(c,j*b));
    for(std::size_t j=1;j<f.q;j*=2){keys.insert(sigma(c,c.n/2/f.q*j));}keys.erase(1);return keys;
}
std::vector<Complex> support(const Config& f,Axes ax,bool r1,bool anchor){
    std::vector<Complex> v(f.N/2);std::size_t B=f.N/2/(f.D*f.q*f.q*f.q),Sout=f.N/2/f.D;
    for(std::size_t j=0;j<v.size();++j){if(!r1){v[j]=(j%B<f.batch)?1:0;continue;}
        std::size_t local=j%Sout,bs=local/(f.q*f.q*f.q);std::array<std::size_t,3> a{local%f.q,(local/f.q)%f.q,(local/(f.q*f.q))%f.q};
        v[j]=(bs<f.batch&&(!anchor||a[ax.zero]==0))?1:0;
    }return v;
}

// Binary diagonals, pre-rotated by the inverse giant. Both positive and negative
// giant indices use floor-division, so D_t R^t is recovered after outer auto.
Diagonals clean_diagonals(const Context& c,const Shape& sh,std::size_t k,const std::string& which,Real sc,std::size_t ell){
    S q=sh.fold,g=q==8?4:2;S stride=which=="left"?q*sh.B0:which=="transpose"?(q-1)*sh.B0:sh.B0;
    Diagonals out;
    for(S t=1-q;t<q;++t){std::vector<Complex> v(c.n/2);
        for(std::size_t j=0;j<v.size();++j){std::size_t a=(j/sh.B0)%q,e=(j/(sh.B0*q))%q,I=(j/sh.b)%sh.D,h=j/(sh.b*sh.D);
            if(j%sh.B0>=sh.batch)continue;
            S selected=which=="left"?static_cast<S>((h+(I+k>=sh.D))%q)-static_cast<S>(e):
                       which=="transpose"?static_cast<S>(a)-static_cast<S>(e):static_cast<S>(h)-static_cast<S>(a);
            if(selected==t)v[j]=1;
        }
        S baby=(t%g+g)%g,giant=t-baby;
        out[t]=raw(c,public_plain(c,v,sc,ell),sigma(c,-giant*stride));
    }return out;
}
Ct bsgs(const Evaluator& ev,const Ct& x,const Diagonals& ds,S width,S stride,Real pscale){
    const auto& c=ev.c;std::vector<Ct> babies;
    for(S b=0;b<width;++b)babies.push_back(auto_ct(ev,x,b*stride));
    std::set<S> giants;for(const auto& kv:ds)giants.insert(kv.first-(kv.first%width+width)%width);
    Ct out=empty_ct(c,x.b.v.size(),x.scale*pscale);
    for(S giant:giants){Ct z=empty_ct(c,x.b.v.size(),out.scale);
        for(S b=0;b<width;++b){auto i=ds.find(giant+b);if(i!=ds.end())add_into(c,z,ptmul(c,babies[b],i->second,pscale));}
        add_into(c,out,auto_ct(ev,z,giant*stride));
    }return out;
}

// Native Old local DFT maps from v2_mainline_proofs.tex propositions
// transpose/entry. Every signed diagonal is retained, including multiples q.
Diagonals old_local_diagonals(const Context& c,const Shape& sh,const std::string& which,Real scale,std::size_t ell){
    S q=S(sh.fold),M=q*q,width=q;Diagonals out;
    for(S t=1-M;t<M;++t){std::vector<Complex> values(c.n/2);
        for(std::size_t j=0;j<values.size();++j){if(j%sh.B0>=sh.batch)continue;S local=S(j%sh.b)+t*S(sh.B0);if(local<0||local>=S(sh.b))continue;
            std::size_t source=std::size_t(S(j)+t*S(sh.B0));U gj=powmod(5,j,2*c.n),gs=powmod(5,source,2*c.n);
            Complex zj=std::polar(1.0L,pi*Real((gj*sh.d)%(2*c.n))/c.n),zs=std::polar(1.0L,pi*Real((gs*sh.d)%(2*c.n))/c.n);
            S uj=S((j%sh.b)/sh.B0),us=local/S(sh.B0);
            if(which=="to_entry")values[j]=std::pow(zs,-int(uj))/Real(M);
            else if(which=="to_output")values[j]=std::pow(zj,int(us));
            else {Complex ar=std::pow(zj,int(q))/zs,cr=zj/std::pow(zs,int(q)),aa=1,cc=1,as=0,cs=0;for(S k=0;k<q;++k){as+=aa;cs+=cc;aa*=ar;cc*=cr;}values[j]=as*cs/Real(M);}
        }
        S giant=t-(t%width+width)%width;out.emplace(t,raw(c,public_plain(c,values,scale,ell),sigma(c,-giant*S(sh.B0))));
    }return out;
}

#include "v5_compact.hpp"
struct Server {
    const Context& c;const Config& f;const Flint& flint;const Evaluator& ev;Audit& audit;const Route& route;Shape sh;
    PhaseTimings phases;double conversion_s=0,r1_ppmm_s=0,r1_post_s=0,base_product_s=0,extra_operation_s=0,onward_s=0;J transitions=J::arr(),r1_phase_observations=J::arr();
    struct R1WorkerTiming {double pack=0,flint=0,ks=0,trace_ks=0,trace_raw=0,rescale=0,other=0;};
    using ConversionId=std::tuple<std::size_t,int,Real>;
    using MaskId=std::tuple<std::size_t,int,Real>;
    std::map<ConversionId,std::vector<CompactDiagonals>> public_conversions;
    std::map<MaskId,CompactPlain> public_masks;
    std::map<std::tuple<std::size_t,std::string,Real>,CompactDiagonals> public_local;
    std::map<std::tuple<std::size_t,std::string,Real>,CompactPlain> public_constants;
    bool compact_verify()const{return bool_or(f.raw,"verify_compact_constants",false);}
    U cached_public_bytes=0;CompactVerification compact_checks;
    bool capture_pre_rescale=false;Value last_pre_rescale,last_pre_square;
    void prepare_capture(const Value& layout,std::size_t count){if(capture_pre_rescale){last_pre_rescale=Value{};last_pre_rescale.route=layout.route;last_pre_rescale.axes=layout.axes;last_pre_rescale.role=layout.role;last_pre_rescale.state=layout.state;last_pre_rescale.ct.resize(count);}}
    void reset(){phases={};conversion_s=0;r1_ppmm_s=0;r1_post_s=0;base_product_s=0;extra_operation_s=0;onward_s=0;transitions=J::arr();r1_phase_observations=J::arr();}
    void add_phase(const PhaseTimings& p){phases.flint_gemm_s+=p.flint_gemm_s;phases.ppmm_pack_s+=p.ppmm_pack_s;phases.ks_nontrace_s+=p.ks_nontrace_s;phases.trace_ks_s+=p.trace_ks_s;phases.trace_addraw_s+=p.trace_addraw_s;phases.rescale_s+=p.rescale_s;phases.other_s+=p.other_s;phases.flint_cpu_s+=p.flint_cpu_s;phases.pack_cpu_s+=p.pack_cpu_s;}
    void attribute_r1(const std::vector<R1WorkerTiming>& samples,double wall,const std::string& name,bool ppmm){
        R1WorkerTiming sum;for(const auto& t:samples){sum.pack+=t.pack;sum.flint+=t.flint;sum.ks+=t.ks;sum.trace_ks+=t.trace_ks;sum.trace_raw+=t.trace_raw;sum.rescale+=t.rescale;sum.other+=t.other;}
        PhaseTimings assigned;
        if(ppmm){double denominator=sum.flint+sum.pack;assigned.flint_gemm_s=f.threads==1?std::min(wall,sum.flint):(denominator>0?wall*sum.flint/denominator:0);assigned.ppmm_pack_s=wall-assigned.flint_gemm_s;assigned.flint_cpu_s=sum.flint;assigned.pack_cpu_s=sum.pack;r1_ppmm_s+=wall;}
        else {double denominator=sum.ks+sum.trace_ks+sum.trace_raw+sum.rescale+sum.other;if(denominator>0){assigned.ks_nontrace_s=wall*sum.ks/denominator;assigned.trace_ks_s=wall*sum.trace_ks/denominator;assigned.trace_addraw_s=wall*sum.trace_raw/denominator;assigned.rescale_s=wall*sum.rescale/denominator;assigned.other_s=wall*sum.other/denominator;}else assigned.other_s=wall;r1_post_s+=wall;}
        add_phase(assigned);J j=J::obj();j["stage"]=J(name);j["stage_wall_s"]=real(wall);j["worker_Pack_s"]=real(sum.pack);j["worker_FLINT_s"]=real(sum.flint);j["worker_KSnt_s"]=real(sum.ks);j["worker_TrKS_s"]=real(sum.trace_ks);j["worker_TrRaw_s"]=real(sum.trace_raw);j["worker_Rescale_s"]=real(sum.rescale);j["worker_Other_s"]=real(sum.other);j["assigned_phase_sum_s"]=real(assigned.sum_exclusive());j["kind"]=J(ppmm&&f.threads==1?"T1 directly timed FLINT; residual PPMM wall attributed to Pack":"independent stage wall apportioned by thread-private measured durations after join");r1_phase_observations.a.push_back(j);
    }
    void product_scales(const Value& left,const Value& right,const Value& out,const std::string& name,std::size_t lambda=1){Real raw_scale=left.ct[0].scale*right.ct[0].scale,pre_scale=raw_scale;pre_scale*=Real(lambda);J j=J::obj();j["operation"]=J(name);j["input_left"]=real(left.ct[0].scale);j["input_right"]=real(right.ct[0].scale);j["raw_product_scale"]=real(raw_scale);j["pre_rescale_scale"]=real(pre_scale);j["physical_lambda"]=num(lambda);j["q_rescale"]=num(c.nt[left.ct[0].b.v.size()-1].m.q);j["output"]=real(out.ct[0].scale);j["active_limbs"]=num(out.ct[0].b.v.size());transitions.a.push_back(j);}
    // No Secret, Matrix, reference answer, or decrypt callback is stored here.
    Server(const Context& ctx,const Config& cf,const Flint& lib,const Evaluator& e,Audit& a,const Route& r):c(ctx),f(cf),flint(lib),ev(e),audit(a),route(r),sh(cf.N,cf.d,r.family=="LHJ26"?1:cf.q,cf.batch,cf.d){}

    // Called only by the public scale/level planner before timed evaluation.
    void prepare_conversion(std::size_t ell,Real input,Role target,bool native=false){
        require(!audit.enabled,"public preparation during eval");Real sc=Real(c.nt[ell-1].m.q)*route.edge_scale(f,target,input,native)/input;
        ConversionId id{ell,int(target),sc};if(public_conversions.count(id))return;bool old=route.family=="Old";
        std::vector<CompactDiagonals> tables(target==Role::Left?f.D:1);
        parallel_for(tables.size(),f.threads,[&](std::size_t k){tables[k]=old?(target==Role::Left?compact_old_left(c,sh,k,sc,ell,compact_verify(),&compact_checks):compact_old_right(c,sh,sc,ell,compact_verify(),&compact_checks)):compact_clean(c,sh,k,target==Role::Left?"left":"right",sc,ell,compact_verify(),&compact_checks);});
        for(const auto& ds:tables)for(const auto& kv:ds)cached_public_bytes+=kv.second.size()*sizeof(S);
        public_conversions.emplace(id,std::move(tables));
    }
    void prepare_mask(std::size_t ell,Real input,Axes axes,Real target=0){
        require(!audit.enabled,"public mask preparation during eval");Real sc=Real(c.nt[ell-1].m.q)*(target>0?target/input:1);MaskId id{ell,axes.zero,sc};if(public_masks.count(id))return;
        public_masks.emplace(id,compact_plain(c,support(f,axes,true,true),sc,1,ell,compact_verify(),&compact_checks));cached_public_bytes+=c.n*sizeof(S);
    }
    void prepare_local(std::size_t ell,const std::string& which){
        require(!audit.enabled,"public local preparation during eval");Real sc=Real(c.nt[ell-1].m.q);auto id=std::make_tuple(ell,which,sc);if(public_local.count(id))return;
        CompactDiagonals ds=which=="3B_transpose"?compact_clean(c,sh,0,"transpose",sc,ell,compact_verify(),&compact_checks):compact_old_local(c,sh,which,sc,ell,compact_verify(),&compact_checks);
        for(const auto& kv:ds){cached_public_bytes+=kv.second.size()*sizeof(S);}
        public_local.emplace(id,std::move(ds));
    }
    void prepare_constant(std::size_t ell,Real scale,const std::string& kind){
        require(!audit.enabled,"public constant preparation during eval");auto id=std::make_tuple(ell,kind,scale);if(public_constants.count(id))return;
        std::vector<Complex> values(c.n/2,kind=="ones"?1:0.5L);
        if(kind=="half_clean"){auto valid=support(f,Axes{},false,false);for(std::size_t i=0;i<values.size();++i)values[i]*=valid[i];}
        public_constants.emplace(id,compact_plain(c,values,scale,1,ell,compact_verify(),&compact_checks));cached_public_bytes+=c.n*sizeof(S);
    }
    Value old_local(const Value& x,const std::string& which,const std::string& name){
        const auto wall=Clock::now();Operation op(audit,name);std::size_t ell=x.ct[0].b.v.size();Real sc=Real(c.nt[ell-1].m.q);const auto& ds=public_local.at({ell,which,sc});Value out=x;
        prepare_capture(out,f.D);
        parallel_for(f.D,f.threads,[&](std::size_t k){Ct before=bsgs_compact(ev,x.ct[k],ds,S(f.q),S(sh.B0),sc);if(capture_pre_rescale)last_pre_rescale.ct[k]=before;out.ct[k]=rescale(c,before);});
        out.route=which=="to_entry"?"3B":route.scale_mode=="lambdaq"?"Old-lambdaq":"Old-lambda1";out.state="output";out.role=Role::Output;
        op.finish(f.D*(3*f.q-2),f.D);op.plain_nt(f.D*ds.size()*ell);op.keys(expected_bsgs(c,f.q*f.q,f.q,sh.B0));conversion_s+=elapsed(wall);return out;
    }

    Value folded_product(const Value& left,const Value& right,const std::string& name,std::size_t lambda=1,bool native=false){
        Operation op(audit,name);Counters hw;PhaseTimings pt;
        Value out;out.route=left.route=="3A-ColRow"?"3B":left.route;out.state="output";out.native_colrow_output=native;
        prepare_capture(out,sh.D);
        out.ct=ccmm_and_rescale_parallel(flint,ev,sh,left.ct,right.ct,"slab_e",f.slab,route.prod(),lambda,true,f.threads,hw,pt,native,capture_pre_rescale?&last_pre_rescale.ct:nullptr);
        U ks=sh.fold==1?(route.prod()?3*sh.D-2:4*sh.D-3):sh.D*((route.prod()?4:5)+log2_exact(sh.fold))-(route.prod()?3:4);
        if(native)ks-=sh.D-1;
        KeyPlan p=square_keys(c,sh,route.prod());
        if(native&&!route.prod()){p.autos.clear();for(std::size_t j=1;j<2*sh.D-1;++j)p.autos.insert(sh.tau(c,j));for(std::size_t j=1;j<sh.fold;j*=2)p.autos.insert(sigma(c,c.n/2/sh.fold*j));}
        auto products=p.products;products.erase(1);op.finish(ks,sh.D);op.keys(p.autos,p.products.count(1)!=0,products);add_phase(pt);product_scales(left,right,out,name,lambda);return out;
    }
    Value convert_folded(const Value& x,Role target,const std::string& name,std::size_t lambda=1){
        const auto wall=Clock::now();Operation op(audit,name);Value out=x;out.role=target;out.state="expanded";out.payload_factor=target==Role::Right?lambda:1;
        std::size_t ell=x.ct[0].b.v.size();require(ell>=2,"conversion depth");const Real qlast=c.nt[ell-1].m.q;
        const Real target_scale=route.edge_scale(f,target,x.ct[0].scale,x.native_colrow_output);
        const Real sc=qlast*target_scale/x.ct[0].scale;
        require(std::isfinite(sc)&&sc>0,"public diagonal scale");
        out.native_colrow_output=false;
        bool old=x.route=="Old-lambda1"||x.route=="Old-lambdaq";
        const S g=old&&target==Role::Left?f.q:(f.q==8?4:2);
        const S stride=target==Role::Left?(old?sh.B0:sh.B0*f.q):(old?sh.b/f.q:sh.B0);
        const auto& tables=public_conversions.at({ell,int(target),sc});
        // Uniform Old/3B right policy: expand once inside this Conv timer,
        // share an immutable active-limb table, and release at converter exit.
        // Left tables remain fused one-limb expansions per component.
        Diagonals shared_right;if(target==Role::Right)shared_right=materialize(c,tables.at(0),ell);
        prepare_capture(out,f.D);
        parallel_for(f.D,f.threads,[&](std::size_t k){
            require(x.ct[k].scale==x.ct[0].scale,"converter component scale agreement");
            Ct y=target==Role::Right?bsgs(ev,x.ct[k],shared_right,g,stride,sc):bsgs_compact(ev,x.ct[k],tables.at(k),g,stride,sc);
            if(target==Role::Right&&lambda!=1)integer_times(c,y,lambda);
            if(capture_pre_rescale)last_pre_rescale.ct[k]=y;
            out.ct[k]=rescale(c,y);
        });
        J stage=J::obj();stage["operation"]=J(name);stage["actual_input_scale"]=real(x.ct[0].scale);stage["public_diagonal_alpha"]=real(sc);stage["q_rescale"]=real(qlast);stage["target_scale"]=real(target_scale);stage["actual_output_scale"]=real(out.ct[0].scale);stage["physical_right_gain"]=num(target==Role::Right?lambda:1);transitions.a.push_back(stage);
        conversion_s+=elapsed(wall);
        op.finish(f.D*(old&&target==Role::Left?3*f.q-2:e_bsgs(f.q)),f.D);op.plain_nt((target==Role::Right?1:f.D)*tables.at(0).size()*ell);op.keys(expected_bsgs(c,f.q,g,stride,old&&target==Role::Left));return out;
    }
    // Cor.1-compatible 3A ColRow prepacking. Inputs are encrypted columns / rows
    // under s. The right output is already under tau^u(s). Unit monomials have
    // exact coefficients; 1/D and 1/q are accounted in the semantic scales.
    std::pair<Value,Value> colrow(const Pack& columns,const Pack& rows,const std::string& name){
        const auto wall=Clock::now();Operation op(audit,name);require(columns.size()==f.d&&rows.size()==f.d,"ColRow input count");
        Value l,r;l.route=r.route="3A-ColRow";l.state=r.state="colrow_packed";
        for(std::size_t k=0;k<f.D;++k){Ct a=empty_ct(c,c.L,columns[0].scale),b=empty_ct(c,c.L,rows[0].scale);
            for(std::size_t J=0;J<f.D;++J)for(std::size_t h=0;h<f.q;++h){Ct ca=columns[J*f.q+h],cb=rows[J*f.q+h];
                S ea=static_cast<S>(h)-static_cast<S>(f.q*J),eb=-ea;
                monomial(c,ca,ea*static_cast<S>(sh.tau(c,k)));
                monomial(c,cb,eb*static_cast<S>(sh.tau(c,-static_cast<S>(k))));
                add_into(c,a,ca);add_into(c,b,cb);
            }
            a.scale*=f.D;b.scale*=f.q; // exact rational interpretation, no numerical rescale
            l.ct.push_back(std::move(a));r.ct.push_back(raw(c,b,sh.tau(c,k)));
        }
        op.finish(0,0);op.keys({});phases.ppmm_pack_s+=elapsed(wall);return {std::move(l),std::move(r)};
    }

    std::vector<std::vector<std::size_t>> top_orbits()const{
        const U g=sigma(c,c.n/2/f.D);std::vector<bool> used(c.n);std::vector<std::vector<std::size_t>> out;
        for(std::size_t start=0;start<c.n;++start){if(used[start])continue;std::size_t cur=start;std::vector<std::size_t> orbit;
            for(std::size_t t=0;t<f.D;++t){require(!used[cur],"R1 orbit overlap");used[cur]=true;orbit.push_back(c.nt[0].br[cur]);cur=((2*cur+1)*g%(2*c.n)-1)/2;}
            require(cur==start,"R1 top group exact order");out.push_back(std::move(orbit));
        }require(out.size()==c.n/f.D,"R1 N/D orbits");return out;
    }
    std::vector<std::array<Poly,4>> dense_four(const Pack& a,const Pack& b,const std::string& name){
        const auto wall=Clock::now();std::vector<R1WorkerTiming> timing(std::size_t(f.threads));
        std::size_t D=f.D,ell=a[0].b.v.size();std::vector<std::array<Poly,4>> w(D);for(auto& p:w)for(auto& x:p)x=Poly(ell,c.n);
        const auto orbits=top_orbits();
        parallel_for(std::size_t(f.threads),f.threads,[&](std::size_t tid){
          auto& sample=timing[tid];
          for(std::size_t l=0;l<ell;++l){auto setup=Clock::now();const auto& m=c.nt[l].m;FlintScratch gemm(flint,2*D,D,2*D,m.q);sample.pack+=elapsed(setup);
            for(std::size_t oi=tid;oi<orbits.size();oi+=std::size_t(f.threads)){auto pack_begin=Clock::now();const auto& orbit=orbits[oi];
                for(std::size_t i=0;i<D;++i)for(std::size_t j=0;j<D;++j)for(std::size_t p=0;p<2;++p)
                    gemm.a.at(p*D+i,j)=part(a[(j+D-i)%D],p).v[l][orbit[i]];
                for(std::size_t j=0;j<D;++j)for(std::size_t k=0;k<D;++k)for(std::size_t p=0;p<2;++p)
                    gemm.b.at(j,p*D+k)=m.out(part(b[(k+D-j)%D],p).v[l][orbit[j]]);
                sample.pack+=elapsed(pack_begin);const auto gemm_begin=Clock::now();gemm.run();sample.flint+=elapsed(gemm_begin);pack_begin=Clock::now();
                for(std::size_t p=0;p<2;++p)for(std::size_t q=0;q<2;++q)for(std::size_t i=0;i<D;++i)for(std::size_t k=0;k<D;++k)
                    w[(k+D-i)%D][2*p+q].v[l][orbit[i]]=gemm.c.at(p*D+i,q*D+k);
                sample.pack+=elapsed(pack_begin);
            }
          }
        });const double measured_wall=elapsed(wall);attribute_r1(timing,measured_wall,name+".PPMM",true);return w;
    }
    Value r1_product(const Value& left,const Value& right,Axes axes,const std::string& name){
        Operation op(audit,name);require(left.axes==axes.left()&&right.axes==axes.right(),"R1 consumer labels");
        require(left.state=="expanded"&&right.state=="expanded","R1 consumer requires mask/broadcast");
        const S Souter=c.n/2/f.D;Pack b=right.ct;std::vector<R1WorkerTiming> pre_timing(f.D-1);const auto pre=Clock::now();
        parallel_for(f.D-1,f.threads,[&](std::size_t t){auto& sample=pre_timing[t];std::size_t k=t+1;U inverse=sigma(c,-static_cast<S>(k)*Souter);auto begin=Clock::now();Ct untwisted;{Ct rotated=raw(c,b[k],inverse);sample.other+=elapsed(begin);begin=Clock::now();untwisted=ev.untwist(rotated,inverse);sample.ks+=elapsed(begin);}begin=Clock::now();b[k]=raw(c,untwisted,sigma(c,k*Souter));sample.other+=elapsed(begin);});
        const double pre_wall=elapsed(pre);attribute_r1(pre_timing,pre_wall,name+".preprocess",false);auto w=dense_four(left.ct,b,name);
        Value out;out.route="R1";out.axes=axes;out.state="anchor";out.ct.resize(f.D);
        prepare_capture(out,f.D);
        Real sc=left.ct[0].scale*right.ct[0].scale;std::vector<R1WorkerTiming> post_timing(f.D);const auto post=Clock::now();
        parallel_for(f.D,f.threads,[&](std::size_t t){auto& sample=post_timing[t];auto begin=Clock::now();U g=sigma(c,t*Souter);Ct x;
            if(route.pair()&&t>f.D/2){
                // PMCore_g: one inverse-product KS and one Auto_g. Representatives
                // are exponents 0..D/2. Identity and involution remain unpaired.
                U inv=sigma(c,-S(t)*Souter);Ct inner=ev.ks(raw(c,w[t][3],inv),ev.keys.products.at(inv));inner.scale=sc;
                add_into(c,inner.a,raw(c,w[t][1],inv));x=auto_ct(ev,inner,S(t)*Souter);add_into(c,x.b,w[t][0]);add_into(c,x.a,w[t][2]);
            }else{
              Ct beta=ev.untwist({std::move(w[t][0]),std::move(w[t][1]),sc},g);
              if(route.prod()){
                // No-wrap top group: beta under s; w10 contributes linearly to s,
                // w11 multiplies s*sigma_t(s). No extra alpha untwist/relin.
                add_into(c,beta.a,w[t][2]);Ct switched=ev.ks(w[t][3],ev.keys.products.at(g));switched.scale=sc;add_into(c,beta,switched);x=std::move(beta);
              }else{Ct alpha=ev.untwist({std::move(w[t][2]),std::move(w[t][3]),sc},g);x=ev.relin(beta,alpha);}
            }
            sample.ks+=elapsed(begin);S stride=axes.zero==0?1:axes.zero==1?f.q:f.q*f.q;
            for(std::size_t j=1;j<f.q;j*=2){U trace_g=sigma(c,j*stride);begin=Clock::now();Ct traced=raw(c,x,trace_g);sample.trace_raw+=elapsed(begin);begin=Clock::now();traced=ev.untwist(traced,trace_g);sample.trace_ks+=elapsed(begin);begin=Clock::now();add_into(c,x,traced);sample.trace_raw+=elapsed(begin);}
            begin=Clock::now();
            if(capture_pre_rescale)last_pre_rescale.ct[t]=x;
            sample.other+=elapsed(begin);begin=Clock::now();out.ct[t]=rescale(c,x);sample.rescale+=elapsed(begin);
        });const double post_wall=elapsed(post);attribute_r1(post_timing,post_wall,name+".postprocess",false);
        op.finish(f.D*((route.prod()?3:4)+log2_exact(f.q))-(route.prod()?2:3),f.D);
        std::set<U> expected,products;for(std::size_t j=1;j<f.D;++j){expected.insert(sigma(c,j*Souter));if(route.prod()&&(!route.pair()||j<=f.D/2))products.insert(sigma(c,j*Souter));}
        S stride=axes.zero==0?1:axes.zero==1?f.q:f.q*f.q;for(std::size_t j=1;j<f.q;j*=2)expected.insert(sigma(c,j*stride));op.keys(expected,true,products);product_scales(left,right,out,name);return out;
    }
    Value mask(const Value& x,const std::string& name,Real target=0){
        const auto wall=Clock::now();
        Operation op(audit,name);Value out=x;bool r1=x.route=="R1";out.state=r1?"masked_anchor":"output";
        std::size_t ell=x.ct[0].b.v.size();require(ell>=2,"mask needs rescale limb");Real sc=Real(c.nt[ell-1].m.q)*(target>0?target/x.ct[0].scale:1);
        Poly p=materialize(c,public_masks.at({ell,x.axes.zero,sc}),ell);
        prepare_capture(out,f.D);
        parallel_for(f.D,f.threads,[&](std::size_t k){Ct before=ptmul(c,x.ct[k],p,sc);if(capture_pre_rescale)last_pre_rescale.ct[k]=before;out.ct[k]=rescale(c,before);});
        J j=J::obj();j["operation"]=J(name);j["actual_input_scale"]=real(x.ct[0].scale);j["public_diagonal_alpha"]=real(sc);j["actual_output_scale"]=real(out.ct[0].scale);j["edge_target"]=real(target>0?target:x.ct[0].scale);transitions.a.push_back(j);conversion_s+=elapsed(wall);
        
        op.finish(0,f.D);op.plain_nt(ell);op.keys({});return out;
    }
    Value broadcast(const Value& x,const std::string& name){
        const auto wall=Clock::now();Operation op(audit,name);require(x.route=="R1"&&x.state=="masked_anchor","R1 broadcast needs masked anchors");Value out=x;out.state="expanded";
        S stride=x.axes.zero==0?1:x.axes.zero==1?f.q:f.q*f.q;
        parallel_for(f.D,f.threads,[&](std::size_t k){Ct& ct=out.ct[k];for(std::size_t j=1;j<f.q;j*=2)add_into(c,ct,auto_ct(ev,ct,-static_cast<S>(j)*stride));});
        op.finish(f.D*log2_exact(f.q),0);std::set<U> expected;for(std::size_t j=1;j<f.q;j*=2)expected.insert(sigma(c,-static_cast<S>(j)*stride));op.keys(expected);conversion_s+=elapsed(wall);return out;
    }
    Value transpose(const Value& x,const std::string& name){
        const auto wall=Clock::now();Operation op(audit,name);Value out=x;bool r1=x.route=="R1",old=x.route=="Old-lambda1"||x.route=="Old-lambdaq";
        if(r1){out.axes=x.axes.transpose();for(std::size_t t=0;t<f.D;++t)out.ct[t]=auto_ct(ev,x.ct[(f.D-t)%f.D],t*(c.n/2/f.D));op.finish(f.D-1,0);}
        else{std::size_t ell=x.ct[0].b.v.size();Real sc=c.nt[ell-1].m.q;const auto& ds=public_local.at({ell,old?"transpose":"3B_transpose",sc});
            prepare_capture(out,f.D);
            parallel_for(f.D,f.threads,[&](std::size_t t){Ct ct=auto_ct(ev,x.ct[(f.D-t)%f.D],t*sh.b);Ct before=bsgs_compact(ev,ct,ds,old?f.q:f.q==8?4:2,old?sh.B0:sh.B0*(f.q-1),sc);if(capture_pre_rescale)last_pre_rescale.ct[t]=before;out.ct[t]=rescale(c,before);});
            op.finish(f.D*(old?3*f.q-2:e_bsgs(f.q))+f.D-1,f.D);op.plain_nt(f.D*ds.size()*ell);
        }std::set<U> expected;for(std::size_t j=1;j<f.D;++j)expected.insert(sigma(c,j*(r1?c.n/2/f.D:sh.b)));
        if(!r1){auto inner=expected_bsgs(c,old?f.q*f.q:f.q,old?f.q:f.q==8?4:2,old?sh.B0:sh.B0*(f.q-1));expected.insert(inner.begin(),inner.end());}op.keys(expected);conversion_s+=elapsed(wall);return out;
    }
    Value hadamard(const Value& x,const Value& y,const std::string& name){
        Operation op(audit,name);require(x.axes==y.axes&&x.state==y.state,"Hadamard layout/state");Value out=x;
        prepare_capture(out,f.D);
        for(std::size_t k=0;k<f.D;++k){Ct before=ctproduct(ev,x.ct[k],y.ct[k]);if(capture_pre_rescale)last_pre_rescale.ct[k]=before;out.ct[k]=rescale(c,before);}
        op.finish(f.D,f.D);op.keys({},true);return out;
    }
    Value activation(const Value& x,bool cubic,const std::string& name){
        Operation op(audit,name);Value out=x;if(x.route=="R1")out.state="anchor";
        const std::size_t input_ell=x.ct[0].b.v.size();Real constant_scale=(x.ct[0].scale*x.ct[0].scale)/Real(c.nt[input_ell-1].m.q);if(cubic)constant_scale*=3;
        Poly constant=materialize(c,public_constants.at({input_ell-1,cubic?"ones":x.route=="R1"?"half":"half_clean",constant_scale}),input_ell-1);
        if(capture_pre_rescale){last_pre_square=Value{};last_pre_square.route=x.route;last_pre_square.axes=x.axes;last_pre_square.ct.resize(f.D);if(cubic)prepare_capture(out,f.D);}
        for(std::size_t k=0;k<f.D;++k){Ct squared=ctproduct(ev,x.ct[k],x.ct[k]);if(capture_pre_rescale)last_pre_square.ct[k]=squared;Ct sq=rescale(c,squared);
            if(cubic){
                // -sq/3 with exact integer negation and exact rational scale
                // interpretation; then x*(1-sq/3). No metadata-only addition.
                integer_times(c,sq,-1);sq.scale*=3;
                add_into(c,sq.b,constant);precision_event("PublicAdd",0,sq.b.v.size());
                Ct before=ctproduct(ev,drop(x.ct[k],sq.b.v.size()),sq);if(capture_pre_rescale)last_pre_rescale.ct[k]=before;out.ct[k]=rescale(c,before);
            }else{
                add_into(c,sq.b,constant);precision_event("PublicAdd",0,sq.b.v.size());out.ct[k]=std::move(sq);
            }
        }op.finish(f.D*(cubic?2:1),f.D*(cubic?2:1));op.plain_nt(input_ell-1);op.keys({},true);return out;
    }
};
