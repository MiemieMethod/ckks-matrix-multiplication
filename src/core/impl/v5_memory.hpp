#pragma once
// Static allocation planning only: no Context, RNG, FLINT or target evaluation.
// Reviewed ownership contract: coordination/theory_memory_phase_bounds_v1.tex.
// Std consumes W; Prod and PairSwitch do not share this lifetime proof.
struct StdPhaseMemory {
    const Config& f;const Route& route;U D,unit,timed_root,peak=0,worker_peak=0;
    bool replay;J ledger=J::arr();
    struct State {std::size_t ell;U owned;bool borrowed;};
    U pack(std::size_t ell)const{return 2*D*ell*unit;}
    U ks_worker()const{return U(f.threads)*12*(f.L+1)*unit;}
    U gemm_worker(std::size_t ell)const{
        U words=8*D*D;
        if(route.family!="LHJ26"){U w=D/f.slab,h=D+w-1;words=(D+h)*w+w*(2*h)+(D+h)*(2*h);}
        return U(f.threads)*ell*words*8;
    }
    void record(const std::string& name,const std::string& phase,std::size_t ell,U held,U kernel,U worker){
        const U dynamic=timed_root+held+kernel;peak=std::max(peak,dynamic);worker_peak=std::max(worker_peak,worker);
        J j=J::obj();j["node"]=J(name);j["phase"]=J(phase);j["active_limbs"]=num(ell);j["owned_operands_and_ancestors_bytes"]=num(held);j["kernel_payload_bytes"]=num(kernel);j["retained_timed_root_bytes"]=num(timed_root);j["dynamic_payload_bytes"]=num(dynamic);j["worker_scratch_bytes"]=num(worker);j["dynamic_plus_worker_bytes"]=num(dynamic+worker);ledger.a.push_back(j);
    }
    State visit(const Tree& t,U ancestors){
        if(t.H==1)return {f.L,0,true};
        State a=visit(*t.l,ancestors),b=visit(*t.r,ancestors+a.owned);
        if(route.family!="LHJ26")for(int side=0;side<2;++side){
            State& x=side==0?a:b;const Tree& child=side==0?*t.l:*t.r;
            if(child.H==1)continue;
            // Original child and sibling remain live while converter out=x is
            // built. Replay witnesses accumulate only within this converter.
            U output_and_witness=pack(x.ell)*(replay?2:1);
            U shared_right=side==1?(2*f.q-1)*x.ell*unit:0;
            record(child.name,"conversion",x.ell,ancestors+a.owned+b.owned,output_and_witness+shared_right,
                   ks_worker()+U(f.threads)*2*(f.q+5)*x.ell*unit);
            --x.ell;x.owned=pack(x.ell);x.borrowed=false;
        }
        const std::size_t ell=std::min(a.ell,b.ell);
        for(State* x:{&a,&b})if(x->ell!=ell){
            if(x->borrowed){
                // mutable_value() copies the entire original leaf before drop.
                record(t.name,"borrowed_leaf_clone_before_ModDrop",x->ell,ancestors+a.owned+b.owned,pack(x->ell),0);
                x->borrowed=false;
            }
            x->ell=ell;x->owned=pack(ell);
        }
        const U held=ancestors+a.owned+b.owned;
        const U W=(route.family=="LHJ26"?4*D:6*D-2)*ell*unit;
        record(t.name,"preprocess",ell,held,pack(ell),ks_worker());
        record(t.name,"PPMM",ell,held,W+pack(ell),gemm_worker(ell));
        // twisted has been destroyed; moved Std W funds completed outputs and
        // replay pre-rescale witnesses. Only active worker temporaries are extra.
        record(t.name,"Std_postprocess_W_consumed",ell,held,W,ks_worker());
        const U result=pack(ell-1);
        record(t.name,"returned_output",ell-1,held,result,0);
        return {ell-1,result,false};
    }
};

bool refined_std_memory_bound(const Config& f,const Route& r,const KeyPlan& p,J& j){
    const bool plain_std=!r.prod()&&!r.extra()&&!r.direct_output()&&r.operation=="product";
    const bool lhj=plain_std&&r.family=="LHJ26"&&r.schedule=="balanced"&&f.N==32768&&f.d==256&&(f.H==4||f.H==8)&&f.L==4&&f.batch==1&&(f.threads==1||f.threads==8);
    const bool old=plain_std&&r.family=="Old"&&r.scale_mode=="lambdaq"&&r.schedule=="skew"&&f.N==32768&&f.d==256&&f.D==32&&f.q==8&&f.H==8&&f.L==8&&f.batch==1&&f.threads==1&&(f.slab==2||f.slab==4);
    if(!lhj&&!old)return false;
    const U N=f.N,L=f.L,D=lhj?f.d:f.D,T=U(f.threads),keys=p.autos.size()+p.products.size(),unit=N*8,MiB=U(1)<<20;
    // Bind the narrow engineering-margin review to the actual typed key plan.
    if(keys!=(lhj?256:117))return false;
    const U keybytes=keys*L*(L+1)*2*unit,leaves=f.H*2*D*L*unit;
    Tree tree(0,f.H,Axes{},"root",r.schedule);const bool replay=bool_or(f.raw,"intermediate_audit",true);
    const U root_bytes=replay?2*D*level_plan(f,r,tree)*unit:0;
    StdPhaseMemory plan{f,r,D,unit,root_bytes,0,0,replay,J::arr()};plan.visit(tree,0);
    const U cache=public_cache_bound(f,r,tree),context=(L+1)*N*64;
    const U audit=512*T*(keys+Audit::EVCOUNT+1)*8+4*N*8;
    const U client=8*f.H*f.batch*f.d*f.d*sizeof(Real)+16*N*sizeof(Complex)+12*(L+1)*unit;
    const U payload=keybytes+leaves+cache+plan.peak;
    U scratch=plan.worker_peak,shared_right=0,other=context+audit+client+256*MiB;
    if(old){
        // Retain the reviewed conservative sum of mutually exclusive workspaces
        // for Old. At least one scratch matrix per limb is counted; the exact
        // slab_e cache is also compared against this worker bound.
        const U keygen=12*(L+1)*unit;
        const U ks=T*(12*(L+1)*unit+8*D*D*8+2*(f.q+5)*L*unit);
        const U offline=T*(unit+8*N*sizeof(Complex)+4*L*unit);
        shared_right=(2*f.q-1)*L*unit;
        scratch=keygen+std::max(ks,plan.worker_peak)+offline+shared_right;
    }
    const U base=payload+scratch+other,margin=old?base/4:0,upper=base+margin;
    j=J::obj();j["refinement_applied"]=J::boolean(true);j["keys_plus_original_leaves_lower_bound_bytes"]=num(keybytes+leaves);j["resident_keys_bytes"]=num(keybytes);j["leaf_ciphertexts_bytes"]=num(leaves);j["ciphertext_accumulators_bytes"]=num(leaves+plan.peak);j["dynamic_ciphertext_payload_peak_bytes"]=num(plan.peak);j["live_payload_peak_bytes"]=num(payload);j["retained_timed_root_bytes"]=num(root_bytes);j["scratch_bytes"]=num(scratch);j["online_shared_right_table_upper_bytes"]=num(shared_right);j["other_bytes"]=num(other+cache);j["public_constant_cache_upper_bytes"]=num(cache);j["upper_bound_bytes"]=num(upper);j["safety_margin_bytes"]=num(margin);j["explicit_metadata_allocator_flint_reserve_bytes"]=num(256*MiB);j["client_reference_keygen_workspace_bytes"]=num(client);j["context_bytes"]=num(context);j["audit_array_bound_bytes"]=num(audit);j["effective_D"]=num(D);j["effective_q"]=num(lhj?1:f.q);j["resident_G"]=integers(p.autos);auto prod=p.products;bool relin=prod.erase(1)!=0;j["resident_R"]=integers(relin?std::set<U>{1}:std::set<U>{});j["resident_P"]=integers(prod);j["phase_ledger"]=plan.ledger;
    j["allocation_method"]=J("reviewed Std actual-level DFS ownership; all original leaves resident; borrowed leaf clone before ModDrop; twisted released before post; W moved and consumed; one actual-level timed root retained during replay; per-limb FLINT scratch; explicit metadata reserve; current RSS and verifier reserve added by runtime gate");
    j["refinement_contract"]=J("coordination/theory_memory_phase_bounds_v1.tex with reviewed H4 extension; LHJ32K d256 H4/H8 balanced L4 T1/T8 or Old32K d256 q8 H8 skew L8 T1 lambdaq Std only");
    j["estimate_kind"]=J("source capacity and reviewed engineering estimate, not observed RSS or an arbitrary-allocator theorem");
    j["allocator_contract"]=J(lhj?"256MiB reserve: at H8 8.75GiB principal payload one extra 4KiB page per 256KiB limb allocation costs 140MiB; H4 has fewer allocations. Remaining 116MiB covers vector/map/JSON/library/internal scratch. Current-RSS double gate and root watchdog remain mandatory.":"256MiB explicit reserve plus retained 25 percent margin; conservative keygen/BSGS/offline/shared-right sums retained.");
    return true;
}
