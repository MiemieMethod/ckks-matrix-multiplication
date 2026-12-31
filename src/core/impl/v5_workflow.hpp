#pragma once
U element(const Config& f,S exponent){S order=S(f.N/2);return powmod(5,U((exponent%order+order)%order),2*f.N);}
void add_bsgs_plan(KeyPlan& p,const Config& f,S radius,S width,S stride,bool omit_multiples=false){
    for(S b=1;b<width;++b)p.autos.insert(element(f,b*stride));
    for(S t=1-radius;t<radius;++t){if(omit_multiples&&t!=0&&t%S(f.q)==0)continue;S giant=t-(t%width+width)%width;if(giant)p.autos.insert(element(f,giant*stride));}p.autos.erase(1);
}
void plan_tree(KeyPlan& p,const Config& f,const Route& route,const Tree& t,bool root=true){
    if(t.H==1)return;
    if(route.family=="R1"){
        S outer=S(f.N/2/f.D);for(std::size_t i=1;i<f.D;++i)p.autos.insert(element(f,i*outer));p.products.insert(1);
        if(route.prod())for(std::size_t i=1;i<(route.pair()?f.D/2+1:f.D);++i)p.products.insert(element(f,i*outer));
        S stride=t.axes.zero==0?1:t.axes.zero==1?S(f.q):S(f.q*f.q);for(std::size_t i=1;i<f.q;i*=2){p.autos.insert(element(f,i*stride));if(!root)p.autos.insert(element(f,-S(i)*stride));}
    }else{
        std::size_t q=route.family=="LHJ26"?1:f.q,D=f.d/q;S b=S(f.N/2/f.d);bool native=route.native_colrow(t.first,t.H);
        if(!native)for(std::size_t i=1;i<D;++i)p.autos.insert(element(f,-S(i)*b));
        for(std::size_t i=1;i<(route.prod()?D:q==1?D:2*D-1);++i)p.autos.insert(element(f,S(i)*b));
        if(route.prod())for(std::size_t i=0;i<(q==1?D:2*D-1);++i)p.products.insert(element(f,S(i)*b));else p.products.insert(1);
        for(std::size_t i=1;i<q;i*=2)p.autos.insert(element(f,S(f.N/2/q*i)));
        if(q>1)for(int side=0;side<2;++side){const Tree& child=side==0?*t.l:*t.r;if(child.H==1)continue;
            S B0=b/S(q*q);bool old=route.family=="Old",left=side==0;S width=old&&left?S(q):q==8?4:2;
            S stride=left?(old?B0:B0*S(q)):(old?b/S(q):B0);
            add_bsgs_plan(p,f,old&&left?S(q*q):S(q),width,stride,old&&left);
        }
    }
    plan_tree(p,f,route,*t.l,false);plan_tree(p,f,route,*t.r,false);p.autos.erase(1);
}
KeyPlan route_plan(const Config& f,const Route& route,const Tree& t){KeyPlan p;if(!route.direct_output())plan_tree(p,f,route,t);
    if(route.extra()){
        S b=S(f.N/2/f.d),B0=b/S(f.q*f.q);bool old=route.family=="Old",r1=route.family=="R1";Axes axes=route.operation=="transpose"?Axes{}.transpose():Axes{};
        if(route.direct_output()&&route.onward){Tree onward(0,2,axes.left(),"onward");plan_tree(p,f,route,onward);}
        if(route.operation=="transpose")for(std::size_t j=1;j<f.D;++j)p.autos.insert(element(f,S(j)*(r1?S(f.N/2/f.D):b)));
        if(route.operation=="transpose"&&!r1)add_bsgs_plan(p,f,old?S(f.q*f.q):S(f.q),old?S(f.q):f.q==8?4:2,old?B0:B0*S(f.q-1));
        if(old&&route.operation!="transpose")add_bsgs_plan(p,f,S(f.q*f.q),S(f.q),B0);
        if(route.onward){
            if(r1){S stride=axes.zero==0?1:axes.zero==1?S(f.q):S(f.q*f.q);for(std::size_t j=1;j<f.q;j*=2)p.autos.insert(element(f,-S(j)*stride));Axes parent=axes.left();stride=parent.zero==0?1:parent.zero==1?S(f.q):S(f.q*f.q);for(std::size_t j=1;j<f.q;j*=2)p.autos.insert(element(f,S(j)*stride));}
            else add_bsgs_plan(p,f,old?S(f.q*f.q):S(f.q),old?S(f.q):f.q==8?4:2,old?B0:B0*S(f.q),old);
        }
        if(route.operation!="transpose")p.products.insert(1);
    }return p;
}

std::size_t level_plan(const Config& f,const Route& route,const Tree& t){
    if(t.H==1)return f.L;
    std::size_t a=level_plan(f,route,*t.l),b=level_plan(f,route,*t.r);
    if(route.family!="LHJ26"){if(t.l->H>1){require(a>=3,"SKIPPED_DEPTH: left conversion needs a following product");--a;}if(t.r->H>1){require(b>=3,"SKIPPED_DEPTH: right conversion needs a following product");--b;}}
    require(std::min(a,b)>=2,"SKIPPED_DEPTH: product needs two active limbs");return std::min(a,b)-1;
}
std::size_t complete_level_plan(const Config& f,const Route& r,const Tree& t){
    std::size_t ell=r.direct_output()?f.L:level_plan(f,r,t);auto consume=[&](std::size_t n){require(ell>n,"SKIPPED_DEPTH: complete operation/onward graph exhausts explicit chain");ell-=n;};
    if(r.extra()){
        if(r.operation=="transpose"){if(r.family!="R1")consume(1);}
        else {if(r.family=="Old")consume(1);if(r.family=="R1"&&r.output_mode=="pre_mask")consume(1);consume(r.operation=="f2"?2:1);if(r.family=="Old")consume(1);}
        if(r.onward)consume(2);
    }else if(r.family=="R1"&&(r.output_mode=="final_masked"||r.output_mode=="clean_root"))consume(1);
    return ell;
}
std::size_t tree_depth(const Tree& t){return t.H==1?0:1+std::max(tree_depth(*t.l),tree_depth(*t.r));}
struct SymbolicState {std::size_t ell;std::string scale;bool native=false;};
U public_cache_bound(const Config& f,const Route& route,const Tree& tree){
    std::map<std::string,U> objects;
    std::function<SymbolicState(const Tree&,Role)> visit=[&](const Tree& t,Role role)->SymbolicState{
        if(t.H==1)return {f.L,"leaf"+str(int(role)),false};
        if(route.native_colrow(t.first,t.H))return {f.L-1,"colrow",true};
        auto a=visit(*t.l,Role::Left),b=visit(*t.r,Role::Right);
        for(int side=0;side<2;++side){auto& x=side==0?a:b;const Tree& child=side==0?*t.l:*t.r;if(child.H==1||route.family=="LHJ26")continue;
            std::string key=str(x.ell)+":"+x.scale+":"+str(side)+":"+str(x.native);U count=0;
            if(route.family=="R1"){key+="axis"+str(child.axes.zero);count=1;}
            else count=side==0?f.D*(route.family=="Old"?2*f.q*f.q-2*f.q+1:2*f.q-1):2*f.q-1;
            objects.emplace(key,count*f.N*8);--x.ell;x.scale="edge("+key+")";x.native=false;
        }
        std::size_t ell=std::min(a.ell,b.ell);return {ell-1,"product("+a.scale+","+b.scale+","+str(ell)+")",false};
    };
    visit(tree,Role::Output);if(route.family=="R1"&&(route.output_mode=="final_masked"||route.output_mode=="clean_root"))objects.emplace("final",f.N*8);U total=0;for(const auto& item:objects)total+=item.second;
    if(route.extra()){
        // Conservative per-operation bounds at initial L. Local Old transforms
        // are shared across all D components, unlike Old-left conversion.
        total+=4*(2*f.q*f.q-1)*f.N*8+8*f.N*8;
        if(route.onward)total+=(route.family=="Old"?f.D*(2*f.q*f.q-2*f.q+1):route.family=="R1"?1:f.D*(2*f.q-1))*f.N*8;
    }return total;
}
#include "v5_memory.hpp"
J memory_bound(const Config& f,const Route& r,const KeyPlan& p){
    J refined;if(refined_std_memory_bound(f,r,p,refined))return refined;
    const U N=f.N,L=f.L,D=r.family=="LHJ26"?f.d:f.D,T=U(f.threads),keys=p.autos.size()+p.products.size();
    // Key stores L digits; each digit has two polynomials at all L+1 levels.
    U keybytes=keys*L*(L+1)*2*N*8;
    U leafcomponents=r.family=="3A-ColRow"?(r.hybrid_side=="both"?f.H*f.d:2*f.d+2*D):r.direct_output()?(1+(r.operation=="hadamard"?1:0)+(r.onward?1:0))*D:(f.H+(r.operation=="hadamard"?2:0)+(r.extra()&&r.onward?1:0))*D;
    U leaves=leafcomponents*2*L*N*8;
    Tree tree(0,f.H,Axes{},"root",r.schedule);U depth=tree_depth(tree);
    // Leaves are borrowed. DFS holds <= depth-1 internal sibling/operand
    // packs. Product peak: LHJ 4 accumulator+2 twist; folded 6+2;
    // R1 4 accumulator+2 twist+2 output (all at initial L, conservatively).
    U replay=bool_or(f.raw,"intermediate_audit",true)?(r.extra()?6:4):0;
    U accumulator=((r.family=="LHJ26"?6:8)+2*(depth-1)+(r.extra()?8:0)+replay)*D*L*N*8;
    U keygen_scratch=12*(L+1)*N*8;
    // Conservative fallback retains every active-limb FLINT cache. R1 reuses
    // one limb at a time; charging L there is an intentional upper estimate.
    U gemm_words=8*D*D;
    if(r.family!="LHJ26"&&r.family!="R1"){U w=D/f.slab,h=D+w-1;gemm_words=(D+h)*w+w*(2*h)+(D+h)*(2*h);}
    U ks_scratch=T*(12*(L+1)*N*8+L*gemm_words*8+2*(f.q+5)*L*N*8);
    U diag=T*(N*8+8*N*sizeof(Complex)+(bool_or(f.raw,"verify_compact_constants",false)?4*L*N*8:0));
    U cache=public_cache_bound(f,r,tree);
    U shared_right=(r.family=="Old"||r.family=="3B"||r.family=="3A-ColRow")&&f.H>2?(2*f.q-1)*L*N*8:0;
    U context=(L+1)*N*64;
    U audit=512*T*(keys+Audit::EVCOUNT+1)*8+4*N*8;
    U client=8*f.H*f.batch*f.d*f.d*sizeof(Real)+16*N*sizeof(Complex)+12*N*(L+1)*8;
    U scratch=keygen_scratch+ks_scratch+diag+shared_right;
    U other=context+audit+client+cache+256*1024*1024;
    U base=keybytes+leaves+accumulator+scratch+other,upper=base+base/4;
    J j=J::obj();j["refinement_applied"]=J::boolean(false);j["keys_plus_original_leaves_lower_bound_bytes"]=num(keybytes+leaves);j["static_lower_bound_exceeds_absolute_10GiB_cap"]=J::boolean(keybytes+leaves>(U(10)<<30));j["fallback_scope"]=J("unreviewed refined domain, including Prod/PairSwitch/extra operations; initial-level conservative bound retained");j["resident_keys_bytes"]=num(keybytes);j["ciphertext_accumulators_bytes"]=num(leaves+accumulator);j["leaf_ciphertexts_bytes"]=num(leaves);j["scratch_bytes"]=num(scratch);j["online_shared_right_table_upper_bytes"]=num(shared_right);j["other_bytes"]=num(other);j["public_constant_cache_upper_bytes"]=num(cache);j["upper_bound_bytes"]=num(upper);j["safety_margin_bytes"]=num(base/4);j["effective_D"]=num(D);j["effective_q"]=num(r.family=="LHJ26"?1:f.q);j["resident_G"]=integers(p.autos);auto prod=p.products;bool relin=prod.erase(1)!=0;j["resident_R"]=integers(relin?std::set<U>{1}:std::set<U>{});j["resident_P"]=integers(prod);j["allocation_method"]=J("all H borrowed encrypted leaves; full L*(L+1) key digits; DFS depth-1 sibling packs; product phase peak 6/8 polynomial packs; all unique public caches; per-active-limb worker FLINT caches and keygen/client scratch; 25% allocator margin; plus current process RSS");return j;
}
U rss_bytes(){std::ifstream s("/proc/self/statm");U virtual_pages=0,resident_pages=0;s>>virtual_pages>>resident_pages;require(bool(s),"read statm");return resident_pages*U(sysconf(_SC_PAGESIZE));}
J process_resources(){J j=J::obj();rusage r{};require(getrusage(RUSAGE_SELF,&r)==0,"getrusage");j["current_rss_bytes"]=num(rss_bytes());j["peak_rss_bytes"]=num(U(r.ru_maxrss)*1024);return j;}
U available_budget(){std::ifstream in("/proc/meminfo");std::string k,unit;U value,total=0,available=0;while(in>>k>>value>>unit){if(k=="MemTotal:")total=value*1024;if(k=="MemAvailable:")available=value*1024;}require(total&&available,"meminfo");const U GiB=U(1)<<30;return std::min({U(total*.85L),available>GiB?available-GiB:0,U(10)*GiB});}

struct EncryptedInputs {
    std::map<std::string,Value> leaves;std::map<std::string,std::pair<Pack,Pack>> colrow;
    Value onward_right,canonical,canonical_second;
};
struct Prepared {
    EncryptedInputs encrypted;
    std::unique_ptr<Tree> tree;Matrix reference,onward_reference;J qr=J::arr();
    Prepared(const Config& f,const Route& r):tree(std::make_unique<Tree>(0,f.H,Axes{},"root",r.schedule)),reference(f.batch,f.d,f.d),onward_reference(f.batch,f.d,f.d){}
};
Matrix tree_reference(const Tree& t,const std::vector<Matrix>& inputs){return t.H==1?inputs[t.first]:dense_reference(tree_reference(*t.l,inputs),tree_reference(*t.r,inputs));}
void prepare_leaves(const Client& client,const Route& route,const Tree& t,const std::vector<Matrix>& matrices,Prepared& result,Role role=Role::Output){
    if(route.native_colrow(t.first,t.H)){result.encrypted.colrow.emplace(t.name,std::make_pair(client.colrow_inputs(matrices[t.first],true,t.first,client.f.delta()),client.colrow_inputs(matrices[t.first+1],false,t.first+1,client.f.delta())));return;}
    if(t.H==1){result.encrypted.leaves.emplace(t.name,client.encrypt(matrices[t.first],route,role,t.axes,t.first));return;}
    prepare_leaves(client,route,*t.l,matrices,result,Role::Left);prepare_leaves(client,route,*t.r,matrices,result,Role::Right);
}

// Evaluation owns no secret, matrix, reference object or client callback.
struct EvaluatedValue {
    const Value* borrowed=nullptr;Value owned;
    explicit EvaluatedValue(const Value* v):borrowed(v){}
    explicit EvaluatedValue(Value v):owned(std::move(v)){}
    const Value& get()const{return borrowed?*borrowed:owned;}
    Value& mutable_value(){if(borrowed){owned=*borrowed;borrowed=nullptr;}return owned;}
};
EvaluatedValue evaluate_tree(Server& s,const Tree& t,const EncryptedInputs& prepared){
    if(t.H==1)return EvaluatedValue(&prepared.leaves.at(t.name));
    if(s.route.native_colrow(t.first,t.H)){const auto& in=prepared.colrow.at(t.name);auto lr=s.colrow(in.first,in.second,t.name+".colrow");return EvaluatedValue(s.folded_product(lr.first,lr.second,t.name+".native_product",1,true));}
    auto left=evaluate_tree(s,*t.l,prepared),right=evaluate_tree(s,*t.r,prepared);
    for(int side=0;side<2;++side){auto& held=side==0?left:right;const Tree& child=side==0?*t.l:*t.r;Role role=side==0?Role::Left:Role::Right;
        if(child.H==1||s.route.family=="LHJ26")continue;
        Value& x=held.mutable_value();
        if(s.route.family=="R1"){Real target=s.route.edge_scale(s.f,role,x.ct[0].scale);x=s.mask(x,child.name+".mask",target);x=s.broadcast(x,child.name+".broadcast");}
        else x=s.convert_folded(x,role,child.name+(side==0?".left":".right"),s.route.lambda(s.f));
    }
    std::size_t ell=std::min(left.get().ct[0].b.v.size(),right.get().ct[0].b.v.size());
    for(auto* held:{&left,&right})if(held->get().ct[0].b.v.size()!=ell){std::size_t prior=held->get().ct[0].b.v.size();Real scale=held->get().ct[0].scale;Value& x=held->mutable_value();for(Ct& ct:x.ct)ct=drop(std::move(ct),ell);J j=J::obj();j["operation"]=J(t.name+".align_moddrop");j["from_limbs"]=num(prior);j["to_limbs"]=num(ell);j["scale_before"]=real(scale);j["scale_after"]=real(x.ct[0].scale);s.transitions.a.push_back(j);}
    const Value& a=left.get();const Value& b=right.get();for(const Value* x:{&a,&b})for(const Ct& ct:x->ct)require(ct.b.v.size()==ell&&ct.a.v.size()==ell,"complete common Context active prefix agreement");
    return EvaluatedValue(s.route.family=="R1"?s.r1_product(a,b,t.axes,t.name+".product"):s.folded_product(a,b,t.name+".product",s.route.lambda(s.f)));
}
Value evaluate(Server& server,const Tree& tree,const EncryptedInputs& encrypted,Value* onward_output=nullptr){
    const Route& r=server.route;Value out;const auto base_begin=Clock::now();
    if(r.direct_output())out=encrypted.canonical;else{auto value=evaluate_tree(server,tree,encrypted);out=std::move(value.owned);}
    server.base_product_s=r.direct_output()?0:elapsed(base_begin);const auto extra_begin=r.direct_output()?base_begin:Clock::now();
    if(r.extra()){
        if(r.operation=="transpose")out=server.transpose(out,"extra.transpose");
        else {
            Value second;
            if(r.operation=="hadamard"){
                if(r.direct_output())second=encrypted.canonical_second;
                else {const Value& a=encrypted.leaves.at("secondary.L");const Value& b=encrypted.leaves.at("secondary.R");second=r.family=="R1"?server.r1_product(a,b,Axes{},"secondary.product"):server.folded_product(a,b,"secondary.product",r.lambda(server.f));}
            }
            if(r.family=="Old"){out=server.old_local(out,"to_entry","extra.OutputToEntry");if(r.operation=="hadamard")second=server.old_local(second,"to_entry","extra.second.OutputToEntry");}
            if(r.family=="R1"&&r.output_mode=="pre_mask")out=server.mask(out,"extra.pre_mask");
            out=r.operation=="hadamard"?server.hadamard(out,second,"extra.hadamard"):server.activation(out,r.operation=="f2","extra."+r.operation);
            if(r.family=="Old")out=server.old_local(out,"to_output","extra.EntryToOutput");
        }
        server.extra_operation_s=elapsed(extra_begin);
        if(r.onward){const auto onward_begin=Clock::now();require(onward_output!=nullptr,"onward output sink required");Value left;
            if(r.family=="R1"){left=server.mask(out,"onward.mask",r.edge_scale(server.f,Role::Left,out.ct[0].scale));left=server.broadcast(left,"onward.broadcast");}
            else left=server.convert_folded(out,Role::Left,"onward.left",r.lambda(server.f));
            Value right=encrypted.onward_right;std::size_t ell=std::min(left.ct[0].b.v.size(),right.ct[0].b.v.size());for(Value* x:{&left,&right})for(Ct& ct:x->ct)if(ct.b.v.size()!=ell)ct=drop(std::move(ct),ell);
            *onward_output=r.family=="R1"?server.r1_product(left,right,out.axes.left(),"onward.product"):server.folded_product(left,right,"onward.product",r.lambda(server.f));
            server.onward_s=elapsed(onward_begin);
        }
    }else if(r.family=="R1"&&(r.output_mode=="final_masked"||r.output_mode=="clean_root"))out=server.mask(out,"root.final_mask");return out;
}

struct PublicState {std::size_t ell;Real scale;bool native=false;};
PublicState prepare_public_tree(Server& s,const Tree& t,Role role=Role::Output){
    if(t.H==1)return {s.c.L,s.route.leaf_scale(s.f,role),false};
    if(s.route.native_colrow(t.first,t.H)){Real sc=(s.f.delta()*s.f.D)*(s.f.delta()*s.f.q);return {s.c.L-1,sc/Real(s.c.nt[s.c.L-1].m.q),true};}
    auto a=prepare_public_tree(s,*t.l,Role::Left),b=prepare_public_tree(s,*t.r,Role::Right);
    for(int side=0;side<2;++side){auto& x=side==0?a:b;const Tree& child=side==0?*t.l:*t.r;Role targetrole=side==0?Role::Left:Role::Right;if(child.H==1||s.route.family=="LHJ26")continue;
        Real target=s.route.edge_scale(s.f,targetrole,x.scale,x.native),prime=Real(s.c.nt[x.ell-1].m.q),alpha;
        if(s.route.family=="R1"){s.prepare_mask(x.ell,x.scale,child.axes,target);alpha=prime*(target/x.scale);}
        else {s.prepare_conversion(x.ell,x.scale,targetrole,x.native);alpha=prime*target/x.scale;}
        x.scale=(x.scale*alpha)/prime;--x.ell;x.native=false;
    }
    std::size_t ell=std::min(a.ell,b.ell);Real sc=a.scale*b.scale;sc*=Real(s.route.lambda(s.f));sc/=Real(s.c.nt[ell-1].m.q);return {ell-1,sc,false};
}
void prepare_public(Server& s,const Tree& tree){const Route& r=s.route;auto root=r.direct_output()?PublicState{s.c.L,r.output_input_scale(s.f,s.c),false}:prepare_public_tree(s,tree);Axes axes=tree.axes;
    if(r.extra()){
        auto same_scale_layer=[&](){Real alpha=Real(s.c.nt[root.ell-1].m.q);root.scale=(root.scale*alpha)/alpha;--root.ell;};
        if(r.operation=="transpose"){if(r.family=="R1")axes=axes.transpose();else{s.prepare_local(root.ell,r.family=="Old"?"transpose":"3B_transpose");same_scale_layer();}}
        else {
            if(r.family=="Old"){s.prepare_local(root.ell,"to_entry");same_scale_layer();}
            if(r.family=="R1"&&r.output_mode=="pre_mask"){s.prepare_mask(root.ell,root.scale,axes);same_scale_layer();}
            Real input=root.scale,square=(input*input)/Real(s.c.nt[root.ell-1].m.q);--root.ell;
            if(r.operation=="f2"){square*=3;s.prepare_constant(root.ell,square,"ones");root.scale=(input*square)/Real(s.c.nt[root.ell-1].m.q);--root.ell;}
            else {root.scale=square;if(r.operation=="f1")s.prepare_constant(root.ell,root.scale,r.family=="R1"?"half":"half_clean");}
            if(r.family=="Old"){s.prepare_local(root.ell,"to_output");same_scale_layer();}
        }
        if(r.onward){if(r.family=="R1")s.prepare_mask(root.ell,root.scale,axes,r.edge_scale(s.f,Role::Left,root.scale));else s.prepare_conversion(root.ell,root.scale,Role::Left);}
    }else if(r.family=="R1"&&(r.output_mode=="final_masked"||r.output_mode=="clean_root"))s.prepare_mask(root.ell,root.scale,tree.axes);
}
void prepare_extra(const Client& client,const Route& r,const std::vector<Matrix>& matrices,Prepared& p){
    if(!r.extra())return;
    if(r.direct_output()){p.reference=matrices.at(0);p.encrypted.canonical=client.encrypt(matrices.at(0),r,Role::Output,Axes{},0,r.output_input_scale(client.f,client.c));}
    if(r.operation=="transpose")p.reference=ref_transpose(p.reference);
    else if(r.operation=="hadamard"){
        if(r.direct_output()){p.encrypted.canonical_second=client.encrypt(matrices.at(1),r,Role::Output,Axes{},1,r.output_input_scale(client.f,client.c));p.reference=ref_hadamard(p.reference,matrices.at(1));}
        else {p.encrypted.leaves.emplace("secondary.L",client.encrypt(matrices.at(2),r,Role::Left,Axes{}.left(),2));p.encrypted.leaves.emplace("secondary.R",client.encrypt(matrices.at(3),r,Role::Right,Axes{}.right(),3));p.reference=ref_hadamard(p.reference,dense_reference(matrices.at(2),matrices.at(3)));}
    }else {require(max_abs(p.reference)<=1,"activation input [-1,1] domain");p.reference=ref_activation(p.reference,r.operation=="f2");}
    if(r.onward){const Matrix& next=matrices.at(r.direct_output()?2:1);Axes axes=r.operation=="transpose"?Axes{}.transpose():Axes{};p.encrypted.onward_right=client.encrypt(next,r,Role::Right,axes.left().right(),99);p.onward_reference=dense_reference(p.reference,next);}
}

J timing_phases(const Server& s,double total){J j=J::obj();j["kind"]=J("worker-attribution estimates from backend stage wallclock weighted by summed worker durations; Pack also includes exclusive native ColRow monomial prepacking; Conv includes online int64 lift+NTT/pack, masks and complete R1 negative broadcast as exclusive converter wallclock; offline quantization excluded; Total unallocated steady_clock");j["Total_s"]=real(total);j["FLINT_s"]=real(s.phases.flint_gemm_s);j["Pack_s"]=real(s.phases.ppmm_pack_s);j["KSnt_s"]=real(s.phases.ks_nontrace_s);j["TrKS_s"]=real(s.phases.trace_ks_s);j["Conv_s"]=real(s.conversion_s);j["Resc_Oth_s"]=real(s.phases.rescale_s+s.phases.other_s+s.phases.trace_addraw_s);j["R1_phase_observations"]=s.r1_phase_observations;j["R1_subtotals_kind"]=J("diagnostic stage subtotals already included in FLINT/Pack/KSnt/TrKS/Resc_Oth; do not add again");j["unattributed_scope"]=J("Total minus assigned standard phases and exclusive Conv; includes orchestration/allocation/destruction and extra kernels without standard sub-timing; not forced to zero");j["R1_PPMM_wall_s"]=real(s.r1_ppmm_s);j["R1_pre_post_wall_s"]=real(s.r1_post_s);j["unattributed_s"]=real(total-s.phases.sum_exclusive()-s.conversion_s);return j;}
