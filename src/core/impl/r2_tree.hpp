#pragma once
#include "r2_engine.hpp"
namespace r2 {
struct TreeNode {
    size_t first,count;v5::Axes axes;std::string name;
    std::unique_ptr<TreeNode> left,right;
    TreeNode(size_t start,size_t leaves,v5::Axes labels,std::string path,bool skew):
        first(start),count(leaves),axes(labels),name(std::move(path)) {
        if(count>1) {
            const size_t l=skew?count-1:count/2;
            left=std::make_unique<TreeNode>(first,l,axes.left(),name+".L",skew);
            right=std::make_unique<TreeNode>(first+l,count-l,axes.right(),name+".R",skew);
        }
    }
    size_t depth()const { return count==1?0:1+std::max(left->depth(),right->depth()); }
};
struct TreeKeys {
    std::map<U,size_t> galois;size_t relin_level=0;
    void add(U g,size_t ell) { if(g!=1)galois[g]=std::max(galois[g],ell); }
    U bytes(size_t N)const {
        U out=16*N*relin_level*(relin_level+1);
        for(const auto& kv:galois)out+=16*N*kv.second*(kv.second+1);
        return out;
    }
    U full_bytes(size_t N,size_t L)const { return 16*N*L*(L+1)*(1+galois.size()); }
    KeyPlan plan()const { KeyPlan p;p.products.insert(1);for(const auto& kv:galois)p.autos.insert(kv.first);return p; }
};
inline S axis_stride(size_t k,int axis) { return axis==0?1:axis==1?S(k):S(k*k); }
inline void tree_plan(TreeKeys& plan,const Context& c,const Geometry& g,const TreeNode& node,size_t ell) {
    if(node.count==1)return;
    plan.relin_level=std::max(plan.relin_level,ell);
    for(size_t t=1;t<g.m;++t)plan.add(sigma(c,S(t*g.S)),ell);
    for(size_t t=1;t<g.k;++t)plan.add(sigma(c,S(t)*axis_stride(g.k,node.axes.zero)),ell);
    for(const auto* child:{node.left.get(),node.right.get()}) if(child->count>1) {
        tree_plan(plan,c,g,*child,ell+2);
        for(size_t j=1;j<g.k;j*=2)plan.add(sigma(c,-S(j)*axis_stride(g.k,child->axes.zero)),ell);
    }
    if(node.right->count>1)for(size_t t=1;t<g.m;++t)plan.add(sigma(c,-S(t*g.S)),ell);
}
inline Keys tree_keys(const Context& c,const Secret& s,const TreeKeys& plan,U seed,bool trim) {
    Keys out=client_keys(c,s,plan.plan(),false,seed);reformat(c,out);
    if(trim)for(auto& kv:out.autos) {
        const size_t maxell=plan.galois.at(kv.first);kv.second.digits.resize(maxell);
        for(auto& digit:kv.second.digits)for(auto* p:{&digit.b,&digit.a})
            for(size_t l=maxell;l<c.L;++l)Vec().swap(p->v[l]);
    }
    return out;
}
inline Dense qr_input(size_t d,U seed,size_t index) {
    // Frozen qr_orthogonal: dense uniform entries followed by two MGS passes.
    // This follows the supplied implementation; no Haar-distribution claim.
    Dense a(1,d,true);Rng rng{v5::stream_seed(seed,index,UINT64_C(0x494e505554))};
    for(auto& z:a.x)z=(2*rng.unit()-1)/std::sqrt(Real(d));
    for(size_t j=0;j<d;++j) {
        for(int pass=0;pass<2;++pass)for(size_t k=0;k<j;++k) {
            Real dot=0;for(size_t i=0;i<d;++i)dot+=a.at(0,i,k).real()*a.at(0,i,j).real();
            for(size_t i=0;i<d;++i)a.at(0,i,j)-=dot*a.at(0,i,k);
        }
        Real norm=0;for(size_t i=0;i<d;++i)norm+=std::norm(a.at(0,i,j));
        norm=std::sqrt(norm);require(norm>1e-12L,"QR rank deficiency");
        for(size_t i=0;i<d;++i)a.at(0,i,j)/=norm;
    }
    return a;
}
inline Pack tree_encode(Client& cl,const Dense& a,const Geometry& g,v5::Axes axes,bool col,size_t ell,U seed) {
    Pack out;out.reserve(g.m);
    for(size_t t=0;t<g.m;++t) {
        std::vector<Complex> slots(g.n,Complex(0));
        for(size_t I=0;I<g.m;++I)for(size_t offset=0;offset<g.V0;++offset) {
            const std::array<size_t,3> coord{offset%g.k,(offset/g.k)%g.k,offset/(g.k*g.k)};
            const size_t row=(col?(I+g.m-t)%g.m:I)*g.k+coord[axes.row];
            const size_t column=(col?I:(I+t)%g.m)*g.k+coord[axes.col];
            slots[I*g.S+offset]=a.at(0,row,column);
        }
        out.push_back(v5::drop(cl.encrypt(slots,mix(seed^mix(t))),ell));
    }
    return out;
}
struct TreeEvaluator {
    Engine& engine;const Geometry& g;Client& client;const std::array<Dense,4>& inputs;
    U seed;std::map<std::string,Ledger> ledgers;
    Ledger observed;
    TreeEvaluator(Engine& e,const Geometry& geometry,Client& cl,const std::array<Dense,4>& in,U s):
        engine(e),g(geometry),client(cl),inputs(in),seed(s) {}

    std::array<Pack,4> leaves;
    double edge_s=0,outer_s=0;
    // Use exactly the old traversal's leaf axis, orientation and level.
    void encode(const TreeNode& node,size_t ell,bool col=false) {
        if(node.count==1) {
            leaves.at(node.first)=tree_encode(client,inputs.at(node.first),g,node.axes,col,ell,
                                               mix(seed^mix(node.first)));
            return;
        }
        encode(*node.left,node.left->count==1?ell:ell+2,false);
        encode(*node.right,node.right->count==1?ell:ell+2,true);
    }
    Pack mask(Pack x,int axis) {
        const auto& c=engine.c;const size_t ell=x.at(0).b.v.size();
        require(ell>=2,"tree mask exhausted level");
        const Real alpha=Real(c.nt[ell-1].m.q)*delta/x[0].scale;
        std::vector<Complex> slots(g.n,Complex(0));
        const size_t stride=size_t(axis_stride(g.k,axis));
        for(size_t I=0;I<g.m;++I)for(size_t j=0;j<g.V0;++j)
            if((j/stride)%g.k==0)slots[I*g.S+j]=1;
        // Public mask encoding occurs once per edge, before per-ciphertext work.
        Poly p=coefficients(c,client_encode_coefficients(c.n,slots,alpha),ell);
        for(auto& ct:x) {
            ct=rescale(c,v5::ptmul(c,ct,p,alpha));
            require(std::abs(ct.scale/delta-1)<8*std::numeric_limits<Real>::epsilon(),"mask scale reset");
            ct.scale=delta;
        }
        return x;
    }
    Pack edge(Pack x,int axis) {
        x=mask(std::move(x),axis);
        for(auto& ct:x)for(size_t j=1;j<g.k;j*=2) {
            Ct rotated=engine.rotate(ct,-S(j)*axis_stride(g.k,axis));
            add_into(engine.c,ct,rotated);
        }
        return x;
    }
    void record(const std::string& name,const Ledger& counts,const Ledger& want) {
        assert_counts(counts,want);ledgers.emplace(name,counts);
        observed.MU+=counts.MU;observed.MAC+=counts.MAC;observed.MD+=counts.MD;
        observed.Fused+=counts.Fused;observed.RS+=counts.RS;observed.NTT+=counts.NTT;
        observed.iNTT+=counts.iNTT;observed.Partial+=counts.Partial;observed.FMM+=counts.FMM;
        observed.galois.insert(counts.galois.begin(),counts.galois.end());
        observed.products.insert(counts.products.begin(),counts.products.end());observed.relin.insert(counts.relin.begin(),counts.relin.end());
    }
    Ledger edge_counts(size_t ell,bool broadcast)const {
        Ledger want;want.RS=g.m;want.NTT=ell+2*(ell-1)*g.m;want.iNTT=2*g.m;
        if(broadcast) {
            const U lower=ell-1,calls=g.m*log2_exact(g.k);
            want.MU=want.MAC=calls;want.MD=2*calls;
            want.NTT+=(lower*lower+2*lower)*calls;want.iNTT+=(lower+2)*calls;
        }
        return want;
    }

    Pack evaluate(const TreeNode& node,size_t ell) {
        if(node.count==1)return std::move(leaves.at(node.first));
        auto child=[&](const TreeNode& n,bool right) {
            Pack x=evaluate(n,n.count==1?ell:ell+2);
            if(n.count>1) {
                Ledger edge_actual;
                const auto edge_start=Clock::now();
                { Capture capture(edge_actual);x=edge(std::move(x),n.axes.zero); }
                edge_s+=elapsed(edge_start);
                record(n.name+".edge",edge_actual,edge_counts(ell+1,true));
                if(right) {
                    Ledger converted,want;const U calls=g.m-1;
                    want.MU=want.MAC=calls;want.MD=2*calls;want.NTT=(ell*ell+2*ell)*calls;want.iNTT=(ell+2)*calls;
                    const auto outer_start=Clock::now();
                    { Capture capture(converted);for(size_t t=1;t<g.m;++t)x[t]=engine.rotate(x[t],-S(t*g.S)); }
                    outer_s+=elapsed(outer_start);
                    record(n.name+".outer_conversion",converted,want);
                }
            }
            return x;
        };
        Pack a=child(*node.left,false),b=child(*node.right,true);
        for(const auto* p:{&a,&b})for(const auto& ct:*p)
            require(ct.scale==delta&&ct.b.v.size()==ell&&ct.a.v.size()==ell,"tree product exact input scale/level");
        Options opts;opts.half_key=false;opts.inner_stride=axis_stride(g.k,node.axes.zero);
        Ledger counts;Pack out;
        { Capture capture(counts);out=engine.product(a,b,g,opts); }
        assert_keys(counts,key_plan(engine.c,g,opts));record(node.name,counts,expected(g,opts,ell));return out;
    }
};
struct TreeResult {
    v5::ErrorStats anchors,nonanchors;U key_bytes=0,full_key_bytes=0,keys=0;
    size_t output_level=0;double eval_s=0,decode_s=0;std::string digest,input_sha;Ledger counts;
};

struct TreeObservation : TreeResult {
    double encode_s=0,server_s=0,edge_s=0,outer_s=0,cleanup_s=0;
    Real scale_out=0;
};

struct TreeSession {
    Geometry g;
    Context c;
    Client cl;
    TreeNode root;
    size_t ell;
    TreeKeys plan;
    Keys keys;
    Engine engine;
    bool trim;

    static Geometry geometry(size_t N,size_t L,bool skew,bool drop) {
        require((N==1024||N==32768)&&(L==6||L==7),"tree test/production domain");
        require(!(skew&&drop),"skew already reaches terminal level 1");
        const size_t m=N==1024?8:32,k=N==1024?4:8;
        return Geometry(N,m*k,m,k,1,1);
    }
    static std::vector<unsigned> bits(size_t L) {
        std::vector<unsigned> q(L,40);q.at(0)=60;return q;
    }
    TreeKeys make_plan() const {
        TreeKeys p;tree_plan(p,c,g,root,ell);return p;
    }
    void prepare(const TreeNode& node,size_t level) {
        if(node.count==1)return;
        Options opts;opts.half_key=false;opts.inner_stride=axis_stride(g.k,node.axes.zero);
        engine.prepare(g,opts,level);
        prepare(*node.left,level+2);prepare(*node.right,level+2);
    }
    TreeSession(const Flint& fl,size_t N,size_t L,bool skew,bool drop,bool trimmed,
                U secret_seed,U key_seed):
        g(geometry(N,L,skew,drop)),c(N,bits(L),60),cl(c,secret_seed),root(0,4,{0,1,2},"root",skew),
        ell(L-2*(root.depth()-1)-(drop?2:0)),plan(make_plan()),
        keys(tree_keys(c,cl.secret,plan,key_seed,trimmed)),engine(c,fl,keys),trim(trimmed) {
        require(g.B==1&&g.V0==g.S,"equal-axis tree geometry");
        require(plan.galois.size()+1==(N==32768?(skew?52:59):(skew?18:21)),"tree exact key union");
        prepare(root,ell);
    }
    TreeObservation run(U seed,bool enforce_gate) {
        const size_t d=g.d,k=g.k,m=g.m,N=g.N,L=c.L;
        std::array<Dense,4> in{qr_input(d,seed,0),qr_input(d,seed,1),qr_input(d,seed,2),qr_input(d,seed,3)};
        const Dense ref=oracle(oracle(oracle(in[0],in[1]),in[2]),in[3]);
        TreeEvaluator evaluator(engine,g,cl,in,seed);
        TreeObservation r;
        cl.times={};cl.decrypt_seconds=0;meters={};v5::s12_times={};
        auto start=Clock::now();
        evaluator.encode(root,ell);
        r.encode_s=elapsed(start);

        start=Clock::now();
        Pack out=evaluator.evaluate(root,ell);
        if(L==7) {
            const size_t before=out[0].b.v.size();Ledger mask_actual;
            const auto cleanup_start=Clock::now();
            { Capture capture(mask_actual);out=evaluator.mask(std::move(out),root.axes.zero); }
            r.cleanup_s=elapsed(cleanup_start);
            evaluator.record("root.cleanup",mask_actual,evaluator.edge_counts(before,false));
        }
        r.server_s=elapsed(start);
        r.eval_s=r.encode_s+r.server_s;
        r.edge_s=evaluator.edge_s;r.outer_s=evaluator.outer_s;

        // Keep slots until the checks, so neither error accumulation nor
        // the optional scan of the other slots enters the decode timer.
        start=Clock::now();
        Dense decoded(1,d,true);
        std::vector<std::vector<Complex>> slots(m);
        for(size_t t=0;t<m;++t) {
            slots[t]=cl.decrypt(out.at(t));
            for(size_t I=0;I<m;++I)for(size_t j=0;j<k*k;++j)
                decoded.at(0,I*k+j%k,((I+t)%m)*k+j/k)=slots[t][I*g.S+j];
        }
        r.decode_s=elapsed(start);

        r.output_level=out.at(0).b.v.size();r.scale_out=out.at(0).scale;
        require(out.size()==m&&r.output_level==(ell==L-2?3:1),"tree terminal level");
        require(r.scale_out==(L==7?delta:delta*delta/c.nt[ell-1].m.q),"tree terminal scale");
        for(const auto& ct:out)
            require(ct.b.v.size()==r.output_level&&ct.a.v.size()==r.output_level&&
                    ct.scale==r.scale_out&&std::isfinite(ct.scale)&&ct.scale>0,"tree output limbs or scale");
        require(r.edge_s+r.outer_s+r.cleanup_s<=r.server_s,"tree timer overlap");
        r.key_bytes=trim?plan.bytes(N):plan.full_bytes(N,L);r.full_key_bytes=plan.full_bytes(N,L);
        r.keys=plan.galois.size()+1;r.digest=ciphertext_digest(out);
        r.counts=evaluator.observed;assert_keys(r.counts,plan.plan());
        const std::string input_hash=input_digest(in[0],in[1])+input_digest(in[2],in[3]);
        r.input_sha=sha256_bytes(std::vector<uint8_t>(input_hash.begin(),input_hash.end()));
        for(size_t j=0;j<ref.x.size();++j)r.anchors.add(decoded.x[j],ref.x[j]);
        if(L==7)for(const auto& v:slots)for(size_t I=0;I<m;++I)for(size_t j=k*k;j<g.S;++j)
            r.nonanchors.add(v[I*g.S+j],0);
        require(r.anchors.n==d*d&&r.nonanchors.n==(L==7?m*g.n-d*d:0),"tree entry count");
        if(enforce_gate) {
            require(r.anchors.maximum<=1e-3L,"tree anchor error gate");
            require(L!=7||r.nonanchors.maximum<=1e-4L,"tree cleaned non-anchor error gate");
        }
        return r;
    }
};

// Keep the unit-test API and its per-trial key seeds.
inline TreeResult run_tree(const Flint& fl,size_t N,size_t L,bool skew,U seed,bool trim=true,
                           bool enforce_gate=true,bool drop_leaves=false) {
    TreeSession session(fl,N,L,skew,drop_leaves,trim,seed,mix(seed));
    return session.run(seed,enforce_gate);
}
} // namespace r2
