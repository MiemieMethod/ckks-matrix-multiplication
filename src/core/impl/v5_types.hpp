#pragma once
#include "backend_v5.hpp"
#include "mini_json.hpp"
#include <cstring>
#include <fcntl.h>
#include <cerrno>
#include <exception>
#include <mutex>
#include <locale>
#include <csignal>
#include <atomic>
#if defined(__linux__) && defined(__GLIBC__)
#include <malloc.h>
#endif

namespace v5 {
using namespace unified;
using pj::J;
using Pack=std::vector<Ct>;
J num(U x){return J::num(std::to_string(x));}
std::string decimal(Real x){require(std::isfinite(x),"nonfinite checkpoint real");std::ostringstream s;s.imbue(std::locale::classic());s<<std::setprecision(std::numeric_limits<Real>::max_digits10)<<x;return s.str();}
J real(Real x){return std::isfinite(x)?J::num(decimal(x)):J();}
template<class C> J integers(const C& c){J a=J::arr();for(auto v:c)a.a.push_back(num(v));return a;}
std::string text_or(const J& j,const std::string& k,const std::string& d){return j.has(k)&&j.at(k).kind!=J::Null?j.at(k).string():d;}
U uint_or(const J& j,const std::string& k,U d){return j.has(k)?j.at(k).u():d;}
bool bool_or(const J& j,const std::string& k,bool d){return j.has(k)?j.at(k).boolean():d;}
void save_new(const std::string& path,const J& j){
    const std::string data=pj::dump(j)+"\n";int fd=::open(path.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);
    require(fd>=0,"result path must be new: "+path);std::size_t done=0;
    while(done<data.size()){ssize_t n=::write(fd,data.data()+done,data.size()-done);if(n<0&&errno==EINTR)continue;if(n<=0){::close(fd);throw std::runtime_error("result write failure; partial file preserved");}done+=std::size_t(n);}
    int ok=::fsync(fd);int cl=::close(fd);require(ok==0&&cl==0,"result flush failure; file preserved");
}

struct Config {
    J raw;std::string id,mode,input_mode;std::size_t N,d,q,D,batch,H,L,slab;unsigned pbits,sbits;std::vector<unsigned> qbits;int threads;
    explicit Config(const J& j):raw(j){
        require(text_or(j,"schema","")=="unified-bench-v5-request-v1","request schema");
        id=j.at("scope_id").string();mode=j.at("mode").string();input_mode=text_or(j,"input_mode","dense_uniform");
        N=j.at("N").u();d=j.at("d").u();q=j.at("q").u();D=j.at("D").u();batch=j.at("bprime").u();H=j.at("H").u();
        slab=j.at("m_s").u();pbits=unsigned(j.at("pbits").u());sbits=unsigned(j.at("scale_bits").u());threads=int(j.at("threads").u());
        for(const J& v:j.at("qbits").a){qbits.push_back(unsigned(v.u()));}
        L=qbits.size();
        require(N==8192||N==16384||N==32768,"production N domain");
        require(power2(d)&&d<=512&&power2(q)&&q>=2&&q<=8&&D==d/q&&D>=2,"profile d/D/q");
        require(batch>0&&N/2%(D*q*q*q)==0&&batch<=N/2/d,"profile or LHJ capacity");
        require(H==2||H==4||H==8,"H domain");require(H==2||N>=16384,"H4/H8 security domain");
        require(L>=2&&L<=14&&uint_or(j,"L",L)==L,"explicit chain length");
        require(slab>0&&D%slab==0,"m_s divides D");require(threads==1||threads==2||threads==4||threads==8,"T domain");
        require(pbits>=20&&pbits<=60&&sbits>=20&&sbits<=50,"bit ranges");for(unsigned b:qbits)require(b>=20&&b<=60,"q bit range");
        require(mode=="paired_timing"||mode=="paired_precision"||mode=="single_rss"||mode=="p1_diagnostic","mode");
        require(input_mode=="dense_uniform"||input_mode=="qr_orthogonal"||input_mode=="direct_uniform_unit","input mode");
        if(input_mode=="direct_uniform_unit")require(H==2,"direct uniform operation inputs require H2");
        if(H>2)require(input_mode=="qr_orthogonal","multihop requires QR orthogonal input");
        require(j.at("routes").kind==J::Arr&&!j.at("routes").a.empty(),"routes");
        if(mode=="single_rss")require(j.at("routes").a.size()==1,"single_rss exactly one route");
        require(uint_or(j,"warmups",0)<=100&&uint_or(j,"timed_runs",1)<=100,"repeat bounds");
        if(mode=="paired_timing"||mode=="single_rss")require(uint_or(j,"timed_runs",1)>0,"timing requires measured repeat");
        require(uint_or(j,"precision_trials",10)<=100,"precision trial bounds");
        if(mode=="paired_precision"||mode=="p1_diagnostic")require(uint_or(j,"precision_trials",10)>0,"precision mode requires trials");
    }
    Real delta()const{return std::ldexp(1.0L,sbits);}
};
struct Route {
    std::string id,family,key_mode,scale_mode,schedule,operation,output_mode,operation_input,hybrid_side,unsupported;bool onward=false;
    explicit Route(const J& j,const Config& f){
        id=j.at("id").string();family=j.at("family").string();if(family=="LHJ")family="LHJ26";
        key_mode=text_or(j,"key_mode",text_or(j,"variant","Std"));scale_mode=text_or(j,"scale_mode","lambda1");
        if(scale_mode=="iso"){scale_mode=text_or(f.raw,"iso_selection","");if(scale_mode.empty())unsupported="iso requires externally selected iso_sym or iso_asym";}
        schedule=text_or(j,"schedule",f.H==2?"single":"balanced");
        if(schedule=="Bal"||schedule=="bal")schedule="balanced";
        if(schedule=="Skew")schedule="skew";
        operation=text_or(j,"operation",text_or(f.raw,"operation","product"));
        if(operation=="matmul"||operation=="p1_dft_noise")operation="product";
        if(operation=="activation_f1_x2_plus_half")operation="f1";
        if(operation=="activation_f2_x_minus_x3_over3")operation="f2";
        if(operation=="colrow_mixed_H4"||operation=="colrow_hybrid_tree")operation="colrow_tree";
        if(operation=="bsgs"||operation=="rectangular")operation="rectangular_bsgs";
        output_mode=text_or(j,"output_mode",family=="R1"?"anchor_only":"canonical");
        if(bool_or(j,"final_mask",false)){output_mode="final_masked";}
        onward=bool_or(j,"onward",bool_or(f.raw,"onward",operation!="product"));
        operation_input=text_or(j,"operation_input",text_or(j,"input_stage",text_or(f.raw,"operation_input",text_or(f.raw,"input_stage","canonical_output"))));
        hybrid_side=text_or(j,"hybrid_side",text_or(f.raw,"hybrid_side",""));
        if(operation_input!="canonical_output"&&operation_input!="encrypted_product")unsupported="operation_input must be canonical_output or explicit encrypted_product";
        if(family!="LHJ26"&&family!="Old"&&family!="3B"&&family!="R1"&&family!="3A-ColRow")unsupported="unknown or frozen family";
        if(family!="LHJ26"&&f.batch>f.N/2/(f.D*f.q*f.q*f.q))unsupported="folded route batch exceeds capacity; no truncation";
        if(key_mode!="Std"&&key_mode!="Prod"&&key_mode!="Prod_PairSwitch")unsupported="unknown key mode";
        if(key_mode=="Prod_PairSwitch"&&family!="R1")unsupported="PairSwitch is implemented only for inverse-closed R1 top group";
        if(scale_mode!="lambda1"&&scale_mode!="lambdaq"&&scale_mode!="iso_sym"&&scale_mode!="iso_asym")unsupported="scale mode unresolved or unsupported";
        if(family=="LHJ26"&&scale_mode!="lambda1")unsupported="LHJ26 defined baseline uses lambda1";
        if(family!="Old"&&scale_mode=="lambdaq")unsupported="physical lambdaq gain is defined only for Old";
        if(schedule!="single"&&schedule!="balanced"&&schedule!="skew")unsupported="unknown tree schedule";
        if((f.H==2&&schedule!="single")||(f.H>2&&schedule=="single")||(schedule=="skew"&&f.H!=8))unsupported="schedule/H mismatch; skew is join(RAssoc4,RAssoc4)";
        if(operation!="product"&&operation!="transpose"&&operation!="hadamard"&&operation!="f1"&&operation!="f2"&&operation!="colrow_tree"&&operation!="rectangular_bsgs")unsupported="operation not implemented";
        if(family=="LHJ26"&&operation!="product"&&operation!="rectangular_bsgs")unsupported="additional LHJ operations outside admitted implementation scope";
        if(family=="3A-ColRow"&&(operation!="colrow_tree"||f.H!=4||key_mode!="Std"))unsupported="ColRow currently requires Std H4 colrow_tree";
        if(family=="3A-ColRow"&&hybrid_side!="left"&&hybrid_side!="right"&&hybrid_side!="both")unsupported="ColRow requires explicit hybrid_side left or right (both is supplementary only)";
        if(operation=="colrow_tree"&&family!="3A-ColRow")unsupported="colrow_tree requires 3A-ColRow family";
        if(family!="R1"&&output_mode!="canonical")unsupported="non-R1 output mode must be canonical";
        if(family=="R1"&&output_mode!="anchor_only"&&output_mode!="final_masked"&&output_mode!="clean_root"&&output_mode!="pre_mask"&&output_mode!="skip_mask")unsupported="R1 output mode or optional constant-subtraction shortcut not implemented";
        if(operation!="product"&&operation!="colrow_tree"&&f.H!=2)unsupported="additional-operation input graph requires H2 encrypted product";
        if((output_mode=="pre_mask"||output_mode=="skip_mask")&&operation!="f1"&&operation!="f2")unsupported="pre/skip mask applies only to activation";
        if(f.input_mode=="direct_uniform_unit"&&!direct_output())unsupported="direct_uniform_unit requires a direct canonical Output extra operation";
    }
    bool prod()const{return key_mode=="Prod"||key_mode=="Prod_PairSwitch";}
    bool pair()const{return key_mode=="Prod_PairSwitch";}
    bool extra()const{return operation=="transpose"||operation=="hadamard"||operation=="f1"||operation=="f2";}
    bool rectangular()const{return operation=="rectangular_bsgs";}
    bool direct_output()const{return extra()&&operation_input=="canonical_output";}
    Real output_input_scale(const Config& f,const Context& c)const{return (scale_mode=="lambda1"?1:Real(f.q))*f.delta()*f.delta()/Real(c.nt[c.L-1].m.q);}
    bool native_colrow(std::size_t first,std::size_t H)const{return family=="3A-ColRow"&&H==2&&(hybrid_side=="both"||(hybrid_side=="left"&&first==0)||(hybrid_side=="right"&&first==2));}
    std::size_t lambda(const Config& f)const{return family=="Old"&&scale_mode=="lambdaq"?f.q:1;}
    Real leaf_scale(const Config& f,Role role)const{
        if(scale_mode=="iso_sym")return std::sqrt(Real(f.q))*f.delta();
        if(scale_mode=="iso_asym")return role==Role::Left?f.q*f.delta():f.delta();
        return f.delta();
    }
    Real edge_scale(const Config& f,Role role,Real input,bool native=false)const{
        if(scale_mode=="iso_sym"||scale_mode=="iso_asym")return leaf_scale(f,role);
        return scale_mode=="lambdaq"||native?f.delta():input;
    }
};
struct Axes {int row=0,col=1,zero=2;Axes left()const{return {row,zero,col};}Axes right()const{return {zero,col,row};}Axes transpose()const{return {col,row,zero};}bool operator==(const Axes& x)const{return row==x.row&&col==x.col&&zero==x.zero;}};
struct Value {Pack ct;Axes axes;std::string state="output",route="3B";Role role=Role::Output;Real payload_factor=1;bool native_colrow_output=false;};
struct Tree {
    std::size_t first,H;Axes axes;std::string name;std::unique_ptr<Tree> l,r;
    Tree(std::size_t f,std::size_t h,Axes a,std::string s,const std::string& schedule="balanced") :first(f),H(h),axes(a),name(std::move(s)){
        if(h>1){std::size_t lh=schedule=="rassoc"?1:h/2;std::string child=schedule=="skew"?"rassoc":schedule;
            l=std::make_unique<Tree>(f,lh,a.left(),name+".L",child);r=std::make_unique<Tree>(f+lh,h-lh,a.right(),name+".R",child);}
    }
};

// Fixed slots are allocated before evaluation. Each OpenMP worker only writes
// its own slot. Current operation changes only between joined parallel regions.
// No JSON construction, streams, lock, allocator or global counter in hook().
struct Audit {
    enum E {KS,RS,NT,IT,GEMM,PLAIN_NT,EVCOUNT};
    struct Frame {std::string name;U expected_ks=0,expected_rs=0,expected_plain_nt=0;std::set<U> expected_g,expected_r,expected_p;bool declared=false;};
    const std::size_t maxops=512;std::size_t T,K,next=0,current=0;std::vector<int> gi,pi_;std::vector<U> ids_g,ids_p;
    std::vector<U> data;std::vector<Frame> frames;bool enabled=false;bool unknown=false;
    Audit(const Context& c,const KeyPlan& p,int threads):T(std::size_t(threads)),K(p.autos.size()+p.products.size()),gi(2*c.n,-1),pi_(2*c.n,-1),frames(maxops){
        std::size_t i=0;for(U g:p.autos){gi[g]=int(i++);ids_g.push_back(g);}for(U g:p.products){pi_[g]=int(i++);ids_p.push_back(g);}data.resize(maxops*T*(K+EVCOUNT+1));
    }
    void reset(){require(!enabled,"audit reset during eval");std::fill(data.begin(),data.end(),0);next=0;unknown=false;for(auto& f:frames)f=Frame{};}
    void hook(const char* event,U g,std::size_t) noexcept {
        if(!enabled)return;
        std::size_t tid=0;
#ifdef _OPENMP
        tid=std::size_t(omp_get_thread_num());
#endif
        if(tid>=T)return;
        U* p=data.data()+(current*T+tid)*(K+EVCOUNT+1);
        int e=-1;if(std::strcmp(event,"KS.end")==0)e=KS;else if(std::strcmp(event,"Rescale.end")==0)e=RS;
        else if(std::strcmp(event,"NTT")==0)e=NT;else if(std::strcmp(event,"iNTT")==0)e=IT;else if(std::strcmp(event,"PPMM_ORBIT")==0)e=GEMM;else if(std::strcmp(event,"PlainExpandNTT")==0)e=PLAIN_NT;
        if(e>=0){++p[std::size_t(e)];return;}
        bool gal=std::strcmp(event,"GaloisKeyRequest")==0,prod=std::strcmp(event,"RelinKeyRequest")==0||std::strcmp(event,"ProductKeyRequest")==0;
        if(gal||prod){int k=g<gi.size()?(gal?gi[g]:pi_[g]):-1;if(k<0)++p[EVCOUNT+K];else ++p[EVCOUNT+std::size_t(k)];}
    }
    std::vector<U> sum(std::size_t op)const{std::vector<U> v(K+EVCOUNT+1);for(std::size_t t=0;t<T;++t)for(std::size_t i=0;i<v.size();++i)v[i]+=data[(op*T+t)*v.size()+i];return v;}
    struct Totals {U ks=0,rs=0,expected_ks=0,expected_rs=0;std::set<U> g,r,p,eg,er,ep;J operations=J::arr();};
    Totals validate()const{
        Totals out;for(std::size_t op=0;op<next;++op){auto v=sum(op);const Frame& f=frames[op];require(f.declared,"audit incomplete operation "+f.name);
            std::set<U> g,r,p;std::size_t i=0;for(U k:ids_g){if(v[EVCOUNT+i++])g.insert(k);}for(U k:ids_p){if(v[EVCOUNT+i++])(k==1?r:p).insert(k);}
            bool pass=v[KS]==f.expected_ks&&v[RS]==f.expected_rs&&v[PLAIN_NT]==f.expected_plain_nt&&g==f.expected_g&&r==f.expected_r&&p==f.expected_p&&v[EVCOUNT+K]==0;
            J j=J::obj();j["operation"]=J(f.name);j["KS"]=num(v[KS]);j["expected_KS"]=num(f.expected_ks);j["Rescale"]=num(v[RS]);j["expected_Rescale"]=num(f.expected_rs);j["G"]=integers(g);j["R"]=integers(r);j["P"]=integers(p);j["expected_G"]=integers(f.expected_g);j["expected_R"]=integers(f.expected_r);j["expected_P"]=integers(f.expected_p);j["pass"]=J::boolean(pass);j["NTT"]=num(v[NT]);j["iNTT"]=num(v[IT]);j["PPMM_ORBIT"]=num(v[GEMM]);out.operations.a.push_back(j);
            require(pass,"AUDIT_FAILED "+f.name+" KS="+str(v[KS])+"/"+str(f.expected_ks)+" RS="+str(v[RS])+"/"+str(f.expected_rs)+" PlainExpandNTT="+str(v[PLAIN_NT])+"/"+str(f.expected_plain_nt)+"; typed sets checked exactly");
            out.operations.a.back()["PlainExpandNTT"]=num(v[PLAIN_NT]);out.operations.a.back()["expected_PlainExpandNTT"]=num(f.expected_plain_nt);
            out.ks+=v[KS];out.rs+=v[RS];out.expected_ks+=f.expected_ks;out.expected_rs+=f.expected_rs;out.g.insert(g.begin(),g.end());out.r.insert(r.begin(),r.end());out.p.insert(p.begin(),p.end());out.eg.insert(f.expected_g.begin(),f.expected_g.end());out.er.insert(f.expected_r.begin(),f.expected_r.end());out.ep.insert(f.expected_p.begin(),f.expected_p.end());
        }return out;
    }
};
struct Operation {
    Audit& a;std::size_t index;
    Operation(Audit& x,const std::string& name):a(x),index(a.next++){require(index<a.maxops,"audit operation capacity");a.current=index;a.frames[index].name=name;}
    void finish(U ks,U rs){auto& f=a.frames[index];f.expected_ks=ks;f.expected_rs=rs;f.declared=true;}
    void keys(const std::set<U>& g,bool relin=false,const std::set<U>& products={}){auto& f=a.frames[index];f.expected_g=g;f.expected_r=relin?std::set<U>{1}:std::set<U>{};f.expected_p=products;}
    void plain_nt(U n){a.frames[index].expected_plain_nt=n;}
};

template<class F> void parallel_for(std::size_t n,int threads,F&& fn){
    std::exception_ptr error;std::mutex m;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if(threads>1)
#endif
    for(std::size_t i=0;i<n;++i){try{fn(i);}catch(...){std::lock_guard<std::mutex> lock(m);if(!error)error=std::current_exception();}}
    if(error)std::rethrow_exception(error);
}
} // v5
