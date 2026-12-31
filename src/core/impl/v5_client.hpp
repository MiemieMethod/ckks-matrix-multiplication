#pragma once
// All matrix-bearing and secret-bearing helpers are client-only. No function
// in precision_ops.hpp calls these functions or stores their results in Server.
U stream_seed(U seed,U index,U domain){return mix(seed^mix(index+domain));}
Matrix dense_input(const Config& f,U seed,std::size_t index,bool qr){
    Matrix a(f.batch,f.d,f.d);Rng rng{stream_seed(seed,index,UINT64_C(0x494e505554))};
    Real bound=f.input_mode=="direct_uniform_unit"&&index<2?1:1/std::sqrt(static_cast<Real>(f.d));for(auto& x:a.x)x=(2*rng.unit()-1)*bound;
    if(qr){
        // QR by twice-reorthogonalized modified Gram-Schmidt. All real; no
        // encoding, ciphertext, slot identity, or target algorithm is involved.
        for(std::size_t bs=0;bs<f.batch;++bs)for(std::size_t j=0;j<f.d;++j){
            for(int pass=0;pass<2;++pass)for(std::size_t k=0;k<j;++k){Real dot=0;for(std::size_t i=0;i<f.d;++i)dot+=a.at(bs,i,k)*a.at(bs,i,j);for(std::size_t i=0;i<f.d;++i)a.at(bs,i,j)-=dot*a.at(bs,i,k);}
            Real norm=0;for(std::size_t i=0;i<f.d;++i)norm+=a.at(bs,i,j)*a.at(bs,i,j);norm=std::sqrt(norm);require(norm>1e-12L,"QR rank deficiency");for(std::size_t i=0;i<f.d;++i)a.at(bs,i,j)/=norm;
        }
    }return a;
}
Matrix dense_reference(const Matrix& a,const Matrix& b){
    require(a.batches==b.batches&&a.cols==b.rows,"independent dense reference shape");Matrix out(a.batches,a.rows,b.cols);
    // Compensated dense dot products, deliberately independent of all encodings.
    for(std::size_t bs=0;bs<a.batches;++bs)for(std::size_t i=0;i<a.rows;++i)for(std::size_t j=0;j<b.cols;++j){
        Real sum=0,correction=0;for(std::size_t k=0;k<a.cols;++k){Real y=a.at(bs,i,k)*b.at(bs,k,j)-correction,t=sum+y;correction=(t-sum)-y;sum=t;}out.at(bs,i,j)=sum;
    }return out;
}
Matrix ref_transpose(const Matrix& x){Matrix y(x.batches,x.cols,x.rows);for(std::size_t b=0;b<x.batches;++b)for(std::size_t i=0;i<x.rows;++i)for(std::size_t j=0;j<x.cols;++j)y.at(b,j,i)=x.at(b,i,j);return y;}
Matrix ref_hadamard(Matrix a,const Matrix& b){require(a.x.size()==b.x.size(),"Hadamard ref");for(std::size_t i=0;i<a.x.size();++i)a.x[i]*=b.x[i];return a;}
Matrix ref_activation(Matrix a,bool cubic){for(auto& x:a.x)x=cubic?x-x*x*x/3:x*x+0.5L;return a;}

std::vector<Complex> clean_slots(const Config& f,const Matrix& mat,Role role,std::size_t k,bool mixed=false){
    std::size_t B=f.N/2/(f.D*f.q*f.q*f.q),b=B*f.q*f.q;std::vector<Complex> slots(f.N/2);
    U ge=1,tk=powmod(5,b*k,2*f.N);
    for(std::size_t j=0;j<slots.size();++j,ge=ge*5%(2*f.N)){
        std::size_t bs=j%B;if(bs>=f.batch)continue;std::size_t a=(j/B)%f.q,e=(j/(B*f.q))%f.q,I=(j/b)%f.D,h=j/(b*f.D),Jout=(I+k)%f.D;
        if(role==Role::Output)slots[j]=mat.at(bs,I*f.q+a,Jout*f.q+e);
        else if(!mixed&&role==Role::Left)slots[j]=mat.at(bs,I*f.q+a,Jout*f.q+(h+(I+k>=f.D))%f.q);
        else if(!mixed)slots[j]=mat.at(bs,I*f.q+h,Jout*f.q+e);
        else for(std::size_t t=0;t<f.q;++t){U exponent=(role==Role::Left?ge*tk*t:ge*(2*f.N-t))%(2*f.N);Complex basis=std::polar(1.0L,pi*static_cast<Real>(exponent)/f.N);
            slots[j]+=basis*(role==Role::Left?mat.at(bs,I*f.q+a,Jout*f.q+t):mat.at(bs,I*f.q+t,Jout*f.q+e)/static_cast<Real>(f.q));
        }
    }return slots;
}
std::vector<Complex> r1_slots(const Config& f,const Matrix& mat,Axes ax,std::size_t k,bool anchors){
    std::vector<Complex> slots(f.N/2);std::size_t Souter=slots.size()/f.D,cube=f.q*f.q*f.q;
    for(std::size_t j=0;j<slots.size();++j){std::size_t I=j/Souter,t=j%Souter,bs=t/cube;std::array<std::size_t,3>a{t%f.q,(t/f.q)%f.q,(t/(f.q*f.q))%f.q};
        if(bs<f.batch&&(!anchors||a[ax.zero]==0))slots[j]=mat.at(bs,I*f.q+a[ax.row],((I+k)%f.D)*f.q+a[ax.col]);
    }return slots;
}

struct Client {
    const Context& c;const Config& f;Secret secret;U seed;
    Client(const Context& ctx,const Config& cfg,U s):c(ctx),f(cfg),secret(client_secret(ctx,stream_seed(s,0,UINT64_C(0x534543524554)))),seed(s){}
    Value encrypt(const Matrix& mat,const Route& route,Role role,Axes axes,std::size_t index,Real specified_scale=0)const{
        Value v;v.route=route.family=="Old"?(route.scale_mode=="lambdaq"?"Old-lambdaq":"Old-lambda1"):route.family=="3A-ColRow"?"3B":route.family;
        v.role=role;v.axes=axes;v.state=role==Role::Output?(route.family=="R1"?"anchor":"output"):"expanded";v.payload_factor=role==Role::Right?route.lambda(f):1;
        Shape sh(f.N,f.d,route.family=="LHJ26"?1:f.q,f.batch,f.d);Rng rng{stream_seed(seed,index,UINT64_C(0x454e4352595054))};Real scale=specified_scale>0?specified_scale:route.leaf_scale(f,role);
        for(std::size_t k=0;k<sh.D;++k){auto slots=route.family=="R1"?r1_slots(f,mat,axes,k,role==Role::Output):(route.family=="3B"||route.family=="3A-ColRow")?clean_slots(f,mat,role,k):packed_slots(sh,mat,role,k);
            for(auto& z:slots){z*=v.payload_factor;}
            Ct ct=client_encrypt(c,secret,client_encode(c,slots,scale),false,rng);ct.scale=scale;v.ct.push_back(std::move(ct));
        }return v;
    }
    Pack colrow_inputs(const Matrix& m,bool columns,std::size_t index,Real scale)const{
        Pack out;std::size_t B=f.N/2/(f.D*f.q*f.q*f.q),b=B*f.q*f.q;Rng rng{stream_seed(seed,index,UINT64_C(0x434f4c524f57))};
        for(std::size_t k=0;k<f.d;++k){std::vector<Complex> slots(f.N/2);
            for(std::size_t j=0;j<slots.size();++j){std::size_t bs=j%B;if(bs>=f.batch)continue;std::size_t I=(j/b)%f.D,a=(j/B)%f.q,e=(j/(B*f.q))%f.q;slots[j]=columns?m.at(bs,I*f.q+a,k):m.at(bs,k,I*f.q+e);}
            Ct ct=client_encrypt(c,secret,client_encode(c,slots,scale),false,rng);ct.scale=scale;out.push_back(std::move(ct));
        }return out;
    }
};

// Compensated Gram residual, then a converged symmetric Jacobi eigensolve.
// All work is client-side, outside timers and hook observation.
J qr_residual(const Matrix& x){
    Real max_spectral=0,max_frob=0,max_entry=0;bool all_converged=true;std::size_t max_sweeps=0,n=x.rows;
    for(std::size_t bs=0;bs<x.batches;++bs){std::vector<Real> a(n*n);Real frob2=0;
        for(std::size_t i=0;i<n;++i)for(std::size_t j=i;j<n;++j){Real sum=0,cor=0;for(std::size_t k=0;k<n;++k){Real y=x.at(bs,k,i)*x.at(bs,k,j)-cor,t=sum+y;cor=(t-sum)-y;sum=t;}sum-=i==j?1:0;a[i*n+j]=a[j*n+i]=sum;frob2+=(i==j?1:2)*sum*sum;max_entry=std::max(max_entry,std::abs(sum));}
        Real frob=std::sqrt(frob2);max_frob=std::max(max_frob,frob);bool converged=frob==0;std::size_t sweep=0;
        for(;sweep<80&&!converged;++sweep){Real off2=0;for(std::size_t p=0;p<n;++p)for(std::size_t q=p+1;q<n;++q)off2+=2*a[p*n+q]*a[p*n+q];
            const Real tol=128*std::numeric_limits<Real>::epsilon()*frob;converged=std::sqrt(off2)<=tol;if(converged)break;
            Real threshold=sweep<5?std::sqrt(off2)/Real(5*n*n):tol/Real(n);
            for(std::size_t p=0;p<n;++p)for(std::size_t q=p+1;q<n;++q){Real apq=a[p*n+q];if(std::abs(apq)<=threshold)continue;
                Real tau=(a[q*n+q]-a[p*n+p])/(2*apq),t=std::copysign(1.0L,tau)/(std::abs(tau)+std::sqrt(1+tau*tau)),cs=1/std::sqrt(1+t*t),sn=t*cs;
                Real app=a[p*n+p],aqq=a[q*n+q];a[p*n+p]=app-t*apq;a[q*n+q]=aqq+t*apq;a[p*n+q]=a[q*n+p]=0;
                for(std::size_t k=0;k<n;++k)if(k!=p&&k!=q){Real akp=a[k*n+p],akq=a[k*n+q];a[k*n+p]=a[p*n+k]=cs*akp-sn*akq;a[k*n+q]=a[q*n+k]=sn*akp+cs*akq;}
            }
        }
        max_sweeps=std::max(max_sweeps,sweep);all_converged&=converged;if(converged)for(std::size_t i=0;i<n;++i)max_spectral=std::max(max_spectral,std::abs(a[i*n+i]));
    }
    J j=J::obj();j["spectral_norm"]=all_converged?real(max_spectral):J();j["jacobi_converged"]=J::boolean(all_converged);j["sweeps"]=num(max_sweeps);j["frobenius_upper_bound"]=real(max_frob);j["max_entry"]=real(max_entry);j["method"]=J("compensated long-double Gram residual and cyclic symmetric Jacobi; empirical floating-point estimate");require(all_converged,"QR spectral residual eigensolve did not converge");return j;
}
struct ErrorStats {
    U n=0,nearzero=0;Real maximum=0,squared=0,relative=0;
    void add(Complex value,Complex reference){Real e=std::abs(value-reference);require(std::isfinite(e),"nonfinite semantic error");++n;maximum=std::max(maximum,e);squared+=e*e;relative=std::max(relative,e/std::max(std::abs(reference),1e-12L));if(std::abs(reference)<1e-12L)++nearzero;}
    Real rms()const{return n?std::sqrt(squared/Real(n)):0;}
    J json()const{J j=J::obj();j["count"]=num(n);j["max_abs_error"]=real(maximum);j["rms_abs_error"]=real(rms());j["precision_bits"]=maximum?real(-std::log2(maximum)):J();j["relative_precision_bits"]=relative?real(-std::log2(relative)):J();j["max_rel_error"]=real(relative);j["near_zero_reference_count"]=num(nearzero);j["relative_denominator_floor"]=real(1e-12L);j["zero_error"]=J::boolean(maximum==0);return j;}
};
J observe(const Client& client,const Value& x,const Matrix& reference){
    require(!precision_hook,"metrics may not run while server audit hook installed");const auto& c=client.c;const auto& f=client.f;
    bool old=x.route=="Old-lambda1"||x.route=="Old-lambdaq",r1=x.route=="R1",lhj=x.route=="LHJ26";
    const std::size_t q=lhj?1:f.q,D=lhj?f.d:f.D;Shape sh(f.N,f.d,q,f.batch,f.d);
    ErrorStats physical,matrix,sampled,inactive;Real head=std::numeric_limits<Real>::infinity(),max_valid=0,max_junk=0,parseval_max=0;J scales=J::arr(),heads=J::arr();
    for(std::size_t k=0;k<x.ct.size();++k){const Ct& ct=x.ct[k];Poly decrypted=client_decrypt(c,client.secret,ct);auto slots=client_decode(c,decrypted,ct.scale);
        auto expected=r1?r1_slots(f,reference,x.axes,k,true):old||lhj?packed_slots(sh,reference,Role::Output,k):clean_slots(f,reference,Role::Output,k);
        for(std::size_t j=0;j<slots.size();++j){bool valid;
            if(r1){std::size_t local=j%(f.N/2/D),bs=local/(q*q*q);std::array<std::size_t,3> digit{local%q,(local/q)%q,(local/(q*q))%q};valid=bs<f.batch&&digit[x.axes.zero]==0;}
            else valid=j%sh.B0<f.batch;
            if(valid){physical.add(slots[j],expected[j]);max_valid=std::max(max_valid,std::abs(slots[j]));}
            else {max_junk=std::max(max_junk,std::abs(slots[j]));if(!r1||x.state=="masked_anchor")inactive.add(slots[j],0);}
        }
        for(std::size_t I=0;I<D;++I)for(std::size_t bs=0;bs<f.batch;++bs){Real block_sample2=0,block_matrix2=0;
            if(old)for(std::size_t t=0;t<q*q;++t){std::size_t j=I*sh.b+bs+t*sh.B0;sampled.add(slots[j],expected[j]);block_sample2+=std::norm(slots[j]-expected[j]);}
            for(std::size_t a=0;a<q;++a)for(std::size_t e=0;e<q;++e){Complex value;
                if(old){for(std::size_t t=0;t<q*q;++t){std::size_t j=I*sh.b+bs+t*sh.B0;U ge=powmod(5,j,2*f.N),power=ge*f.d*(a+q*e)%(2*f.N);value+=slots[j]*std::polar(1.0L,-pi*Real(power)/f.N);}value/=Real(q*q);}
                else if(r1){std::array<std::size_t,3> digits{0,0,0};digits[x.axes.row]=a;digits[x.axes.col]=e;std::size_t j=I*(f.N/2/D)+bs*q*q*q+digits[0]+q*digits[1]+q*q*digits[2];value=slots[j];}
                else value=slots[bs+sh.B0*(a+q*e)+sh.b*I];
                Real ref=reference.at(bs,I*q+a,((I+k)%D)*q+e);matrix.add(value,ref);block_matrix2+=std::norm(value-Complex(ref));if(!old)sampled.add(value,ref);
            }
            if(old)parseval_max=std::max(parseval_max,std::abs(std::sqrt(block_matrix2/Real(q*q))-std::sqrt(block_sample2/Real(q*q))/Real(q)));
        }
        Vec qs;std::vector<Vec> coeff;for(std::size_t l=0;l<decrypted.v.size();++l){qs.push_back(c.nt[l].m.q);coeff.push_back(c.nt[l].inv(decrypted.v[l]));}Crt crt(qs);Vec residues(qs.size());Real largest=0;
        for(std::size_t j=0;j<c.n;++j){for(std::size_t l=0;l<qs.size();++l)residues[l]=coeff[l][j];largest=std::max(largest,std::abs(crt.centered(residues)));}
        Real eps=32*std::numeric_limits<Real>::epsilon(),h=largest?std::log2(crt.product.real()*(1-eps)/(2*largest*(1+eps))):std::numeric_limits<Real>::infinity();head=std::min(head,h);heads.a.push_back(real(h));scales.a.push_back(J(decimal(ct.scale)));
    }
    J j=J::obj();j["physical_slots"]=physical.json();j["matrix_entries"]=matrix.json();j["sampled_entry_slots"]=sampled.json();j["inactive_zero_error"]=inactive.json();j["inactive_zero_expected"]=J::boolean(!r1||x.state=="masked_anchor");
    j["S_out"]=scales;j["min_remaining_headroom_bits"]=real(head);j["per_component_headroom_bits"]=heads;j["max_valid"]=real(max_valid);j["max_J"]=real(max_junk);j["J_over_valid"]=max_valid?real(max_junk/max_valid):J();
    j["headroom_scope"]=J("observed centered decrypted coefficients over every limb; not a bound on unobserved wrap or tail probability");j["independent_parity"]=J("PENDING_EXTERNAL_VERIFIER");
    if(old){j["DFT_sampled_slot_error_rms"]=real(sampled.rms());j["DFT_matrix_entry_error_rms"]=real(matrix.rms());j["DFT_predicted_matrix_rms"]=real(sampled.rms()/q);j["DFT_parseval_max_block_absolute_residual"]=real(parseval_max);j["DFT_sampled_over_matrix_rms"]=matrix.rms()?real(sampled.rms()/matrix.rms()):J();j["DFT_sampling"]=J("all k,I,batch and t=0..q^2-1 at I*b+batch+t*B0; excludes additional trace copies");}
    return j;
}

#include "v5_stream_hash.hpp"
struct CheckpointWriter {
    int fd;std::vector<unsigned char> buffer;std::size_t used=0;
    bool stream=false;StreamHash hash;
    explicit CheckpointWriter(const std::string& path):fd(::open(path.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600)),buffer(1<<20){require(fd>=0,"checkpoint must be fresh: "+path);}
    explicit CheckpointWriter(int pipe_fd):fd(pipe_fd),buffer(1<<20),stream(true){require(fd>=0,"checkpoint pipe fd");}
    void flush(){std::size_t sent=0;while(sent<used){ssize_t n=::write(fd,buffer.data()+sent,used-sent);if(n<0&&errno==EINTR)continue;require(n>0,"checkpoint write; partial artifact preserved");sent+=std::size_t(n);}used=0;}
    void bytes(const void* ptr,std::size_t n){hash.add(ptr,n);auto p=static_cast<const unsigned char*>(ptr);while(n){std::size_t take=std::min(n,buffer.size()-used);std::memcpy(buffer.data()+used,p,take);used+=take;p+=take;n-=take;if(used==buffer.size())flush();}}
    void u64(U x){unsigned char b[8];for(int i=0;i<8;++i)b[i]=static_cast<unsigned char>(x>>(8*i));bytes(b,8);}
    void text(const std::string& s){u64(s.size());bytes(s.data(),s.size());}
    void realv(Real x){text(decimal(x));}
    template<class C>void set(const C& x){u64(x.size());for(U v:x)u64(v);}
    void finish(){flush();if(!stream)require(::fsync(fd)==0,"checkpoint fsync");int closed=::close(fd);fd=-1;require(closed==0,"checkpoint close");}
    ~CheckpointWriter(){if(fd>=0)::close(fd);}
};
void write_checkpoint(CheckpointWriter& w,const Client& client,const Value& out,const Matrix& reference,const Audit::Totals& a,J meta){
    require(!precision_hook,"checkpoint client export during timed server path");const auto& c=client.c;const auto& f=client.f;bool r1=out.route=="R1",old=out.route=="Old-lambda1"||out.route=="Old-lambdaq",lhj=out.route=="LHJ26";
    std::size_t D=lhj?f.d:f.D,q=lhj?1:f.q,ell=out.ct.at(0).b.v.size();require(out.ct.size()==D&&out.role==Role::Output,"checkpoint square Output scope");
    w.bytes("V5FULL01",8);w.text(pj::dump(meta));
    for(U n:{U(f.N),U(D),U(ell),U(D),U(q),U(f.batch),U(r1?2:old?0:1),U(out.axes.row),U(out.axes.col),U(out.axes.zero)})w.u64(n);
    w.u64(a.expected_ks);w.u64(a.ks);w.u64(a.expected_rs);w.u64(a.rs);w.set(a.eg);w.set(a.g);w.set(a.er);w.set(a.r);w.set(a.ep);w.set(a.p);
    for(std::size_t l=0;l<ell;++l){w.u64(c.nt[l].m.q);w.u64(c.nt[l].psi);}
    auto sk=c.nt[0].inv(client.secret.full.v[0]);U qp=c.nt[0].m.q;for(U v:sk){require(v==0||v==1||v==qp-1,"checkpoint ternary secret");w.u64(v==qp-1?U(-1):v);}
    for(Real v:reference.x)w.realv(v);
    for(const Ct& ct:out.ct){require(ct.b.v.size()==ell&&ct.a.v.size()==ell,"checkpoint all component levels");w.realv(ct.scale);
        for(const Poly* p:{&ct.b,&ct.a})for(const Vec& limb:p->v){require(limb.size()==f.N,"checkpoint coefficient count");for(U v:limb)w.u64(v);}
        Poly dec=client_decrypt(c,client.secret,ct);for(std::size_t l=0;l<ell;++l){auto coeff=c.nt[l].inv(dec.v[l]);for(U v:coeff)w.u64(v);}auto slots=client_decode(c,dec,ct.scale);for(Complex z:slots){w.realv(z.real());w.realv(z.imag());}
    }w.finish();
}
J export_checkpoint(const std::string& path,const Client& client,const Value& out,const Matrix& reference,const Audit::Totals& a,J meta){
    CheckpointWriter w(path);write_checkpoint(w,client,out,reference,a,meta);J side=J::obj();side["schema"]=J("V5FULL01-sidecar");side["sha256"]=J(w.hash.digest());side["bytes"]=num(w.hash.bytes);side["checkpoint"]=J(path);side["metadata"]=meta;side["status"]=J("EXPORTED_UNVERIFIED");save_new(path+".json",side);return side;
}
template<class F> J stream_payload(const std::string& base,const std::string& verifier,F&& produce){
    const std::string result=base+".verifier.json",log=base+".verifier.log";require(!std::filesystem::exists(result),"new verifier result required");
    int logfd=::open(log.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);require(logfd>=0,"new verifier log required");int pipefd[2];if(::pipe(pipefd)!=0){::close(logfd);throw std::runtime_error("checkpoint pipe creation");}
    pid_t pid=::fork();if(pid<0){::close(pipefd[0]);::close(pipefd[1]);::close(logfd);throw std::runtime_error("verifier fork");}
    if(pid==0){::close(pipefd[1]);if(::dup2(pipefd[0],STDIN_FILENO)<0||::dup2(logfd,STDOUT_FILENO)<0||::dup2(logfd,STDERR_FILENO)<0)_exit(126);::close(pipefd[0]);::close(logfd);::execl(verifier.c_str(),verifier.c_str(),"-",result.c_str(),static_cast<char*>(nullptr));_exit(127);}
    ::close(pipefd[0]);::close(logfd);auto prior=std::signal(SIGPIPE,SIG_IGN);std::string failure;J receipt=J::obj();int status=0;
    {CheckpointWriter w(pipefd[1]);try{produce(w);}catch(const std::exception& e){failure=e.what();}receipt["producer_stream_sha256"]=J(w.hash.digest());receipt["producer_stream_bytes"]=num(w.hash.bytes);receipt["producer_stream_complete"]=J::boolean(failure.empty());}
    while(::waitpid(pid,&status,0)<0){if(errno==EINTR)continue;failure+=" waitpid failure";break;}
    std::signal(SIGPIPE,prior);receipt["verifier_binary"]=J(verifier);receipt["verifier_binary_sha256"]=J(sha256_file(verifier));receipt["verifier_result"]=J(result);receipt["verifier_wait_status"]=num(U(status));receipt["producer_error"]=J(failure);
    bool pass=failure.empty()&&WIFEXITED(status)&&WEXITSTATUS(status)==0;
    if(std::filesystem::exists(result)){J v=pj::load(result);receipt["verifier"]=v;pass=pass&&text_or(v,"status","")=="PASS"&&bool_or(v,"stream_hash_complete",false)&&v.at("stream_sha256").string()==receipt.at("producer_stream_sha256").string()&&v.at("stream_bytes_read").u()==receipt.at("producer_stream_bytes").u();}
    else pass=false;
    receipt["status"]=J(pass?"FULL_STREAM_PARITY_PASS":"FULL_STREAM_PARITY_FAILED");receipt["scope"]=J("all components/active limbs/coefficients/valid slots; integrity pass alone is not scientific semantic acceptance");save_new(base+".stream_receipt.json",receipt);require(pass,"independent streamed parity failed; prefix hash/result/witness preserved");return receipt;
}
J stream_checkpoint(const std::string& base,const std::string& verifier,const Client& client,const Value& out,const Matrix& reference,const Audit::Totals& a,J meta){return stream_payload(base,verifier,[&](CheckpointWriter& w){write_checkpoint(w,client,out,reference,a,meta);});}
