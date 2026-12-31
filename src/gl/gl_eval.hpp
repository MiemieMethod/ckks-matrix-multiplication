#pragma once
#include "gl_core.hpp"

namespace gl {
// GL26, ePrint 2025/1935, sec. 3.1. Use the same complex FFT primitives
// as the standard-ring client. The quarter-turn twist is specific to X^d=i.
struct BatchCodec {
    ClientTables table{d,1};
    array<Complex,d> twist;
    Complex interpolation[B][B], evaluation[B][B];
    BatchCodec(){
        for(int i=0;i<d;++i)twist[i]=polar(1.L,2*pi*i/(4*d));
        for(int a=1;a<=B;++a)for(int w=0;w<B;++w){
            const auto z=polar(1.L,2*pi*((a*w)%17)/17);
            evaluation[a-1][w]=z;
            interpolation[a-1][w]=(conj(z)-polar(1.L,2*pi*a/17))/17.L;
        }
    }
    void xy(CM& x,bool inverse)const{
        r2::ClientTableScope plan(table);
        CM v(d);
        for(int step:{1,d})for(int row=0;row<d;++row){
            const int offset=step==1?row*d:row;
            for(int t=0;t<d;++t){
                v[t]=x[offset+t*step];
                if(!inverse)v[t]*=twist[t];
            }
            fft(v,inverse);
            for(int t=0;t<d;++t){
                if(inverse)v[t]*=conj(twist[t]);
                x[offset+t*step]=v[t];
            }
        }
    }
    Signed encode(const r2::Dense& input,bool adjoint)const{
        require(input.real&&input.d==d&&input.batches<=B,"GL input contract");
        vector<CM> planes(input.batches,CM(area));
        for(size_t a=0;a<input.batches;++a){
            auto& x=planes[a];
            unified::ExtraTimer duration(unified::extra.reorder);
            for(int i=0;i<d;++i)for(int j=0;j<d;++j)
                x[i*d+j]=adjoint?conj(input.at(a,j,i)):input.at(a,i,j);
            duration.end();
            xy(x,true);
        }
        Signed result(len);
        for(int w=0;w<B;++w){
            CM c(area);
            for(size_t a=0;a<input.batches;++a){
                const auto weight=interpolation[a][w];
                for(size_t j=0;j<area;++j)c[j]+=weight*planes[a][j];
            }
            for(size_t j=0;j<area;++j){
                auto value=c[j]*delta;
                if(!(abs(value.real())<0x1p62L&&abs(value.imag())<0x1p62L))
                    throw overflow_error("GL coefficient");
                result[(2*w)*area+j]=llround(value.real());
                result[(2*w+1)*area+j]=llround(value.imag());
            }
        }
        return result;
    }
    r2::Dense decrypt(const GLClient& cli,const Context& c,const Pair& out,size_t h)const{
        unified::ExtraTimer decryption(unified::extra.decrypt_poly);
        const Real scale=delta*delta/c.nt[L-1].m.q;
        array<Vec,L-1> v;
        for(int l=0;l<L-1;++l){
            const auto& m=cli.basis.nt[l].m;
            Vec x(len);
            for(size_t i=0;i<len;++i)
                x[i]=m.add(out[0][l][i],m.mul(out[1][l][i],cli.sk[l][i]));
            v[l]=cli.basis.coeff(std::move(x),l);
        }
        decryption.end();
        r2::Read2 crt(c);
        CM coeffs(B*area);
        for(int w=0;w<B;++w)for(size_t j=0;j<area;++j){
            const auto i=2*w*area+j;
            coeffs[w*area+j]=Complex(crt.center(v[0][i],v[1][i]),
                          crt.center(v[0][i+area],v[1][i+area]))/scale;
        }
        r2::Dense result(h,d,true);
        for(size_t a=0;a<h;++a){
            CM x(area);
            for(int w=0;w<B;++w){
                const auto z=evaluation[a][w];
                for(size_t j=0;j<area;++j)x[j]+=z*coeffs[w*area+j];
            }
            xy(x,false);
            unified::ExtraTimer duration(unified::extra.recon);
            copy_n(x.begin(),area,result.x.begin()+a*area);
        }
        return result;
    }
};

struct PublicServer {
    const Basis& basis;
    const array<BigKey,2>& keys;
    array<unique_ptr<FlintScratch>,L> matrices;
    PublicServer(const Basis& b,const array<BigKey,2>& k,const Flint& fl):basis(b),keys(k){
        for(int l=0;l<L;++l)
            matrices[l]=make_unique<FlintScratch>(fl,2*d,d,2*d,b.nt[l].m.q);
    }
    array<RPoly,4> multiply_planes(const Pair& a,const Pair& b)const{
        array<RPoly,4> acc;
        for(auto& r:acc)r.assign(L,Vec(len));
        r2::PhaseTimer timer(r2::Phase::PPMM);
        for(int l=0;l<L;++l){
            auto& mm=*matrices[l];
            // For a plane g and its involute, the roots of the contracted
            // axis are mutual inverses. Summation computes d times Tr_Z.
            for(int g=0;g<2*B;++g){
                for(int z=0;z<2;++z){
                    copy_n(a[z][l].data()+g*area,area,mm.a.a->entries+z*area);
                    const U* v=b[z][l].data()+(2*B-1-g)*area;
                    for(int j=0;j<d;++j)for(int k=0;k<d;++k)
                        mm.b.at(j,z*d+k)=v[k*d+j];
                }
                mm.run();
                for(int u=0;u<2;++u)for(int v=0;v<2;++v){
                    U* dst=acc[2*u+v][l].data()+g*area;
                    for(int i=0;i<d;++i)
                        copy_n(&mm.c.at(u*d+i,v*d),d,dst+i*d);
                }
            }
        }
        return acc;
    }
    static S centered(U a,U p){return a>p/2?S(a)-S(p):S(a);}
    // T = P * base + T_1 + T_2. Preserve both separate P roundings
    // exactly by subtracting their centered residues without re-centering.
    RPoly finish(RPoly base,RPoly a,RPoly b)const{
        unified::ExtraTimer duration(unified::extra.tail);
        const U P=basis.nt[L].m.q;
        const auto& q=basis.nt[L-1].m;
        auto r1=basis.coeff(std::move(a[L]),L);
        auto r2=basis.coeff(std::move(b[L]),L);
        Signed r(len);
        for(size_t i=0;i<len;++i)r[i]=centered(r1[i],P)+centered(r2[i],P);
        for(int l=0;l<L;++l){
            const auto& m=basis.nt[l].m;
            U pm=m.in(P%m.q);
            for(size_t i=0;i<len;++i)
                base[l][i]=m.add(m.mul(pm,base[l][i]),m.add(a[l][i],b[l][i]));
        }
        auto tail=basis.coeff(std::move(base[L-1]),L-1);
        base.pop_back();
        // t = center_q((T-r)/P mod q). tail stores t in [0,q).
        const U inv_p=q.in(powmod(P%q.q,q.q-2,q.q));
        for(size_t i=0;i<len;++i)
            tail[i]=q.mul(q.sub(tail[i],signed_mod(r[i],q.q)),inv_p);
        for(int l=0;l<L-1;++l){
            const auto& m=basis.nt[l].m;
            const U pm=m.in(P%m.q);
            const U inv=m.in(powmod(mulmod(P%m.q,q.q%m.q,m.q),m.q-2,m.q));
            Vec residue(len);
            for(size_t i=0;i<len;++i){
                U t=signed_mod(centered(tail[i],q.q),m.q);
                residue[i]=m.in(m.add(signed_mod(r[i],m.q),m.mul(t,pm)));
            }
            basis.nt[l].forward(residue);
            for(size_t i=0;i<len;++i)
                base[l][i]=m.mul(m.sub(base[l][i],residue[i]),inv);
        }
        return base;
    }
    Pair evaluate(const Pair& a,const Pair& b)const{
        auto w=multiply_planes(a,b);
        r2::PhaseTimer timer(r2::Phase::KS);
        unified::ExtraTimer up_mac(unified::extra.upmac);
        auto t1=basis.extended(w[1],keys[0]);
        auto t2=basis.extended(w[3],keys[1]);
        up_mac.end();
        Pair out;
        for(int z=0;z<2;++z)
            out[z]=finish(std::move(w[2*z]),std::move(t1[z]),std::move(t2[z]));
        return out;
    }
};
} // namespace gl
