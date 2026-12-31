#pragma once
// Offline: retain original signed quantized coefficients, never centered q0
// guesses. Online: signed lift and NTT recover the identical active-limb Poly.
using CompactPlain=std::vector<S>;
using CompactDiagonals=std::map<S,CompactPlain>;
struct CompactVerification {std::atomic<U> constants{0},limb_words{0};};
Poly materialize(const Context& c,const CompactPlain& p,std::size_t ell){for(std::size_t l=0;l<ell;++l)precision_event("PlainExpandNTT",0,ell);return coefficients(c,p,ell);}
CompactPlain compact_plain(const Context& c,const std::vector<Complex>& slots,Real scale,U inverse_giant,std::size_t ell,bool verify,CompactVerification* stats=nullptr){
    CompactPlain original=client_encode_coefficients(c.n,slots,scale),rotated(c.n);
    require(inverse_giant%2==1&&inverse_giant<2*c.n,"compact automorphism element");
    for(std::size_t i=0;i<c.n;++i){std::size_t j=(i*inverse_giant)%(2*c.n);rotated[j%c.n]=j<c.n?original[i]:-original[i];}
    if(verify){Poly expected=client_encode(c,slots,scale);expected.v.resize(ell);expected=raw(c,expected,inverse_giant);Poly expanded=materialize(c,rotated,ell);require(expected.v==expanded.v,"compact constant full active-limb/index equality failed");if(stats){stats->constants.fetch_add(1,std::memory_order_relaxed);stats->limb_words.fetch_add(ell*c.n,std::memory_order_relaxed);}}
    return rotated;
}
CompactDiagonals compact_old_left(const Context& c,const Shape& sh,std::size_t k,Real scale,std::size_t ell,bool verify,CompactVerification* stats=nullptr){
    CompactDiagonals table;const S h=S(sh.fold),M=h*h;
    for(S shift=-(M-1);shift<M;++shift){if(shift!=0&&shift%h==0)continue;std::vector<Complex> slots(c.n/2);U g=1;
        for(std::size_t j=0;j<c.n/2;++j,g=g*5%(2*c.n)){S local=S(j%sh.b)+shift*S(sh.B0);if(local<0||local>=S(sh.b))continue;
            U srcg=(g*sigma(c,shift*S(sh.B0)))%(2*c.n);
            Complex z=std::polar(1.0L,pi*Real((g*sh.d)%(2*c.n))/Real(c.n)),zt=std::polar(1.0L,pi*Real((srcg*sh.d)%(2*c.n))/Real(c.n)),u=std::polar(1.0L,pi*Real((g*sh.tau(c,S(k)))%(2*c.n))/Real(c.n));
            Complex rs=0,ss=0,ra=1,sa=1;for(std::size_t i=0;i<sh.fold;++i){rs+=ra;ss+=sa;ra*=z/zt;sa*=u/std::pow(zt,int(sh.fold));}slots[j]=rs*ss/Real(M);
        }S giant=shift-(shift%h+h)%h;table.emplace(shift,compact_plain(c,slots,scale,sigma(c,-giant*S(sh.B0)),ell,verify,stats));
    }return table;
}
CompactDiagonals compact_old_right(const Context& c,const Shape& sh,Real scale,std::size_t ell,bool verify,CompactVerification* stats=nullptr){
    const S h=S(sh.fold),stride=S(sh.b/sh.fold),width=S(right_baby(sh));CompactDiagonals table;
    for(S shift=1-h;shift<h;++shift){std::vector<Complex> slots(c.n/2);U g=1;
        for(std::size_t j=0;j<c.n/2;++j,g=g*5%(2*c.n)){S local=S(j%sh.b)+shift*stride;if(local<0||local>=S(sh.b))continue;U source=g*sigma(c,shift*stride)%(2*c.n),exponent=(2*c.n-(g+source*sh.d)%(2*c.n))%(2*c.n);
            Complex ratio=std::polar(1.0L,pi*Real(exponent)/Real(c.n)),power=1,sum=0;for(std::size_t i=0;i<sh.fold;++i){sum+=power;power*=ratio;}slots[j]=sum/Real(sh.fold*sh.fold);require(std::abs(slots[j])<=1+1e-14L,"compact right diagonal norm");
        }S giant=shift-(shift%width+width)%width;table.emplace(shift,compact_plain(c,slots,scale,sigma(c,-giant*stride),ell,verify,stats));
    }return table;
}
CompactDiagonals compact_clean(const Context& c,const Shape& sh,std::size_t k,const std::string& which,Real sc,std::size_t ell,bool verify,CompactVerification* stats=nullptr){
    S q=S(sh.fold),g=q==8?4:2,stride=which=="left"?q*S(sh.B0):which=="transpose"?(q-1)*S(sh.B0):S(sh.B0);CompactDiagonals out;
    for(S t=1-q;t<q;++t){std::vector<Complex> v(c.n/2);for(std::size_t j=0;j<v.size();++j){std::size_t a=(j/sh.B0)%q,e=(j/(sh.B0*q))%q,I=(j/sh.b)%sh.D,h=j/(sh.b*sh.D);if(j%sh.B0>=sh.batch)continue;
            S selected=which=="left"?S((h+(I+k>=sh.D))%q)-S(e):which=="transpose"?S(a)-S(e):S(h)-S(a);if(selected==t)v[j]=1;
        }S giant=t-(t%g+g)%g;out.emplace(t,compact_plain(c,v,sc,sigma(c,-giant*stride),ell,verify,stats));
    }return out;
}
Diagonals materialize(const Context& c,const CompactDiagonals& compact,std::size_t ell){Diagonals out;for(const auto& item:compact)out.emplace(item.first,materialize(c,item.second,ell));return out;}
CompactDiagonals compact_old_local(const Context& c,const Shape& sh,const std::string& which,Real scale,std::size_t ell,bool verify,CompactVerification* stats=nullptr){
    S q=S(sh.fold),M=q*q,width=q;CompactDiagonals out;
    for(S t=1-M;t<M;++t){std::vector<Complex> values(c.n/2);
        for(std::size_t j=0;j<values.size();++j){if(j%sh.B0>=sh.batch)continue;S local=S(j%sh.b)+t*S(sh.B0);if(local<0||local>=S(sh.b))continue;
            std::size_t source=std::size_t(S(j)+t*S(sh.B0));U gj=powmod(5,j,2*c.n),gs=powmod(5,source,2*c.n);
            Complex zj=std::polar(1.0L,pi*Real((gj*sh.d)%(2*c.n))/c.n),zs=std::polar(1.0L,pi*Real((gs*sh.d)%(2*c.n))/c.n);S uj=S((j%sh.b)/sh.B0),us=local/S(sh.B0);
            if(which=="to_entry")values[j]=std::pow(zs,-int(uj))/Real(M);
            else if(which=="to_output")values[j]=std::pow(zj,int(us));
            else {Complex ar=std::pow(zj,int(q))/zs,cr=zj/std::pow(zs,int(q)),aa=1,cc=1,as=0,cs=0;for(S k=0;k<q;++k){as+=aa;cs+=cc;aa*=ar;cc*=cr;}values[j]=as*cs/Real(M);}
        }S giant=t-(t%width+width)%width;out.emplace(t,compact_plain(c,values,scale,sigma(c,-giant*S(sh.B0)),ell,verify,stats));
    }return out;
}
Ct bsgs_compact(const Evaluator& ev,const Ct& x,const CompactDiagonals& ds,S width,S stride,Real pscale){
    const Context& c=ev.c;std::vector<Ct> babies;for(S b=0;b<width;++b)babies.push_back(auto_ct(ev,x,b*stride));
    std::set<S> giants;for(const auto& item:ds)giants.insert(item.first-(item.first%width+width)%width);
    Ct out=empty_ct(c,x.b.v.size(),x.scale*pscale);Vec scratch(c.n);
    for(S giant:giants){Ct z=empty_ct(c,x.b.v.size(),out.scale);
        for(S b=0;b<width;++b){auto it=ds.find(giant+b);if(it==ds.end())continue;precision_event("PlainMultiply",0,x.b.v.size());
            for(std::size_t l=0;l<x.b.v.size();++l){const auto& nt=c.nt[l];const auto& m=nt.m;for(std::size_t i=0;i<c.n;++i)scratch[i]=signed_mod(it->second[i],m.q);precision_event("PlainExpandNTT",0,x.b.v.size());nt.forward(scratch);
                for(std::size_t i=0;i<c.n;++i){z.b.v[l][i]=m.add(z.b.v[l][i],m.mul(babies[std::size_t(b)].b.v[l][i],scratch[i]));z.a.v[l][i]=m.add(z.a.v[l][i],m.mul(babies[std::size_t(b)].a.v[l][i],scratch[i]));}
            }
        }add_into(c,out,auto_ct(ev,z,giant*stride));
    }return out;
}
