// Adapted verbatim mathematical formulas from V3, in precision namespace.
// Exact branches retained for review only; runtime uses exact=false.
using Diagonals = std::map<S, Poly>;
Diagonals old_left_diagonals(const Context& c,const Shape& sh,std::size_t k,bool exact,Real scale) {
    require(sh.fold>1 && sh.cols==sh.d && k<sh.D,"local OutputToLeft requires square Slot basis");
    Diagonals table; const S h=static_cast<S>(sh.fold),M=h*h;
    for(S shift=-(M-1);shift<M;++shift) {
        if(shift!=0 && shift%h==0) { continue; }
        if(sh.D==1 && shift<0) { continue; }
        if(exact) {
            Poly p=zero(c);
            for(std::size_t l=0;l<c.L;++l) {
                const auto& nt=c.nt[l]; const U q=nt.m.q; U g=1;
                for(std::size_t j=0;j<c.n/2;++j,g=(g*5)%(2*c.n)) {
                    const S local=static_cast<S>(j%sh.b)+shift*static_cast<S>(sh.B0);
                    if(sh.D>1 && (local<0 || local>=static_cast<S>(sh.b))) { continue; }
                    for(unsigned sign=0;sign<2;++sign) {
                        const U rootexp=sign==0?g:2*c.n-g;
                        const U srcg=(rootexp*sigma(c,shift*static_cast<S>(sh.B0)))%(2*c.n);
                        const U z=powmod(nt.psi,(rootexp*sh.d)%(2*c.n),q),zt=powmod(nt.psi,(srcg*sh.d)%(2*c.n),q);
                        const U u=powmod(nt.psi,(rootexp*sh.tau(c,static_cast<S>(k)))%(2*c.n),q);
                        const U iz=powmod(zt,q-2,q),r=mulmod(z,iz,q),s=mulmod(u,powmod(iz,sh.fold,q),q);
                        U ra=1,sa=1,rs=0,ss=0;
                        for(std::size_t i=0;i<sh.fold;++i) { rs=nt.m.add(rs,ra); ss=nt.m.add(ss,sa); ra=mulmod(ra,r,q); sa=mulmod(sa,s,q); }
                        p.v[l][nt.br[static_cast<std::size_t>((rootexp-1)/2)]]=nt.m.in(mulmod(mulmod(rs,ss,q),powmod(static_cast<U>(M),q-2,q),q));
                    }
                }
            }
            table.emplace(shift,std::move(p));
        } else {
            std::vector<Complex> slots(c.n/2); U g=1;
            for(std::size_t j=0;j<c.n/2;++j,g=(g*5)%(2*c.n)) {
                const S local=static_cast<S>(j%sh.b)+shift*static_cast<S>(sh.B0);
                if(sh.D>1 && (local<0 || local>=static_cast<S>(sh.b))) { continue; }
                const U srcg=(g*sigma(c,shift*static_cast<S>(sh.B0)))%(2*c.n);
                const Complex z=std::polar(1.0L,pi*static_cast<Real>((g*sh.d)%(2*c.n))/static_cast<Real>(c.n));
                const Complex zt=std::polar(1.0L,pi*static_cast<Real>((srcg*sh.d)%(2*c.n))/static_cast<Real>(c.n));
                const Complex u=std::polar(1.0L,pi*static_cast<Real>((g*sh.tau(c,static_cast<S>(k)))%(2*c.n))/static_cast<Real>(c.n));
                Complex rs=0,ss=0,ra=1,sa=1;
                for(std::size_t i=0;i<sh.fold;++i) { rs+=ra; ss+=sa; ra*=z/zt; sa*=u/std::pow(zt,static_cast<int>(sh.fold)); }
                slots[j]=rs*ss/static_cast<Real>(M);
            }
            table.emplace(shift,client_encode(c,slots,scale));
        }
    }
    // BSGS requires rotating the constants by the inverse giant step.
    for(auto& item:table) {
        const S baby=(item.first%h+h)%h,giant=item.first-baby;
        item.second=raw(c,item.second,sigma(c,-giant*static_cast<S>(sh.B0)));
    }
    return table;
}

std::size_t right_baby(const Shape& sh) { return sh.fold==8?4:2; }
Diagonals old_right_diagonals(const Context& c,const Shape& sh,bool exact,Real scale) {
    require(sh.fold>=2 && sh.cols==sh.d,"Right conversion shape");
    const S h=static_cast<S>(sh.fold),stride=static_cast<S>(sh.b/sh.fold),g1=static_cast<S>(right_baby(sh));
    Diagonals table;
    for(S shift=sh.D==1?0:1-h;shift<h;++shift) {
        Poly p;
        if(exact) {
            p=zero(c);
            for(std::size_t l=0;l<c.L;++l) { const auto& nt=c.nt[l]; const U q=nt.m.q; U g=1;
                for(std::size_t j=0;j<c.n/2;++j,g=g*5%(2*c.n)) {
                    const S local=static_cast<S>(j%sh.b)+shift*stride;
                    if(sh.D>1 && (local<0 || local>=static_cast<S>(sh.b))) { continue; }
                    for(unsigned sign=0;sign<2;++sign) {
                        const U ge=sign==0?g:2*c.n-g,src=ge*sigma(c,shift*stride)%(2*c.n);
                        const U exponent=(2*c.n-(ge+src*sh.d)%(2*c.n))%(2*c.n);
                        const U ratio=powmod(nt.psi,exponent,q); U power=1,sum=0;
                        for(std::size_t a=0;a<sh.fold;++a) { sum=nt.m.add(sum,power); power=mulmod(power,ratio,q); }
                        p.v[l][nt.br[(ge-1)/2]]=nt.m.in(mulmod(sum,powmod(sh.fold*sh.fold,q-2,q),q));
                    }
                }
            }
        } else {
            std::vector<Complex> slots(c.n/2); U g=1;
            for(std::size_t j=0;j<c.n/2;++j,g=g*5%(2*c.n)) {
                const S local=static_cast<S>(j%sh.b)+shift*stride;
                if(sh.D>1 && (local<0 || local>=static_cast<S>(sh.b))) { continue; }
                const U src=g*sigma(c,shift*stride)%(2*c.n);
                const U exponent=(2*c.n-(g+src*sh.d)%(2*c.n))%(2*c.n);
                const Complex ratio=std::polar(1.0L,pi*static_cast<Real>(exponent)/static_cast<Real>(c.n));
                Complex power=1,sum=0; for(std::size_t a=0;a<sh.fold;++a) { sum+=power; power*=ratio; }
                slots[j]=sum/static_cast<Real>(sh.fold*sh.fold);
                require(std::abs(slots[j])<=1+1e-14L,"native Right diagonal sup norm");
            }
            p=client_encode(c,slots,scale);
        }
        const S baby=(shift%g1+g1)%g1,giant=shift-baby;
        table.emplace(shift,raw(c,p,sigma(c,-giant*stride)));
    }
    return table;
}
