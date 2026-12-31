#pragma once
#include "r2_baselines.hpp"

namespace r2 {
inline void park_log(const char* phase,U i=0,U total=0){
    std::cerr<<audit29::iso()<<' '<<phase<<' '<<i<<'/'<<total<<' '<<r2_fmm_counts.multiplications<<'\n'<<std::flush;
}
// Park (2025/448), Algs. 1--3 and the rectangular two-CMT case in §4.3.
// The diagonal blocks are real coefficient matrices. For complex inputs we
// explicitly realify each block; this extension is distinct from an RC pack.
struct Table4Park {
    Context c;
    size_t d;
    bool real;
    Client client;
    Keys keys;
    std::unique_ptr<Engine> engine;
    std::unique_ptr<SincRunner> transforms;

    static size_t capacity(size_t N, size_t d, bool real) {
        require(power2(N) && power2(d) && d <= N/(real ? 1 : 2), "Park block dimensions");
        return N/d/(real ? 1 : 2);
    }
    static size_t tile(size_t u) {
        size_t t = 1;
        while (t < 512 && u % (2*t) == 0) t *= 2;
        return t;
    }
    // Resident payload, plus scratch and slack. Call this before constructing
    // the object. The caller accounts for the shared inputs and reference.
    static size_t bytes(size_t N, size_t d, bool real, size_t h) {
        require(h && h <= capacity(N,d,real), "Park guard pack size");
        const size_t u = h*d*(real ? 1 : 2), t = tile(u);
        // 24N² key words, 12N² products, 12Nu input, three FLINT
        // (2t,t,2t) workspaces and a reusable r2_fmm scratch arena.
        return sizeof(U)*(36*N*N + 12*N*u + 62*t*t) + (size_t(256) << 20);
    }
    Table4Park(const Flint& fl, size_t N, size_t dim, bool is_real)
        : c(N==8192&&dim==256?Context(N,{60,40,40},60):table4_context(N,gl_primes(N,dim))), d(dim), real(is_real), client(c,202612130001ULL) {
        capacity(N,d,real);
        // At width N the CMT subgroup is all odd residues modulo 2N.
        park_log("keygen");ExtraTimer tkey(extra.keygen);
        keys = client_keys(c,client.secret,sinc_key_plan(c,N),false,202612130002ULL);
        park_log("key_reformat");
        reformat(c,keys);tkey.end();
        engine = std::make_unique<Engine>(c,fl,keys);
        engine->workspace(c.L);
        transforms = std::make_unique<SincRunner>(*engine);
    }

    Pack encode(const Dense& x, bool left, U seed) {
        const size_t w = real ? d : 2*d;
        Pack result;
        result.reserve(w*x.batches);
        for (size_t b=0; b<x.batches; ++b) for (size_t k=0; k<w; ++k) {
            std::vector<S> v(c.n,0);
            for (size_t p=0; p<w; ++p) {
                // A is encrypted by column, B by row. Each inner position
                // touches exactly one diagonal block of the plaintext.
                const size_t i = left ? p : k, j = left ? k : p;
                const Complex z = x.at(b,i%d,j%d);
                const Real y = (i<d)==(j<d) ? z.real() : (i<d ? -z.imag() : z.imag());
                require(std::isfinite(y) && std::abs(y) < Real(INT64_MAX)/delta,
                        "Park coefficient overflow");
                v[b*w+p] = std::llround(y*delta);
            }
            result.push_back(client.encrypt_coeffs(std::move(v),mix(seed^mix(b*w+k))));
        }
        return result;
    }

    Pack evaluate(Pack a, Pack b, size_t t) {
        const size_t N = c.n, u = a.size();
        park_log("inverse_NTT");
        const Real scale = a.front().scale * b.front().scale;
        // Full inverse NTT, preserving Montgomery representation. No FFT
        // batched subring is used. Every encrypted coefficient is processed.
        for (auto* x : {&a,&b}) for (auto& ct : *x) transforms->subring(ct,N,true);
        park_log("allocate_full_products");
        Pack lo(N), hi(N);
        for (auto* x : {&lo,&hi}) for (auto& ct : *x)
            ct = Ct{Poly(c.L,N),Poly(c.L,N),scale};
        // Decryption of the inputs is Bx + S Ax and By + Ay S^T. Accumulate
        // columns of (Bx By, Ax By) and (Bx Ay, Ax Ay) before the two CMTs.
        // Putting the Bx products into the b fields here is equivalent to
        // transposing them separately and adding after CMT (Alg. 3, line 6).
        const auto mm_start=Clock::now();
        for (size_t l=0; l<c.L; ++l) {
            const auto& m = c.nt[l].m;
            auto& s = engine->matrix(t,1,m.q);
            for (size_t I=0; I<N; I+=t) for (size_t J=0; J<N; J+=t) {
                if(J==0)park_log("PPMM_block_row",l*N/t+I/t,c.L*N/t);
                for (size_t k=0; k<u; k+=t) {
                    for (size_t r=0; r<t; ++r) for (size_t p=0; p<t; ++p) {
                        s.a.at(p,r) = a[k+r].b.v[l][I+p];
                        s.a.at(t+p,r) = a[k+r].a.v[l][I+p];
                        s.b.at(r,p) = b[k+r].b.v[l][J+p];
                        s.b.at(r,t+p) = b[k+r].a.v[l][J+p];
                    }
                    s.run();
                    for (size_t j=0; j<t; ++j) for (size_t i=0; i<t; ++i) {
                        auto accumulate = [&](Poly& x, U y) {
                            U& v = x.v[l][I+i];
                            v = m.add(v,y);
                        };
                        accumulate(lo[J+j].b,s.c.at(i,j));
                        accumulate(lo[J+j].a,s.c.at(t+i,j));
                        accumulate(hi[J+j].b,s.c.at(i,t+j));
                        accumulate(hi[J+j].a,s.c.at(t+i,t+j));
                    }
                }
            }
        }
        seconds_ppmm=elapsed(mm_start);
        park_log("forward_NTT");
        Pack().swap(a);
        Pack().swap(b);
        for (auto* x : {&lo,&hi}) for (auto& ct : *x) transforms->subring(ct,N,false);
        // At width N this is Park Alg. 2 (k=1): Tweak, N^-1, odd Auto
        // at the inverse-index input, inverse-sign Tweak and X^-j.
        park_log("CMT_lo");
        lo = transforms->cmt(std::move(lo));
        park_log("CMT_hi");
        hi = transforms->cmt(std::move(hi));
        park_log("relinearization_rescale");
        for (size_t i=0; i<N; ++i)
            lo[i] = transforms->finish(std::move(lo[i]),std::move(hi[i]));
        return lo;
    }

    double seconds_ppmm=0;
    std::vector<Dense> decode(const Pack& out, size_t batches) const {
        const size_t w = real ? d : 2*d;
        const Real scale = delta*delta/Real(c.nt[c.L-1].m.q);
        Read2 read(c);
        std::vector<Dense> observed(real?1:2,Dense(batches,d,real));
        require(out.size()==c.n,"Park output width");
        for (size_t b=0; b<batches; ++b) for (size_t i=0; i<w; ++i) {
            const Ct& row = out[b*w+i];
            require(row.scale==scale && row.b.v.size()==2 && row.a.v.size()==2,
                    "Park output level/scale");
            Poly coeff = client_decrypt(c,client.secret,row);
            for (size_t l=0; l<2; ++l) c.nt[l].inverse(coeff.v[l]);
            ExtraTimer trace_recon(extra.recon);
            auto value = [&](size_t col) {
                const size_t p = b*w + col;
                return read.center(coeff.v[0][p],coeff.v[1][p])/scale;
            };
            for (size_t j=0; j<d; ++j) {
                // Verify both representations of a complex entry.
                const Complex z = real ? Complex(value(j),0) :
                    (i<d ? Complex(value(j),-value(j+d)) : Complex(value(j+d),value(j)));
                observed.at(i/d).at(b,i%d,j)=z;
            }
        }
        return observed;
    }
};
} // namespace r2
