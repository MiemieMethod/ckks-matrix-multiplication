#pragma once
// Included in unified after Mont and the pinned FLINT matrix ABI declarations.
// Both operands and outputs are canonical Montgomery residues.
struct R2FmmCounts {
    U multiplications=0, additions=0, shared_nodes=0, square_nodes=0, leaves=0;
};
inline thread_local R2FmmCounts r2_fmm_counts;
inline thread_local bool r2_fmm_enabled=false;

template<int Rows,int Inner,int Cols>
inline void tile_rect(nmod_mat_struct* out,const nmod_mat_struct* a,
                      const nmod_mat_struct* b,const Mont& mod) {
    static_assert(Inner<=16,"single REDC dot-product bound");
    require(mod.q<(U(1)<<60),"R2 tile modulus must be below 2^60");
    for(int i=0;i<Rows;++i) for(int j=0;j<Cols;++j) {
        Wide sum=0;
        for(int t=0;t<Inner;++t)
            sum+=Wide(a->entries[i*a->stride+t])*b->entries[t*b->stride+j];
        out->entries[i*out->stride+j]=mod.reduce(sum);
    }
    r2_fmm_counts.multiplications+=U(Rows)*Inner*Cols;
    ++r2_fmm_counts.leaves;
}
template<int Width>
inline void tile_sq(nmod_mat_struct* out,const nmod_mat_struct* a,
                    const nmod_mat_struct* b,const Mont& mod) {
    tile_rect<Width,Width,Width>(out,a,b,mod);
}
namespace r2_fmm_detail {
using M=nmod_mat_struct;
inline M view(const M& a,size_t row,size_t col,size_t rows,size_t cols) {
    return {a.entries+row*a.stride+col,static_cast<int64_t>(rows),
            static_cast<int64_t>(cols),a.stride,a.mod};
}
inline M dense(U* data,size_t rows,size_t cols,const M& ref) {
    return {data,static_cast<int64_t>(rows),static_cast<int64_t>(cols),
            static_cast<int64_t>(cols),ref.mod};
}
inline void combine(M dst,const M& a,const M& b,const Mont& mod,bool subtract=false) {
    for(int64_t i=0;i<dst.r;++i) for(int64_t j=0;j<dst.c;++j)
        dst.entries[i*dst.stride+j]=subtract?
            mod.sub(a.entries[i*a.stride+j],b.entries[i*b.stride+j]):
            mod.add(a.entries[i*a.stride+j],b.entries[i*b.stride+j]);
    r2_fmm_counts.additions+=U(dst.r)*U(dst.c);
}
// Extract one spatial quadrant while preserving all component rows/columns.
inline void extract(M dst,const M& src,size_t h,size_t cr,size_t cc,int q) {
    for(size_t r=0;r<cr;++r) for(size_t c=0;c<cc;++c)
        for(size_t i=0;i<h;++i) for(size_t j=0;j<h;++j)
            dst.entries[(r*h+i)*dst.stride+c*h+j]=
                src.entries[(2*r*h+(q/2)*h+i)*src.stride+2*c*h+(q%2)*h+j];
}
inline void emit(M dst,const M& src,size_t h,size_t cr,size_t cc,int q) {
    for(size_t r=0;r<cr;++r) for(size_t c=0;c<cc;++c)
        for(size_t i=0;i<h;++i) for(size_t j=0;j<h;++j)
            dst.entries[(2*r*h+(q/2)*h+i)*dst.stride+2*c*h+(q%2)*h+j]=
                src.entries[(r*h+i)*src.stride+c*h+j];
}
inline void leaf(M& out,const M& a,const M& b,const Mont& mod,bool shared) {
    if(shared) {
        if(a.c==4) { tile_mm<4>(&out,&a,&b,mod); }
        else if(a.c==8) { tile_mm<8>(&out,&a,&b,mod); }
        else if(a.c==16) { tile_mm<16>(&out,&a,&b,mod); }
        else {
            for(int64_t i=0;i<a.r;++i) for(int64_t j=0;j<b.c;++j) {
                Wide sum=0;
                for(int64_t t=0;t<a.c;++t) sum+=Wide(a.entries[i*a.stride+t])*b.entries[t*b.stride+j];
                out.entries[i*out.stride+j]=mod.reduce(sum);
            }
        }
        r2_fmm_counts.multiplications+=U(a.r)*U(a.c)*U(b.c);
        ++r2_fmm_counts.leaves;
    } else {
        if(a.c==16) tile_sq<16>(&out,&a,&b,mod);
        else if(a.c==8) tile_sq<8>(&out,&a,&b,mod);
        else if(a.c==4) tile_sq<4>(&out,&a,&b,mod);
        else if(a.c==2) tile_sq<2>(&out,&a,&b,mod);
        else tile_sq<1>(&out,&a,&b,mod);
    }
}
inline size_t scratch_words(size_t n,size_t components) {
    size_t result=0;
    while(n>16) {
        n/=2;
        // 4 source quadrants + 4 sums on each side; 7 products + 2 sums.
        result+=(16*components+9*components*components)*n*n;
    }
    return result;
}
inline void winograd(M out,const M& a,const M& b,const Mont& mod,
                     size_t n,size_t components,U* arena) {
    if(n<=16) { leaf(out,a,b,mod,components==2); return; }
    const size_t h=n/2;
    auto alloc=[&](size_t rows,size_t cols) {
        M x=dense(arena,rows,cols,out); arena+=rows*cols; return x;
    };
    std::array<M,4> aq,bq,s,t;
    std::array<M,7> p;
    for(auto& x:aq) x=alloc(components*h,h);
    for(auto& x:bq) x=alloc(h,components*h);
    for(auto& x:s) x=alloc(components*h,h);
    for(auto& x:t) x=alloc(h,components*h);
    for(auto& x:p) x=alloc(components*h,components*h);
    M u=alloc(components*h,components*h),v=alloc(components*h,components*h);
    for(int q=0;q<4;++q) {
        extract(aq[q],a,h,components,1,q);
        extract(bq[q],b,h,1,components,q);
    }
    combine(s[0],aq[2],aq[3],mod);
    combine(s[1],s[0],aq[0],mod,true);
    combine(s[2],aq[0],aq[2],mod,true);
    combine(s[3],aq[1],s[1],mod,true);
    combine(t[0],bq[1],bq[0],mod,true);
    combine(t[1],bq[3],t[0],mod,true);
    combine(t[2],bq[3],bq[1],mod,true);
    combine(t[3],t[1],bq[2],mod,true);
    const std::array<M,7> aa{aq[0],aq[1],s[3],aq[3],s[0],s[1],s[2]};
    const std::array<M,7> bb{bq[0],bq[2],bq[3],t[3],t[0],t[1],t[2]};
    for(size_t j=0;j<7;++j) winograd(p[j],aa[j],bb[j],mod,h,components,arena);
    combine(v,p[0],p[1],mod); emit(out,v,h,components,components,0);
    combine(u,p[0],p[5],mod); // U2
    combine(v,u,p[6],mod);   // U3
    combine(u,u,p[4],mod);   // U4
    combine(u,u,p[2],mod); emit(out,u,h,components,components,1); // U5
    combine(u,v,p[3],mod,true); emit(out,u,h,components,components,2); // U6
    combine(v,v,p[4],mod); emit(out,v,h,components,components,3); // U7
    if(components==2) ++r2_fmm_counts.shared_nodes;
    else ++r2_fmm_counts.square_nodes;
}
} // namespace r2_fmm_detail

inline void r2_fmm(nmod_mat_struct* out,const nmod_mat_struct* a,
                   const nmod_mat_struct* b,const Mont& mod) {
    using namespace r2_fmm_detail;
    require(out&&a&&b&&a->entries&&b->entries&&out->entries,"R2 FMM null matrix");
    require(a->r>0&&a->r%2==0&&a->c>0&&a->r==b->c&&a->c==b->r&&
            out->r==a->r&&out->c==b->c,"R2 FMM requires (2m,Km)*(Km,2m)");
    const size_t m=size_t(a->r)/2;
    require(power2(m)&&a->c%int64_t(m)==0&&a->stride>=a->c&&b->stride>=b->c&&
            out->stride>=out->c&&a->mod.n==mod.q&&b->mod.n==mod.q&&out->mod.n==mod.q&&
            mod.q<(U(1)<<60)&&out->entries!=a->entries&&out->entries!=b->entries,
            "R2 FMM domain/alias violation");
    const size_t K=size_t(a->c)/m;
    if(m==4&&K==3) { tile_rect<8,12,8>(out,a,b,mod); return; }
    if(m==4&&K==4) { tile_rect<8,16,8>(out,a,b,mod); return; }
    const size_t scratch=std::max(scratch_words(m,2),scratch_words(2*m,1));
    static thread_local std::vector<U> arena;
    const size_t needed=4*m*m+scratch;
    if(arena.size()<needed) arena.resize(needed);
    M tmp=dense(arena.data(),2*m,2*m,*out);
    size_t slab=0;
    while(slab<K) {
        const size_t blocks=K-slab>=2?2:1;
        M av=view(*a,0,slab*m,2*m,blocks*m);
        M bv=view(*b,slab*m,0,blocks*m,2*m);
        M dst=slab==0?*out:tmp;
        winograd(dst,av,bv,mod,blocks*m,blocks==2?1:2,arena.data()+4*m*m);
        if(slab) combine(*out,*out,tmp,mod);
        slab+=blocks;
    }
}

inline std::array<U,3> r2_karatsuba(const U* a0,const U* a1,const U* b0,
                                  const U* b1,size_t K,const Mont& mod) {
    std::array<U,3> w{};
    for(size_t i=0;i<K;++i) {
        const U x=mod.mul(a0[i],b0[i]),z=mod.mul(a1[i],b1[i]);
        const U y=mod.sub(mod.sub(mod.mul(mod.add(a0[i],a1[i]),mod.add(b0[i],b1[i])),x),z);
        w[0]=mod.add(w[0],x); w[1]=mod.add(w[1],y); w[2]=mod.add(w[2],z);
        r2_fmm_counts.multiplications+=3;
    }
    return w;
}
