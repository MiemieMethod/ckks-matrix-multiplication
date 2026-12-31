#pragma once
// C++17. Include after nmod_mat_struct in the backend's namespace.
// Requires <cstdint>, <cstddef>, <limits>, <stdexcept>, <vector>.
// Row-major FLINT views. All operands are distinct buffers; residues are
// canonical in [0,p). In particular, a Montgomery-encoded left and ordinary
// right operand produce a Montgomery-encoded result with the ordinary FLINT
// leaf. No conversion or scaling occurs in the linear combinations.
namespace r1_fmm_detail {
using Word = std::uint64_t;
using Size = std::size_t;
using Matrix = nmod_mat_struct;
using Leaf = void (*)(Matrix*, const Matrix*, const Matrix*);

// A sign of zero is a copy, never an addition into a zero-initialized block.
template<int sign>
inline void row(Word* dst, const Word* x, const Word* y, Size h, Word p) {
    if constexpr (sign == 0) {
        for (Size j = 0; j < h; ++j) dst[j] = x[j];
    } else {
        for (Size j = 0; j < h; ++j) {
            // Each unreduced expression is in [0,2p). No machine wrap.
            const Word v = sign > 0 ? x[j] + y[j] : x[j] + p - y[j];
            dst[j] = v >= p ? v - p : v;
        }
    }
}

// Q = 0,1,2,3 indexes NW,NE,SW,SE *inside* one component square.
// L has two component rows, R two component columns. Reduce the square
// dimension only; both component axes survive all recursion levels.
template<bool left, int q1, int sign = 0, int q2 = 0>
inline void form(Matrix& dst, const Matrix& src, Size h) {
    const Size s = static_cast<Size>(src.stride);
    const Size t = static_cast<Size>(dst.stride);
    for (Size k = 0; k < 2; ++k) {
        const Word* base = src.entries + k * 2 * h * (left ? s : 1);
        Word* to = dst.entries + k * h * (left ? t : 1);
        const Word* x = base + h * ((q1 / 2) * s + q1 % 2);
        const Word* y = base + h * ((q2 / 2) * s + q2 % 2);
        for (Size i = 0; i < h; ++i)
            row<sign>(to + i*t, x + i*s, y + i*s, h, src.mod.n);
    }
}

// Send one child product to the same spatial quadrant in each of U,V,W,X.
template<int quadrant, int sign = 0>
inline void emit(Matrix& dst, const Matrix& child, Size h) {
    const Size s = static_cast<Size>(child.stride);
    const Size t = static_cast<Size>(dst.stride);
    for (Size r = 0; r < 2; ++r) {
        for (Size c = 0; c < 2; ++c) {
            Word* to = dst.entries + h * ((2*r + quadrant/2)*t + 2*c + quadrant%2);
            const Word* from = child.entries + h * (r*s + c);
            for (Size i = 0; i < h; ++i) {
                Word* d = to + i*t;
                if constexpr (sign == 0) row<0>(d, from + i*s, nullptr, h, dst.mod.n);
                else row<sign>(d, d, from + i*s, h, dst.mod.n);
            }
        }
    }
}

inline Matrix dense(Word* ptr, Size rows, Size cols, const Matrix& ref) {
    return {ptr, static_cast<std::int64_t>(rows), static_cast<std::int64_t>(cols),
            static_cast<std::int64_t>(cols), ref.mod};
}

inline void recurse(Matrix& out, const Matrix& a, const Matrix& b, Leaf leaf,
                    Size n, Size cutoff, Word* scratch) {
    if (n <= cutoff) {
        leaf(&out, &a, &b);
        return;
    }
    const Size h = n / 2, area = h*h;
    Matrix l = dense(scratch, 2*h, h, a);
    Matrix r = dense(scratch + 2*area, h, 2*h, b);
    Matrix y = dense(scratch + 4*area, 2*h, 2*h, out);
    const auto product = [&] {
        recurse(y, l, r, leaf, h, cutoff, scratch + 8*area);
    };
    // 5 left and 5 right two-component sums, 8 four-component output
    // sums. Total 52 h^2 field additions/subtractions per internal node.
    form<true,0,1,3>(l,a,h);  form<false,0,1,3>(r,b,h);  product(); // P1
    emit<0>(out,y,h);         emit<3>(out,y,h);
    form<true,2,1,3>(l,a,h);  form<false,0>(r,b,h);      product(); // P2
    emit<2>(out,y,h);         emit<3,-1>(out,y,h);
    form<true,0>(l,a,h);      form<false,1,-1,3>(r,b,h); product(); // P3
    emit<1>(out,y,h);         emit<3,1>(out,y,h);
    form<true,3>(l,a,h);      form<false,2,-1,0>(r,b,h); product(); // P4
    emit<0,1>(out,y,h);       emit<2,1>(out,y,h);
    form<true,0,1,1>(l,a,h);  form<false,3>(r,b,h);      product(); // P5
    emit<0,-1>(out,y,h);      emit<1,1>(out,y,h);
    form<true,2,-1,0>(l,a,h); form<false,0,1,1>(r,b,h);  product(); // P6
    emit<3,1>(out,y,h);
    form<true,1,-1,3>(l,a,h); form<false,2,1,3>(r,b,h);  product(); // P7
    emit<0,1>(out,y,h);
}
} // namespace r1_fmm_detail

// leaf must overwrite its output and honor stride. Pass nmod_mat_mul_classical.
// One reusable, non-reentrant arena per calling thread, live up to the largest
// problem seen. At leaf width b the requested scratch is 8*(D^2-b^2)/3 words,
// excluding FLINT's private work buffers. No recursive allocations here.
// Throws invalid_argument on malformed shape/modulus/cutoff, length_error on
// impossible dimensions, or standard vector allocation exceptions.
inline void r1_fmm(nmod_mat_struct* out, const nmod_mat_struct* A,
                   const nmod_mat_struct* B,
                   void (*leaf)(nmod_mat_struct*, const nmod_mat_struct*,
                                const nmod_mat_struct*),
                   std::size_t cutoff) {
    using namespace r1_fmm_detail;
    if (!out || !A || !B || !leaf || !out->entries || !A->entries || !B->entries ||
        !cutoff || A->c <= 0 || A->c > std::numeric_limits<std::int64_t>::max()/2 ||
        A->r != 2*A->c || B->r != A->c || B->c != A->r ||
        out->r != A->r || out->c != B->c || A->stride < A->c ||
        B->stride < B->c || out->stride < out->c ||
        A->mod.n < 2 || A->mod.n >= (Word(1) << 62) ||
        B->mod.n != A->mod.n || out->mod.n != A->mod.n ||
        out->entries == A->entries || out->entries == B->entries)
        throw std::invalid_argument("r1_fmm: expected (2D,D)*(D,2D), matching p and distinct output");
    const Size n = static_cast<Size>(A->c);
    if ((n & (n-1)) != 0) throw std::invalid_argument("r1_fmm: D must be dyadic");
    if (n <= cutoff) { leaf(out, A, B); return; }
    if (n > std::numeric_limits<Size>::max()/8/n)
        throw std::length_error("r1_fmm: scratch size overflow");
    Size words = 0;
    for (Size width = n; width > cutoff; width /= 2) words += 2*width*width;
    static thread_local std::vector<Word> arena;
    if (arena.size() < words) arena.resize(words);
    recurse(*out, *A, *B, leaf, n, cutoff, arena.data());
}
