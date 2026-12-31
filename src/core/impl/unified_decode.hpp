#pragma once
#include "r2_baselines.hpp"

namespace r2 {
// Same Read2, two inverse transforms and cached twiddle convention as
// SincRunner::decode_columns. Only the FFT length differs. The caller
// maps just the live positions to logical results.
inline void decode_two(const Context& c, Poly& x, Real scale,
                       const ClientTables& tab, const Read2& crt,
                       std::vector<Complex>& z) {
    require(x.v.size()==2 && z.size()==c.n,"two-prime decoder shape");
    ClientTableScope tables(tab);
    for(size_t l=0;l<2;++l)c.nt[l].inverse(x.v[l]);
    for(size_t j=0;j<c.n;++j)
        z[j]=(crt.center(x.v[0][j],x.v[1][j])/scale)*tab.dec[j];
    fft(z,false);
}

inline std::vector<size_t> slot_order(size_t n) {
    std::vector<size_t> map(n/2);
    U gp=1;
    for(auto& j:map) { j=(gp-1)/2;gp=(gp*5)%(2*n); }
    return map;
}

// Standalone calibration still charges materialization of one slot vector.
inline std::vector<Complex> decode_primitive(const Client& client,Poly& x,Real scale) {
    const auto& c=client.c;
    std::vector<Complex> z(c.n),slots(c.n/2);
    decode_two(c,x,scale,client.tables,Read2(c),z);
    U gp=1;
    for(auto& s:slots) { s=z[(gp-1)/2];gp=(gp*5)%(2*c.n); }
    return slots;
}
} // namespace r2
