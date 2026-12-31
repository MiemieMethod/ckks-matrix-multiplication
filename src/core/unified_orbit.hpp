// Independent synthetic PPMM calibration. No keys, encoding, switching,
// demand labels or panel observations are used to construct the inputs.
#include "impl/r2_engine.hpp"
#include <charconv>

namespace {
using namespace r2;
using pj::J;
using Components = std::vector<std::array<Poly,4>>;

Pack synthetic(const Context& c, size_t count, Rng& rng) {
    Pack a;
    a.reserve(count);
    for (size_t x = 0; x < count; ++x)
        a.push_back({random_poly(c,rng,c.L),random_poly(c,rng,c.L),delta});
    return a;
}

// Check individual entries via a direct Montgomery inner product at the
// original input coordinates, including the Half-Key transpose of components.
void check_dots(Engine& engine, const Geometry& g, const Pack& a, const Pack& b,
                const Components& out, size_t rep) {
    const auto& orbits = engine.orbits(g.m);
    const size_t m = g.m;
    require(orbits.size() == g.N/m && out.size() == m,"orbit or output count");
    const std::array<size_t,3> offsets{0,m/2,m-1};
    for (size_t l = 0; l < engine.c.L; ++l) {
        const auto& mod = engine.c.nt[l].m;
        const auto& orbit = orbits.at((rep*103 + l*13) % orbits.size());
        const size_t i = (rep+l) % m;
        for (size_t t : offsets) {
            const size_t j = (i+t) % m;
            const bool flipped = t > m/2;
            for (size_t p = 0; p < 2; ++p) for (size_t q = 0; q < 2; ++q) {
                U dot = 0;
                for (size_t s = 0; s < g.K; ++s) for (size_t u = 0; u < m; ++u) {
                    const auto& left = a.at(s*m + (u+m-i)%m);
                    const auto& right = b.at(s*m + (j+m-u)%m);
                    const U x = part(left,p).v.at(l).at(orbit.at(i));
                    const U y = part(right,q).v.at(l).at(orbit.at(j));
                    dot = mod.add(dot,mod.mul(x,y));
                }
                const size_t component = flipped ? 2*q+p : 2*p+q;
                const size_t dest = orbit.at(flipped ? j : i);
                require(out.at(t).at(component).v.at(l).at(dest) == dot,
                        "PPMM dot or Half-Key scatter mismatch");
            }
        }
    }
}

U leaves_per_call(size_t m, size_t K) {
    if (m == 4 && (K == 3 || K == 4)) return 1; // direct rectangular tiles
    auto leaves = [](size_t width) {
        U result = 1;
        for (; width > 16; width /= 2) result *= 7;
        return result;
    };
    return (K/2)*leaves(2*m) + (K%2)*leaves(m);
}

struct ProbeCapture {
    Capture audit;
    ProbeCapture(Ledger& ledger, PanelTimes& times) : audit(ledger) {
        require(!panel_times,"overlapping probe");
        panel_times = &times;
    }
    ~ProbeCapture() { panel_times = nullptr; }
};

J measure_orbits(const Geometry& g,const Flint& fl) {
    Context c(g.N,{60,40,40},60);
    Keys empty;
    reformat(c,empty);
    Engine engine(c,fl,empty);
    engine.prepare(g,Options{},c.L);
    const U seed = mix(UINT64_C(0x4f52424954563200) ^ (U(g.N)<<32) ^ (U(g.m)<<16) ^ g.K);
    Rng rng{seed};
    const Pack a = synthetic(c,g.K*g.m,rng);
    const Pack b = synthetic(c,g.K*g.m,rng);
    const U calls = c.L*c.n/g.m;
    const U ops = expected_fmm(g,c.L);
    const U leaves = calls*leaves_per_call(g.m,g.K);

    J row = J::obj();
    row["kind"] = J("microbench");
    row["primitive"] = J("orbit_inclusive");
    row["unit"] = J("whole_ppmm");
    row["N"] = v5::num(c.n);
    row["L"] = v5::num(c.L);
    row["d"] = v5::num(g.d);
    row["m"] = v5::num(g.m);
    row["k"] = v5::num(g.k);
    row["K"] = v5::num(g.K);
    row["r_pack"] = v5::num(g.r_pack);
    row["seed"] = v5::num(seed);
    row["cpu"] = v5::num(0);
    row["orbit_limb_count"] = v5::num(calls);
    row["ppmm_ops"] = v5::num(ops);
    row["leaf_calls"] = v5::num(leaves);
    row["warmups_ms"] = J::arr();
    row["runs_ms"] = J::arr();
    row["gemm_runs_ms"] = J::arr();

    std::array<double,5> runs{};
    for (size_t rep = 0; rep <= runs.size(); ++rep) {
        meters = {};
        r2_fmm_counts = {};
        PanelTimes times;
        Ledger ledger;
        Components out;
        {
            ProbeCapture capture(ledger,times);
            // Engine::four starts Phase::PPMM after allocating the output
            // buffers. Its nested GEMM timer is diagnostic only.
            out = engine.four(a,b,g,true);
        }
        require(sched_getcpu() == 0 && times.ks == 0,"probe CPU or timer mismatch");
        require(meters.calls == calls && ledger.FMM == ops && r2_fmm_counts.leaves == leaves,
                "orbit call, multiplication or leaf count mismatch");
        const double ms = 1000*times.ppmm, gemm = 1000*meters.gemm;
        require(std::isfinite(ms) && gemm > 0 && gemm <= ms,"probe timing bounds");
        check_dots(engine,g,a,b,out,rep);
        if (rep == 0) row["warmups_ms"].a.push_back(v5::real(ms));
        else {
            runs[rep-1] = ms;
            row["runs_ms"].a.push_back(v5::real(ms));
            row["gemm_runs_ms"].a.push_back(v5::real(gemm));
        }
    }
    std::sort(runs.begin(),runs.end());
    row["median_ms"] = v5::real(runs[2]);
    row["check_pass"] = J::boolean(true);
    return row;
}
} // namespace

