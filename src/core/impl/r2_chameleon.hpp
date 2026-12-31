#pragma once
#include "r2_engine.hpp"

namespace r2 {
// Chameleon sections 5.2-5.3 and 10.1-10.3. Independent square CCMM
// instances form one compatibility group. All panel demands fit in a
// single conventional SinC evaluation, so Gamma(k) <= Gamma(k0) = 1
// is exactly the occupied-slot test below. No sharing across requests.
struct ChameleonPlan {
    struct Slot { size_t batch,alpha,gamma,beta; };
    size_t N,d,batches;
    bool real;
    std::string pairing;
    size_t t=1,w=0,k=0;
    std::vector<Slot> slots;

    ChameleonPlan(size_t degree,size_t dimension,size_t count,bool is_real,
                  const std::string& mode="auto"):
        N(degree),d(dimension),batches(count),real(is_real),
        pairing(mode=="auto"?(is_real?"rows":"none"):mode) {
        require(power2(N)&&power2(d)&&d>=2&&d<=N/2&&batches>0&&batches<=N/(2*d),
                "Chameleon needs one conventional square SinC batch");
        require(pairing=="none"||(real&&(pairing=="rows"||pairing=="cols")),
                "Chameleon pairing requires real inputs and a common operand");
        // For t>1 every tile can be paired along an even output axis.
        // Maximize k=N*t/d over supported widths, without multiplying
        // candidate slot counts that could overflow for infeasible t.
        for(size_t q=2;q<=d;q*=2) {
            const size_t capacity=N/(d/q)/2;
            const size_t groups=pairing=="none"?q:q/2;
            if(batches<=capacity/q/q/groups)t=q;
        }
        w=d/t;
        k=N/w;
        if(t==1)pairing="none";
        const size_t da=pairing=="rows"?2:1,db=pairing=="cols"?2:1;
        const size_t occupied=batches*(t/da)*(t/db)*t;
        require(occupied<=k/2,"Chameleon slot capacity");
        slots.reserve(occupied);
        for(size_t b=0;b<batches;++b)
            for(size_t a=0;a<t;a+=da)
                for(size_t j=0;j<t;j+=db)
                    for(size_t h=0;h<t;++h)
                        slots.push_back({b,a,h,j});
        require(slots.size()==occupied,"Chameleon assignment size");
    }
};
} // namespace r2
