#pragma once
// Incremental SHA-256 for the transport only. No FHE arithmetic is involved.
struct StreamHash {
    std::array<std::uint32_t,8> h{{0x6a09e667U,0xbb67ae85U,0x3c6ef372U,0xa54ff53aU,0x510e527fU,0x9b05688cU,0x1f83d9abU,0x5be0cd19U}};
    std::array<unsigned char,64> pending{};std::size_t filled=0;U bytes=0;
    static std::uint32_t rotr(std::uint32_t x,unsigned r){return (x>>r)|(x<<(32-r));}
    void block(){
        static constexpr std::array<std::uint32_t,64> k={
            0x428a2f98U,0x71374491U,0xb5c0fbcfU,0xe9b5dba5U,0x3956c25bU,0x59f111f1U,0x923f82a4U,0xab1c5ed5U,0xd807aa98U,0x12835b01U,0x243185beU,0x550c7dc3U,0x72be5d74U,0x80deb1feU,0x9bdc06a7U,0xc19bf174U,
            0xe49b69c1U,0xefbe4786U,0x0fc19dc6U,0x240ca1ccU,0x2de92c6fU,0x4a7484aaU,0x5cb0a9dcU,0x76f988daU,0x983e5152U,0xa831c66dU,0xb00327c8U,0xbf597fc7U,0xc6e00bf3U,0xd5a79147U,0x06ca6351U,0x14292967U,
            0x27b70a85U,0x2e1b2138U,0x4d2c6dfcU,0x53380d13U,0x650a7354U,0x766a0abbU,0x81c2c92eU,0x92722c85U,0xa2bfe8a1U,0xa81a664bU,0xc24b8b70U,0xc76c51a3U,0xd192e819U,0xd6990624U,0xf40e3585U,0x106aa070U,
            0x19a4c116U,0x1e376c08U,0x2748774cU,0x34b0bcb5U,0x391c0cb3U,0x4ed8aa4aU,0x5b9cca4fU,0x682e6ff3U,0x748f82eeU,0x78a5636fU,0x84c87814U,0x8cc70208U,0x90befffaU,0xa4506cebU,0xbef9a3f7U,0xc67178f2U};
        std::array<std::uint32_t,64> w{};for(std::size_t i=0;i<16;++i)for(unsigned j=0;j<4;++j)w[i]=(w[i]<<8)|pending[4*i+j];
        for(std::size_t i=16;i<64;++i){auto a=w[i-15],b=w[i-2];w[i]=w[i-16]+(rotr(a,7)^rotr(a,18)^(a>>3))+w[i-7]+(rotr(b,17)^rotr(b,19)^(b>>10));}
        auto a=h[0],b=h[1],c=h[2],d=h[3],e=h[4],f=h[5],g=h[6],z=h[7];
        for(std::size_t i=0;i<64;++i){auto s1=rotr(e,6)^rotr(e,11)^rotr(e,25);auto t1=z+s1+((e&f)^((~e)&g))+k[i]+w[i];auto t2=(rotr(a,2)^rotr(a,13)^rotr(a,22))+((a&b)^(a&c)^(b&c));z=g;g=f;f=e;e=d+t1;d=c;c=b;b=a;a=t1+t2;}
        h[0]+=a;h[1]+=b;h[2]+=c;h[3]+=d;h[4]+=e;h[5]+=f;h[6]+=g;h[7]+=z;
    }
    void add(const void* data,std::size_t count){bytes+=count;const auto* p=static_cast<const unsigned char*>(data);while(count){std::size_t n=std::min(count,64-filled);std::memcpy(pending.data()+filled,p,n);p+=n;count-=n;filled+=n;if(filled==64){block();filled=0;}}}
    std::string digest()const{auto copy=*this;U bits=bytes*8;unsigned char first=128,zero=0;copy.add(&first,1);while(copy.filled!=56)copy.add(&zero,1);unsigned char tail[8];for(unsigned j=0;j<8;++j)tail[7-j]=static_cast<unsigned char>(bits>>(8*j));copy.add(tail,8);std::ostringstream s;s<<std::hex<<std::setfill('0');for(auto x:copy.h)s<<std::setw(8)<<x;return s.str();}
};
