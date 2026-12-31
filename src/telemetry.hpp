#pragma once
#include <openssl/evp.h>
#include <type_traits>
namespace audit29 {
using namespace r2;
struct Sha {
 EVP_MD_CTX* v = EVP_MD_CTX_new();
 Sha(){require(v && EVP_DigestInit_ex(v, EVP_sha256(), nullptr)==1,"digest init");}
 ~Sha(){EVP_MD_CTX_free(v);}
 Sha(const Sha&)=delete;
 void bytes(const void* p,size_t n){require(EVP_DigestUpdate(v,p,n)==1,"hash update");}
 void add(U x){bytes(&x,sizeof(x));}
 void add(const Vec& v){bytes(v.data(),v.size()*sizeof(U));}
 void add(const Poly& p){for(auto& v:p.v)add(v);}
 void add(const Ct& ct){add(ct.b);add(ct.a);}
 void add(const Key& key){for(const auto& x:key.digits)add(x);}
 void add(const Keys& keys){for(auto b:{&keys.autos,&keys.products})for(auto& q:*b){add(q.first);add(q.second);}}
 template<class T> void add(const T& arr){for(const auto& x:arr)add(x);}
 std::string finish(){unsigned char out[32];unsigned int size=0;require(EVP_DigestFinal_ex(v,out,&size)==1&&size==32,"hash final");std::ostringstream os;os<<std::hex<<std::setfill('0');for(unsigned char x:out)os<<std::setw(2)<<unsigned(x);return os.str();}
};
template<class... Ts> inline std::string hash(const Ts&... x){Sha h;(h.add(x),...);return h.finish();}
inline double cpu(){timespec t{}; require(!clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t),"process clock");return t.tv_sec+1.e-9*t.tv_nsec;}
inline std::string iso(){timespec t{};clock_gettime(CLOCK_REALTIME,&t);std::tm ts{};gmtime_r(&t.tv_sec,&ts);char buf[64];std::strftime(buf,sizeof(buf),"%FT%T",&ts);std::ostringstream s;s<<buf<<"."<<std::setw(9)<<std::setfill('0')<<t.tv_nsec<<"Z";return s.str();}
inline void worst(pj::J& j,size_t flat,size_t d){j["worst_index_bij"]=v5::integers(Vec{flat/(d*d),flat/d%d,flat%d});j["nonfinite_count"]=v5::num(0);}
inline void timing(pj::J& j,const std::string& begin,double proc){j["begin_utc"]=pj::J(begin);j["end_utc"]=pj::J(iso());j["invocation_cpu_ms"]=v5::real(1000*(cpu()-proc));}
}
