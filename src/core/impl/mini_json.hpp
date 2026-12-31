#pragma once
#include <cctype>
#include <variant>
// Deliberately small strict JSON reader/writer. Integers are retained as decimal
// text: 64-bit seeds and primes never pass through double.
namespace pj {
struct J {
    enum Kind { Null, Bool, Num, Str, Arr, Obj } kind = Null;
    std::string s; std::vector<J> a; std::map<std::string,J> o;
    J()=default;
    explicit J(const char* x):kind(Str),s(x){}
    explicit J(const std::string& x):kind(Str),s(x){}
    static J num(const std::string& x){J r;r.kind=Num;r.s=x;return r;}
    static J boolean(bool x){J r;r.kind=Bool;r.s=x?"true":"false";return r;}
    static J arr(){J r;r.kind=Arr;return r;}
    static J obj(){J r;r.kind=Obj;return r;}
    bool has(const std::string& k)const{return kind==Obj&&o.count(k);}
    const J& at(const std::string& k)const{if(kind!=Obj)throw std::runtime_error("JSON: object required");return o.at(k);}
    J& operator[](const std::string& k){if(kind==Null)kind=Obj;if(kind!=Obj)throw std::runtime_error("JSON object");return o[k];}
    std::string string()const{if(kind!=Str)throw std::runtime_error("JSON string required");return s;}
    std::uint64_t u()const {
        if(kind!=Str&&kind!=Num)throw std::runtime_error("JSON unsigned integer required");
        if(s.empty()||s.find_first_not_of("0123456789")!=std::string::npos)throw std::runtime_error("JSON invalid unsigned integer");
        std::size_t used=0;auto r=std::stoull(s,&used);if(used!=s.size())throw std::runtime_error("JSON integer suffix");return r;
    }
    bool boolean()const{if(kind!=Bool)throw std::runtime_error("JSON bool required");return s=="true";}
};
inline std::string quote(const std::string& s){std::string r="\"";for(unsigned char c:s){
    if(c=='"'||c=='\\'){r+='\\';r+=char(c);}else if(c=='\n')r+="\\n";else if(c=='\r')r+="\\r";else if(c=='\t')r+="\\t";
    else if(c<32){const char* h="0123456789abcdef";r+="\\u00";r+=h[c>>4];r+=h[c&15];}else r+=char(c);
}return r+'"';}
inline std::string dump(const J& j){switch(j.kind){case J::Null:return "null";case J::Str:return quote(j.s);case J::Num:case J::Bool:return j.s;
case J::Arr:{std::string r="[";for(const auto& v:j.a){if(r.size()>1)r+=',';r+=dump(v);}return r+"]";}
case J::Obj:{std::string r="{";for(const auto& v:j.o){if(r.size()>1)r+=',';r+=quote(v.first)+":"+dump(v.second);}return r+"}";}}throw std::runtime_error("JSON kind");}
struct Parser {
    const std::string& s;std::size_t p=0;
    void ws(){while(p<s.size()&&std::isspace(static_cast<unsigned char>(s[p])))++p;}
    char take(){if(p>=s.size())throw std::runtime_error("JSON EOF");return s[p++];}
    void expect(char c){if(take()!=c)throw std::runtime_error("JSON punctuation");}
    std::string string(){expect('"');std::string r;for(;;){char c=take();if(c=='"')return r;if(static_cast<unsigned char>(c)<32)throw std::runtime_error("JSON control");
        if(c!='\\'){r+=c;continue;}c=take();switch(c){case '"':case '\\':case '/':r+=c;break;case 'b':r+='\b';break;case 'f':r+='\f';break;case 'n':r+='\n';break;case 'r':r+='\r';break;case 't':r+='\t';break;
        case 'u':{unsigned v=0;for(int k=0;k<4;++k){char h=take();v*=16;if(h>='0'&&h<='9')v+=h-'0';else if(h>='a'&&h<='f')v+=h-'a'+10;else if(h>='A'&&h<='F')v+=h-'A'+10;else throw std::runtime_error("JSON hex");}
            if(v>=0xD800&&v<=0xDFFF)throw std::runtime_error("JSON surrogate unsupported");
            if(v<128)r+=char(v);else if(v<2048){r+=char(0xC0|(v>>6));r+=char(0x80|(v&63));}else{r+=char(0xE0|(v>>12));r+=char(0x80|((v>>6)&63));r+=char(0x80|(v&63));}break;}
        default:throw std::runtime_error("JSON escape");}}
    }
    J value(int depth=0){if(depth>64)throw std::runtime_error("JSON depth");ws();if(p>=s.size())throw std::runtime_error("JSON missing value");char c=s[p];
        if(c=='"')return J(string());
        if(c=='{'||c=='['){++p;bool obj=c=='{';J r=obj?J::obj():J::arr();ws();if(p<s.size()&&s[p]==(obj?'}':']')){++p;return r;}
            for(;;){ws();if(obj){std::string k=string();ws();expect(':');if(r.o.count(k))throw std::runtime_error("JSON duplicate key");r.o.emplace(k,value(depth+1));}else r.a.push_back(value(depth+1));ws();c=take();if(c==(obj?'}':']'))return r;if(c!=',')throw std::runtime_error("JSON separator");}}
        for(const std::string word:{"true","false","null"})if(s.compare(p,word.size(),word)==0){p+=word.size();if(word=="null")return J();return J::boolean(word=="true");}
        std::size_t first=p;if(s[p]=='-')++p;std::size_t digits=p;while(p<s.size()&&std::isdigit(static_cast<unsigned char>(s[p])))++p;if(digits==p)throw std::runtime_error("JSON number");
        if(p-digits>1&&s[digits]=='0')throw std::runtime_error("JSON leading zero");
        if(p<s.size()&&s[p]=='.'){++p;digits=p;while(p<s.size()&&std::isdigit(static_cast<unsigned char>(s[p])))++p;if(p==digits)throw std::runtime_error("JSON fraction");}
        if(p<s.size()&&(s[p]=='e'||s[p]=='E')){++p;if(p<s.size()&&(s[p]=='+'||s[p]=='-'))++p;digits=p;while(p<s.size()&&std::isdigit(static_cast<unsigned char>(s[p])))++p;if(p==digits)throw std::runtime_error("JSON exponent");}
        return J::num(s.substr(first,p-first));
    }
};
inline J parse(const std::string& s){Parser p{s};if(s.size()>=3&&static_cast<unsigned char>(s[0])==239)p.p=3;J r=p.value();p.ws();if(p.p!=s.size())throw std::runtime_error("JSON trailing bytes");return r;}
inline std::string read(const std::string& path){std::ifstream f(path,std::ios::binary);if(!f)throw std::runtime_error("Cannot read "+path);return {std::istreambuf_iterator<char>(f),std::istreambuf_iterator<char>()};}
inline J load(const std::string& path){return parse(read(path));}
inline void save(const std::string& path,const J& j){std::ofstream f(path,std::ios::binary);if(!f)throw std::runtime_error("Cannot write "+path);f<<dump(j)<<'\n';if(!f)throw std::runtime_error("Write failure "+path);}
}
