#include "dosage_source.h"
#include "portable_temp_file.h"
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace cosmic {
namespace {
constexpr std::uint32_t K[64]={
0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
std::uint32_t rotr(std::uint32_t x,unsigned n){return (x>>n)|(x<<(32-n));}
void hashBlock(const unsigned char* b,std::array<std::uint32_t,8>& h){
    std::uint32_t w[64];
    for(unsigned i=0;i<16;++i)w[i]=(std::uint32_t(b[4*i])<<24)|(std::uint32_t(b[4*i+1])<<16)|
                                     (std::uint32_t(b[4*i+2])<<8)|b[4*i+3];
    for(unsigned i=16;i<64;++i){
        const auto x=w[i-15],y=w[i-2];
        w[i]=w[i-16]+(rotr(x,7)^rotr(x,18)^(x>>3))+w[i-7]+(rotr(y,17)^rotr(y,19)^(y>>10));
    }
    auto a=h[0],c=h[2],d=h[3],e=h[4],f=h[5],g=h[6],hh=h[7],bb=h[1];
    for(unsigned i=0;i<64;++i){
        auto t1=hh+(rotr(e,6)^rotr(e,11)^rotr(e,25))+((e&f)^(~e&g))+K[i]+w[i];
        auto t2=(rotr(a,2)^rotr(a,13)^rotr(a,22))+((a&bb)^(a&c)^(bb&c));
        hh=g;g=f;f=e;e=d+t1;d=c;c=bb;bb=a;a=t1+t2;
    }
    h[0]+=a;h[1]+=bb;h[2]+=c;h[3]+=d;h[4]+=e;h[5]+=f;h[6]+=g;h[7]+=hh;
}
std::vector<std::string> fields(std::string line){
    if(!line.empty()&&line.back()=='\r')line.pop_back();
    std::vector<std::string> f;std::size_t begin=0;
    for(;;){auto end=line.find(',',begin);f.push_back(line.substr(begin,end==std::string::npos?end:end-begin));
        if(end==std::string::npos)break;begin=end+1;}
    return f;
}
void checkId(const std::string& id){
    if(id.empty()||id.find_first_of(" \t\r\n\"")!=std::string::npos)
        throw std::runtime_error("Empty or invalid dosage ID");
}
double parse(const std::string& token){
    if(token.empty())throw std::runtime_error("Empty numeric dosage token");
    double value=0;
    const char* begin=token.data();if(*begin=='+')++begin;
    if(begin==token.data()+token.size())throw std::runtime_error("Malformed dosage token");
    if (token[0] == '+' && (*begin == '+' || *begin == '-'))
        throw std::runtime_error("Malformed double-sign dosage token");
#if defined(__APPLE__)
    std::istringstream parser(std::string(begin,token.data()+token.size()));parser.imbue(std::locale::classic());
    parser>>std::noskipws>>value;
    if(!parser||parser.peek()!=std::char_traits<char>::eof())throw std::runtime_error("Malformed dosage token");
#else
    auto result=std::from_chars(begin,token.data()+token.size(),value,std::chars_format::general);
    if(result.ec!=std::errc{}||result.ptr!=token.data()+token.size())throw std::runtime_error("Malformed dosage token");
#endif
    if(!std::isfinite(value)||value<0||value>2)throw std::runtime_error("Non-finite or out-of-range dosage");
    return value;
}
void seekSpool(FILE* f,std::size_t offset){
    if(offset>std::size_t(std::numeric_limits<std::int64_t>::max()))throw std::overflow_error("Dosage seek overflow");
#ifdef _WIN32
    if(_fseeki64(f,static_cast<__int64>(offset),SEEK_SET)!=0)throw std::runtime_error("Dosage spool seek failed");
#else
    if(::fseeko(f,static_cast<off_t>(offset),SEEK_SET)!=0)throw std::runtime_error("Dosage spool seek failed");
#endif
}
std::size_t safeProduct(std::size_t a,std::size_t b){
    if(b&&a>std::numeric_limits<std::size_t>::max()/b)throw std::overflow_error("Dosage dimension overflow");
    return a*b;
}
}
std::string dosageFileSha256(const std::string& path){
    std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("Cannot open dosage file for SHA256");
    std::array<std::uint32_t,8> h{{0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19}};
    std::array<unsigned char,65536> buffer{};std::uint64_t bytes=0;std::size_t tail=0;
    while(in){
        in.read(reinterpret_cast<char*>(buffer.data()),buffer.size());
        const auto n=std::size_t(in.gcount());
        if(bytes>std::numeric_limits<std::uint64_t>::max()/8-n)throw std::overflow_error("SHA256 input too large");
        bytes+=n;
        std::size_t i=0;for(;i+64<=n;i+=64)hashBlock(buffer.data()+i,h);
        tail=n-i;
        if(tail)std::memmove(buffer.data(),buffer.data()+i,tail);
    }
    if(in.bad())throw std::runtime_error("SHA256 file read failed");
    buffer[tail++]=0x80;const auto end=tail<=56?64U:128U;
    std::fill(buffer.begin()+tail,buffer.begin()+end,0);
    const auto bits=bytes*8;for(unsigned i=0;i<8;++i)buffer[end-1-i]=static_cast<unsigned char>(bits>>(8*i));
    hashBlock(buffer.data(),h);if(end==128)hashBlock(buffer.data()+64,h);
    std::ostringstream out;out<<std::hex<<std::setfill('0');for(auto x:h)out<<std::setw(8)<<x;return out.str();
}
std::size_t checkedDosageElements(std::size_t rows,std::size_t cols,std::size_t budget){
    if(rows>std::size_t(std::numeric_limits<Eigen::Index>::max())||cols>std::size_t(std::numeric_limits<Eigen::Index>::max()))
        throw std::overflow_error("Dosage Eigen dimension overflow");
    const auto elements=safeProduct(rows,cols);
    if(elements>std::size_t(std::numeric_limits<Eigen::Index>::max()))throw std::overflow_error("Dosage Eigen size overflow");
    const auto bytes=safeProduct(elements,sizeof(double)+sizeof(std::uint8_t));
    if(bytes>budget)throw std::length_error("Dosage block exceeds memory budget");
    return elements;
}
std::vector<std::size_t> dosageMapIds(const std::vector<std::string>& all,const std::vector<std::string>& wanted){
    std::unordered_map<std::string,std::size_t> map;
    for(std::size_t i=0;i<all.size();++i)if(!map.emplace(all[i],i).second)throw std::runtime_error("Duplicate source mapping ID");
    std::unordered_set<std::string> used;std::vector<std::size_t> result;
    for(const auto& id:wanted){auto it=map.find(id);if(it==map.end()||!used.insert(id).second)
        throw std::runtime_error("Missing or duplicate requested dosage ID");result.push_back(it->second);}
    return result;
}
CsvDosageSource::CsvDosageSource(const std::string& path,const std::string& expected,std::size_t budget):budget_(budget){
    if(expected.size()!=64||expected.find_first_not_of("0123456789abcdef")!=std::string::npos)
        throw std::invalid_argument("Expected dosage SHA256 must be 64 lowercase hex characters");
    metadata_.sha256=dosageFileSha256(path);
    if(metadata_.sha256!=expected)throw std::runtime_error("Dosage SHA256 mismatch before processing");
    std::ifstream in(path,std::ios::binary);std::string line;
    if(!std::getline(in,line))throw std::runtime_error("Empty dosage CSV");
    auto head=fields(line);if(head.size()<2||head[0]!="ID")throw std::runtime_error("Dosage CSV requires ID,variant... header");
    metadata_.variant_ids.assign(head.begin()+1,head.end());std::unordered_set<std::string> used;
    for(const auto& id:metadata_.variant_ids){checkId(id);if(!used.insert(id).second)throw std::runtime_error("Duplicate dosage variant ID");}
    const auto m=metadata_.variant_ids.size();checkedDosageElements(1,m,budget_);
    if(m>std::size_t(std::numeric_limits<int>::max()))throw std::overflow_error("Too many dosage variants");
    row_bytes_=safeProduct(m,sizeof(double)+sizeof(std::uint8_t));
    spool_.reset(detail::open_temporary_binary_file());if(!spool_)throw std::runtime_error("Cannot allocate private dosage spool");
    std::vector<double> row(m);std::vector<std::uint8_t> mask(m);
    used.clear();
    while(std::getline(in,line)){
        auto f=fields(line);if(f.size()!=m+1)throw std::runtime_error("Truncated or inconsistent dosage CSV row");
        checkId(f[0]);if(!used.insert(f[0]).second)throw std::runtime_error("Duplicate dosage sample ID");
        metadata_.sample_ids.push_back(f[0]);
        if(metadata_.sample_ids.size()>std::size_t(std::numeric_limits<int>::max()))throw std::overflow_error("Too many dosage samples");
        const auto file_bytes=safeProduct(metadata_.sample_ids.size(),row_bytes_);
        if(file_bytes>std::size_t(std::numeric_limits<std::int64_t>::max()))throw std::overflow_error("Dosage spool overflow");
        for(std::size_t j=0;j<m;++j){
            mask[j]=(f[j+1]=="NA"||f[j+1]==".")?1:0;
            row[j]=mask[j]?0.0:parse(f[j+1]);
        }
        if(std::fwrite(row.data(),sizeof(double),m,spool_.get())!=m||
           std::fwrite(mask.data(),sizeof(std::uint8_t),m,spool_.get())!=m)throw std::runtime_error("Dosage spool write failed");
    }
    if(in.bad()||metadata_.sample_ids.empty())throw std::runtime_error("Dosage CSV read failed or no samples");
    if(std::fflush(spool_.get())!=0)throw std::runtime_error("Dosage spool flush failed");
    if(dosageFileSha256(path)!=expected)throw std::runtime_error("Dosage CSV changed during processing");
}
CsvDosageSource::~CsvDosageSource()=default;
DosageBlock CsvDosageSource::readBlock(std::size_t first,std::size_t count,const DosageSampleMapping* samples)const{
    const auto m=metadata_.variant_ids.size(),n=metadata_.sample_ids.size();
    if(first>m||count>m-first)throw std::out_of_range("Dosage variant block bounds");
    DosageBlock block;
    if(samples)block.samples=*samples;
    else {block.samples.source_indices.resize(n);std::iota(block.samples.source_indices.begin(),block.samples.source_indices.end(),0);}
    std::unordered_set<std::size_t> used;
    for(auto i:block.samples.source_indices)if(i>=n||!used.insert(i).second)throw std::out_of_range("Invalid dosage sample mapping");
    checkedDosageElements(block.samples.source_indices.size(),count,budget_);
    block.variants.source_indices.resize(count);std::iota(block.variants.source_indices.begin(),block.variants.source_indices.end(),first);
    block.values.resize(block.samples.source_indices.size(),count);block.missing.resize(block.values.rows(),block.values.cols());
    if(!count||block.values.rows()==0)return block;
    std::vector<double> row(count);std::vector<std::uint8_t> mask(count);
    std::lock_guard<std::mutex> lock(mutex_);
    for(std::size_t k=0;k<block.samples.source_indices.size();++k){
        const auto base=safeProduct(block.samples.source_indices[k],row_bytes_);
        seekSpool(spool_.get(),base+safeProduct(first,sizeof(double)));
        if(std::fread(row.data(),sizeof(double),count,spool_.get())!=count)throw std::runtime_error("Dosage spool read failed");
        seekSpool(spool_.get(),base+safeProduct(m,sizeof(double))+first);
        if(std::fread(mask.data(),sizeof(std::uint8_t),count,spool_.get())!=count)throw std::runtime_error("Dosage mask read failed");
        for(std::size_t j=0;j<count;++j){block.values(k,j)=row[j];block.missing(k,j)=mask[j];}
    }
    return block;
}
DosageStatistics computeDosageStatistics(const DosageSource& source,std::size_t size){
    if(!size)throw std::invalid_argument("Zero dosage block size");
    const auto m=source.metadata().variant_ids.size();DosageStatistics s;
    s.means.resize(m);s.inv_stds.resize(m);s.allele_frequencies.resize(m);
    for(std::size_t first=0;first<m;){
        const auto count=std::min(size,m-first);auto b=source.readBlock(first,count);
        for(std::size_t j=0;j<count;++j){
            double sum=0;std::size_t n=0;
            for(Eigen::Index i=0;i<b.values.rows();++i)if(!b.missing(i,j)){sum+=b.values(i,j);++n;}
            const double mean=n?sum/n:0,p=mean/2,v=2*p*(1-p);
            s.means[first+j]=mean;s.allele_frequencies[first+j]=p;s.inv_stds[first+j]=n&&v>=1e-9?1/std::sqrt(v):0;
            s.sum2pq+=v;s.grm_markers.source_indices.push_back(first+j);s.effect_markers.source_indices.push_back(first+j);
        }first+=count;
    }
    return s;
}
DosageMatrix computeDosageGrm(const DosageSource& source,const DosageStatistics& s,std::size_t size){
    const auto n=source.metadata().sample_ids.size(),m=source.metadata().variant_ids.size();
    if(!size||s.means.size()!=m||!std::isfinite(s.sum2pq)||s.sum2pq<=0)throw std::invalid_argument("Invalid dosage GRM statistics");
    checkedDosageElements(n,n,std::numeric_limits<std::size_t>::max());
    DosageMatrix g=DosageMatrix::Zero(n,n);
    for(std::size_t first=0;first<m;){
        auto count=std::min(size,m-first);auto b=source.readBlock(first,count);
        for(std::size_t j=0;j<count;++j)for(Eigen::Index i=0;i<b.values.rows();++i)
            b.values(i,j)=b.missing(i,j)?0:b.values(i,j)-s.means[first+j];
        g.noalias()+=b.values*b.values.transpose();first+=count;
    }
    g/=s.sum2pq;return g;
}
Eigen::VectorXd dosageStandardizedTranspose(const DosageSource& source,const DosageStatistics& s,
                                           const Eigen::VectorXd& q,const DosageSampleMapping& samples,std::size_t size){
    const auto m=source.metadata().variant_ids.size();
    if(!size||q.size()!=Eigen::Index(samples.source_indices.size())||s.means.size()!=m||s.inv_stds.size()!=m)
        throw std::invalid_argument("Dosage transpose dimensions");
    Eigen::VectorXd result=Eigen::VectorXd::Zero(m);
    for(std::size_t first=0;first<m;){
        auto count=std::min(size,m-first);auto b=source.readBlock(first,count,&samples);
        for(std::size_t j=0;j<count;++j){
            double sum=0;for(Eigen::Index i=0;i<q.size();++i)if(!b.missing(i,j))
                sum+=(b.values(i,j)-s.means[first+j])*s.inv_stds[first+j]*q[i];
            result[first+j]=sum;
        }first+=count;
    }return result;
}
}
