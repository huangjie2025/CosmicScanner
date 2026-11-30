#pragma once
#include "portable_temp_file.h"
#include <Eigen/Dense>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
namespace cosmic { namespace detail {
class TemporaryBinaryStore {
    std::unique_ptr<FILE,decltype(&std::fclose)> file_{open_temporary_binary_file(),&std::fclose};
    bool dirty_=false;
public:
    TemporaryBinaryStore(){if(!file_)throw std::runtime_error("Cannot create temporary result store");}
    void write(const void* data,size_t bytes){
        if(bytes && std::fwrite(data,1,bytes,file_.get())!=bytes)
            throw std::runtime_error("Temporary result store write failed (check disk space)");
        if(bytes)dirty_=true;
    }
    void read(void* data,size_t bytes){
        if(bytes && std::fread(data,1,bytes,file_.get())!=bytes)throw std::runtime_error("Temporary result store read failed");
    }
    uint64_t tell(){
#ifdef _WIN32
        auto p=_ftelli64(file_.get());
#else
        auto p=ftello(file_.get());
#endif
        if(p<0)throw std::runtime_error("Temporary result store offset failed");
        return static_cast<uint64_t>(p);
    }
    void seek(uint64_t pos){
#ifdef _WIN32
        if(pos>uint64_t(std::numeric_limits<__int64>::max()) || _fseeki64(file_.get(),static_cast<__int64>(pos),SEEK_SET))
#else
        if(pos>uint64_t(std::numeric_limits<off_t>::max()) || fseeko(file_.get(),static_cast<off_t>(pos),SEEK_SET))
#endif
            throw std::runtime_error("Temporary result store seek failed");
    }
    void flush(){if(dirty_){if(std::fflush(file_.get()))throw std::runtime_error("Temporary result store flush failed");dirty_=false;}}
    template<class T>void put(const T& x){write(&x,sizeof(x));}
    template<class T>void get(T& x){read(&x,sizeof(x));}
    void put_string(const std::string& s){uint64_t n=s.size();put(n);write(s.data(),s.size());}
    void get_string(std::string& s){uint64_t n;get(n);if(n>s.max_size())throw std::length_error("Result string length");s.resize(n);read(s.data(),s.size());}
    void put_matrix(const Eigen::MatrixXd& m){int64_t rows=m.rows(),cols=m.cols();put(rows);put(cols);write(m.data(),size_t(m.size())*sizeof(double));}
    void get_matrix(Eigen::MatrixXd& m){int64_t rows,cols;get(rows);get(cols);if(rows<0 || cols<0 || (cols && uint64_t(rows)>uint64_t(std::numeric_limits<Eigen::Index>::max())/uint64_t(cols)))throw std::length_error("Result matrix dimensions");m.resize(rows,cols);read(m.data(),size_t(m.size())*sizeof(double));}
};
template<class Scalar> class BasicLocoMatrixCache {
    using Matrix=Eigen::Matrix<Scalar,Eigen::Dynamic,Eigen::Dynamic>;
    struct Entry{Matrix memory;uint64_t offset=0;int64_t rows=0,cols=0;bool disk=false;};
    std::map<std::string,Entry> entries_;std::unique_ptr<TemporaryBinaryStore> disk_;
    long double limit_,used_=0;
    std::mutex read_mutex_;
    uint64_t disk_end_=0;
public:
    explicit BasicLocoMatrixCache(double mib):limit_(mib==0 ? std::numeric_limits<long double>::infinity() : static_cast<long double>(mib)*1048576.L){
        if(!std::isfinite(mib) || mib<0)throw std::invalid_argument("Invalid LOCO cache budget");
    }
    bool empty() const{return entries_.empty();}
    void add(const std::string& chrom,const Matrix& m){
        if(entries_.count(chrom))throw std::logic_error("Duplicate LOCO cache chromosome");
        Entry e;e.rows=m.rows();e.cols=m.cols();
        const long double bytes=static_cast<long double>(m.size())*sizeof(Scalar);
        if(used_+bytes<=limit_){e.memory=m;used_+=bytes;}
        else{if(!disk_)disk_=std::make_unique<TemporaryBinaryStore>();e.disk=true;e.offset=disk_end_;disk_->seek(disk_end_);disk_->write(m.data(),size_t(m.size())*sizeof(Scalar));disk_end_+=uint64_t(m.size())*sizeof(Scalar);}
        entries_.emplace(chrom,std::move(e));
    }
    Matrix load(const std::string& chrom) {
        const auto& e=entries_.at(chrom);
        if(!e.disk)return e.memory;
        Matrix m(e.rows,e.cols);
        std::lock_guard<std::mutex> lock(read_mutex_);
        disk_->flush();disk_->seek(e.offset);disk_->read(m.data(),size_t(m.size())*sizeof(Scalar));
        return m;
    }
    template<class Consumer>void for_each(Consumer consume){
        if(disk_)disk_->flush();
        for(const auto& pair:entries_){
            const auto& e=pair.second;
            if(!e.disk)consume(pair.first,e.memory);
            else{Matrix m(e.rows,e.cols);disk_->seek(e.offset);disk_->read(m.data(),size_t(m.size())*sizeof(Scalar));consume(pair.first,m);}
        }
    }
};
using LocoMatrixCache=BasicLocoMatrixCache<double>;
using LocoFloatMatrixCache=BasicLocoMatrixCache<float>;
} }
