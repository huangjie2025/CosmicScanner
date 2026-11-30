#pragma once
#include <cstdio>
#include <cstdlib>
#include <cerrno>
#include <cstdint>
#include <filesystem>
#include <string>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <io.h>
#include <fcntl.h>
#include <atomic>
#else
#include <unistd.h>
#include <fcntl.h>
#include <vector>
#endif
namespace cosmic { namespace detail {
// Anonymous/delete-on-close binary storage in the user's temporary directory.
// Unlike the MS CRT tmpfile(), this never requires write access to a drive root.
// Exclusive creation avoids overwriting an existing path; no temporary names
// are passed to a shell, and open handles are not inherited by child processes.
inline FILE* open_temporary_binary_file() {
    std::error_code error;
    const auto folder=std::filesystem::temp_directory_path(error);
    if(error){errno=EACCES;return nullptr;}
#ifdef _WIN32
    static std::atomic<unsigned long long> sequence{0};
    for(int attempt=0;attempt<64;++attempt) {
        const std::wstring name=L"CosmicScanner-"+std::to_wstring(GetCurrentProcessId())+L"-"+
            std::to_wstring(GetTickCount64())+L"-"+std::to_wstring(sequence.fetch_add(1))+L".tmp";
        const auto path=folder/name;
        HANDLE handle=CreateFileW(path.c_str(),GENERIC_READ|GENERIC_WRITE|DELETE,
            FILE_SHARE_READ|FILE_SHARE_WRITE|FILE_SHARE_DELETE,nullptr,CREATE_NEW,
            FILE_ATTRIBUTE_TEMPORARY|FILE_FLAG_DELETE_ON_CLOSE,nullptr);
        if(handle==INVALID_HANDLE_VALUE) {
            const DWORD code=GetLastError();
            if(code==ERROR_FILE_EXISTS || code==ERROR_ALREADY_EXISTS)continue;
            errno=EACCES;return nullptr;
        }
        const int descriptor=_open_osfhandle(reinterpret_cast<intptr_t>(handle),_O_BINARY|_O_RDWR|_O_NOINHERIT);
        if(descriptor<0){CloseHandle(handle);return nullptr;}
        FILE* file=_fdopen(descriptor,"w+b");
        if(!file)_close(descriptor);
        return file;
    }
    errno=EEXIST;return nullptr;
#else
    const auto path=(folder/"CosmicScanner-XXXXXX").string();
    std::vector<char> name(path.begin(),path.end());name.push_back('\0');
    const int descriptor=::mkstemp(name.data());
    if(descriptor<0)return nullptr;
    if(::unlink(name.data())!=0){const int saved=errno;::close(descriptor);errno=saved;return nullptr;}
    const int flags=::fcntl(descriptor,F_GETFD);
    if(flags<0 || ::fcntl(descriptor,F_SETFD,flags|FD_CLOEXEC)<0) {
        const int saved=errno;::close(descriptor);errno=saved;return nullptr;
    }
    FILE* file=::fdopen(descriptor,"w+b");
    if(!file)::close(descriptor);
    return file;
#endif
}
} }
