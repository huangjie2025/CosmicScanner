#pragma once

#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>

namespace cosmic { namespace detail {

// Guarded covariance backends are enabled after cross-platform reference
// validation. A zero requests the original arithmetic for reproducibility.
inline bool guardedBackendEnabled(const char* variable) {
    const char* value=std::getenv(variable);
    if (!value || !*value || std::strcmp(value,"1")==0) return true;
    if (std::strcmp(value,"0")==0) return false;
    throw std::invalid_argument(std::string(variable)+" must be 0 or 1");
}

// New algorithm prototypes stay opt-in until their complete-run gates pass.
inline bool experimentalBackendEnabled(const char* variable) {
    const char* value=std::getenv(variable);
    if(!value || !*value || std::strcmp(value,"0")==0)return false;
    if(std::strcmp(value,"1")==0)return true;
    throw std::invalid_argument(std::string(variable)+" must be 0 or 1");
}

} }
