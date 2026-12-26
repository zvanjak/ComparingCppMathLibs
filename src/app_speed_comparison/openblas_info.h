// Describes the OpenBLAS build that the calling program is linked to
#ifndef OPENBLAS_INFO_H
#define OPENBLAS_INFO_H

#include <string>

extern "C" char* openblas_get_config(void);
extern "C" int openblas_get_num_threads(void);

inline std::string openblas_backend() {
    return std::string(openblas_get_config()) + ", " + std::to_string(openblas_get_num_threads()) + " thread(s)";
}

#endif // OPENBLAS_INFO_H
