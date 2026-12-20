#pragma once

#include <cvode/cvode_direct.h>
#include <cstddef>

struct FrozenJacobianCache {
    void* cvode = nullptr;
    SUNMatrix saved = nullptr;
    std::size_t builtStep = 0;
    bool valid = false;
    bool reusedThisStep = false;
    long int rhsThisStep = 0;

    FrozenJacobianCache() = default;
    FrozenJacobianCache(const FrozenJacobianCache&) = delete;
    FrozenJacobianCache& operator=(const FrozenJacobianCache&) = delete;
    ~FrozenJacobianCache() {
        if (saved) SUNMatDestroy(saved);
    }
};

int frozenBandJacobian(realtype t, N_Vector y, N_Vector fy, SUNMatrix jac,
                       void* userData, N_Vector trialRhs, N_Vector trialY, N_Vector weights);
