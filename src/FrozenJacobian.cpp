#include "FrozenJacobian.h"
#include "residue.h"

#include <algorithm>
#include <cmath>
#include <cvode/cvode.h>
#include <sunmatrix/sunmatrix_band.h>

int frozenBandJacobian(realtype t, N_Vector y, N_Vector fy, SUNMatrix jac,
                       void* userData, N_Vector trialRhs, N_Vector trialY, N_Vector weights) {
    UserData data = static_cast<UserData>(userData);
    FrozenJacobianCache& cache = *data->frozenJacobian;
    const size_t step = data->nTimeSteps;
    if (cache.valid && !cache.reusedThisStep && step > cache.builtStep &&
        step - cache.builtStep < static_cast<size_t>(data->frozenJacobianInterval)) {
        if (SUNMatCopy(cache.saved, jac) != 0) return -1;
        cache.reusedThisStep = true;
        return 0;
    }

    // Rebuild on expiry or a second Jacobian request (e.g. a Newton retry).
    // Match CVODE 3.1's banded difference quotients using its public error weights.
    cache.valid = false;
    const sunindextype n = SUNBandMatrix_Columns(jac);
    const sunindextype upper = SUNBandMatrix_UpperBandwidth(jac);
    const sunindextype lower = SUNBandMatrix_LowerBandwidth(jac);
    const sunindextype width = upper + lower + 1;
    if (!cache.saved) {
        // Only J needs to survive the restart. LAPACK's extra rows are for LU.
        cache.saved = SUNBandMatrix(n, upper, lower, upper);
        if (!cache.saved) return -1;
    }
    realtype h;
    if (CVodeGetCurrentStep(cache.cvode, &h) != CV_SUCCESS ||
        CVodeGetErrWeights(cache.cvode, weights) != CV_SUCCESS) return -1;
    const realtype norm = N_VWrmsNorm(fy, weights);
    const realtype minInc = norm == 0 ? 1 : 1000 * std::abs(h) * UNIT_ROUNDOFF * n * norm;
    const realtype relInc = std::sqrt(UNIT_ROUNDOFF);
    const realtype* state = N_VGetArrayPointer(y);
    const realtype* baseRhs = N_VGetArrayPointer(fy);
    realtype* trial = N_VGetArrayPointer(trialY);
    const realtype* perturbedRhs = N_VGetArrayPointer(trialRhs);
    realtype* inc = N_VGetArrayPointer(weights); // reuse the scratch vector for increments
    for (sunindextype j = 0; j < n; ++j) {
        inc[j] = std::max(relInc * std::abs(state[j]), minInc / inc[j]);
        trial[j] = state[j];
    }
    for (sunindextype group = 0; group < std::min(width, n); ++group) {
        for (sunindextype j = group; j < n; j += width) trial[j] += inc[j];
        ++cache.rhsThisStep;
        const int flag = funNew(t, trialY, trialRhs, data);
        if (flag != 0) return flag;
        for (sunindextype j = group; j < n; j += width) {
            trial[j] = state[j];
            const realtype inv = 1 / inc[j];
            realtype* col = SUNBandMatrix_Column(jac, j);
            for (sunindextype i = std::max<sunindextype>(0, j - upper);
                 i <= std::min(n - 1, j + lower); ++i) {
                col[i - j] = inv * (perturbedRhs[i] - baseRhs[i]);
            }
        }
    }
    if (SUNMatCopy(jac, cache.saved) != 0) return -1;
    cache.builtStep = step;
    cache.valid = true;
    return 0;
}
