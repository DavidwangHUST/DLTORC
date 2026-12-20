#pragma once

#include "UserData.h"
#include <vector>

// Fill a separate, full-state-sized buffer. Never pass y as the destination.
void prepareFrozenSources(UserData data, const double* y, double dt,
                          std::vector<double>& sources);

struct FrozenStateCheck {
    double maxDeltaT = 0.0;
    size_t badPoint = 0;  // 1-based gas point, zero for an accepted composition
    size_t badSpecies = 0;  // 0-based Cantera index
};

// Only finite composition violations at a trial endpoint can be retried.
// With no previous state this checks initial data and throws on any violation.
FrozenStateCheck checkFrozenState(UserData data, const double* y,
                                  const double* previous = nullptr);
void releaseCellReactor();
