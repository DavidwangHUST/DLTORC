#pragma once

#include "UserData.h"
#include <vector>

// Fill a separate, full-state-sized buffer. Never pass y as the destination.
void prepareFrozenSources(UserData data, const double* y, double dt,
                          std::vector<double>& sources);
void checkFrozenState(UserData data, const double* y);
void releaseCellReactor();
