#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

// Keep the original startup and output grid independent of rejected attempts
// and of the smaller chemistry intervals used during recovery.
class FrozenStepSchedule {
    const double full, finalTime;
    double startup, fixedStart, end, limit;
    long fixedSteps = 0;
    int successes = 0;

    static double fuzz(double t) {
        return 16.0 * std::numeric_limits<double>::epsilon() * std::abs(t);
    }

public:
    long completed = 0;
    int retries = 0;

    FrozenStepSchedule(double t, double stop, double dt, double initialFraction)
        : full(dt), finalTime(stop), startup(dt * initialFraction),
          fixedStart(t), end(t), limit(dt) {}

    double beginStep(double t) {
        retries = 0;
        if (t == end) {
            if (startup < full) {
                end = t + startup;
                startup = std::min(2.0 * startup, full);
                fixedStart = end;
            } else {
                end = std::fma(static_cast<double>(++fixedSteps), full, fixedStart);
            }
            if (end >= finalTime - fuzz(finalTime)) end = finalTime;
        }
        if (limit == full || end - t <= limit + fuzz(end)) return end;
        return t + limit;
    }

    // Return the new endpoint, or the unchanged start if no smaller retry fits.
    double retry(double t, double failedDt) {
        const double minimum = 0.001 * full;
        if (retries >= 3 || failedDt <= minimum + fuzz(end)) return t;
        limit = std::max(0.1 * failedDt, minimum);
        successes = 0;
        ++retries;
        return t + limit;
    }

    bool accept(double t) {
        // A short remainder at the output boundary must not reset the growth cap.
        if (limit < full && ++successes == 2) {
            limit = std::min(2.0 * limit, full);
            successes = 0;
        }
        if (t != end) return false;
        ++completed;
        return true;
    }
};
