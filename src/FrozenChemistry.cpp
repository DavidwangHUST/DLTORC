#include "FrozenChemistry.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace {

// One network per OpenMP worker. The transport phase can reuse gas after
// advance() because every cell starts with a complete state reset.
class CellReactor {
    Cantera::IdealGasConstPressureReactor reactor;
    Cantera::ReactorNet network;
    std::vector<double> state;

public:
    explicit CellReactor(size_t nsp) : state(nsp + 2) {
        reactor.insert(*gas);
        network.addReactor(reactor);
    }

    void advance(UserData data, const double* old, double dt, double* source) {
        gas->setTemperature(old[data->nt]);
        gas->setMassFractions_NoNorm(old + data->ny);
        gas->setPressure(old[data->np]);
        reactor.setInitialVolume(1.0);
        reactor.syncState();
        network.setInitialTime(0.0);
        network.advance(dt);

        // Cantera 2.4 IdealGasConstPressureReactor returns [mass, T, Y...].
        reactor.getState(state.data());
        source[data->nt] = (state[1] - old[data->nt]) / dt;
        if (!(state[1] > 0.0) || !std::isfinite(source[data->nt])) {
            throw std::runtime_error("invalid chemical temperature increment");
        }
        for (size_t k = 0; k < data->nsp; ++k) {
            const size_t i = data->ny + k;
            source[i] = (state[k + 2] - old[i]) / dt;
            if (!std::isfinite(source[i])) {
                throw std::runtime_error("invalid chemical species increment");
            }
        }
    }
};

// CoolPropTools.h defines thread_local as GNU __thread, which cannot
// destroy a unique_ptr. Restore the C++11 keyword for this object.
#ifdef thread_local
#undef thread_local
#endif
thread_local std::unique_ptr<CellReactor> worker;

} // namespace

void releaseCellReactor() {
    worker.reset();
}

void prepareFrozenSources(UserData data, const double* y, double dt,
                          std::vector<double>& sources) {
    data->frozenSources = nullptr;
    if (!data->rxn) return;
    if (!(dt > 0.0) || !std::isfinite(dt)) {
        throw std::invalid_argument("invalid frozen chemistry interval");
    }
    sources.resize(data->neq, 0.0);
    std::exception_ptr failure;
    size_t failedPoint = 0;

    // Zero-based offsets, excluding liquid, the separate interface and
    // the outer boundary. Each iteration writes a different gas row.
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < data->npts - 1; ++i) {
        try {
            if (!gas) throw std::runtime_error("missing thread-local Cantera gas");
            if (!worker) worker.reset(new CellReactor(data->nsp));
            const size_t base = (data->nlpts + i) * data->nvar;
            worker->advance(data, y + base, dt, sources.data() + base);
        } catch (...) {
            // Exceptions cannot propagate across an OpenMP region.
#pragma omp critical(frozenChemistryFailure)
            {
                if (!failure) {
                    failure = std::current_exception();
                    failedPoint = i + 1;
                }
            }
        }
    }
    if (failure) {
        try {
            std::rethrow_exception(failure);
        } catch (const std::exception& e) {
            std::ostringstream msg;
            msg << "Cantera failed at gas point " << failedPoint << ": " << e.what();
            throw std::runtime_error(msg.str());
        } catch (...) {
            throw std::runtime_error("unknown Cantera failure");
        }
    }
    data->frozenSources = sources.data();
}

FrozenStateCheck checkFrozenState(UserData data, const double* y, const double* previous) {
    FrozenStateCheck result;
    double minY = 1.0, maxSumError = 0.0;
    for (size_t i = 0; i < data->npts; ++i) {
        const size_t base = (data->nlpts + i) * data->nvar;
        const double* row = y + base;
        if (!std::isfinite(row[data->nt]) || row[data->nt] <= 0.0 ||
            !std::isfinite(row[data->np]) || row[data->np] <= 0.0) {
            throw std::runtime_error("invalid gas temperature or pressure");
        }
        if (previous) {
            const double change = std::abs(row[data->nt] - previous[base + data->nt]);
            result.maxDeltaT = std::max(result.maxDeltaT, change);
        }
        double sum = 0.0;
        for (size_t k = 0; k < data->nsp; ++k) {
            const double value = row[data->ny + k];
            const double atol = k + 1 == data->k_bath
                              ? data->bathGasTolerance : data->massFractionTolerance;
            const bool outside = value < -10.0 * atol || value > 1.0 + 10.0 * atol;
            if (!std::isfinite(value) || (!previous && outside)) {
                std::ostringstream msg;
                msg << "gas point " << i + 1 << ", Y(" << gas->speciesName(k)
                    << ")=" << value << (previous ? " is nonfinite" : " out of bounds in initial data");
                throw std::runtime_error(msg.str());
            }
            // Finish scanning so a nonfinite value elsewhere takes precedence.
            if (outside && !result.badPoint) {
                result.badPoint = i + 1;
                result.badSpecies = k;
            }
            minY = std::min(minY, value);
            sum += value;
        }
        maxSumError = std::max(maxSumError, std::abs(sum - 1.0));
    }
    if (!result.badPoint) {
        printf("Gas composition: minY=%.6e maxAbsSumYMinusOne=%.6e\n", minY, maxSumError);
    }
    return result;
}
