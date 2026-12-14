#pragma once

/**
 * @file NptIO.h
 * @brief Record cell and pressure samples without advancing the trajectory.
 */

#include <memory>
#include <string>
#include <vector>

#include "core/io/hdf5_io.h"
#include "core/io/input.h"
#include "solver/barostat/Barostat.h"
#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// The writer owns the sample grid until the file closes. Frozen periodic runs
/// need only the endpoint cell and volume.
class CellSamples {
   public:
    CellSamples(h5::File& file, Step rows, const input::Json& definition);
    ~CellSamples();
    void record(Step row, const MdState& state);

   private:
    h5::VectorSeries       cell_;    ///< [samples,9] bohr, lattice vectors in columns
    h5::ScalarSeries<Real> volume_;  ///< [samples] bohr^3
    struct PressureSamples;
    std::unique_ptr<PressureSamples> pressure_;
};

/// Append the mandatory pressure-control fields to a normalized estimator selection.
void add_npt_estimators(std::vector<std::string>& names, CellMode mode);

/// Describe the evaluation stages in the file header.
input::Json npt_stages(const MdParameters::NptSplit& split);

}  // namespace psiqmd::pimd
