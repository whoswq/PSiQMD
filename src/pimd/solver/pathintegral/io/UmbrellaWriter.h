#pragma once

/**
 * @file UmbrellaWriter.h
 * @brief Scalar or bead-resolved umbrella series on the trajectory sample grid.
 */
#include <optional>
#include <string>
#include <vector>

#include "core/io/hdf5_io.h"
#include "solver/bias/HarmonicSingleInsertionUmbrella.h"

namespace psiqmd::pimd::pathintegral {

void append_umbrella_fields(std::vector<std::string>& fields, bool cyclic);

/// Handles owned by one trajectory. The caller commits the row with the other observables.
class UmbrellaWriter {
   public:
    UmbrellaWriter(h5::File& file, std::size_t rows, std::size_t beads, bool cyclic);
    void record(std::size_t row, const bias::UmbrellaFrame& frame, Real potential);

   private:
    using Scalar = h5::ScalarSeries<Real>;
    Scalar                          bias_;
    Scalar                          total_;
    std::optional<Scalar>           coordinate_;  ///< Fixed insertion, [samples]
    std::optional<Scalar>           projection_;
    std::optional<h5::VectorSeries> coordinates_;  ///< Marginal placement, [samples,beads]
    std::optional<h5::VectorSeries> projections_;
    std::vector<Scalar>             diagnostics_;  ///< Cyclic posterior summaries, one scalar each
};
}  // namespace psiqmd::pimd::pathintegral
