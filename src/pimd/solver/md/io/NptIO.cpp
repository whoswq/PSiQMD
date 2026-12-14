#include "solver/md/io/NptIO.h"

#include <algorithm>
#include <optional>
#include <string_view>

#include "core/math/Matrix3.h"

namespace psiqmd::pimd {

input::Json npt_stages(const MdParameters::NptSplit& split) {
    return {
        {"potential_energy",         "last_force"                                },
        {"gradient",                 "last_force"                                },
        {"virial",                   "last_force"                                },
        {"kinetic_energy",           "step_end"                                  },
        {"total_energy",             "last_force_potential_plus_step_end_kinetic"},
        {"pressure",                 "last_piston_kick"                          },
        {"cell",                     "step_end"                                  },
        {"force_calls_per_step",     split.force_calls                           },
        {"cell_changes_after_force", split.final_cell_change                     },
        {"pressure_at_end_volume",   split.pressure_at_end_volume                }
    };
}

void add_npt_estimators(std::vector<std::string>& names, CellMode mode) {
    for (const auto* key : {"pressure", "volume", "cell", "piston_momentum", "virial", "force_cell", "pressure_volume",
                            "pressure_virial", "pressure_tensor"}) {
        if (mode == CellMode::Isotropic && std::string_view(key) == "pressure_tensor") { continue; }
        if (std::find(names.begin(), names.end(), key) == names.end()) { names.emplace_back(key); }
    }
}

// Dense time series for the last force and pressure stages of each sampled step.
struct CellSamples::PressureSamples {
    PressureSamples(h5::File& file, Step rows, bool flexible)
        : pressure(h5::create_scalar_series<Real>(file, "pressure", rows)),
          pressure_volume(h5::create_scalar_series<Real>(file, "pressure_volume", rows)),
          piston(h5::create_vector_series(file, "piston_momentum", rows, flexible ? 9 : 1)),
          virial(h5::create_vector_series(file, "virial", rows, 9)),
          pressure_virial(h5::create_vector_series(file, "pressure_virial", rows, 9)),
          force_cell(h5::create_vector_series(file, "force_cell", rows, 9)),
          force_stage(h5::create_scalar_series<Step>(file, "force_stage", rows)),
          pressure_stage(h5::create_scalar_series<Step>(file, "pressure_stage", rows)),
          pressure_force_stage(h5::create_scalar_series<Step>(file, "pressure_force_stage", rows)) {
        if (flexible) { tensor.emplace(h5::create_vector_series(file, "pressure_tensor", rows, 9)); }
    }

    void record(Step row, const NptState& state) {
        h5::write_scalar(pressure, row, state.int_pressure);
        h5::write_scalar(pressure_volume, row, state.pressure_volume);
        h5::write_vector(piston, row, state.piston_momentum);
        h5::write_vector(virial, row, state.virial);
        h5::write_vector(pressure_virial, row, state.pressure_virial);
        h5::write_vector(force_cell, row, state.force_cell);
        if (tensor) { h5::write_vector(*tensor, row, state.pressure_tensor); }
        h5::write_scalar(force_stage, row, state.force_stage);
        h5::write_scalar(pressure_stage, row, state.pressure_stage);
        h5::write_scalar(pressure_force_stage, row, state.pressure_force_stage);
    }

    h5::ScalarSeries<Real>          pressure;              // [samples] hartree/bohr^3
    h5::ScalarSeries<Real>          pressure_volume;       // [samples] bohr^3
    h5::VectorSeries                piston;                // [samples,1 or 9] atomic strain momentum
    h5::VectorSeries                virial;                // [samples,9] last affine derivative, hartree
    h5::VectorSeries                pressure_virial;       // [samples,9] derivative used in pressure, hartree
    h5::VectorSeries                force_cell;            // [samples,9] bohr
    std::optional<h5::VectorSeries> tensor;                // [samples,9] hartree/bohr^3 for flexible cells
    h5::ScalarSeries<Step>          force_stage;           // [samples] last evaluation ordinal
    h5::ScalarSeries<Step>          pressure_stage;        // [samples] last pressure kick ordinal
    h5::ScalarSeries<Step>          pressure_force_stage;  // [samples] virial ordinal used in pressure
};

CellSamples::CellSamples(h5::File& file, Step rows, const input::Json& definition)
    : cell_(h5::create_vector_series(file, "cell", rows, 9)),
      volume_(h5::create_scalar_series<Real>(file, "volume", rows)) {
    if (definition.contains("barostat")) {
        pressure_ = std::make_unique<PressureSamples>(file, rows, definition.at("barostat").at("type") == "flexible");
    }
}

CellSamples::~CellSamples() = default;

void CellSamples::record(Step row, const MdState& state) {
    h5::write_vector(cell_, row, state.cell.cell);
    h5::write_scalar(volume_, row, state.npt ? state.npt->volume : determinant(matrix3(state.cell.cell)));
    if (pressure_) { pressure_->record(row, state.npt.value()); }
}

}  // namespace psiqmd::pimd
