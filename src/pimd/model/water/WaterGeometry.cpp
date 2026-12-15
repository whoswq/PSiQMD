#include "WaterGeometry.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "QTip4pF.h"
#include "SpcFw.h"

namespace psiqmd::pimd::water {
namespace {
Vector3 oh(const Real* xyz, int offset, const PeriodicCell& cell) {
    return cell.displacement({xyz[offset] - xyz[0], xyz[offset + 1] - xyz[1], xyz[offset + 2] - xyz[2]});
}

// Derivatives with respect to the two O-H vectors include both stretches and their common bend.
Real bonded(const Parameters& p, const Vector3& a, const Vector3& b, Real max_length, std::size_t molecule,
            Real* gradient, View virial) {
    const Real ra      = vector3::norm(a);
    const Real rb      = vector3::norm(b);
    const Real minimum = (p.qtip ? 1e-8 : 1e-4) / units::au_2_ang;
    const bool valid   = p.intramolecular_only
                             ? ra >= minimum && rb >= minimum
                             : ra > minimum && rb > minimum && (p.qtip || (ra <= max_length && rb <= max_length));
    if (!valid) { throw std::domain_error("invalid water O-H length in molecule " + std::to_string(molecule)); }
    const Bond first   = p.qtip ? quartic_stretch(p, ra) : harmonic_stretch(p, ra);
    const Bond second  = p.qtip ? quartic_stretch(p, rb) : harmonic_stretch(p, rb);
    Real       energy  = first.energy + second.energy;
    Real       cosine  = 0;
    Real       angular = 0;
    if (p.bend > 0 || p.intramolecular_only) {
        cosine           = std::clamp(vector3::dot(a, b) / (ra * rb), Real(-1), Real(1));
        const Real theta = std::acos(cosine);
        const Real sine  = std::sin(theta);
        if (!(sine > 1e-8) || (p.intramolecular_only && 1 - cosine * cosine <= 1e-12)) {
            throw std::domain_error("undefined water angle in molecule " + std::to_string(molecule));
        }
        const Real deviation = theta - p.theta0;
        energy += 0.5 * p.bend * deviation * deviation;
        angular = -p.bend * deviation / sine;
    }
    if (!gradient && virial.empty()) { return energy; }
    Vector3 g1{}, g2{};
    for (int k = 0; k < 3; ++k) {
        const Real u = a[k] / ra;
        const Real v = b[k] / rb;
        g1[k]        = first.derivative * u + angular * (v - cosine * u) / ra;
        g2[k]        = second.derivative * v + angular * (u - cosine * v) / rb;
        if (gradient) {
            gradient[k] -= g1[k] + g2[k];
            gradient[3 + k] += g1[k];
            gradient[6 + k] += g2[k];
        }
    }
    if (!virial.empty()) {
        add_affine(virial, g1, a);
        add_affine(virial, g2, b);
    }
    return energy;
}
}  // namespace

Real prepare_geometry(const Parameters& p, ConstView atoms, const PeriodicCell& cell, View oxygen, View sites,
                      View gradient, View virial) {
    const auto& h          = cell.matrix();
    const Real  max_length = 0.5 * std::hypot(h[0], h[3], h[6]);
    const Real  weight     = 0.5 * (1 - p.gamma);
    Real        energy     = 0;
    for (std::size_t i = 0; i < atoms.size(); i += 9) {
        const auto* xyz = atoms.data() + i;
        const auto  a   = oh(xyz, 3, cell);
        const auto  b   = oh(xyz, 6, cell);
        energy += bonded(p, a, b, max_length, i / 9, gradient.empty() ? nullptr : gradient.data() + i, virial);
        // The M site must use both hydrogens in the oxygen image. SPC/Fw keeps all real sites.
        for (int k = 0; k < 3; ++k) {
            oxygen[i / 3 + k] = xyz[k];
            sites[i + k]      = p.qtip ? xyz[k] + weight * (a[k] + b[k]) : xyz[k];
            sites[i + 3 + k]  = p.qtip ? xyz[k] + a[k] : xyz[3 + k];
            sites[i + 6 + k]  = p.qtip ? xyz[k] + b[k] : xyz[6 + k];
        }
    }
    return energy;
}

void project_gradient(const Parameters& p, ConstView site_gradient, View gradient) {
    if (!p.qtip) {
        for (std::size_t i = 0; i < gradient.size(); ++i) { gradient[i] += site_gradient[i]; }
        return;
    }
    // A common affine strain commutes with this linear map. No second virial contribution is needed.
    const Real weight = 0.5 * (1 - p.gamma);
    for (std::size_t i = 0; i < gradient.size(); i += 9) {
        for (int k = 0; k < 3; ++k) {
            const Real g = site_gradient[i + k];
            gradient[i + k] += p.gamma * g;
            gradient[i + 3 + k] += site_gradient[i + 3 + k] + weight * g;
            gradient[i + 6 + k] += site_gradient[i + 6 + k] + weight * g;
        }
    }
}
}  // namespace psiqmd::pimd::water
