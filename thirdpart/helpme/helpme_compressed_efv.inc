        // The compressed transform uses products of real cosine/sine bases.
        // A triclinic reciprocal metric couples the sign partners within each
        // absolute-mode block. Transform that whole block to complex plane
        // waves, apply the diagonal Green operator, and transform back.
        // Derivation: doc/doc_develop/theory/Compressed-PME-Real-Basis.md.
        Real energy = 0;
        const bool nodeZero = startX == 0 && startY == 0 && startZ == 0;
        if (rPower > 3 && nodeZero) {
            const Real prefac = 2 * scaleFactor * M_PI * SQRTPI * pow(kappa, rPower - 3) /
                                ((rPower - 3) * gammaComputer<Real, rPower>::value * volume);
            energy += prefac * gridPtrIn[0] * gridPtrIn[0];
        }
        if (nodeZero) gridPtrOut[0] = 0;
        const Real bPrefac = M_PI * M_PI / (kappa * kappa);
        const Real volPrefac = scaleFactor * pow(M_PI, rPower - 1) /
                              (SQRTPI * gammaComputer<Real, rPower>::value * volume);
        const size_t nxz = static_cast<size_t>(myNx) * myNz;
        const size_t count = static_cast<size_t>(myNy) * nxz;
        // helPME stores direct lattice vectors as rows; boxInv therefore
        // maps integer modes to H^{-T} modes in the project column convention.
        // This private adapter uses HAVE_MPI=0: every sign partner is local.
        const Real* h = boxInv[0];
        Real Vxx = 0, Vxy = 0, Vyy = 0, Vxz = 0, Vyz = 0, Vzz = 0;
#pragma omp parallel for reduction(+ : energy, Vxx, Vxy, Vyy, Vxz, Vyz, Vzz) num_threads(nThreads)
        for (size_t index = 0; index < count; ++index) {
            const int kx = (index % nxz) / myNz;
            const int ky = index / nxz;
            const int kz = index % myNz;
            const int mx = xMVals[kx], my = yMVals[ky], mz = zMVals[kz];
            // Exactly one thread owns each complete +/- block, including axes
            // whose zero frequency has a single constant basis function.
            if (mx < 0 || my < 0 || mz < 0 || (mx == 0 && my == 0 && mz == 0)) continue;
            const int m[3] = {mx, my, mz};
            const int origin[3] = {kx, ky, kz};
            int bit[3] = {0, 0, 0};
            int dimension = 0;
            for (int axis = 0; axis < 3; ++axis) if (m[axis]) bit[axis] = 1 << dimension++;
            const int blockSize = 1 << dimension;
            const Real normalization = 1 / std::sqrt(static_cast<Real>(blockSize));
            size_t address[8];
            Real coefficient[8], convolved[8]{};
            Complex transform[8][8];
            for (int basis = 0; basis < blockSize; ++basis) {
                const int ix = origin[0] + bool(basis & bit[0]);
                const int iy = origin[1] + bool(basis & bit[1]);
                const int iz = origin[2] + bool(basis & bit[2]);
                address[basis] = static_cast<size_t>(iy) * nxz + static_cast<size_t>(ix) * myNz + iz;
                coefficient[basis] = gridPtrIn[address[basis]];
            }
            for (int signs = 0; signs < blockSize; ++signs) {
                Complex density(0, 0);
                for (int basis = 0; basis < blockSize; ++basis) {
                    Complex phase(normalization, 0);
                    for (int axis = 0; axis < 3; ++axis) if (basis & bit[axis])
                        phase *= Complex(0, (signs & bit[axis]) ? -1 : 1);
                    transform[signs][basis] = phase;
                    density += phase * coefficient[basis];
                }
                const Real sx = (signs & bit[0]) ? -mx : mx;
                const Real sy = (signs & bit[1]) ? -my : my;
                const Real sz = (signs & bit[2]) ? -mz : mz;
                const Real vx = h[0]*sx + h[1]*sy + h[2]*sz;
                const Real vy = h[3]*sx + h[4]*sy + h[5]*sz;
                const Real vz = h[6]*sx + h[7]*sy + h[8]*sz;
                const Real norm2 = vx*vx + vy*vy + vz*vz;
                const Real radial = raiseNormToIntegerPower<Real, rPower - 3>::compute(norm2);
                const auto gammas = incompleteGammaVirialComputer<Real, 3 - rPower>::compute(bPrefac*norm2);
                const Real prefactor = volPrefac * radial * xMods[kx] * yMods[ky] * zMods[kz];
                const Real influence = prefactor * std::get<0>(gammas);
                const Real density2 = std::norm(density);
                energy += influence * density2;
                const Real virialTerm = prefactor * std::get<1>(gammas) / norm2 * density2;
                Vxx += virialTerm*vx*vx; Vxy += virialTerm*vx*vy; Vyy += virialTerm*vy*vy;
                Vxz += virialTerm*vx*vz; Vyz += virialTerm*vy*vz; Vzz += virialTerm*vz*vz;
                for (int basis = 0; basis < blockSize; ++basis)
                    convolved[basis] += (std::conj(transform[signs][basis]) * (influence*density)).real();
            }
            // All old coefficients have been read before any output is written.
            for (int basis = 0; basis < blockSize; ++basis) gridPtrOut[address[basis]] = convolved[basis];
        }
        energy /= 2;
        virial[0][0] += energy - Vxx; virial[0][1] -= Vxy; virial[0][2] += energy - Vyy;
        virial[0][3] -= Vxz; virial[0][4] -= Vyz; virial[0][5] += energy - Vzz;
        return energy;
