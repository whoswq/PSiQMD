#if defined(__INTEL_LLVM_COMPILER)
        // Keep the stress sums reproducible across workers and MPI layouts.
        // Ordered partial sums alone do not prevent reassociation inside a block.
#pragma float_control(precise, on)
#endif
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
        struct Sum {
            Real energy = 0, xx = 0, xy = 0, yy = 0, xz = 0, yz = 0, zz = 0;
        };
        // Keep one member per conjugate pair by fixing the final nonzero
        // axis positive. With d nonzero axes there are N=2^(d-1) frequencies.
        // Each sine contributes i times the sign of its axis, so even and
        // odd sine counts give real and imaginary coefficients respectively.
        // After absorbing the powers of i, each half uses the same symmetric
        // Walsh matrix. Its square is N I, so the paired weight is 1/N.
        const auto walsh = [](auto& a) {
            constexpr auto n = std::tuple_size_v<std::remove_reference_t<decltype(a)>>;
            if constexpr (n >= 2) {
                const Real first = a[0];
                a[0] += a[1];
                a[1] = first - a[1];
            }
            if constexpr (n == 4) {
                const Real first = a[0], second = a[1];
                const Real even = a[2] + a[3], odd = a[2] - a[3];
                a[0] += even;
                a[1] += odd;
                a[2] = first - even;
                a[3] = second - odd;
            }
        };
        const auto block = [&](auto size, size_t index, int kx, int ky, int kz, Sum& sum) {
            constexpr int N = decltype(size)::value;
            const int mx = xMVals[kx], my = yMVals[ky], mz = zMVals[kz];
            // Basis bits run from x to z, skipping axes with zero frequency.
            // A set bit selects the sine coefficient next to its cosine.
            const size_t x = mx ? myNz : 0;
            const size_t y = my ? nxz : 0;
            const size_t z = mz ? 1 : 0;
            const size_t first = x ? x : (y ? y : z);
            const size_t last = z ? z : (y ? y : x);
            // Only the first N offsets apply. For three active axes the
            // real entries are CCC, -SCS, -CSS, -SSC and the imaginary
            // entries are CCS, SCC, CSC, -SSS, in Walsh column order.
            const size_t even[4] = {0, first + last, y + last, x + y};
            const size_t odd[4] = {last, first, y, x + y + z};
            std::array<Real, N> re, im;
            for (int j = 0; j < N; ++j) {
                re[j] = (j == 0 ? 1 : -1) * gridPtrIn[index + even[j]];
                im[j] = (j == 3 ? -1 : 1) * gridPtrIn[index + odd[j]];
            }
            walsh(re);
            walsh(im);
            for (int signs = 0; signs < N; ++signs) {
                const Real sx = (signs & 1) ? -mx : mx;
                const Real sy = (signs & (mx ? 2 : 1)) ? -my : my;
                const Real sz = mz;
                const Real vx = h[0]*sx + h[1]*sy + h[2]*sz;
                const Real vy = h[3]*sx + h[4]*sy + h[5]*sz;
                const Real vz = h[6]*sx + h[7]*sy + h[8]*sz;
                const Real norm2 = vx*vx + vy*vy + vz*vz;
                const Real radial = raiseNormToIntegerPower<Real, rPower - 3>::compute(norm2);
                const auto gammas = incompleteGammaVirialComputer<Real, 3 - rPower>::compute(bPrefac*norm2);
                const Real prefactor = volPrefac * radial * xMods[kx] * yMods[ky] * zMods[kz];
                const Real influence = prefactor * std::get<0>(gammas);
                const Real density2 = (re[signs] * re[signs] + im[signs] * im[signs]) / N;
                sum.energy += influence * density2;
                const Real virialTerm = prefactor * std::get<1>(gammas) / norm2 * density2;
                sum.xx += virialTerm*vx*vx; sum.xy += virialTerm*vx*vy; sum.yy += virialTerm*vy*vy;
                sum.xz += virialTerm*vx*vz; sum.yz += virialTerm*vy*vz; sum.zz += virialTerm*vz*vz;
                re[signs] *= influence / N;
                im[signs] *= influence / N;
            }
            walsh(re);
            walsh(im);
            for (int j = 0; j < N; ++j) {
                gridPtrOut[index + even[j]] = (j == 0 ? 1 : -1) * re[j];
                gridPtrOut[index + odd[j]] = (j == 3 ? -1 : 1) * im[j];
            }
        };
        const auto convolve = [&](size_t index, Sum& sum) {
            const int kx = (index % nxz) / myNz;
            const int ky = index / nxz;
            const int kz = index % myNz;
            const int mx = xMVals[kx], my = yMVals[ky], mz = zMVals[kz];
            // Exactly one thread owns each complete +/- block.
            if (mx < 0 || my < 0 || mz < 0) return;
            switch ((mx > 0) + (my > 0) + (mz > 0)) {
                case 1: block(std::integral_constant<int, 1>{}, index, kx, ky, kz, sum); break;
                case 2: block(std::integral_constant<int, 2>{}, index, kx, ky, kz, sum); break;
                case 3: block(std::integral_constant<int, 4>{}, index, kx, ky, kz, sum); break;
            }
        };
        // A virial can drive the next cell update. An OpenMP reduction
        // allows different summation orders on replay. Combine one subtotal
        // per contiguous range in index order, keeping convolution parallel.
        const size_t width = count / nThreads;
        const size_t extra = count % nThreads;
        Sum total;
#pragma omp parallel for ordered schedule(static, 1) num_threads(nThreads)
        for (int part = 0; part < nThreads; ++part) {
            const size_t first = part * width + std::min<size_t>(part, extra);
            const size_t last = first + width + (static_cast<size_t>(part) < extra);
            Sum local;
            for (size_t index = first; index < last; ++index) convolve(index, local);
#pragma omp ordered
            {
                total.energy += local.energy;
                total.xx += local.xx; total.xy += local.xy; total.yy += local.yy;
                total.xz += local.xz; total.yz += local.yz; total.zz += local.zz;
            }
        }
        energy = (energy + total.energy) / 2;
        virial[0][0] += energy - total.xx; virial[0][1] -= total.xy; virial[0][2] += energy - total.yy;
        virial[0][3] -= total.xz; virial[0][4] -= total.yz; virial[0][5] += energy - total.zz;
        return energy;
