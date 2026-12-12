# Scientific notation and units

Use these conventions in new theory and validation notes. Define each symbol on first use, including its role, indices, dimensions and units. Map implementation names to the mathematical quantities on the owning design page. A variable name alone does not establish a sign, unit or physical interpretation.

## Common quantities

| Symbol | Meaning and convention |
| --- | --- |
| $N_{\mathrm{atom}}$, $d$, $N_{\mathrm{dof}}$ | Number of nuclei, spatial dimension and Cartesian degree count. For unconstrained Cartesian coordinates, $N_{\mathrm{dof}}=dN_{\mathrm{atom}}$. Identify constraints separately. |
| $\mathbf{R}$, $\mathbf{p}$, $\mathbf{M}$ | Nuclear position vector, canonical momentum vector and physical mass matrix. Use $M_I$ for the mass of nucleus $I$. |
| $U$, $\mathbf{g}=\nabla_{\mathbf{R}} U$, $\mathbf{F}=-\mathbf{g}$ | Potential energy, positive gradient and corresponding conservative force. Qualify physical, bias and spring contributions when they coexist. |
| $P$, $P_{\mathrm{ext}}$, $V$ | Pressure, external pressure and cell volume. Declare the cell matrix and lattice-vector orientation where used. |
| $T$, $\beta=(k_{\mathrm{B}}T)^{-1}$ | Temperature and inverse thermal energy. Retain $\hbar$ unless the unit convention fixes its value. |
| $N_{\mathrm{traj}}$, $N_{\mathrm{save}}$, $N_{\mathrm{blk}}$ | Counts of trajectories, saved frames and statistical blocks. Specify the population over which a count is taken. |

## Electronic and path variables

| Symbol | Meaning and convention |
| --- | --- |
| $F$, $i,j$ | Number of electronic states and state indices. State the basis and ordering. |
| $\hat{\mathbf{H}}$, $\hat{\mathbf{R}}$, $\hat{\mathbf{P}}$ | Multistate Hamiltonian and nuclear position and momentum operators. Use $\hat{\mathbf{p}}$ for the electronic momentum operator. |
| $\mathbf{A}^{\mathrm{T}}$, $\mathbf{A}^{\dagger}$, $c^*$ | Transpose, adjoint and scalar complex conjugate. Specify which side a basis change acts on. |
| $N_{\mathrm{bead}}$, $\mathbf{R}^{[s]}$ | Bead count and position of bead $s$ on a closed path. For an open path use $N_{\mathrm{bead}}$ links and $N_{\mathrm{bead}}+1$ nodes. Specify the endpoint weights. |
| $\tau=\beta/N_{\mathrm{bead}}$ | Inverse-energy interval of a uniform path discretization. The corresponding imaginary-time interval is $\hbar\tau$. |
| $\mathbf{Q}_a$, $\boldsymbol{\Pi}_a$, $\boldsymbol{\xi}^{[s]}$ | Mode coordinates, conjugate momenta and staging coordinates. Define the transformation and normalization. Distinguish sampling masses $\widetilde{\mathbf{M}}$ from physical masses. |
| $\xi$, $B_k$, $b_k=\beta B_k$ | Scalar collective variable, bias energy in window $k$ and its dimensionless form. State the sign of any logarithmic weight. |

## Writing equations

Use italic scalars and physical constants, upright bold Latin vectors and matrices, upright descriptive labels and italic indices. Use hats for operators, $\mathrm{d}$ for differentials, $\mathrm{e}$ for the exponential base and $\mathrm{i}$ for the imaginary unit. Reserve a centered dot for inner products. Use juxtaposition for matrix products. Use square brackets for bead superscripts and parentheses for state or estimator labels.

Declare atomic or reduced units explicitly and give conversions at input and output boundaries. Keep each display equation on one physical line between `$$` delimiters, outside code fences. Define local exceptions when introducing them and use distinct symbols if two meanings occur together.
