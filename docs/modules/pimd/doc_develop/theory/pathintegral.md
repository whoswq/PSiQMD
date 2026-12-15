# Closed paths and estimators

## Measure

Consider distinguishable, unconstrained nuclei at inverse thermal energy $\beta$, with diagonal physical mass matrix $\mathbf M$ and potential $U$. Use atomic units with $\hbar=1$. Write $B=N_{\mathrm{bead}}$, $D=N_{\mathrm{dof}}$, $\tau=\beta/B$ and $\mathbf R_s=\mathbf R^{[s]}$ for the $D$ Cartesian components at bead $s=0,\ldots,B-1$. Subscripts are cyclic. The interval into bead $s$ is $\tau l_s$, where $l_s>0$ and $\sum_s l_s=B$. A periodic path is represented in one continuous image, without winding or exchange.

Each free-particle propagator contributes a Gaussian in $\Delta\mathbf R_s=\mathbf R_s-\mathbf R_{s-1}$ with precision $\mathbf M/(\tau l_s)$. Multiplying these Gaussians and the potential factors yields the following configurational weight up to temperature-independent factors. Define $\mathbf g_s=\nabla U(\mathbf R_s)$, $A_s=\mathbf g_s^{\mathrm T}\mathbf M^{-1}\mathbf g_s$ and dimensionless action weights $w_s,c_s$.

$$
Z_B\propto\beta^{-BD/2}\int\mathrm d\mathbf R\,\exp[-\beta(U_{\mathrm{spr}}+U_{\mathrm{act}})] .
$$

$$
U_{\mathrm{spr}}=\frac{B}{2\beta^2}\sum_s\frac{\Delta\mathbf R_s^{\mathrm T}\mathbf M\Delta\mathbf R_s}{l_s},\qquad U_{\mathrm{act}}=\frac1B\sum_s(w_sU_s+\tau^2 c_s A_s).
$$

Both terms are energies. With $\mathbf H_s$ the physical Hessian, the unaveraged sampling gradient is $\mathbf a_s=w_s\mathbf g_s+2\tau^2 c_s\mathbf H_s\mathbf M^{-1}\mathbf g_s$. The second term follows by differentiating $A_s$. The implementation evaluates its Hessian product by a symmetric difference of gradients along the normalized direction $\mathbf M^{-1}\mathbf g_s$, restoring the norm afterwards.

Uniform links have $l_s=1$. Trotter uses $(w,c)=(1,0)$ and TI uses $(1,1/24)$. For Chin with parameter $a$, even rows use $(4a,0)$ and odd rows use $(2-4a,(12a^2-6a+1)/3)$. For G4T3V define $t,v,c$ as the three input fractions, $z=1-2t$ and $y=1-v$. The repeated triples are

$$
\kappa=\frac{(2-3z)y^2+(3z^2-1)y+v^2}{24},\qquad l=(3t,3t,3z),\qquad w=(3v,3y/2,3y/2),\qquad c_s\ \mathrm{in\ order}=(27\kappa c,27\kappa(1-c)/2,27\kappa(1-c)/2).
$$

The time and potential weights sum to three per triple. Equal fractions $t=v=c=1/3$ give the uniform TI action. These coefficients follow the three-node convention used by opendf 93521ba5. Arbitrary user-supplied fractions do not establish a convergence order.

## Propagation variables

Let $\mathbf R=\mathbf F\mathbf Q$ with the bead map acting identically on every Cartesian component. Invariance of $\mathbf p^{\mathrm T}\mathrm d\mathbf R$ fixes the conjugate momentum $\boldsymbol\Pi=\mathbf F^{\mathrm T}\mathbf p$. The action gradient is $\mathbf F^{\mathrm T}\mathbf a/B$. Add the spring gradient separately. Gaussian auxiliary momenta with kinetic energy $\sum_a\boldsymbol\Pi_a^{\mathrm T}\widetilde{\mathbf M}_a^{-1}\boldsymbol\Pi_a/2$ leave the configurational marginal unchanged.

- Primitive coordinates have $\mathbf F=\mathbf I$ and $\widetilde{\mathbf M}_a=\mathbf M$. Each edge contributes its gradient to both endpoints with opposite signs. Two beads have two links.
- For staging, $\boldsymbol\xi^{[0]}=\mathbf R_0$. Write $L_s=\sum_{j=1}^s l_j$ and $b_s=L_s/(L_s+l_{s+1})$. Completing the two Gaussian squares conditional on $\mathbf R_0$ and $\mathbf R_{s+1}$ gives $\boldsymbol\xi^{[s]}=\mathbf R_s-\mathbf R_0-b_s(\mathbf R_{s+1}-\mathbf R_0)$ for $s>0$. The anchor uses $\mathbf M$. The internal sampling masses are $(1/L_s+1/l_{s+1})\mathbf M$ with squared frequency $B/\beta^2$.
- For normal modes, let $\mathbf O$ contain orthonormal eigenvectors of the cyclic Laplacian with edge weights $1/l_s$ as rows and eigenvalues $\lambda_a$. Its first row is the normalized constant. Set $\mathbf F=f\mathbf O^{\mathrm T}$ with $f=\sqrt B$ for scaled modes or $1$ for legacy modes. Sampling masses are $\mathbf M$ and $\omega_a^2=Bf^2\lambda_a/\beta^2$. Uniform links give $\lambda_a=4\sin^2(\pi a/B)$.

Row zero uses the requested Langevin friction. Other rows use $\omega_a$ in diagonal coordinates and $\sqrt B/\beta$ in primitive coordinates. A bath of duration $h$ maps each momentum to $\mathrm e^{-\gamma h}\Pi+\sqrt{(1-\mathrm e^{-2\gamma h})\widetilde M/\beta}\,\eta$ with independent standard Gaussian $\eta$. For free propagation with time step $\Delta t$, a Cayley half step in a diagonal component is

$$
\binom{Q'}{\Pi'}=\frac{1}{\sqrt{4+\omega^2\Delta t^2}}\begin{pmatrix}2&\Delta t/\widetilde M\\-\widetilde M\omega^2\Delta t&2\end{pmatrix}\binom{Q}{\Pi}.
$$

Its square gives the implicit midpoint step. At zero frequency it gives a half drift. Primitive paths use a temporary orthogonal rotation for this operation.

## Pressure

Use a common cell $\mathbf h$ with lattice vectors in columns and $V=\det\mathbf h$. Follow the [classical cell equations and measures](classical-npt.md) with the momentum flux and trace correction over the coupled rows. For the thermal pressure drive, each coupled Cartesian triple contributes $k_{\mathrm B}T\mathbf I$. Let $\mathbf D_{\mathrm{act}}$ be the derivative of the action energy under simultaneous left strain of the cell and every bead. For high-order isotropic runs only its trace is needed. A symmetric change of $\log V$ at fixed fractional positions contributes one third of the additional trace to each diagonal.

For all rows coupled, add $\sum_{a,I}(\nabla_{\mathbf Q_{aI}}U_{\mathrm{spr}})\mathbf Q_{aI}^{\mathrm T}$ to $\mathbf D_{\mathrm{act}}$, summing over modes and nuclei. For reduced coupling, only anchor $\mathbf r_I$ moves affinely. It equals bead zero for staging or the centroid for normal modes. Internal coordinates are fixed, so the spring derivative vanishes. The chain rule replaces each bead displacement by the anchor displacement, giving

$$
\mathbf D_{\mathrm{red}}=\mathbf D_{\mathrm{act}}-\frac1B\sum_{s,I}\mathbf a_{sI}(\mathbf R_{sI}-\mathbf r_I)^{\mathrm T}.
$$

The pressure tensor is coupled momentum flux minus this total derivative, divided by volume, plus any [hard-cutoff correction](../../doc_design/model/builtins.md#pressure-at-a-hard-cutoff). For one bead both path corrections vanish. Continuous equations do not imply unbiased sampling at finite step size.

## Measurements

Let $\mathbf u_s=\mathbf R_s-B^{-1}\sum_j\mathbf R_j$. Differentiating the Gaussian prefactor and spring action gives $K_{\mathrm{prim}}=BD/(2\beta)-U_{\mathrm{spr}}$. Alternatively scale the internal coordinates with $\sqrt\beta$ at fixed centroid. The Jacobian cancels all but $D$ powers of the Gaussian normalization, giving $K_{\mathrm{cv}}=D/(2\beta)+\sum_s\mathbf u_s^{\mathrm T}\mathbf a_s/(2B)$. The potential component is $\sum_s w_s U_s/B$. For a high-order action the explicit derivative of $\beta\tau^2$ contributes a separate energy $3\tau^2\sum_s c_s A_s/B$. The raw auxiliary kinetic energy is a sampling diagnostic.

For dimensionless $\alpha$, evaluate $A_s(\alpha)$ and $\mathbf g_s(\alpha)$ at $\mathbf R_s+\alpha\mathbf u_s$. Write primes for derivatives at zero. With preset displacements $\epsilon_i$ in bohr, the symmetric difference parameters are $\alpha_i=\epsilon_i/(10^{-3}\,\mathrm{bohr}+\|\mathbf u_s\|)$. Use the first displacement for $\mathbf g'_s$ and $A'_s$, the second for $A''_s$.

| Output | Contraction |
| --- | --- |
| PPI force, derivative, second derivative | $\tau^3\sum_s(A_s,A'_s,A''_s)/24$ |
| PPI Hessian | $\sum_s\mathbf u_s^{\mathrm T}\mathbf g'_s/B$ |
| High-order gradient virial and second derivative | $\sum_s c_s\mathbf g_s^{\mathrm T}\mathbf M^{-1}\mathbf g'_s$ and $\sum_s c_s A''_s$ |
| High-order Hessian | $\sum_s w_s\mathbf u_s^{\mathrm T}\mathbf g'_s/B$ |

The PPI force terms are dimensionless in atomic units. The high-order gradient virial and second derivative retain the units of squared gradient divided by mass. Both Hessian contractions are energies. These derivative identities assume a smooth potential and one cell. See the [pressure stages](../../doc_design/solvers/pathintegral.md#pressure-stages) for the mixed-cell exception and [independent checks](../../doc_design/solvers/pathintegral.md#verification) for reference values.
