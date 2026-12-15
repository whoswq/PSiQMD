# Classical constant-pressure sampling

The choice of cell variables changes the density that a barostat must preserve. This derivation uses Cartesian positions, canonical particle momenta and the independent cell and piston variables. It treats the deterministic flow and Langevin updates separately. A finite splitting step can introduce sampling error even if the continuous equations preserve the specified density.

This argument assumes a differentiable energy and its affine derivative as the complete configurational drive. The [mean hard-cutoff pressure term](../../doc_design/model/builtins.md#pressure-at-a-hard-cutoff) and discontinuous pair crossings fall outside that assumption.

## Variables and pressure

Work in atomic units with $N=N_{\mathrm{atom}}$ unconstrained atoms in three dimensions. All $f=3N$ degrees of freedom contribute, including translation. Atom $I$ has position $\mathbf R_I$, physical mass $M_I$ and momentum $\mathbf p_I$. The columns of $\mathbf h$ are lattice vectors, $V=\det\mathbf h>0$ and the coordinates of each atom range over a periodic cell. Let $\beta=1/(k_{\mathrm B}T)$ and let $P_{\mathrm{ext}}$ be a scalar external pressure. Define

$$ K=\sum_I\frac{\mathbf p_I^{\mathrm T}\mathbf p_I}{2M_I},\qquad \mathbf K_p=\sum_I\frac{\mathbf p_I\mathbf p_I^{\mathrm T}}{M_I},\qquad \operatorname{tr}\mathbf K_p=2K. $$

The positive gradient is $\mathbf g_I=\nabla_{\mathbf R_I}U$. The affine derivative $\mathbf D$ satisfies $\delta U=\mathbf D:\boldsymbol\epsilon$ under $\delta\mathbf h=\boldsymbol\epsilon\mathbf h$ and $\delta\mathbf R_I=\boldsymbol\epsilon\mathbf R_I$, where $\mathbf X:\mathbf Y=\sum_{ij}X_{ij}Y_{ij}$. It already includes explicit cell dependence. For example, a term $C/V$ contributes $-(C/V)\mathbf I$ to $\mathbf D$. The [GeneralFF contract](../../doc_design/model/generalff.md) uses this sign and includes reciprocal and tail contributions.

$$ \mathbf P_{\mathrm{Ek}}=(\mathbf K_p-\mathbf D)/V,\qquad \mathbf P_{\mathrm{kT}}=(Nk_{\mathrm B}T\mathbf I-\mathbf D)/V,\qquad P=\operatorname{tr}\mathbf P/3. $$

Both prescriptions have the same equilibrium mean when the particle momenta are Maxwell distributed independently of the configuration. Their instantaneous values differ. The particle and piston responses must use the same prescription throughout the step.

## Isotropic cell

Fix the shape by setting $\mathbf h=(V/V_0)^{1/3}\mathbf h_0$ with $V_0=\det\mathbf h_0$. The scalar piston momentum $p_\epsilon$ gives a dilation rate $\eta=p_\epsilon/W$, where $W$ has dimensions of mass times length squared. Let $H=K+U+P_{\mathrm{ext}}V+p_\epsilon^2/(2W)$. The target density with respect to $\mathrm d\mathbf R\,\mathrm d\mathbf p\,\mathrm dV\,\mathrm dp_\epsilon$ is proportional to $\exp(-\beta H)$. In particular the cell coordinate in this volume element is $V$.

$$ \dot V=3\eta V,\qquad \dot{\mathbf R}_I=\mathbf p_I/M_I+\eta\mathbf R_I. $$

For the kinetic prescription the remaining equations are

$$ \dot{\mathbf p}_I=-\mathbf g_I-(1+1/N)\eta\mathbf p_I,\qquad \dot p_\epsilon=3V(P_{\mathrm{Ek}}-P_{\mathrm{ext}})+2K/N. $$

Along this flow $\dot U=\sum_I\mathbf g_I^{\mathrm T}\mathbf p_I/M_I+\eta\operatorname{tr}\mathbf D$. Substitution gives $\dot H=0$. The divergence of the deterministic velocity field $X$ in the stated variables is $3N\eta-3(N+1)\eta+3\eta=0$.

For the thermal prescription the two equations instead read

$$ \dot{\mathbf p}_I=-\mathbf g_I,\qquad \dot p_\epsilon=3V(P_{\mathrm{kT}}-P_{\mathrm{ext}})+3k_{\mathrm B}T. $$

Here $\dot H=3(N+1)k_{\mathrm B}T\eta$ and $\nabla\cdot X=3(N+1)\eta$. Thus both prescriptions satisfy $\nabla\cdot X-\beta\dot H=0$, the stationary Liouville equation for this density.

## Flexible cell

For a diagonal or upper triangular $\mathbf h$ take positive diagonal entries $a,b,c$. Use the same pattern of independent components for the piston matrix $\mathbf B$, whose kinetic energy is $\mathbf B:\mathbf B/(2W)$. Write $\mathbf A=\mathbf B/W$, $s=\operatorname{tr}\mathbf A$ and $H=K+U+P_{\mathrm{ext}}V+\mathbf B:\mathbf B/(2W)$. The projection $\mathcal P$ sets all forbidden components to zero. Since $\mathcal P\mathbf A=\mathbf A$, the piston work satisfies $\mathbf A:\mathcal P\mathbf X=\mathbf A:\mathbf X$. The common coordinate equations imply $\dot V=sV$ and $\dot U=\sum_I\mathbf g_I^{\mathrm T}\mathbf p_I/M_I+\mathbf D:\mathbf A$.

$$ \dot{\mathbf h}=\mathbf A\mathbf h,\qquad \dot{\mathbf R}_I=\mathbf p_I/M_I+\mathbf A\mathbf R_I. $$

Let $\mathbf Q$ denote an optional thermal contribution to the piston force. For the kinetic prescription use

$$ \dot{\mathbf p}_I=-\mathbf g_I-(\mathbf A+s\mathbf I/f)\mathbf p_I,\qquad \dot{\mathbf B}=\mathcal P\left[\mathbf K_p-\mathbf D+(2K/f-P_{\mathrm{ext}}V)\mathbf I+\mathbf Q\right]. $$

For the thermal prescription use

$$ \dot{\mathbf p}_I=-\mathbf g_I,\qquad \dot{\mathbf B}=\mathcal P\left[-\mathbf D+\big((N+1)k_{\mathrm B}T-P_{\mathrm{ext}}V\big)\mathbf I+\mathbf Q\right]. $$

The cell divergence $L_h$ is the sum of $A_{ii}$ over allowed entries $h_{ij}$, since $\partial(\mathbf A\mathbf h)_{ij}/\partial h_{ij}=A_{ii}$. This gives $s$ for a diagonal cell and $3A_{11}+2A_{22}+A_{33}$ for an upper triangular cell. The piston force is independent of $\mathbf B$. In the kinetic prescription the particle terms in $\dot K$ from dilation are $-\mathbf K_p:\mathbf A-2Ks/f$, canceled by piston work. The two flows give

| Pressure | $\dot H$ | $\nabla\cdot X$ |
| --- | --- | --- |
| $\mathrm{Ek}$ | $\mathbf Q:\mathbf A$ | $L_h-s$ |
| $\mathrm{kT}$ | $(N+1)k_{\mathrm B}Ts+\mathbf Q:\mathbf A$ | $L_h+Ns$ |

For density $g(\mathbf h)\exp(-\beta H)$ relative to the flat differentials of the independent components, both stationary equations reduce to

$$ \frac{\mathrm d}{\mathrm dt}\log g=s-L_h+\beta\mathbf Q:\mathbf A. $$

This gives $g=1$ for a diagonal cell with $\mathbf Q=0$. For an upper triangular cell $\dot a/a=A_{11}$, $\dot b/b=A_{22}$ and $\dot c/c=A_{33}$. With $\mathbf Q=0$ the right hand side is $-2A_{11}-A_{22}$, so the projected equations give $g_{\mathrm{MTK}}=1/(a^2b)$. The option name refers to this projection of the [Martyna, Tobias and Klein pressure coupling](https://doi.org/10.1063/1.467468).

## Rotation and the QR weight

Consider instead a full right-handed cell $\mathbf H=\mathbf O\mathbf h$ with $\mathbf O$ a proper rotation. Start with the full cell measure $(\det\mathbf H)^{-2}\mathrm d^9\mathbf H$ and simultaneous rotation invariance of the particle problem. A rotation of all Cartesian positions and momenta has unit Jacobian. To factor out cell rotations write $\mathbf O^{\mathrm T}\mathrm d\mathbf H=\mathrm d\mathbf h+\boldsymbol\Omega\mathbf h$ with $\boldsymbol\Omega=\mathbf O^{\mathrm T}\mathrm d\mathbf O$ antisymmetric. The three entries below the diagonal are $a\Omega_{21}$, $a\Omega_{31}$ and $h_{12}\Omega_{31}+b\Omega_{32}$. This block has determinant $a^2b$ and the remaining six differentials of $\mathbf h$ enter with the identity matrix. Integrating over rotations therefore gives

$$ g_{\mathrm{QR}}=\frac{a^2b}{(abc)^2}=\frac{1}{bc^2},\qquad \frac{g_{\mathrm{QR}}}{g_{\mathrm{MTK}}}=\left(\frac ac\right)^2. $$

This is the column-vector form of the [triangular-cell reduction of Vandenhaute, Rogge and Van Speybroeck, Sec. 2.1.1](https://www.frontiersin.org/journals/chemistry/articles/10.3389/fchem.2021.718920/full). The derivative of the log ratio is $2(A_{11}-A_{33})$. Taking $\mathbf Q=2k_{\mathrm B}T\operatorname{diag}(1,0,-1)$ adds exactly this term to the stationary equation. It changes only the piston force. The physical pressure and potential are unchanged. This matches the reduced static density without constructing dynamics in a rotating frame.

## Splitting and finite steps

For a frozen linear substep $\dot{\mathbf x}=\mathbf L\mathbf x+\mathbf b$ over time $t$ the solution is

$$ \mathbf x(t)=\exp(t\mathbf L)\mathbf x(0)+t\varphi_1(t\mathbf L)\mathbf b,\qquad \varphi_1(\mathbf Z)=\sum_{k=0}^\infty\frac{\mathbf Z^k}{(k+1)!}. $$

The series remains defined at zero rates, repeated eigenvalues and pure shear. The cell and particle positions use the same dilation generator when evaluated at the same piston snapshot. For a fixed piston rate the isotropic and flexible momentum generators follow from the corresponding particle equations above. The thermal prescription reduces the momentum flow to an ordinary force kick.

Each Langevin update of a momentum component $p$ with mass $m$ takes $p'=u p+\sqrt{(1-u^2)m/\beta}\,\xi$ with $u=\exp(-\gamma t)$ and independent standard normal $\xi$. The stationary variance $m/\beta$ is preserved for each particle or independent piston component. Drawing all nine flexible components and projecting afterward leaves this distribution on the allowed components. The [middle splitting of Liang et al.](https://doi.org/10.1021/acs.jctc.5c00573) separates the particle bath between two free half drifts. A one-bead path has zero spring frequency, so the corresponding Cayley half propagation also reduces to a free half drift.

In the [classical splitting implementation](../../../../../src/pimd/solver/md/MdNptIntegrator.cpp) a flexible piston bath changes the live momentum while the exponential propagators retain the snapshot from the last piston force update. Several splittings also carry an affine derivative evaluated before the final cell change. The [event regression](../../../../../tests/pimd/md/npt_reference.cpp) compares a one-bead reference at these stages. The continuous stationarity argument is independent of this regression and alone gives no guarantee of finite-step accuracy, mixing or normalizability.

## Analytic distribution checks

For an ideal gas with fixed shape, $P_{\mathrm{ext}}>0$ and $U=0$, integrating all atomic positions gives $V^N$. The remaining volume density is proportional to $V^N\exp(-\beta P_{\mathrm{ext}}V)$. Gaussian momentum integrals give the other two laws.

$$ \beta P_{\mathrm{ext}}V\sim\operatorname{Gamma}(N+1,1),\qquad 2\beta K\sim\chi^2_{3N},\qquad \beta p_\epsilon^2/W\sim\chi^2_1. $$

For flexible cells use a confining test potential with $\kappa>0$ and $N>1$. Its affine derivative follows from $\delta\mathbf h=\boldsymbol\epsilon\mathbf h$.

$$ U=\tfrac12\kappa\mathbf h:\mathbf h-P_{\mathrm{ext}}V,\qquad \mathbf D=\kappa\mathbf h\mathbf h^{\mathrm T}-P_{\mathrm{ext}}V\mathbf I. $$

After integrating positions, the cell density is proportional to $V^N g(\mathbf h)\exp[-\beta\kappa\mathbf h:\mathbf h/2]$. Each positive diagonal entry $x$ with power $x^m$ contributes $\beta\kappa x^2\sim\chi^2_{m+1}$ by change of variables. Each allowed off-diagonal entry has $\sqrt{\beta\kappa}h_{ij}\sim\mathcal N(0,1)$ independently.

| Cell | Degrees of freedom for $\beta\kappa a^2$ | For $\beta\kappa b^2$ | For $\beta\kappa c^2$ |
| --- | --- | --- | --- |
| Diagonal | $N+1$ | $N+1$ | $N+1$ |
| Upper MTK | $N-1$ | $N$ | $N+1$ |
| Upper QR | $N+1$ | $N$ | $N-1$ |

With one endpoint from each of $n$ independent trajectories the reference standard error for the raw moment of order $j$ is $\sqrt{(\mu_{2j}-\mu_j^2)/n}$, where $\mu_j=\mathrm E[X^j]$. A gamma variable with shape $\alpha$ and scale $\theta$ has $\mu_j=\theta^j\prod_{k=0}^{j-1}(\alpha+k)$. A chi-square variable with $\nu$ degrees of freedom uses $(\alpha,\theta)=(\nu/2,2)$. A standard normal has $\mu_1=0$, $\mu_2=1$ and $\mu_4=3$. Compare the first two moments at five standard errors each, keeping the physical duration fixed under step refinement. These are pointwise checks on solvable models.
