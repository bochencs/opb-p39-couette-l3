# A quartic stability certificate for two-dimensional plane Couette flow

## Claim and normalization

At period 1659/1000 and Reynolds number 326 (+73.6 Reynolds units, +29.16% over the published Re = 252.4 reference; unmodified checker score 64.9051/100, L3), the certificate `submission/certificate.json` (SHA-256 `1d9aad1c7d6706becd425da892ba9874ba7572dd57b4831ccc35006c133f0283`) establishes global asymptotic stability in the numerical certification framework specified in the task. The result concerns this single parameter pair. The SOS test includes rigorous residual absorption conditional on the physical tensors. The spectral evaluation of those tensors is numerical, not an interval enclosure.

Take the full gap and the full wall-speed difference as units. The laminar velocity is $(y,0)$ on the strip $-1/2\le y\le 1/2$. The perturbation is divergence-free, periodic in $x$ and zero on both walls. Inner products integrate over one period and the full gap. Write

```math
u=\sum_{i=1}^m a_i u_i+v,\qquad
\langle v,u_i\rangle=0,\qquad q=\lVert v\rVert_2,\qquad
E=\frac{\lVert a\rVert_2^2+q^2}{2}.
```

The modes are orthonormal Ritz vectors of the energy form

```math
\Gamma(u)=-\mathrm{Re}^{-1}\lVert\nabla u\rVert_2^2-\int u_x u_y\thinspace dx\thinspace dy.
```

Here the subscripts on $u$ denote components. At positive harmonic $n$ the first stream function is $c(y)\cos(2\pi nx/L)+s(y)\sin(2\pi nx/L)$, with even $c$, odd $s$ and $c(0)>0$. The second is its translate by $L/(4n)$. Velocity is $(\psi_y,-\psi_x)$. Mean modes have horizontal velocity proportional to $\cos(k\pi y)$ for odd $k$ and $\sin(k\pi y)$ for even $k$, with $k=j+1$. The ordered list in the certificate fixes all coordinates.

## Projected estimate

Put $Q=q^2$, $V=E^2+P(a,q)$ and use a subscript $Q$ for differentiation with respect to $Q$. Every exponent of $q$ in $P$ is even. For projected dynamics $\dot a=f(a)+\Theta$, write

```math
f_i=\sum_j L_{ij}a_j+\sum_{j,k}N_{ijk}a_j a_k,\qquad
M_i=P_{a_i}-2a_iP_Q,\qquad
F=2E\sum_i\lambda_i a_i^2+\sum_i P_{a_i} f_i.
```

Integration by parts gives $N_{ijk}=-N_{kji}$, so the resolved quadratic advection contributes nothing to $\dot E$. The symmetric part of the projected linear operator is diagonal in the energy basis. In $\dot Q$ the exchange term is $-2a\cdot\Theta$, which cancels the energy part of $V_a\cdot\Theta$ and leaves $M\cdot\Theta$. With $V_Q\ge0$, the omitted spectrum bound $\kappa$ and the Ritz residual allowance $\eta$ give

```math
\dot V\le F+2\kappa V_Q Q+\eta V_Q E+\sum_i M_i\Theta_i.
```

For $b=(1,a)$, let $g_i=b^\dagger G_i b$ use the cleaned projected-field Gram matrix. The projection removes resolved components and a finite-dimensional gradient component. Leaving part of the gradient in the residual can only increase its squared norm. The discarded small matrix entries are bounded above in quadratic-form order by $\delta_i I$ using absolute row sums. Cauchy–Schwarz for the terms linear in $v$ and the strain spectral radius for the quadratic term yield

```math
|\Theta_i|\le q\sqrt{g_i+\delta_i\lVert b\rVert_2^2}+ C_i Q,\qquad
C_i\ \ge\ \sup_{x,y}\sqrt{\psi_{i,xy}^2+(\psi_{i,yy}-\psi_{i,xx})^2/4}.
```

The two quadratic SOS conditions $s_i\pm M_i\ge0$ imply $s_i\ge |M_i|$. Young's inequality with the submitted positive weights gives

```math
M_i\Theta_i\le R_i+C_i Qs_i,\qquad
R_i=\frac{M_i^2}{2\mu_i}+\frac{\mu_i Q}{2}(g_i+\delta_i\lVert b\rVert_2^2).
```

The checker additionally charges the nonnegative cleaning allowance

```math
D=\frac12\sum_i\sqrt{\delta_i}\left(M_i^2+Q\lVert b\rVert_2^2\right)
```

with upward safety factors. Thus with $\epsilon=10^{-6}$ the required remaining polynomials are

```math
C_1=V-\epsilon E,\qquad C_3=V_Q,\qquad
C_2=-F-2\kappa V_Q Q-\eta V_Q E-D-\sum_i(R_i+C_i Qs_i)-\epsilon E.
```

All amplitudes use Young bounds, so no auxiliary two-variable matrix certificate is required.

## Construction and verification

The search rescales amplitudes and $q$ by 0.1, dividing $V$ by the fourth power of this scale. It retains quadratic and cubic corrections compatible with zero net signed harmonic and even centrosymmetry. This support restriction does not impose equality of all translated coefficients. The Gram blocks use the characters of half-period translation, simultaneous inversion of $x,y$, and sign reversal of $q$. Multiplying characters assigns each linear or quadratic monomial to one of eight classes. The componentwise uncertainty estimates need not preserve arbitrary rotations of a sine/cosine pair.

Let $A$ index the independently corrected amplitudes and $J$ the remaining resolved amplitudes. A smaller search space results from imposing

```math
P=T(a_A)+\left(b_0+\sum_{i\in A} b_i a_i\right)\left(Q+\sum_{j\in J}a_j^2\right).
```

Here $T$ has degrees two and three, and only inversion-even means may have nonzero $b_i$. For $j\in J$, differentiation gives $P_{a_j}=2a_jP_Q$ as a polynomial identity, so $M_j=0$ and $s_j=0$ suffice. These modes still change the omitted eigenvalue bound, the projected Gram matrices and the resolved nonlinear dynamics. The exporter copies the coefficients of $Q$ to every passive square exactly; the checker uses the resulting binary64 values as exact rationals.

In a class with monomial vector $z$, write the relevant mismatches as columns of $B$ so that $B^\dagger z$ collects them. The convex search uses

```math
\begin{pmatrix}H-tI&B\\B^\dagger&2\thinspace\mathrm{diag}(\mu)\end{pmatrix}\succeq0.
```

The Schur complement subtracts exactly the Young squares from the Gram matrix $H$. This allows joint optimization of weights and polynomial coefficients. After rounding the weights, the exporter recomputes the complement and distributes each remaining coefficient discrepancy among the corresponding ordered Gram entries in scaled coordinates. It alternates eigenvalue flooring and projection back onto the coefficient identities to recover a positive margin. A separate feasibility problem gives the positivity blocks for $C_1$. The search objective is not used as proof.

The checker recomputes the physical data with clamped Legendre bases of sizes 56 and 48 for the eigenvalue cross-check, and applies margins to the omitted eigenvalue bound and strain maxima. For each SOS identity it assigns the absolute coefficient residual plus numerical allowances to a representing matrix entry, splitting off-diagonal corrections equally. If $R$ contains the resulting row sums, every admissible symmetric correction $A$ obeys $A\succeq-\mathrm{diag}(R)$ by $2|xy|\le x^2+y^2$. Shifted Cholesky verifies the residual-subtracted blocks, including the floating-point factorization allowance. Hence a positive semidefinite corrected representation exists.

## Decay

The verified inequalities imply $V\ge\epsilon E$ and $\dot V\le-\epsilon E$. In particular the energy is integrable in time. On the trajectory, $E\le V(0)/\epsilon$; since every term of $V$ has degree at least two, there is a finite constant $K$ on this ball such that $V\le K E$. Thus $\dot V\le-(\epsilon/K)V$ and $E\to0$. Continuity of $V$ at zero and its lower bound give Lyapunov stability. The decay constant may depend on the initial energy bound.

## References

- William M'F. Orr (1907), *The Stability or Instability of the Steady Motions of a Perfect Liquid and of a Viscous Liquid. Part II: A Viscous Liquid*, Proceedings of the Royal Irish Academy, Section A **27**, 69–138. JSTOR stable identifier `20490591`.
- Federico Fuentes, David Goluskin and Sergei Chernyshenko (2022), *Global Stability of Fluid Flows Despite Transient Growth of Energy*, Physical Review Letters **128**, 204502. DOI: `10.1103/PhysRevLett.128.204502`. See also arXiv:1911.09079 and the supplemental material.
