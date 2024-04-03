---
autoEqnLabels: true
---

\def\bu{\bar{\mathbf{u}}}

# Derivation of elastic action
We describe the positions of atoms in the solid with
$$
    \r_{n,\alpha} = \R_n + \T_\alpha + \u_{n,\alpha}
$$
where the Greek letter indices go over the atoms in the unit cell.
$\R$ refers to Bravais lattice vectors
$$
    \R_n \equiv \R_{n_a,n_b,n_c} = n_a \mathbf{a} + n_b \mathbf{b} + n_c \mathbf{c}
$$
while $\T$ refer to the equilibrium positions of the atoms within the unit cell
and $\u$ is the deviation from the equilibrium position.
Starting from the Hamiltonian
$$
    H = \sum_{n,\alpha} \frac{\p_{n,\alpha}^2}{2 m_\alpha} + U(\{\r\})
$$
Expanding $U$ in $\u$ to second order
$$
\begin{aligned}
    U(\{\r\}) &= U|_{\u = 0}
        + \sum_{n,\alpha} \left(\frac{\partial U}{\partial \r_{n,\alpha}}\right)_{\u = 0} \cdot \u_{n,\alpha} \\
        &\quad+ \frac12 \sum_{m,n,\alpha,\beta}
            \left(\frac{\partial^2 U}{\partial r_{m,\alpha,i} \partial r_{n,\beta,j}}\right)_{\u = 0}
                u_{m,\alpha,i} u_{n,\beta,j}
        + \mathcal{O}(u^3)
\end{aligned}
$$
where the first order must vanish, because at $\u = 0$ the potential must have a minimum,
since that is the definition of equilibrium positions.
The second order gives us the *Dynamical Matrix*
$$
    D_{mn,\alpha\beta,ij} = \frac{1}{\sqrt{m_\alpha m_\beta}} \left(\frac{\partial^2 U}{\partial r_{m,\alpha,i} \partial r_{n,\beta,j}}\right)_{\u=0}
$$
We can use translational invariance w.r.t. lattice vectors
$$
    D_{mn,\alpha\beta,ij} = D_{\alpha\beta,ij}(\R_m-\R_n)
$$
to define the Fourier transform of the dynamical matrix
$$
    D_{\alpha\beta,ij}(\q) = \sum_n D_{\alpha\beta,ij}(\R_n) e^{-i\q \R_n}
$$
So $D$ is a $(d\cdot\mu)\times(d\cdot\mu)$ matrix (with $\mu$ atoms per unit cell) for every $q$ vector in the first Brillouin zone.
It has at most $d\cdot\mu$ distinct eigenmodes or *branches*.
Defining $\bu_{\gamma}(\q)$ as the eigenvectors and
$\omega_{\gamma}^2(\q)$ as the corresponding eigenvalues of $D$
we can write
$$
    H = \sum_{\q,\gamma} \left(\pi_{\gamma}(\q)\pi_{\gamma}(-\q) + \omega_{\gamma}^2(\q) \bar{u}_\gamma(\q)\bar{u}_\gamma(-\q)\right)
$$
using an appropriate definition of $\pi$ in terms of $\p$.
Here $\gamma$ is a branch index, going over $d$ acoustic and $(d-1)\cdot\mu$ optical branches.
$$
    \bar{u}_{\alpha,i} = S_{\alpha\beta,ij} u_{\beta,j}
$$
$$
    S_{\alpha\beta,ij} D_{\beta\gamma,jk} S^{-1}_{\gamma\delta,kl} = \omega_{\alpha,i} \delta_{\alpha\delta} \delta_{il}
$$
<!--
   -Fourier transform
   -$$
   -    \u_{n,\alpha}(t) = \sum_\q \int \frac{d\omega}{2\pi} \frac{1}{\sqrt{m_\alpha}} \v_{\alpha}(\q,\omega) e^{-i\omega t} e^{i\q\R_n}
   -$$
   -then we get the eigenvaluesequation
   -$$
   -    \omega^2 \v_\alpha = D_{\alpha\beta} \v_\beta
   -$$
   -->

<!--TODO: some factor $\rho$ is missing-->

## Acoustic and optical modes
Assuming displacement only in one direction, say $x$,
and all atoms in the unit cell are displaced in phase
so $u$ no longer depends on $\alpha$ (acoustic mode),
we get
$$
    \omega^2(\q) u_x = \sum_\beta D_{x\beta}(\q) u_x
$$
expanding both sides in $\q$ gives in $0^\mathrm{th}$ order
$$
    \omega^2(0) = \sum_\beta D_{x\beta}(0)
        \overset{\text{F.T.}}{=} \sum_{n,\beta} D_{x\beta}(\R_n) = 0
$$
where in the last step it was used that a constant displacement
independent of $n$ and $\beta$ can not cause a force in between the atoms.
This shows that *the acoustic mode can not have a gap*,
i.e. the collective mode where all atoms oscillate in phase has zero energy.
This is a fundamental consequence of the fact
that the energy is invariant under global translations by lattice vectors,
the symmetry for which the phonon is the *Goldstone mode*.
The $1^\mathrm{st}$ order also vanishes for symmetry reasons.
<!--since it also contains an $\omega(0)$.-->
In $2^\mathrm{nd}$ order we have
$$
    \big(\nabla_\q\omega(0) \cdot \q\big)^2 = - \frac12 \sum_{n,\beta} D_{x\beta}(\R_n) (\R_n \cdot \q)^2 = 0
$$
where we usually write $(\nabla_\q\omega(0) \cdot \q)^2 = c_s^2(\hat{\q}) q^2$.
This shows that *the acoustic branches go linear with $q$ at small $q$*.

As a result we write the following dispersion relations that are valid in the long wavelength limit.
$$
    \omega_\gamma(\q) = \begin{cases}
        c_\gamma(\hat{\q}) q & \text{for acoustic branches} \\
        \sqrt{\omega_{0,\gamma}^2 + s_\gamma^2(\hat{\q}) q^2}\ & \text{for optical branches} \\
    \end{cases}
$$

## Continuum limit

$$
    \u_n \to \u(\r)
$$
Strain
$$
    \strain_{ij} = E_{ij} + \frac12 (\partial_i u_j + \partial_j u_i)
$$
TODO: $\partial_i u_k \partial_j u_k$ term? see landau lifshitz.
Stress/Hook's law (including only externally applied stress/strain, no interactions)
$$
    \sigma_{ij} = \frac{\partial F}{\partial \strain_{ij}} = C_{ijkl} \strain_{kl}
    % TODO: E/L instead of F?
$$
This corresponds to an energy
$$
    F = \frac12 \strain_{ij} C_{ijkl} \strain_{kl}
$$

* : notation
* $C_{ijkl} = C_{jikl} = C_{klij}$
* Voigt notation/Mandel notation
    * Introduce coupling $F_\mathrm{int} = \strain_{ij} \lambda_{ijkl} \eta_{kl}$
      where $\eta$ describes some electronic degree of freedom 
      ($\eta_{ij} = M_i M_j$ relevant in ferromagnets, $\eta_{ij} = P_i P_j$ relevant in ferroelectrics)
* Mandel notation is better because it preserves matrix products like $C^{-1} : \lambda$

* Symmetry considerations (point groups space groups)
    * For C
        * 2D?
    * For $\lambda$ (special consideration of PG 23)

* Displacement as gauge transformation
  $$
    \r \to \r' + \u
  $$
  $$
    \partial_i u_j = \frac1d \tr\{\strain\} \delta_{ij}
        + \frac12 (\partial_i u_j + \partial_j u_i - \frac2d\tr\{\strain\}\delta_{ij})
        + \frac12 (\partial_i u_j - \partial_j u_i)
        % TODO: check factors
  $$
  corresponding to dilatation, shear and rotation respectively

# Micromagnetism

## The continuum limit of magnetism
* Exchange in Heisenberg model $H_\mathrm{ex} = - J \sum_{\langle ij\rangle} \S_i\cdot\S_j$
  (positive $J$ for ferromagnet)
* DMI from second order spin orbit coupling $H_\mathrm{DMI} = \sum_{\langle ij\rangle} \mathbf{D}_{ij}\cdot(\S_i\times\S_j)$
* Go to continuum model, example in 1D
    - Interpolate spins to continuous functions $S_{i,\alpha}S_{j,\beta} \to S_\alpha(R_i) S_\beta(R_j)$
    - Only nearest neighbours $S_\alpha(R_i) S_\beta(R_{i+1}) = S_\alpha(R_i) S_\beta(R_i + a)$
    - Expand in $a$:
      $$
      \begin{aligned}
        S_\alpha(R_i) S_\beta(R_i + a) = S_\alpha(R_i) &S_\beta(R_i)
            + a S_\alpha(R_i) \partial_x S_\beta(R_i) \\
            &+ \frac{a^2}{2}  S_\alpha(R_i) \partial_x^2 S_\beta(R_i)
            + \O(a^3)
      \end{aligned}
      $$
      $$
        \int_{-\infty}^\infty dx \, S_\alpha(x) \partial_x S_\alpha(x) =
            [S_\alpha(x)^2]_{-\infty}^\infty - \int_{-\infty}^\infty dx \, (\partial_xS_\alpha(x)) S_\alpha(x)
      $$
      So if the boundary term disappears, then the integral vanishes.
* For exchange this means
  $$
  \begin{aligned}
    H_\mathrm{ex} &= - J \sum_{i} \S_i\cdot\S_{i+1} \\
        &= - \int \frac{dx}{a} \left( J S(x)^2 + \frac{a^2 J}{2} \S(x)\partial_x^2 \S(x) + \O(a^3)\right) \\
        &\sim \int dx \frac{a J}{2} (\partial_x \S(x))^2
        \equiv \int dx \mathcal{H}_\mathrm{ex}
    \end{aligned}
  $$
  where we dropped the constant $S^2$ term.
* Same for DMI
  $$
  \begin{aligned}
    H^\mathrm{1D}_\mathrm{DMI} &= \sum_{i} \epsilon_{\alpha\beta\gamma} D_\alpha S_{i\beta} S_{i+1\gamma} \\
        &= \int \frac{dx}{a} \left( 0 + a \epsilon_{\alpha\beta\gamma} D_\alpha S_\beta(x) \partial_x S_\gamma(x) + \O(a^2)\right)
    \end{aligned}
  $$
  assuming $\mathbf{D} = (0, 0, D)$
  $$
    \mathcal{H}^\mathrm{1D}_\mathrm{DMI} = D [S_1(x) \partial_x S_2(x) - S_1(x) \partial_x S_2(x)]
  $$
* DMI makes more sense in 3D, but we have chose a crystal structure, nearest neighbours at $\nnvec$
  $$
  \begin{aligned}
    H^\mathrm{3D}_\mathrm{DMI} &= \frac12 \sum_{i} \sum_{\nnvec}
            \epsilon_{\alpha\beta\gamma} D_\alpha(\nnvec) S_\beta(\R_i) S_\gamma(\R_i + \nnvec) \\
        &\approx \frac12 \int d^3r \sum_{\nnvec}
            \epsilon_{\alpha\beta\gamma} D_\alpha(\nnvec) S_\beta(\r) (\boldsymbol\delta\cdot\nabla) S_\gamma(\r)
    \end{aligned}
  $$
  where the factor $1/2$ compensates the double counting of bonds
  from taking all nearest neighbours at every point.
  The DMI vector is different for each bond type.
  For a simple cubic lattice we have six nearest neighbours
  $\nnvec \in \{a\x, a\y, a\z, -a\x, -a\y, -a\z\}$.
  If we assume $D_\alpha(-\nnvec) = -D_\alpha(\nnvec)$
  and labeling $D_{\alpha\beta} \equiv D_\alpha(a\e_\beta)$ we can write
  $$
  \begin{aligned}
    \mathcal{H}^\mathrm{3D}_\mathrm{DMI} &= \frac1{a^2}
            \epsilon_{\alpha\beta\gamma} D_{\alpha\delta} S_\beta(\r) \partial_\delta S_\gamma(\r) \\
  \end{aligned}
  $$
  Assuming $D_{\alpha\beta} = D\delta_{\alpha\beta}$ (DMI vector parallel to bond) gives a Bloch-type coupling
  $$
    \mathcal{H}_\mathrm{Bloch}
        = \frac{D}{a^2} \epsilon_{\alpha\beta\gamma} S_\beta(\r) \partial_\alpha S_\gamma(\r)
  $$
  If on the other hand have $D_{i\alpha} = D\epsilon_{ij\alpha} d_j$
  with some anisotropy axis $d$, gives a Neél-type coupling
  $$
  \begin{aligned}
    \mathcal{H}_\text{Neél}
        &= \frac{D}{a^2} \epsilon_{\alpha\beta\gamma} \epsilon_{ij\alpha}
            S_\beta d_j \partial_i S_\gamma \\
        &= \frac{D}{a^2} (\delta_{i\beta}\delta_{j\gamma} - \delta_{j\beta}\delta_{i\gamma})
            S_\beta d_j \partial_i S_\gamma \\
        &= \frac{D}{a^2} (S_\beta d_\gamma \partial_\beta S_\gamma
            - S_\beta d_\beta \partial_\gamma S_\gamma) \\
        %&= \frac{D}{a^2} \big((\S \cdot \nabla) (\mathbf{d} \cdot \S)
            %- (\S \cdot \mathbf{d}) (\nabla \cdot \S)\big)
  \end{aligned}
  $$

TODO: $M_s$ factors, $S_i \to M(\R_i)$

TODO: clarify sum convention (only used in some cases)

## Derivation of magnetoelastic coupling

### Coupling from exchange term
In general the Heisenberg coupling depends on the bond,
or at least the distance and relative orientation of the spins
$$
    H_\text{ex} = \sum_{\langle ij \rangle} J_{ij} \S_i\cdot\S_j
        = \sum_{\langle ij \rangle} J(\r_i-\r_j) \S(\r_i)\cdot\S(\r_j)
$$
using $\r_i = \R_i + \u_i$ and rewriting $\R_j = \R_i + \nnvec$,
where $\nnvec$ goes over all nearest neighbours of the $i$th site,
we can transform the sum to an integral over $\r = \R_i$
$$
\begin{aligned}
    &\sum_{\langle ij \rangle} J(\r_i-\r_j) \S(\r_i)\cdot\S(\r_j) \\
        &= \frac12 \sum_{\R}\sum_{\nnvec} J\big(\nnvec + \u(\R)-\u(\R+\nnvec)\big) \S\big(\R+\u(\R)\big)\cdot\S\big(\R + \nnvec + \u(\R+\nnvec)\big)
        %&= \frac12 \int d^3r \sum_{\nnvec} J\big(\nnvec + \u(\r)-\u(\r+\nnvec)\big) \S\big(\r+\u(\r)\big)\cdot\S\big(\r + \nnvec + \u(\r+\nnvec)\big)
\end{aligned}
$$
<!--TODO: technically the integral is only valid after the limit of small $\nnvec$.-->
<!--
   -$$
   -\begin{aligned}
   -    J(\r_i-\r_j) &\S(\r_i)\cdot\S(\r_j)
   -        = J(\R_i-\R_j) \S(\R_i)\cdot\S(\R_j) \\
   -        &+ \{[(\u_i-\u_j) \cdot\nabla] J(\R_i-\R_j)\} \S(\R_i)\cdot\S(\R_j) \\
   -        &+ J(\R_i-\R_j)\left(
   -            [(\u_i\cdot\nabla) \S(\R_i)]\cdot\S(\R_j)
   -            + \S(\R_i) [(\u_j\cdot\nabla) \S(\R_j)]
   -        \right) \\
   -        &+ \O(u^2)
   -\end{aligned}
   -$$
   -->
TODO: maybe make picture of cube with displacement vectors.
TODO: comment on possible non-analyticity of $J$ around $0$, only $S$s are expanded in $\nnvec$

We now have two small parameters: The displacement $\u$ and the lattice constants $\nnvec$.
In analogy to the rigid lattice we can look at the different orders in $\nnvec$ to get the leading contributions to the continuum theory.
We can then expand in $\u$ to get the result of the rigid theory in $0$th order (in $\u$)
and the leading me coupling in first order.
In $0$th (in $\nnvec$) order we have
$$
    J \, S(\r+\u(\r))^2
        = J \, S(\r)^2
        + J \, (\u(\r) \cdot \nabla) S(\r)^2
        + \O(u^2)
$$
Integrating by parts and ignoring the boundary term we can rewrite
$$
    (\u(\r) \cdot \nabla) S(\r)^2 \to - (\nabla\cdot\u(\r)) S(\r)^2 = - \tr\strain(\r) S(\r)^2
$$
This is the generic strain-density coupling also discussed in the critical phenomena part.

In 1st order in $\nnvec$ we get in the rigid term
$$
        J \, \S \cdot (\nnvec \cdot \nabla) \S
$$
which vanishes under the integral as can be seen by using integration by parts.
In the linear $\u$ term we get
$$
        J \, \S \cdot (\nnvec \cdot \nabla) \S
$$

In the $2$nd order (in $\nnvec$) we get in the rigid limit ($0$th order in $\u$)
TODO: this assumes already that $J(\nnvec) = J$ for all $\nnvec$
$$
    \frac{J}{2} \delta_\alpha\delta_\beta \S(\r)\cdot \partial_\alpha\partial_\beta \S(\r)
$$
This is just the previously discussed rigid exchange energy.
To go further we have to assume some lattice symmetry/nearest neighbours.
For cubic crystal lattices (checked for sc, bcc or fcc) lattice for example we have
<!--
   -$$
   -    \sum_{\nnvec} \delta_\alpha\delta_\beta \partial_\alpha\partial_\beta = 2a^2\Delta
   -$$
   -because
   -->
$$
    \sum_{\nnvec} \delta_\alpha\delta_\beta = 2a^2\delta_{\alpha\beta}
$$
Then in first order in $\u$ we get two terms that go with the derivative of $J$
$$
    \frac12 \left(
        -\delta_\rho \partial_\rho u_\lambda \partial_\lambda J \delta_\sigma \partial_\sigma S^2
        -\delta_\rho \delta_\sigma \partial_\rho \partial_\sigma u_\lambda \partial_\lambda J S^2
    \right)
$$
which cancel up to a boundary term.
The remaining terms are
$$
\begin{aligned}
    &\frac{J}{2} \delta_\rho \delta_\sigma \big(
        u_\lambda \partial_\lambda \S \cdot \partial_\rho \partial_\sigma \S
        + 2 \partial_\rho u_\lambda \S \cdot \partial_\sigma \partial_\lambda \S
        + \partial_\sigma \partial_\rho u_\lambda \S \cdot \partial_\lambda \S
        + u_\lambda \S \cdot \partial_\sigma \partial_\rho \partial_\lambda \S
    \big) \\
    &\quad\to ~ J \big(
        - \partial_\lambda u_\lambda \S \cdot \Delta \S
        + \partial_\rho u_\lambda (\S \cdot \partial_\rho \partial_\lambda \S
        - \partial_\rho \S \cdot \partial_\lambda \S)
    \big)
\end{aligned}
$$


In the end we get
$$
\begin{aligned}
    H_\text{ex} = \int d^3r \Big(&
        J(1 - \tr\strain) S^2
        + \iota_{ij} \strain_{ij} S^2 \\
        &+ \frac{Ja^2}{2} \big[
            (1 - \tr\strain) \S\cdot\Delta\S
            + \strain_{ij} (\S\cdot\partial_i\partial_j\S - \partial_i\S\cdot\partial_j\S)\big]
    \Big)
\end{aligned}
$$
with $\iota_{ij} = \sum_{\nnvec} (\delta_i \partial_j J + \delta_j \partial_i J)/2$.
Later, when we impose $m^2 = 1$ we can safely ignore the first line in this equation.

### Coupling from DMI term
$$
    H_\text{DMI}
        = \sum_{\langle ij \rangle} \mathbf{D}_{ij} \cdot (\S_i \times \S_j) \\
        = \sum_{\langle ij \rangle} \mathbf{D}(\r_i - \r_j) \cdot \big(\S(\r_i) \times \S(\r_j)\big) %\\
        %= \int d^3r \mathcal{H}_\text{DMI}
$$
$\r_i = \R_i + \u_i$, $\R_j = \R_i + \nnvec$ and $\u_j = \u(\R_i + \nnvec)$,
$$
\begin{aligned}
    H_\text{DMI} = \frac12 \sum_{\R} \sum_{\nnvec}
            \epsilon_{\alpha\beta\gamma} &D_\alpha\big(\nnvec + \u(\R)-\u(\R+\nnvec)\big) \\
                &S_\beta\big(\R+\u(\R)\big) S_\gamma\big(\R + \nnvec + \u(\R + \nnvec)\big))
\end{aligned}
$$
Expansion in $\nnvec$ and $\u$

* $0$th order in $\nnvec$: $\propto \S(\r+\u)\times\S(\r+\u) = 0$
* $1$st order in $\nnvec$
    - $\u = 0$ term:
      $$
        \epsilon_{\alpha\beta\gamma} D_\alpha(\nnvec) S_\beta(\r) (\nnvec\cdot\nabla) S_\gamma(\r)
      $$
      for $\mathbf{D}(\nnvec) \parallel \nnvec$, let's say $D_\alpha(\nnvec) = D\delta_\alpha/a$ (already done last section)
      $$
        \sum_{\nnvec} \frac{D}{a} \epsilon_{\alpha\beta\gamma} \delta_\alpha
                S_\beta(\r) \delta_\lambda \partial_\lambda S_\gamma(\r)
            = Da \epsilon_{\alpha\beta\gamma}
                S_\beta(\r) \partial_\alpha S_\gamma(\r)
      $$
    - linear $\u$ term: $\propto \tr\strain \S\cdot(\nabla\times\S)$ for $\mathbf{D}(\nnvec) \parallel \nnvec$?
      one term with $D$ derivative
      $$
        \epsilon_{\alpha\beta\gamma} u_\lambda\partial_\lambda D_\alpha(\nnvec) S_\alpha S_\gamma = 0
      $$
      vanishes because its $\S\times\S$. The remaining terms are
      $$
        \u\cdot\nabla S_\beta \nnvec\cdot\nabla S_\gamma
        + S_\beta (\nnvec\cdot\nabla)\u\cdot\nabla S_\gamma
        + S_\beta \nnvec\cdot\nabla(\u\cdot\nabla S_\gamma)
      $$
      we can use Integration by parts in the hamilonian density (and ignore the surface term) to do the following
      $$
        u_\lambda\partial_\lambda S_\beta \delta_\rho\partial_\rho S_\gamma
        \to  - S_\beta \partial_\lambda (u_\lambda\delta_\rho\partial_\rho S_\gamma)
      $$
      we obtain
      $$
        \sum_{\nnvec} D_\alpha(\nnvec) \delta_\rho \epsilon_{\alpha\beta\gamma} (
            - \partial_\lambda u_\lambda S_\beta \partial_\rho S_\gamma
            + \partial_\rho u_\lambda S_\beta \partial_\lambda  S_\gamma
        )
      $$
      Assuming again $D_\alpha(\nnvec) = D\delta_\alpha/a$ we get
      $$
        \sum_{\nnvec} D_\alpha(\nnvec) \delta_\beta = Da \delta_{\alpha\beta}
      $$
* $2$nd order in $\nnvec$
    - $\u = 0$ term: $\delta_\lambda\delta_\rho [\partial_\lambda\partial_\rho (D_\alpha(\nnvec) S_\beta(\r) S_\gamma(\r + \nnvec))]_{\nnvec\to0}$

Result to first order in lattice constant
$$
    H_\text{DMI} = \int d^3r Da \Big(
        (1 - \tr\strain) \S\cdot (\nabla\times\S) + \strain_{ij} w_{ij}
    \Big)
$$
where we defined
$$
    w_{ij} = \epsilon_{ikl} S_k \partial_j S_l
$$


other TODOs:

* Continuum limit with volume $V$, is $H$ energy per unit cell or whole crystal? How are final couplings $J$ and $D$ related to microscopic ones?
* Phenomenological derivation of interaction based on point group
    - Orders in spin orbit coupling as "small" parameter expansion
    - Easy way to get $\strain \lambda mm$ term

TODO: form of $\lambda$, $\mu$ and $\nu$ tensors

## Magnetorotation
* coupling to rotation of displacement field/torque $w_{ij} = 1/2(\partial_i u_j - \partial_j u_i)$

## Magnetoelastic energy and integrating out strain
Overall we end up with
$$
\begin{aligned}
    \mathcal{H} &= A(\partial_i\m)^2 + D\m\cdot(\nabla\times\m) - K (\e_a\cdot\m)^2 - \h\cdot\m \\
        &\qquad+ \m^T(\strain:\lambda)\m + \strain:\mu:w + (\nabla m_i)^T(\strain:\nu)(\nabla m_i)
\end{aligned}
$$
with
$$
    w_{ij} = \epsilon_{ikl} m_k \partial_j m_l
$$
additionally there is of course
$$
    \mathcal{H}_\mathrm{lat} = \frac12 \strain:C:\strain
$$
We can then calculate the elastic ground state by minimizing the energy
$$
    \frac{\delta\mathcal{H}}{\delta\strain} = 0
$$
For that lets define the stress put on the lattice by the magnetic forces
$$
    \sigma = \frac{\delta\mathcal{H}_\mathrm{me}}{\delta\strain} = \lambda:\left(\m\m^T\right) + \mu:w + \nu:\left[(\nabla m_i)(\nabla m_i)^T\right]
$$
which allows us to write the elastic parts of the energy
$$
    H_\mathrm{lat} + H_\mathrm{me} = \int d^3r \left(\frac12 \strain:C:\strain + \strain:\sigma\right)
$$
Solving the Euler-Lagange equations
$$
    C:E + \left\langle \sigma \right\rangle = 0
$$
$$
    \nabla^T\left(C:\varepsilon + \sigma\right) = 0
$$
the first of the equations is solved by inverting the stiffness tensor
$$
    E = - C^{-1} : \langle \sigma \rangle
$$ {#eq:macro-strain-solution}
The equations gouverning the local degrees of freedom is differential equation and requires a little more work.
Fourier transform
$$
    \u(\r) = \int \frac{dq}{(2\pi)^3} e^{i\q\cdot\r} \u(\q)
    \qquad\u(\q) = \int dr e^{-i\q\cdot\r} \u(\r)
$$
Resulting in the energy
$$
\begin{aligned}
    H_\text{lat} + H_\text{int}
        = \frac12 &E : C : E + E : \langle \sigma \rangle \\
        &+ \int_q \left(\frac12 \u^T(\q) D(\q) \u(-\q) + iq_iu_j(\q) \sigma_{ij}(-\q)\right)
\end{aligned}
$$
where $D_{ij}(q) = C_{ijkl} q_j q_k$ and the Fourier transform of the stress is
$$
    \sigma_{ij}(\q) = \int_{q'} \Gamma_{ijkl}(-\q, \q') m_k(\q') m_l(\q-\q') \\
$$
with
$$
    \Gamma_{ijkl}(\q, \q')
        = \lambda_{ijkl} + \mu_{ijmn} \epsilon_{klm} i(q_n+q'_n) + \nu_{ijmn} q'_m (q_n+q'_n) \delta_{kl}
$$
the solution is now found by linear algebra
$$
    \u(\q) = i D^{-1}(\q) \sigma(\q) \q
$$
Inserting it back into the hamilonian we find
$$
    H_\text{lat} + H_\text{int} =
        - \frac12 \langle\sigma\rangle : C^{-1} : \langle\sigma\rangle
        - \frac12 \int_q  \q^T \sigma(\q) D^{-1}(\q) \sigma(-\q) \q
$$
TODO: boundary conditions

<!--
   -# Non-collinar spin textures in chiral magnets
   -* Magnetic phase diagram
   -    - can be seen in experiment
   -    - can also be seen in monte carlo simulations
   -* finite q from DMI Exchange competition
   -
   -## Multi q states
   -
   -## Surface twists
   -
   -* FP state surface twist
   -* Helical surface twist
   -* skyrmion surface twist
   -->

# Magnetoelastic states
* assumption: magnetoelastic coupling is perturbation, does not have qualitative effect on phase diagram

## Chiral magnetostriction in polarized state
The above theory suggests that in a chiral magnet
even in the absence of microscopic variations of the magnetization
there can be nontrivial effect of magnetoelastic coupling
on the static configuration of the system.

For strong enough external magnetic fields (above a critical field $H_{c2}$)
the magnetic state will be a constant polarized field.
In this scenario the only non-vanishing term of the above model is the elastic anisotropy
and it then only contains the spatially constant part of the strain
$$
    \mathcal{H}_\mathrm{int} = E_{ij} \lambda_{ijkl} m_k m_l \;.
$$
which is minimized by the expression in [@eq:macro-strain-solution].
Assuming for example a constant magnetization $\m = (0, 0, 1)$
as a result of a magnetic field applied in $[001]$ direction,
we obtain in the following strain
$$
\begin{aligned}
    E_{11} &= \frac{C_{12} \lambda_{11} + (C_{11} + 2C_{12}) \lambda_{12}}{C_{11}^2 + C_{11} C_{12} - 2 C_{12}^2} \\
    E_{22} &= \frac{C_{12} \lambda_{11} - (C_{11} + 2C_{12}) \lambda_{12}}{C_{11}^2 + C_{11} C_{12} - 2 C_{12}^2} \\
    E_{33} &= - \frac{(C_{11} + C_{12}) \lambda_{11}}{C_{11}^2 + C_{11} C_{12} - 2 C_{12}^2}
\end{aligned}
$$
while the three shear strain components vanish.
Notice that the strains in $x$ and $y$ direction differ by the sign of the $\lambda_{12}$ term.
The effect of magnetostriction is not only a tetragonal distortion,
as would be excepted for centrosymmetric magnets,
but an orthorhombic distortion.
In any reasonable material this would be forbidden by symmetry,
but in an anisotropic chiral magnet,
because of simultaneously broken inversion and rotational symmetry this is allowed.
Interestingly, because the interaction is quadratic in magnetization,
inverting the direction of the magnetic field does not change the strain at all.

![Schematic picture of the chiral magnetostriction effect (exaggerated).
  Left is the unpolarized and unstrained crystal,
  in the middle the polarization is along one of the crystal axes
  and the strain breaks chiral symmetry,
  on the right the polarization is along the $[111]$ axis,
  the strain is not chiral since not crystal axis is favored.](figures/chiral_magnetostiction.svg)


If the magnetic field is instead applied along the $[111]$ direction,
this chiral effect on magnetostriction vanishes,
resulting in a rhombohedral distortion.
This is reasonable since none of the crystal axes has a distinguished role.

In contrast, for polarization in the $[110]$ direction or directions of lower symmetry,
a discrepancy in the in plane strain is excepted trivially,
even in the absence chiral magnetoelastic anisotropy,
since e.g. a field in the $[110]$ direction leads to a monoclinic distortion.
But only in the special case of a chiral magnet, will the effect persist even in the $[001]$ direction.

## Helix orientation in magnetoelastic potential
<!--
   -* Motivation: In helical state eAniso induces a helical displacement
   -    * twice the period bc quadratic coupling
   -* Idea: Helix reorientation is determined by effective potential with non-analytic coupling
   -* Method: Integrating out displacement field
   -* Results
   -->

In the case of a magnetic helix the elastic anisotropy term $m_i m_j$ depends on space coordinates,
which means that the induced displacement field is nontrivial.
For elastic DMI and elastic exchange it turns out that $w_{ij}$
and $\partial_i\m \cdot\partial_j\m$ are all constant in space for a helical magnetization.
As a result they only contribute on the level of macroscopic strain.
<!--
   -Assuming that the resulting distortion of the unit cell is small enough
   -that the anisotropy introduced as a renormalization of the exchange and DMI term can be neglected
   - TODO: check this assumption
    - correct thing to do might be to calculate E, renormalize D, A, and …
    - Conjecture: this is equivalent to including mixed terms \lambda\nu \lambda\mu
   -->
The elastic anisotropy however induces a helical displacement with wavevector $2\q$
where $\q$ is the wavevector of the magnetic helix.
$$
    \m(\r) = \sin(\q\cdot\r) \e_2 + \cos(\q\cdot\r) \e_3
$$ {#eq:helix-ansatz}
in an orthonormal basis where $\e_1 \parallel \q$ and $\e_2,\e_3 \perp \q$.
<!--
   -TODO: write down displacement field modes?
   -$$
   -    \u(\r) = \dots
   -$$
   -->
There are two distinct modes of the displacement field that are induced by the magnetic helix:
A circular polarized displacement wave that is most prominent in the $[111]$ direction but vanishes in the $[100]$ direction
<!--The phase is changed by the competition between $\lambda_{12}$ and $\lambda_a$.-->
with amplitude $A = \sqrt{\lambda_{12}^2 + \lambda_a^2}$ and phase $\phi = \arg(\lambda_{12}i + \lambda_a)$
and a longitudinal displacement wave that only exists for $\lambda_{12} \neq 0$ and vanishes in the $[111]$ direction.

These directions dependent lattice distortions leads us to expect interesting effects on the helix orientation.
Therefore we use the ansatz in [@eq:helix-ansatz]
for an arbitrary wavevector $\q = Q(\sin\psi \cos\chi, \sin\psi \sin\chi, \cos\psi)$
to get the magnetoelastic energy as a function of helix orientation.
$$
    \mathcal{V}(\psi, \chi) = \int d^3r \; \mathcal{H}(\psi, \chi)
$$
For simplicity we assume that the harmonic part of the lattice potential is isotropic,
i.e. $A = 2C_{44}/(C_{11} - C_{12}) = 1$.
The result is shown graphically in [@fig:helix-potential] and can be written in terms of spherical harmonics.
$$
\begin{aligned}
    \mathcal{V}(\psi, \chi) &=
        \lambda_a^2\Big(f^a_{40} Y_{40}(\psi,\chi) + f^a_{44} [Y_{44}(\psi,\chi) + Y_{4-4}(\psi,\chi)] \\
            &\qquad + f^a_{60} Y_{60}(\psi,\chi) + f^a_{64} [Y_{64}(\psi,\chi) + Y_{6-4}(\psi,\chi)] \\
            &\qquad + f^a_{80} Y_{80}(\psi,\chi) + f^a_{84} [Y_{84}(\psi,\chi) + Y_{8-4}(\psi,\chi)] \\
            &\qquad + f^a_{88} [Y_{88}(\psi,\chi) + Y_{8-8}(\psi,\chi)]\Big) \\
        &+ \lambda_a\lambda_{12} \Big(f^m_{62} [Y_{62}(\psi,\chi) + Y_{6-2}(\psi,\chi)] \\
            &\quad\qquad + f^m_{66} [Y_{66}(\psi,\chi) + Y_{6-6}(\psi,\chi)]\Big) \\
        &+ \lambda_{12}^2\Big(f^c_{40} Y_{40}(\psi,\chi) + f^c_{44} [Y_{44}(\psi,\chi) + Y_{4-4}(\psi,\chi)] \\
            &\qquad + f^c_{60} Y_{60}(\psi,\chi) + f^c_{64} [Y_{64}(\psi,\chi) + Y_{6-4}(\psi,\chi)]\Big) \\
        &+ \mathrm{const.}
\end{aligned}
$$
<!--TODO: coeffients in appendix?-->
<!--where $c = \sqrt{\pi}/(C_{11}C_{44})$.-->

The most interesting feature of this potential is that the chiral magnetoelastic coupling
has a clear preference for a helix in the $[110]$ direction.
<!--
   -This is unusual since it can not be produced by a simple cubic anisotropy.
   -Rather it is an effect of the non-analytic form of the effective coupling [@eq:effective-anisotropy]
   -in combination with the non-centrosymmetric nature of $\lambda$.
   -->
<!--TODO: this is wrong, the function is analytic, what is real reason for [110] minimum?-->

<!--A helix oriented in the $[110]$ direction has been observed in iron doped $\mathrm{MnSi}$\cite{Kindervater_2020}.-->
<!--There are also other examples of effects that prefer the $[110]$ direction\cite{Pfleiderer_2004}.-->
<!--TODO: phrasing-->

* Effective potential for helix $Q$
    * Minimum at $[111]$ direction for $\lambda_{12} < \lambda_{11} - 2\lambda_{44}$

$$
\begin{aligned}
    \lambda_{12} &\equiv \lambda_0 \sin\xi \\
    \lambda_a &\equiv \lambda_0 \cos\xi
\end{aligned}
$$

![Effective helix potential from lattice distortions for different values of the coupling parameters.
  (a) For purely centrosymmetric coupling ($\lambda_{12} = 0$) the minimum is in the $[111]$ direction like in $\mathrm{MnSi}$.
  (b) For mixed coupling the potential has a chiral twist.
  (c) For purely chiral coupling ($\lambda_a = 0$) the minimum is in $[110]$ direction.](figures/helix_potential.svg){#fig:helix-potential width=100%}

Effect of eDMI and eEx ($w^s_{ij} = \mathrm{const.}$, $w^a_{ij} = 0$)
<!--
   -$$
   -\begin{gathered}
   -    \frac{\Lint^\mathrm{DM} + \Lint^\mathrm{ex}}{V} = \gamma_{11} (q_1^4 + q_2^4 + q_3^4) \\
   -        + (\gamma_{12} + \gamma_{21} + 4 \gamma_{44}) \left(q_1^2 q_2^2 + q_2^2 q_3^2 + q_2^2 q_1^2\right)
   -\end{gathered}
   -$$
   -where
   -$$
   -    \gamma = \frac{1}{Q^2}\; \mu^s : C^{-1} : \mu^s + \nu : C^{-1} : \nu
   -$$
   -->


## Magnetoelastic effect on the helix surface twist
* maybe analytical solution possible?


# Magnetoelasticity at surfaces
* Surface breaks symmetries
