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
            \epsilon_{\alpha\beta\gamma} D_\alpha(\delta) S_\beta(\r) (\boldsymbol\delta\cdot\nabla) S_\gamma(\r)
    \end{aligned}
  $$
  where the factor $1/2$ compensates the double counting of bonds
  from taking all nearest neighbours at every point.
  For a simple cubic lattice we have six nearest neighbours
  $\nnvec \in \{a\x, a\y, a\z, -a\x, -a\y, -a\z\}$.
  If we assume $D_\alpha(-\nnvec) = -D_\alpha(\nnvec)$ we can write
  $$
  \begin{aligned}
    \mathcal{H}^\mathrm{3D}_\mathrm{DMI} &= \frac1{a^2} \sum_i
            \epsilon_{\alpha\beta\gamma} D_{i\alpha} S_\beta(\r) \partial_i S_\gamma(\r) \\
  \end{aligned}
  $$
  Assuming $D_{i\alpha} = D\delta_{i\alpha}$ (DMI vector parallel to bond) gives a Bloch-type coupling
  $$
    \mathcal{H}_\mathrm{Bloch}
        = \frac{D}{a^2} \epsilon_{\alpha\beta\gamma} S_\beta(\r) \partial_\alpha S_\gamma(\r)
  $$
  If on the other hand have $D_{i\alpha} = D\epsilon_{ij\alpha} d_j$
  with some anisotropy axis $d$, gives a Neél-type coupling
  $$
  \begin{aligned}
    \mathcal{H}_\mathrm{Neél}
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
* DMI derivation from previous section with $D_{i\alpha} = D\delta_{i\alpha} + \mu \epsilon_{i\alpha}$
    - can this form of the DMI vector be derived from first principle?
    - How does this fit with $\strain \lambda mm$ and $\strain \nu \partial m \partial m$
      derivation from $S_iS_j$ term?
        * $\nnvec \to \varepsilon\nnvec$ ?

* With displacement dependent interaction $J(\u_i) = J_0 + \u_i\cdot\nabla J|_0 + \O(u^2)$,
  $\mathbf{D}(\u_i) = \mathbf{D}_0 + (\u_i\cdot\nabla)\mathbf{D}|_0 + \O(u^2)$
  but also $R_{i+1} - R_i = a\x + u_i + u_{i+1}$ (?)

* Phenomenological derivation of interaction based on point group
    - Orders in spin orbit coupling as 'small' parameter expansion
    - Easy way to get $\strain \lambda mm$ term

TODO: form of $\lambda$, $\mu$ and $\nu$ tensors

Overall we end up with
$$
\begin{aligned}
    H &= A(\partial_i\m)^2 + D\m\cdot(\nabla\times\m) \\
        &\qquad+ \m^T(\varepsilon:\lambda)\m + \varepsilon:\mu:w + (\nabla m_i)^T(\varepsilon:\nu)(\nabla m_i)
\end{aligned}
$$
with
$$
    w_{ij} = \epsilon_{ikl} m_k \partial_j m_l
$$
additionally there is of course
$$
    H_\mathrm{lat} = \frac12 \varepsilon:C:\varepsilon
$$
We can then get the elastic ground state by minimizing the energy,
solving the Euler-Lagange equations
$$
    \nabla^T\left(C:\varepsilon
        + \lambda:\left(\m\m^T\right) + \mu:w + \nu:\left[(\nabla m_i)(\nabla m_i)^T\right]\right) = 0
$$
$$
    C:E + \left\langle \lambda:\left(\m\m^T\right) + \mu:w + \nu:\left[(\nabla m_i)(\nabla m_i)^T\right] \right\rangle = 0
$$
lets define
$$
    \mathcal{F} = \lambda:\left(\m\m^T\right) + \mu:w + \nu:\left[(\nabla m_i)(\nabla m_i)^T\right]
$$
the we can write the solution to the above equations as
$$
    E = - C^{-1}:\langle \mathcal{F} \rangle
$$
and
$$
    \varepsilon - E = - C^{-1}:\left(\mathcal{F} - \langle \mathcal{F} \rangle\right)
$$
both put together
$$
    \varepsilon = - C^{-1}:\mathcal{F}
$$
Integrating out strain of the above micromagnetic Hamiltonian gives
$$
    H = A(\partial_i\m)^2 + D\m\cdot(\nabla\times\m) - \mathcal{F}:C^{-1}:\mathcal{F}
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

## Magnetostriction in FP state
* Magnetostriction general solution
* Point out chiral magnetostriction

## Helical orientation
* Effective potential for Q vector direction, minimum in [110] direction for chiral coupling

## Magnetoelastic effect on the helix surface twist
* maybe analytical solution possible?
