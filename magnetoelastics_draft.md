\def\bu{\bar{\mathbf{u}}}

# Derivation of elastic action
We describe the positions of atoms in the solid with
$$
    \r_{n,\alpha} = \R_n + \T_\alpha + \u_{n,\alpha}
$$
where the greek letter indices go over the atoms in the unit cell.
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
    \strain_{ij} = \frac12 (\partial_i u_j + \partial_j u_i)
$$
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
* Mandel notation is better because it preserves matrix products like $C^{1-} : \lambda$

* Symmetry considerations (point groups space groups)
    * For C
        * 2D?
    * For $\lambda$ (special consideration of PG 23)

# Micromagnetism
* Exchange in Heisenberg model $H = J \sum_{\langle ij\rangle} \S_i\cdot\S_j$
* DMI from second order spin orbit coupling $H = \sum_{\langle ij\rangle} \mathbf{D}_{ij}\cdot(\S_i\times\S_j)$
* Go to continuum model $S_{i,\alpha}S_{j,\beta} \to S_\alpha(\R_i) S_\beta(\R_j)$
  $$
  \begin{aligned}
    \frac12 [S_\alpha(\R_{i-1}) S_\beta(\R_{i}) + S_\alpha(\R_i) S_\beta(\R_{i+1})] \\
        = \frac{a^2}{2} \frac{S_\alpha(\R_i - a\x) S_\beta(\R_{i}) + S_\alpha(\R_i) S_\beta(\R_i+a\x)}{a^2} \\
        \to
        \left(\frac{S_\alpha(\R_i - a\x)-S_\alpha(\R_i)}{a}\right)^2 \\
        = \frac{S_\alpha(\R_{i-1}) S_\beta(\R_{i-1}) - S_\alpha(\R_i) S_\beta(\R_{i-1}) - S_\alpha(\R_{i-1}) S_\beta(\R_i) + S_\alpha(\R_i) S_\beta(\R_i)}{a^2}
  \end{aligned}
  $$
* Same for DMI
* …
* With displacement dependent interaction $J(\u_i) = J_0 + \u_i\cdot\nabla J|_0 + \O(u^2)$,
  $\mathbf{D}(\u_i) = \mathbf{D}_0 + (\u_i\cdot\nabla)\mathbf{D}|_0 + \O(u^2)$
  but also $R_{i+1} - R_i = a\x + u_i + u_{i+1}$ (?)

* Phenomenologial derivation of interation based on point group
    * Orders in spin orbit coupling as 'small' parameter expansion
    * Easy way to get $\strain \lambda mm$ term
