# Theory of elasticity
In this chapter concepts from elasticity theory that will be used throughout this text are introduced.
We start from an atomistic view of displacements and from there develop and understanding of continuum mechanics.
Most of these concepts can be found in common textbooks such as [TODO: cite] Landau&Lifshitz,
but also some non-standard notation used later is introduced here.

TODO: also cite Czycoll

## Lattice oscillations in the harmonic approximation
In an idealized picture, a crystal consists of a perfectly regular lattice of atoms.
Classically, we describe the positions of atoms in the solid with a vector $\r_n$, with some label $n$.
Regularity here means it can be created by copy and pasting an arrangement of a (relatively) small number atoms,
called the *unit cell*.
In case the smallest such arrangement, called the primitive unit cell, still contains more than one atom,
it is convenient to label the positions as $\r_{n,\alpha}$,
where the Greek letter indices go over the atoms within one unit cell,
while the index $n$ goes over all unit cells in the crystal.
The vector decomposes as follows
$$
    \r_{n,\alpha} = \R_n + \T_\alpha + \u_{n,\alpha} \;.
$$
$\R$ refers to the *Bravais lattice* vectors, which in turn can be decomposed in basis vectors
$$
    \R_n \equiv \R_{n_a,n_b,n_c} = n_a \mathbf{a} + n_b \mathbf{b} + n_c \mathbf{c}
$$
(in three dimensions), while $\T$ refer to the equilibrium positions of the atoms within the unit cell
and $\u$ is the deviation from the equilibrium position due to its momentary *displacement*.
<!--We call $\u$ the displacement vector.-->

The atoms have arranged themselves in this way because of some effective potential
in which they have found an equilibrium.
The displacement are merely small perturbations around this equilibrium arrangement.
We can model the system with the Hamiltonian
$$
    H = \sum_{n,\alpha} \frac{\p_{n,\alpha}^2}{2 m_\alpha} + U(\{\r\}) \;,
$$
where $U$ represents the effective potential, depending on the position of all atoms.
In general the form of the potential is unknown and may be quite complicated.
However, assuming displacement are small compared to the lattice spacing, we expand $U$ in $\u$
$$
%\begin{aligned}
    U(\{\r\}) %&
        = U|_{\u = 0}
        %+ \sum_{n,\alpha} \left(\frac{\partial U}{\partial \r_{n,\alpha}}\right)_{\u = 0}
        %    \cdot \u_{n,\alpha} \\
        %&\quad
        + \frac12 \sum_{m,n,\alpha,\beta,i,j}
            \left(\frac{\partial^2 U}{\partial r_{m,\alpha,i} \partial r_{n,\beta,j}}\right)_{\u = 0}
                u_{m,\alpha,i} u_{n,\beta,j}
        + \mathcal{O}(u^3) \;.
%\end{aligned}
$$
The $0^\text{th}$ order is simply a constant and can be ignored in the following discussion.
The $1^\text{st}$ order would contradict the assumption that we expand around an equilibrium position
and therefore has to vanish,
so the first non-trivial order is the quadratic one.
We define the *Dynamical Matrix*
$$
    D_{mn,\alpha\beta,ij} = \frac{1}{\sqrt{m_\alpha m_\beta}} \left(\frac{\partial^2 U}{\partial r_{m,\alpha,i} \partial r_{n,\beta,j}}\right)_{\u=0} \;.
$$
If we stop the expansion at this point, we end up with a quadratic Hamiltonian.
We can then learn everything there is to know about this Hamiltonian
by diagonalizing the dynamical matrix and look at the eigenmodes.

We can reduce the size of the matrix considerably
by using translational invariance w.r.t. Bravais lattice vectors
$$
    D_{mn,\alpha\beta,ij} = D_{\alpha\beta,ij}(\R_m-\R_n)
$$
to define the Fourier transform of the dynamical matrix
$$
    D_{\alpha\beta,ij}(\q) = \sum_n D_{\alpha\beta,ij}(\R_n) e^{-i\q\cdot\R_n} \;.
$$
The result is a $(d\cdot\mu)\times(d\cdot\mu)$ matrix
(with $\mu$ atoms per unit cell)
for every $\q$ vector in the first Brillouin zone.
It has at most $d\cdot\mu$ distinct eigenmodes or *branches*.

May the dynamical matrix be diagonalized by some unitary matrix $S$
$$
    S^\dagger_{\alpha\beta,ij} S_{\gamma\delta,kl}
        = S_{\alpha\beta,ij} S^\dagger_{\gamma\delta,kl}
        = \delta_{\alpha\delta} \delta_{il}
$$
such that
$$
    S_{\alpha\beta,ij} D_{\beta\gamma,jk} S^\dagger_{\gamma\delta,kl}
        = \omega_{\alpha,i} \delta_{\alpha\delta} \delta_{il}
$$
with the eigenfrequencies $\omega_{\alpha,i}$.
We then define the eigenvector as
$$
    \phi_{\alpha,i} = S_{\alpha\beta,ij} u_{\beta,j}
$$
Combining the indices to one label $\lambda = (\alpha,i)$
we can write
$$
    H = \frac12 \sum_{\q\in 1^\text{st}\text{BZ}} \sum_\lambda \left(\pi_\lambda(\q)\pi_\lambda(-\q)
        + \omega_\lambda^2(\q) \phi_\lambda(\q) \phi_\lambda(-\q)\right)
$$
<!--TODO: some factor $\rho$ is missing?-->
using an appropriate definition of the canonical momentum$\pi$ in terms of $\p$
$$
    \boldsymbol\pi_\alpha(\q) = \sum_n \frac{\p_{n,\alpha}}{\sqrt{m_\alpha}} e^{-i\q\cdot\R_n} \;.
$$
Such a theory could now be quantized by declaring $\phi$ and $\pi$ to be field operators
and assuming canonical commutation relations.
For the purpose of this text however, the classical description will suffice.

## Acoustic and optical modes
In order to understand the character of these different modes,
let us think about displacement waves traveling through the crystal.
Assuming displacement only in one direction,
say $x$-direction for simplicity, but the argument does not depend on it being a high symmetry direction,
TODO: this should be principle direction $\gamma$?
and all atoms in the unit cell are displaced in phase
so $u$ no longer depends on $\alpha$ (acoustic mode),
we get
$$
    \omega_\alpha^2(\q) u_\alpha = \sum_\beta D_{\alpha\beta}(\q) u_\beta
$$ {#eq:acoustic-phonon-x}
expanding both sides in $\q$ gives in $0^\mathrm{th}$ order
$$
    \omega^2(0) = \sum_\beta D_{x\beta}(0)
        \overset{\text{F.T.}}{=} \sum_{n,\beta} D_{x\beta}(\R_n) = 0
$$
where in the last step it was used that a constant displacement
independent of $n$ and $\beta$ can not cause a force in between the atoms.
This shows that *the acoustic mode can not have a gap*.
This is a fundamental consequence of the fact
that the energy is invariant under global translations,
the symmetry for which the phonon is the *Goldstone mode*.

The $1^\text{st}$ order of the expansion of [@eq:acoustic-phonon-x] vanishes for symmetry reasons.
In $2^\text{nd}$ order we have
$$
    \big(\nabla_\q\omega(0) \cdot \q\big)^2 = - \frac12 \sum_{n,\beta} D_{x\beta}(\R_n) (\R_n \cdot \q)^2
$$
where we usually write $(\nabla_\q\omega(0) \cdot \q)^2 = c_s^2(\hat{\q}) q^2$.
This shows that *the acoustic branches go linear with $q$ at small $q$*.
$$
    c_s(\hat{\q}) = \left(\sum_{n,\beta} D_{?\beta}(\R_n) (\R_n\cdot\hat{\q})^2\right)^{\frac12}
$$
TODO: this makes no sense if wave is already assumed to be in $x$ but $\q$ is not fixed

As a result we write the following dispersion relations that are valid in the long wavelength limit.
$$
    \omega_\gamma(\q) = \begin{cases}
        c_\gamma(\hat{\q}) q & \text{for acoustic branches} \\
        \sqrt{\omega_{0,\gamma}^2 + s_\gamma^2(\hat{\q}) q^2}\ & \text{for optical branches} \\
    \end{cases}
$$
TODO: make connection to continuum limit?

## Continuum mechanics
In the context of a sufficiently long wavelength theory it is justified to "zoom out" and consider the continuum version of elasticity.
Here, the system is treated as a continuous medium rather than focusing on individual atomic displacements.
We analyze the shifts and distortions of small volume elements that contain many unit cells, neglecting the relative displacements of atoms within a unit cell (optical modes) and focusing on the low-energy theory for acoustic modes.
The displacement field $\mathbf{u}(\mathbf{r})$ represents the displacement vector at a point $\mathbf{r}$ in the material.

### Displacement and strain
The displacement field can be expressed as a local conformal transformation:
$$
    \mathbf{r} \to \mathbf{r}' = \mathbf{r} + \mathbf{u}(\mathbf{r})
$$
The displacement itself has a gauge degree of freedom that corresponds to global shifts,
since shifting the crystal as a whole should not change the fundamental physics happening inside the crystal.
Usally we choose a frame of reference where
$$
    \left\langle\mathbf{u}(\mathbf{r})\right\rangle_\mathcal{V} = 0\;.
$$
Therefore the interesting part are changes in the displacement field.
The gradient of the displacement field $\partial_i u_j$ can be decomposed into three distinct components: dilatation, shear, and rotation:
$$
    \partial_i u_j = \frac{1}{d} \nabla \cdot \mathbf{u} \;\delta_{ij}
+ \frac{1}{2} \left(\partial_i u_j + \partial_j u_i - \frac{2}{d} \nabla \cdot \mathbf{u} \;\delta_{ij}\right)
+ \frac{1}{2} (\partial_i u_j - \partial_j u_i)
$$
The first term represents dilatation, the second term shear, and the third term rotation. The *strain tensor*, which captures the first two terms, includes the symmetric part of the displacement gradient
$$
    \strain_{ij} = E_{ij} + \frac{1}{2} (\partial_i u_j + \partial_j u_i) \;.
$$
where the diagonal components describe the dilatation and the off-diagonal ones the shear.
Here, we made another decomposition of the strain into a spatially constant tensor $E$, corresponding to a linear term in the displacement, and a purely local strain.
This allows us apply the additional constraint
$$
    \left\langle\partial_i u_j + \partial_i u_j\right\rangle_\mathcal{V} = 0\;.
$$
On the other hand rotation is represented by the antisymmetric tensor
$$
    \omega_{ij} = \frac{1}{2} (\partial_i u_j - \partial_j u_i) \;.
$$
Here, we do not make the same distiction, since the spacially constant part of $\omega$,
which represents a rotation of the crystal as a whole, is a global symmetry.
In combination we have established that
$$
    \left\langle\partial_i u_j\right\rangle_\mathcal{V} = 0\;.
$$

### Energy and stress
Linear elasticity is the continuum limit of a theory based on the harmonic approximation of the interatomic potential,
evoking the image of point-like masses connected by springs.
The equations governing such a model are therefore given by a generalized *Hooke's law*,
that connects the *stress tensor* $\sigma$, the equivalent of force,
to the strain tensor $\strain$, the continuum description of displacement,
through a set of generalized spring constants, given by the *stiffness tensor* $C_{ijkl}$
$$
\sigma_{ij} = C_{ijkl} \strain_{kl} \;.
$$
This linear equation can be derived by minimizing a quadratic energy functional
$$
    f = \frac{1}{2} \strain_{ij} C_{ijkl} \strain_{kl} - \sigma_{ij} \strain_{ij}
$$ {#eq:continuum-lattice-energy}
using the condition
$$
    \frac{\partial f}{\partial \strain_{ij}} = 0
$$
For more compact notation and avoiding the introduction of an overwhelming amount of indices
we can use the $:$-product that contracts two indices of the involved tensors
$$
f = \frac{1}{2} \strain : C : \strain - \stress : \strain \;.
$$
where $(C:\strain)_{ij} = C_{ijkl} \strain_{kl}$, $\stress:\strain = \stress_{ij} \strain_{ij}$ and later we use $(C:D)_{ijkl} = C_{ijmn}D_{mnkl}$.


### Voigt and Mandel notation

Taking a close look at the energy functional [@eq:continuum-lattice-energy] the stiffness tensor $C_{ijkl}$ satisfies the symmetries:
$$
    C_{ijkl} = C_{jikl} = C_{klij}
$$ {#eq:stiffness-tensor-symmetry}
The first equal sign is consequence of the symmetry of the strain tensor.
In fact $\strain$ has only 6 independent components in 3 dimensions.
The idea of Voigt notation is to rewrite symmetric second rank tensors as 6 component vectors
$$
    \strain^V = (\strain_{11}, \strain_{22}, \strain_{33}, 2\strain_{23}, 2\strain_{13}, 2\strain_{12})
$$
TODO: mnemonic from ma

and 4 component tensors as $6 \times 6$-matrices, with 36 independent components.
$$
    C^V = \begin{pmatrix}
        C_{1111} & C_{1122} & C_{1133} & C_{1123} & C_{1113} & C_{1112} \\
        C_{2211} & C_{2222} & C_{2233} & C_{2223} & C_{2213} & C_{2212} \\
        C_{3311} & C_{3322} & C_{3333} & C_{3323} & C_{3313} & C_{3312} \\
        C_{2311} & C_{2322} & C_{2333} & C_{2323} & C_{2313} & C_{2312} \\
        C_{1311} & C_{1322} & C_{1333} & C_{1323} & C_{1313} & C_{1312} \\
        C_{1211} & C_{1222} & C_{1233} & C_{1223} & C_{1213} & C_{1212} \\
    \end{pmatrix}
$$
we will refer to $C_{ij} \equiv C^V_{ij}$, there is no ambiguity because of the different number of indices.
The second equal sign in [@eq:stiffness-tensor-symmetry] tells us that this muss also be a symmetric matrix, reducing the number of independent components further to a maximum of 21.
For specific crystal structures the corresponding symmetries allow more detailed statements about the form of such tensors.
TODO: maybe cite source for specific forms?

Voigt notation is constructed to preserve quadratic forms like the one in the free energy
$$
    \strain : C : \strain = (\strain^V)^T C^V \strain^V \;.
$$
This is ensured by the factors of 2 in front of the shear strain components.
However, one needs to be careful when dealing with more than one 4th order tensor,
because products between these are in general not preserved under Voigt notation
$$
    C_1^V C_2^V\neq (C_1 : C_2)^V \qquad (C^{-1})^V \neq (C^V)^{-1}
$$
For these scenarios we introduce Mandel notation,
effectively shifting a factor of $\sqrt{2}$ from shear vector components
to the corresponding matrix components, defining
$$
    \strain^M = (\strain_{11}, \strain_{22}, \strain_{33},
        \sqrt{2}\strain_{23}, \sqrt{2}\strain_{13}, \sqrt{2}\strain_{12})
$$
and
$$
    C^M = \begin{pmatrix}
        C_{1111} & C_{1122} & C_{1133} & \sqrt{2}C_{1123} & \sqrt{2}C_{1113} & \sqrt{2}C_{1112} \\
        C_{2211} & C_{2222} & C_{2233} & \sqrt{2}C_{2223} & \sqrt{2}C_{2213} & \sqrt{2}C_{2212} \\
        C_{3311} & C_{3322} & C_{3333} & \sqrt{2}C_{3323} & \sqrt{2}C_{3313} & \sqrt{2}C_{3312} \\
        \sqrt{2}C_{2311} & \sqrt{2}C_{2322} & \sqrt{2}C_{2333} & 2C_{2323} & 2C_{2313} & 2C_{2312} \\
        \sqrt{2}C_{1311} & \sqrt{2}C_{1322} & \sqrt{2}C_{1333} & 2C_{1323} & 2C_{1313} & 2C_{1312} \\
        \sqrt{2}C_{1211} & \sqrt{2}C_{1222} & \sqrt{2}C_{1233} & 2C_{1223} & 2C_{1213} & 2C_{1212} \\
    \end{pmatrix} \;.
$$
This also leaves quadratic forms invariant
$$
    (\strain^M)^T C^M \strain^M = (\strain^V)^T C^V \strain^V = \strain : C : \strain
$$
but now we can use it for matrix products and inversion as well
$$
    C_1^M C_2^M = (C_1 : C_2)^M \qquad (C^{-1})^M = (C^M)^{-1} \;.
$$
In conclusion, Mandel notation is more general and more convenient.
However, literature standard is Voigt notation.
To avoid confusion with literature values
in this text the component without explicit superscript $C_{ij}$
will still refer to Voigt notation.
For example in a cubic crystal the stiffness tensor component $C_{44} = \mu$ refers to the shear modulus,
not twice the shear modulus.

* Introduce coupling $f_\mathrm{int} = \strain_{ij} \lambda_{ijkl} \eta_{kl}$
  where $\eta$ describes some electronic degree of freedom
  ($\eta_{ij} = M_i M_j$ relevant in ferromagnets, $\eta_{ij} = P_i P_j$ relevant in ferroelectrics)
* Symmetry considerations (point groups space groups)
    * For C
        * 2D?
    * For $\lambda$ (special consideration of PG 23)

In an isotropic system the energy can be expressed using only rotationally invatiant quantities like the trace
$$
    f = \frac12 \lambda \tr\{\strain\}^2 + \mu \tr\{\strain\strain\} = \frac12 \left(K - \frac23 \mu\right) \tr\{\strain\}^2 + \mu \tr\{\strain\strain\} \;,
$$
where $\lambda$ and $\mu$ are called Lamé parameters, $\mu$ is also called shear modulus, $K$ is called bulk modulus.

TODO: connection with Poisson ratio $\nu = -s_{12}/s_{11}$ (with complience tensor $s = C^{-1}$) and Zener ratio $A = 2C_{44}/(C_{11} - C_{12})$

## Anharmonic coupling

* Critical theory for ferroelectricity

Naturally, one might ask what happens when the expansion of the interatomic potential is taken further
than the harmonic approximation.
This will become relevant in part TODO when considering a critical theory for the optical phonon modes,
where all terms that are relevant (or marginal) in the RG sense need to be included.
Therefore we consider now the 3rd and 4th order.

To simplify the notation a bit we use the notation $(\alpha, i) \to \alpha$ where $\alpha$ now goes from 1 to $d\cdot\mu$.
<!--So $\alpha = 1, \dots, d$ refers to the acoustic branches while higher indices are optical branches.
    (This is not quite true bc branches are not the same as (atom, direction))-->
$$
\begin{aligned}
    U(\{\r\}) = U&|_{\u = 0}
        + \frac12 \sum_{\alpha,\beta}
            \left(\frac{\partial^2 U}{\partial r_{m,\alpha} \partial r_{n,\beta}}\right)_{\u = 0}
                u_{m,\alpha} u_{n,\beta} \\
        &+ \frac16 \sum_{\alpha,\beta,\gamma}
            \left(\frac{\partial^3 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma}}\right)_{\u = 0}
                u_{m,\alpha,i} u_{n,\beta} u_{o,\gamma} \\
        &+ \frac{1}{24} \sum_{\alpha,\beta,\gamma,\delta}
            \left(\frac{\partial^4 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma} \partial r_{p,\delta}}\right)_{\u = 0}
                u_{m,\alpha} u_{n,\beta} u_{o,\gamma} u_{p,\delta}
        + \mathcal{O}(u^5)
\end{aligned}
$$
Equivalently to the dynamical matrix we define
$$
    \Lambda_{mno,\alpha\beta\gamma} = \frac{1}{\sqrt{m_\alpha m_\beta m_\gamma}}
        \left(\frac{\partial^3 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma}}\right)_{\u = 0}
$$
and
$$
    V_{mnop,\alpha\beta\gamma\delta} = \frac{1}{\sqrt{m_\alpha m_\beta m_\gamma m_\delta}}
        \left(\frac{\partial^4 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma} \partial r_{p,\delta}}\right)_{\u = 0}
$$
Once again we can use translational invariance on the resulting tensors
$$
    \Lambda_{mno,\alpha\beta\gamma}
        \to \Lambda_{\alpha\beta\gamma}(\q_1, \q_2, \q_3)
            \delta(\q_1 + \q_2 + \q_3)
$$
$$
    V_{mnop,\alpha\beta\gamma\delta}
        \to V_{\alpha\beta\gamma\delta}(\q_1, \q_2, \q_3, \q_4)
            \delta(\q_1 + \q_2 + \q_3 + \q_4)
$$
<!--The general Hamiltonian is then-->
<!--
   -$$
   -\begin{aligned}
   -    H &= \sum_{\q,\gamma} \pi_{\alpha,i}(\q)\pi_{\alpha,i}(-\q) + \sum_{\q,\alpha,i} D_{\alpha\beta,ij}^2(\q) u_{\alpha,i}(\q) u_{\alpha,i}(-\q) \\
   -        &+ \sum_{\q_1,\q_2} \sum_{\alpha\beta\gamma} \sum_{i,j,k} \Lambda_{\alpha\beta\gamma,ijk}(\q_1,\q_2) u_{\alpha,i}(\q_1) u_{\beta,j}(\q_2) u_{\gamma,k}(-\q_1-\q_2) \\
   -        &+ \sum_{\q_1,\q_2,\q_3} \sum_{\alpha\beta\gamma\delta} \sum_{ijkl} V_{\alpha\beta\gamma\delta,ijkl}(\q_1,\q_2,\q_3) u_{\alpha,i}(\q_1) u_{\beta,j}(\q_2) u_{\gamma,k}(\q_3) u_{\delta,l}(-\q_1-\q_2-\q_3)
   -\end{aligned}
   -$$
   -->
<!--
   -$$
   -\begin{aligned}
   -    H &= \sum_{\q,\gamma} \left(\pi_{\gamma}(\q)\pi_{\gamma}(-\q) + \omega_{\gamma}^2(\q) \bar{u}_\gamma(\q)\bar{u}_\gamma(-\q)\right) \\
   -        &+ \sum_{\q_1,\q_2} \sum_{\alpha\beta\gamma} \sum_{ijk} \bar{\Lambda}_{\alpha\beta\gamma,ijk}(\q_1,\q_2) \bar{u}_\alpha(\q_1) \bar{u}_\beta(\q_2) \bar{u}_\gamma(-\q_1-\q_2) \\
   -        &+ \sum_{\q_1,\q_2,\q_3} \sum_{\alpha\beta\gamma\delta} \sum_{ijkl} \bar{V}_{\alpha\beta\gamma\delta}(\q_1,\q_2,\q_3) \bar{u}_\alpha(\q_1) \bar{u}_\beta(\q_2) \bar{u}_\gamma(\q_3) \bar{u}_\delta(-\q_1-\q_2-\q_3)
   -\end{aligned}
   -$$
   -->
The momentum dependent parts of $V$
will only generate terms that are irrelevant in the RG sense.
Therefore we only consider the momentum independent part
$$
    V_{\alpha\beta\gamma\delta}(\q_1, \q_2, \q_3, \q_4) \simeq v_{\alpha\beta\gamma\delta} + \mathcal{O}(q^2)
$$
<!--TODO: Why does $v$ not depend on $\hat{q}$?-->
We indicate that the first order negelected is quadratic,
because the linear order would violate inversion symmetry.
From the definition of $V$ and $\Lambda$ in terms of derivatives of $U$
and the fact that we can arbitrarily change the order of derivatives
we can infer that they are symmetric with respect to exchange of branch indices
or more specificly
$$
    v_{\alpha\beta\gamma\delta} = v_{P(\alpha\beta\gamma\delta)}
$$
for any permutation $P$.
If the crystal lattice under consideration has cubic symmetry,
<!--
   -the space coordiantes can be permutated independently of the atom indices
   -and therefore
   -$$
   -    v_{(\alpha,x)(\beta,y)(\gamma,k)(\delta,l)} = 
   -$$
   -->
<!--(actually only mirror symmetry with respect to each basis vector is needed)-->
then $v$ is of the form
$$
    v_{\alpha\beta\gamma\delta}
        = \frac13 v_1 (\delta_{\alpha\beta}\delta_{\gamma\delta}
            + \delta_{\alpha\gamma}\delta_{\beta\delta}
            + \delta_{\alpha\delta}\delta_{\beta\gamma})
        + v_2 g_{\alpha\beta\gamma\delta}
$$
actually it should be (using inversion symmetry in each direction indiviually)
$$
    v_{\alpha\beta\gamma\delta,ijkl}
        = \frac13 v^\mathrm{iso}_{\alpha\beta\gamma\delta} (\delta_{ij}\delta_{kl}
            + \delta_{ik}\delta_{jl}
            + \delta_{il}\delta_{jk})
        + v^\mathrm{an}_{\alpha\beta\gamma\delta} g_{ijkl}
$$
where $g_{\alpha\beta\gamma\delta} = 1$ if $\alpha = \beta = \gamma = \delta$ and zero otherwise.

Inversion symmetry
$$
    \Lambda_{\alpha\beta\gamma}(\q_1, \q_2, \q_3) = \Lambda_{\alpha\beta\gamma}(-\q_1, -\q_2, -\q_3)
$$
Exchange of derivatives
$$
    \Lambda_{\alpha\beta\gamma}(\q_1, \q_2, \q_3) = \Lambda_{\beta\alpha\gamma}(\q_2, \q_1, \q_3)
$$
In combination
$$
    \Lambda_{\alpha\beta\beta}(0, \q, -\q) = 0
$$

With a similar argument as for the fourth order we can see that for the acoustic modes
$$
    \Lambda_{ijk}(\q_1, \q_2)
        = \sum_{n=1,2} \lambda_{ijkl} q_{n,l} + \mathcal{O}(q^3)
$$
where we omitted the momentum independent part,
since the resulting term would violate inversion symmetry,
as well as higher orders in $q$,
since they are irrelevant in the RG sense.

Next we will use the fact that contributions from $u(q=0)$ for acoustic modes can not appear in the final action,
because this part is actually undefined.
A constant contribution so an acoustic mode displacement $\langle u_\mathrm{ac} \rangle$
would be a shift of the whole system and is conventionally set to zero.
As a result the action can only depend on derivatives of $u_\mathrm{ac}$.
$$
\begin{aligned}
    H &= \sum_{\q,\gamma} \left(\pi_{\gamma}(\q)\pi_{\gamma}(-\q) + \omega_{\gamma}^2(\q) \bar{u}_\gamma(\q)\bar{u}_\gamma(-\q)\right) \\
        &+ \lambda \sum_{\q_1,\q_2} \sum_{\alpha}^\text{acoustic} q_{1,\alpha} \bar{u}_\alpha(\q_1) \sum_\beta^\text{optical} \bar{u}_\beta(\q_2) u_\beta(-\q_1-\q_2) \\
        &+ \sum_{\q_1,\q_2,\q_3} \Big(
            v_1 \sum_{\alpha,\beta} \bar{u}_\alpha(\q_1) \bar{u}_\alpha(\q_2) \bar{u}_\beta(\q_3) \bar{u}_\beta(-\q_1-\q_2-\q_3) \\
            &\qquad\qquad+ v_2 \sum_{\alpha} \bar{u}_\alpha(\q_1) \bar{u}_\alpha(\q_2) \bar{u}_\alpha(\q_3) \bar{u}_\alpha(-\q_1-\q_2-\q_3)
            \Big)
\end{aligned}
$$
If we now rename the optical phonon branches to $\phi$ we can write in the Lagrangian framework
$$
\begin{aligned}
    S = \int d\tau\,d^dx &\Bigg(
        \sum_i u_i (-\partial_\tau^2 - c_i^2 \nabla^2) u_i
        + \sum_i \phi_i (-\partial_\tau^2 - s_i^2 \nabla^2 + \omega_0^2) \phi_i \\
        &+ \lambda_{ijkl} \,\phi_k \phi_l  \,\partial_i u_j
        + v_1 \sum_{i,j} \phi_i^2 \phi_j^2 + v_2 \sum_{i} \phi_i^4
            \Bigg) \\
      = \int d\tau\,d^dx &\Bigg(
        \sum_i u_i (-\partial_\tau^2 - c_i^2 \nabla^2) u_i
        + \sum_i \phi_i (-\partial_\tau^2 - s_i^2 \nabla^2 + \omega_0^2) \phi_i \\
        &+ \lambda_{12} \,\phi^2  \,\nabla\cdot u
        + 2\lambda_{44} \sum_{ij} \phi_i \phi_j  \,\partial_i u_j
        + (\lambda_{11} \!-\! \lambda_{12} \!-\! 2\lambda_{44}) \sum_i \phi_i^2  \partial_i u_i \\
        &+ v_1 \sum_{i,j} \phi_i^2 \phi_j^2 + v_2 \sum_{i} \phi_i^4
            \Bigg)
\end{aligned}
$$
in the isotropic case this amounts to
$$
\begin{aligned}
    S = \int d\tau\,d^dx \Bigg(&
        \sum_i u_i \left(-\partial_\tau^2 - c_i^2 \nabla^2\right) u_i
        + \sum_i \phi_i \left(-\partial_\tau^2 - s_i^2 \nabla^2 + \omega_0^2\right) \phi_i \\
        &+ \lambda_{12} \,\phi^2  \,\nabla\cdot u
        + 2\lambda_{44} \sum_{ij} \phi_i \phi_j  \,\partial_i u_j
        + v_1 \sum_{i,j} \phi_i^2 \phi_j^2
    \Bigg)
\end{aligned}
$$
