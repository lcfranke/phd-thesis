\part{Chiral Magnetoelasticity}

# Chiral magnets in the micromagnetic framework

The following chapter introduces the theory of chiral magnets in the framework of micromagnetism,
the semi-classical, continuum description of magnetism
that is valid on a length scale much longer than the atomic scale.
In [@sec:the-continuum-limit-of-magnetism] we derive some important features of this theory,
which are important ingredients for the standard model of bulk chiral magnets.
This model is then discussed in detail in [@sec:minimal-micromagnetic-model],
where we treat it as a Landau theory and explore selected regions of the phase diagram.


## The continuum limit of magnetism

When describing ferromagnetism,
one often discusses a Heisenberg-type model,
with a symmetric exchange interaction.
In the case of chiral magnets, broken inversion symmetry also allows for an antisymmetric exchange,
which is called *Dzyaloshinsky-Moriya interaction* (DMI), resulting from spin-orbit coupling
in second-order perturbation theory [@Dzyaloshinsky_1958;@Moriya_1960].
The Hamiltonian is then of the form
$$
	H = - J \sum_{\langle mn\rangle} \S_m\cdot\S_n
		+ \sum_{\langle mn\rangle} \vec{D}_{mn}\cdot(\S_m\times\S_n) \;.
$$ {#eq:spin-hamiltonian}
A positive $J$ describes a ferromagnet, while a negative $J$ describes an antiferromagnet.
We will only consider ferromagnetic systems in this context.
The vector $\vec{D}_{mn}$ describes the DMI for the specific bond between the sites $m$ and $n$.

The Heisenberg exchange term favors aligned spins,
while the DMI term favors orthogonal spins, where the exact orientation depends on the vector $\vec{D}_{mn}$.
The competition between these two couplings,
often together with other energy terms such as anisotropy and a Zeeman field,
can stabilize a variety of modulated spin textures,
such as magnetic helices, cycloids, or skyrmions\cn.

If DMI is weak, which is to be expected for weak spin-orbit coupling,
the length scale of the modulation becomes large.
Common examples of bulk chiral magnets include \ch{MnSi}, \ch{FeGe} and \ch{Cu_2OSeO_3},
which are of the so-called B20 structure,
have helices with a period of to order of $20\inu{nm}$, $70\inu{nm}$ and $60\inu{nm}$ [@Adams_2012] respectively.
On these scales, it makes little sense to consider every individual spin,
but instead, we will move to a semi-classical, continuum description.

First, we move from individual magnetic moments to a
continuous function $\S_n \to \M(\R_n)$,
describing the coarse-grained magnetization of the volume element around the lattice site at position $\R_n$.
We then suppose the distance between neighboring sites is small
and use a series expansion in the lattice constants.
Rewriting the sum over pairs first as a sum over site and bond vectors $\nnvec$, then as an integral,
the exchange interaction becomes
$$\begin{aligned}
	\sum_{\langle mn\rangle} \S_m\cdot\S_n
		&\propto \frac12 \sum_{n}\sum_{\nnvec} \M(\R_n) \cdot \M(\R_n+\nnvec) \\
		&= \frac{1}{2V} \int d^3r \sum_{\nnvec} \left(\M(\r)^2
			 + \frac12 \M(\r) \cdot (\nnvec \cdot \nabla)^2 \M(\r)\right) + \O(\delta^3)
\end{aligned}$$
where $V$ is the volume of integration.
The factor of $1/2$ compensates for the double counting of bonds
from summing over all bonds at every site.
Here, we already used the fact that the first-order term vanishes, which can be seen using integration by parts.

If we assume that the total magnetic moment at a specific site is fixed,
the quantity $\M(\r)^2$ is a spatial constant that can be ignored. <!--TODO: justification?-->
We describe the $\M = M_s \m$ where $\m$ is the unit vector in magnetization direction and $M_s$ is the saturation magnetization.
What is left is evaluating the sum over bonds for the specific crystal structure.
For a cubic system, we find the exchange energy
$$
	E_\mathrm{ex} = \int d^3r A \left(\partial_i \m(\r) \cdot \partial_i \m(\r)\right)
$$
with $A = JM_s^2/(2a)$ for a simple cubic lattice with only nearest-neighbor interaction
and lattice constant $a$. <!--TODO: A is missing a factor-->
The sum over repeated indices is implied.

For DMI we apply the analogous reasoning,
with the important distinction that the DMI vector
is a function of the bond vector $\vec{D}_{mn} \to \vec{D}(\nnvec)$.
We use this to define the DMI tensor $\tilde{D}_{ij} = D_i(\hat{e}_j)$ and write
$$\begin{aligned}
	\sum_{\langle mn\rangle} \vec{D}_{mn}\cdot(\S_m\times\S_n)
		&\propto \frac12 \sum_{n} \sum_{\nnvec}
			\epsilon_{ijk} D_i(\nnvec) M_j(\R_n) M_k(\R_n + \nnvec) \\
	&= \frac{1}{2V} \int d^3r \sum_{\nnvec}
		\epsilon_{ijk} \tilde{D}_{il}(\nnvec) M_j(\r) \partial_l M_k(\r) + \O(\delta^2)
\end{aligned}$$
where now the first order is leading.
The $0$^th^ order term vanishes with $\S\times\S$.
We define the Lifshitz invariants
$$
	w_{ij} = \epsilon_{ikl} m_i \partial_j m_l \;.
$$
The DMI Energy can then be compactly written as
$$
	E_\mathrm{DMI} = \int d^3r D_{ij} w_{ij}
$$
where $D_{ij} = M_s^2\tilde{D}_{ij}$. <!--TODO: D is missing a factor-->
Depending on the form of the tensor, we obtain different types of DMI.
If the DMI vector is parallel to the bond vector,
the $D_{ij} = D\delta_{ij}$ gives a *Bloch-type DMI*
$$
    E_\mathrm{Bloch}
        = \int d^3r D \tr\{w\}
        = \int d^3r D \m \cdot (\nabla \times \m) \;,
$$
where $D$ is now just a constant number.
This is the most symmetric type of DMI since it only breaks inversion symmetry,
but not rotational symmetry.
The sign of $D$ determines the chirality.

If we allow the DMI vector to point in a different direction than the bond vector,
we need another vector to disambiguate the direction.
Assuming this additional symmetry-breaking direction is independent of the bond vector,
we may write $D_{ij} = D\epsilon_{ijk} d_k$,
with some anisotropy axis $\hat{d}$.
The result is called *Néel-type DMI*
$$
    E_\text{Néel}
        = \int d^3r \, D \epsilon_{ijk} w_{ij} d_k
        = \int d^3r \, D \left( (\m\cdot\nabla)(\hat{d}\cdot\m) - (\m\cdot\hat{d})(\nabla\cdot\m) \right)
$$
Bulk chiral magnets generally have Bloch-type DMI,
because it has a higher symmetry.
In the presence of additional symmetry breaking, such as at surfaces,
an additional Néel-type coupling is present, often also called interfacial DMI.
We will, for the most part, only consider the effects of Bloch-type DMI.


## The minimal micromagnetic model for bulk chiral magnets {#sec:minimal-micromagnetic-model}

Much of the physics of bulk chiral magnets, such as the B20 compounds,
turns out to be surprisingly well captured in a rather simple model.
Uniaxial anisotropy acts as a mechanism to stabilize a skyrmion phase as a magnetic ground state.
In real bulk chiral magnets the skyrmion phase is often stabilized by thermal fluctuations instead\cn.
In general many stabilization mechanisms have been discovered, such as cubic anisotropy, \dots\cn.
However, in practice, it turns out that many statements are independent of the stabilization mechanism.

We have established so far the micromagnetic form of exchange interaction and DMI.
Here we add another term for the Zeeman energy in an external magnetic field $H$,
and a uniaxial anisotropy $K$ with an anisotropy axis $\e_a$.
$$
    \ed = A(\partial_i\m)^2 + D\m\cdot(\nabla\times\m) - \mathcal{K} (\e_a\cdot\m)^2 - \mu_0 M_s \vec{H}\cdot\m
$$ {#eq:minimal-micromagnetic-model}
In the presence of a surface, minimizing the above energy functional,
implies the non-trivial boundary condition
$$
	\left[A (\s\cdot\nabla)\m - D(s\times\m)\right]_{\partial \mathcal{V}} = 0 \;,
$$ {#eq:chiral-magnet-boundary-conditions}
where $\s$ is the unit vector normal to the surface.
It contains contributions from both the magnetization itself and its derivative (Robin boundary condition).
This leads to interesting surface effects which we explore in detail in [@sec:surface-twists].

As we have hinted at before the competition between exchange interaction $A$ and DMI $D$
defines a characteristic length scale.
When inserting a periodic ansatz, such as the helical state
$\m \propto \cos(Q z) \x + \sin(Qz) \y$ with a wavelength $\lambda = 2\pi/Q$,
one finds that the energy is minimized by $Q = 2A/D$.
The energy density is on the order of $D^2/(2A)$.
We can use these natural scales to define a convenient unit system,
that effectively reduces the number of free parameters of the model.
We make the substitution $\r = \frac{2A}{D}\tilde{\r}$, $\nabla = \frac{D}{2A}\tilde{\nabla}$
and find
$$
    \tilde{\ed} = \frac{\ed}{\frac{D^2}{2A}} = \frac12(\tilde{\partial}_i\m)^2 + \m\cdot(\tilde{\nabla}\times\m)
		- \kappa (\e_a\cdot\m)^2 - \h\cdot\m
$$
where $\kappa = \mathcal{K}/\frac{D^2}{2A}$ and $\h = \mu_0 M_s \vec{H}/\frac{D^2}{2A}$,
are now the only free parameters left.
Additionally, there is the "hidden" parameter $2A/D$.
In the following, we drop the $\tilde{}$ on the gradients for convenience
and have it understood that whenever we work in the dimensionless model,
length scales are measured in $2A/D$.

The phase diagram as a function of $\kappa$ and $\h$ has been explored in depth
[@Butenko_2010;@Wilson_2014;@G_ng_rd__2016;@Rowland_2016].
Easy-plane anisotropy ($\kappa < 0$) favors a conical state,
while easy-axis anisotropy ($\kappa > 0$) can stabilize a helical, conical, or skyrmion lattice phase,
depending on the parameters.
For every value of $\kappa$ there is a critical field $h_c$ above which
the ground state is uniformly polarized along the direction of the applied magnetic field.
We will take a closer look at some of these phases in the following.

<!--TODO: phase diagram figure-->

### Conical phase
In the case $\kappa = 0$, the model has only the applied magnetic field as a free parameter.
Since the remaining terms are invariant under combined rotations or real space and spin space,
the magnetic field direction is arbitrary.
Lets say $\h = h \e_z$.
It turns out that the ground state of this model can be captured with the ansatz
$$
	\m = \begin{pmatrix} \sin\theta \cos(Qz) \\ \sin\theta \sin(Qz) \\ \cos\theta \end{pmatrix}
$$
Inserting this ansatz into the model, we obtain the energy density
$$
	\ed = \left(\frac12 Q^2 - Q\right) \sin^2\theta - h \cos\theta \;.
$$
Clearly, the energy is minimal for $Q = 1$ since this is how we defined the unit system.
Minimizing the energy with respect to $\theta$, it turns out that there is a phase transition
at $h_c = 1$ where the second order of $\ed$ in $\theta$ vanishes.
The $h > 1$ phase we call the *field polarized* phase and $h < 1$ the conical phase since there we have a finite cone angle
$$
	\theta = \begin{dcases}
		\arccos h & \text{if}~h < 1 \\
		0 & \text{if}~h \geq 1 \;.
	\end{dcases}
$$
In dimensionful quantities the critical field for the conical-polarized transition is
$$
	H_c = \frac{D^2}{2A\mu_0M_s} \;.
$$

<div id="fig:helix_cone">
![](figures/helix_3d.png){width=40% #fig:helix_cone_a_hel}
![](figures/cone_3d.png){width=40% #fig:helix_cone_b_con}

<!--TODO: redo figures with mumax color scheme.-->
3D representation of the magnetization in the conical state conical state
with (a) $\theta = \frac{\pi}{2}$ (Helix) and (b) $\theta = \frac{\pi}{4}$.
</div>

### Skyrmion phase
Skyrmions are topologically non-trivial excitation of the non-linear sigma model [@Skyrme_1962].
Magnetic skyrmions have been predicted a long time ago [@Bogdanov1989],
but have more recently been discovered in chiral magnets [@Muhlbauer_2009].
To be more precise, magnetic skyrmions are two-dimensional skyrmions in a plane,
in bulk chiral magnets the one perpendicular to the applied magnetic field.

The topological nature of an isolated magnetic texture manifests in the fact
that assuming the magnetization is continuous everywhere and becomes continuous far away from the texture
the integral
$$
    \frac{1}{4\pi}\int \m \cdot (\partial_x\m\times\partial_y\m) \;dx\,dy = N
$$
must necessarily be an integer.
$N$ is called the winding number and if $N = -1$ the texture is classified as a skyrmion.

For topological classification to be well-defined the magnetic texture needs to be localized,
therefore the magnetization approaches a homogeneous background magnetization within a typical length scale $R_s$,
which we may identify as the skyrmion radius.
To understand what determines this radius in a stable state look at the energy functional in two-dimensions
$$
    \tilde{E}_m = \int \left(\frac{1}{2}(\partial_i \m)^2
        + \m \cdot (\nabla \times \m)
        - \kappa (\e_a \cdot \m)
        - \h \cdot \m \right) \;dx\,dy
$$
and rescale the coordinate $\r \to \r/R_s$ after which the energy takes the form
$$
    \tilde{E}_m = \tilde{E}_\mathrm{ex} + \tilde{E}_\mathrm{DMI} R_s + (\tilde{E}_\mathrm{a} + \tilde{E}_\mathrm{Z}) R_s^2 \;,
$$
with some coefficients $\tilde{E}_i$ which depend on the exact skyrmion profile.
The effect of DMI is to introduce a linear term, shifting the energy minimum from $0$ to a finite value.
Thus DMI stabilizes finite-size skyrmions,
in the sense that in the absence of any other mechanism for skyrmion annihilation such as surfaces or defects,
there is no continuous path in configuration space that connects the skyrmion to the homogeneously polarized state.

Of course, this is different from the question of the ground state,
i.e. which field configuration has the lowest energy.
If the creation of a single skyrmion is energetically favorable,
then many skyrmions are even more favorable and they form a lattice,
typically hexagonal, but square lattices have also been observed\cn.
Like every periodic function, the magnetization describing the skyrmion lattice
can be written as a Fourier series
$$
    \m(\r) = \sum_{\G} a_{\G} \big(\e_{\G} \sin(\G\cdot\r) + \z \cos(\G\cdot\r) \big) \;,
$$ {#eq:skyrmion-lattice-ansatz}
where $\G$ is a reciprocal lattice vector of the two-dimensional skyrmion lattice
and we have used the symmetries $m_{1/2}(-\r) = -m_{1/2}(\r)$ and $m_3(-\r) = m_3(\r)$ to combine the $\G$ and $-\G$ contributions.
<!--TODO: justify symmetries-->
$a_{\q}$ is the amplitude of the respective Fourier component and $\e_{\q}$ a polarization vector.

As long as we do not introduce in-plane anisotropy,
symmetry demands that $a_{\q}$ must be the same for all $\q$ with the same magnitude $|\q|$.
The polarization vector we assume to be in-plane and is characterized by the angle $\chi$ to the $\q$ vector
$$
	\e_{\G} = \hat{\G} \cos\chi + \z\times\hat{\G} \sin\chi \;,
$$
where $\hat{\G} = \G/|\G|$ is the unit vector in $\G$ direction.
The parameter $\chi$ is called the *skyrmion helicity*.
In general, the helicity could be different for each reciprocal lattice vector $\chi_{\G}$,
but in this work, we will only be interested in the helicity of smallest non-trivial $\G$-vectors,
the first "ring" of the hexagonal reciprocal lattice around the $\Gamma$-point.
This ring is characterized by $|\G| = Q_\mathrm{SkL} = 2\pi/a_\mathrm{SkL}$,
where $Q_\mathrm{SkL}$ and $a_\mathrm{SkL}$ are the lattice constants of the reciprocal and real space lattices respectively.
If we restrict the summation in [@eq:skyrmion-lattice-ansatz] only to this first ring,
a configuration known as *triple-$\q$-state*,
and insert this ansatz into the DMI energy we obtain the helicity dependence
$$
	\tilde{E}_\mathrm{DMI}^\mathrm{Bloch} \propto \sin\chi\,, \quad
	\tilde{E}_\mathrm{DMI}^\mathrm{Néel} \propto \cos\chi \;.
$$
For Bloch-type DMI the energy minimum is localized at a helicity of $\pm\pi/2$, depending on the sign of $D$,
and the corresponding configuration is known as *Bloch skyrmions*.
For Néel-type DMI on the other hand, the minimum is at $0$ or $\pi$, which are called *Néel skyrmions*.
Lattices of Bloch and Néel skyrmions are shown in [@fig:bloch_skyrmion_lattice;@fig:neel_skyrmion_lattice]

![Bloch-type skyrmion lattice](./figures/bloch_skyrmion_lattice.png){#fig:bloch_skyrmion_lattice width=95%}

![Néel-type skyrmion lattice](figures/neel_skyrmion_lattice.png){#fig:neel_skyrmion_lattice width=95%}

Concerning the skyrmion lattice constant,
although for the triple-$\q$ state, the energy is minimal for $Q_\mathrm{SkL} = 1$ in natural units, meaning it is equal to the pitch in the helical state,
with the inclusion of higher harmonics this changes.
$Q_\mathrm{SkL}$ is in general a function of $h$ and $\kappa$.

<!--TODO: maybe plot showing $\kappa$ dependence-->
