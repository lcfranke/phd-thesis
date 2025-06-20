# Magnetoelastic effects on chiral surface twists {#sec:surface-twists}

One of the many interesting features of the chiral magnets is the fact
that as a result of uncompensated DMI at the surface,
the magnetization follows nontrivial boundary conditions ([@eq:chiral-magnet-boundary-conditions]).
To accommodate these boundary conditions,
various magnetic textures show an effect called surface twist.
Even in the field-polarized phase, this surface twist appears
as the magnetization is tilted away from the magnetic field axis close to the surface [@Rybakov_2013;@Aqeel_2021].
The chiral surface twist can also affect the stability of other magnetic textures [@Meynell_2014;@Leonov_2016]
and can be used as a mechanism for the creation of [@Mueller_2016].
In [@sec:surface-twist-in-the-field-polarized-and-helical-state]
we show how the magnetization profile at the surface is affected by magnetoelastic coupling.

Skyrmions also show a surface twist in the helicity [@Zhang_2018],
if the magnetic field, and consequently the skyrmion axis, is parallel to the surface normal.
We present a simple analytical model of this effect in [@sec:skyrmion-surface-twist]
which is in close agreement with micromagnetic simulations.
Interestingly, this clear prediction of the well-established and usually accurate minimal micromagnetic model,
is in harsh disagreement with experimental results [@Zhang_2018;@Schneider_2018].
We look at the effect of magnetoelastic coupling on the surface twist in [@sec:skyrmion-surface-twist]
as a possible explanation.
However, it turns out that the effect is far too small to explain experimental observations.
Even worse, more recent experiments on a field-cooled meta-stable skyrmion lattice,
show that at low temperatures the length scale of the surface twist
converges towards the theoretically predicted value [@Tan_2024].
We explore several other explanations, but overall this remains an open question.


## Surface twist in the field polarized and helical state

As discussed in [@sec:minimal-micromagnetic-model] the phase diagram of bulk chiral magnets
contains a helical phase at low magnetic fields and a field-polarized phase at strong magnetic fields.
Since uniaxial anisotropy is not necessary to discuss these phases we neglect it ($\kappa = 0$)
and consider the energy
$$
    \tilde{\ed}_m = \frac12(\partial_i\m)^2 + \m\cdot(\nabla\times\m) - \h\cdot\m \;.
$$
The bulk ground state depends on $h = |\h|$.
For $h = 0$, we have a helical state.
At finite $h$ this induces a conical state with a cone angle depending on $h$.
For $h > 1$, we have a fully polarized state.

Let the surface normal be in $z$-direction with the normal vector $\s \parallel \z$.
An external magnetic field is applied parallel to the surface in the $x$-direction $h \x$. 
We make an ansatz that is a modification of the bulk conical state,
with an additional twist by an angle $\psi$ around the surface normal,
that will depend on the distance to the surface
$$
	\m = R_z(\psi(z)) R_x(Q x) R_z(\theta(z)) \x
		= \begin{pmatrix}
			\cos\theta \cos\psi - \cos Qx \sin\theta \sin\psi \\
			\cos\theta \sin\psi + \cos Qx \sin\theta \cos\psi \\
			\sin Qx \sin\theta \\
		\end{pmatrix}
$$
In general, the cone angle may also change close to the surface,
as indicated by the argument $z$.
Inserting this ansatz into the energy
and integrating over the $x$ direction we can derive the effective one-dimensional theory,
given by the energy functional
$$
	E_m = \int_0^\infty dz \left( \frac12 (\theta')^2
		+ \frac18(3+\cos2\theta) \psi' (\psi' - 2)
		+ \mathcal{V}(\theta, \psi) \right) \;,
$$
where we defined the effective potential $\mathcal{V}$ for the cone and twist angles
$$
	\mathcal{V}(\theta, \psi) = \frac12 \left( \sin^2\theta - \cos\psi(1 + 2h\cos\theta - \cos2\theta)\right)
$$
TODO: validity of approximation: if $h$ is small, then $\theta \approx \pi/2$ and the $\psi$ dependent term vanishes, same for large $h > h_c$.
	However, if $h \lesssim h_c$ the twist angle will influence the cone angle and vice versa
Thus analytical solutions are only possible for the polarized state ($h\geq1$) and the helix ($h=0$).


The resulting equations of motion are in general not analytically solvable.
We can obtain solvable equations,
if we assume that the cone angle $\theta$ is not influenced by the surface twist
and just set $\theta$ to its bulk value
$$
	\theta = \begin{dcases}
		\arccos h & \text{if}~h < 1 \\
		0 & \text{if}~h \geq 1 \;.
	\end{dcases}
$$
Using this assumption, we obtain as the equation of state for the twist angle $\psi$ the well-known *sine-Gordon equation*
and Neumann boundary condition
$$
    \psi'' = \frac{1}{L^2(h)} \sin\psi \,
	\qquad \psi'(0) = \begin{dcases}
		-\frac12 (1+h^2) & \text{if}~h < 1 \\
		-1 & \text{if}~h \geq 1
	\end{dcases}
$$
where we defined
$$
	L(h) = \begin{dcases}
		\sqrt{\frac{1+h^2}{2}} & \text{if}~h \ll 1 \\
		\frac{1}{\sqrt{h}} & \text{if}~h\geq1 \;.
	\end{dcases}
$$
In both cases we apply the additional condition $\psi(z\to\infty) = 0$,
requiring that the magnetization approaches its bulk state far away from the surface.
The solution of the sine-Gordon equation under these conditions is unique
and given by
$$
    \psi(z) = 4\arctan\left( e^{-\frac{z-z_0(h)}{L(h)}} \right)
$$ {#eq:sine-gordon-equation-soliton-solution}
which is parametrized by only two numbers,
both of which depend on the external magnetic field:
The shift in $z$ direction
$$
	z_0(h) = - L(h) \acosh\left\{\begin{aligned}
		&\frac{2}{L^3(h)} & \text{if}~h \ll 1 \\
		&\frac{2}{L(h)} & \text{if}~h\geq1
	\end{aligned}\right\}
$$
and $L(h)$ which turns out to be the length scale of the surface twist.
Thus the length scale of the surface twist depends strongly on the applied magnetic field.

![TODO: add coordinate axes. Magnetization profile of the surface twist in the field polarized phase. The surface is are $z = 0$,
  the magnetic field is applied in $x$ direction, at the surface the magnetization twists out of the magnetic field axis and has a finite $y$-component.](figures/fp_surface_twist_3d.png)

<!--* TODO: maybe cite Marias thesis?-->

<!--
   -* cite: Butenko et al. 2010?
   -    * no this should be cited in the magnetic phase diagram section
   -->

### Magnetoelastic effect on the surface twist in the field polarized phase
In the conical phase, the non-trivial boundary conditions for the displacement field do not allow us to easily integrate out strain.
However, in the polarized phase, the problem becomes effectively one-dimensional,
since there is no modulation to the surface, and all $x$ and $y$ derivatives have to vanish by symmetry.
In this one-dimensional problem, the boundary conditions are trivially fulfilled,
and this makes reasoning about this problem much easier.
We therefore concentrate on the field polarized phase from now on
$$
	\m = \begin{pmatrix} \cos\psi \\ \sin\psi \\ 0 \\ \end{pmatrix}
$$
where the only degree of freedom left is the twisting angle $\psi(z)$.
We investigate the effect of magnetostriction on the chiral surface twist.
The energy density including the elastic degrees of freedom is then
$$
	\tilde{\ed} = \tilde{\ed}_m + \strain_{ij} \lambda_{ijkl} m_k m_l
		+ \frac12 \strain_{ij} C_{ijkl} \strain_{kl}
$$
where the elastic constants and couplings are measured in the magnetic energy scale
$\lambda \to \lambda/\frac{D^2}{2A}$ and $C \to C/\frac{D^2}{2A}$,
to maintain the dimensionless units. <!--TODO: maybe write with tilde for clarity?-->
We will assume here that both $C$ and $\lambda$ tensor have the form corresponding to point group 23,
and that $m^2 = 1$ such that $\lambda$ can be written as in [@eq:chiral-me-coupling-tensor-unit-magnetization],
in the principal coordinates of the crystal lattice.
However, here we have to consider the relative orientation of the crystal structure to the surface and magnetic field.
To stay in the previously used convention of the surface normal vector $\s$ pointing in $z$-direction
and the external magnetic field $\h$ pointing in the $x$-direction,
we rotate the elastic tensors.

Let $C$ and $\lambda$ be the elastic tensors in the principle coordinates of the lattice,
which in the cubic crystal system is orthogonal.
The rotation matrix $R(\alpha, \beta, \gamma) \equiv R_z(\alpha)R_x(\beta)R_z(\gamma)$
connects the vectors $\s$ and $\h$ with the lattice directions $[001]$ and $[100]$
such that $\s = R \e_{[001]}$ and $\h/h = R \e_{[100]}$ using the Euler angles $\alpha$, $\beta$ and $\gamma$.
To transform the elastic tensors into the coordinate system,
where $\s$ and $\h$ point into the desired direction we apply the inverse rotation,
$$
	C'_{i_1j_1k_1l_1} = R^T_{i_1i_2} R^T_{j_1j_2} R^T_{k_1k_2} R^T_{l_1l_2} C_{i_2j_2k_2l_2} \;.
$$
Since the general expressions get unwieldy quickly, we concentrate on the high symmetry directions.

To derive the effective theory governing the surface twist we integrate out strain.
We do this separately for the homogeneous strain components $E_{ij}$,
which only depend on the bulk state where $\psi = 0$.
The homogeneous strain is then calculated in analogy to [@sec:chiral-magnetostriction], with rotated tensors.
Because of the symmetry of the problem, the remaining inhomogeneous strain, and thus the displacement field,
can only depend on the $z$-coordinate.
Using this assumption and the boundary condition that in the bulk $\u$ has to vanish,
we derive the strain profile at the surface.

As an example for a $[001]$ surface with an external magnetic field in $[100]$ direction,
$R$ is a unit matrix and evaluating the proper tensor contractions
we find that the only non-vanishing, inhomogeneous strain component is given by
$$
	\partial_z u_3 = - \frac{2\lambda_{12}}{C_{11}} \sin^2\psi \;.
$$
Note that for this orientation the surface strain is purely determined by the chiral coupling $\lambda_{12}$.
If we reinsert this into the energy functional and derive
the equation of state for the twisting angle $\psi$
using the ansatz $\m = (\cos\psi, \sin\psi, 0)$.
$$
    \psi'' = h \sin\psi + \frac{\lambda_{11}^2 + 3\lambda_{12}^2}{C_{11}-C_{12}} \sin 2\psi + \frac{\lambda_{12}^2}{C_{11}} \sin 4\psi
$$
where the $\sin2\psi$ term represents an effective uniaxial anisotropy from the homogeneous distortion,
caused by the polarized ground state, and the $\sin4\psi$ term represents a cubic anisotropy inherited from the lattice.

It is also important to check how the critical field changes under the inclusion of magnetostriction
since we need to make sure that the uniform magnetization which we assumed is the true bulk ground state.
This can be done by inserting the ansatz for the magnetization in the conical state and expanding in the cone angle $\theta$,
effectively deriving a Landau functional for the conical-polarized transition.
Still in the $\s \parallel [001]$ and $\h \parallel [100]$ orientation,
the critical field $h_c$ which makes the quadratic term vanish is
$$
	h_c = 1 - \frac{2\lambda_{11}^2}{C_{11} - C_{12}} - \frac{6\lambda_{12}^2}{C_{11} - C_{12}} + \frac{4\lambda_{44}}{C_{44}} \;.
$$
For an isotropic lattice $C_{11} - C_{12} = 2C_{44}$
and coupling $\lambda_{11} = 2\lambda_{44}$, $\lambda_{12} = 0$ the magnetostriction contribution vanishes,
showing that the effect is one of lattice anisotropy.

After multiplying the equation of state with $\psi'$, integrating over $z$
and eliminating the integration constant by enforcing the constraint $\psi'(z\to\infty) = \psi(z\to\infty) = 0$
we obtain the first-order equation
$$
    \psi' = \sqrt{2\mathcal{V}(\psi)} = \sqrt{2h (1 - \cos\psi) + 2\mathcal{V}_\mathrm{me}(\psi)}
$$ {#eq:first-order-fp-surface-twist-equation}
where the magnetoelastic contribution to the effective potential is given by
\def\meL{\mathfrak{L}}
$$
	\mathcal{V}_\mathrm{me}(\psi) = \meL_u (1-\cos2\psi) + \meL_c (1 - \cos4\psi) \;.
$$
The boundary conditions are unmodified $\psi'(0) = -1$.
The coefficients $\meL_u$ and $\meL_c$ depend on the crystallographic orientation.
For selected lattice orientations the uniaxial anisotropy is given by
$$
	\meL_u = \begin{dcases}
		\frac{\lambda_{11}^2 + 3\lambda_{12}^2}{2(C_{11} - C_{12})} & \s \parallel [001], \h \parallel [100] \\
		\frac13 \left(\frac{\lambda_{11}^2 + 3\lambda_{12}^2}{2(C_{11} - C_{12})} + \frac{2\lambda_{44}^2}{C_{44}}\right) & \s \parallel [111], \h \parallel [1\bar{1}0] \;,
	\end{dcases}
$$
and the cubic anisotropy by
$$
	\meL_c = \begin{dcases}
		\frac{\lambda_{12}^2}{4C_{11}} & \s \parallel [001], \h \parallel [100] \\
		0 & \s \parallel [111], \h \parallel [1\bar{1}0] \\
	\end{dcases}
$$
Integrating [@eq:first-order-fp-surface-twist-equation] exactly is in general not possible.
However, we can find numerical solutions, such as the ones shown in [@fig:fp-twist-profile].
As long as the elastic coupling is not too large the profile is still approximately exponential,
with a characteristic length scale $L_\mathrm{tw}$ that gets smaller with increased coupling.
The length scale can be determined by a fit of $\psi \sim e^{-z/L_\mathrm{tw}}$,
and the result is also shown in [@fig:fp-twist-profile] as a function of the couplings
and for different values of the applied field $h$.

![Numerically determined profile of the chiral surface twist in the field polarized phase for different values of the magnetoelastic couplings (left),
  and length scale of the twist $L_\mathrm{tw}$, determined by exponential fit as a function of the couplings.](figures/fp_surface_twist_profile_s001_h010.pdf){#fig:fp-twist-profile width=99%}

<!--TODO: add comparison with simulation-->


## Skyrmion surface twist

The skyrmion surface twist is a phenomenon that appears when the skyrmion axis is along the surface normal vector.
Here, the boundary conditions force a twist in the skyrmion helicity,
which is typically Bloch type in the bulk, towards a mixed Bloch-Néel state.
Since helicity characterizes an in-plane magnetization angle,
the twist angle of the skyrmion surface twist does not directly depend on the out-of-plane applied magnetic field,
but instead is determined only by intrinsic material parameters.
<!--
   -In fact, we will show shortly that in the minimal analytical model,
   -only one parameter $Q = D/2A$ characterizes the twist.
   -->

<!--TODO: 3D figure-->

![Helicity profile from X-ray scattering experiments in \ch{Cu_2OSeO_3}
  and theoretical predictions from micromagnetic simulations [@Zhang_2018].
  In the theoretical model, the skyrmions twist has a length scale of $L_\text{th} = 5.4\inu{nm}$.
  Experimentally, a length scale of $L_\text{exp} = 62.5\inu{nm}$ was observed.](figures/zhang_et_al_helicity_plot.pdf){width=80% #fig:helicity-profile-experiment}


### Minimal analytical model
At first we need to understand that prediction of the purely magnetic model.
For this we consider the skyrmions lattice phase of the model
$$
    \tilde{\ed}_m = \frac12(\partial_i\m)^2 + \m\cdot(\nabla\times\m) - \kappa m_z^2 - h m_z \;,
$$
with a surface in the $x$-$y$-plane.
The magnetic field, anisotropy axis and surface normal are thus all aligned along the $z$-direction,
$\s \parallel \h \parallel \e_a \parallel \z$.
The lattice of skyrmion tubes, which orients along the same axis, is periodic in the $x$-$y$-plane
and may be represented as a Fourier series
$$
    \m(\r) = \sum_{\G} a_{\G} \big((\hat{\G} \cos\chi(z)
		+ \z\times\hat{\G} \sin\chi(z)) \sin(\G\cdot\r) + \z \cos(\G\cdot\r) \big) \;,
$$ {#eq:triple-q-state}
where $\G$ is a vector of the reciprocal lattice of the two-dimensional, hexagonal skyrmion crystal
and $\hat{\G} = \G/|\G|$ is the corresponding unit vector.
The $z$-dependent angle $\chi$ is the skyrmion helicity.
Since $\chi$ describes an angle in the $x$-$y$-plane,
it does not appear in anisotropy and magnetic field terms,
which only couple to out-of-plane degrees of freedom.
Hence, the helicity is unaffected by the parameters $\kappa$ and $h$.

In the above ansatz, we have made already a strong assumption: $\chi$ is the same for all $\q$.
In general, this would not be valid, however,
we are mainly interested in a model that reproduces the length scale of the surface twist.
The longest length scale will be determined by the smallest $\G$ vectors,
therefore we argue that the long-range physics will be captured by modeling the skyrmion lattice
as the so-called triple-$\q$-state,
where we only consider reciprocal lattice vectors with $|\G| = Q_\mathrm{SkL}$ which $Q_\mathrm{SkL}$
is the reciprocal lattice constant.
Thus the sum only goes over
$$
	\hat{\G} \in \left\{ \begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix},
		\begin{pmatrix} -\frac12 \\ \frac{\sqrt{3}}{2} \\ 0 \end{pmatrix},
		\begin{pmatrix} -\frac12 \\ -\frac{\sqrt{3}}{2} \\ 0 \end{pmatrix}\right\}
$$
and the $\Gamma$-point, representing a uniform magnetization contribution.
By symmetry the amplitude $a_{\G} = a$ is then independent of $\G$.
Inserting the triple-$\q$-ansatz into the minimal model and executing the integral over $x$ and $y$,
we arrive at an effective one-dimensional theory for $\chi$,
$$
    \tilde{E}_m = \frac{3a^2}2 \int dz \left(
		\frac12(\partial_z\chi)^2 + Q_\mathrm{SkL}^2 + \partial_z\chi - 2Q_\mathrm{SkL}\sin\chi\right)
			+ \mathrm{const.} \;,
$$ {#eq:effective-1d-helicity-energy}
In the bulk of the chiral magnetic we have translational invariance in $z$-direction.
Thus the bulk helicity $\chi_0$ is simply given by the minimum of the $\sin$-potential, $\chi_0 = \pi/2$.
We assume that the skyrmion lattice periodicity is determined by bulk properites
and minimizing the above energy for $\chi = \chi_0$ yields $Q_\mathrm{SkL} = 1$,
in other words the periodicity of the triple-$q$-state is the same at the helix period.
We have learned in [@sec:minimal-micromagnetic-model] that this is in general not true,
since $Q_\mathrm{SkL}$ actually depends on the parameters $\kappa$ and $h$.
The simplification is an artifact of the triple-$q$-state approximation.

The equation of state for $\chi$ is the familiar sine-Gordon equation
$$
    \chi'' = 2 \sin(\chi-\chi_0)
$$ {#eq:helicity-sine-gordon}
where $\chi_0 = \pi/2$ is the bulk helicity, which for our model is Bloch-type.
The boundary condition [@eq:chiral-magnet-boundary-conditions] evaluates to $\chi'(0) = -1$
and of course we impost the condition that far away from the surface the helicity approaches the bulk value.
The solution is thus in analogy which [@eq:sine-gordon-equation-soliton-solution]
$$
    \chi(z) - \chi_0 = 4\arctan\left( e^{-\sqrt{2}(z-z_0)} \right) \;.
$$
We can read off the length scale of the skyrmion surface twist.
Converting back from our natural units, we obtain
$$
	L_\text{twist} = \frac{1}{\sqrt{2}} \frac{2A}{D} \;.
$$
In this simplified model the twist length depends only on the ratio of exchange interaction and DMI,
similar to the magnetic modulation length $\lambda = \frac{4\pi}A/D$.
The prediction of the minimal model is thus that the skyrmion surface twist
has a length scale of $L_\text{twist} = \frac{\lambda}{\sqrt{2}2\pi}$.
This is lower than the estimate that one would get from dimensional analysis, $2A/D$,
which is commonly found in the literature [@Zhang_2018;@van_der_Laan_2021],
by a factor of $1/\sqrt{2}$.
This makes the discrepancy between theory and experiment even more striking,
since the experimental value is several times larger than the theoretical estimate.

In the bulk chiral magnet \ch{Cu_2OSeO_3} the magnetic modulation length is approximately $\lambda = 62\inu{nm}$ [@Adams_2012;@Zhang_2018].
The prediction of the minimal model is thus $L_\mathrm{twist} \approx 7\inu{nm}$,
which agrees well with micromagnetic modeling [@Zhang_2018].
However, experimental observation of the twist length in the stable skyrmion lattice phase
using depth-dependent circular dichroic resonant elastic x-ray scattering
are in the range of $50 - 60\inu{nm}$ [@Zhang_2018;@Tan_2024].
The reason for this strong discrepancy is unknown, which motivates us
to explore the effect of extending the model with magnetoelastic coupling on the surface twist.

<!--TODO: comparison to [@Schneider_2018]?-->

### Estimation of the bulk helicity length scale
If we are only interested in the length scale of changes in the helicity,
in the above example $\sqrt{2}$, it is interesting to note
that this scale was already encoded in the equation of state [@eq:helicity-sine-gordon],
which is valid everywhere in the bulk, not just close to the surface.
The surface merely acts as a perturbation,
that forces the helicity to deviate from the bulk values to fulfill the boundary conditions.
The range of this perturbation was dictated by bulk physics.

Practically, it is therefore not necessary to solve [@eq:helicity-sine-gordon] exactly,
to extract the relevant length scale as will be shown below.
Instead, we can imagine an infinitesimal perturbation $\delta\chi$ of the helicity
$\chi(z) = \chi_0 + \delta\chi(z)$ somewhere along the skyrmion string in the bulk of the system
and ask how this perturbation decays along the string.

We can expand the energy [@eq:effective-1d-helicity-energy] in $\delta\chi$
to obtain
$$
    \tilde{E}_m \approx \frac12 \int dz \left((\partial_z\delta\chi)^2 - 2\delta\chi^2\right) \;.
$$
Since we are describing the helicity in the bulk, where translational invariance in $z$-direction holds,
we can simply Fourier transform and obtain
$$
    \tilde{E}_m = \frac12 \int dq \left(q^2 + 2\right) \delta\chi_q \delta\chi_{-q}
$$
So the correlation function
$$
    \langle \delta\chi_q \delta\chi_{-q} \rangle = \frac{1}{q^2 + 2}
$$
has a pole at $q = \pm i\sqrt2$,
which is exactly the prediction of the minimal model for the twist length in dimensionless units.

<!--TODO: magnetoelastic-->

<!--
   -This will come in handy when adding other energy terms to the above theory,
   -since now the influence on the length scale can be found by inserting the ansatz,
   -expanding in $\chi$ and Fourier-transforming said terms.
   -->

<!--
   -* integrate out phonons
   -* expand in $\delta\chi$
   -* find modified poled of the correlation function
   -->

### Effect of magnetostriction
Already in one of the original publications describing the long range surface reconstruction
of the skyrmion lattice [@Zhang_2018]
the magnetoelastic coupling is mentioned as a possible explanation.
The intuition behind it is that the skyrmion lattice state leads to a crystal lattice distortion,
which will be especially strong at the surface because of the skyrmion surface twist.
If the crystal lattice distortion favors a Néel-type skyrmion,
a self-consistent solution may show an enhancement of the surface twist.

To test this hypothesis we consider the effect of adding magnetostriction to the setup described above.
The full energy density is given by
$$
    \tilde{\ed} = \frac12(\partial_i\m)^2 + \m\cdot(\nabla\times\m) - \kappa m_z^2 - h m_z
		+ \strain_{ij} \lambda_{ijkl} m_k m_l + \frac12 \strain_{ij} C_{ijkl} \strain_{kl} \;.
$$
To solve this model in the skyrmion lattice state analytically is challenging
and promises only limited insight.
We therefore resolve to numerical methods for this particular problem.
The model was implemented as a finite element simulation of combined magnetic and elastic dynamics
with high damping.
The magnetic dynamics is given by the Landau-Lifshitz-Gilbert equation
$$
	\partial_t \m = \m \times \frac{\delta \ed}{\delta \m} + \alpha \m \times \partial_t\m
$$
where we have absorbed the gyromagnetic factor into the time coordinate.
The parameter $\alpha$ represents the strength of the Gilbert damping.
The elastic dynamics are given by the equation
$$
	\partial_t^2 \u = \frac{\delta \ed}{\delta \u} + \eta \partial_t\u
$$
where $\eta$ is the elastic damping, and the mass density was absorbed into the time coordinate.
The simulation was done with the FEniCS framework\cn.

The skyrmion lattice was modeled with a rectangular unit cell containing two skyrmions,
with periodic boundary conditions in $x$ and $y$ directions. 
In $z$-direction the simulation domain extended over a length on the order of the experimentally observed surface twist scale $L_z \sim 2\pi/Q_\mathrm{SkL}$.

The simulations where performed in two steps.
First the bulk ground state was found by applying Neumann boundary conditions on both sides of the domain,
simultaneously minimizing the energy as a function of $Q_{SkL}$ and $E_{ij}$.
The resulting values of these parameters where subsequently fixed for the second step of the simulation,
in which Robin boundary conditions [@eq:chiral-magnet-boundary-conditions] where applied to the $z = 0$ surface.
The system was then allowed to relax and the helicity was extracted using the projection on the triple-$q$-fourier components.
The length scale if the twist was determined by an exponential fit.

![Length scale of the skyrmion surface twist and skyrmion lattice constant as a function of magnetoelastic coupling parameters, determined using finite element simulations.
  The effect of isotropic coupling is to suppress the range of the surface twist, same as chiral coupling. The cubic anisotropic coupling can have a positive or negative effect, depdning on the sign of $\lambda_{11}-2\lambda{44}$.](figures/skyrmion_surface_twist_sim_results.pdf){#fig:magnetostriction-simulation-results}

The effect of magnetostriction on the surface twist depends on the values chosen for the coupling tensor.
For an isotropic coupling it holds $\lambda_{11}-2\lambda{44} = 0$ and $\lambda_{12} = 0$.
Therefore  is only a single coupling parameter.
It can bee seen in [@fig:magnetostriction-simulation-results],
that the effect of the isotropic magnetostriction is to suppress range of the surface twist.
At the same time $Q_\mathrm{SkL}$ is getting smaller, meaning that the skyrmion lattice is expanding slightly.
This effect can be attributed to uniaxial anisotropy, caused by the tetragonal distortion of the lattice,
which is known to have a small effect on $Q_\mathrm{SkL}$.

The effect of the chirality magnetoelastic coupling is stronger than the isotropic coupling,
but also lowers the length scale of the surface twist.

The only enhancement of the surface twist from magnetostriction
is caused by the anisotropic coupling $\lambda_{11}-2\lambda{44}$ being negative,
meaning that shear coupling $\lambda_{44}$ is stronger than normal coupling $\lambda_{11}$.
A similar effect can be found when lowering the shear stiffness $C_{44}$.
However, if $\lambda_{44}$ is increased above a certain threshold value
such that $\lambda_{44}/C_{44}$ is of order unity,
the strong cubic anisotropy destabilizes the skyrmion lattice
and the system transitions to a tilted polarized phase.
In the tilted polarized phase the magnetization is homogeneous
and tilted away from the magnetic field axis in $[001]$ direction,
because the cubic anisotropy favors the $[111]$ direction.

These results should be taken with a grain of salt,
since in the simulation a hexagonal symmetry is imposed on the skyrmion lattice
by setting the simulation domain to rectangular unit cell with a fixed aspect ratio,
while in general the cubic anisotropy is known to break the hexagonal symmetry of the skyrmion lattice\cn.

<!-- ### Effect of DMI-type elastic coupling -->

### Discussion
We have seen from the simulation that the effect of magnetoelastic coupling on the skyrmion surface twist is generally small,
when using realistic values of the coupling constants.
An enhancement of the length scale of the surface twist could be seen for large $\lambda_{44}$,
however, at large coupling the skyrmion lattice was destabilized by the induced cubic anisotropy,
such that a length scale comparable with exponential observations can not be reched this way.

Generally, a modification of the length scale of the surface twist $L_\mathrm{twist}$
is associated with a modification of the skyrmion lattice period $Q_\mathrm{SkL}$ of siliar relative size.
Thus a much large ratio $L_\mathrm{twist}*Q_\mathrm{SkL}$, such as was seen experimentally,
seems even further out of reach.
We therefore conclude that magnetoelastic is not the explanation for this effect.

More recent experiments performed by @Tan_2024 on the metastable skyrmion lattice at various temperatures,
show a strong dependence of the surface twist on temperature.
The large length scale that was observed earlier [@Zhang_2018] is only reproduced in the stable skyrmion phase at around $56\inu{K}$,
while for low temperatures the length scale approaches the prediction of the minimal model.
This is another contraction with the magnetoelastic hypothesis,
since the effect of magnetoelastic coupling is expected to be strongest for low temperature.
If we assume that the temperature dependence of the model parameters
is dominated by the temperature dependence of the saturation magnetization $M_s(T)$,
this follow immediately from the $M_s$ dependence of the various coupling parameters.
From dimensional analysis we can argue that $A \sim M_s^2$ and $D \sim M_s^2$,
which should scale like $M_s^2 \sim T_c - T$.
The magnetostiction however represents an anisotropy and thus on has to be more careful about the temperature dependence [@Callen_1966].
We assume $\lambda \sim (T_c - T)^{\frac32}$, $C$ does not depend on $M_s$.
Overall, the effect of magnetoelastic coupling is given by the energy scale
$$
	\frac{\lambda^2}{C}/\frac{D^2}{2A} \sim (T_c - T)^2 \;,
$$
thus the effect vanishes quickly when approaching the phase boundary to the paramagnetic phase.

A similar reasoning applies to DMI-type elastic coupling $\mu$,
but with the more strait forward temperature dependence $\mu \sim M_s^2 \sim (T_c - T)$.
A linear temperature scaling of an effect caused by DMI type magnetoelastic coupling was indeed seen in experiments [@Nomura_2019]
(also see [@sec:dmi-type-elastic-coupling]).
