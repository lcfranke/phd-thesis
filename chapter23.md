# Magnetoelastic effects on chiral surface twists {#sec:surface-twists}

One of the many interesting features of the chiral magnets is the fact
that as a result of uncompensated DMI at the surface,
the magnetization follows nontrivial boundary conditions ([@eq:chiral-magnet-boundary-conditions]).
To accommodate these boundary conditions,
various magnetic textures show an effect called surface twist.
Even in the field polarized phase this surface twist appears
as the magnetization is tilted away from the magnetic field axis close to the surface [@Rybakov_2013].
The chiral surface twist can also affect the stability of other magnetic textures [@Meynell_2014;@Leonov_2016]
and can be used as a mechanism for the creation of [@Mueller_2016].
In [@sec:surface-twist-in-the-field-polarized-and-helical-state]
we show how the magnetization profile at the surface is affected by magnetoelastic coupling.

Skyrmions also show a surface twist in the helicity [@Zhang_2018],
if the magnetic field, and consequently the skyrmion axis, is parallel to the surface normal.
We present a simple analytical model of this effect in [@sec:skyrmion-surface-twist]
which is close agreement with micromagnetic simulations.
Interestingly, this clear prediction of the well established and usually accurate minimal micromagnetic model,
is in harsh disagreement with experimental result [@Zhang_2018;@Schneider_2018].
We look at the effect of magnetoelastic coupling on the surface twist in [@sec:skyrmion-surface-twist]
as a possible explanation.
However, it turns out that the effect is far too small too explain experimental observations.
Even worse, more recent experiments on a field-cooled meta-stable skyrmion lattice,
show that at low temperatures the length scale of the surface twist
converges towards the theoretically predicted value [@Tan_2024].
We explore several other explanations, but overall this remains an open question.


## Surface twist in the field polarized and helical state

As discussed in [@sec:minimal-micromagnetic-model] the phase diagram of bulk chiral magnets,
contains a helical phase at low magnetic fields and a field polarized phase at strong magnetic fields.
Since uniaxial anisotropy is not necessary to discuss these phases we neglect it ($\kappa = 0$)
and consider the energy
$$
    \tilde{\ed}_m = \frac12(\partial_i\m)^2 + \m\cdot(\nabla\times\m) - \h\cdot\m \;.
$$
The bulk ground state depends on $h = |\h|$.
For $h = 0$ we have a helical state.
At finite $h$ this induces a conical state with a cone angle depending on $h$.
For $h > 1$ we have a fully polarized state.

Analytical solution only possible for helix ($h=0$) and polarized state ($h\geq1$).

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
In general the cone angle may also change close to the surface,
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
	however, if $h \lesssim h_c$ the twist angle will influence the cone angle and vise versa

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
$$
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
  the magnetic field is applied in $x$ direction, at the surface the magnetization twists out of the magnetic field axis and has a finits $y$-component.](figures/fp_surface_twist_3d.png)

* TODO: maybe cite marias thesis?

* cite: Butenko et al. 2010?
    * no this should be cited in the magnetic phase diagram section

### Magnetoelastic effect on the surface twist in the field polarized phase
In the conical phase the non-trivial boundary conditions for the displacement field do not allow us to easily integrate out strain.
However, in the polarized phase the problem becomes effectively one-dimensional,
since there is no modulation to the surface and all $x$ and $y$ derivatives have to vanish by symmetry.
In this one-dimensional problem the boundary conditions are trivially fulfilled,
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
in the principle coordinates of the crystal lattice.
However, here we have to consider the relative orientation of the crystal structure to the surface and magnetic field.
To stay in the previously used convention of the surface normal vector $\s$ pointing in $z$-direction
and the external magnetic field $\h$ pointing in the $x$-direction,
we rotate the elastic tensors.

Let $C$ and $\lambda$ be the elastic tensors in the principle coordinates of the lattice,
which in the cubic crystal system is orthogonal.
The rotation matrix $R(\alpha, \beta, \gamma) \equiv R_z(\alpha)R_x(\beta)R_z(\gamma)$
connects the vectors $\s$ and $\h$ with the lattice directions $[001]$ and $[100]$
such that $\s = R \e_{[001]}$ and $\h/h = R \e_{[100]}$ using the Euler angles $\alpha$, $\beta$ and $\gamma$.
In order to transform the elastic tensors into the coordinate system,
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

TODO: E?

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

It is also important to check how the critical field changes under inclusion of magnetostriction,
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

TODO: discuss effective potential
	- plot showing potential above at and below critical coupling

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
  and length scale of the twist $L_\mathrm{tw}$, determined by exponentrial fit as a fuction of the couplings.](figures/fp_surface_twist_profile_s001_h010.pdf){#fig:fp-twist-profile width=99%}

TODO: add comparison with simulation


## Skyrmion surface twist

The skyrmion surface twist is phenomenon that happens, when the skyrmion axis is along the surface normal vector.
Here, the boundary conditions force a twist in the skyrmion helicity,
which is typically Bloch type in the bulk, towards a mixed Bloch-Néel state.
Since the helicity characterizes an in-plane magnetization angle,
the twist angle of the skyrmion surface twist does not directly depend on the out-of-plane applied magnetic field,
but instead is determined only by intrinsic material parameters.
In fact, we will show shortly that in the minimal analytical model,
only one parameter $Q = D/2A$ characterizes the twist.

TODO: move partially to beginning of chapter

TODO: 3D figure

![Helicity profile from X-ray scattering experiments in \ch{Cu_2OSeO_3}
  and theoretical predictions from micromagnetic simulations [@Zhang_2018].
  In the theoretical model the skyrmions twist has a length scale of $L_\text{th} = 5.4\in{nm}$.
  Experimentally, a length scale of $L_\text{exp} = 62.5\in{nm}$ was observed.](figures/zhang_et_al_helicity_plot.pdf){width=80% #fig:helicity-profile-experiment}


### Minimal analytical model

The uniaxial anisotropy will stabilize a skyrmion lattice in certain parts of the phase diagram,
together with the applied magnetic field.
Let $\s \parallel \h \parallel \e_a \parallel \z$.
$$
    \tilde{\ed}_m = \frac12(\partial_i\m)^2 + \m\cdot(\nabla\times\m) - \kappa m_z^2 - h m_z \;.
$$

The lattice of skyrmion tubes oriented along the $z$-direction is periodic in the $x$-$y$-plane
and may be represented as a Fourier series
$$
	% TODO: check if definition of $\chi$ fits convention
    \m(\r) = \sum_{\q} A_{\q}\big( (\hat{\q} \sin\chi(z)
		+ \z\times\hat{\q} \cos\chi(z)) \sin(\q\cdot\r)
        + \z \cos(\q\cdot\r) \big)
$$ {#eq:triple-q-state}
where $\q$ is a vector of the reciprocal lattice of two-dimensional, hexagonal skyrmion crystal
and $\hat{\q} = \q/|\q|$ is the corresponding unit vector.
The $z$-dependent angle $\chi$ is the skyrmion helicity.
In the above ansatz, we have made already a strong assumption: $\chi$ is the same for all $\q$.
In general this would not be valid, however,
we are mainly interested in a model that reproduces the length scale of the surface twist.
The longest length scale will be determined by the smallest $\q$ vectors,
therefore we argue that the long range physics will be captured by modeling the skyrmion lattice
as the so called triple-$\q$-state, where we only consider
$$
	\hat{\q} \in \left\{ \begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix}, \begin{pmatrix} -\frac12 \\ \frac{\sqrt{3}}{2} \\ 0 \end{pmatrix}, \begin{pmatrix} -\frac12 \\ -\frac{\sqrt{3}}{2} \\ 0 \end{pmatrix}\right\}
$$
and the $\Gamma$-point, representing a uniform magnetization contribution.
TODO: give $\q$ a length that is identified as $Q/(D/2A)$.
Remember that we work in dimensionless units, so $\q$ is a dimensionless unit vector.
As long as we do not introduce in plane anisotropy, symmetry demands that $A_{\q}$ must be the same for the three $\q$.
Inserting the triple-$\q$-ansatz into the minimal model and executing the integral over $x$ and $y$,
we arrive at an effective one-dimensional theory for $\chi$,
TODO: write down 1D energy
which yields the familiar sine-Gordon equation
$$
    \chi'' = 2 \sin\chi
$$ {#eq:helicity-sine-gordon}
with the boundary condition $\chi'(0) = -1$.
The solution has not changed since our last encounter with this equation
$$
    \chi(z) = 4\arctan\left( e^{-\sqrt{2}(z-z_0)} \right)
$$
We can read of the length scale of the skyrmion surface twist.
Converting back from our natural units, we obtain
$$
	L_\text{twist} = \frac{1}{\sqrt{2}} \frac{2A}{D}
$$

* Here the twist is independent of the magnetic field. This is because
  the twist is purely in plane for Bloch-type DMI and, contrary to the FP and
  helix setup the magnetic field is perpendicular to the surface.

If we are only interested in the length scale of changes in the helicity,
in the above example $\sqrt{2}Q$,
it is interesting to note that this scale was already encoded in the equation of state [@eq:helicity-sine-gordon],
which is valid everywhere in the bulk, not just close to the surface.
The surface merely acts as a perturbation, that decays according to the bulk physics.
Practically, it is therefore not necessary to solve [@eq:helicity-sine-gordon] exactly,
to extract the relevant length scale as will be shown below.
Insead we imagine an infinitesimal perturbation of the helicity somewhere along the skyrmion string in the bulk of the system
and ask how does this perturbation decays along the string?
<!--The answer is simply given by the poles of the correlation function.-->

We can use the ansatz [@eq:triple-q-state] to reduce the energy funtional [@eq:minimal-micromagnetic-model] to an effective one-dimensional theory
$$
    \tilde{E}_m \propto \int dz \left(\frac12(\partial_z\chi)^2 - Q\partial_z\chi
		+ 2Q^2\cos\chi\right) + \text{const.}
    % TODO: check factors
$$
For a small perturbation of the helicity from its bulk value (Bloch),
we can expand the energy in $\chi$ and focus on the quadradic part of it.
$$
    \frac12 \int dz \left((\partial_z\chi)^2 - 2Q^2\chi^2\right)
$$
at this point---since we are in the bulk---we can simply fourier transform and obtain
$$
    \frac12 \int dq \left(q^2 + 2Q^2\right) \chi_q \chi_{-q}
$$
So the correlation function
$$
    \langle \chi_q \chi_{-q} \rangle = \frac{1}{q^2 + 2Q^2}
$$
has a pole at $q = \pm i L_\text{twist}^{-1} = \pm i\sqrt2 Q$.
This will come in handy when adding other energy terms to the above theory,
since now the influce on the length scale can found by inserting the ansatz,
exanding in $\chi$ and Fourier-transforming said terms.

Comparison with experiment
* [@Zhang_2018] [@Schneider_2018]
* [@van_der_Laan_2021]
* [@Tan_2024]

### Effect of magnetostriction
Already in one of the original publications describing the enhancement of the skyrmion surface twist [@Zhang_2018]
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
where we have absorbed the gyromagnetic factor into the time coordinate. TODO
The parameter $\alpha$ represents the strength of the Gilbert damping.
The elastic dynamics are given by the equation
$$
	\partial_t^2 \u = \frac{\delta \ed}{\delta \u} + \eta \partial_t\u
$$
where $\eta$ is the elastic damping.
The simulation was done with the FEniCS framework\cn.

![Length scale of the skyrmion surface twist and skyrmion lattice constant as a function of magnetoelastic coupling parameters,
  determined using finite element simulations.](figures/skyrmion_surface_twist_sim_results.pdf)

TODO: describe results, mention transition to field polarized phase at large coupling

TODO: point out limitation that lattice is fixed to hexagonal symmetry, while coupling has cubic anisotropy


@Tan_2024 large length scale only at high temperature,
while the effect of elastic coupling is expected to be strongest for low temperature.
We can argue that this has to be the case if we assume that the temperature dependence
of the model parameters is dominated by the temperature dependence of the saturation magnetization $M_s(T)$.
In micromagnetic model we have absorbed the factors of $M_s$ TODO
$A \sim M_s^2$, $D \sim M_s^2$, $\lambda \sim M_s^(?)$, $C$ does not depend on $M_s$.
Overall, the effect of magnetoelastic coupling is given by the energy scale
$$
	\frac{\lambda^2}{C}/\frac{D^2}{2A} \sim M_s^2
$$
In the vicinity of the transition to the paramagnetic state,
the saturation magnetization shows a square root behaviour with temperature,
such that $M_s^ \sim T_c - T$ is linear.

A similar reasoning applies to DMI-type elastic coupling,
and a linear temperature scaling was indeed seen in experiments [@Nomura_2019]
(also see [@sec:dmi-type-elastic-coupling]).

We conclude that static elasticity does not provide an explanation
for the strong enhancement of the skyrmion surface twist.


### Effect of interfacial DMI
$$
    \ed = s_i \epsilon_{ijk} w_{jk} = m_3 \partial_\alpha m_\alpha - m_\alpha \partial_\alpha m_3
    % TODO: check
$$

* Results of ubermag notebook
* [@Tan_2024] speculates that the is an interfacial DMI that is present at some distance to the surface
  with $D_I \propto e^{-z/L}$. This reproduces the helicity profile for $L \approx L_\text{twist}$.
  TODO: Diplomatic criticism

### Effect of magnetic dipolar interaction
Demagnetization field results from long range dipolar interactions.
$$
	\ed_{\mathrm{demag}} = \frac{\mu_0}{8\pi} \M(\r) \cdot \nabla \int d^3r' \frac{\r - \r'}{|\r - \r'|} \cdot \M(\r')
$$

TODO: expressions for $H_D$

* Result of oommf/mumax3 calculation
* TODO: adapt reciprocal space calculation frm
* TODO: calculate analytically contribution to bulk $\chi$ correlation function? maybe its integrodiff

### Discussion
