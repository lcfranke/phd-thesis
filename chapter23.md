# Magnetoelastic effects on chiral surface twists


## Surface twist in the field polarized and helical state

[@Meynell_2014]

We start from the minimal model, but neglect uniaxial anisotropy ($\kappa = 0$).
$$
    \tilde{\ed}_m = \frac12(\partial_i\m)^2 + \m\cdot(\nabla\times\m) - \h\cdot\m
$$
The ground state depends on $h = |\h|$.
For $h = 0$ we have a helical state.
At finite $h$ this induces a conical state with a cone angle depending on $h$.
For $h > 1$ we have a fully polarized state.

Analytical solution only possible for helix ($h=0$) and polarized state ($h\geq1$).

Let the surface normal be in $z$-direction with the normal vector $\s \parallel \z$.
An external magnetic field is applied parallel to the surface in the $x$-direction $\h \x$. 
We make an ansatz that is a modification of the bulk conical state,
with an additional twist by an angle $\psi$ around the surface normal,
that will depend on the distance to the surface
$$
	\m_0 = R_z(\psi(z)) R_x(Q x) R_z(\theta(z)) \x
		= \begin{pmatrix}
			\cos\theta \cos\psi - \cos Qx \sin\theta \sin\psi \\
			\cos\theta \sin\psi + \cos Qx \sin\theta \cos\psi \\
			\sin Qx \sin\theta \\
		\end{pmatrix}
$$
In general the cone angle may also change close to the surface,
as indicated by the argument $z$.

Effective 1d action
$$
	E_m = \int_0^\infty dz \left( \frac12 (\theta')^2
		+ \frac18(3+\cos2\theta) \psi' (\psi' - 2)
		+ V(\theta, \psi) \right)
$$
Where the effective potential $V$ is
$$
	V(\theta, \psi) = \frac12 \left( \sin^2\theta - \cos\psi(1 + 2h\cos\theta - \cos2\theta)\right)
$$
The resulting equations of motion are in general not analytically solvable.
We can obtain solvable equations,
if we assume that the cone angle $\theta$ is not influenced by the surface twist
and just set $\theta$ to its bulk value.
$$
	\theta = \begin{dcases}
		\arccos h & \text{if}~h<1 \\
		0 & \text{if}~h\geq1
	\end{dcases}
$$

In the field polarized phase $h>1$ we obtain the sine-Gordon equation
$$
    \psi'' = h \sin\psi \qquad \psi'(0) = -1
$$
In the conical phase $h<1$ we obtain a different sine-Gordon equation and boundary condition
$$
    \psi'' = \frac{2}{1 + h^2} \sin\psi \qquad \psi'(0) = - \frac12 (1+h^2)
$$

In both cases we apply the additional condition $\psi(z\to\infty) = 0$.
The solution of the sine-Gordon equation under these conditions is unique
$$
    \psi(z) = 4\arctan\left( e^{-\frac{z-z_0(h)}{L(h)}} \right)
$$
where
$$
	z_0(h) = - L(h) \acosh\left\{\begin{aligned}
		&\frac{2}{L(h)} & \text{if}~h \ll 1 \\
		&\frac{2}{L^3(h)} & \text{if}~h\geq1
	\end{aligned}\right\}
$$
and
$$
	L(h) = \begin{dcases}
		\frac{1}{\sqrt{h}} & \text{if}~h \ll 1 \\
		\sqrt{\frac{1+h^2}{2}} & \text{if}~h\geq1
	\end{dcases}
$$

* if $\kappa \neq 0$ then double sine-Gordon-equation
  $$
    \psi'' = h \sin\psi + \kappa \sin^2\psi
  $$
  see [@Mueller_2016?]
* Something about bound magnon states?

* TODO: maybe cite marias thesis?

* cite: Butenko et al. 2010?
    * no this should be cited in the magnetic phase diagram section

### Magnetoelastic effect on the surface twist in the field polarized phase
In the conical phase the non-trivial boundary conditions for the displacement field do not allow us to easily integrate out strain.
However, in the polarized phase the problem becomes effectively one-dimensional,
since there is no modulation to the surface and all $x$ and $y$ derivatives have to vanish by symmetry.
In this one-dimensional problem the boundary conditions are trivially fulfilled,
and this makes reasoning about this problem much more feasible.

We investigate the effect of magnetostriction on the chiral surface twist.
The energy density including the elastic degrees of freedom is then
$$
	\tilde{\ed} = \tilde{\ed}_m + \strain_{ij} \tilde{\lambda}_{ijkl} m_k m_l
		+ \frac12 \strain_{ij} \tilde{C}_{ijkl} \strain_{kl}
$$
where $\tilde{\lambda} = \lambda/\frac{D^2}{2A}$ and $\tilde{C} = C/\frac{D^2}{2A}$.
We will assume here that both $C$ and $\lambda$ tensor have the form corresponding to point group 23,
and that $m^2 = 1$ such that $\lambda$ can be written as in [@eq:chiral-me-coupling-tensor-unit-magnetization],
in the principle coordinates of the crystal lattice.
However, here we have to consider the relative orientation of the crystal structure to the surface and magnetic field.
To stay in the previously used convention of the surface normal vector $\s$ pointing in $z$-direction,
we rotate the elastic tensors.

Let $C$ and $\lambda$ be the elastic tensors in the principle coordinates.
Let $\psi$ and $\chi$ be the angles that describe the unit vector $\s$ in the principle coordinates of the lattice with $\s = (TODO) = R_x(\psi)R_z(\chi)\z$.
TODO: rename angle
The rotation matrix $R(\psi, \chi) \equiv R_x(\psi)R_z(\chi)$ connects $\s$ with $\z$.
In order to transform the elastic tensors into the coordinate system, where $\s'$ points in $\z'$ direction we apply the inverse rotation,
$$
	C'_{i_1j_1k_1l_1} = R^T_{i_1i_2} R^T_{j_1j_2} R^T_{k_1k_2} R^T_{l_1l_2} C_{i_2j_2k_2l_2}
	% TODO: only two of those should be transposed?
$$
To account for orientation of the Zeeman field to the crystal lattice, we let $\h$ be a vector in the $x$-$y$-plane,
parametrized by an angle $\phi$: $\h = h (-\sin\phi, \cos\phi, 0)^T$.

Since the general expressions get unwieldy quickly, we concentrate on the high symmetry axes.
For a $[001]$ surface $R$ is a unit matrix and evaluating the proper tensor contractions
we find that the only non-vanishing strain component is
$$
	\strain^{[001]}_{zz} = \frac{\lambda_{12}}{C_{11}} \cos2\psi \;.
$$
\def\meL{\mathfrak{L}}

Note that this is only non-vanishing because of the chiral coupling $\lambda_{12}$.
If we reinsert this into the energy functional and derive
the equation of state for the twisting angle $\psi$
we get with the effective coupling $\meL = \lambda_{12}^2/C_{11}$
$$
    \psi'' = h \sin(\phi+\psi) + \meL \sin 4\psi
$$
If the surface is in $[101]$ direction, then we have the strain
$$\begin{aligned}
	\strain^{[101]}_{yz} = -\frac14 \frac{\lambda_{12}}{C_{11}-C_{12}}(1 - 3\cos2\psi) \\
	\strain^{[101]}_{zz} = -\frac{\lambda_{11} - 2\lambda_{44}}{C_{11} + C_{12} + 2C_{44}} \cos^2\psi \;.
\end{aligned}$$
and the equation of state
$$
    \psi'' = h \sin(\phi+\psi) - \frac38 \meL_c \left(3\sin 4\psi - 2\sin 2\psi\right) - \meL_a \sin \psi \cos^3 \psi
$$
with $\meL_c = \lambda_{12}^2/(C_{11}-C_{12})$ and $\meL_a = (\lambda_{11} - 2\lambda_{44})^2/(C_{11}+C_{12}+2C_{44})$.
In the $[111]$ direction the elastic contribution to the equation of state vanishes,
hence we get the original sine-Gordon equation.

The path for solving the equation of state is the same no matter the crystal orientation.
After multiplying the equation with $\psi'$ and integrating over $z$
and eliminating the integration constant by enforcing the constraint $\psi'(z\to\infty) = \psi(z\to\infty) = 0$
we obtain the first-order equation
$$
    \psi' = \sqrt{2V(\psi)} = \sqrt{2h (\cos\phi - \cos(\phi+\psi)) + 2V_\mathrm{me}(\psi)}
$$
where the effective potential $V_\mathrm{me}$ now depends on the crystallographic direction and the elastic constants.
The boundary conditions are unmodified $\psi'(0) = -1$.

TODO: discuss effective potential
	- plot showing potential above at and below critical coupling
	- find critical coupling by expanding in angle, quadradic order vanishes at critical value

TODO: numerical solutions
	- show linear and log plot of 


## Skyrmion surface twist

The skyrmion surface twist is different from the chiral surface twist in the field polarized or helical phase in several aspects.
In twist is not in the background magnetization, but in the skyrmion helicity.
Helicity is an degree of freedom that only lives in-plane (TODO: phrasing),
hence, we obseve the skyrmion surface twist for a magnetic field applied parallel to the surface normal.
The surface twist angle and the length scale of the surface twist will not directly depend on the magnetic field,
but instead only on material parameters.
In fact we will show shortly that in the minimal model, only one parameter $Q = D/J$ characterizes the twist.
In our dimensionless model, this will be parameter free.
Of course these are only approximations,
but good ones as long as one does not go to close to the phase boundary.

### Minimal analytical model
Let $\s \parallel \h \parallel \e_a \parallel \z$.
The uniaxial anisotropy will stabilize a skyrmion lattice in certain parts of the phase diagram,
together with the applied magnetic field.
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
	\q \in \left\{ \begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix}, \begin{pmatrix} -\frac12 \\ \frac{\sqrt{3}}{2} \\ 0 \end{pmatrix}, \begin{pmatrix} -\frac12 \\ -\frac{\sqrt{3}}{2} \\ 0 \end{pmatrix}\right\}
$$
and the $\Gamma$-point, representing a uniform magnetization contribution.
TODO: give $\q$ a length that is identified as $Q/(D/J)$.
Remember that we work in dimensionless units, so $\q$ is a dimensionless unit vector.
As long as we do not introduce in plane anisotropy, symmetry demands that $A_{\q}$ must be the same for the three $\q$.
Inserting the triple-$\q$-ansatz into the minimal model and executing the integral over $x$ and $y$,
we arrive at an effective one-dimensional theory for $\chi$, which yields the familiar sine-Gordon equation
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
	L_\text{twist} = \frac{1}{\sqrt{2}} \frac{J}{D}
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
    \int d^3r \mathcal{H} = A \int dz \left(\frac12(\partial_z\chi)^2 - Q\partial_z\chi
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

* [@Tan_2024] sees large length scale only at high temperature
$$
	\frac{\lambda^2}{C}/\frac{D^2}{2AJ} \sim M_s^2 \sim T_c - T
$$
* nonetheless we analyze the effect of the magnetoelastic coupling on the surface twist
* TODO: show simpulation results and analysis

### Effect of interfacial DMI
$$
    \mathcal{H} = s_i \epsilon_{ijk} w_{jk} = m_3 \partial_\alpha m_\alpha - m_\alpha \partial_\alpha m_3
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
