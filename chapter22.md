# Theory of magnetoelastic coupling in chiral magnets

After developing an understanding of the theory of the magnetic sector,
we now explore the consequences of coupling to elasticity.
Since both sectors are effectively described by a continuum theory,
we treat the coupling on the same footing.
To justify this approach and develop a better understanding of the physical meaning behind this coupling
we first show how magnetoelastic coupling naturally appears in the derivation of the magnetic energy terms
if one allows for lattice fluctuations [@sec:microscopic-origins-of-magnetoelastic-coupling].
It turns out that just to find and parametrize the correct form of magnetoelastic coupling,
already comes with some insight into how special chiral magnets are in this regard,
as we will see in [@sec:classification-of-magnetoelastic-couplings].
When describing physical phenomena with magnetoelasticity,
it turns out to be already a non-trivial exercise to decide which couplings to include and which to neglect.
To gain some intuition about the effect of these couplings,
we show some simple examples for the case of magnetostrictive coupling ([@sec:chiral-magnetostriction])
and coupling to Lifshitz invariants ([@sec:dmi-type-elastic-coupling]).


## Microscopic origins of magnetoelastic coupling

We revisit the spin Hamiltonian form [@eq:spin-hamiltonian],
with the idea that spins are allowed to deviate from their equilibrium position.
Compared to the rigid model this requires for example for the Heisenberg exchange interaction
the generalization of site-dependent coupling $J \to J_{mn}$ since displacements vary from site to site.
We assume that the coupling is only a function of relative position.
Thus the contribution of the symmetric exchange interaction to the Hamiltonian is
$$
    H_\text{ex} = \sum_{\langle mn \rangle} J_{mn} \S_m\cdot\S_n
        = \sum_{\langle mn \rangle} J(\r_m-\r_n) \S(\r_m)\cdot\S(\r_n) \;.
$$
Of course, the same reasoning holds for the DMI contribution
$$
    H_\text{DMI}
        = \sum_{\langle mn \rangle} \vec{D}_{mn} \cdot (\S_m \times \S_n) \\
        = \sum_{\langle mn \rangle} \vec{D}(\r_m - \r_n) \cdot \big(\S(\r_m) \times \S(\r_n)\big) \;.
$$
To keep the coming calculations brief,
we combine both contributions into using tensor notation
$$
	H = H_\text{ex} + H_\text{DMI} = \sum_{\langle mn \rangle} \J^{\alpha\beta}(\r_m - \r_n) S_\alpha(\r_m) S_\beta(\r_n)\big) \;,
$$
where we defined the exchange tensor with a symmetric and an antisymmetric contribution
$$
	\J^{\alpha\beta}(\r) = \delta_{\alpha\beta} J(\r) + \epsilon_{\alpha\beta\gamma} D_\gamma(\r)
$$
Using $\r_n = \R_n + \u_n$, where $\R_n$ is the equilibrium position and $\u_n$ is the displacement,
and rewriting in terms of the relative position of neighboring sites $\R_m = \R_n + \nnvec$,
where $\nnvec$ goes over the nearest neighbours of the $n$^th^ site, we obtain
$$\begin{aligned}
    &\sum_{\langle mn \rangle} \J^{\alpha\beta}(\r_m-\r_n) S_\alpha(\r_m) S_\beta(\r_n) \\
        &\quad= \frac12 \sum_{\R, \nnvec} \J^{\alpha\beta}\big(\nnvec + \u(\R)-\u(\R+\nnvec)\big) S_\alpha\big(\R+\u(\R)\big) S_\beta\big(\R + \nnvec + \u(\R+\nnvec)\big)
\end{aligned}$$
<!--TODO: maybe make picture of cube with displacement vectors.-->
We now have two small parameters: The displacement $\u$ and the lattice spacing $\a$.
First, we expand in $\u$. 
The 0^th^ order describes the rigid interaction,
which has been discussed in [@sec:the-continuum-limit-of-magnetism].
To extract the contribution to linear elasticity we consider the 1^st^ order.
Decomposing the Hamiltonian into different $u$ orders
$H = H|_{\u=0} + H_\text{me} + \O(u^2)$ and neglecting higher orders we obtain
$$\begin{aligned}
    &H_\text{me} = \frac12 \int dr \sum_{\nnvec} \big[(\u(\r)-\u(\r+\nnvec))\cdot \nabla \J^{\alpha\beta}(\nnvec) S_\alpha(\r) S_\beta(\r + \nnvec) \\
	&\quad+ \J^{\alpha\beta}(\nnvec) \big(S_\beta(\r + \nnvec)(\u(\r)\cdot\nabla)S_\alpha(\r)
    + S_\alpha(\r) (\u(\r+\nnvec)\cdot\nabla) S_\beta(\r + \nnvec)\big) \big]
\end{aligned}$$
Eventually, we want to write the interaction in terms of strain,
to make explicit the fact that the energy can not depend on $\u$ directly,
only its derivatives, by translational invariance.
For this, we find it convenient to rewrite the last term using
integration by parts and ignoring the boundary terms,
resulting in
$$\begin{aligned}
    H_\text{me}& = \frac12 \int dr \sum_{\nnvec} \Big[
		-\J^{\alpha\beta}(\nnvec)\left(\nabla\cdot\u(\r+\nnvec)\right) S_\alpha(\r) S_\beta(\r+\nnvec) \\
		&+ (u_j(\r)-u_j(\r+\nnvec)) \big(\partial_j \J^{\alpha\beta}(\nnvec) S_\alpha(\r) S_\beta(\r + \nnvec)
			+ \J^{\alpha\beta}(\nnvec) S_\beta(\r + \nnvec)\partial_jS_\alpha(\r)\big)\Big] \;.
\end{aligned}$$
Finally, we may expand in $\nnvec$.
We replace $\u(\r)-\u(\r+\nnvec)$ with the derivative of $\u$ along $\nnvec$.
Shifting around the derivatives using integration by parts, we may bring the remaining terms into the form
$$\begin{aligned}
	&\left(\nabla\cdot\u(\r+\nnvec)\right) S_\alpha(\r) S_\beta(\r+\nnvec)
		%= (\nabla\cdot\u) S_\alpha S_\beta
		\\
		%&+ a (S_\alpha S_\beta \nabla\cdot(\nnvec\cdot\nabla)\u
		%	+ (\nabla\cdot\u) S_\alpha(\nnvec\cdot\nabla)S_\beta) \\
		%&+ \frac{a^2}{2} (S_\alpha S_\beta \nabla\cdot(\nnvec\cdot\nabla)^2\u
		%	+ 2[\nabla\cdot(\nnvec\cdot\nabla)\u] S_\alpha(\nnvec\cdot\nabla)S_\beta
		%	+ (\nabla\cdot\u) S_\alpha(\nnvec\cdot\nabla)^2 S_\beta) \\
		&\to (\nabla\cdot\u) \big( S_\alpha S_\beta - S_\beta (\nnvec\cdot\nabla) S_\alpha + \frac{1}{2} S_\beta (\nnvec\cdot\nabla)^2 S_\alpha \big) + \O(a^3)
\end{aligned}$$
and
$$\begin{aligned}
	(&u_j(\r)-u_j(\r+\nnvec)) \big(\partial_j \J^{\alpha\beta}(\nnvec) S_\alpha(\r) S_\beta(\r + \nnvec)
			+ \J^{\alpha\beta}(\nnvec) S_\beta(\r + \nnvec) \partial_jS_\alpha(\r)\big) \\
		%&= -a (\nnvec\cdot\nabla)u_j [\partial_j \J^{\alpha\beta} S_\alpha S_\beta + \J^{\alpha\beta} S_\beta \partial_jS_\alpha] \\
		%	&\quad- \frac{a^2}{2} \Big(
		%		2(\nnvec\cdot\nabla)u_j [\partial_j \J^{\alpha\beta} S_\alpha (\nnvec\cdot\nabla)S_\beta + \J^{\alpha\beta} [(\nnvec\cdot\nabla)S_\beta] \partial_jS_\alpha] \\
		%		&\qquad\qquad+ (\nnvec\cdot\nabla)^2u_j [\partial_j \J^{\alpha\beta} S_\alpha S_\beta + \J^{\alpha\beta} S_\beta \partial_jS_\alpha]
		%	\Big) \\
		%&= -a (\nnvec\cdot\nabla)u_j [\partial_j \J^{\alpha\beta} S_\alpha S_\beta + \J^{\alpha\beta} S_\beta \partial_jS_\alpha] \\
		%	&\quad- \frac{a^2}{2} \Big(
		%		(\nnvec\cdot\nabla)u_j [\partial_j \J^{\alpha\beta} (\nnvec\cdot\nabla)(S_\alpha S_\beta) + \J^{\alpha\beta} (\nnvec\cdot\nabla)(S_\beta \partial_jS_\alpha)]
		%	\Big) \\
		&\to -(\nnvec\cdot\nabla)u_j(\r) \big(
			\partial_j \J^{\alpha\beta} S_\alpha S_\beta + \J^{\alpha\beta} S_\beta \partial_jS_\alpha \\
				&\quad\qquad\qquad\qquad
				+ \frac{1}{2} \partial_j \J^{\alpha\beta} (\nnvec\cdot\nabla)(S_\alpha S_\beta) + \frac{1}{2} \J^{\alpha\beta} (\nnvec\cdot\nabla)(S_\beta \partial_jS_\alpha)
			+ \O(a^3)\big) \;.
\end{aligned}$$
We sort all these terms according to the number of derivatives.

TODO: use symmetry/antisymmetry of coupling tensors to reduce the first-order coupling to Lifshitz invariants

As a result, we obtain the overall magnetoelastic energy up to second order in lattice coupling
$$\begin{aligned}
    \ed_{me} = \strain_{ij} \lambda_{ij}^{\alpha\beta} M_\alpha M_\beta
		+ \strain_{ij} \lambda_{ijk}^{\alpha\beta} M_\alpha \partial_k M_\beta
		+ \strain_{ij} \lambda_{ijkl}^{\alpha\beta} M_\alpha  \partial_k\partial_l M_\beta
\end{aligned}$$
where the coupling tensors are given by
$$\begin{aligned}
    \lambda_{ij}^{\alpha\beta} &= - \sum_{\nnvec} (\delta_{ij} \J^{\alpha\beta}(\nnvec) + \frac12 (a_i \partial_j \J^{\alpha\beta}(\nnvec) + a_j \partial_i \J^{\alpha\beta}(\nnvec))) \\
    \lambda_{ijk}^{\alpha\beta} &= \sum_{\nnvec} \left(\delta_{ij}J(\nnvec) + (a_i \partial_j + a_j \partial_i) J(\nnvec) a_k 
		+ (a_i \delta_{jk} + a_j \delta_{ik}) J(\nnvec)\right) \\
    \lambda_{ijkl}^{\alpha\beta} &= \sum_{\nnvec} (a_i \delta_{jk} + a_j \delta_{ik}) a_l J(\nnvec)
\end{aligned}$$
These couplings depend of course on the properties of the exchange tensor $\J$.
Since we have assumed the original Hamiltonian to be symmetric under combined rotations of spin space and real space,
this will be reflected in these tensors. <!--TODO: maybe cite Weißenhofer here?-->
However, we could plug a more general exchange tensor into these equations and obtain the elastic coupling tensors for the respective symmetry class.

In conclusion, the origin of magnetoelastic coupling can be traced back to the distance and direction dependence of the microscopic interactions.
We have derived the expression for the magnetoelastic couplings up to second order in lattice spacing,
to be consistent with the derivation done in the rigid system.
However, determining the actual coupling tensors requires knowledge about $\J$ and its derivative,
which is in general hard to obtain from first principles.
For more general considerations see [@Brown1966].


## Classification of magnetoelastic couplings

Since it is often difficult to find out about the microscopic details of magnetic interactions,
it is simpler to take the intuition gained from the previous section and write down a phenomenological model.
In this context we view the model as a gradient expansion in the fields $\m$, $\u$, and their derivatives,
keeping all symmetry-allowed terms up to a certain order.
As in any expansion, we hope that higher orders contribute less and less to the overall behavior of the system
and cut off the expansion at some point.
Determining where this point is, may not always be easy.
A basic assumption of our original model was that spin-orbit coupling (SOC) is weak,
leading to magnetic textures on length scales where the continuum limit is justified.
We may therefore take the strength of SOC as a small parameter $\lambda_\mathrm{SOC}$.
Since we include DMI as an essential ingredient for non-trivial magnetic textures,
and DMI is $\O(\lambda_\mathrm{SOC}^2)$ it is natural to include all terms up until this order.

The type of magnetoelastic coupling in lowest order in the gradient expansion,
which is commonly mentioned in textbooks [@LandauLifshitz8]
is often referred to as *magnetostriction* and has the energy contribution
$$
	\ed_\mathrm{ms} = \strain_{ij} \lambda_{ijkl} m_k m_l \;.
$$
This term contains contributions up to $\O(\lambda_\mathrm{SOC}^2)$.
For a cubic chiral magnet with point group 23, the tensor $\lambda$ has four independent components
with a tensor as discussed in [@sec:coupling-of-strain-to-vector-fields].
For a derivation of the general coupling tensor see [@Callen_1965].
However, if we assume $m^2 = 1$, we can reduce the effective number of parameters
by sorting  the $\lambda_{12}$ and $\lambda_{21}$ contributions into a chiral ($\lambda_{12} - \lambda_{21}$) and a non-chiral ($\lambda_{12} + \lambda_{21}$) contribution
$$\begin{aligned}
	&\frac12(\lambda_{12} + \lambda_{21}) (\strain_{11} (m_2^2 + m_3^2) + \strain_{22} (m_3^2 + m_1^2) + \strain_{33} (m_1^2 + m_2^2)) \\
	&\quad+ \frac12(\lambda_{12} - \lambda_{21}) (\strain_{11} (m_2^2 - m_3^2) + \strain_{22} (m_3^2 - m_1^2) + \strain_{33} (m_1^2 - m_2^2))
\end{aligned}$$
and rewriting
$$\begin{aligned}
	\strain_{11} &(m_2^2 + m_3^2) + \strain_{22} (m_3^2 + m_1^2) + \strain_{33} (m_1^2 + m_2^2) \\
		&= \tr\{\strain\} + \strain_{11} m_1^2 + \strain_{22} m_2^2 + \strain_{33} m_3^2 \;.
\end{aligned}$$
Thus can get rid of the non-chiral term by shifting $\lambda_{11} \to \lambda_{11} + (\lambda_{12} + \lambda_{21})/2$
which introduces a term that is linear in the trace of the strain tensor but independent of magnetization
$$
	\ed \to \ed + \frac12(\lambda_{12} + \lambda_{21})\tr\{\strain\} \;.
$$
The extra term is effectively an isotropic stress that causes a volume change proportional to the coupling $\lambda_{12} + \lambda_{21}$.
The effect of this volume change can be absorbed into the existing model parameters.
Thus, we can reduce the number of independent components to three and write $\lambda_{12} \to \lambda_{12} - (\lambda_{12} + \lambda_{21})/2$
$$
    \lambda^{V} = \begin{pmatrix}
        \lambda_{11} & \lambda_{12} & -\lambda_{12} & 0 & 0 & 0 \\
        -\lambda_{12} & \lambda_{11} & \lambda_{12} & 0 & 0 & 0 \\
        \lambda_{12} & -\lambda_{12} & \lambda_{11} & 0 & 0 & 0 \\
        0 & 0 & 0 & \lambda_{44} & 0 & 0 \\
        0 & 0 & 0 & 0 & \lambda_{44} & 0 \\
        0 & 0 & 0 & 0 & 0 & \lambda_{44}
    \end{pmatrix} \;.
$$ {#eq:chiral-me-coupling-tensor-unit-magnetization}

One order higher in the gradient expansion the coupling is most naturally expressed in the Lifshitz invariants
$w_{ij} = \epsilon_{ikl} m_k \partial_j m_l$,
which allows us to write all five independent couplings [@Kitchaev_2018].
This *DMI-type coupling* may be written in tensor notation as
$$
	\ed_\mathrm{meDMI} = \strain_{ij} \mu_{ijkl} w^s_{kl}
		+ \mu_a (\strain_{12} w^a_{12} + \strain_{23} w^a_{23} + \strain_{31} w^a_{31}) \;.
$$
where we introduced the symmetrized and antisymmetrized Lifshitz invariants,
$w^s_{ij} = (w_{ij} + w_{ji})/2$ and $w^a_{ij} = (w_{ij} - w_{ji})/2$.

For completeness, we also write down the energy term representing
the effect of elasticity on the gradient on a distorted background
$\nabla \to (1 + \strain) \nabla$, which modifies the exchange interaction.
This exchange-type coupling may be written as
$$
	\ed_\mathrm{meEx} = \strain_{ij} \nu_{ijkl} \partial_k\m \cdot \partial_l \m
$$
with four independent parameters in space group 23.

There is another type of ME coupling that is only relevant at surfaces, (TODO check this claim)
called *magnetorotation* [@Maekawa_1976].
Magnetorotation couples the magnetization to the antisymmetrized displacement gradient ([@eq:elastic-rotations]),
describing local rotations.
$$
	\ed_\mathrm{m-rot} = \lambda_r (\omega_{12} m_1 m_2 + \omega_{23} m_2 m_3 + \omega_{31} m_3 m_1) \;.
$$
In general, there will be also a rotational version of the coupling to Lifshitz invariants
as well as the exchange-type terms.
$$\begin{aligned}
	\ed_\mathrm{ch-rot} &= \mu_r (\omega_{12} w_{12} + \omega_{23} w_{23} + \omega_{31} w_{31}) \\
	\ed_\mathrm{ex-rot} &= -\nu_r \m\cdot(\omega_{12} \partial_1 \partial_2 + \omega_{23} \partial_2 \partial_3 + \omega_{31} \partial_3 \partial_1) \m
\end{aligned}$$
However, we will not make use of these in this work and only list them here for completeness.

The inclusion of elastic couplings introduces a considerable amount of new parameters to the micromagnetic model.
Even if we assume $m^2 = 1$ magnetostriction adds three independent parameters.
The DMI-type coupling adds five, and the exchange-type coupling another four.
In total that makes 12 independent parameters, plus magnetorotation if applicable.
Additionally, the stiffness tensor must be known,
however, this can usually be achieved by independent measurements, such as resonant ultrasound experiments\cn.
Of course, this is not a feasible model for making definite predictive statements about physical phenomena,
since with such a large number of parameters we can probably fit anything.
Instead, we will make reasonable assumptions about which kind of coupling contributes the most in the specific case under consideration.


## Chiral magnetostriction

To elucidate the effect of the unusual form of the magnetoelastic coupling tensors
we discuss some examples including the magnetostriction term,
where the chiral nature of the coupling tensor becomes important.
It turns out that even in the absence of microscopic variations of the magnetization
there can be non-trivial effect of magnetoelastic coupling
on the static configuration of the system.

### Homogeneous chiral strain

For strong enough external magnetic fields (above a critical field $H_c$)
the magnetic state will be homogeneously polarized.
In this scenario only the homogeneous strain $E_{ij}$ is non-zero.
The elasticity theory for this state is thus given by the energy density
$$
    \ed = \frac12 E_{ij} C_{ijkl} E_{kl} + E_{ij} \lambda_{ijkl} m_k m_l \;.
$$
The ground state is then trivially found by minimizing this quadratic function.
We express the solution to the equation of state conveniently using Mandel notation (see [@eq:mandel-notation-tensor])
$$
    E^M = - (C^M)^{-1} \lambda^M \langle(mm^T)^M\rangle_\mathcal{V} \;.
$$
Assuming for example a constant magnetization $\m = (0, 0, 1)$
as a result of a magnetic field applied in $[001]$ direction,
we obtain in the following strain
$$
\begin{aligned}
    E_{11} &= \frac{C_{12} \lambda_{11} + (C_{11} + 2C_{12}) \lambda_{12}}{C_{11}^2 + C_{11} C_{12} - 2 C_{12}^2} \\
    E_{22} &= \frac{C_{12} \lambda_{11} - (C_{11} + 2C_{12}) \lambda_{12}}{C_{11}^2 + C_{11} C_{12} - 2 C_{12}^2} \\
    E_{33} &= - \frac{(C_{11} + C_{12}) \lambda_{11}}{C_{11}^2 + C_{11} C_{12} - 2 C_{12}^2}
\end{aligned}$$ {#eq:global-chiral-magnetostriction-001}
while the three shear strain components vanish.
Notice that the strains in $x$ and $y$ direction differ by the sign of the $\lambda_{12}$ term.
The effect of magnetostriction is thus not only a tetragonal distortion,
as would be excepted for a centrosymmetric cubic magnet
but an orthorhombic distortion (see [@fig:chiral-magnetostriction]).
Note that this effect requires not only inversion symmetry breaking
but also rotational symmetry breaking
since a 4-fold rotation symmetry around the magnetic field axis would not allow this effect.
Interestingly, because the interaction is quadratic in magnetization,
inverting the direction of the magnetic field does not change the strain at all.

If the magnetic field is instead applied along the $[111]$ direction,
this chiral effect on magnetostriction vanishes,
resulting in a rhombohedral distortion.
This is reasonable since in this scenario no crystal axis has a special role.

![Schematic picture of the effect of chiral magnetostriction for homogeneous magnetization.
  Left is the unpolarized and unstrained crystal.
  In the middle the polarization is along one of the crystal axes, thus the strain breaks chiral symmetry.
  On the right the polarization is along the $[111]$ axis, the strain is not chiral since not crystal axis is favored.](figures/chiral_magnetostiction.svg){#fig:chiral-magnetostriction width=90%}

### Helix orientation in chiral magnetoelastic potential
TODO
<!--
   -* Motivation: In helical state eAniso induces a helical displacement
   -    * twice the period bc quadratic coupling
   -* Idea: Helix reorientation is determined by effective potential with non-analytic coupling
   -* Method: Integrating out displacement field
   -* Results
   -->
In the case of a magnetic helix, the elastic anisotropy term $m_i m_j$ depends on space coordinates,
which means that the induced displacement field is non-trivial.
For elastic DMI and elastic exchange, it turns out that $w_{ij}$
and $\partial_i\m \cdot\partial_j\m$ are all constant in space for a helical magnetization.
As a result, they only contribute on the level of macroscopic strain.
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
A circularly polarized displacement wave that is most prominent in the $[111]$ direction but vanishes in the $[100]$ direction
<!--The phase is changed by the competition between $\lambda_{12}$ and $\lambda_a$.-->
with amplitude $A = \sqrt{\lambda_{12}^2 + \lambda_a^2}$ and phase $\phi = \arg(\lambda_{12}i + \lambda_a)$
and a longitudinal displacement wave that only exists for $\lambda_{12} \neq 0$ and vanishes in the $[111]$ direction.

These directions-dependent lattice distortions lead us to expect interesting effects on the helix orientation.
Therefore we use the ansatz in [@eq:helix-ansatz]
for an arbitrary wavevector $\q = Q(\sin\psi \cos\chi, \sin\psi \sin\chi, \cos\psi)$
to get the magnetoelastic energy as a function of helix orientation.
$$
    \mathcal{V}(\psi, \chi) = \int d^3r \; \mathcal{H}(\psi, \chi)
$$
For simplicity, we assume that the harmonic part of the lattice potential is isotropic,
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


## Magonon-phonon hybrid through DMI-type elastic coupling {#sec:dmi-type-elastic-coupling}

<!--
   -TODO: introductory words
   -
   -### Non-reciprocal sound propagation in chiral magnets
   -->

To show an example of where the DMI-type coupling becomes relevant we discuss a non-reciprocity in the sound velocity
that was seen in ultrasound experiments field polarized phase of \ch{Cu_2OSeO_3} [@Nomura_2019].
The non-reciprocity is a result of magnon-phonon hybridization,
which lists the degeneracy between the two transversal acoustic phonons.
This magnetochiral phonon inherits its chirality from DMI.

\def\dm{\boldsymbol{\mu}}
\def\dmt{\tilde{\boldsymbol{\mu}}}
\def\du{\boldsymbol{\eta}}
\def\dut{\tilde{\boldsymbol{\eta}}}
\def\dz{\boldsymbol{\zeta}}
\def\dzt{\tilde{\boldsymbol{\zeta}}}

To describe this effect theoretically
we use linear spin wave theory
based on the Landau-Lifshitz (LL) equation
$$
	\partial_t \m = \m \times \frac{\delta \ed}{\delta \m}
$$
where we have absorbed the gyromagnetic ratio into the time coordinate.
The elastic dynamics are given by
$$
	\partial_t^2 \u = \frac{\delta \ed}{\delta \u} \;.
$$
To calculate the spectrum we linearize the LL equation in fluctuations
around the ground state in both magnetization and displacement
using the decomposition
$$
	\m(r, t) = \m_0(r) + \dm(r, t)\,, \quad
	\u(r, t) = \u_0(r) + \du(r, t) \;.
$$
The ground state $(\m_0, \u_0)$ is then defined by
$$
	\frac{\delta \ed}{\delta \m}\Big|_{\m=\m_0} = 0 \, \quad
	\frac{\delta \ed}{\delta \u}\Big|_{\u=\u_0} = 0 \;.
$$
The ingredients for the model are as follows:
We include exchange interaction and DMI to obtain a chiral magnon mode,
a strong magnetic field $h > h_c$,
such that the ground state magnetization is uniformly polarized,
and a magnetoelastic coupling to facilitate the hybridization.
TODO: justify why not $\lambda$ coupling.
The energy functional $\ed$ is thus given by
$$
	\ed = 
		A(\partial_im_j)^2
		+ D\m \cdot (\nabla\times\m)
		- \h \cdot \m
		+ \strain_{ij} \mu_{ijkl} w_{kl}
		+ \frac12 \strain_{ij} C_{ijkl} \strain_{kl} \;.
$$
We omit here the coupling antisymmetrized Lifshitz invariants,
since it is not needed to explain the effect and only makes the expressions unnecessarily long.

Since all the spatial derivatives of $\m_0$ vanish $\partial_i m_{0,j} = 0$
all the Lifshitz invariants $w_{ij} = 0$ also vanish
and the elastic ground state is trivial $\strain_0 = 0$.

Coupling with $\m_0 = \mathrm{const.}$ and $\u_0 = 0$
$$
	\frac{\delta\ed_\mathrm{meDMI}}{\delta m_n}
		= - \mu_{ijkl} \epsilon_{knm} m_{0,m} \partial_l\partial_i \eta_j
	% TODO: rename indices?
$$
Inserting this into the LL equation
and Fourier transforming with respect to time and space coordinates we obtain
TODO: add Fourier transform formulas?
$$\begin{aligned}
	i\omega \mu_i(\q,\omega) = \epsilon_{ijk} m_{0,j} \Big[&(q^2+h)\mu_k(\q,\omega) + 2i\epsilon_{kln} q_l \mu_n(\q,\omega) \\
		&- \epsilon_{kln} m_{0,n} \mu_{mopl} q_oq_p \eta_m(\q,\omega) \Big] + \mathcal{O}(\mu^2) \;.
\end{aligned}$$
The same procedure may be applied to the phonon equation of motion.
We use
$$
	\frac{\delta\ed_\mathrm{meDMI}}{\delta u_i}
		= \mu_{ijkl} \partial_j w_{kl}
		= \mu_{ijkl} \epsilon_{kmn} m_{0,m} \partial_j \partial_l \mu_n + \mathcal{O}(\mu^2)
$$
to obtain the Fourier-transformed equation
$$
	\rho\omega^2 \eta_i = C_{ijkl} q_j q_k \eta_l + \mu_{ijkl} \epsilon_{kmn} m_{0,m} q_j q_l \mu_n \;.
$$
There is at this point a slight technical issue,
since the LL equation is first order in time, the elastic equation of motion on the other hand is second order.
To combine them into a single linear equation, which would allow us to determine the spectrum by digitalization of the corresponding matrix,
we define the auxiliary field
$$
	\dz = \rho\partial_t \du \;,
$$
which allows us to split the elastic equation of motion into two first-order equations.
The full system of equations is then
$$\begin{aligned}
	i\omega \dm &= H \dm + J\du \\
	i\omega \du &= \frac1\rho \dz \\
	i\omega \dz &= D \du + L \dm
\end{aligned}$$
where the matrices are given by
$$\begin{aligned}
	H_{in} &= \epsilon_{ijk} m_{0,j} \left[(q^2+h)\delta_{kn} + 2i\epsilon_{kln} q_l\right] \\
	J_{im} &= -\epsilon_{ijk} m_{0,j} \epsilon_{kln} m_{0,l} \mu_{mopn} q_oq_p \\
	D_{il} &= C_{ijkl} q_j q_k \\
	L_{in} &= \mu_{ijkl} \epsilon_{kmn} m_{0,m} q_j q_l
\end{aligned}$$
We now simply have to diagonalize the linear system of equations,
obtaining the eigenfrequencies, see [@fig:magnetochiral-spectrum].

TODO: compare with newer notes on overleaf

![Spectrum of magnon-phonon hybrid for momentum along the magnetic field. TODO](figures/magnetochiral_phonon_spectrum.pdf){#fig:magnetochiral-spectrum width=90%}
