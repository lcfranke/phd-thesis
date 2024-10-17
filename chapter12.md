\def\E{\mathcal{E}}

# Classical criticality on compressible lattices: A historical review {#sec:classical-criticality-review}

This chapter is concerned with the different stages of development of the theory of classical criticality on a compressible lattice,
at least as far as we can learn something from it in pursuit of our later goal of describing the corresponding case for quantum phase transitions.
We will approach the the subject from the most general and generic considerations
about the thermodynamics of phase transitions coupling to elastic degrees of freedem,
treating them effectivly as hidden variables [@Fisher1968].
These early developments are discussed in @sec:thermodynamics-compressible-lattice
together with arguments about the non-perturbative nature of the elastic coupling [@Rice1954;@Domb1956].
Going further to specific microscopic models, <!--TODO: baker-essam?-->
we will look at Larkin and Pikins approach of integrating out strain [@LarkinPikin1969],
mapping the problem on an effective Landau theory that suggests a first order transition at constant pressure,
while Fisher's theory applies in the case of constant volume.
Here, the subtleties of the macroscopic elastic mode become important and lead to a strong dependence on boundary conditions.
Later in @sec:larkin-pikin-quantum-breakdown we also discuss why this approach fails for the quantum phase transition.
Finally, in @sec:rg-anisotropic we discuss the renormalization group analysis done by Bergman and Halperin [@BergmanHalperin1976],
which allows to treat both constant pressure and constant volume in one theory
and will be used as a blueprint for the RG analysis of quantum criticality.
Additionally, the Bergman-Halperin approach has a relativly simple way of incorporating lattice anisotropy into the classical theory.
Even though it was not always realized at the time,
all these different approaches give essentially the same result,
but not all of them are telling the whole story.
<!--TODO-->


## Thermodynamics of phase transitions on compressible lattices {#sec:thermodynamics-compressible-lattice}

In the limiting case of no elastic coupling,
we assume this "rigid" system shows a continuous phase transition of a certain universality class,
associated with critical exponents system $\alpha$, $\beta$, $\gamma$, $\dots$.
It is often the case for continuous phase transitions that some thermodynamic quantities may diverge
upon approaching the critical point.
If the critical exponent $\alpha$ is positive, this is the case for the specific heat.
The free energy as a function of the tuning parameter is then generically of the form
$$
	\mathcal{F}_0(r) = A r^{2-\alpha} + \dots
$$ {#eq:non-analytic-landau-theory}
such that $C_V = \partial_r^2 \mathcal{F}_0 \propto r^{-\alpha}$.

We have omitted logarithmic corrections which only become important when $\alpha = 0$,
such is the case for an $O(N)$ model in $d=4$ dimensions, as seen in [@sec:example-phi4].
<!--, but also other examples like an Ising magnet in $d=2$ dimensions.-->
In such cases we may write $C_V \propto (\log r)^{-\tilde{\alpha}}$,
and if $\tilde\alpha > 0$ the specific head diverges logarithmically.
Here, we only discuss $\alpha \neq 0$, but all results are strait forwardly generalized.
<!--TODO: cite Larkin-Pikin, they handle the logarithmic case-->

After taking into account elastic coupling the system is described by the full free energy $\mathcal{F}$.
This raises the question: How is $\mathcal{F}$ connected to $\mathcal{F}_0$ and 
does $\mathcal{F}$ come with modified critical exponents $\alpha'$, $\beta'$, $\gamma'$, $\dots$?
In other words, does elastic coupling change the universality class of the transition?
<!--TODO: move this part to the beginning?-->

The free energy depends on thermodynamic variables
such as $r$ representing temperature for a classical transition.
These variables generally come in pairs of extensive variables (entropy, volume, magnetization)
and intensive variables (temperature, pressure, magnetic field).
In the coupled system the new pair of variables is stress stress and strain,
where stress is the generalized force/extensive variable.
They can be viewed as a generalization of pressure and volume,
which would be sufficient in the absence of shear.

When applying hydrostatic pressure,
equivalent to a uniform stress $\sigma_{ij} = \sigma \delta_{ij}$,
the resulting volume change is given by
$$
	\E \equiv \langle\tr\{\strain\}\rangle
		= - \frac{\partial\mathcal{F}}{\partial\sigma}
		\sim \frac{\Delta V}{V} \;.
$$
Here, we use the symbol $\E$ for the thermodynamic strain variable,
while $\strain$ is reserved for the microscopic field.
At constant pressure/stress we can define the compressibility
which is essentially the strain-strain correlation function
$$
	\kappa = - \frac{\partial\E}{\partial\sigma}
		= \frac{\partial^2 \mathcal{F}}{\partial \sigma^2}
		= \langle\tr\{\strain\}^2\rangle - \langle\tr\{\strain\}\rangle^2 \;.
$$
When operating at constant volume however, $\E$,
which tracks the change in volume, has to vanish and this imposes the constraint
$$
	\frac{\partial\mathcal{F}}{\partial\sigma} = 0
$$
For this constraint to be valid
the volume/strain of the system has to be set by ensuring appropriate boundary conditions,
which causes internal stresses to develop according to hooks law ([@eq:hooks-law])
$$
	% TODO: maybe F is the wrong potential for this?
	\frac{\partial\mathcal{F}}{\partial\E}
		= - \langle \tr\{\sigma\} \rangle
		= -C_{iikl} \langle \strain_{kl} \rangle
		= -K \langle \tr\{\strain\} \rangle \;.
$$
The appropriate response function is then the thermal bulk modulus $K$, given by
$$
	K = -\frac{\partial^2 \mathcal{F}}{\partial \E^2}
$$
TODO: note on $\mathcal{F}$ beeing a function of $r$ and $\sigma$ rather than $r$ and $\mathcal{E}$,
there is a bias towards the generalized force

We assume the free energy $\mathcal{F}$ of the coupled system for be of the form [@Fisher1968;@Domb1956]
$$
	\mathcal{F}(r, \sigma) = \mathcal{F}_0(\tilde{r}(r, \sigma)) + g(r, \sigma)
$$
with the assumption that $\tilde{r}$ and $g$ are well behaved functions.
When we insert this form of the free energy into the definition of the compressibility, we obtain
$$
	\kappa = \frac{\partial^2 \mathcal{F}}{\partial \sigma^2}
		= \mathcal{F}_0''(\tilde{r}) \frac{\partial^2 \tilde{r}}{\partial \sigma^2}
			+ \mathcal{F}_0'(\tilde{r}) \left(\frac{\partial \tilde{r}}{\partial \sigma}\right)^2
			+ \frac{\partial^2 g}{\partial \sigma^2}
$$
Since $\tilde{r}$ and $g$ are assumed to be non-singular in the vicinity of the critical point,
the known form of $\mathcal{F}_0$ in [@eq:non-analytic-landau-theory] implies
$$
	\kappa \propto \tilde{r}^{-\alpha} \;.
$$
This way understood by [@Domb1956] and it implies that
if $\alpha > 0$ the compressibility will diverge.

TODO:

* is it important that interaction has to be stronger with lower volume?
	does that imply $\partial \tilde{r}/\partial \sigma < 0$
* note on non-perturbative correction to bulk modulus for $\alpha > 0$
    - bulk modulus can still vanish for $\alpha < 0$ if $K_0$ is small, etc.
* mention harris criterion, $\alpha > 0$

For the $\sigma$ derivative this results in
$$
	\frac{\partial \mathcal{F}}{\partial \sigma}
		= \frac{\partial \mathcal{F}_0}{\partial r} \frac{\partial \tilde{r}}{\partial \sigma}
			+ \frac{\partial g}{\partial \sigma}
$$
If the volume is kept constant then the left hand side vanishes and it follows
$$
	\frac{\partial \mathcal{F}_0}{\partial r}(\tilde{r}) \frac{\partial \tilde{r}}{\partial \sigma}
		= - \frac{\partial g}{\partial \sigma}
$$
Using [@eq:non-analytic-landau-theory] and 
expanding both sides in $r$,
using the assumption that $\tilde{r}$ and $g$ are both analytic functions
we obtain
TODO
$$
	\tilde{r}^{1-\alpha} (\tilde{r}_0 + \dots)
		= - (g_0 + g_1 r + \dots)
$$
We conclude that the effective tuning parameter is related to the bare tuning parameter via
$$
	\tilde{r} \propto r^\frac{1}{1-\alpha}
$$
<!--TODO: reread Fisher paper-->
Fisher renormalized exponents
$$
	\alpha' = -\frac{\alpha}{1-\alpha} \quad
	\beta' = \frac{\beta}{1-\alpha} \quad
	\gamma' = \frac{\gamma}{1-\alpha} \quad
	\dots
$$
In other words if at constant stress/pressure the system has a diverging specific heat ($\alpha > 0$),
then at constant strain/volume the specific heat has the exponent $\alpha'$
and will remain finite if $0 < \alpha < 1$.

TODO: what about first order transition?

![Constant pressure vs. constant volume. Image from [@Fisher1968]](figures/Fisher_renormalization.svg)

## Larkin-Pikin instability
<!--TODO: better title?-->

Fisher's theory predicts the critical behavior of the coupled system depending on the thermodynamic ensemble.
However, this result is based on the assumption
that the free energy depends in a well behaved way on the free energy of the uncoupled system.
Naturally, one would like to test these assumptions on a specific microscopic model.

Sticking to the principle already employed in [@sec:intro-critical-phenomena] of always choosing the most generic option
write down a theory that is $O(N)$ symmetric in $\phi$ and rotationally symmetric in space, i.e. isotropic.
As explained in [@sec:continuum-mechanics] the action may then only depend on the trace of tensors construced from $\strain$.
We assume that the system is far enough from a structural transition, such that we can stay on the level of linear elasticity.
All these constraints result in the action
$$
\begin{aligned}
    \mathcal{S} = \int d^dx \bigg(\frac12 &\phi^T(- c^2\nabla^2 + r)\phi + \frac{u}{4!} (\phi^2)^2 \\
     &+ \frac12 \left(K - \frac2d\, \mu\right) \tr\{\strain\}^2 + \mu \tr\{\strain\strain\}
     + \lambda \tr\{\strain\} \phi^2
    \bigg) \;,
\end{aligned}
$$
equivalent to the model employed in [@LarkinPikin1969]
and we will follow thier approach here.
The plan is to integrate out strain and derive an effective Landau theory,
which may be identified with the form assumed by Fisher.

Integrating out strain has some subtlety here as was already hinted at in [@sec:continuum-mechanics].
First, let us write the action in terms of the longitudinal and transversal modes
$$
\begin{aligned}
    \mathcal{S}_\strain &= \int d^dx \left(
			\frac12 \left(K - \frac2d\, \mu\right) \tr\{\strain\}^2 + \mu \tr\{\strain\strain\}
		\right) \\
		&= \frac{K}{2}  \tr\{E\}^2 + \int d^dx \left(
			\frac{\rho c_l^2}{2}  (\nabla\cdot\u)^2 + \rho c_t^2 \tr\{\tilde\strain^2\}
		\right)
		% TODO: better way to write transversal mode
\end{aligned}
$$
In the following we ignore the transversal/shear terms,
because the coupling is only with the trace of $\strain$.
We define
$$
	\psi^2 = \int d^dx \phi^2 \;.
$$
For the macroscopic mode $\E = \tr\{E\}$ we can then complete the square
$$
    \frac{K}{2} \E^2 + \lambda \E \psi^2
		= \frac{K}{2} \left(\E + \frac{\lambda}{K} \psi^2\right)^2
			- \frac{\lambda^2}{2K} (\psi^2)^2
$$
if at constant pressure then 
$$
	\mathcal{Z}_\E = \int d\E e^{-\mathcal{S}_\E}
$$
if the field $\E$ does not couple to the remaining action,
$\mathcal{Z}_\E$ becomes a constant factor that drops out of the total partition function.
$$
	\mathcal{Z} = \int \mathcal{D}\phi \mathcal{D}u d\tr{E} e^{-\mathcal{S}_\phi-\mathcal{S}_u-\mathcal{S}_\E}
		= \mathcal{Z}_\E \int \mathcal{D}\phi \mathcal{D}u e^{-\mathcal{S}_\phi-\mathcal{S}_u}
$$
and after integrating out $E$ the long range interation remains
if at constant volume then as established $E = 0$ and the terms exaclty cancel.
completing the square
$$
%\begin{aligned}
    \int d^dx \left( \frac{\rho c_l^2}{2} (\nabla\u)^2
			+ \lambda \nabla\u \phi^2\right) %\\ &
			= \int d^dx \left( \frac{\rho c_l^2}{2} \left(\nabla\u + \frac{\lambda}{\rho c_l^2} \phi^2\right)^2
			- \frac{\lambda^2}{2\rho c_l^2} (\phi^2)^2\right)
			%+ \frac{\lambda^2}{2\rho c_l^2} \left(\int d^dx\phi^2\right)^2
%\end{aligned}
$$
TODO: explain "bosonic" hole
$$
	\int \mathcal{D}u \exp\left(-\int d^dx \frac{\rho c_l^2}{2} \left(\nabla\u + \frac{\lambda}{\rho c_l^2} \phi^2\right)^2 \right)
		= \exp\left(-\frac{\lambda^2}{2\rho c_l^2} (\psi^2)^2\right)
$$

More rigorous way
Strain propagator in the isotropic case
$$
	\langle \tr\{\strain\} \tr\{\strain\} \rangle_0
		= \langle \tr E \tr E \rangle_0 + \langle (\nabla\cdot\u) (\nabla\cdot\u) \rangle_0
		= \frac1K + q_i D^{-1}_{ij}(q) q_j
		% TODO: correct Fourier transform
$$
In the isotropic case
$$
	D^{-1}_{ij}(q) = \frac{\delta_{ij}}{\rho c_l^2 q^2}
		+ \frac{\delta_{ij} - \hat{q}_i\hat{q}_j}{\rho c_t^2 q^2}
$$
TODO: diagrams? (tree level, see chandra 2020)

result:
$$
    \mathcal{S} = \int d^dx \bigg(\frac12 \phi^T(- c^2\nabla^2 + r)\phi
		+ \bar{u} (\phi^2)^2\bigg)
     - v V^{-1}\left(\int d^dx \phi^2\right)^2
$$ {#eq:larkin-pikin-effective-action}
renormalized local interaction
$$
	\bar{u} = \left(\frac{u}{4!} - \frac{\lambda^2}{2\rho c_l^2}\right)
$$
new non-local interaction
$$
	v = \begin{cases}
		\frac{\lambda^2}{2K} > 0 & \sigma = \text{const.} \\
		\left(\frac{\lambda^2}{2K} - \frac{\lambda^2}{2\rho c_l^2}\right) > 0 & \E = \text{const.}
	\end{cases}
$$
Hubbard-Stratonovich transformation with auxillary field $\xi$,
using the gaussian integration result to insert a new artificiall field
$$
	e^{v V^{-1} (\psi^2)^2} = \int d\xi e^{-\frac{\xi^2V}{4v} - \xi\psi^2}
$$

$$
	\mathcal{Z} = \int d\xi \int \mathcal{D}\phi\; e^{-\mathcal{S}_0(r+\xi) -\frac{\xi^2V}{4v}}
		= \int d\xi\; e^{-\mathcal{F}_0(r+\xi) - \frac{\xi^2V}{4v}}
$$
Identify with Fishers functions $\tilde{r} = r + \xi$ and $g(r, \xi) = - \frac{\xi^2V}{4v}$, $\xi = \E$, Hubbard-Stratonovich field has physical meaning of thermodynamic strain variable

TODO: first order transition?

TODO: why does fisher not see the first order transition that becomes appearent here?

## Renormalization group approach on an anisotropic cubic lattice {#sec:rg-anisotropic}
* Begman Halperin
    * RG equations of the coupled system
    * angle dependent elastic coupling can be used to describe anisotropy in C tensor (coupling still needs to be isotropic), $\lambda^2$ is then renormalized as a function of $\Omega$
    * $u$-$\lambda^2$ diagram
    * new fixed point with Fisher renormalized exponents
    * Fixed point is never reached if macroscopic instability is not avoided, bc bulk modulus flows to negative values
    * anisotropy causes microscopic instability

The thermodynamic analysis suggests Fisher-renormalized exponents at constant volume.
However, it is worthwhile to see how these modified exponents emerge in the RG picture.

TODO: point out possiblity of handling anisotropy

Model with anisotropic elastic constants
$$
    \mathcal{S} = \int d^dr \bigg(\frac12 \phi^T(- c^2\nabla^2 + r)\phi + \frac{u}{4!} (\phi^2)^2
		+ \lambda \tr\strain \phi^2
		+ \frac12 \strain_{ij} C_{ijkl} \strain_{kl}
    \bigg)
$$
Cubic system, anisotropy/angle dependent sound velocity
Fourier transform
$$
\begin{aligned}
    \mathcal{S} = \int_q \bigg(&\frac12 (c^2q^2 + r)\phi_q\phi_{-q}
		+ \frac{u}{4!} \int_{q',q''} (\phi_q\cdot\phi_{q'}) (\phi_{q''}\cdot\phi_{-q-q'-q''}) \\
		&+ \lambda \int_{q'} (i\q\cdot\u_q) (\phi_{q'}\cdot\phi_{-q-q'})
		+ \frac12 u_{q,i} D_{ij} u_{-q,j}
    \bigg)
\end{aligned}
$$
Strain propagator for the anisotropic case but without the zero mode,
since we are not integrating over $q = 0$ and can therefore avoid the singularity in the phonon Greens function
$$
	\langle \strain_{ij} \strain_{kl} \rangle_0
		= \langle \partial_i u_j \partial_k u_l \rangle_0
		\to q_i D^{-1}_{jk}(q) q_l
$$
Where $D$ is the dynamical matrix as defined in TODO.

TODO: calculate diagrams
$$
\begin{aligned}
    \diagramPhiDressed \quad&=\quad \diagramPhiBare
		\quad+\quad \diagramPhiSelfEnergyV \quad+\quad \diagramPhiSelfEnergyLL \\
    Z_\phi^{-1} (c^2 q^2 + r) &= c_0^2 q^2 + r_0
        + 2\,\frac{u_0}{4!} \int_{q'} \left(2NG^0 + 4G^0\right)\\
        &\qquad- \frac{4}{\rho} \lambda_0^2 \int_{q'} G^0(q'-q) q'_i D^0_{ij}(q') q'_j \;.
\end{aligned}
$$
leading to the RG equation for $r$
$$
    \frac{dr}{d\ell} = 2r + \frac{N + 2}{2\pi^2 4! c^3} u r
        - \frac{4K_4 }{\rho c_l^2 c^3} \lambda^2 r
$$

Elastic constants renormalization
$$
\begin{aligned}
    \diagramUDressed \quad&=\quad \diagramUBare \quad+\quad \diagramUSelfEnergyLL \\
    C_{ijkl} q_j q_k &= C_{0,ijkl} q_j q_k
		- 2N q_iq_l \lambda_0^2 \int_{q'} G^0 G^0 \;,
\end{aligned}
$$
leading to
$$
\begin{aligned}
    \frac{dC_{11}}{d\ell} &= - \frac{\lambda^2}{c^3} \\
    \frac{dC_{12}}{d\ell} &= - \frac{\lambda^2}{c^3} \\
    \frac{dC_{44}}{d\ell} &= 0
\end{aligned}
$$
TODO: RG eqns for $K$ and $A$?

So in total for the dressed $u$-vertex we get
\def\DiagramScale{0.6}
$$
\begin{aligned}
    \diagramVDressed{}{}{}{} &\quad=\qquad
        \diagramVBare{}{}{}{}
        ~+~ \diagramVCorrectionVV{}{}{}{} \\
        &\quad~+~ \diagramVCorrectionVLL{}{}{}{}
        ~+~ \diagramVCorrectionLLLL{}{}{}{}
\end{aligned}
$$
$$
    u = u_0 - \frac{4}{4!} (N+8) u_0^2 I_{20}
        + \frac8\rho \lambda^2 I_{21}(c_l) u_0
        - \frac{4! \cdot 96}{4! \rho^2} \lambda_1^4 I_{22}(c_l)
$$
Now for the corrections to the $\lambda$-vertex we need
$$
    \diagramLDressed{}{}{}{} \quad=\quad \diagramLBare{}{}{}{}
        ~+~ \diagramLCorrectionVL{}{}{}{}
        ~+~ \diagramLCorrectionLLL{}{}{}{}
$$
$$
    \lambda = \lambda_0 - \frac{4}{4!} \lambda_0 u_0 I_{20}
        + \frac4\rho \lambda^3 I_{21}(c_l)
$$
dimensionless variables
$$
    \tilde{u} = \frac{u}{4! c^3} \qquad \tilde{\lambda}^2 = \frac{\lambda^2}{C_{11} c^3}
$$
RG equations
$$
\begin{aligned}
    \frac{d\tilde{u}}{dl} &= \epsilon\tilde{u}
        - \frac{N+8}{2\pi^2} \tilde{u}^2
        + \frac{6}{\pi^2} \tilde{u} \tilde{\lambda}^2
        - \frac{2}{\pi^2} \tilde{\lambda}^4 \\
    \frac{d\tilde{\lambda}^2}{dl} &= \epsilon \tilde{\lambda}^2
        - \frac{N+2}{\pi^2} \tilde{u} \tilde{\lambda}^2
        + \frac{N+4}{2\pi^2} \tilde{\lambda}^4 \\
\end{aligned}
% TODO: include maybe factors of \pi^2 into u and \lambda?
$$
Linear transform
$$
    \bar{u} = \tilde{u} - \tilde{\lambda}^2
$$
equations decouple
$$
\begin{aligned}
    \frac{d\bar{u}}{dl} &= \epsilon\bar{u}
        - \frac{N+8}{2\pi^2} \bar{u}^2 \\
    \frac{d\tilde{\lambda}^2}{dl} &= \epsilon \tilde{\lambda}^2
        - \frac{N+2}{\pi^2} \bar{u} \tilde{\lambda}^2
        - \frac{N}{2\pi^2} \tilde{\lambda}^4 \\
\end{aligned}
$$
RG Flow diagrams

![RG flow as calculated by [@BergmanHalperin1976].](figures/qccl_figures/rg_flow_bergman_halperin.pdf)

Fixed points G and WF as usual.
Additionally, Fisher-renormalized-Gaussian (Fr-G) and Fisher-renormalized Wilson-Fisher (Fr-WF)

## Discussion
There are two approaches in the literature:
[@Sak1974] (also see [@BrunoSak1980]) starts from the Larkin-Pikin action
that results from integrating out strain [@eq:larkin-pikin-effective-action]
and performs an RG analysis that includes the non-local interaction $v$.
The second approach, applied by [@BergmanHalperin1976], is to simply take the original action,
including elastic degrees of freedom, as it is and perfoming the RG procedure on the displacement field as well.
This has several advantages: For one, it show transparently the 

* Point out typo in sak
