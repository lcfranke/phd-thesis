# Classical criticality on compressible lattices: A historical review {#sec:classical-criticality-review}
* note about iteration and going from general to specific, from simple to complex/theories of increasing complexity
* note on non-perturbative correction to bulk modulus for $\alpha > 0$
    - bulk modulus can still vanish for $\alpha < 0$ if $K_0$ is small, etc.

This chapter is concerned with the different stages of development of the theory of classical criticality on a compressible lattice,
at least as far as we can learn something from it in pursuit of our later goal of describing the corresponding case for quantum phase transitions.

In the first section TODO early developments in the field are discussed, mostly based on arguments brought forth by [Domb] TODO and [Rice] TODO.
The second section then presents the more general hidden variable theory by [Fisher] TODO.
So far these are mostly general arguments from the perspective of thermodynamics,
i.e. they do not write down a microscopic theory for the lattice coupling.
This was first done by [LarkinPikin] TODO who analyze a modified Baker-Essam model [cite] and integrate out the phonons,
mapping the problem on an effective Landau theory that suggests a first order transition.
This procedure is the subject of the third section TODO
and later in TODO we also discuss why this approach fails for the quantum phase transition.
Even though the problem might seem solved after the arguments from Larkin and Pikin,
the same model with integrated out phonons was later subjected to the RG treatment by [Sak,Bruno+Sak] TODO,
finding essentially the same result.
Both of these work however suffer from the same restriction:
Integrating out phonons demands a choice of boundary conditions,
or equivalently a choice of thermodynamic ensemble.
This restriction was overcome by the more general approach of [Bergman+Halperin]
who chose to simply not integrate out phonons and instead renormalize the theory as it is.
Their theory has the benefit of incorporating both fixed and open boundary conditions,
i.e. it predicts the outcome of experiments performed at constant pressure or constant volume.
Additionally, it allows the treatment of anisotropies.
[Bergman+Halperin]s work will be discussed in the fourth section and work as a blueprint for the quantum critical theory.

## Thermodynamics of phase transitions on compressible lattices
It is often the case for continuous phase transitions that some thermodynamic quantities may diverge
upon approaching the critical point.
In case the critical exponent $\alpha$ is positive, this is also true for the specific heat.
The free energy as a function of the tuning parameter is then generically of the form
$$
	\mathcal{F}_0(r) = A r^{2-\alpha} + \dots
$$ {#eq:non-analytic-landau-theory}
such that $C_V = \partial_r^2 \mathcal{F}_0 = A r^{-\alpha}$.
We have omitted logarithmic corrections which only become important when $\alpha = 0$,
such is the case for an $O(N)$ model in $d=4$ dimensions, as seen in [@sec:example-phi4],
but also other examples like an Ising magnet in $d=2$ dimensions.
In such cases we may write $C_V \propto (\log r)^{-\tilde{\alpha}}$,
and if $\tilde\alpha > 0$ the specific head diverges logarithmically.
Here, we only discuss $\alpha \neq 0$, but all results are strait forwardly generalized.
<!--TODO: cite Larkin-Pikin, they handle the logarithmic case-->

Question: If a phase transition on a rigid lattice is described by $\mathcal{F}_0$,
what are the consequences of switching to finite compressibility?
More concretly the coupling to the lattice may change the universality class and therefore the critical component
from the rigid system $\alpha$, $\beta$, $\gamma$, $\dots$
to the modified $\alpha'$, $\beta'$, $\gamma'$, $\dots$

TODO: introduce here free energy of the coupled system $\mathcal{F}$
	- Compression makes interactions stronger, order at higher $T$
	- stress and strain are conjugate variables, equivalent to pressure and volume
	- stress is a generalized force, strain is a generalized ?
	- reference elasticity chapter

When applying hydrostatic pressure,
equivalent to a uniform stress $\sigma_{ij} = \sigma \delta_{ij}$,
the resulting volume change is given by
$$
	\mathcal{E} \equiv \langle\tr\{\strain\}\rangle
		= - \frac{\partial\mathcal{F}}{\partial\sigma}
		\sim \frac{\Delta V}{V} \;.
$$
Here, we use the symbol $\mathcal{E}$ for the thermodynamic strain variable,
while $\strain$ is reserved for the microscopic field.
At constant pressure/stress we can define the compressibility
which is essentially the strain-strain correlation function
$$
	\kappa = - \frac{\partial\mathcal{E}}{\partial\sigma}
		= \frac{\partial^2 \mathcal{F}}{\partial \sigma^2}
		= \langle\tr\{\strain\}^2\rangle - \langle\tr\{\strain\}\rangle^2
$$
When operating at constant volume this imposes the constraint
$$
	\frac{\partial\mathcal{F}}{\partial\sigma}
		%= - \frac{1}{\mathcal{Z}} \frac{\partial\mathcal{Z}}{\partial\sigma}
		= 0
$$
The idea is that insead of externally applying pressure,
the volume/strain of the system is set by ensuring appropriate boundary conditions,
which causes internal stresses to develop according to hooks law ([@eq:hooks-law]).
$$
	\frac{\partial\mathcal{F}}{\partial\mathcal{E}}
		= - \langle \tr\{\sigma\} \rangle
		= -C_{iikl} \langle \strain_{kl} \rangle
		= -K \langle \tr\{\strain\} \rangle
$$
The appropriate response function is then the thermal bulk modulus, given by
$$
	K = -\frac{\partial^2 \mathcal{F}}{\partial \mathcal{E}^2}
$$
TODO: argue that $K \propto r^{-\alpha}$

* Constant field/force vs. constant state variable
* Fisher renormalized exponents
* criterion $\alpha > 0$
    * harris criterion

Free energy of the coupled system
$$
	\mathcal{F}(r, \sigma) = \mathcal{F}_0(\tilde{r}(r, \sigma)) + g(r, \sigma)
$$
with the assumption that $\tilde{r}$ and $g$ are well behaved functions.
$$
	\frac{\partial \mathcal{F}}{\partial \sigma} = \frac{\partial \mathcal{F}_0}{\partial r} \frac{\partial \tilde{r}}{\partial \sigma} + \frac{\partial g}{\partial \sigma}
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

![Constant pressure vs. constant volume. Image from [@Fisher_1968]](figures/Fisher_renormalization.svg)

## Larkin-Pikin instability
<!--TODO: better title?-->

* Start with microscopic model
* Integrating out phonons
* effective landau theory with shifted tuning parameter
	- Apply reasoning from previous section
* at constant pressure: first order transition expected from landau theory
* at constant volume: second order transition, Fisher renormalized exponents are recovered

Larkin and Pikin 
$$
\begin{aligned}
    \mathcal{S} = \int d^dx \bigg(\frac12 &\phi^T(- c^2\nabla^2 + r)\phi + \frac{u}{4!} (\phi^2)^2 \\
     &+ \frac12 \left(K - \frac2d\, \mu\right) \tr\{\strain\}^2 + \mu \tr\{\strain\strain\}
     + \lambda \tr\{\strain\} \phi^2
    \bigg)
\end{aligned}
$$
integrating out strain has some subtlety here.
TODO: refer to sec in chap 01, singularity around $q=0$ [@sec:dynamics-micro-macro]
Strain propagator in the isotropic case
$$
	\langle \tr\strain \tr\strain \rangle_0
		= \langle \tr E \tr E \rangle_0 + \langle (\nabla\cdot\u) (\nabla\cdot\u) \rangle_0
		= \frac1K \delta(q) + \frac{1}{\rho c_l^2}
		% TODO: correct Fourier transform
$$
result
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
		\left(\frac{\lambda^2}{2K} - \frac{\lambda^2}{2\rho c_l^2}\right) > 0 & \mathcal{E} = \text{const.}
	\end{cases}
$$
$$
	\Psi^2 = \int d^dx \phi^2
$$
Hubbard-Stratonovich transformation with auxillary field $\xi$
$$
	e^{v V^{-1} (\Psi^2)^2} = \int d\xi e^{-\frac{\xi^2V}{4v} - \xi\Psi^2}
$$

$$
	\mathcal{Z} = \int d\xi \int \mathcal{D}\phi\; e^{-\mathcal{S}_0(r+\xi) -\frac{\xi^2V}{4v}}
		= \int d\xi\; e^{-\mathcal{F}_0(r+\xi) - \frac{\xi^2V}{4v}}
$$
Identify with Fishers functions $\tilde{r} = r + \xi$ and $g(r, \xi) = - \frac{\xi^2V}{4v}$, $\xi = \mathcal{E}$, Hubbard-Stratonovich field has physical meaning of thermodynamic strain variable

TODO: first order transition?

TODO: why does fisher not see the first order transition that becomes appearent here?

## Renormalization group approach on an anisotropic cubic lattice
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

Feynman diagrams?

Strain propagator in the general case
$$
	\langle \strain_{ij} \strain_{kl} \rangle_0
		= \langle E_{ij} E_{kl} \rangle_0 + \langle \partial_i u_j \partial_k u_l \rangle_0
		= C^{-1}_{ijkl} + q_i D^{-1}_{jk}(q) q_l
$$
Where $D$ is the dynamical matrix as defined in TODO.
In the isotropic case
$$
	D^{-1}_{ij}(q) = \frac{\delta_{ij}}{c_l^2 q^2} + \frac{\delta_{ij} - \hat{q}_i\hat{q}_j}{c_t^2 q^2}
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

## Discussion
There are two approaches in the literature:
[@Sak1974] (also see [@BrunoSak1980]) starts from the Larkin-Pikin action
that results from integrating out strain [@eq:larkin-pikin-effective-action]
and performs an RG analysis that includes the non-local interaction $v$.
The second approach, applied by [@BergmanHalperin1976], is to simply take the original action,
including elastic degrees of freedom, as it is and perfoming the RG procedure on the displacement field as well.
This has several advantages: For one, it show transparently the 

* Point out typo in sak
