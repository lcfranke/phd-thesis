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
mapping the problem on an effecive Landau theory that suggests a first order transition.
This procedure is the subject of the third section TODO
and later in TODO we also discuss why this approach fails for the quantum phase transition.
Even though the problem might seem solved after the arguments from Larkin and Pikin,
the same model with integrated out phonons was later subjected to the RG treatment by [Sak,Bruno+Sak] TODO,
finding essentially the same result.
Both of these work however suffer from the same restriction:
Integrating out phonons demands a choice of boundary conditions,
or equivalently a choice of thermodynamic ensamble.
This restriction was overcome by the more general approach of [Bergman+Halperin]
who chose to simply not integrate out phonons and instead renormalize the theory as it is.
Their theory has the benefit of incorporating both fixed and open boundary conditions,
i.e. it predicts the outcome of experiments performed at constant pressure or constant volume.
Additionally, it allows the treatment of anisotropies.
[Bergman+Halperin]s work will be discussed in the fourth section and work as a blueprint for the quantum critical theory.

## Criterion for non-perturbative elastic coupling
* Renormalization of bulk modulus
* critreon $\alpha > 0$
    * harris critreon
* Cite Rice/Domb
* Plot?

TODO: actually read/have a look at Rice/Domb

## Fisher's hidden variable theory
* non-analytic landau theory/specific heat anomaly
* coupling to some hidden variable/pair of conjugate variables
* Constant field/force vs. constant state variable
* Fisher renormalized exponents

![Constant pressure vs. constant volume. Image from [@Fisher_1968]](figures/Fisher_renormalization.svg)

## Larkin-Pikin instability
* Integrating out phonons
* effecive landau theory with shifted tuning parameter
* at constant pressure: first order transition expected from landau theory
* at constant volume: second order transition, Fisher renormalized exponents are recovered

## Renormalization group approach
* Begman Halperin
    * RG equations of the coupled system
    * angle dependent elastic coupling can be used to describe anisotropy in C tensor (coupling still needs to be isotropic), $\lambda^2$ is then renormalized as a function of $\Omega$
    * $u$-$\lambda^2$ diagram
    * new fixed point with Fisher renormalized exponents
    * Fixed point is never reached if macroscopic instability is not avoided, bc bulk modulus flows to negative values
    * anisotropy causes microscopic instability

* Briefly discuss Bruno Sak
    * Point out typo in sak

Model with anisotropic elastic constants
$$
    \mathcal{S} = \int d^dr \bigg(\frac12 \phi^T(- c^2\nabla^2 + r)\phi + \frac{u}{4!} (\phi\cdot\phi)^2
     + \lambda \tr\strain \phi^2
     + \frac12 \strain_{ij} C_{ijkl} \strain_{kl}
    \bigg)
$$
Cubic system, anisotropy/angle dependent sound velocity

Feynman diagrams?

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
    \frac{d\tilde{u}}{dl} &= \epsilon\tilde{u}
        - \frac{N+8}{2\pi^2} \tilde{u}^2 \\
    \frac{d\tilde{\lambda}^2}{dl} &= \epsilon \tilde{\lambda}^2
        - \frac{N+2}{\pi^2} \tilde{u} \tilde{\lambda}^2
        - \frac{N}{2\pi^2} \tilde{\lambda}^4 \\
\end{aligned}
$$
RG Flow diagrams
