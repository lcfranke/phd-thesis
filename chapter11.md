\part{Criticality in Elastic Media}

\def\DiagramScale{0.5}


# Introduction to the theory of critical phenomena

In most situations in our every day lives,
regular thermodynamics is sufficient to explain what is happening around us.
This is because a fundamental assumption of thermodynamics is satisfied:
Fluctuations do not matter in the thermodynamic limit.
However, in the vicinity of a continuous phase transitions this is different.
Here, Fluctuations do change the macroscopic behaviour of the system.

* Diverging correlation length in continuous phase transition
    * Example ising model: As the system comes closer to the transition, there will be larger and larger patches of corrlated spins. finally, in the ordered phase the whole system is correlated are argbitrary distances
* As correlation length diverges the physics is renormalized because degrees of freedom that are within one correlation length of one another act as one entity
* Consequence is universality
    * critical endpoint in the liquid-vapor transition equivalent to Ising model transition, same universality class
    * Only symmetry of the order parameter and spatial dimension changes univeral behaviour
    * Universality classes define the asymptotic scaling behaviour of physical quantities close to the transition

The purpose of this chapter is to give a brief introduction to a theoretical approach
for describing critical phenomena.
Only concepts that are needed in later chapters will be introducted.

The physics of classical phase transitions,
the Landau theory and RG picture will be introducted in section [@sec:field-landau-theory],
as it important context for the discussion in chapter [@sec:classical-criticality-review].
For the treatment of quantum phase transitions,
the tool of imaginary time formalism is introducted in section [@sec:imaginary-time].
These tools are then applied to a basic $\phi^4$ theory in section [@sec:example-phi4],
as a baseline for comparison with later result when we extend the theory with elastic coupling.
TODO: cubic fixed point section

For a more in-depth discussion of the physics of quantum phase transitions
with histocial and experimental perspectives see [@Sachdev_2011].
For details on the mathematical subtleties of the renormalization group method I recommend [@ZinnJustin_1989].


## Field theory and Landau theory {#sec:field-landau-theory}

In statistical mechanics the thermal expectation value of an observable is given by the sum over all states weighted with the probability of the particular state being realized.
In field theory, where states described by a function of time and space, the field $\phi$,
we use the path integral representation of this sum
$$
    \langle O \rangle = \frac{1}{\mathcal{Z}} \int \mathcal{D}\phi\; O(\phi)\; e^{-\mathcal{S}[\phi]} \;,
$$ {#eq:observable-path-integral}
where $O(\phi)$ is the value of the observable in the particular state $\phi$ and $\mathcal{Z}$,
the normalization factor, is called the *partition function*.
It is given by
$$
    \mathcal{Z} = \int \mathcal{D}\phi\; e^{-\mathcal{S}[\phi]} \;.
$$ {#eq:partition-function}
The symbol $\mathcal{D}\phi$ represents the integration over all possible field configurations.
It can be understood as the limit of infinitely many integrals over independent variables,
representing a discretized version of the field.
<!--
   -The mathematical rigor of this limit is at the time of writing still a subject of active research.
   -We not discuss these subtleties here and instead simply profit from its usefulness.
   -TODO: rewrite these two sentences
   -->

The action is assumed to be an analytical function(al)
that can be expanded in powers of $\phi$ and its derivatives.
In a conventional naming of the parameters
$$
    \mathcal{S}[\phi] = \int d^dx \left(\mathrm{const.} + h\phi + \frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2 + \dots\right) \;.
$$
The constant in $0^\text{th}$ order only leads to a constant factor
in both enumerator and denominator of equation [@eq:observable-path-integral] that cancels
and therefore doesn't change observable outcomes.
The $1^\text{st}$ order describes such an external field $h$,
which can be used as an experimental knob to probe the system.
It will cause a finite value of $\langle \phi \rangle$, even in the disorderd phase.
An important quantity describing this response of the system to an applied field is the susceptibility.
It is given by
$$
    \chi = \partial_h \langle\phi\rangle = \langle \phi^2 \rangle \;,
$$
which is exactly the correlation function of the field $\phi$.

Another important experimental knob is the tuning parameter $r$,
which gives in a sense the "distance" to the critical point.
Only at positive $r$ is the expansion of $\mathcal{S}$ around a stable minimum.
If $r$ becomes negative an instability may develop,
sponatneously breaking symmetry. (TODO: at $h = 0$)
For classical phase transitions we can assume $r \propto T-T_c$.

The thermodynamic quantity connected to $r$ is the specific heat $C_V$, defined by
$$
    C_V = T \frac{\partial^2 \mathcal{F}}{\partial T^2} \;,
$$
which we can calculate as
$$
    \frac{\partial^2 \mathcal{F}}{\partial T^2}
        \propto \frac{\partial^2 \mathcal{F}}{\partial r^2}
        = T \partial_r^2 \log\mathcal{Z}
        = \langle \phi^4 \rangle - \langle \phi^2 \rangle^2
$$ {#eq:density-density-correlation}
density-density correlation

If we were to take the point of view that fluctuations do not matter,
as will be the case to high enough dimension,
then instead of integraing over all possible states $\phi$,
the system can be sufficiently described to be in one particular state $\psi$,
at which it is at equilibrium.
Thermodynamics suggest that this should be the state which minimizes the free energy
$$
    \mathcal{F} = U - TS \;.
$$
The free energy is connected to the partition function via $\mathcal{F} = - \frac1\beta \log\mathcal{Z}$
and the expression for $\mathcal{F}$ can be found via the saddle point approximation of the integral $\mathcal{Z}$
$$
    \mathcal{F} \approx \mathcal{S}[\psi] \;,
$$
where $\psi$ is now defined by
$$
    \frac{\delta \mathcal{S}}{\delta \psi} = 0 \;.
$$ {#eq:landau-minimization}
From a phenomenological point of view we might have just stated by expanding $\mathcal{F}$ in $\psi$ and arrived at the same expression
$$
    \mathcal{F} = \int d^dx \left( \frac12 (\nabla\psi)^2 + \frac12 r \psi^2 + u \psi^4 + \dots \right) \;.
$$
Using [@eq:landau-minimization] we can determine $\psi$ and are left with a function $\mathcal{F}(r, u, \dots)$ of the parameters,
which can then be used to calculate thermodynamic quantities.


## The renormalization group idea {#sec:rg-idea}

The term "Renormalization Group" (RG) is somewhat misleading.
Despite its name, the RG is not a group in the mathematical sense because it does not satisfy the group axioms.
Additionally, even though the concept of renormalization is related to RG,
it is neither necessary nor sufficient for applying the RG procedure.
The primary goal of the RG is to describe second-order phase transitions,
where fluctuations become significant as the system approaches the critical point.
<!--TODO: phrasing-->

At second-order phase transitions, the correlation length $\xi$ diverges as the system approaches the critical point.
Precisely at the critical point, the correlation length becomes infinite, leading to scale invariance and self-similarity.
This scale invariance implies that physical quantities follow power laws dictated by fundamental scaling relations.
Here, we first introduce the mathematical framework
that allows for the treatment of thermal and quantum fluctuations.
Later we discuss critical exponents and the application to a simple model.
<!--TODO: move this paritially to previous section?-->

Let us com back to the action
$$
    \mathcal{S}[\phi] = \int d^dx \left(\mathrm{const.} + h\phi + \frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2 + \dots\right) \;.
$$
If the action only has quadratic terms, [@eq:partition-function] is a Gaussian integral
and everything can be calculated explicitly.
However, as soon as interactions are introduced the problem is no longer solvable analytically
and we have to resort to perturbation theory in order to make progress.
As a point of reference we present the Gaussian theory first and relate all subsequent results to that theory.
$$
\begin{aligned}
    \mathcal{S}_G[\phi] &= \int d^dx\; \frac12 \left(r \phi^2 + c^2 (\nabla\phi)^2\right) \\
        &= \int \frac{d^dk}{(2\pi)^d}\, \frac12 (c^2 k^2 + r) \phi^2
\end{aligned}
$$
An important quantity to consider is the two point correlation function,
which tracks how the order parameter at different points in space is correlated.
In Fourier space it is easy to see that
$$
  \langle \phi_k \phi_{-k} \rangle_G = \frac{1}{c^2 k^2 + r} \;.
  % TODO: omega dependence?
  % maybe start with classical form and introduce imaginary time later
$$
Transforming back to real space in three dimensions gives the results
$$
  \langle \phi(x) \phi(0) \rangle_G = \frac{1}{4\pi} \frac{e^{-\sqrt{r}x}}{x} \;.
$$
This shows that at finite $r$ the system has an intrinsic length scale,
the correlation length $\xi = r^{-\frac12}$.
It is defined by the long distance behaviour of the correlation function
$\langle \phi(x) \phi(0) \rangle \propto e^{-\frac{x}{\xi}}$ as $x\to\infty$.
If $r$ vanishes, the correlation length diverges,
there is no intrinsic length scale anymore.
The correlation function then becomes a power law at large distances,
specifically $x^{-1}$ in three dimensions.
More generally $x^{2-d}$ in $d$ dimensions.

In general there will be interactions and the correlation function will not be so simple,
but if the interactions are small enough to treat them perturbatively,
it makes sense to describe the system relative to its Gaussian counterpart.

In case of an Ising type symmetry, where $\phi \to -\phi$ leaves the action invariant,
all odd orders must vanish, except in the presence of external fields,
which explicitly break the symmetry.
Consider the action
$$
    \mathcal{S}[\phi] = \int d^dx \left(\frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2 + u \phi^4 + \dots\right)
$$ {#eq:action-general-dots}
where $u$ as well as all higher order coefficients are small.
The integral goes over an infinite, continuous space.
Therefore, rescaling $x = b x'$ should not change the physics,
provided there is no intrinsic length scale.
If this is true, then the function $\phi$ and the parameters $h$, $r$, $c$, $u$, $\dots$ must scale appropriately
in order for $\mathcal{S}$ to not depend on the scaling factor $b$.

Let $\phi(x) = b^{-s_\phi}\phi(bx)$, where $s_\phi$ is scaling dimension of $\phi$.
We can then restore the original for of the action by defining
$$\begin{aligned}
    \phi(x) &= \phi'(x/b) \\
    h &= b^{s_\phi-d}h' \\
    r &= b^{2s_\phi-d}r' \\
    c^2 &= b^{2s_\phi-d-2}c'^2 \\
    u &= b^{4s_\phi-3d}u'
\end{aligned}$$
after which we obtain again [@eq:action-general-dots], but with primed symbols.
We can learn from this that the above parameters of the action are, in general, scale dependent.

We must now make a choice.
Since a constant factor in the action does not affect any observable outcomes, and $b$ to any power is a constant in this regard,
we have the freedom to eliminate one of the above scaling relations.
This choice is called the *RG condition* and will effectively set $s_\phi$.
The other relations will then tell us how the parameters scale relative to the one we keep fixed.
A common choice is to fix $c^2$, which implies $s_\phi = (d-2)/2$.
This is consistent with our earlier result for  $\langle \phi(x) \phi(0) \rangle_G$,
which scales with $2s_\phi = d-2$ at long distances.

The other parameters can now be classified according to their scaling dimension.
If the scaling dimension is positive, the parameter is called *relevant*.
If it is negative, the parameter is *irrelevant*.
If it vanishes, the parameter is *marginal*.
For example
$$
    \frac{d\log r}{d\log b} = 2\;,
$$
which means $r$ is relevant in any dimension (relative to the Gaussian fixed point).
In other cases the scaling dimension may depend on the dimension, such as
$$
    \frac{d\log u}{d\log b} = 4-d\;.
$$
We see that $u$ is relevant in $d < 4$.
In this case the $\phi^4$ term will have a strong influence on the critical behavior.
It is irrelevant for $d > 4$,
in which case $u$ will eventually become negligable at large enough scales
and we end up with a Gaussian theory again.
In the marginal case, $d = 4$, we can not make a statement about the effect the $\phi^4$ term has on the critical behavior from this superficial argument.
We will be able to say more about this in a later section.

In general the correlation function may scale differently from the Gaussian theory at the critical point.
With perturbative RG the $\phi$ may also have an anomalous scaling dimension, relative to the Gaussian one
$$
    2s_\phi = d - 2 + \eta
$$
where $\eta$ is the *anomalous dimension*.
Often the anomalous dimension is expressed as a so called $Z$-factor, with $Z_\phi = b^\eta$.
As we have seen in a Gaussian theory we have $Z_\phi = 1$.
The number $\eta$ is one of the critical exponent.

From the above arguments we can already calculate all the critical exponents for the Gaussian theory.
The anomalous dimension, as described above is
$$
    \eta = \frac{d\log Z_\phi}{d\log b} \qquad \eta_G = 0
$$
The correlation length exponent, defined by $\xi \propto r^{-\nu}$, is
$$
    \nu = \left(\frac{d\log r}{d\log b}\right)^{-1} \qquad \nu_G = \frac12
$$
The specifically heat exponent, defined by $C_V \propto r^{-\alpha}$
is connected to the correlation length exponent via the hyperscaling relation
$$
    \alpha = 2 - \nu d \qquad \alpha_G = 0 \;.
$$
Hyperscaling is a consequence of the free energy, $\log\mathcal{Z}$,
being an extensive quantity, while the only relevant length scale is the correlation length $\xi$.
Therefore it must hold $\log\mathcal{Z} \propto \xi^{-d} \propto r^{\nu d}$,
but also $\log\mathcal{Z} \propto r^{2-\alpha}$ by definition.

The analysis in later chapters will focus on the three exponents $\alpha$, $\nu$ and $\eta$,
but for completeness the remaining canonical exponents are given here.
The susceptibility scales like $\chi(k=0) \propto r^{-\gamma}$,
but previously we established $\chi(k \to 0) \propto \xi^{2-\eta} \propto r^{-(2-\eta)\nu}$,
therefore
$$
    \frac\gamma\nu = 2 - \eta \qquad \gamma_G = 1
$$
In the ordered phase the order parameter depends on the tuning parameter
with $\langle \phi \rangle \propto r^\beta$.
From the scaling relation for $\phi$ we know $\phi'(x') = e^{(d-2+\eta)\ell/2} \phi(x)$.
If we evaluate this at $\ell^* = \log\xi$ we get
$$
    \beta = (d - 2 + \eta) \nu /2 \;.
$$
On the other hand, considering the effect of an externally applied field at the critical point $r=0$,
with a power law of the form $\langle \phi \rangle \propto h^{\frac1\delta}$,
we get
$$
    \frac{\delta}{1+\delta} = \frac1d \frac{d\log h}{d\log b} \qquad \delta_G = 3
    % TODO: maybe relate to eta instead y_h = (d+2-\eta)/2
$$
<!--
   -TODO: maybe point out pattern\
   -$\partial_h \log\mathcal{Z}|_{h=0} \propto r^\beta$\
   -$\partial_h \log\mathcal{Z}|_{r=0} \propto h^\delta$\
   -$\partial_r \log\mathcal{Z}|_{h=0} \propto \partial_h^2 \log\mathcal{Z}|_{h=0} \propto r^\gamma$\
   -$\partial_r^2 \log\mathcal{Z}|_{h=0} \propto r^\alpha$
   -->
Overall, we can conclude that with all the scaling relations
calculating two exponents from the RG equations is enough in order to fix the complete critical behavior.
For example, calculating $\eta$ from the RG equation for $Z_\phi$ and $\nu$ from the RG equation for $r$


## Perturbative momentum space RG

As the system approaches criticality,
the correction length diverges and the system becomes more and more self-similar.
We want to use this fact by mapping the theory onto a scaled version of itself
and analyze the properties of this mapping
in order to find out how the system parameters are renormalizabled within correlated domains.
There are many ways to produce such mappings,
but a common way is to go to momentum space and integrate out the small wavelength/large momentum modes.
This produce was first introduced by [@Wilson_1972].

TODO: check if this is the correct paper to cite

Here, it becomes important that the momentum integral in $\mathcal{S}$ only goes up to some cutoff $\Lambda$.
In a solid with lattice constant $a$ it is reasonable to assume $\Lambda \sim \frac1a$,
but it should not matter much, since we are only interested in the cutoff independent physics.
We split the fields into modes that are on a momentum space shell between the original and rescaled cutoff $\Lambda/b < \Lambda$,
which we want to integrate out, and the longer wavelength modes, which will remain.
$$
    \phi_k = \phi_k^< + \phi_k^>
    % TODO: maybe rewrite with Heavyside function
$$
with the piecewise defined functions
$$
    \phi_k^< = \begin{cases}
        \phi_k & \text{for $0 <k < \Lambda/b$} \\
        0 & \text{for $\Lambda/b < k < \Lambda$}
    \end{cases}
    \qquad \phi_k^> = \begin{cases}
        0 & \text{for $0 <k < \Lambda/b$} \\
        \phi_k & \text{for $\Lambda/b < k < \Lambda$}
    \end{cases}
$$
Inserting this into the action we can rearrange it as
$$
    \mathcal{S}[\phi] = \mathcal{S}_G[\phi^<] + \mathcal{S}_G[\phi^>] + \mathcal{S}_\mathrm{int}[\phi^<, \phi^>]
$$
where $\mathcal{S}_G$ contains all terms up to the Gaussian level.
Since $\phi^< \phi^>$ is zero everywhere, the theory separates up to this level.
Our goal is now to rewrite the theory as an action for only $\phi^<$ by averaging over $\phi^>$
$$
\mathcal{Z} = \int \mathcal{D}\phi^<\,\mathcal{D}\phi^>\; e^{-\mathcal{S}_G[\phi^{<}]} e^{-\mathcal{S}_G[\phi^{>}]} e^{-\mathcal{S}_\mathrm{int}[\phi^<, \phi^{>}]}
        \equiv \int \mathcal{D}\phi^<\; e^{-\mathcal{S}'[\phi^{<}]} \;,
$$
where the new action $\mathcal{S}'$ is
$$
    \mathcal{S}'[\phi^<] = \mathcal{S}_G[\phi^<] - \log \left\langle e^{-\mathcal{S}_\mathrm{int}[\phi^<, \phi^>]} \right\rangle_G^> - \log \mathcal{Z}_G\;.
$$ {#eq:reexponentiation-action}
The average here is with respect to the Gaussian theory for $\phi^>$
$$
    \left\langle \dots \right\rangle_G^> = \frac{1}{\mathcal{Z}_G} \int \mathcal{D}\phi^>\; (\dots)e^{\mathcal{S}_G[\phi^{>}]} \;,
$$
In general it is not possible to calculate an integral of this form exactly.
Assuming the interaction is small, we can expand the exponential function
$$
    \left\langle e^{\mathcal{S}_\mathrm{int}[\phi^<, \phi^>]} \right\rangle_G^> = \sum_n \frac{1}{n!}\left\langle \left(\mathcal{S}_\mathrm{int}[\phi^<, \phi^>]\right)^n\right\rangle_G^>
$$
and using Wick's theorem at each order.
$$
    \left\langle \phi_{i_1} \dots \phi_{i_n} \right\rangle_G^>
        = \sum_P \left\langle \phi_{P(i_1)} \phi_{P(i_2)} \right\rangle_G^> \dots \left\langle \phi_{P(i_{n-1})} \phi_{P(i_n)} \right\rangle_G^>
    % TODO: maybe show wick's theorem?
$$

TODO: diagramatics, linked cluster, 1 particle irreducable diagrams
    the log in [@eq:reexponentiation-action] is the reason why we are allowed to consider only connected diagrams, linked cluster theorem

$$
    G^{-1} = G_0^{-1} - \Sigma
$$
Derive corrections to couplings

In order to bring the theory back the original phase space we need to scale the momenta
such that $\Lambda/b$ is the new cutoff.
So we write $k' = k/b$ and $\phi'_k = \phi_{k/b}$.

[@sec:rg-idea]

If the theory is renormalizable, we end up with the same action as before, just with the primed quantities
$$
    S'[\phi'_{k'}] = S[\phi_k] \;.
$$
We can then reason that in a scale invariant theory the parameters of $S$ ($r$, $c$, $u$, $\dots$)
must be the same as their primed counterpart.
$$
    r = b^{2s_\phi -d} (r + \text{diagramatic corrections})
$$
Find the flow equations of the parameters by considering infinitesimal rescaling $b = 1 + d\ell$ (or $b = e^\ell$)
and calculate derivatives with respect to $\ell$ then give the flow equations.
$$
    \frac{dr}{d\ell}\Big|_{\ell=0} = (2s_\phi - d) r + \frac{d(\text{diagramatic corrections})}{d\ell} + \mathcal{O}(d\ell)
$$


## Imaginary time formalism for quantum criticality {#sec:imaginary-time}

* "sum over histories" (feynman path integral)
    * in statistical mechanics all microstates are assumed to be equally likly and uncorrelated
    * at zero temperature the fluctuations are quantum mechanical time evolution
    * the sum is therefore over all histories of time evolution
    <!--* similar to double slit experiment where it is not -->
    * the coherent evolution is only valid within the (quantum mechanical) coherence time
    * at finite temperature the time evolution is cut off at the thermalization time
        * hence the compactification along $\tau$
    * if t_therm > t_co the system behaves essentially quantum mechanical
    * if $t_therm < t_co$ there is a complex, but universal, interplay between quantum and thermal fluctuations

Partition function of the quantum system
$$
    \mathcal{Z} = \tr\{e^{-\beta H}\}
    % TODO: partition function
$$
Time evolution operator
$$
    U = e^{-i H t}
$$
equivalence
$$
    \mathcal{Z} = \tr\{ U(-i\beta) \} % TODO: actually time ordering and integals are involved
$$
* dynamical exponent
* in this text we only consider zero temperature (imaginary time unbounded)
* $Z$-factor

* Quantum classical mapping?


## Example: Lorentz-invariant $\phi^4$-theory to one loop order {#sec:example-phi4}

In this section we perform the RG procedure for a Lorentz-invariant $O(N)$ symmetric $\phi^4$ theory as baseline example.
The action for a $N$ component vector field $\phi$ is then
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \phi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\phi + \frac{u}{4!} (\phi\cdot\phi)^2\right) \;.
$$
For $N = 1$ this model is of the Ising universality class, $N = 3$ corresponds to a Heisenberg model.

The $\phi^4$ interaction is the most generic extension to the Gaussian model.
It is also interesting because this interaction is marginal in $3+1$ dimensions,
a common case for Quantum critical points.

The propagator is an $N\times N$ matrix. Here the bare propagator is already diagonal
$$
    G^{(0)}_{ij}(q, \omega) \equiv \langle \phi_{i,q,\omega}\phi_{j,-q,-\omega} \rangle_0
        = \frac{\delta_{ij}}{\omega^2 + c^2q^2 + r}
$$
At one loop order we only have to look at the first order diagram
$$
\begin{aligned}
    \diagramPhiSelfEnergyV \quad&=\quad \diagramPhiSelfEnergyVTadpole \quad+\quad \diagramPhiSelfEnergyVRainbow \\
    \Sigma^{(1)}_{ij} &= - 2 \frac{u}{4!} \left(2\delta_{ij} \int_{q,\omega} G_{kk} + 4\int_{q,\omega} G_{ij}\right) \\
         &= - \frac{u}{4!}(4N\delta_{ij} + 8\delta_{ij}) \int_{q,\omega} \frac{1}{\omega^2 + c^2q^2 + r} \;,
\end{aligned}
$$
where we used the shortcut
$$
    \int_{q,\omega} = \int_{-\infty}^\infty \frac{d\omega}{2\pi}\int \frac{d^dq}{(2\pi)^d} \;.
$$
The integral in $d = 3$ dimensions is
$$
\begin{aligned}
    I_1 = \int_{q,\omega} \frac{1}{\omega^2 + c^2k^2 + r}
        = \int \frac{d^3k}{(2\pi)^3} \frac12 \frac{1}{\sqrt{c^2k^2 + r}}
        = \frac{1}{(2\pi)^2} \int_0^\Lambda dk \frac{k^2}{\sqrt{c^2k^2 + r}} \;.
\end{aligned}
$$
Since we are only interested in the physics close to criticality ($r=0$) we can expand $I_1$ in small $r$,
which gives up to first order first order
$$
    I_1 = \frac{1}{8\pi^2 c^3} \left(c^2\Lambda^2 - r\log\Lambda\right) \;.
$$

* on ignoring the $\Lambda^2$ term
    * susceptibility $\chi = \langle \phi^2 \rangle$
    * transition is at $\chi^{-1} = 0$
    * with self energy correction the pole gets shifted
    * redefine $r$ to account for shift
* alternativly: $\tilde{r} = r - \Sigma|_{r=0}$

Similarly the correction to the vertex function $\Gamma$
has the first non-trivial contribution is
$$
\diagramVCorrectionVV{}{}{}{}
    = \diagramVCorrectionVVLoop{}{}{}{}{}{}{}{}
    + \diagramVCorrectionVVPenguin{}{}{}{}{}{}{}{}
    + \diagramVCorrectionVVBox{}{}{}{}{}{}{}{}
$$
$$
\begin{aligned}
    \Gamma^{(2)}_{ijkl} &= \frac12 \left(\frac{u}{4!}\right)^2 \left(2^3\delta_{ij} \delta_{kl} \int_{q,\omega} G_{mn} G_{mn} + 2^5\delta_{ij} \int_{q,\omega} G_{km} G_{ml} + 2^5 \int_{q,\omega} G_{ik} G_{jl}\right) \\
         &= \frac12 \left(\frac{u}{4!}\right)^2 (2^3 N\delta_{ij}\delta_{kl} + 2^5\delta_{ij}\delta_{kl} + 2^5\delta_{ik}\delta_{jl}) \int_{q,\omega} \frac{1}{(\omega^2 + c^2q^2 + r)^2}
\end{aligned}
$$
The remaining integral can be calculated from the previous integral $I_1$ by noticing
$$
    I_2 = \int_{q,\omega} \frac{1}{(\omega^2 + c^2q^2 + r)^2} = -\frac{\partial I_1}{\partial r} = \frac{1}{8\pi^2 c^3} \log\Lambda \;.
$$
Having calculated the corrections to the self-energy and the vertex function,
we can execute step 2 of the RG procedure to write the scaling relations for the parameters of the action
$$
\begin{aligned}
    r' &= b^{2z} \left(r - \frac{u}{6}(N+2) \frac{1}{8\pi^2 c^3} r \log b\right) \\
    u' &= b^{3z-d} \left(u - \frac{u^2}{6}(N+8) \frac{1}{8\pi^2 c^3} \log b\right) \\
    c'^2 &= b^{2z-2} c^2
\end{aligned}
$$
With $z=1$ the equation for $c$ becomes trivial.
This should not be surprising,
since the action was Lorentz-invariant from the start.
Corrections calculated from diagrams that contain only Lorentz-invariant vertices and propagators,
cannot break the invariance.
Therefore, the $k^2$ term must scale as the $\omega^2$ term.

The other two parameters however are modified and taking the derivative with respect to $\ell = \log b$ results in the RG flow equations for $r$ and $\tilde{u} = \frac{u}{2\pi^2 4! c^3}$
$$
\begin{aligned}
    \frac{dr}{d\ell} &= 2 r - (N+2) r \tilde{u} \\
    \frac{d\tilde{u}}{d\ell} &= \epsilon \tilde{u} - (N+8) \tilde{u}^2 \;,
\end{aligned}
$$
where we set $\epsilon = 4-z-d$.
Since we neglected the initial flow dominated by the $\Lambda^2$ correction to $r$ and only look at the asymptotic flow that is eventually dominated by the logarithmic divergencies,
the equation for $r$ always has the trivial fixed point $r^* = 0$.
The equation for $u$ on the other hand has two fixed points:
The *Gaussian fixed point* ($\tilde{u}^* = 0$) and the *Wilson-Fisher fixed point* ($\tilde{u}^* = \epsilon/(N+8)$).

TODO: $\epsilon$ expansion

* perturbation theory around 4 dimensions
* for $d = 4 - \epsilon$ the coupling may pick up a scaling dimension in some order in $\epsilon$
* $u$ marginally relevant if positive or negative

To get a qualitative picture of the RG flow we can linearize the above equations around the fixed points
and investigate their stability.
Around the Gaussian fixed point after inserting $\tilde{u} = \tilde{u}^* + \delta\tilde{u}$ and only keeping linear order in $\delta\tilde{u}$ we have
$$
    \frac{d}{d\ell} \delta\tilde{u} = \epsilon \delta\tilde{u} \;,
$$
with a positive eigenvalue $\epsilon$ indicating an unstable fixed point in the $\tilde{u}$ direction.
Around the WF fixed point on the other hand
$$
    \frac{d}{d\ell} \delta\tilde{u} = (\epsilon - (N+8) \tilde{u}^*) \delta\tilde{u} = -\epsilon \delta\tilde{u} \;,
$$
indicating a stable fixed point.

TODO:

* flow diagram with fixed points? (r-u-diagram maybe)
* critical exponents in first order in $\epsilon$
    * point out $\phi^4$ theory only has finite $\eta$ from order $\epsilon^2$ onwards

$$
    \frac{d}{d\ell} \delta r = \frac1\nu \delta r
        \qquad \nu_\mathrm{WF} = \frac12 + \frac{N+2}{N+8}\epsilon + \mathcal{O}(\epsilon^2)
$$

At the upper critical dimension ($\epsilon = 0$) we can solve the RG flow equations analytically.
For $\tilde{u}$ we get
$$
    \tilde{u}(\ell) = \frac{\tilde{u}_0}{(N+8) \ell + \tilde{u}_0}
$$
Subsequently, for $r$ we get a logarithmic correction
$$
    r \propto  b^{2} (\log b)^{-\frac{N+2}{N+8}} \equiv b^{\frac1\nu} (\log b)^{\frac1{\tilde{\nu}}}
$$
So the scaling is no longer captured by a single critical exponent $\nu = \frac12$,
but additionally one needs to specify the logarithmic scaling
with an exponent $\tilde{\nu} = -(N+2)/(N+8)$.
Similar extensions can be defined for the other critical exponents.

## Cubic anisotropy and cubic fixed point
This example goes beyond the usual textbook basics, but it is discussed in [TODO: cite book here]
and will become important later when we discuss the effect of dipolar interactions.
So far we have considered a model where the action is completely invariant under rotations of $\phi$.
We now extend the model by including a cubic anisotropy term, as is appears for example in ferroelectrics
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \phi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\phi + u (\phi\cdot\phi)^2 + v \sum_i \phi_i^4\right) \;.
$$
Note that here we do not include the conventional factor of $4!$
for reasons that will become apparent later.
The propagator is of course the same as in the isotropic theory
$$
   G^{(0)}_{ij}(q, \omega) = \frac{\delta_{ij}}{\omega^2 + c^2q^2 + r} \;.
$$
Although one could imagine including anisotropy already on the Gaussian level,
this is out of the scope of this text.
TODO: maybe revisit paper that was cited in Chandra 2020

The two interactions $u$ and $v$ can be written as a single vertex
$$
    V_{ijkl} = u \delta_{ij}\delta_{kl} + v g_{ijkl} \;,
    % TODO: maybe change to u/3 (3 permutations)
$$
where $g_{ijlk}$ is $1$ for $i=j=k=l$ and zero otherwise.
The diagrams contributing to self energy and vertex corrections look the same as in the isotropic theory.
However, we must now carefully write down the correct tensor contractions
and identify the remaining terms with the isotropic and anisotropic part of the vertex function
$$
    \Gamma^{(n)}_{ijkl} = \Gamma^{(n)}_u \delta_{ij}\delta_{kl} + \Gamma^{(n)}_v g_{ijkl}\;.
$$
As before, let us start with the self-energy correction
$$
\begin{aligned}
    \Sigma^{(1)}_{ij} &= 2 (2V_{ijkl} + 4V_{iklj})\int_q G_{kl} \\
        &= 2 \big(2(u\delta_{ij}N + vg_{ijkl}\delta_{kl})
            + 4(u\delta_{ik}\delta_{jk} + vg_{iklj}\delta_{kl}) \big) I_1 \\
        &= (4(N + 2)u + 12v) \delta_{ij} I_1
\end{aligned}
$$
where we used
$$
    g_{iklj}\delta_{kl} = g_{ijkl}\delta_{kl} = \delta_{ij}
$$
later we will also need
$$
    g_{ijkl}g_{klmn} = g_{ijmn}
$$
Calculating the vertex correction needs more attention to detail in this case.
Here we label the diagrams to make sure we get the indices right.
$$
\diagramVCorrectionVV{i}{j}{k}{l}
    = \diagramVCorrectionVVLoop{i}{j}{k}{l}{i'}{j'}{k'}{l'}
    + \diagramVCorrectionVVPenguin{i}{j}{k}{l}{i'}{j'}{k'}{l'}
    + \diagramVCorrectionVVBox{i}{j}{k}{l}{i'}{j'}{k'}{l'}
$$
$$
\begin{aligned}
    \Gamma^{(2)}_{ijkl}
        &= \frac12 \left[2^3 V_{iji'k'} V_{j'l'kl} + 2^5 V_{iji'k'}V_{j'kl'l} + 2^5 V_{ii'jk'}V_{j'kl'l}\right]\int_q G_{i'j'}G_{k'l'} \\
        &= \frac12 \big[2^3 (Nu^2\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ij}\delta_{kl} + uvg_{ijkl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ik}\delta_{jl} + uvg_{ikjl} + uvg_{ikjl} + v^2g_{ikjl})\big] I_2 \\
        &= 4\big[((N+8)u^2 + 6uv)\delta_{ij}\delta_{kl} + (12uv + 9v^2)g_{ijkl}\big] I_2 \\
\end{aligned}
$$
Again, we end up with the RG equations
for $(\tilde{u}, \tilde{v}) = (\frac{1}{2\pi^2 c^3} u, \frac{1}{2\pi^2 c^3} v)$
$$
\begin{aligned}
    \frac{dr}{dl} &= 2 r - (N + 2)\tilde{u}r - 3 \tilde{v}r \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u} - (N+8)\tilde{u}^2 - 6\tilde{u}\tilde{v} \\
    \frac{d\tilde{v}}{dl} &= \epsilon \tilde{v} - 12\tilde{u}\tilde{v} - 9\tilde{v}^2
\end{aligned}
$$
in agreement with the literature [TODO: cite book here].
The above equations reduce to the equations for an isotropic $\phi^4$-theory for $\tilde{v} = 0$
as one would expect.
Since $\tilde{v} = 0$ is also a fixed point of the last equation,
the Gaussian and WF fixed points are still present.
There are, however, two new fixed points at $(\tilde{u}*, \tilde{v}*) = (0, \epsilon/9)$ and  $(\tilde{u}*, \tilde{v}*) = (TODO)$.

TODO: flow diagram, fixed point stability, critical exponents
