\part{Criticality in Elastic Media}


# Introduction to the theory of critical phenomena {#sec:intro-critical-phenomena}

In most situations in our every day lives,
regular thermodynamics is sufficient to explain what is happening around us.
This is because a fundamental assumption of thermodynamics is satisfied:
Fluctuations do not matter in the thermodynamic limit.
However, in the vicinity of a continuous phase transitions this is different.
Here, fluctuations do change the macroscopic behavior of the system.
These fluctuations become correlated over longer and longer length scales,
until at the critical point the correlation length diverges
and beyond this point the system acquires long range order.

As the system approaches the critical point from the disordered phase,
correlated regions are forming and getting larger.
At the scale of the correlation length the system behaves according to renormalized system parameters,
as for example a region of correlated Ising spins will behave quantitatively different than a single Ising spin.
The macroscopic details of the system and its interactions get lost at these large length scales.
This is the cause for the phenomenon of universality:
Approaching a critical point, the system asymptotically shows behavior
that is only determined by symmetry and dimension.
These two factors determine the *universality class* of a continuous phase transition.
As an example the Ising transition at zero field turns out to be in the same universality class
as the critical endpoint of a liquid-vapor transition.
This is a remarkable proposition.
It allows us to freely chose the model within a given universality class,
which we may investigate and make exact statement about universal properties that hold for the entire class.

The purpose of this chapter is to give a brief introduction to a theoretical approach
for describing critical phenomena,
focusing on concepts that are needed in later chapters.
The physics of classical phase transitions
in the Landau theory and renormalization group approach will be introduced in [@sec:field-landau-theory;@sec:rg-idea],
as it gives important context for the discussion in [@sec:classical-criticality-review].
For the treatment of quantum phase transitions,
the tool of imaginary time formalism is introduced in [@sec:imaginary-time].
These tools are then applied to a basic $\phi^4$ theory in [@sec:example-phi4]
as a baseline for comparison with later results when we extend the theory with elastic coupling
and a $\phi^4$ theory with cubic anisotropy in [@sec:cubic-fixed-point],
which will become relevant when discussing dipolar interaction.

For a more in-depth discussion of the physics of quantum phase transitions
with historical and experimental perspectives see [@Sachdev_2011].
For details on the mathematical subtleties of the renormalization group method I recommend [@Zinn_Justin_2021].


## Statistical field theory and Landau theory {#sec:field-landau-theory}

In statistical mechanics the thermal expectation value of an observable is given by the sum over all states
weighted with the probability of the particular state being realized.
In field theory, where states are described by a function of space and depending on context also of time, the field $\phi$.
The "sum over states" is then given by a path integral
$$
    \langle O \rangle = \frac{1}{\mathcal{Z}} \int \mathcal{D}\phi\; O(\phi)\; e^{-\mathcal{S}[\phi]} \;,
$$ {#eq:observable-path-integral}
where $O(\phi)$ is the value of the observable in the particular state $\phi$,
$\mathcal{S}$ is the *action* and $\mathcal{Z}$,
the normalization factor, is called the *partition function*.
It is given by
$$
    \mathcal{Z} = \int \mathcal{D}\phi\; e^{-\mathcal{S}[\phi]} \;.
$$ {#eq:partition-function}
The symbol $\mathcal{D}\phi$ represents the integration over all possible field configurations.
It can be understood as the limit of infinitely many integrals over independent variables,
representing the field values at discrete points in space.
<!--
   -The mathematical rigor of this limit is at the time of writing still a subject of active research.
   -We not discuss these subtleties here and instead simply profit from its usefulness.
   -TODO: rewrite these two sentences
   -->
The expectation values of operators that are products of field can be written as derivatives
of $\mathcal{F} = - \log\mathcal{Z}$, where $\mathcal{F}$ is called the *free energy*.

The action is assumed to be an analytical in the field $\phi$,
such that it can be expanded in a power series of the field and its derivatives,
typically close to some minimum, which corresponds to thermodynamic equilibrium.
In a conventional naming of the parameters we write
$$
    \mathcal{S}[\phi] = \int d^dx \left(\mathrm{const.} + h\phi + \frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2 + \dots\right) \;.
$$ {#eq:general-action-expansion}
The constant in $0^\text{th}$ order only leads to a constant factor
in both enumerator and denominator of [@eq:observable-path-integral] that cancels
and therefore doesn't change observable outcomes.
The $1^\text{st}$ order describes an external field $h$,
which changes the equilibrium value of $\phi$ and 
can be used as an experimental knob to probe the system.
An important quantity describing this response of the system to an applied field is the susceptibility.
It is given by
$$
    %\chi(x, y) = \partial_{h(y)} \langle\phi(x)\rangle = \partial_{h(x)}\partial_{h(y)} \F = \langle \phi(x) \phi(y) \rangle - \langle\phi(x)\rangle \langle\phi(y)\rangle \;.
    \chi = \partial_h \langle\phi\rangle = \partial_h^2 \F = \langle \phi^2 \rangle - \langle \phi \rangle^2 \;.
$$
In the disordered phase at $h = 0$ we have $\langle \phi \rangle = 0$
and the susceptibility is simply the two point correlation function $\langle \phi(x) \phi(y) \rangle$
of the field values at two point in space(-time) $x$ and $y$,
often referred to as the *Green's function* $G$.
In a theory with translation invariance, it $\chi$ is only a function of $x-y$
$$
	G(x - y) = \chi(x, y)|_{h=0}
$$
To make this notion more concrete let us look at an example that is analytically solvable.
If the action only has quadratic terms,
$$
\begin{aligned}
    \mathcal{S}_G[\phi] &= \int d^dx\; \frac12 \left(r \phi^2 + c^2 (\nabla\phi)^2\right) \\
        &= \int \frac{d^dq}{(2\pi)^d}\, \frac12 (c^2 q^2 + r) \phi_q\phi_{-q} \;,
\end{aligned}
$$
[@eq:partition-function] is a Gaussian integral and everything can be calculated explicitly
$$
    \mathcal{Z}_G = \int \mathcal{D}\phi \, e^{-\int \frac12 \phi G_0^{-1} \phi + h \phi}
		%= \sqrt{\frac{(2\pi)^N}{\det G_0^{-1}}} e^{\frac12 h^T G_0 h} \;.
		\propto e^{\frac12 h^T G_0 h} \;.
$$ {#eq:gaussian-integral}
The Green's function in Fourier space can be directly read off the action
$$
    \langle \phi_q \phi_{-q} \rangle_0 = \partial_h^2 \log \mathcal{Z}_G|_{h=0} = G_0(q) = \frac{1}{c^2 q^2 + r} \;,
$$
where the subscript $0$ refers here to the expectation value with respect to the Gaussian action $\mathcal{S}_G$.
Performing the inverse Fourier transform back to real space
in three spatial dimensions gives the result
$$
    G_0(x) = \frac{1}{4\pi} \frac{e^{-\sqrt{r}x}}{x} \;.
$$
This shows that at finite $r$ the system has an intrinsic length scale,
the correlation length $\xi = r^{-\frac12}$.
It is defined by the long distance behavior of the correlation function
$\langle \phi(x) \phi(0) \rangle \propto e^{-\frac{x}{\xi}}$ as $x\to\infty$.
If $r$ vanishes, the correlation length diverges,
there is no intrinsic length scale anymore.
The correlation function then becomes a power law at large distances.
Specifically $x^{-1}$ in three dimensions,
more generally $x^{2-d}$ in $d$ dimensions.

This makes the tuning parameter $r$ another important experimental knob.
If a system can be described as a perturbation around the Gaussian theory,
$r$ is in a sense the "distance" to the critical point.
Only at positive $r$ is the expansion of $\mathcal{S}$ around a stable minimum.
If $r$ becomes negative an instability may develop, spontaneously breaking a symmetry.
For classical phase transitions we can assume the tuning parameter to be linear in the reduced temperature $r \propto (T-T_c)/T_c$,
but it may also depend on other parameters like pressure.
The thermodynamic quantity that characterizes the response of the system to changes in $r$
is the (generalized) *specific heat* $\C$, which we define as
$$
    \C = - \partial_r^2  \mathcal{F}
        = \partial_r^2 \log\mathcal{Z}
        = \langle \phi^4 \rangle - \langle \phi^2 \rangle^2 \;,
$$ {#eq:density-density-correlation}
which corresponds to the density-density correlation function.

If we were to take the point of view that fluctuations do not matter,
as will be the case to high enough dimension or far away from any phase transition,
then instead of integrating over all possible states $\phi$,
the system can be sufficiently described to be in one particular state $\phi_0$,
at which it is at equilibrium
or, in other words, the state which minimizes the free energy.
This state $\phi_0$ can then be found
via the saddle point approximation of the integral $\mathcal{Z}$
$$
    \mathcal{F} \approx \mathcal{S}[\phi_0] \;,
$$
where we take $\phi_0$ to be defined by
$$
    \frac{\delta \mathcal{F}}{\delta \phi_0} = 0 \;.
$$ {#eq:landau-minimization}
In other words, $\phi_0$ is a solution of the Euler-Lagrange equation of the *Landau theory* defined by the free energy functional
$$
    \mathcal{F} = \int d^dx \left( -h\phi_0 + \frac{r}{2} \phi_0^2 + \frac{c^2}{2} (\nabla\phi_0)^2 + \dots \right) \;.
$$
Using [@eq:landau-minimization] we can eliminate $\phi_0$
and are left with a function $\mathcal{F}(h, r, c, \dots)$ of the parameters,
which can then be used to calculate thermodynamic quantities,
such as $\chi$ and $\C$.

TODO: extend to show landau theory has phase transition, define ordered and disordered phase

Assuming homogeneous order parameter
$$
	%\mathscr{F} = 
	\frac{\mathcal{F}}{V} = h\phi_0 + \frac{r}{2} \phi_0^2 + \dots
$$
At finite $h$ minimizing $\mathcal{f}$ yields $\phi_0 \approx h/r$.
At $h = 0$
only has a stable minimum at $\phi_0 = 0$ for $r > 0$,
if $r < 0$ the system is unstable against changes in $\phi_0$.
We then need to take into account the next order in the expansion
$$
	\frac{\mathcal{F}}{V} = h\phi_0 + \frac{r}{2} \phi_0^2 + u \phi_0^4 + \dots
$$
<!--
   -$$
   -    \frac{\partial\mathcal{f}}{\partial_{\phi_0}} = h + r \phi_0 + \frac{u}{6} \phi_0^3 + \dots = 0
   -$$
   -->


## The renormalization group idea {#sec:rg-idea}

To find out how system parameters are renormalized
by fluctuations in the vicinity of the critical point,
we employ the tool of the renormalization group (RG).
The name is somewhat misleading, since mathematically there is no group structure here,
only a semigroup, and this structure is not a focus of the method.
Also, even though in what has become the standard formulation of this theory
renormalization is an important part of a non-trivial RG analysis,
it is only one step of the procedure.
Despite the unfortunate naming, RG is a powerful tool for investigation of critical phenomena.
After all, most theories are not exactly solvable like the Gaussian model.
As soon as interactions are introduced the problem
we usually have to resort to perturbation theory in order to make progress.
If perturbations are small it makes sense to use the Gaussian theory as a point of reference
and describe the system relative to its Gaussian counterpart.

Let us consider a generic $O(N)$ symmetric model,
where a rotation of the vector $\vphi$ leaves the action invariant,
all odd orders must vanish, except in the presence of external fields,
which explicitly break the symmetry.
We therefore consider the action
$$
    \mathcal{S}[\phi] = \int d^dx \left(\frac{r}{2} \phi^2 - \frac{c^2}{2} \vphi^T\nabla^2\vphi + u (\phi^2)^2 + \dots\right)
$$ {#eq:action-general-dots}
where $u$ as well as all higher order coefficients are small.
We have integrated by parts to compactly rewrite the gradient term.
Usually, a theory like this is derived by taking the scaling limit of a microscopic theory.
The validity of this theory can then only be safely assumed up to some small length scale $a$,
e.g. the lattice constant of a solid,
or equivalently a momentum space cutoff $\Lambda \sim a^{-1}$.

If for the moment we ignore the existence of this cutoff,
assuming that the above theory is valid at all scales
a rescaling transformation $x = b x'$ does not change the phase space.
At the critical point, where intrinsic length scales disappear this transformation should not change anything.
Away from the critical point the transformation will map to a renormalized theory,
where the function $\vphi$ and the parameters $r$, $c$, $u$, $\dots$ are changed appropriately.

<!--TODO: maybe revert this part to a scalar field theory-->
Let $\vphi(x) = b^{-s_\phi}\vphi'(bx)$, where $s_\phi$ is the *scaling dimension* of $\vphi$.
Consequently, all the parameters of the action have scaling dimensions.
We can then restore the original for of the action by defining
$$\begin{aligned}
    \vphi(x) &= b^{-s_\phi}\vphi'(x') \\
    r &= b^{2s_\phi-d}r' \\
    c^2 &= b^{2s_\phi-d+2}c'^2 \\
    u &= b^{4s_\phi-3d}u'
\end{aligned}$$
after which we obtain again [@eq:action-general-dots], but with primed symbols.
So the above parameters of the action are, in general, scale dependent.

We must now make a choice.
Since a constant factor in front of the action does not affect any observable outcomes,
and $b$ to any power is a constant in this sense,
we have the freedom to eliminate one of the above scaling relations.
This choice is called the *RG condition* and will effectively set $s_\phi$.
The other relations will then tell us how the parameters scale relative to the one we keep fixed.
A common choice in the classical theory is to fix $c^2$, or equivalently
$$
	G^{-1}|_{r=0} = c^2 q^2
$$
which implies $s_\phi = (d-2)/2$.
This is consistent with our earlier result for $\langle \phi(x) \phi(0) \rangle_0$,
which scales with $2s_\phi = d-2$ at long distances.

The other parameters in the expansion of $\mathcal{S}$ can now be classified according to their scaling dimension.
If the scaling dimension is positive, the parameter is called *relevant*.
If it is negative, the parameter is *irrelevant*.
If it vanishes, the parameter is *marginal*.
For example in the above $0^\text{th}$ order scaling we find
$$
    \frac{d\log r}{d\log b} = 2\;,
$$
which means $r$ is relevant in any dimension.
In other cases the scaling dimension may depend on the dimension, such as
$$
    \frac{d\log u}{d\log b} = 4-d\;.
$$
We see that $u$ is relevant in $d < 4$.
In this case the $\phi^4$ term will have a strong influence on the critical behavior.
It is irrelevant for $d > 4$,
in which case $u$ will eventually become negligible at large enough scales
and we end up with a Gaussian theory again.
In the marginal case, $d = 4$, we can not make a statement about the effect the $\phi^4$ term has
on the critical behavior from this superficial argument.

In general, the number relevant parameters is also the number of experimental knobs
which must be adjusted in order to tune the system to the transition.
The number off irrelevant parameters gives the dimension of a hypersurface in parameter space
called the *critical surface* on which the physics are equivalent to the critical point.
Thus, the question, if an interaction becomes is relevant or irrelevant in the RG sense,
Can have drastic, qualitative effects on the critical behavior.
The dimension at which the interaction becomes irrelevant is called the *upper critical dimension* of the theory,
above which the Gaussian theory is exact.
For the $O(N)$ model the upper critical dimension is $4$ as we have seen.
There is also a lower critical dimension at which the phase transition is completely suppressed by fluctuations,
which become more dominant at lower dimensions.
However, we will not discuss low dimensions in this text.

In general, when including the effects of the interactions,
the correlation function may scale differently from the Gaussian theory at the critical point.
With perturbative RG the $\phi$ may also have an anomalous scaling dimension, relative to the Gaussian one
$$
    2s_\phi = d - 2 + \eta
$$
where $\eta$ is the *anomalous dimension*.
We can have $\eta \neq 0$, if the $q^2$ term in the above action is renormalized by some interaction,
which we have not included so far.
To make the appearance of an anomalous dimension more transparent,
we introduce a so called *$Z$-factor*, with $G \to Z_\phi G$,
which is then renormalized and obtains its own scaling dimension
$$
	Z'_\phi = b^\eta Z_\phi \;,
$$
where $Z_\phi$ is a so far arbitrary number.
Its bare value is usually set to unity.

The number $\eta$ is one of the *critical exponents*,
which is a relatively small set of numbers that capture the universal critical behavior of the phase transition.
From the above arguments we can already calculate all the critical exponents for the Gaussian theory.
The anomalous dimension, as described above is defined by
$$
    \eta = \frac{d\log Z_\phi}{d\log b}
$$ {#eq:exponent-eta-definition}
and has the Gaussian value $\eta_G = 0$.
The correlation length exponent, defined by $\xi \propto r^{-\nu}$,
can be calculated with the following formula and has the Gaussian value
$$
    \nu = \left(\frac{d\log r}{d\log b}\right)^{-1} \qquad \nu_G = \frac12 \;.
$$ {#eq:exponent-nu-definition}
The specifically heat exponent, defined by $\C \propto r^{-\alpha}$
is connected to the correlation length exponent via the *hyperscaling relation*
$$
    \alpha = 2 - \nu d \qquad \alpha_G = 2-\frac d2 \;.
$$
Notably, $\alpha_G = 0$ in $d = 4$ dimensions.
Hyperscaling is a consequence of the free energy, $\F$,
being an extensive quantity, while the only relevant length scale is the correlation length $\xi$.
Therefore it must hold $\F \propto \xi^{-d} \propto r^{\nu d}$,
but also $\F \propto r^{2-\alpha}$ via [@eq:density-density-correlation].
In a setup where there is another length scale,
for example introduced by dangerously irrelevant operators,
hyperscaling may not hold.
However, we will not study these cases in this text.

The analysis in later chapters will focus on the three exponents $\alpha$, $\nu$ and $\eta$,
but for completeness the remaining canonical exponents are given here.
The susceptibility scales like $\chi \propto r^{-\gamma}$
and previously we established $\chi \propto \xi^{2-\eta} \propto r^{-(2-\eta)\nu}$,
therefore
$$
    \frac\gamma\nu = 2 - \eta \qquad \gamma_G = 1
$$
In the ordered phase the order parameter depends on the tuning parameter
with $\langle \phi \rangle \propto r^\beta$.
From the scaling relation for $\phi$ we know $\phi'(x') = b^{(d-2+\eta)/2} \phi(x)$.
If we evaluate this at $b^* = \xi$ we get
$$
    \frac\beta\nu = (d - 2 + \eta) /2 \qquad \beta_G = \frac{d-2}{2} \;.
$$
In $d = 4$ dimensions, this means $\beta_G = 1$.

Considering the effect of an externally applied field at the critical point $r=0$,
the power law of the form $\langle \phi \rangle \propto h^{\frac1\delta}$ defines the exponent $\delta$.
We can calculate it from the fact that $\langle \phi \rangle$ scales with $b^{s_\phi}$,
while $h$ can be connected to the correlation length in analogy with the definition of $\nu$.
We find
$$
	\left(\frac{d\log h}{d\log b}\right)^{-1} = d - s_\phi = \frac{d + 2 + \eta}{2}
$$
and as a result the general expression for $\delta$ and its Gaussian value are
$$
	\delta = \frac{d-s_\phi}{s_\phi} = \frac{d + 2 - \eta}{d - 2 + \eta} \qquad \delta_G = \frac{d+2}{d-2}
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
We will usually solve the system to find $Z_\phi(b)$ and $r(b)$
and calculate the exponents $\eta$ and $\nu$ from there.

### The momentum shell RG procedure
As the system approaches criticality,
the correction length diverges and the system becomes more and more self-similar.
We want to use this fact by mapping the theory onto a scaled version of itself
and analyze the properties of this mapping
in order to find out how the system parameters are renormalized within correlated domains.
There are many ways to produce such mappings,
but a common way is to go to momentum space and integrate out the small wavelength/large momentum modes.
The integrals involved are algebraically divergent in $d < 4$ dimensions
and logarithmically divergent in $d = 4$ dimensions.
The latter case can be remedied by renormalizing and we use an $\epsilon$-expansion
to go to $d = 4 - \epsilon$ dimensions using perturbation theory in $\epsilon$, see [@Wilson_1972].

Here, it becomes important that the momentum integral in $\mathcal{S}$ only goes up to some cutoff $\Lambda$.
In a solid with lattice constant $a$ it is reasonable to assume $\Lambda \sim \frac1a$,
but it should not matter much, since we are only interested in the cutoff independent physics.
We split the fields into modes that are on a momentum space shell between the original and rescaled cutoff $\Lambda/b < \Lambda$,
which we want to integrate out, and the longer wavelength modes, which will remain
$$
    \phi_q = \phi_q^< + \phi_q^> \;,
$$
where we have defined the functions
<!--
   -$$
   -    \phi_k^< = \begin{cases}
   -        \phi_k & \text{for $0 <k < \Lambda/b$} \\
   -        0 & \text{for $\Lambda/b < k < \Lambda$}
   -    \end{cases}
   -    \qquad \phi_k^> = \begin{cases}
   -        0 & \text{for $0 <k < \Lambda/b$} \\
   -        \phi_k & \text{for $\Lambda/b < k < \Lambda$} \;.
   -    \end{cases}
   -$$
   -->
$$
    \phi_q^< = \phi_q \Theta(\Lambda/b - q) \qquad
    \phi_q^> = \phi_q \Theta(q - \Lambda/b) \;.
$$
$\Theta$ refers to the Heavyside function.
We will treat these as independent fields and integrate out $\phi^>$,
<!--
   -Inserting this into the action we can rearrange it as
   -$$
   -    \mathcal{S}[\phi] = \mathcal{S}_G[\phi^<] + \mathcal{S}_G[\phi^>] + \mathcal{S}_\mathrm{int}[\phi^<, \phi^>] \;,
   -$$
   -where $\mathcal{S}_G$ contains all terms up to the Gaussian level.
   -->
<!--Since $\phi^< \phi^>$ is zero everywhere, the theory separates up to this level.-->
mapping the theory to an effective theory for only $\phi^<$, with a reduced phase space
$$
	%\mathcal{Z} = \int \mathcal{D}\phi^<\,\mathcal{D}\phi^>\; e^{-\mathcal{S}_G[\phi^{<}]} e^{-\mathcal{S}_G[\phi^{>}]} e^{-\mathcal{S}_\mathrm{int}[\phi^<, \phi^{>}]}
        %\equiv \int \mathcal{D}\phi^<\; e^{-\mathcal{S}'[\phi^{<}]} \;,
	\mathcal{Z} = \int \mathcal{D}\phi^<\,\mathcal{D}\phi^>\; e^{-\mathcal{S}[\phi^<, \phi^{>}]}
        \equiv \int \mathcal{D}\phi^<\; e^{-\mathcal{S}'[\phi^{<}]} \;,
$$
where, assuming the original action can be written as a Gaussian theory plus interactions
$\mathcal{S} = \mathcal{S}_G + \mathcal{S}_\mathrm{int}$,
the new action $\mathcal{S}'$ is
$$
    \mathcal{S}'[\phi^<] = \mathcal{S}_G[\phi^<] - \log \left\langle e^{-\mathcal{S}_\mathrm{int}[\phi^<, \phi^>]} \right\rangle_0^> - \log \mathcal{Z}_G\;.
$$ {#eq:reexponentiation-action}
The average $\langle\dots\rangle_0^>$ here is with respect to the Gaussian theory only for the high energy modes $\phi^>$.
In general it is not possible to calculate the integral in the expectation value exactly.
Instead we calculate perturbatively the contributions to the action $\mathcal{S}'$ generated by the interaction term.
Assuming the interaction is small, we can expand the exponential function
$$
    \left\langle e^{\mathcal{S}_\mathrm{int}[\phi^<, \phi^>]} \right\rangle_0^> = \sum_n \frac{1}{n!}\left\langle \left(\mathcal{S}_\mathrm{int}[\phi^<, \phi^>]\right)^n\right\rangle_0^> \,.
$$
From this expansion we can see that in principle corrections at any order in $\phi^<$ can appear,
however, we only need to take into account those that are relevant or marginal in the RG sense.
What is left is to calculate the average over the $\phi^>$ fields using Wick's theorem
$$
    \left\langle \phi^>_{i_1} \dots \phi^>_{i_n} \right\rangle_0^>
        = \sum_P \left\langle \phi^>_{P(i_1)} \phi^>_{P(i_2)} \right\rangle_0^> \dots \left\langle \phi^>_{P(i_{n-1})} \phi^>_{P(i_n)} \right\rangle_0^> \;,
$$
where the sum is over all pairings of fields.
Wick's theorem can be derived by using the Gaussian integral [@eq:gaussian-integral] including a "force" term $\h \cdot \vphi$
and expressing the $n$-point functions as derivatives with respect to $\h$
$$
    \left\langle \phi_{i_1} \dots \phi_{i_n} \right\rangle
        = \partial_{h_{i_1}} \dots \partial_{h_{i_n}} \log\mathcal{Z} \;.
$$
It turns out that many of these pairings evaluate to the same contribution.
They can be organized in Feynman diagrams with external lines representing the $\phi^<$ fields.
And internal lines representing the bare two point functions $G_0$,
connected with vertices representing the interaction.
For example with $\phi^4$ interaction $u$ from [@eq:action-general-dots] will can be represented as
$$
    \diagramVBare{}{}{}{}
$$
The linked cluster theorem states that we only have to include fully connected diagrams.
Furthermore, after renormalization, only one particle irreducible diagrams have to be considered.
We do not go into the details here, since these principles have been written down in textbook in many different ways [@Zinn_Justin_2021;@Altland_2023;@Cardy_1996].

Finally, we arrive at the modified action.
If we take all the corrections at the order of $\phi^2$ we get the *dressed Green's function* $G$.
The difference between the bare and dressed Green's function is called the *self-energy correction* $\Sigma$
$$
    G^{-1} = G_0^{-1} - \Sigma \;,
$$
where $\Sigma$ is the sum of all one particle irreducible diagrams that allow for two external lines to be attached
$$
	\Sigma ~=~ \diagramPhiSelfEnergyGeneral
		~=~ \diagramPhiSelfEnergyV ~+~ \diagramPhiSelfEnergySunset ~+~ \dots
$$
And interactions such as $u$ get a vertex correction
$$
    u = u_0 + \Gamma \;,
$$
where in terms of diagrams the vertex function $\Gamma$ is
$$
	\Gamma \quad= \diagramVDressed{}{}{}{} = \diagramVCorrectionVV{}{}{}{} + \diagramVCorrectionDoubleLoop{}{}{}{} + \quad\dots
$$
Since in this text we will generally stay in the vicitnity of the upper critical dimension,
where terms with additional gradients are irrelevant, we will neglect the momentum dependence of $\Gamma$.
Hence, all the diagrams in the above expansion can be calculated with external momentum set to zero.

In order to bring the theory back the original phase space and complete the RG procedure,
we need perform a scale transition, such that $\Lambda/b$ is the new cutoff.
So we write $q = q'/b$ and $\phi_q = \sqrt{Z_\phi} b^{\frac{d-2}{2}} \phi'_{q'}$.
If the theory is *renormalizable*, we end up with the same action as before, just with the primed quantities
$$
    S'(c'^2, r', u', \dots) = S(c^2, r, u, \dots) \;.
$$
This defines the primed parameters, which we may express in terms of an infinitesimal rescaling $b = 1 + d\ell$,
e.g.
$$\begin{aligned}
    r' = b^{2} (r - \Sigma|_{k=0}) = r + \frac{dr}{d\ell} d\ell + \O(d\ell^2) \;, \\
    u' = b^{4-d} (u + \Gamma) = u + \frac{du}{d\ell} d\ell + \O(d\ell^2) \;.
\end{aligned}$$
TODO: primes/no primes?

The change in the model parameters under an infinitesimal RG transformation is thus,
fully parametrized by their derivatives with respect to $\ell$, often called the $\beta$-functions.
Interpreting these as first order differential equations generates the RG flow for finite transformations,
with $\ell = \log b > 0$.
The result of this calculation are thus the RG flow equations, e.g.
$$
    \frac{dr}{d\ell} = 2 r + \frac{d\Sigma}{d\ell}\Big|_{k=0} \;, \qquad
    \frac{du}{d\ell} = \epsilon u + \frac{d\Gamma}{d\ell} \;.
$$
We can use the fact that we only care about the $\log b$-derivatives,
to make our lives easier when calculating diagrams,
because $b$ only enters $\Sigma$ and $\Gamma$ only via the cutoff.
We may thus ignore all terms which do not depend on $\Lambda$,
when calculating the loop integrals and still end up with the correct RG equations.


## Imaginary time formalism for quantum criticality {#sec:imaginary-time}

In contrast to classical phase transitions, which are usually driven by thermal fluctuations,
quantum phase transitions are abrupt changes in the ground state of a quantum system
in the absence of thermal fluctuations.
It is important to appreciate how different the picture underlying the model
for these quantum phase transitions is from classical statistical mechanics.

Classically, randomness is a consequence of our lack of knowledge of the microscopic details of the system.
The system appears in a random microstate every time it is observed
and given enough time between observations these states will be entirely uncorrelated.
The principle of ergodicity then tells us that every state
that is possible under conservation laws will eventually be realized
and therefore contributes to the partition function and observables calculated from it.
In systems that evolve according to the laws of quantum mechanics
randomness is a more fundamental fact of nature.
The quantum state evolves coherently
and experiences quantum fluctuations in accordance the uncertainty principle.
The quantum state evolves coherently in time up until a characteristic time scale
called the coherence time $\tau_\phi$.
At zero temperature the coherence time may be infinite.
<!--Excitations decay at a characteristic time scale, that is determined by the energy gap.-->
At finite temperature there will additionally be thermal fluctuations,
making the initial quantum state unknown.

TODO: phase diagram with quantum-classical crossover lines where $\tau_\phi \approx \beta$

<!--
   -TODO: coherence vs. thermalization time
   -
   -In quantum critical regime $\tau_\mathrm{th} \sim \hbar/k_BT$
   -* Quantum critical vs. quantum disordered regime
   -* Characteristic energy/time scale $\tau \propto \xi^{z} \propto r^{-z\nu}$ of quantum dynamics
   -* Characteristic time scale of thermal dynamics: thermalization time $\tau_\mathrm{th}$
   -    * in quantum critical regime $\tau_\mathrm{th} \sim \hbar(k_BT)^{-1}$
   -    * in classical regime $\tau_\mathrm{th} \ll \hbar(k_BT)^{-1}$
   -->
Therefore, we reframe the partition function instead of a sum over all states as a "sum over histories".
Mathematically this is facilitated by the fact that the density matrix,
which can be used to define the partition function
$$
    \mathcal{Z} = \tr\{e^{-\beta H}\} \;,
$$
which depends on the inverse temperature $\beta$, is analogous to the time evolution operator known from quantum mechanics
$$
    U(t, t') = e^{-i H (t-t')} \;.
$$
So the partition function of a quantum system is really the trace of the time evolution operator
evaluated at an imaginary time
$$
    \mathcal{Z} = \tr\{ U(-i\beta, 0) \} \;.
$$
Thermal averages of operators can thus be seen as analytic continuations
of time evolved operators evaluated at the imaginary axis.
In the path integral formulation this is expressed with the introduction of a time-like parameter $\tau$,
which despite the name "imaginary time" takes on real values
$$
    \mathcal{Z} = \int \mathcal{D}\phi \; e^{-\mathcal{S}} = \int \mathcal{D}\phi \; e^{-\int_0^\beta d\tau L} \;.
$$
Since in this text we only consider the zero temperature limit,
where coherence time is unbounded and inverse temperature diverges,
the $\tau$ integral in the action is on the interval $(0, \infty)$.
The field $\phi(x, \tau)$ is now a function of $\tau$ and we expand also in its derivatives.
Hence, we write
$$
    \mathcal{S} = \int_0^\infty d\tau \int d^d x
        \left( r\phi^2 + (\partial_\tau\phi)^2 + c^2(\nabla\phi)^2 + \dots \right) \;.
$$
Here, we work under the assumption that the time dimension obeys similar symmetry as the spatial ones,
i.e. time-reversal, hence the first non-trivial term is the second derivative.
This does not necessarily need to be true.
Time reversal and inversion symmetry can in principle be broken.
In these cases the leading order could have only one derivatives.
An example would be a ferromagnet, where time reversal symmetry is broken.
However, we restrict ourselves to the most generic case, where the above action is valid.

The velocity $c$ now relates space and time dimensions.
In the absence of any Lorentz invariance breaking terms it can be removed
by a scaling of the space or time coordinates.
In later chapters however, we will introduce such Lorentz invariance breaking terms by coupling to elasticity.
<!--
   -A technical consequence, that is worth mentioning here,
   -is that the anomalous dimension, tracked by $Z_\phi$,
   -will now be given by the renormalization of the imaginary time derivative.
   -->

As a consequence of the symmetries chosen,
at the critical point ($r = 0$) the low energy excitations will have a spectrum
described by $\omega \propto q$.
Generally, at the critical point the is some power law $\omega \propto q^z$,
where $z$ is called the dynamical exponent.
In our case, we have $z = 1$, which applies to e.g. an antiferromagnetric quantum phase transition.
In contrast a ferromagnet would have $z = 2$.
The scaling is then determined by the so called *effecive dimension* $d_\mathrm{eff} = d + z$.
As a consequence, in the case $z = 1$ the upper critical dimension of the $\phi^4$-theory
is at $d = 3$ spatial dimensions.
Additionally, the scaling relations are modified, such as the hyperscaling relation
$$
	\alpha_q = 2 - (d + z) \nu \;.
$$
Since by assumption the correlation length diverges, meaning $\nu > 0$, and for obvious reasons $z > 0$,
the classical exponent $\alpha$ is always larger than the quantum exponent $\alpha_q$.
In this sense quantum fluctuations are generally more singular than thermal ones.


## Example: Lorentz-invariant $\phi^4$-theory {#sec:example-phi4}

In this section we perform the RG procedure for a Lorentz-invariant $O(N)$ symmetric $\phi^4$ theory as baseline example.
The action for a vector field $\vphi$ with $N$ components or "flavors" is given by
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \vphi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\vphi + u (\phi^2)^2\right) \;.
$$
$N$ is called the *flavor number*.
For $N = 1$ this model is of Ising-type,
$N = 3$ corresponds to a Heisenberg model.
The $\phi^4$ interaction is interesting because it is marginal in $3+1$ dimensions,
a common case in reality.

The propagator is an $N\times N$ matrix. Here, the bare propagator is already diagonal
$$
    G^{(0)}_{ij}(q, \omega) \equiv \langle \phi_{i,q,\omega}\phi_{j,-q,-\omega} \rangle_0
        = \frac{\delta_{ij}}{\omega^2 + c^2q^2 + r}
$$
We perform the RG procedure outlined in the last section to one-loop order.
First we calculate the self-energy correction,
which at one-loop order consists only of one diagram.
However, we have to be careful about the different contractions,
since the interaction contains two scalar products
and we have to keep track of which field index is contracted with external or internal lines.
To do this we represent the vertex $u$ with wavy lines
$$
\begin{aligned}
    \diagramPhiSelfEnergyV \quad&=\quad \diagramPhiSelfEnergyVTadpole \quad+\quad \diagramPhiSelfEnergyVRainbow \\
    \Sigma^{(1L)}_{ij} &= - 2 u \left(2\delta_{ij} \int_{q,\omega} G_{kk} + 4\int_{q,\omega} G_{ij}\right) \\
         &= - u(4N + 8) \int_{q,\omega} \frac{1}{\omega^2 + c^2q^2 + r} \;,
\end{aligned}
$$ {#eq:phi4-self-energy-correction}
again using the shorthand notation from [@eq:q-int-shortcut].
We define the integral
$$
    I_n = \int_{q,\omega} \left(\frac{1}{\omega^2 + c^2q^2 + r}\right)^n
$$ {#eq:integral-n-definition}
The integral $I_1$ in $d = 3$ spatial dimensions is
$$
    I_1 = \int_{q,\omega} \frac{1}{\omega^2 + c^2q^2 + r}
        = \int_q \frac12 \frac{1}{\sqrt{c^2q^2 + r}}
        = \frac{1}{(2\pi)^2} \int_0^\Lambda dq \frac{q^2}{\sqrt{c^2q^2 + r}} \;.
$$
Since we are only interested in the physics close to criticality ($r=0$) we can expand $I_1$ in small $r$,
which is up to first order
$$
    I_1 = \frac{1}{8\pi^2 c^3} \left(c^2\Lambda^2 - r\log\Lambda\right) \;.
$$ {#eq:integral-1}
We have here calculated the integral for limits from 0 to an arbitrary cutoff $\Lambda$ for notational simplicity,
but in the end we only need to integrate over the momentum shell $(\Lambda/b, \Lambda)$.
$$
	\left(c^2\Lambda^2 - r\log\Lambda\right) \to \left(c^2\Lambda^2(1-b^2) - r\log b\right)
$$
The $\log$ term is therefore not really cutoff dependent,
the $\Lambda^2$ term, however, is.
It is a large term that introduces a fast flow
towards a shifted pole of the correction function.
In other words it changes the critical values of $r$ from $0$ to some value $r_c$.
Since we are only interested in the asymptotic, universal features of the RG flow,
not in cutoff dependent physics,
we simply absorb this shift into $\tilde{r} = r - r_c$
and ignore the $\Lambda^2$ term from here on.

The vertex correction $\Gamma$
has the one-loop contribution contribution
$$\diagramVCorrectionVV{}{}{}{}
    = \diagramVCorrectionVVLoop{}{}{}{}{}{}{}{}
    + \diagramVCorrectionVVPenguin{}{}{}{}{}{}{}{}
    + \diagramVCorrectionVVBox{}{}{}{}{}{}{}{}
$$$$\begin{aligned}
    \Gamma^{(1L)}_{ijkl} &= \frac12 u^2 \left(2^3\delta_{ij} \delta_{kl} \int_{q,\omega} G_{mn} G_{mn} + 2^5\delta_{ij} \int_{q,\omega} G_{km} G_{ml} + 2^5 \int_{q,\omega} G_{ik} G_{jl}\right) \\
         &= \frac12 u^2 (2^3 N\delta_{ij}\delta_{kl} + 2^5\delta_{ij}\delta_{kl} + 2^5\delta_{ik}\delta_{jl}) \int_{q,\omega} \frac{1}{(\omega^2 + c^2q^2 + r)^2}
\end{aligned}$$
Here we have already set the external momentum and frequency to zero,
since, assuming momentum dependent contributions are analytical,
this would only generate irrelevant terms.
The remaining integral can be calculated from the previous integral $I_1$ by noticing
$$
    I_2 = \int_{q,\omega} \frac{1}{(\omega^2 + c^2q^2 + r)^2} = -\frac{\partial I_1}{\partial r} = \frac{1}{8\pi^2 c^3} \log\Lambda \;.
$$ {#eq:integral-2}
Having calculated the corrections to the self-energy and the vertex function,
we can execute step 2 of the RG procedure to write the scaling relations for the parameters of the action
$$\begin{aligned}
    \tilde{r}' &= b^{2z} \left(r - (N+2) \frac{u}{2\pi^2 c^3} \tilde{r} \log b\right) \\
    u' &= b^{3z-d} \left(u - (N+8) \frac{u^2}{2\pi^2 c^3} \log b\right) \\
    c'^2 &= b^{2z-2} c^2
\end{aligned}$$
With $z=1$ the equation for $c$ becomes trivial.
This should not be surprising,
since the action was Lorentz-invariant from the start.
Corrections calculated from diagrams that contain only Lorentz-invariant vertices and propagators,
cannot break the invariance.
Therefore, the $q^2$ term in the action must scale as the $\omega^2$ term.

The other two parameters however are modified and taking the derivative with respect to $\ell = \log b$
results in the RG flow equations for $\tilde{r}$ and $\tilde{u} = u/(2\pi^2 c^3)$
$$\begin{aligned}
    \frac{d\tilde{r}}{d\ell} &= 2 \tilde{r} - (N+2) \tilde{r} \tilde{u} \\
    \frac{d\tilde{u}}{d\ell} &= \epsilon \tilde{u} - (N+8) \tilde{u}^2 \;,
\end{aligned}$$ {#eq:phi4-rg-equations}
where we set $\epsilon = 3-d$ and $z = 1$.

In analyzing RG equations the first step is to identify fixed points, 
where the $\ell$ derivatives of all parameters vanish.
Only the first equation depends on the tuning parameter $\tilde{r}$
and always has a fixed point at $\tilde{r}^* = 0$.
The second equation on the other hand has two fixed points values for $\tilde{u}$:
The *Gaussian (G) fixed point* ($\tilde{u}^* = 0$) and the *Wilson-Fisher (WF) fixed point* ($\tilde{u}^* = \epsilon/(N+8)$).

We can get a qualitative picture of the RG flow by linearizing the above equations around the fixed points and investigate their stability.
After inserting $\tilde{u} = \tilde{u}^* + \delta\tilde{u}$ and only keeping linear order in $\delta\tilde{u}$
we obtain for the Gaussian fixed point
$$
    \frac{d}{d\ell} \delta\tilde{u} = \epsilon \delta\tilde{u} \;,
$$
with a positive eigenvalue $\epsilon$ indicating an unstable fixed point in the $\tilde{u}$ direction.
If we do the same for the WF fixed point on the other hand, we obtain
$$
    \frac{d}{d\ell} \delta\tilde{u} = (\epsilon - (N+8) \tilde{u}^*) \delta\tilde{u} = -\epsilon \delta\tilde{u} \;,
$$
where the negative eigenvalue $-\epsilon$ indicates a stable fixed point:
If the systems initial value $\tilde{u}_0$ is close to the WF value, it will get closer after an RG transformation.
The flow in $\tilde{r}$ and $\tilde{u}$ around these points is shown in [@fig:rg-flow-wf-r-u].

![RG flow of the parameters $\tilde{u}$ and $\tilde{r}$ of the $\phi^4$-theory in $d = 3-\epsilon$ dimensions,
with the Gaussian (G) and Wilson-Fisher (WF) fixed points. On the $\tilde{r} = 0$ axis, the flow is towards WF.
Off-axis, the flow is towards $\tilde{r} \to \infty$ or $\tilde{r} \to -\infty$ depending on the sign of the initial value $\tilde{r}_0$,
representing the two different phases on either side of the transition.](figures/cubic_anisotropy_figures/wilson_fisher_flow_ru_mod_sw.pdf){#fig:rg-flow-wf-r-u width=50%}

There are two distinct domains in the parameter space.
One where for large $\ell$ the tuning parameter $\tilde{r}$ goes to positive infinity, representing the disordered phase,
and one where it goes to negative identify, representing the ordered phase.
$\tilde{u}$ on the other hand is attracted to its WF value as long as its initial value is positive.
This is effectively a post-hoc explanation for the phenomenon of universality.
No matter the exact initial values of $\tilde{u}$,
the system will eventually flow towards the same effective parameters.

Each fixed point has associated critical exponents,
which will be realized physically if close to the transition
the system is driven into the vicinity of the respective fixed point.
The critical exponents can be calculated from the corresponding eigenvalues after linearization.
The anomalous dimension $\eta$ can be calculated according to [@eq:exponent-eta-definition] from the RG equation for $Z_\phi$,
which we did not bother to write down,
because there is no correction to $Z_\phi$ at first order in $\epsilon$ and therefore $\eta = 0$.
This is the case because the only self-energy diagram at one-loop order [@eq:phi4-self-energy-correction]
happens to be momentum and frequency independent.
Starting from order $\epsilon^2$ there will be a non-trivial anomalous dimension.

The Gaussian critical exponents have been derived already in [@sec:rg-idea].
Here, we calculate the WF exponents.
The correlation length exponent $\nu$,
calculated from the linearized RG equations using [@eq:exponent-nu-definition], gets a correction.
Since we only went to one-loop order, the expressions are only valid in first order of $\epsilon$
$$
    \frac{d}{d\ell} \delta r = \frac1\nu \delta r
        \qquad \nu_\mathrm{WF} = \frac12 + \frac14 \frac{N+2}{N+8}\epsilon + \mathcal{O}(\epsilon^2)\;.
$$
We conclude then for the critical exponent $\alpha$ using the hyperscaling relation
$$
\begin{aligned}
    \alpha_\mathrm{WF} = 2 - (d+z)\nu_\mathrm{WF}
        = 2 - (4-\epsilon)\nu_\mathrm{WF}
        = \frac12 \frac{4-N}{N+8}\epsilon + \mathcal{O}(\epsilon^2)
\end{aligned}
$$
and the other critical exponents can be calculated in first order in $\epsilon$ in a similar fashion.
Note that $\alpha_\mathrm{WF}$ changes sign as a function of $N$ at a critical flavor number $N_c = 4$.
In general, the critical flavor number will change with the inclusion of higher loop correction
and starting from second order $N_c$ will also depend on $\epsilon$.
If we see $\epsilon$ as an infinitesimal deviation from the upper critical dimension,
the value of $N_c$ is dominated by the lowest order in $\epsilon$ and the one-loop value becomes exact.

### RG flow at the upper critical dimension
At the upper critical dimension ($\epsilon = 0$) we can solve the RG flow equations analytically.
The equation for $\tilde{u}$ reduces to
$$
    \frac{d\tilde{u}}{d\ell} = - (N+8) \tilde{u}^2 \;,
$$
which is solved by
$$
    \tilde{u}(\ell) = \frac{1}{(N+8) \ell + \tilde{u}_0^{-1}} \;.
$$
with the initial value $\tilde{u}_0 = u(\ell=0)$.
Subsequently, after inserting this result into [@eq:phi4-rg-equations]
$$
    \frac{d\tilde{r}}{d\ell} = \left(2  -  \frac{N+2}{(N+8) \ell + \tilde{u}_0^{-1}}\right) \tilde{r} \;,
$$
it turns out that $\tilde{r}$ has no longer a pure power law dependence on $b$,
but instead acquires a logarithmic correction
$$
    r(\ell) \propto e^{2\ell} {((N+8)\ell + \tilde{u}_0^{-1})}^{-\frac{N+2}{N+8}}
		\sim b^{2} (\log b)^{-\frac{N+2}{N+8}} %\equiv b^{\frac1\nu} (\log b)^{\frac1{\hat{\nu}}}
$$ {#eq:r-log-corrections-phi4}
So the scaling is no longer captured by a single critical exponent $\nu = \frac12$,
but additionally one needs to specify the logarithmic scaling
with an exponent $\hat{\nu}$ such that $\xi \propto r^{-\nu} (\log r)^{\hat{\nu}}$.
To determine $\hat{\nu}$ we take the $\log$ on both sides of [@eq:r-log-corrections-phi4]
$$
	\log r \propto 2 \log b - \frac{N+2}{N+8} \log\log b
$$
and neglect the $\log\log$ term.
Substituting this back into [@eq:r-log-corrections-phi4] and evaluating $b$ at the correlation length, we obtain
$$
	\xi \propto r^{-\frac12} (\log r)^{\frac{N+2}{2(N+8)}} \;.
$$
Comparing with the above ansatz we find $\hat{\nu} = \frac{N+2}{2(N+8)}$.
Similar extensions can be defined for the other critical exponents
and there are analogs of scaling relations [@Kenna_2006],
but one has to keep in mind that hyperscaling may not hold at the upper critical dimension [@Luijten_1997].


## Cubic anisotropy and cubic fixed point {#sec:cubic-fixed-point}

One might ask how important the $O(N)$ symmetry of the interaction is for the above results,
or equivalently, how the RG flow changes, if we include some sort of anisotropy.
To explore this question we extend the theory with cubic anisotropy.
This example is discussed in [@Cardy_1996],
but we point out some details that will become important later,
when we discuss the effect of dipolar interactions.
<!--The RG analysis of cubic anisotropy is also discussed in [@Cardy_1996].-->
The action of this extended model is
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \vphi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\vphi + u (\phi^2)^2 + v \sum_i \phi_i^4\right) \;.
$$
where we have added the cubic anisotropy term $v$.
The bare propagator is of course the same as in the isotropic theory
$$
   G^{(0)}_{ij}(q, \omega) = \frac{\delta_{ij}}{\omega^2 + c^2q^2 + r} \;.
$$
Here we benefit from the particularity of the cubic anisotropy,
that is does not generate anisotropic corrections to the propagator.
In fact, a second rank tensor can not be anisotropic under cubic symmetry.

The two interactions $u$ and $v$ can be written as a single vertex
$$
    V_{ijkl} = u \delta_{ij}\delta_{kl} + v g_{ijkl} \;,
$$
where $g_{ijlk}$ is $1$ for $i=j=k=l$ and zero otherwise.
The diagrams contributing to self energy and vertex corrections look the same as in the isotropic theory.
However, we must now carefully write down the correct tensor contractions
and identify the all terms with the isotropic and anisotropic part of the vertex function
$$
    \Gamma_{ijkl} = \Gamma_u \delta_{ij}\delta_{kl} + \Gamma_v g_{ijkl}\;.
$$
As before, let us start with the self-energy correction
$$
\begin{aligned}
    \Sigma^{(1L)}_{ij} &= 2 (2V_{ijkl} + 4V_{iklj})\int_q G_{kl} \\
        &= 2 \big(2(u\delta_{ij}N + vg_{ijkl}\delta_{kl})
            + 4(u\delta_{ik}\delta_{jk} + vg_{iklj}\delta_{kl}) \big) I_1 \\
        &= (4(N + 2)u + 12v) \delta_{ij} I_1
\end{aligned}
$$
where $I_1$ is the same as in [@eq:integral-1] and we used the relations
$$
    g_{iklj}\delta_{kl} = g_{ijkl}\delta_{kl} = \delta_{ij} \;,
$$
where summation over repeated indices is implied.
For the calculation of the vertex correction we will also need
$$
    g_{ijkl}g_{klmn} = g_{ijmn} \;.
$$
To make the contractions more explicit
we label the diagrams with indices
$$
\diagramVCorrectionVV{i\!}{j\!}{\!k}{\!l}
    = \diagramVCorrectionVVLoop{i\!}{j\!}{\!k}{\!l}{i'}{j'}{k'}{l'}
+ \diagramVCorrectionVVPenguin{i\!}{j\!}{\!k}{\!l}{i'}{j'}{k'}{l'}
+ \diagramVCorrectionVVBox{i\!}{j\!}{\!k}{\!l}{i'}{j'}{k'}{l'}
$$
$$
\begin{aligned}
    \Gamma^{(1L)}_{ijkl}
        &= \frac12 \left[2^3 V_{iji'k'} V_{j'l'kl} + 2^5 V_{iji'k'}V_{j'kl'l} + 2^5 V_{ii'jk'}V_{j'kl'l}\right]\int_q G_{i'j'}G_{k'l'} \\
        &= \frac12 \big[2^3 (Nu^2\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ij}\delta_{kl} + uvg_{ijkl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ik}\delta_{jl} + uvg_{ikjl} + uvg_{ikjl} + v^2g_{ikjl})\big] I_2 \\
        &= 4\big[((N+8)u^2 + 6uv)\delta_{ij}\delta_{kl} + (12uv + 9v^2)g_{ijkl}\big] I_2 \;,
\end{aligned}
$$
where $I_2$ is the same as in [@eq:integral-2].
Finally, we end up with the RG equations
for $\tilde{u} = u/(2\pi^2 c^3)$ and $\tilde{v} = v/(2\pi^2 c^3)$ with the anomalous steps as in the previous section
$$\begin{aligned}
    \frac{d\tilde{r}}{dl} &= 2 r - (N + 2)\tilde{u}\tilde{r} - 3 \tilde{v}\tilde{r} \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u} - (N+8)\tilde{u}^2 - 6\tilde{u}\tilde{v} \\
    \frac{d\tilde{v}}{dl} &= \epsilon \tilde{v} - 12\tilde{u}\tilde{v} - 9\tilde{v}^2 \;.
\end{aligned}$$ {#eq:rg-flow-cubic-anisotropy}
The above equations reduce to the equations for an isotropic $\phi^4$-theory for $\tilde{v} = 0$
as one would expect.
Since $\tilde{v} = 0$ is also a fixed point of the last equation,
the Gaussian and WF fixed points are still present.
There are, however, two new fixed points:
One at $(\tilde{u}^*, \tilde{v}^*) = (0, \epsilon/9)$,
which we call Ising (I) fixed point,
since it corresponds to a set of $N$ completely decoupled Ising models,
and $(\tilde{u}^*, \tilde{v}^*) = (\frac{\epsilon}{3N}, \frac{\epsilon(N-4)}{9N})$,
which we call the Cubic (C) fixed point.

Analysing the stability of the fixed points is crucial for determining the critical behavior.
Since we have now two coupled equations, after linearization around a fixed point we get a matrix,
describing the flow close to the fixed points.
The eigenvalues determine the stability along the principle directions, given by the eigenvectors.

<!--
   -The Gaussian fixed point is equally unstable in both $\tilde{u}$ and $\tilde{v}$ direction,
   -$$
   -    \frac{d}{d\ell} \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
   -        = \begin{pmatrix} \epsilon & 0 \\ 0 & \epsilon \end{pmatrix}
   -        \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
   -$$
   -with two positive eigenvalues.
   -->
Before introducing the anisotropy, the WF fixed point was stable.
Now we obtain close to WF
$$
    \frac{d}{d\ell} \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
        = \begin{pmatrix} -\epsilon & -\frac{6\epsilon}{N+8} \\ 0 & -\frac{(4-N)\epsilon}{N+8} \end{pmatrix}
        \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix} \;,
$$
where we can simply read the eigenvalues off the diagonal.
The stability depends on the flavor number $N$,
since the second eigenvalue is positive for $N > 4$.
<!--
   -I fixed point
   -$$
   -    \frac{d}{d\ell} \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
   -        = \begin{pmatrix} \frac\epsilon3 & 0 \\ -\frac{4\epsilon}{3} & -\epsilon \end{pmatrix}
   -        \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
   -$$
   -->
For the C fixed point
$$
    \frac{d}{d\ell} \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
        = \begin{pmatrix} -\frac{(N+8)\epsilon}{3N} & -\frac{2\epsilon}{N} \\
			-\frac{4(N-4)\epsilon}{3N} & -\frac{(N-4)\epsilon}{N} \end{pmatrix}
        \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
$$
with the two eigenvalues
$$
    \lambda_C^{(1)} = -\epsilon
    \qquad \lambda_C^{(2)} = \frac{(4-N)\epsilon}{3N}
$$
This gives us already a qualitative understanding of the RG flow.
Below a critical flavor number $N_c = 4$ (see [@fig:rg-flow-cubic-below-nc]),
the WF fixed point is stable.
The C fixed point on the other hand is repulsive and effectively separates the parameter space into two regions.
For positive or not too large negative initial values of $v$ the cubic anisotropy term becomes irrelevant.
For strong negative anisotropy on the other hand, the system experiences runaway flow,
where cubic anisotropy eventually destabilizes the system at the quartic level.
From a Landau theory perspective this would mean a vanishing quartic term
necessitating the inclusion of a $\phi^6$ term.
This generically describes a first order transition.

![Stability of WF fixed point below critical $N$](figures/cubic_anisotropy_figures/cubic_anisotopy_rg_flow_below_Nc_neg_v_mod_sw.pdf){#fig:rg-flow-cubic-below-nc width=50%}

Above $N_c$ (see [@fig:rg-flow-cubic-above-nc])
the C fixed point is at a positive value of $\tilde{v}$ and becomes stable.
The WF fixed point becomes repulsive and for negative initial values of $\tilde{v}$
the situation is again one of runaway flow.
If the initial value of $v$ is positive the system will now be attracted to C
and as a result we would observe the critical exponents associated with C.
For the correlation length exponent this means
$$
    \nu_C = \frac12 + \frac{N-1}{6N} \epsilon + \mathcal{O}(\epsilon^2) \;.
$$
Consequently for the specific heat exponent
$$
    \alpha_C = \frac{4-N}{6N} \epsilon + \mathcal{O}(\epsilon^2) \;.
$$
There is still not $Z_\phi$ at first order in $\epsilon$, therefore $\eta = 0$.

![Stable cubic fixed point above critical $N$](figures/cubic_anisotropy_figures/cubic_anisotopy_rg_flow_above_Nc_neg_v_mod_sw.pdf){#fig:rg-flow-cubic-above-nc width=50%}

In conclusion, the effect of cubic anisotropy on critical behavior depends strongly on the flavor number $N$.
Below a critical value, which we find at the one-loop level to be $N_c = 4$,
we can safely ignore the effect of cubic anisotropy and the critical exponents are unchanged.
However, above $N_c$ the critical behavior is dominated by a new fixed point with different critical exponents.
