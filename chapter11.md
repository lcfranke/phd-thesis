\part{Criticality in Elastic Media}

\def\DiagramScale{0.5}

# Introduction to the theory of critical phenomena

In most situations in our every day lives,
regular thermodynamics is sufficient to explain what is happening around us.
This is because a fundamental assumption of thermodynamics is satisfied:
Fluctuations do not matter in the thermodynamic ($N \to \infty$) limit.
This hold for most first order phase transitions, but for second order transitions this is different:
Fluctuations do change the macroscopic properties of the system.

* Most common example is the critical endpoint in the liquid-vapor transition

## The renormalization group
* first, clear up misnomer
* RG is not a group
* renormalization is a related concept but is neither necessary nur sufficient to make use of the RG procedure

* The goal is to describe second order phase transitions where fluctuations become important
* getting closer to the critical point the correlation length $\xi$ diverges
* exactly at the critical point the length scale $\xi$ disappears and the system becomes self similar
* everything is then described by power laws that follow from fundamental scaling relations

* in statistical mechanics the thermal expectation value of an observable
  is given by the sum over all states weighted with the probability of the particular state being realized
$$
    \langle O \rangle = \frac1Z \sum_i O_i\; e^{-\beta E_i}
$$
where $O_i$ is the value of the operator in the particular state and $Z$,
the normalization factor, is called the *partition function*.

* in a field theory where state are no longer labeled by indices but instead described
  by a function of time and space, the field $\phi$, representing the order parameter,
  we move on to a path integral representation
$$
    \langle O \rangle = \frac1Z \int D\phi\; O(\phi)\; e^{-S[\phi]}
$$ {#eq:observable-path-integral}
* with the partition function
$$
    Z = \int D\phi e^{-S[\phi]}
$$ {#eq:partition-function}
* TODO: comment on the mathematical rigorousness of the definition of the path integral
* TODO: maybe show wick's theorem?
    * move to later when perturbation theory becomes an issue

* the action is assumed to be an analytical function(al)
  that can be expanded in powers of $\phi$ and its derivatives.
  In a convential naming of the parameters
$$
    S[\phi] = d^dr \left(\mathrm{const.} + h\phi + \frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2 + \dots\right)
    % TODO: factor 1/2
$$
The constant in $0^\text{th}$ order only leads to a constant factor
in both enumerator and denominator of equation [@eq:observable-path-integral] that cancels
and therefore doesn't change observable outcomes.
In case of an Ising type symmetry, where $\phi \to -\phi$ does not change the physics,
all odd orders must vanish, except in the presence of external fields that explicitly break the symmetry.
The $1^\text{st}$ order describes such an external field $h$,
which can be used as an experimental knob to probe the system.

* TODO: r is also experimental knob, how does this relate?

* role of tuning parameter $r$
    * stability of Gaussian theory, if $r$ is negative $\phi^4$-term is required to ensure stability

If the action only has quadratic terms, [@eq:partition-function] is a Gaussian integral
and everything can be calculated explicitly.
However, as soon as interactions are introduced the problem is no longer solvable analytically
and we have to resort to perturbation theory in order to make progress.
As a point of reference we present the Gaussian theory first and relate all subsequent results to that theory.
$$
\begin{aligned}
    S_G[\phi] &= \int d^dr \frac12 \left(r \phi^2 + c^2 (\nabla\phi)^2\right) \\
        &= \int \frac{d^dk}{(2\pi)^d} \frac12 (c^2 k^2 + r) \phi^2
\end{aligned}
$$
An important quantiy to consider is the two point correlation function,
which tracks how the order parameter at different points in space is correlated.
In Fourier space it is easy to see that
$$
  \langle \phi_k \phi_{-k} \rangle_0 = \frac{1}{c^2 k^2 + r} \;.
  % TODO: omega dependence?
  % maybe start with classical form and introduce imaginary time later
$$
Transforming back to real space in three dimensions gives the results
$$
  \langle \phi(x) \phi(0) \rangle_0 = \frac{1}{4\pi} \frac{e^{-\sqrt{r}x}}{x} \;.
$$

* intrinsic length scale: correlation length $\xi \propto r^{-\frac12}$
* if $r$ goes to $0$ correlation length diverges, there is no intrinsic length scale any more, correlation function goes with power law
    * in three dimensions it goes like $x^{-1}$
    * in general $x^{2-d}$

In general there will be interactions and the correlation function will not be so simple,
but if the interactions are small enough, we can describe 
$$
    S[\phi] = d^dr \left(\frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2 + u \phi^4 + \dots\right)
$$

Scaling

* If there is no cutoff in energy or momentum, rescaling doesn't change the phase space
* $k \to k/b$ with some $b>1$, $\phi_k = b^{-s_\phi}\phi_{k/b}$, $s_\phi$ is scaling dimension of $\phi$
    * TODO: how is this in general? scaling theory, valid only if r = 0?
    * $r \to b^{2s_\phi-d}r$
    * $c^2 \to b^{2s_\phi-d-2}c^2$
    * $u \to b^{4s_\phi-3d}u$
* to keep $\nabla^2$ term constant (RG condition) it has to be $s_\phi = (d+2)/2$, ergo the scaling dimensions of the parameters $r$ and $u$ are
    * $$ \frac{d\log r}{d\log b} = 2 $$ positive scaling dimension: relevant
    * $$ \frac{d\log u}{d\log b} = 4-d $$ depends on spatial dimension: relevant for $d<4$, irrelevant for $d>4$, marginal for $d=4$ (so we have to actually calculate something to learn more)
* when doing actual RG we may also have an anomalous scaling dimension, relative to the Gaussian one
  $$2s_\phi = d+2 + \eta$$
  where $\eta$ is the anomalous dimension.
  TODO: make connection to real space greens function $g(r) \propto r^{-d+2-\eta}$
* Mean field critical exponents:
  $$\nu = \left(\frac{d\log r}{d\log b}\right)^{-1} = \frac12$$
  $$\alpha = \frac{d\log ?}{d\log b} = 0$$
  $$\alpha = 2 - \nu d$$
  $$\eta = \frac{d\log Z_\phi}{d\log b} = 0$$
  TODO: explain Z factor
  $$\gamma = (2 - \eta)\nu = 1$$

Kardanoff RG

TODO: cite Kardanoff

* There is a physical cutoff $\Lambda \propto a^{-1}$, so integral in action is only over finite phase space

1.  Integrate out higher order modes. First we split the fields in a higher and lower modes:
    $$
        \phi = \begin{cases}
            \phi^< & \text{for $0 <k < \Lambda/b$} \\
            \phi^> & \text{for $\Lambda/b < k < \Lambda$}
        \end{cases}
    $$
    Then we rewrite the action as
    $$
        S[\phi] = S_0[\phi^<] + S_0[\phi^>] + S_\mathrm{int}[\phi^<, \phi^>]
    $$
    (note that $\phi^< \phi^>$ is zero everywhere, therefore Gaussian terms separate)
    We write the theory for only the long wavelength modes by averaging over the higher modes
    $$
        Z = \int D\phi^<\,D\phi^>\; e^{S_0[\phi^{<}]} e^{S_0[\phi^{>}]} e^{S_\mathrm{int}[\phi^<, \phi^{>}]}
          \equiv \int D\phi^<\; e^{S'[\phi^{<}]}
    $$
    with the new action
    $$
        S'[\phi^<] = S_0[\phi^<] + \log \left\langle e^{S_\mathrm{int}[\phi^<, \phi^>]} \right\rangle_0^>
    $$
    (the log is the reason why we are allowed to consider only connected diagrams (TODO: check))
    $$
        S'[\phi^<] = S_0[\phi^<] + \log \left\langle e^{S_\mathrm{int}[\phi^<, \phi^>]} \right\rangle_0^>
    $$
    The new action $S'$ is then calculated to some order in perturbation theory
    $$
        \left\langle e^{S_\mathrm{int}[\phi^<, \phi^>]} \right\rangle_0^> = \sum_n \frac{1}{n!}\left\langle \left(S_\mathrm{int}[\phi^<, \phi^>]\right)^n\right\rangle_0^>
    $$
2.  Scale momenta to recover the same phase space integral $k' = k/b$.
    Also scale field and so on
    $$
        S'[\phi'_{k'}] = S[\phi_k]
    $$
    If $S$ is renormalizable we will get the same form depending on new parameters
    $$
        S'(\{r', c', u', \dots\}) = S(\{r, c, u, \dots\})
    $$
3.  Find the flow equations of the parameters by considering infinitesimal rescaling $b = 1 + d\ell$ (or $b = e^\ell$)
    and calculate derivatives wrt $\ell$ then give the flow equations.

\newpage

## Imaginary time formalism for quantum criticality

## Example: $\phi^4$-theory to one loop order

In the usual $\phi^4$-theory with the action
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \phi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\phi + \frac{u}{4!} (\phi\cdot\phi)^2\right)
$$
where $\phi$ is an $N$-component real vector field.

This is a common example because it is the most generic extension to the Gaussian model,
the $\phi^4$ term is always present, independent of symmetry.
It is also interesting because this interaction is marginal in $3+1$ dimensions, a common case for Quantum critical points,
meaning that its fate when approaching criticality can not be determined immediately from a simple scaling analysis.

* $\phi^3$-theory would be marginal in $d = 6$

The propagator is an $N\times N$ matrix. Here the bare propagator is already diagonal
$$
    \langle \phi_{i,q,\omega}\phi_{j,-q,-\omega} \rangle = G_{ij}(q, \omega) = \frac{\delta_{ij}}{\omega^2 + c^2q^2 + r}
$$
We use Wick's theorem to calculate the self energy correction at $n$-th order
$$
    \frac{1}{n!} \left\langle \left(\frac{u}{4!}\left(\phi\cdot\phi\right)^2\right)^n \right\rangle
        = \frac12 \Sigma^{(n)}_{ij} \langle \phi_i \phi_j \rangle
$$
Where the factor $1/2$ is included to be consistent with the parametrization of $\mathcal{S}$.
At one loop order we only have to look at the first order diagram
$$
    \diagramPhiSelfEnergyV \quad=\quad \diagramPhiSelfEnergyVTadpole \quad+\quad \diagramPhiSelfEnergyVRainbow
$$
$$
\begin{aligned}
    \Sigma^{(1)}_{ij} &= - 2 \frac{u}{4!} \left(2\delta_{ij} \int_q G_{kk} + 4\int_q G_{ij}\right) \\
         &= - \frac{u}{4!}(4N\delta_{ij} + 8\delta_{ij}) \int_q \frac{1}{\omega^2 + c^2q^2 + r}
\end{aligned}
$$
where we used the shortcut
$$
    \int_{\omega,q} = \int_{-\infty}^\infty \frac{d\omega}{2\pi}\int \frac{d^dq}{(2\pi)^d}
$$
TODO: show how to calculate integral
$$
\begin{aligned}
    I_1 = \int_{\omega,q} \frac{1}{\omega^2 + c^2k^2 + r}
        = \int \frac{d^dk}{(2\pi)^d} \frac12 \frac{1}{\sqrt{c^2k^2 + r}}
        = \frac{4\pi}{(2\pi)^d} \frac12 \int dk \frac{k^2}{\sqrt{c^2k^2 + r}}
\end{aligned}
$$
so we get
$$
    I_1 = \frac{1}{8\pi^2 c^3} \left(c^2\Lambda^2 - r\log(\Lambda)\right)
$$

Similarly the correction to the vertex function $\Gamma$ at $n$-th order is defined by
$$
    \frac{1}{n!}\left\langle \left(\frac{u}{4!}\left(\phi\cdot\phi\right)^2\right)^n \right\rangle
        = \frac{\Gamma^{(n)}_{ijkl}}{4!} \langle \phi_i \phi_j \phi_k \phi_l \rangle
$$
the first non trivial contribution is from the 2nd order
$$
\diagramVCorrectionVV{}{}{}{}
    = \diagramVCorrectionVVLoop{}{}{}{}{}{}{}{}
    + \diagramVCorrectionVVPenguin{}{}{}{}{}{}{}{}
    + \diagramVCorrectionVVBox{}{}{}{}{}{}{}{}
$$
$$
\begin{aligned}
    \Gamma^{(2)}_{ijkl} &= \frac12 \left(\frac{u}{4!}\right)^2 \left(2^3\delta_{ij} \delta_{kl} \int_q G_{mn} G_{mn} + 2^5\delta_{ij} \int_q G_{km} G_{ml} + 2^5 \int_q G_{ik} G_{jl}\right) \\
         &= \frac12 \left(\frac{u}{4!}\right)^2 (2^3 N\delta_{ij}\delta_{kl} + 2^5\delta_{ij}\delta_{kl} + 2^5\delta_{ik}\delta_{jl}) \int_q \frac{1}{(\omega^2 + c^2q^2 + r)^2}
\end{aligned}
$$
TODO: show how to calculate integral

The correction to the coupling parameters are
$$
\begin{aligned}
    r &= r_0 - \frac{u_0}{4!}(4N+8) \frac{K_4}{c^3} r_0 \log b \\
    u &= u_0 - \frac{u_0^2}{4!}(4N+32) \frac{K_4}{c^3} \log b
\end{aligned}
$$
$$
\begin{aligned}
    r' &= b^{2z} \left(r_0 - \frac{u_0}{6}(N+2) \frac{K_4}{c^3} r_0 \log b\right) \\
    u' &= b^{3z-d} \left(u_0 - \frac{u_0^2}{6}(N+8) \frac{K_4}{c^3} \log b\right) \\
    c'^2 &= b^{2z-2} c^2
\end{aligned}
$$
In the end these contribution enter the RG equations
$$
\begin{aligned}
    \frac{dr}{d\ell} &= 2 r - (N+2) r \tilde{u} \\
    \frac{d\tilde{u}}{d\ell} &= \epsilon \tilde{u} - (N+8) \tilde{u}^2
\end{aligned}
$$
with $\tilde{u} = \frac{K_4}{6c^3} u$ and $\ell = \log b$ (with $b \geq 1$).
They have the usual Gaussian ($\tilde{u}^* = 0$) and Wilson-Fisher ($\tilde{u}^* = \epsilon/(N+8)$) fixed points.

TODO: show how to calculate critical exponents

At the upper critical dimension ($\epsilon = 0$) we can solve the above equations analytically.
For $\tilde{u}$ we get
$$
    \tilde{u}(\ell) = \frac{\tilde{u}_0}{(N+8) \ell + \tilde{u}_0}
$$
Subsequently, for $r$ we get
$$
    r \propto  b^{2} (\log b)^{-\frac{N+2}{N+8}}
$$

TODO: cubic aniso cubic fixed point

## Cubic anisotropy and cubic fixed point
