\part{Criticality in Elastic Media}

\def\DiagramScale{0.5}

# Introduction to the theory of critical phenomena

In most situations in our every day lives,
regular thermodynamics is sufficient to explain what is happening around us.
This is because a fundamental assumption of thermodynamics is satisfied:
Fluctuations do not matter in the thermodynamic ($N \to \infty$) limit.
This hold for most first order phase transitions, but for second order transitions this is different:
Fluctuations do change the macroscopic properties of the system.


## The renormalization group
* Not a group

State given by field $\phi$
$$
    \langle O \rangle = \frac1Z \int D\phi\; O\; e^{-S[\phi]}
$$ {#eq:observable}
Normalization by partition function
$$
    Z = \int D\phi e^{-S[\phi]}
$$
Action is assumed to be an analytical function(al) that can be expanded in powers of $\phi$ and its derivatives
$$
    S[\phi] = \mathrm{const.} + \int \phi^2 + \int (\partial_\tau\phi)^2 + \int (\nabla\phi)^2 + \mathcal{O}(\phi^4)
$$
TODO: $h\phi$ term, $\phi^3$ term?, symmetry argument, coefficients

The constant part leads to a constant factor that cancels in equation [@eq:observable]
and therefore doesn't change and observable outcomes.

If the action only has quadratic terms, also called a Gaussian theory,
everything can be calculated explicitly,
but as soon as interactions are introduced the problem is no longer solvable analytically
and we have to resort to perturbation theory in order to make progress.

* role of tuning parameter $r$
* correlation function (in Gaussian theory)
  $$
      \langle \phi_k \phi_{-k} \rangle_0 = \frac{1}{\omega^2 + c^2 q^2 + r}
  $$
  in real space in 3 dimensions
  $$
      \langle \phi(x) \phi(0) \rangle_0 = \frac{1}{4\pi} \frac{e^{-\sqrt{r}x}}{x}
  $$
* intrinsic length scale: correlation length $\xi \propto r^\frac12$
* if $r$ goes to $0$ correlation length diverges, there is no intrinsic length scale any more, correlation function goes with power law

Scaling

* If there is no cutoff, rescaling doesn't change the phase space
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
  TODO: make connetcion to real space greens function $g(r) \propto r^{-d+2-\eta}$
* Mean field critical exponents:
  $$\nu = \left(\frac{d\log r}{d\log b}\right)^{-1} = \frac12$$
  $$\alpha = \frac{d\log ?}{d\log b} = 0$$
  $$\alpha = 2 - \nu d$$
  $$\eta = \frac{d\log Z_\phi}{d\log b} = 0$$
  TODO: explain Z factor
  $$\gamma = (2 - \eta)\nu = 1$$

Kardanoff RG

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
    (the log is the reason why we are allowd to consider only connected diagrams (TODO: check))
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

## Example: $\phi^4$-theory

In the usual $\phi^4$-theory with the action
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \phi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\phi + \frac{u}{4!} (\phi\cdot\phi)^2\right)
$$
where $\phi$ is an $N$-component real vector field.

This is a common example because it is the most generic extension to the Gaussian model,
the $\phi^4$ term is always present, indepentent of symmetry.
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

