---
autoEqnLabels: true
documentclass: scrreprt
---

\def\DiagramScale{0.5}

# Introduction

In most situations in our every day lives,
regular thermodynamics is sufficient to explain what is happening around us.
This is because a fundamental assumption of thermodynamics is satisfied:
Fluctuations do not matter in the thermodynamic ($N \to \infty$) limit.
This hold for most first order phase transitions, but for second order transitions this is different:
Fluctuations do change the macroscopic properties of the system.


# The renormalization group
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

# Quantum criticality on a compressible lattice

<!-- ## Wave function renomalization-->
<!--
   -$$
   -\begin{aligned}
   -    \Omega'^2 + c'q'^2 + r' &= b^{d-2a} \Big[2N \lambda^2 (\dots) \\
   -        &- 4\lambda^2 \frac{K_3}{4\rho} \left(Z \omega^2 - \frac{Z}{3} c^2 q^2 + Z\frac{(2c+c_s)(c+c_s)}{2c^2} r\right) \\
   -        &- (4N+8) \frac{u}{4!} \frac{K_4}{c^3} r
   -    \Big]
   -\end{aligned}
   -$$
   -->

## Model
Here we consider the model
$$
\begin{aligned}
    S = \int d\tau d^d&x \Big(\frac12 \phi^T(x) (r - c^2\partial_x^2 - \partial_\tau^2) \phi(x)
        + \frac{u}{4!} (\phi(x)\cdot\phi(x))^2 \\
        &+ \frac12 u_i(x) (- \rho\partial_\tau^2 \delta_{il} - C_{ijkl} \partial_j \partial_k) u_l(x)
        + \lambda (\phi(x) \cdot \phi(x)) (\nabla \cdot u) \Big)
\end{aligned}
$$
in $D = d + z$ dimensions.

<!--TODO: talk more about C tensor and stability criteria, move to notation kappa+mu-->

* Scaling analysis: $s_\phi = s_u = (d+2)/2$ for Gaussian theory
    - $\lambda$ term is marginal

## RG Procedure
After integrating out fast modes we find the renormalized quantities
$$
\begin{aligned}
    Z &= 1 + \frac{8K_4}{\rho} \frac{1}{c_0c_s(c_0+c_s)^3} \lambda_0^2 \log\Lambda \\
    c^2 &= c_0^2 - \frac{8K_4}{3\rho} \frac{1}{c_0c_s(c_0+c_s)^3} \lambda_0^2 c_0^2 \log\Lambda \\
    r &= r_0 + \frac{K_4}{c^3} \left(2N X \lambda_0^2
        + 4 \frac{\lambda_0^2}{\rho} \frac{2c + c_s}{c_s(c+c_s)^2}
        - \frac{(N+2)}{6} u_0\right) r_0 \log\Lambda \\
    \rho &= \rho_0 \\
    D_{ij} &= C_{iklj} k_k k_l
        = D^0_{ij} - k_i k_j 2N \lambda_0^2 \frac{K_4}{c^3}\log\Lambda
        = \left(C_{ijkl}^0 - \delta_{ij}\delta_{kl} 2N \lambda_0^2 \frac{K_4}{c^3}\log\Lambda\right) k_j k_k  \\
    u &= u_0 % [+ 12 \lambda^2 X]
    + \Big(
        \frac{24 K_4}{\rho} \frac{2c + c_s}{c^3c_s(c+c_s)^2} u_0 \lambda_0^2
        - (N+8) \frac{K_4}{6c^3} u_0^2 \\
        &\qquad\qquad- \frac{4K_4}{\rho^2} \frac{c^2 + 3cc_s + c_s^2}{c^3c_s^3(c+c_s)^3} \lambda_0^4
    \Big) \log\Lambda \\
    \lambda &= \lambda_0 + \left(
        \frac{4K_4}{\rho} \frac{2c + c_s}{c^3c_s(c+c_s)^2} \lambda_0^3
        - (N+2) \frac{K_4}{6c^3} u_0 \lambda_0
    \right) \log\Lambda
\end{aligned}
$$
where $X = \lim_{\omega\to0,k\to0} k^TGk$.

Next we scale $k \to bk$ ($\omega \to b^z\omega$),
so that $\phi'_k = b^{a_\phi} \sqrt{Z} \phi_{bk}$ and $u'_k = b^{a_u} u_{bk}$
$$
\begin{aligned}
    S'_\text{ord} &= \frac12 \int_k b^{d+z-2a_\phi} \phi'_k \left[b^{2z} \omega^2 + Z^{-1} c^2(b\Lambda) b^2 k^2 + Z^{-1} r(b\Lambda)\right] \phi'_{-k} \\
    S'_\text{lat} &= \frac12 \int_k b^{d+z-2a_u} u'_k (b^{2z}\rho\omega^2 + b^2 D(bk, b\Lambda)) u'_{-k} \\
\end{aligned}
$$
Then we have
$$
    S'_4 = Z^{-2} b^{3d+3z-4a_\phi} \frac{u(b\Lambda)}{4!} \iiint_{k,q,p} \phi'_k\phi'_q\phi'_p\phi'_{-k-q-p}
$$
and
$$
    S'_\text{int} = Z^{-1} b^{1+2d+2z-2a_\phi-a_u} \lambda(b\Lambda) \iint_{k,q} [ik\cdot u'_k] \phi'_q\phi'_{-k-q}
$$
We choose to keep the $\omega^2$ terms invariant using
$$
    2a_\phi = d + 3z %+ \O(\epsilon^2) ?
        = 2a_u
$$
(absorb $Z$ factor into $a_\phi$?)
Thus we arrive at
$$
\begin{aligned}
    S'_\text{crit} &= \int_k \frac12 \phi'_k (\omega^2 + c'^2k^2 + r') \phi'_{-k}
        + \int_k\int_q\int_p \frac{u'}{4!} \phi'_k\phi'_q\phi'_p\phi'_{-k-q-p} \\
    S'_\text{lat} &= \int_k \frac12 u'_k (\rho\omega^2 + D') u'_{-k} \\
    S'_\text{int} &= \int_k \int_q \lambda' k\cdot u'_k \phi'_q \phi'_{-k-q}
\end{aligned}
$$
where we have
$$
\begin{aligned}
    r'&= \frac{b^{-2z}}{Z} r  &\qquad
        u' &= \frac{b^{d-3z}}{Z^2} u \\
    {c'}^2 &= \frac{b^{2-2z}}{Z} c^2 &\qquad
        \lambda' &= \frac{b^{1 + \frac{d}{2} - \frac52 z}}{Z} \lambda \\
    {c'}_s^2 &= b^{2-2z}c_s^2
\end{aligned}
$$
For the renormalization group equations we once again have to remember that we actually integrated over a momentum shell from $b\Lambda$ to $\Lambda$.
Therefore we replace $\log\Lambda$ with $-\log b$ in self energy and vertex correction equations,
then we define $l = -\log b$ and focus on the case of infinitesimal $l$ for the flow,
which allows us to use
$$
    Z^{-1} = \frac{1}{1 - \alpha \log b} = \frac{1}{1 + \alpha l} = 1 - \alpha l + \O(l^2)
$$
Further taking only fist order in $l$ into account gives the flow equations
$$
\begin{aligned}
    \frac{dc^2}{dl} &= \left(2z - 2 - \frac{4}{3\pi^2\rho} \frac{\lambda^2}{cc_s(c+c_s)^3} \right) c^2 \\
    \frac{dc_s^2}{dl} &= (2z - 2)c_s^2 - \frac{N}{4\pi^2\rho} \frac{\lambda^2}{c^3} \\
    \frac{dr}{dl} &= \bigg(2z - \frac{1}{\pi^2\rho} \frac{\lambda^2}{cc_s(c+c_s)^3}
        %+ \frac{N}{4\pi^2} X \frac{\lambda^2}{c^3} \\
        + \frac{1}{2\pi^2\rho} \frac{2c + c_s}{c_s(c+c_s)^2} \frac{\lambda^2}{c^3}
        - \frac{N+2}{48\pi^2} \frac{u}{c^3}\bigg) r  \\
    \frac{du}{dl} &= (3z - d)u
        - \frac{2}{\pi^2\rho} \frac{\lambda^2 u}{cc_s(c+c_s)^3}
        + \frac{3}{\pi^2\rho} \frac{2c + c_s}{c^3c_s(c+c_s)^2} u \lambda^2 \\
        &\qquad - \frac{(N+8)}{48\pi^2} \frac{u^2}{c^3}
        - \frac{1}{2\pi^2\rho^2} \frac{c^2 + 3cc_s + c_s^2}{c^3c_s^3(c+c_s)^3} \lambda^4 \\
    \frac{d\lambda}{dl} &= \left(\frac{5z - d - 2}{2}
        - \frac{1}{\pi^2\rho} \frac{\lambda^2}{cc_s(c+c_s)^3}
        + \frac{1}{2\pi^2\rho} \frac{2c + c_s}{c^3c_s(c+c_s)^2} \lambda^2
        - \frac{N+2}{48\pi^2} \frac{u}{c^3} \right) \lambda
\end{aligned}
$$
where <!--$\epsilon = 3z - d$ and-->
$c_s^2 = C_{11}/\rho$ is the speed of sound (longitudinal waves) squared.

## Discussion

### Velocities
<!--
   -With $\eta = c_s/c$
   -$$
   -    \frac{d\eta}{dc} = \frac1c \left(\frac{3N}{8} (1+\eta)^3 - 2\eta\right)
   -$$
   -and $\eta' = \eta+1$
   -$$
   -    \frac{d\eta}{dc} = \frac1c \left(\frac{3N}{8} \eta^3 - 2\eta + 2\right)
   -$$
   -->
Using $dc^2/dl = 2c\,dc/dl$ and similar for $c_s$ we can construct an equation for $c_s(c)$
$$
    \frac{dc_s}{dc} = \frac{dc_s}{dl}\Big/\frac{dc}{dl} = \frac{3N}{16} \left(1 + \frac{c_s}{c}\right)^3
$$
Alternatively with $\eta = c_s/c$
$$
     c\frac{d\eta}{dc} = \left(\frac{3N}{16} (1+\eta)^3 - \eta\right)
$$
Separation of variables
$$
     \int\frac{dc}{c} = \int\frac{d\eta}{a (1+\eta)^3 - \eta}
$$
with $a = 3N/16$.

### Flowing dynamical exponent

A different way of looking at this is to modify the dynamical exponent $z$.
The flow of $c$ can be made to vanish by choosing
$$
    z = 1 + \frac{2}{3\pi^2\rho} \frac{\lambda^2}{cc_s(c+c_s)^3}
$$
which results in the equations
$$
\begin{aligned}
    \frac{dc_s^2}{dl}
        &= \frac{\lambda^2}{4\pi^2\rho} \left(\frac{16}{3}\frac{c_s}{c(c+c_s)^3} - \frac{N}{c^3}\right) \\
    \frac{du}{dl} &= (3 - d)u
        + \frac{3}{\pi^2\rho} \frac{2c + c_s}{c^3c_s(c+c_s)^2} u \lambda^2
        - \frac{(N+8)}{48\pi^2} \frac{u^2}{c^3}
        - \frac{1}{2\pi^2\rho^2} \frac{c^2 + 3cc_s + c_s^2}{c^3c_s^3(c+c_s)^3} \lambda^4 \\
    \frac{d\lambda^2}{dl} &= \left(3 - d
        + \frac{4}{3\pi^2\rho} \frac{\lambda^2}{cc_s(c+c_s)^3}
        + \frac{1}{\pi^2\rho} \frac{2c + c_s}{c^3c_s(c+c_s)^2} \lambda^2
        - \frac{N+2}{24\pi^2} \frac{u}{c^3} \right) \lambda^2
\end{aligned}
$$

### Simplified equations
\def\tg{\tilde{u}}
One of the equations can be eliminated using the new variables
$$
\begin{aligned}
    \eta &= \frac{c_s}{c} \\
    \tg &= \frac{u}{c^3} \\
    \tilde{\lambda}^2 &= \frac{\lambda^2}{C_{11}c^3} = \frac{\lambda^2}{\rho c_s^2 c^3}
\end{aligned}
$$
resulting in the equations
$$
\begin{aligned}
    \frac{d\eta}{dl} &= \frac{1}{8\pi^2} \left(\frac{16}{3} \frac{\eta^2}{(1+\eta)^3} - N\eta \right) \tilde{\lambda}^2 \\
    \frac{d\tg}{dl} &= (3 - d)\tg
        + \frac{3}{\pi^2} \frac{(2 + \eta)\eta}{(1+\eta)^2} \tg \tilde{\lambda}^2
        - \frac{(N+8)}{48\pi^2} \tg^2
        - \frac{1}{2\pi^2} \frac{(1 + 3\eta + \eta^2)\eta}{(1+\eta)^3} \tilde{\lambda}^4 \\
    \frac{d\tilde{\lambda}^2}{dl} &= \left(3 - d
        + \frac{1}{\pi^2} \frac{(2 + \eta)\eta}{(1+\eta)^2} \tilde{\lambda}^2
        - \frac{N+2}{24\pi^2} \tg
        + \frac{N}{4\pi^2} \tilde{\lambda}^2 \right) \tilde{\lambda}^2 \\
\end{aligned}
$$

### Generalized transformations
\def\tl{\tilde{\lambda}_x}
Starting from the last iteration of the equations,
we can write down in a generalized version of the above transformations
$$
    \tl^2 = \frac{\lambda^2}{\rho c_s^x}
$$
and using
$$
    \frac{d\tl^2}{dl} = \tl^2 \left( \frac{1}{\lambda^2} \frac{d\lambda^2}{dl}
        - \frac{x}{2c_s^2} \frac{dc_s^2}{dl} \right)
$$
which leads to the equations
$$
\begin{aligned}
    \frac{dc_s}{dl}
        &= \frac{1}{8\pi^2} \left(\frac{16}{3}\frac{c_s}{c(c+c_s)^3} - \frac{N}{c^3}\right) \tl^2c_s^{x-1} \\
    \frac{du}{dl} &= \epsilon u
        + \frac{3}{\pi^2} \frac{2c + c_s}{c^3(c+c_s)^2} c_s^{x-1} \tl^2 u
        - \frac{N+8}{48\pi^2} \frac{u^2}{c^3} \\
        &\qquad - \frac{1}{2\pi^2} \frac{c^2 + 3cc_s + c_s^2}{c^3(c+c_s)^3} c_s^{2x-3} \tl^4 \\
    \frac{d\tl^2}{dl} &= \bigg(\epsilon
        + \frac{2(2-x)}{3\pi^2} \frac{c_s^{x-1}\tl^2}{c(c+c_s)^3}
        + \frac{1}{\pi^2} \frac{2c + c_s}{c^3(c+c_s)^2} c_s^{x-1} \tl^2 \\
        &\qquad - \frac{N+2}{24\pi^2} \frac{u}{c^3}
        + \frac{xN}{8\pi^2c^3} c_s^{x-2} \tl^2 \bigg) \tl^2
\end{aligned}
$$
If $x > 1$ then the first equation has a fixpoint at $c_s = 0$.
However, if $x < \frac32$ then the last term of the second equation diverges at that fixpoint
and if $x < 2$ the last term of the third equation does.
Therefore to have a well defined fixpoint at finite $\tl$ and $u$ we need $x \geq 2$.

On the other hand, for $x > 2$ all terms depending on $\tl$ vanish at the fixpoint.
This means that the flow vanishes for arbitrary $\tl$.
The interesting case is at $x = 2$.

For the sake of completeness: If $x < 1$ there is an unstable fixpoint at $c_s = \infty$,
at which all terms depending on $\tl$ vanish and we get WF like behaviour.
The flow is still always negative and goes to small $c_s$,
but there is a singularity at $c_s = 0$.

For the case $x = 1$ the first equation does not have any fixpoints except those where $\tl = 0$.

### Critical Exponents
Using the above equations for $x = 2$, we find a fixpoint at $c_s* = 0$ and
\def\tls{(\tilde{\lambda}^*)^2}
$$
\begin{aligned}
     u^* &= \frac{48\pi^2 c^3 \epsilon}{N+8}
        =  \frac{6 \epsilon c^3}{K_4(N+8)} \\
     \tls
        &= \frac{8\pi^2c^3}{2N} \left( \frac{N+2}{24\pi^2} \frac{u^*}{c^3} - \epsilon \right)
        = \frac{\epsilon c^3}{N K_4} \left( \frac{N+2}{N+8} - \frac12 \right)
\end{aligned}
$$
Which gives a real positive value for $\lambda^*$ if $N > 4$ and $\lambda^* = 0$ at $N = 4$.
However, this fix point is unstable and $\tilde{\lambda}^2$ is a relevant direction at this fixpoint
with eigenvalue $+2[(N+2)/(N+8) - \frac12]\epsilon$.

The equation for $r$ close to this fixpoint is
$$
    \frac{d(\delta r)}{dl} = \left(2 - \frac{N+2}{48\pi^2} \frac{u^*}{c^3}\right) \delta r
        = \left(2 - \frac{N+2}{N+8}\epsilon\right) \delta r
$$
and
$$
    z = 1 + \frac{2}{3\pi^2} \frac{c_s\tilde{\lambda}^2}{c(c+c_s)^3} \Rightarrow z^* = 1
$$
Therefore the critical exponents $\nu$ and $\alpha$ are the same as for the Wilson-Fisher-fixpoint.

### Wilson-Fisher-fixpoint
At the WF fixpoint we have
$$
    y_r = 2 - \frac{N+2}{N+8}\epsilon
$$
therefore
$$
    \nu = \frac{1}{y_r} = \frac12 \frac{1}{1 - \frac{N+2}{N+8}\frac\epsilon2} = \frac12 \left(1 + \frac{N+2}{N+8}\frac\epsilon2\right) + \mathcal{O}(\epsilon^2)
$$
$$
    \alpha = 2 - \nu (d+z)
        = 2 - \frac{3+z}{2} + \frac{10 - (N+2)z - N}{N+8} \frac\epsilon4 + \mathcal{O}(\epsilon^2)
$$
For $z=1$:
$$
    \alpha = \frac{4-N}{N+8} \frac\epsilon2 + \mathcal{O}(\epsilon^2)
$$
Critical exponent $\eta$:
$$
    \eta %= y_h - \frac{d+z}{2} - 1 % or
        = y_h - a_\phi
        = y_h - \frac{d+3z}{2}
        = \frac{1}{\pi^2} \frac{c_s^* (\tilde{\lambda}^*)^2}{c(c_0+c_s^*)^3} = 0
$$
<!--
   -
   -## Equations a la Bergman, Halperin
   -If we want to make the analog transformations to Bergman and Halperin we should consider
   -$$
   -\begin{aligned}
   -    \tilde{\lambda}^2 &= \frac{\lambda^2}{2\rho c_s^2 c^3} \\
   -    g &= \frac{u}{4!\, c^3} - \frac{\lambda^2}{2\rho c_s^2 c^3}
   -\end{aligned}
   -$$
   -resulting in the equations
   -$$
   -\begin{aligned}
   -    \frac{dg}{dl} &= \epsilon g
   -        - \frac{(N+8)}{2\pi^2} g^2
   -        - \frac{1}{2\pi^2} \frac{2(3+\eta)}{(1+\eta)^3} g\tilde{\lambda}^2
   -        + \frac{1}{12\pi^2} \frac{23\eta^3 + 69\eta^2 + 23\eta - 24}{(1+\eta)^3} \tilde{\lambda}^4 \\
   -    \frac{d\tilde{\lambda}^2}{dl} &= \left(\epsilon
   -        - \frac{N+2}{\pi^2} g
   -        - \frac{1}{2\pi^2} \left(\frac{4}{(1+\eta)^2} + N\right) \tilde{\lambda}^2 \right) \tilde{\lambda}^2 \\
   -    \frac{dr}{dl} &= \left(2
   -        - \frac{N+2}{2\pi^2} g
   -        - \frac{1}{2\pi^2} \left(\frac{2+\eta}{(1+\eta)^3} + N\right) \tilde{\lambda}^2
   -        \right) r
   -\end{aligned}
   -$$
   -But it seems to be better to look at
   -$$
   -\begin{aligned}
   -    \tilde{\lambda}^2 &= \frac{\lambda^2}{2\rho c_s^2 c^3} \\
   -    g &= \frac{u}{4!\, c^3}
   -\end{aligned}
   -$$
   -resulting in
   -$$
   -\begin{aligned}
   -    \frac{dg}{dl} &= (3 - d)g
   -        - \frac{N+8}{2\pi^2} g^2
   -        + \frac{6}{\pi^2} \frac{\eta(2 + \eta)}{(1+\eta)^2} g \tilde{\lambda}^2
   -        - \frac{1}{12\pi^2} \frac{\eta(1 + 3\eta + \eta^2)}{(1+\eta)^3} \tilde{\lambda}^4 \\
   -    \frac{d\tilde{\lambda}^2}{dl} &= \left(3 - d
   -        + \frac{1}{2\pi^2} \left(N + 4 - \frac{4}{(1+\eta)^2}\right) \tilde{\lambda}^2
   -        - \frac{N+2}{\pi^2} g \right) \tilde{\lambda}^2 \\
   -    \frac{dr}{dl} &= \left(2
   -        - \frac{N+2}{2\pi^2} g
   -        - \frac{1}{3\pi^2} \frac{\eta(8 + 9\eta+3\eta^2))}{(1+\eta)^3} \tilde{\lambda}^2
   -        \right) r
   -\end{aligned}
   -$$
   -
   -Fixpoints
   -$$
   -\arraycolsep=1.4pt\def\arraystretch{1.8}
   -\begin{array}{lllll}
   -    \text{G:} \hspace{2em}& \eta^* = 0 \hspace{1em}& g^* = 0
   -        & \tilde{\lambda}^2^* = 0 & y_r = 2 \\
   -    \text{WF:} & \eta^* = 0 & g^* = \frac{2\pi^2\epsilon}{N+8}
   -        & \tilde{\lambda}^2^* = 0 & y_r = 2 - \frac{N+2}{N+8}\epsilon \\
   -    \text{Q1:} & \eta^* = 0 & g^* = 0
   -        & \tilde{\lambda}^2^* = -\frac{2\pi^2\epsilon}{N} & y_r = 2 \\
   -    \text{Q2:} & \eta^* = 0 & g^* = \frac{2\pi^2\epsilon}{N+8}
   -        ~& \tilde{\lambda}^2^* = \frac{2\pi^2(N-4)\epsilon}{N(N+8)} & y_r = 2 - \frac{N+2}{N+8}\epsilon
   -\end{array}
   -$$
   -Q1 alway has a negative value for $\tilde{\lambda}^2^*$ which is unphysical in the case of constant pressure.
   -Q2 has a non-negative $\tilde{\lambda}^2^*$ values only for $N \geq 4$.
   -For $N = 4$ it coinsides with the Wilson-Fisher fixpoint.
   -->

### Internal stress
$$
    S'[\epsilon] = S[\epsilon] + \int d^3r d\tau \sigma_{ij} \epsilon_{ij}(r, \tau)
        %= S[\epsilon] + \sigma_{ij} \tilde{\epsilon}_{ij}(0, 0)
        = S[\epsilon] + \sigma_{ij} E_{ij}
$$
$$
    \sigma_{ij} = \sigma_{0,ij} + \lambda \langle \phi^2 \rangle_0 \delta_{ij}
$$
$$
    \sigma'_{ij} = b^{-a_u+1}\sigma_{ij}
$$
$$
    \frac{d\sigma_{ij}}{dl} = (1-a_u) \sigma_{ij} + \frac{N \lambda r}{8\pi^2 c^3} \delta_{ij}
$$
at $z=1$ and $d=3-\epsilon$
$$
    \frac{d\sigma_{ij}}{dl} = \left(2 - \frac\epsilon2\right) \sigma_{ij} - \frac{N \lambda r}{8\pi^2 c^3} \delta_{ij}
$$

### Analytical solution close to Gaussian fixpoint in $d=3$
Unfourtunately the equations are only solvable in the limit of small $\eta$
$$
\begin{aligned}
    \frac{d\eta}{dl} &=-\frac{N\eta\tilde{\lambda}^2}{4\pi^2} \\
    \frac{dg}{dl} &=-\frac{(N+8) g^2}{2\pi^2} \\
    \frac{d\tilde{\lambda}^2}{dl} &=\frac{N\tilde{\lambda}^4}{2\pi^2}-\frac{(N+2)g\tilde{\lambda}^2}{\pi^2}
\end{aligned}
$$
Now it is possible to solve the equation for $g$ indepentently.
$$
    g(l) = \frac{g_0}{\frac{(N+8)}{2\pi^2} g_0 l + 1}
$$
Subsequently the $\tilde{\lambda}^2$ equation can be solved
$$
    \tilde{\lambda}^2(l) = \begin{cases}
        \frac{(N-4) g_0 \tilde{\lambda}^2_0}{
            \left((N-4)g_0 - N\tilde{\lambda}^2_0\right)
            \left(\frac{N+8}{2\pi^2} g_0 l + 1\right)^{\frac{2 (N+2)}{N+8}}
            +  N \tilde{\lambda}^2_0 \left(\frac{N+8}{2\pi^2} g_0 l + 1\right)
        } & N \neq 4 \\
        \frac{3 g_0 \tilde{\lambda}^2 _0}{\left(\frac{6 g_0 l}{\pi^2}+1\right) \left(3 g_0-\tilde{\lambda}^2 _0
           \log \left(\frac{6 g_0 l}{\pi^2}+1\right)\right)} & N = 4
    \end{cases}
$$
And we can read off the critireon for this expression having a singularity at finite $l$ if
$$
    \tilde{\lambda}^2_0 = \frac{N-4}{N} g_0
$$

<!--TODO: add discussion points from paper-->

# Quantum criticality with dipolar interaction

\def\u{\tilde{u}}

## $\phi^4$-theory for only transversal modes
In systems were $N = d$ there can be dipole-dipole interaction, resulting in another contribution to the action
$$
    \mathcal{S}_\mathrm{dipolar} = \lambda \int_q \frac{(q\cdot\phi)^2}{q^2}
$$
This splits the $N = d$ modes of $\phi$ into $d-1$ transversal modes ($q\cdot\phi = 0$)
and one longitudinal mode ($q\cdot\phi \neq 0$).
The longitudinal mode is the only one that sees the dipolar interaction
in the form of a changed gap $r_l = r + \lambda$.
Assuming $\lambda$ is positive this means the longitudinal mode will be stabilized by dipolar interaction
when the transversal approach criticality ($r \to 0$).
Therefore we consider the Green's function only for the transversal modes
$$
    G_{ij}(q, \omega) = \frac{\delta_{ij} - n_i n_j}{\omega^2 + c_t^2q^2 + r}
$$
with $n_i = q_i/q$.
Using the identities
$$
\begin{aligned}
    \int_{\hat{q}} n_in_j &= \frac{S_d}{d} \delta_{ij} \\
    \int_{\hat{q}} n_in_jn_kn_l &= \frac{S_d}{d(d+2)} (\delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk})
\end{aligned}
$$
we can calculate the one loop self energy correction
$$
\begin{aligned}
    \Sigma^{(1)}_{ij} &= 2 \frac{u}{4!} \left(2\delta_{ij} \int_q G_{mm} + 4\int_q G_{ij}\right) \\
        &= 2 \frac{u}{4!} \left(2(d - 1) \delta_{ij} + 4\left(1-\frac{1}{d}\right) \delta_{ij}\right) I_1
\end{aligned}
$$
where we have defined
$$
    I_n = \int_q \frac{1}{(\omega^2 + c^2q^2 + r)^n}
$$
Similarly the vertex correction can be written as
$$
    \Gamma^{(2)}_{ijkl} = \frac12 \left(\frac{u}{4!}\right)^2 \left(2^3 \delta_{ij}\delta_{kl} \int_q G_{mn} G_{mn}
            + 2^5 \delta_{ij} \int_q G_{km} G_{ml}
            + 2^5 \int_q G_{ij} G_{kl}\right)
$$
As an example the last term is
$$
\begin{aligned}
    \int_q G_{ij} G_{kl} &= \int_q \frac{(\delta_{ij} - n_in_j)(\delta_{kl} - n_kn_l)}{(\omega^2 + c^2q^2 + r)^2} \\
        &= \left(\delta_{ij}\delta_{kl} - \frac{\delta_{ij}}{d}\delta_{kl} - \delta_{ij}\frac{\delta_{kl}}{d}
            + \frac{\delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}}{d(d+2)}\right) I_2
\end{aligned}
$$
and the others analogously, resulting in the overall vertex correction
$$
\begin{aligned}
    \Gamma^{(2)}_{ijkl} = \frac12 \left(\frac{u}{4!}\right)^2
        \Bigg(&2^3 (d-1) \delta_{ij}\delta_{kl} + 2^5 \left(1 - \frac1d\right) \delta_{ij}\delta_{kl} \\
            &+ 2^5 \left(\delta_{ij}\delta_{kl} \left(1 - \frac2d + \frac{1}{d(d+2)}\right)
                + \frac{\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}}{d(d+2)}\right)
        \Bigg) I_2 \\
\end{aligned}
$$
Except for the combinatorial factors the RG equations are unchanged
$$
\begin{aligned}
    \frac{dr}{dl} &= 2 r - \left(d + 1 - \frac{2}{d}\right) r \tilde{u} \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u} - \left(d + 7 - \frac{12}{d} + \frac{12}{d(d+2)}\right) \tilde{u}^2
\end{aligned}
$$
where again $\tilde{u} = \frac{K_4}{6c^3} u$.
The logarithmic corrections at the upper critical dimension has the same form as in the previous section
$$
    r \propto b^{-2} (-\log b)^{-\zeta}
$$
but now with the exponent
$$
    \zeta = \frac{d + 1 - \frac{2}{d}}{d + 7 - \frac{12}{d} + \frac{12}{d(d+2)}}
        = \frac{(2+d)^2}{12 + 10d + d^2}
$$
For $d=3$ we get the same result as Khmelnitskii and Shneerson
$$
    r \propto b^{-2} (-\log b)^{-\frac{25}{51}}
$$

## $\phi^4$-theory with cubic anisotropy
We now extend the model by including a cubic anisotropy term as is appears for ferroelectrics
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \phi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\phi + u (\phi\cdot\phi)^2 + v \sum_i \phi_i^4\right)
$$
At first we will consider this theory without the effect of dipolar interaction
$$
   G_{ij}(q, \omega) = \frac{\delta_{ij}}{\omega^2 + c^2q^2 + r}
$$
The two interactions can be written as a single vertex
$$
    V_{ijkl} = u \delta_{ij}\delta_{kl} + v g_{ijkl}
$$
where $g_{ijlk}$ is $1$ for $i=j=k=l$ and zero otherwise.
We then have to generalize the definition of the self energy and vertex correction to this tensor notation
$$
    \frac{1}{n!}\left\langle \left(V_{ijkl}\phi_i\phi_j\phi_k\phi_l\right)^n \right\rangle
        = \frac12 \Sigma^{(n)}_{ij} \langle \phi_i \phi_j \rangle
        = \Gamma^{(n)}_{ijkl} \langle \phi_i\phi_j\phi_k\phi_l \rangle
$$
so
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
        %&= \frac12 \left[2^3 V_{iji'k'} V_{j'l'kl} \delta_{i'j'}\delta_{k'l'} + 2^5 V_{iji'k'}V_{j'kl'l} \delta_{i'j'}\delta_{k'l'} + 2^5 V_{ii'jk'}V_{j'kl'l} \delta_{i'j'}\delta_{k'l'}\right] I_2 \\
        &= \frac12 \big[2^3 (u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'l'}\delta_{kl} + vg_{j'l'kl}) \delta_{i'j'}\delta_{k'l'} \\
            &\qquad+ 2^5 (u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'k}\delta_{l'l} + vg_{j'kl'l}) \delta_{i'j'}\delta_{k'l'} \\
            &\qquad+ 2^5 (u\delta_{ii'}\delta_{jk'} + vg_{ii'jk'})(u\delta_{j'k}\delta_{l'l} + vg_{j'kl'l}) \delta_{i'j'}\delta_{k'l'}\big] I_2 \\
        %&= \frac12 \big[2^3 (u^2\delta_{ij}\delta_{i'k'}\delta_{j'l'}\delta_{kl} \delta_{i'j'}\delta_{k'l'} + uvg_{iji'k'}\delta_{j'l'}\delta_{kl}\delta_{i'j'}\delta_{k'l'} \\
        %        &\qquad\qquad+ uv\delta_{ij}\delta_{i'k'}g_{j'l'kl}\delta_{i'j'}\delta_{k'l'} + v^2g_{iji'k'}g_{j'l'kl} \delta_{i'j'}\delta_{k'l'}) \\
        %    &\qquad+ 2^5 (u^2\delta_{ij}\delta_{i'k'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} + uvg_{iji'k'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} \\
        %        &\qquad\qquad+ uv\delta_{ij}\delta_{i'k'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'} + v^2g_{iji'k'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'}) \\
        %    &\qquad+ 2^5 (u^2\delta_{ii'}\delta_{jk'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} + uvg_{ii'jk'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} \\
        %        &\qquad\qquad+ uv\delta_{ii'}\delta_{jk'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'} + v^2g_{ii'jk'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'})\big] I_2 \\
        &= \frac12 \big[2^3 (Nu^2\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ij}\delta_{kl} + uvg_{ijkl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ik}\delta_{jl} + uvg_{ikjl} + uvg_{ikjl} + v^2g_{ikjl})\big] I_2 \\
        %&= 4\big[ (Nu^2 + 2uv)\delta_{ij}\delta_{kl} + (v^2)g_{ijkl} \\
        %    &\qquad+ 4 (u^2 + uv)\delta_{ij}\delta_{kl} + 4(uv + v^2)g_{ijkl} \\
        %    &\qquad+ 4 (u^2)\delta_{ik}\delta_{jl} + 4(uv + uv + v^2)g_{ijkl})\big] I_2 \\
        &= 4\big[((N+8)u^2 + 6uv)\delta_{ij}\delta_{kl} + (12uv + 9v^2)g_{ijkl}\big] I_2 \\
\end{aligned}
$$
Again, we end up with the RG equations
for $(\tilde{u}, \tilde{v}) = (\frac{4K_4}{c^3} u, \frac{4K_4}{c^3} v)$
$$
\begin{aligned}
    \frac{dr}{dl} &= 2 r - (N + 2)\tilde{u}r - 3 \tilde{v}r \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u} - (N+8)\tilde{u}^2 - 6\tilde{u}\tilde{v} \\
    \frac{d\tilde{v}}{dl} &= \epsilon \tilde{v} - 12\tilde{u}\tilde{v} - 9\tilde{v}^2
\end{aligned}
$$
in agreement with the literature.

## $\phi^4$-theory with cubic anisotropy for only transversal modes
If we want to include dipolar interaction we again set
$$
    G_{ij}(q, \omega) = \frac{\delta_{ij} - n_i n_j}{\omega^2 + c_t^2q^2 + r}
$$
so
$$
\begin{aligned}
    \Sigma^{(1)}_{ij} &= 2 (2V_{ijkl} + 4V_{iklj})\int_q G_{kl} \\
        &= 4\int_{\hat{q}}\big[(u\delta_{ij}\delta_{kl} + vg_{ijkl})(\delta_{kl} - n_kn_l) + 2(u\delta_{ik}\delta_{jl} + vg_{iklj})(\delta_{kl} - n_kn_l) \big] I_1 \\
        %&= 4\int_{\hat{q}}\big[(u\delta_{ij}(d-1) + v\delta_{ij} - vg_{ijkl}n_kn_l) + 2(u\delta_{ij} + v\delta_{ij} - un_in_j - vg_{iklj}n_kn_l)\big] I_1 \\
        &= 4\big[(u\delta_{ij}(d-1) + v\delta_{ij} - \frac1d vg_{ijkl}\delta_{kl}) + 2(u\delta_{ij} + v\delta_{ij} - \frac1d u\delta_{ij} - \frac1d vg_{iklj}\delta_{kl})\big] I_1 \\
        &= 4\left[\left(d+1-\frac2d\right)u + \left(3 - \frac3d\right)v\right] \delta_{ij} I_1 \\
\end{aligned}
$$
The vertex function is again
$$
    \Gamma^{(2)}_{ijkl} = \frac12 \left[2^3 V_{iji'k'} V_{j'l'kl} + 2^5 V_{iji'k'}V_{j'kl'l} + 2^5 V_{ii'jk'}V_{j'kl'l}\right]\int_q G_{i'j'}G_{k'l'}
$$
for example
$$
\begin{aligned}
&\qquad\diagramVCorrectionVVLoop{i}{j}{k}{l}{i'}{j'}{k'}{l'}
    = 4 V_{iji'k'} V_{j'l'kl} \int_q G_{i'j'}G_{k'l'} \\
    %&= 4\int_q \frac{(u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'l'}\delta_{kl} + vg_{j'l'kl}) (\delta_{i'j'} - n_{i'}n_{j'}) (\delta_{k'l'} - n_{k'}n_{l'})}{(\omega^2 + c^2q^2 + r)^2} \\
    &= \frac{4I_2}{S_3} \int_{\hat{q}} (u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'l'}\delta_{kl} + vg_{j'l'kl}) (\delta_{i'j'} - n_{i'}n_{j'}) (\delta_{k'l'} - n_{k'}n_{l'}) \\
    &= \dots % TODO
\end{aligned}
$$
Result (see notebook):
$$
\begin{aligned}
    %\Gamma^{(2)}_{ijkl} &= 4\left(\left(d + 3 - \frac{4}{d} + \frac{4}{d^{2}}\right) u^2
    %        + 6\left(1 - \frac1d + \frac{2}{d^2}\right) u v + \frac{9}{d^2} v^2\right) \delta_{ij}\delta_{kl} \\
    %    &\qquad+ 16\left(1 -\frac{2}{d}\right) u^2 \delta_{ik}\delta_{jl} + 12\left(1 -\frac{2}{d}\right)(3v^2 + 4uv) g_{ijkl}
    \Gamma^{(2)}_{ijkl} &= 4\Bigg[\left(d + 2 - \frac8d + \frac{12}{d(d+2)} + \frac{d}{d+2} + \frac{6}{d+2}\right) u^2 \\
            &\qquad+ 6\left(1 - \frac2d + \frac{1}{d+2} + \frac{4}{d(d+2)}\right) u v + \frac{9}{d(d+2)} v^2\Bigg] \delta_{ij}\delta_{kl} \\
            &\qquad+ 16\left(1 - \frac2d + \frac{1}{d(d+2)}\right) u^2 \delta_{ik}\delta_{jl} \\
            &\qquad+ \frac{16}{d(d+2)} u^2 \delta_{il}\delta_{jk} \\
        &\qquad+ \Bigg[36\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) v^2 + 48\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) uv\Bigg] g_{ijkl}
\end{aligned}
$$
RG equations for $(\tilde{u}, \tilde{v}) = (\frac{4K_4}{c^3} u, \frac{4K_4}{c^3} v)$
$$
\begin{aligned}
    \frac{dr}{dl} &= 2 r
        - \left(d + 1 - \frac{2}{d}\right) \tilde{u}r - 3\left(1 - \frac1d\right) \tilde{v}r \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u}
        - \frac{d^3 + 9 d^2 + 2 d - 12}{d \left(d + 2\right)}\, \tilde{u}^2
        - 6 \,\frac{d+1}{d+2}\, \tilde{u}\tilde{v}
        - \frac{9}{d(d+2)} \tilde{v}^2 \\
    \frac{d\tilde{v}}{dl} &= \epsilon \tilde{v}
        - 9\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) \tilde{v}^{2} - 12\left(1 - \frac2d + \frac{2}{d(d+2)}\right) \tilde{u}\tilde{v}
\end{aligned}
$$
