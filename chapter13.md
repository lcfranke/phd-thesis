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
