# Quantum criticality on a compressible lattice

* next logical step after discussing the classical problem
* choice of $z=1$
* coupling to a medium breaks lorentz invariance, change in symmetry may lead to change in universality class
* relevant for antiferromagnetic quantum phase transition in pressure tuned TlCuCl3 [@Ruegg_2008]
* may also be extended to other quantum phase transitions like the ferroelectric transition

* motivate approach from classical criticality
    * Bergman-Halperin approach is most transparent and most general (no need to chose boundary conditions)
* TODO: where is the correct place to discuss other approaches? (Samanta et al. 2022)
* discuss quantum anealed criticality?
* quantum alpha, modified larkin pikin critireon

* RG procedure
* diagramatics with two fields
* RG equations and simplified RG equations (dimensionless variables)
* Fixed points in $\theta$ equations (only $0$)
* Fixed points in $u$-$\lambda^2$-plane

* Critical behaviour
* microscopic and macroscopic instability
* prediction of a first order transition

## Breakdown of the Larkin-Pikin procedure at quantum criticality {#sec:larkin-pikin-quantum-breakdown}
* talk about motivation, mabybe also quantum anealed criticality, quantum $\alpha$
* show exactly which assumption of Fisher is broken: $\mathcal{F}$ is not connected to $\mathcal{F}_0$ with analytic functions

$$
\begin{aligned}
    S = \int d&\tau d^dx \bigg(\frac12 \phi^T \left(r - c^2\partial_x^2 - \partial_\tau^2\right) \phi
        + \frac{u}{4!} (\phi^2)^2
        + \lambda \phi^2 (\nabla \cdot u) \\
        &+ \frac12 \left(
			\rho(\partial_\tau\u)^2
			- \left(K-\frac2d\right) \u^T \nabla^2 \u
			+ \left(K + \left(2 - \frac2d\right)\mu\right) (\nabla\cdot\u)^2
		\right) \bigg)
\end{aligned}
$$
<!--
   -$$
   -\begin{aligned}
   -    S = \int_{q,\omega} \bigg(\frac12 \left(r + c^2q^2 + \omega^2\right) \phi^2
   -        + \int_{q,\omega} \int_{q,\omega} \frac{u}{4!} (\phi^2)^2
   -        + \lambda \phi^2 (\nabla \cdot u) \\
   -        &+ \frac12 \left(
   -            \rho(\partial_\tau\u)^2
   -            - \left(K-\frac2d\right) \u^T \nabla^2 \u
   -            + \left(K + \left(2 - \frac2d\right)\mu\right) (\nabla\cdot\u)^2
   -        \right) \bigg)
   -\end{aligned}
   -$$
   -->
After integrating out phonons
$$
\begin{aligned}
    S = \int d\tau &d^dx \bigg(\frac12 \phi^T \left(r - c^2\partial_x^2 - \partial_\tau^2\right) \phi\bigg)
	+ v V^{-1} \left(\int d\tau d^dx \phi^2\right)^2 \\
        &+ \int d\tau d^dx \int d\tau' d^dx' \phi(x,\tau)^2 \Gamma(x-x') \phi(x',\tau')^2 \\
\end{aligned}
$$
$$
	\Gamma(q,\omega) = \frac{u}{4!} + \frac{\lambda^2}{\rho} \frac{q^2}{\omega^2 + c_l^2q^2}
$$
non-analytic function of $\omega$ and $q$

* the non-analytic form of $\Gamma$ breaks the assumption of Fisher renormalization that $\tilde{r}$ is an analytic function (TODO: check)

## RG analysis of a quantum phase transition in and isotropic elastic medium
$$
\begin{aligned}
    S = \int d\tau d^d&x \Big(\frac12 \phi^T (r - c^2\partial_x^2 - \partial_\tau^2) \phi
        + \frac{u}{4!} (\phi^2)^2 \\
        &+ \frac12 u_i (- \rho\partial_\tau^2 \delta_{il} - C_{ijkl} \partial_j \partial_k) u_l
        + \lambda (\phi \cdot \phi) (\nabla \cdot u) \Big)
\end{aligned}
$$
$\lambda$ term is marginal in $3+1$ dimensions

TODO: calculation of diagrams

Next we scale $k \to bk$ ($\omega \to b^z\omega$),
so that $\phi'_k = b^{a_\phi} \sqrt{Z} \phi_{bk}$ and $u'_k = b^{a_u} u_{bk}$
We choose to keep both $\omega^2$ terms invariant using
$$
    2a_\phi = d + 3z %+ \O(\epsilon^2) ?
        = 2a_u
$$
$$
\begin{aligned}
    r'&= \frac{b^{-2z}}{Z} r  &\qquad
        u' &= \frac{b^{d-3z}}{Z^2} u \\
    {c'}^2 &= \frac{b^{2-2z}}{Z} c^2 &\qquad
        \lambda' &= \frac{b^{1 + \frac{d}{2} - \frac52 z}}{Z} \lambda \\
    {c'}_s^2 &= b^{2-2z}c_l^2
\end{aligned}
$$
For the renormalization group equations we once again have to remember that we actually integrated over a momentum shell from $b\Lambda$ to $\Lambda$.
Therefore we replace $\log\Lambda$ with $-\log b$ in self energy and vertex correction equations,
then we define $l = -\log b$ and focus on the case of infinitesimal $l$ for the flow,
which allows us to use
$$
    Z^{-1} = \frac{1}{1 - \alpha \log b} = \frac{1}{1 + \alpha l} = 1 - \alpha l + \O(l^2)
$$
Further taking only fist order in $l$ into account gives the RG flow equations
$$
\begin{aligned}
    \frac{dc^2}{dl} &= \left(2z - 2 - \frac{4}{3\pi^2\rho} \frac{\lambda^2}{cc_l(c+c_l)^3} \right) c^2 \\
    \frac{dc_l^2}{dl} &= (2z - 2)c_l^2 - \frac{N}{4\pi^2\rho} \frac{\lambda^2}{c^3} \\
    \frac{dr}{dl} &= \bigg(2z - \frac{1}{\pi^2\rho} \frac{\lambda^2}{cc_l(c+c_l)^3}
        %+ \frac{N}{4\pi^2} X \frac{\lambda^2}{c^3} \\
        + \frac{1}{2\pi^2\rho} \frac{2c + c_l}{c_l(c+c_l)^2} \frac{\lambda^2}{c^3}
        - \frac{N+2}{48\pi^2} \frac{u}{c^3}\bigg) r  \\
    \frac{du}{dl} &= (3z - d)u
        - \frac{2}{\pi^2\rho} \frac{\lambda^2 u}{cc_l(c+c_l)^3}
        + \frac{3}{\pi^2\rho} \frac{2c + c_l}{c^3c_l(c+c_l)^2} u \lambda^2 \\
        &\qquad - \frac{(N+8)}{48\pi^2} \frac{u^2}{c^3}
        - \frac{1}{2\pi^2\rho^2} \frac{c^2 + 3cc_l + c_l^2}{c^3c_l^3(c+c_l)^3} \lambda^4 \\
    \frac{d\lambda}{dl} &= \left(\frac{5z - d - 2}{2}
        - \frac{1}{\pi^2\rho} \frac{\lambda^2}{cc_l(c+c_l)^3}
        + \frac{1}{2\pi^2\rho} \frac{2c + c_l}{c^3c_l(c+c_l)^2} \lambda^2
        - \frac{N+2}{48\pi^2} \frac{u}{c^3} \right) \lambda
\end{aligned}
$$
TODO: combine terms like in paper

One thing that might catch our attention is that the flow in $c$ and $c_l$ is proporial to $\lambda^2$ but does not depend on $u$.
Using $dc^2/dl = 2c\,dc/dl$ and similar for $c_l$ we can construct an equation for $c_l(c)$ by deviding the two equations.
$$
    \frac{dc_l}{dc} = \frac{dc_l}{dl}\Big/\frac{dc}{dl} = \frac{3N}{16} \left(1 + \frac{c_l}{c}\right)^3
$$
Alternatively with $\eta = c_l/c$
$$
     c\frac{d\eta}{dc} = \left(\frac{3N}{16} (1+\eta)^3 - \eta\right)
$$
Separation of variables
$$
     \int\frac{dc}{c} = \int\frac{d\eta}{a (1+\eta)^3 - \eta}
$$
with $a = 3N/16$.
This shows that $c$ and $c_l$ are not truly indepentent variables.
If we know one of them we know the other.

TODO: maybe get rid of this section

<!--
   -Flowing dynamical exponent
   -A different way of looking at this is to modify the dynamical exponent $z$.
   -The flow of $c$ can be made to vanish by choosing
   -$$
   -    z = 1 + \frac{2}{3\pi^2\rho} \frac{\lambda^2}{cc_l(c+c_l)^3}
   -$$
   -->

\def\tg{\tilde{u}}
One of the equations can be eliminated using the new variables
$$
\begin{aligned}
    \eta &= \frac{c_l}{c} \\
    \tg &= \frac{u}{c^3} \\
    \tilde{\lambda}^2 &= \frac{\lambda^2}{C_{11}c^3} = \frac{\lambda^2}{\rho c_l^2 c^3}
\end{aligned}
$$
(TODO: absorb $K_4 = (8\pi)^2$ and $4!$ into $u$ and $\lambda^2$ to stay consitent with prev. chapters)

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

Critical exponents are the same as for wilson fisher

## Microscopic and macroscopic instabilities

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
