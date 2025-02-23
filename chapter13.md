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
* talk about motivation, maybe also quantum annealed criticality, quantum $\alpha$
* show exactly which assumption of Fisher is broken: $\mathcal{F}$ is not connected to $\mathcal{F}_0$ with analytic functions

In analogy to the Larkin-Pikin-action, just adding the imaginary time derivatives
$$\begin{aligned}
    \mathcal{S} = \int d&\tau d^dx \Bigg(\frac12 \phi^T \left(- \partial_\tau^2 - c^2\nabla^2 + r\right) \phi
        + \frac{u}{4!} (\phi^2)^2 + \lambda \phi^2 (\nabla \cdot u) \\
        & + \frac{K}{2} \tr\{E\}^2 + \frac\rho2 \left[
			(\partial_\tau\u)^2
			+ c_l^2 (\nabla\cdot\u)^2
			+ 2c_t^2 \tr\{\tilde\strain^2\}
		\right]\Bigg)
\end{aligned}$$

* Note that there is no $\partial_\tau E$ term
	- $E$ is not a dynamic mode, global dynamics are neglected
	- corresponds to a system without boundary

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
After integrating out phonons with the same procedure as in [@sec:larkin-pikin-procedure] we obtain
$$\begin{aligned}
    \mathcal{S} = \int d\tau &d^dx \frac12 \phi^T \left(- \partial_\tau^2 - c^2\nabla^2 + r\right) \phi
	+ v V^{-1} \left(\int d\tau d^dx \phi^2\right)^2 \\
        &+ \int d\tau d^dx \int d\tau' d^dx' \phi(x,\tau)^2 \Gamma(x-x',\tau-\tau') \phi(x',\tau')^2 \\
\end{aligned}$$
where $v$ is the same as in [@eq:non-local-interaction-constant] and there is another non-local interaction with the vertex function
$$
	\Gamma(q,\omega) = \frac{u}{4!} + \frac{\lambda^2}{\rho} \frac{q^2}{\omega^2 + c_l^2q^2} \;.
$$
Note that $\Gamma$ is non-analytic around $(q, \omega) = (0, 0)$.
This can be most easily seen by taking the non-commuting limits $\lim_{q\to 0} \Gamma = u/4!$ and $\lim_{\omega\to 0} \Gamma = u/4! + \lambda^2/\rho c_l^2$.

* the non-analytic form of $\Gamma$ breaks the assumption of Fisher renormalization that $\tilde{r}$ is an analytic function (TODO: check)

## RG analysis of a quantum phase transition in an isotropic elastic medium
From the argument in the previous section, we can already see that the quantum phase transition
responds very differently to lattice coupling than the classical transition.
This section closely follows the contents of [@Sarkar2023].

We take the model already introduced in the previous section for an $O(N)$ quantum phase transition,
coupled to an isotropic elastic medium.
The only difference is that, since we do not integrate out strain,
we can ignore the $q = 0$ strain components,
i.e. we drop all terms depending on $E$ and write
$$\begin{aligned}
    \mathcal{S} = \int d\tau d^dx \Bigg(\frac12 &\phi^T \left(- \partial_\tau^2 - c^2\nabla^2 + r\right) \phi
        + \frac{u}{4!} (\phi^2)^2 + \lambda \phi^2 (\nabla \cdot u) \\
        &+ \frac\rho2 \left[
			(\partial_\tau\u)^2
			+ c_l^2 (\nabla\cdot\u)^2
			+ 2c_t^2 \tr\{\tilde\strain^2\}
		\right]\Bigg) \;.
\end{aligned}$$
In $3+1$ dimensions both the $u$ and the $\lambda$ coupling terms are marginal.
Following the same procedure that was applied in [@BergmanHalperin1976] and outlined in [@sec:rg-anisotropic],
we perform a Wilsonian RG by calculating the self-energy and vertex corrections to one-loop,
followed a rescaling of coordinates to derive RG flow around the Gaussian fixed point.

The fluctuations of the order parameter field $0$th order are characterized by the diagonal Green function
$$
	G^{(0)}_{\alpha \beta}(\q, \omega) = \frac{\delta_{\alpha \beta}}{\omega^2 + c^2 q^2 + r}\;.
$$
The fluctuations of the displacement field with $\q \neq 0$ on the other hand are split into a longitudinal and a transversal contribution
$$
	F^{(0)}_{ij}(\q, \omega) = ((\rho \omega^2 + D(\q))^{-1})_{ij} %\\
		= \frac{1}{\rho} \Big[\frac{\hat q_i \hat q_j}{\omega^2 + c_l^2 q^2} + \frac{\delta_{ij} - \hat q_i \hat q_j}{\omega^2 + c_t^2 q^2} \Big] \;.
$$
As the strain enters the elastic coupling only via its trace,
analogous to [@sec:rg-anisotropic] this will project on the longitudinal modes.
The bare and dressed Greens functions are connected by
$$\begin{aligned}
	G^{-1}(\q,\omega) &= {G^{(0)}}^{-1}(\q,\omega) - \Sigma(\q,\omega) \;, \\
	F^{-1}(\q,\omega) &= {F^{(0)}}^{-1}(\q,\omega) - \Pi(\q,\omega) \;.
\end{aligned}$$
For notational convenience we define the integrals
$$\begin{aligned}
	I_{mn}(\q,\omega) &= \int_{q',\omega'} (G^{(0)}(\q - \q',\omega - \omega'))^m
			(\q'^TF^{(0)}(\q',\omega')\q')^n \\
		&= \int_{q',\omega} \left(\frac{1}{(\omega-\omega')^2 + c^2(\q-\q')^2 + r}\right)^m
			\left(\frac1\rho \frac{q'^2}{\omega'^2 + c_l^2q'^2}\right)^n
\end{aligned}$$
such that the integrals from [@sec:] are $I_1 = I_{10}$ and $I_2 = I_{20}$.
These turn out to be independent of external momentum, as can be seen by a simple shift of $\q'$.
However, $I_{11}$ for example does depends on external momentum.

We obtain to one-loop order the self-energy corrections
$$\begin{aligned}
	% TODO: self energy diagram
	\diagramPhiDressed \quad&=\quad
		\diagramPhiSelfEnergyV \quad+\quad \diagramPhiSelfEnergyLL \\
	\Sigma(\q, \omega) &= - 2 (2N + 4) \frac{u}{4!} I_{10} + 4 \lambda^2 I_{11}(\q, \omega),\\
    \diagramUDressed \quad&=\quad \diagramUSelfEnergyLL \\
	\Pi_{ij}(\q,\omega) &= 2N \lambda^2 I_{20} q_i q_j ,
\end{aligned}$$
and the vertex corrections
$$\begin{aligned}
	\frac{u}{4!} &= \frac{u_0}{4!} - (4N + 32) \left(\frac{u_0}{4!}\right)^2 I_{20} + 24\lambda_0^2 \frac{u_0}{4!} I_{21} - 4 \lambda_0^{4} I_{22},\\
	\lambda &= \lambda_0 - (4N + 8) \frac{u \lambda}{4!} I_{20} + 4\lambda^3 I_{21} \;.
\end{aligned}$$
The next step is to calculate the loop integrals.
Two of the integrals ($I_{10}$ and $I_{20}$) are already known from [@sec:example-phi4].
Similar to the realization that $I_{20}$ can be written as an $r$-derivative of $I_{20}$,
we can make our lives easier by writing $I_{21}$ as an $r$-derivative of $I_{11}$
and $I_{22}$ as an $c_l$-derivative of $I_{21}$.
In fact we only need to calculate one additional integral, which is
$$\begin{aligned}
    I_{11}(\q, \omega) &= \frac{1}{\rho} \int \frac{d^3q'd\omega'}{(2\pi)^4} \;
            \frac{1}{(\omega - \omega')^2 + c^2(q - q')^2 + r}
            \frac{q'^2}{\omega^2 + c_l^2 q^2} \;.
\end{aligned}$$
We may solve this integral introducing a Feynman parameter, using
$$
	\frac{1}{AB} = \int_0^1 dx \frac{1}{xA + (1-x) B} \;.
$$
The $\omega'$ integral may be simplified by completing the square in the denominator
and shifting $\omega' \to \omega' + (1-x)\omega$
$$\begin{aligned}
    \int_{-\infty}^\infty &d\omega' \; \frac{1}{(\omega - \omega')^2 + c^2(\q - \q')^2 + r} \; \frac{1}{\omega'^2 + c_l^2 q'^2} \\
        &= \int_{-\infty}^\infty d\omega' \int_0^1 dx \; \frac{1}{(x[\omega'^2 + c_l^2 q'^2] + (1-x)[(\omega - \omega')^2 + c^2(\q - \q')^2 + r])^2} \\
        &= \int_{-\infty}^\infty d\omega' \int_0^1 dx \; \frac{1}{(\omega'^2 + \Delta)^2} \;, \\
\end{aligned}$$
where we have defined
$$
    \Delta = x(1-x)\omega^2 + x c_l^2 q'^2 + (1-x)[c^2(q-q')^2 + r]
$$
which is of course independent of $\omega'$.
Now we can use
$$
    \int_{-\infty}^\infty d\omega' \; \frac{1}{(\omega'^2 + \Delta)^2} = \frac\pi2 \frac{1}{\Delta^\frac32} \;.
$$
For the $q'$ integral, we first substitute $q' = k/\alpha(x)$,
where $\alpha(x) = \sqrt{x c_l^2 + (1-x)c^2}$,
and obtain
$$\begin{aligned}
    I_{11} = \frac{\pi}{2\rho} \int_0^1 dx \frac{1}{\alpha(x)^{d+2}}
		\int d^dk \; \frac{k^2}{[k^2 - 2\beta(x)\k\cdot\q + (1-x)(x\omega^2 + c^2q^2+r)]^\frac32} \\
\end{aligned}$$
with $\beta(x) = (1-x) c^2/\alpha(x)$.
Now we can again complete the square in the denominator
and shift $\k \to \k + \beta\q$. 
This creates a $\k\cdot\q$ term in the enumerator which is an odd function in $\k$,
thus giving no contribution to the integral
$$\begin{aligned}
	\int d^dk \; \frac{k^2}{[(k-\beta(x)q)^2 + \Theta]^\frac32}
        &\overset{k\to k + \beta q}{=} \int d^dk \; \frac{(k+\beta(x)q)^2}{[k^2 + \Theta]^\frac32} \\
        &\quad=\quad \int d^dk \; \frac{k^2 + \beta(x)^2q^2}{[k^2 + \Theta]^\frac32} \;,
\end{aligned}$$
where we defined
$$
    \Theta = - \beta(x)^2 q^2 + (1-x)(x\Omega^2 + c^2q^2+r) \;.
$$
We now have two integrals with trivial angle dependence.
Since we work in $d = 3$ spatial dimensions the angular integral thus resolves to $S_3 = 4\pi$
and the radial integrals have the cutoff dependence
$$\begin{aligned}
    \int_0^{\alpha\Lambda} dk \; \frac{k^2}{(k^2 + \Theta)^\frac32}
        &= \asinh\left(\frac{\alpha\Lambda}{\sqrt{\Theta}}\right)
			- \frac{\alpha\Lambda}{\sqrt{\Theta + \alpha^2\Lambda^2}}
        \approx \log\left(\frac{2\alpha\Lambda}{\sqrt{\Theta}}\right) - 1
\end{aligned}$$
and
$$\begin{aligned}
    \int_0^{\alpha\Lambda} dk \; \frac{k^4}{(k^2 + \Theta)^\frac32}
        &= \frac32 \left(\alpha\Lambda \sqrt{\Theta + \alpha^2\Lambda^2} - \Theta \asinh\left(\frac{\alpha\Lambda}{\sqrt{\Theta}}\right)\right) \\
        &\approx \frac32 \left(\alpha\Lambda^2 - \Theta \log\left(\frac{2\alpha\Lambda}{\sqrt{\Theta}}\right)\right)
\end{aligned}$$
So we end up with a rather complicated $x$-integral:
$$
    I_{11} \sim \frac{K_d}{4\rho} \int_0^1 dx \; \frac{1}{\alpha^{5}}
        \left[\left( \beta^2 q^2 - \frac{3\Theta}{2}\right) \log\left(\frac{2\alpha\Lambda}{\sqrt\Theta}\right)
        + \frac32 \alpha^2 \Lambda^2\right]
$$
We use the following integrals
$$
    \int_0^1 dx \; \frac{1}{\alpha^3} = \frac{2}{cc_l(c+c_l)}
$$
$$
    \int_0^1 dx \; \frac{5 \beta - 3(1-x)c^2}{2\alpha^5} = \frac{2c}{3c_l(c+c_l)^3}
$$
$$
    \int_0^1 dx \; \frac{(1-x)}{\alpha^5} = -\frac{2c + c_l}{c^3c_l(c+c_l)^3}
$$
$$
    \int_0^1 dx \; \frac{(1-x)x}{\alpha^5} = -\frac{2c}{c_l(c+c_l)^3}
$$
and finally arrive at
$$\begin{aligned}
    I_{11} \sim \frac{K_d}{4\rho} \bigg[& \frac{3}{cc_l(c+c_l)} \Lambda^2 \\
        &- \left(\frac{2}{cc_l(c+c_l)^3}\Omega^2 - \frac{2}{3 c c_l (c+c_l)^3} c^2q^2 + \frac{2 c + c_l}{c^3 c_l (c+c_l)^2} r\right)\log(\Lambda)\bigg]
\end{aligned}$$
As discussed before we can extract the cutoff dependence of the remaining integrals by derivative of $I_{11}$
$$\begin{aligned}
	I_{10} &\simeq \frac{1}{8\pi^2 c^3} \left[c^2 \Lambda^2 - r \log\Lambda \right], \\
	I_{20} &= -\frac{\partial I_{10}}{\partial r} \simeq \frac{1}{8\pi^2 c^3} \log\Lambda, \\
	I_{11} &\simeq \frac{1}{8\pi^2\rho} \frac{1}{c^3 c_l (c + c_l)}
		\left[c^2 \Lambda^2 - \frac{2c + c_l}{c + c_l} r \log\Lambda \right] \nonumber \\
			&\qquad- \frac{1}{4 \pi^2 \rho} \frac{1}{c c_l(c+ c_l)^3} \left( \omega^2 - \frac{1}{3} c^2 q^2 \right)  \log\Lambda \\
	I_{21} &= - \frac{\partial I_{11}}{\partial r} \simeq \frac{1}{8\pi^2\rho} \frac{2c + c_l}{c^3 c_l (c + c_l)^2} \log\Lambda, \\
	I_{22} &= - \frac{1}{\rho} \frac{\partial I_{21}}{\partial c_l^2} \simeq \frac{1}{8\pi^2\rho^2} \frac{c^2 + 3 c c_l + c_l}{c^3 c_l^3 (c + c_l)^2} \log\Lambda \;.
\end{aligned}$$
These results can be used to integrate out a momentum shell $q \in [\Lambda/b,\Lambda]$
with $b > 1$ and $\ell = \log b \ll 1$.
We then rescale wavevectors and frequencies according to
$$
	\q = \q'/b, \quad \omega = \omega'/ b^z\;.
$$
For now we leave dynamical exponent $z$ arbitrary,
keeping in the back of our heads that physically it will have the value $z = 1$.
The fields scale like
$$\begin{aligned}
	\phi(\q,\omega) &= \sqrt{Z_\phi} b^{\frac{d + 3 z}{2}} \phi'(\q',\omega'),\\
	\u(\q,\omega) &= \sqrt{Z_u} b^{\frac{d + 3 z}{2}} \u'(\q',\omega'),
\end{aligned}$$
where we introduced two wavefunction renormalizations, $Z_\phi$ and $Z_u$.
Finally, the parameters of the action are rescaled according to
$$\begin{aligned}
	c^2 & = c'^2/(Z_\phi b^{(2 z -2)}),\quad
	c_l^2 = c'^2_l/(Z_u b^{(2 z -2)}),\nonumber\\
	u &= u'/(Z_\phi^2 b^{(3 z-d)}),\quad
	\lambda = \lambda'/(Z_\phi \sqrt{Z_u} b^{(5 z-d-2)/2}),\nonumber \\
	r&= r'/(Z_\phi b^{2 z}).
\end{aligned}$$
Imposing the RG conditions
$$\begin{aligned}
	G^{-1}(0,\omega)|_{r = 0} = \omega^2, \quad
	D^{-1}(\q,\omega)|_{r = 0} \overset{\q \to 0}{\to} \rho \omega^2,
\end{aligned}$$
we obtain the following set of differential RG equations
up to one-loop order
$$\begin{aligned}
	\frac{d \log Z_\phi}{d \ell}
		&=- \frac{1}{\pi^2 \rho} \frac{\lambda^2}{c c_l (c + c_l)^3}, \\
    \frac{d r}{d\ell}
        &= \bigg(2z
        + \frac{1}{2\pi^2\rho} \frac{3c + c_l}{c^3(c+c_l)^3} \lambda^2
        - \frac{N+2}{48\pi^2} \frac{u}{c^3}\bigg) r  ,\\
    \frac{d c^2}{d \ell} 
        &= \left(2z - 2 - \frac{4}{3\pi^2\rho} \frac{\lambda^2}{cc_l(c+c_l)^3} \right) c^2 ,\\
    \frac{d c_l^2}{d \ell}
        &= \left(2z - 2 - \frac{N}{4\pi^2\rho} \frac{\lambda^2}{c_l^2c^3}\right)c_l^2 ,\\
    \frac{d u}{d \ell}
        &= (3z - d)u
        - \frac{(N+8)}{48\pi^2} \frac{u^2}{c^3} \\
        &\qquad\qquad+ \frac{1}{\pi^2\rho} \frac{4 c^2 + 9 c c_l + 3 c_l^2}{c^3 c_l(c+c_l)^3} u \lambda^2
        - \frac{12}{\pi^2\rho^2} \frac{c^2 + 3cc_l + c_l^2}{c^3c_l^3(c+c_l)^3} \lambda^4 ,\\
    \frac{d\lambda}{d\ell}
        &= \left(\frac{5z - d - 2}{2}
        + \frac{1}{2\pi^2\rho} \frac{3 c + c_l}{c^3 (c+c_l)^3} \lambda^2
        - \frac{N+2}{48\pi^2} \frac{u}{c^3} \right) \lambda ,
\end{aligned}$$
In addition, we find $d \log Z_u/d \ell = 0$ at this order.
The first equation generates an anomalous dimension for the order parameter field $\phi$.

The elastic coupling $\lambda$ explicitly breaks Lorentz invariance causing the flow of $c$.
Note that this can be also
interpreted as a correction to the dynamical exponent $z \neq 1$ by
demanding the vanishing of one of the corresponding $\beta$ functions.
Choosing however $z=1$, both velocities will decrease under RG
transformation.

It turns out that the flow can be simplified
and the four coupled equations can be reduced to only three
by introducing the dimensionless parameters
$$\begin{aligned}
    \vr &= \frac{c_l}{c},\qquad 
    \tilde{u} = \frac{u}{4!\, c^3},\qquad 
    \tilde{\lambda}^2 = \frac{\lambda^2}{2\rho c_l^2 c^3},
\end{aligned}$$
Their RG flow is governed by the closed set of equations
$$\begin{aligned}
    \frac{d\vr}{d\ell}
		&= \frac{1}{4\pi^2} \left(\frac{16}{3} \frac{\vr^2}{(1+\vr)^3} - N\vr \right) \tilde{\lambda}^2, \\
    \frac{d\tilde{u}}{d\ell}
		&= \epsilon \tilde{u}
        - \frac{N+8}{2\pi^2} \tilde{u}^2
        + \frac{6}{\pi^2} \frac{\vr(2 + \vr)}{(1+\vr)^2} \tilde{u} \tilde{\lambda}^2 
        - \frac{2}{\pi^2} \frac{\vr(1 + 3\vr + \vr^2)}{(1+\vr)^3} \tilde{\lambda}^4, \\
    \frac{d\tilde{\lambda}^2}{d\ell}
		&= \epsilon \tilde{\lambda}^2
        - \frac{N+2}{\pi^2} \tilde{u} \tilde{\lambda}^2
		+ \frac{1}{2\pi^2} \left(N + 4 - \frac{4}{(1+\vr)^2}\right) \tilde{\lambda}^4,
\end{aligned}$$
where we have set $d = 3-\epsilon$.
Note that, remarkably, these equations do not depend on the so far arbitrary dynamical exponent $z$.

RG equations for $Z_\phi$, the tuning parameter $r$ and the velocities in terms of dimensionless variables,
$$\begin{aligned}
	\frac{d \log Z_\phi}{d \ell} & =- \frac{2}{\pi^2} \frac{\vr}{(1 + \vr)^3} \tilde{\lambda}^2 \\
	\frac{d\log r}{d\ell} &= 2z
        - \frac{N+2}{2\pi^2} \tilde{u}
        + \frac{1}{\pi^2} \frac{\vr^2(3 + \vr)}{(1+\vr)^3} \tilde{\lambda}^2, \\
\end{aligned}$$

  Fixed point                        $\vr$                     $\tilde{u}$                 $\tilde{\lambda}^{2}$                   $z_{\mathrm{phonon}}$            $\frac{d\log |\tilde{\lambda}|}{d\ell}|_{\tilde{\lambda}^2 = 0}$
  --------------------------- ------------------- ------------------------------- ---------------------------------------- ---------------------------------- ------------------------------------------------------------------
  G                            $\mathbb{R}_{>0}$                 0                                   0                                     1                             $\frac{\epsilon}{2}$
  WF $(\epsilon >0)$           $\mathbb{R}_{>0}$   $\frac{\epsilon}{N+8}$                            0                                    $1$                    $\frac{1}{2}\frac{4-N}{N+8}\epsilon$
  G$^* (\epsilon < 0)$                 0                         0                     $-\frac{\epsilon}{N}$                   $1 - \frac{1}{2}\epsilon$                         n/a
  WF$^* (\epsilon >0, N>4)$            0           $\frac{\epsilon}{N+8}$          ${\frac{N-4}{N(N+8)}}\epsilon$           $1 - \frac{4-N}{2(N+8)}\epsilon$                     n/a

  Table: Fixed point values.

For a vanishing elastic coupling $\lambda = 0$,
the equations reduce to the well-known RG equations of the $\phi^4$-theory with a Gaussian (G)
and a Wilson-Fisher (WF) fixed point at $r = 0$, see Table TODO.
Note that at both fixed points the dynamical exponent is $z=1$;
this ensures that both velocities, $c_l$ and $c$, remain invariant under RG transformations.

The scaling dimension of the dimensionless elastic coupling at $\tilde{\lambda}^2 = 0$ is
$$\begin{aligned}
\frac{d\log |\tilde{\lambda}|}{d\ell}\Big|_{\tilde{\lambda}^2 = 0} = \frac{\epsilon}{2} - \frac{N+2}{2\pi^2} \tilde{u}.
\end{aligned}$$
The elastic coupling is relevant and non-perturbative if
the right-hand side is larger than zero. This indeed coincides with the
criterion given in
Eq. [\[Criterion\]](#Criterion){reference-type="eqref"
reference="Criterion"}, $\alpha_q = 2-\nu (d+z) > 0$ as we demonstrate
in the following. At $\tilde{\lambda}^2 = 0$ the correlation length exponent reads
$1/\nu = \frac{d\log r}{d\ell}|_{\tilde{\lambda}^2 = 0}  = 2 -\frac{N+2}{2\pi^2} \tilde{u}$
and $z=1$. So we get up to corrections of order
$\mathcal{O}(\tilde{u}^2, \tilde{u} \epsilon)$, $$\begin{aligned}
\alpha_q|_{\tilde{\lambda}^2 = 0} = \frac{\epsilon}{2} - \frac{N+2}{2\pi^2} \tilde{u}.
\end{aligned}$$ At the Gaussian fixed point, $\tilde{u} = 0$, and the elastic
coupling is relevant for $\epsilon > 0$. At the WF fixed point
$\tilde u = \frac{2\pi^2}{N+8} \epsilon$ and the elastic coupling is
relevant for $N < 4$.

For finite $\lambda \neq 0$ and $N \geq 1$, the velocity ratio $\vr$
always flows to smaller values, and its RG equation
Eq. [\[eq:RG_eqn_vr\]](#eq:RG_eqn_vr){reference-type="eqref"
reference="eq:RG_eqn_vr"} only vanishes for $\vr = 0$. As both
velocities decrease under RG, it follows that the longitudinal phonon
velocity $c_l$ decreases faster than $c$. The flow is towards an
instability of the crystal as will be further discussed below.
Interestingly,
Eq. [\[eq:RG_eqn_vr\]](#eq:RG_eqn_vr){reference-type="eqref"
reference="eq:RG_eqn_vr"} also vanishes for a finite ratio $\vr$
provided that $N \leq \frac{64}{81} \approx 0.79$ potentially giving
rise to a non-trivial fixed point. In the following, we focus however on
$N \geq 1$.

In the limit $\vr \to 0$ additional non-trivial fixed points, G$^*$ and
WF$^*$, arise in the set of RG equations
([\[eq:RG_eqn_vr\]](#eq:RG_eqn_vr){reference-type="ref"
reference="eq:RG_eqn_vr"})-([\[eq:RG_eqn_tl\]](#eq:RG_eqn_tl){reference-type="ref"
reference="eq:RG_eqn_tl"}) with a finite value for the dimensionless
elastic coupling $\tilde{\lambda}^2$, see Table
[\[tbl:fixedpt\]](#tbl:fixedpt){reference-type="ref"
reference="tbl:fixedpt"}. These new fixed points are only present in
case that $\tilde{\lambda}^2$ is irrelevant with respect to either the G or WF fixed
points. If $\tilde{\lambda}^2$ however exceeds a threshold value the new fixed
points enable a flow towards strong coupling, as will be discussed in
more detail below. Interestingly, they can be characterized by a
renormalized dynamical exponent for the phonon degrees of freedom,
$z_{\mathrm{phonon}} \neq 1$, by demanding that the scaling dimension of the
longitudinal phonon velocity vanishes, see
Eq. [\[eq:RG_eqn_csr\]](#eq:RG_eqn_csr){reference-type="eqref"
reference="eq:RG_eqn_csr"}.

The direction of the RG flow within the $(\tilde{u}, \tilde{\lambda}^2)$ plane is
determined by the matrix $$\begin{aligned}
 \label{ScalingVariables}
&\left(\begin{array}{cc}
\frac{\partial}{\partial \tilde{u}} \frac{d\tilde{u}}{d\ell} & \frac{\partial}{\partial \tilde{\lambda}^2} \frac{d\tilde{u}}{d\ell} \\
\frac{\partial}{\partial \tilde{u}} \frac{d\tilde{\lambda}^2}{d\ell} & \frac{\partial}{\partial \tilde{\lambda}^2} \frac{d\tilde{\lambda}^2}{d\ell}
\end{array}\right)
\\\nonumber &
\overset{\vr \to 0}{=}
\left(\begin{array}{cc}
\epsilon - \frac{N+8}{\pi^2} \tilde{u} & 0  \\
\\ -\frac{N+2}{\pi^2} \tilde{\lambda}^2 & \epsilon + \frac{1}{\pi^2} (N \tilde{\lambda}^2 - (N+2) \tilde{u})
\end{array}\right).
\end{aligned}$$ In the limit $\vr \to 0$, the flow is along the two
directions $(0,1)$ and $(6\tilde{u} + N\tilde{\lambda}^2 ,(N+2) \tilde{\lambda}^2)$ with eigenvalues
$\epsilon + \frac{1}{\pi^2} (N \tilde{\lambda}^2 - (N+2) \tilde{u})$ and
$\epsilon - \frac{N+8}{\pi^2} \tilde{u}$, respectively. Using the respective
fixed point values for $\tilde{u}$ and $\tilde{\lambda}^2$, this specifies also the
scaling variables and scaling dimensions of each fixed point. In the
following, we will discuss in more detail the RG flow for various
representative examples.

### RG flow for d=3.01 dimensions

![RG flow for $d=3.01$ dimensions ($\epsilon = -0.01$) where the
self-interaction $\tilde{u}$ is irrelevant. The flow is shown for $\vr \ll 1$,
and it is representative for all values $N \geq 1$. The fixed point G is
stable with respect to $\tilde{\lambda}^2$ whereas G$^*$ is unstable along the
$\tilde{\lambda}^2$ axis. Even though G is stable, the flow is towards strong
coupling if the elastic coupling $\tilde{\lambda}^2$ exceeds a threshold value.
](figures/qccl_figures/rg_flow_above_crit_dim.pdf){#fig:rg_flow_N_below_4_3p01 width="0.8\\columnwidth"}

Above three spatial dimensions, $\epsilon < 0$, the Gaussian fixed point
is stable with respect to both the self-interaction $\tilde{u}$ and the
elastic coupling $\tilde{\lambda}^2$. However, there exists the additional fixed
point G$^*$ at a finite value of $\tilde{\lambda}^2$, which is repulsive for
variations along the $\tilde{\lambda}^2$ axis. The corresponding RG flow
representative for all values $N \geq 1$ is shown in
Fig. [3](#fig:rg_flow_N_below_4_3p01){reference-type="ref"
reference="fig:rg_flow_N_below_4_3p01"}. Due to the presence of G$^*$
runaway flow is obtained if $\tilde{\lambda}^2$ exceeds a threshold value.

### RG flow for d=2.99 dimensions

Below three spatial dimensions, $\epsilon > 0$, the Gaussian fixed point
is unstable with respect to both $\tilde{u}$ and $\tilde{\lambda}^2$. The flow for
$\tilde{\lambda}^2 = 0$ is towards the stable WF fixed point, but for finite
$\tilde{\lambda}^2>0$ it depends on the number of components $N$. For
$1 \leq N < 4$, on the one hand, the WF fixed point is unstable and the
flow is always towards strong coupling, see
Fig. [4](#fig:rg_flow_N_below_4){reference-type="ref"
reference="fig:rg_flow_N_below_4"}. For $N > 4$, on the other hand, the
WF fixed is perturbatively stable, see
Fig. [5](#fig:rg_flow_N_above_4){reference-type="ref"
reference="fig:rg_flow_N_above_4"}. In addition, the repulsive fixed
point WF$^*$ emerges such that the flow is towards strong coupling for
sufficiently large $\tilde{\lambda}^2$. The separatrix within the $(\tilde{u} ,\tilde{\lambda}^2)$
plane, that separates weak from strong coupling flow, possesses the
slope $(N-4)/N$ for $\vr \to 0$, which can be obtained from the scaling
variables of WF$^*$, see
Eq. [\[ScalingVariables\]](#ScalingVariables){reference-type="eqref"
reference="ScalingVariables"}. For $N=4$ this slope vanishes and the two
fixed points WF and WF$^*$ merge while they remain unstable with respect
to $\tilde{\lambda}^2$. The latter then disappears to negative values of $\tilde{\lambda}^2$ for
$N<4$.

![RG flow for $d = 2.99$ dimensions $(\epsilon = 0.01)$, $\vr \ll 1$ and
$1\leq N < 4$. Both, the G and WF fixed point are unstable with respect
to $\tilde{\lambda}^2$ resulting in runaway
flow.](figures/qccl_figures/rg_flow_below_crit_dim_pos_alpha.pdf){#fig:rg_flow_N_below_4 width="0.8\\columnwidth"}

![RG flow for $d = 2.99$ dimensions $(\epsilon = 0.01)$, $\vr \ll 1$ and
$N > 4$. The G and WF fixed point is unstable and stable. respectively.
The additional fixed point WF$^*$ is repulsive with respect to $\tilde{\lambda}^2$
leading to runaway flow for sufficiently large elastic
coupling.](figures/qccl_figures/rg_flow_below_crit_dim_neg_alpha.pdf){#fig:rg_flow_N_above_4 width="0.8\\columnwidth"}

In the following, we will further elaborate on the RG flow for $N>4$
where both fixed points, WF and WF$^*$, are present. In order to
elucidate the physics of the runaway flow, we present in
Fig. [6](#fig:numerical_example){reference-type="ref"
reference="fig:numerical_example"} the flow of the dimensionful
variables $c_l$ and $\lambda$ as well as the dimensionless coupling
$\tilde{\lambda}^2$ for starting values below and above the separatrix. The flow of
the longitudinal phonon velocity $c_l$ is always towards smaller values.
For starting values above the separatrix, the flow of $\tilde{\lambda}^2$ is towards
strong coupling and the phonon velocity $c_l$ vanishes at some finite RG
scale $\ell$, see panel (b). For starting values within the basin of
attraction of the WF fixed point, see panel (c), the dimensionless
elastic coupling $\tilde{\lambda}^2$ flows sufficiently fast to zero such that the
flow for $c_l$ stops and the phonon velocity remains finite at lowest
energies. Note however that this does not automatically imply that the
crystal remains macroscopically stable, see section
[0.4](#sec:CrystalStability){reference-type="ref"
reference="sec:CrystalStability"}.

![RG flow for $d=2.99$ and $N=5$ of the phonon velocity $c_l$, the
elastic coupling $\lambda$, and the dimensionless elastic coupling
$\tilde{\lambda}^2$ using starting values $c_0=1$, $c_{0,l}=0.1$ and $u_0 = 0.5$.
The starting value for panel (b) $\lambda_0 = 0.015$ is located above
the separatrix as indicated in (a), leading to runaway flow: the phonon
velocity vanishes at some finite RG scale $\ell$. The starting value for
panel (c) $\lambda_0 = 0.009$ is located below the separatrix, and the
flow is towards the WF fixed point. Here, the velocity $c_l$ saturates
at a finite value.](figures/qccl_figures/rg_numerics_instability.pdf){#fig:numerical_example width="0.8\\columnwidth"}

The influence of the WF$^*$ fixed point materializes if the initial
values are located on or very close to the separatrix. In this case, the
phonon velocity eventually decreases as
$c_l(\ell) \sim e^{-\delta z\,  \ell}$ that can be interpreted as a
correction to the dynamical exponent of the phonons
$z_{\mathrm{phonon}} = 1 + \delta z$, see Table
[\[tbl:fixedpt\]](#tbl:fixedpt){reference-type="ref"
reference="tbl:fixedpt"}, where
$\delta z = \frac12 \frac{N-4}{N+8} \epsilon$. This is illustrated in
Fig. [7](#fig:regimes){reference-type="ref" reference="fig:regimes"}.

![RG flow for $d=2.99$ and $N=5$ illustrating the influence of the
WF$^*$ fixed point. Starting values just below the separatrix are
chosen, $c_0=1$, $c_{l,0}=0.3$, $u_0 = 0.1$ and
$\lambda_0 \approx0.0163$. The resulting flow within the $(\tilde{u}, \tilde{\lambda}^2)$
plane is shown in panel (a). Panels (c)-(f) display the phonon velocity
$c_l$, the dimensionful interactions $u$ and $\lambda$, as well as the
dimensionless elastic coupling $\tilde{\lambda}^2$ as a function of the RG scale
$\ell$, respectively. The shaded region indicate the range of $\ell$
governed by a specific fixed point whereas the white regions correspond
to crossovers. Initially, the flow is still influenced by the Gaussian
fixed point G. There is an extended range of $\ell$ where the flow is
dominated by WF$^*$ leading to a power-law dependence of the phonon
velocity with the expected exponent
$\delta z = \frac12 \frac{N-4}{N+8} \epsilon \approx 3.846 \times10^{-4}$,
as shown in more detail in panel (b). Eventually, the flow is governed
by the WF fixed point when $\tilde{\lambda}^2$ drops quickly to zero.
](figures/qccl_figures/rg_numerics_three_fixed_points.pdf){#fig:regimes width="0.8\\columnwidth"}

### RG flow for d=3 dimensions

![RG flow at the upper critical dimension $d = 3$ for $\vr \ll 1$ and
$N>4$. There exists a separatrix below which the flow is towards the
Gaussian fixed point. Above the separatrix the flow is towards strong
coupling.](figures/qccl_figures/rg_flow_at_crit_dim.pdf){#fig:rg_flow_N_above_4_at_critical_dimension width="0.8\\columnwidth"}

![RG flow for $d=3$ and $N=5$ of the phonon velocity $c_l$, the elastic
coupling $\lambda$, and the dimensionless elastic coupling $\tilde{\lambda}^2$ using
starting values $c_0=1$, $c_{l,0}=0.1$, $u_0 = 0.1$. Panel (a)
illustrates the choice for the starting value of $\lambda$. For panel
(c)-(d) the starting values $\lambda_0 = 0.006$,
$\lambda_0 \approx 0.0045$, and $\lambda_0 = 0.003$ are chosen that are
located above, on, and below the separatrix, respectively. Above the
separatrix (c) the phonon velocity vanishes at a finite RG scale. On the
separatrix (d) the phonon velocity $c_l \sim \ell^{-\#}$ vanishes
logarithmically with exponent $\# = \frac{N-4}{2(N+8)} = 0.03846..$, as
illustrated in panel (b). Below the separatrix (e) $c_l$ saturates in
the large $\ell$ limit.](figures/qccl_figures/rg_numerics_at_crit_dim.pdf){#fig:10 width="0.8\\columnwidth"}

At the upper critical dimension $d=3$ both couplings $\tilde{u}$ and $\tilde{\lambda}^2$
are marginal and the RG flows only logarithmically. In general, the
solution of the three coupled equations
[\[eq:RG_eqn_vr\]](#eq:RG_eqn_vr){reference-type="eqref"
reference="eq:RG_eqn_vr"} -
[\[eq:RG_eqn_tl\]](#eq:RG_eqn_tl){reference-type="eqref"
reference="eq:RG_eqn_tl"} is involved but it simplifies in the limit of
small $\vr \ll 1$. The flow within the $(\tilde{u}, \tilde{\lambda}^2)$ plane is then
asymptotically decribed by $$\begin{aligned}
%    \frac{d\vr}{d\ell} &=-\frac{N\vr\tilde{\lambda}}{4\pi^2} \\
    \frac{d\tilde{u}}{d\ell} &\approx -\frac{(N+8) }{2\pi^2} \tilde{u}^2, \\
    \frac{d\tilde{\lambda}^2}{d\ell} &\approx -\frac{(N+2)}{\pi^2} \tilde{u}\tilde{\lambda}^2 + \frac{N}{2\pi^2} \tilde{\lambda}^4.
\end{aligned}$$ The first equation is independent of $\tilde{\lambda}^2$, and it
possesses the solution $$\tilde{u}(\ell) = \frac{\tilde{u}_0}{a\tilde{u}_0 \ell + 1} ,$$
where $\tilde{u}(0) = \tilde{u}_0$ and we abbreviated $a = \frac{(N+8)}{2\pi^2}$.
This implies that $\tilde{u}$, on the one hand, is always marginally
irrelevant with the asymptotic behavior
$\tilde{u} \sim \frac{2\pi^2}{(N+8) \ell}$. The Gaussian fixed point, on the
other hand, is always unstable with respect to the elastic coupling.
Solving the second equation at $\tilde{u} =0$ one finds
$\tilde{\lambda}^2(\ell) = \tilde{\lambda}^2_0/(1-\frac{\tilde{\lambda}^2_0 N \ell}{2\pi^2})$ with a pole at
the RG scale $\ell = 2\pi^2/(\tilde{\lambda}^2_0 N)$ with the initial value
$\tilde{\lambda}^2(0) = \tilde{\lambda}^2_0$. The dimensionless elastic coupling thus reaches
infinity at a finite RG scale $\ell$ indicating that the phonon velocity
$c_l$ vanishes at a finite scale $\ell$.

The behaviour within the $(\tilde{u}, \tilde{\lambda}^2)$ plane away from the two axis
depends on the number of components $N$ reminiscent of the behaviour for
finite $\epsilon$. The general solution reads $$\label{Flowd3}
    \tilde{\lambda}^2(\ell) = \begin{cases}
        \frac{\frac{N-4}{N} \tilde{u}_0}{
            \left(\frac{N-4}{N} \frac{\tilde{u}_0}{\tilde{\lambda}_0^2} - 1\right)
            \left(a \tilde{u}_0 \ell + 1\right)^{\frac{2 (N+2)}{N+8}}
            + a \tilde{u}_0 \ell + 1
        } & \text{for}~N \neq 4 \\
        \frac{3 \tilde{u}_0 \tilde{\lambda}_0^2}{\left(a \tilde{u}_0 \ell+1\right) \left(3 \tilde{u}_0-\tilde{\lambda}_0^2
           \log \left(a \tilde{u}_0 \ell+1\right)\right)} & \text{for}~N = 4 .
    \end{cases}$$ For $1 \leq N \leq 4$, we find that the elastic
coupling $\tilde{\lambda}^2$ diverges at a finite RG scale implying that the axis
$\tilde{\lambda}^2 = 0$ is unstable with respect to a small elastic coupling. For
$N>4$ the flow is only towards strong coupling provided that the initial
value of the elastic coupling exceeds the threshold value,
$$\tilde{\lambda}_0^2 > \frac{N-4}{N} \tilde{u}_0,$$ which also defines the separatrix
separating the flow to strong and to weak coupling. This is illustrated
in
Figs. [8](#fig:rg_flow_N_above_4_at_critical_dimension){reference-type="ref"
reference="fig:rg_flow_N_above_4_at_critical_dimension"} and
[9](#fig:10){reference-type="ref" reference="fig:10"}.

## Microscopic and macroscopic instability of the crystal lattice {#sec:CrystalStability}

The RG flow discussed in the last section characterizes the microscopic
fluctuations of the $\phi$ field as well as the longitudinal
acoustic phonons within the bulk of the system. When the flow of the
dimensionless elastic coupling is towards strong coupling,
$\tilde{\lambda}^2 \to \infty$, we found that the the longitudinal phonon velocity,
$c_l$, vanishes at a *finite* RG scale, see for example
Fig. [6](#fig:numerical_example){reference-type="ref"
reference="fig:numerical_example"}(b) and
Fig. [9](#fig:10){reference-type="ref" reference="fig:10"}(c). This
signals a microscopic elastic instability within the bulk of the
crystal. Such an instability will generically trigger a first-order
isostructural transition irrespective of the boundary conditions.

If the RG flow of $\tilde{\lambda}^2$ is either towards weak coupling $\tilde{\lambda}^2 \to 0$
or towards the fixed point values of G$^*$ or WF$^*$, the longitudinal
phonon velocity $c_l$, respectively, remains finite at all scales, see
Fig. [6](#fig:numerical_example){reference-type="ref"
reference="fig:numerical_example"}(c) and
Fig. [9](#fig:10){reference-type="ref" reference="fig:10"}(e), or it
vanishes only asymptotically for $\ell \to \infty$, see
Fig. [7](#fig:regimes){reference-type="ref" reference="fig:regimes"} and
Fig. [9](#fig:10){reference-type="ref" reference="fig:10"}(d). This
implies that at any finite RG scale $\ell$ the microscopic phonon
degrees of freedom are stable. However, does the crystal in this case
also remains stable macroscopically?

The macroscopic elastic stability of a crystal is generally determined
by the elastic moduli, which are required to be positive. If the bulk
modulus $K$ vanishes for free boundary conditions, i.e., at constant
hydrostatic pressure $P$, the crystal becomes unstable. This
isostructural instability generically results in a first-order
transition because the Landau potential for the bulk strain possesses a
cubic term. For vanishing $K$ and isotropic elasticity, however, the
crystal might still be stabilized by pinned boundary conditions as
specified by Bergmann and Halperin [@BergmanHalperin1976].

For isotropic elasticity, the longitudinal and transversal sound
velocity, see
Eq. [\[PhononPropagator\]](#PhononPropagator){reference-type="eqref"
reference="PhononPropagator"}, are given in terms of the bulk and shear
moduli by $$\begin{aligned}
 \label{PhononVelocities}
c^2_l = \frac{1}{\rho} \left(K + \frac{4}{3}\mu\right), \quad
c^2_T = \frac{1}{\rho} \mu.
\end{aligned}$$ Importantly, at a macroscopic instability where the bulk
modulus $K$ vanishes and eventually turns negative both phonon
velocities remain finite. As a result, the isostructural transition of a
crystal is a genuine mean field transition without critical phonon
fluctuations[@Cowley1976]. As the transversal phonon modes do not couple
to the $\phi$ critical degrees of freedom, $c_T$ is invariant under
RG transformation and so is the shear modulus $\mu$. The RG flow of the
bulk modulus $K$ is therefore determined by the one of the longitudinal
velocity $$\begin{aligned}
K(\ell) = \rho \left(c_l^2(\ell) - \frac{3}{4} c_T^2 \right).
\end{aligned}$$ Note, in particular, that this holds because we obtained
at one-loop order $Z_u = 1$ for the wavefunction renormalization of the
phonons. As $c_l$ decreases under RG the bulk modulus vanishes at an RG
scale $\ell^*$ where $c_l^2(\ell^*) = \frac{3}{4} c_T^2$. Due to the
finite shear modulus, the macroscopic elastic instability of the
crystal, in general, preempts the microscopic instability.

![Diagram with a closed loop of the $\phi$ propagator (solid line)
that generates an internal hydrostatic
pressure.](figures/qccl_figures/diagrams_ballon.pdf){#fig:ballon width="0.1\\columnwidth"}

When the dimensionless elastic coupling $\tilde{\lambda}^2$ flows to strong
coupling, there exists always a finite scale $\ell^*$ where
$K(\ell^*) = 0$ and the crystal becomes macroscopically unstable at
constant $P$ before the microscopic instability develops. However, such
a macroscopic instability can also exist even when the flow of $\tilde{\lambda}^2$
is towards weak coupling. In this case, $c_l$ decreases during the RG
flow as long as $\tilde{\lambda}^2$ is finite but $c_l$ eventually saturates at a
finite value, see Fig. [6](#fig:numerical_example){reference-type="ref"
reference="fig:numerical_example"}(c) and
Fig. [9](#fig:10){reference-type="ref" reference="fig:10"}(e). If this
saturation value implies a negative bulk modulus $K(\ell) < 0$, there
exist even in such a case a critical RG scale $\ell^*$ where the
macroscopic instability develops. We conclude that a macroscopic elastic
instability can occur even when the microscopic elastic degrees of
freedom remain non-critical and the flow of $\tilde{\lambda}^2$ is towards weak
coupling.

A special situation arises when the elastic coupling flows towards
either the G$^*$ or WF$^*$ fixed points. In this case, the longitudinal
phonon velocity $c_l(\ell) \sim e^{-\delta z\, \ell}$ vanishes as a
function of increasing correlation length $\xi = \xi_0 e^\ell$ with a
power law $$\begin{aligned}
 \label{PhononVelocityPowerLaw}
c_l &\sim \xi^{-\delta z}
\end{aligned}$$ with $\delta z = z_{\mathrm{phonon}} - 1 > 0$ where
$z_{\mathrm{phonon}}$ is listed in Table
[\[tbl:fixedpt\]](#tbl:fixedpt){reference-type="ref"
reference="tbl:fixedpt"}. In this case, a critical RG scale $\ell^*$
also exist where the bulk modulus vanishes. For free boundary conditions
at constant hydrostatic pressure $P$, the vanishing of the bulk modulus
will trigger a first-order transition thus preempting the flow towards
the non-trivial fixed points, G$^*$ or WF$^*$. However, for pinned
boundary conditions the first-order transition might be avoided such
that the asymptotic properties of the new fixed points become
accessible.

At the upper critical dimension $d=3$, the flow is always towards strong
coupling for $N \leq 4$. For $N>4$ it depends on the initial conditions,
and the flow is only towards strong coupling for sufficiently large
values of $\tilde{\lambda}^2$. The weak coupling flow on the separatrix is governed
by the asymptotic behavior, see
Eq. [\[Flowd3\]](#Flowd3){reference-type="eqref" reference="Flowd3"},
$$\begin{aligned}
\tilde{\lambda}^2(\ell) &\approx  \frac{2\pi^2(N-4)}{N(N+8)} \frac{1}{\ell}.
\end{aligned}$$ Plugging this into the RG equation for the phonon
velocity Eq. [\[eq:RG_eqn_csr\]](#eq:RG_eqn_csr){reference-type="eqref"
reference="eq:RG_eqn_csr"}, we obtain $$\begin{aligned}
c_l \sim \left[\log (\xi/\xi_0)\right]^{- \frac{N-4}{2(N+8)}},
\end{aligned}$$ as a function of $\xi = \xi_0 e^\ell$. On the separatrix
the phonon velocity thus vanishes logarithmically reminiscent of the
behavior in
Eq. [\[PhononVelocityPowerLaw\]](#PhononVelocityPowerLaw){reference-type="eqref"
reference="PhononVelocityPowerLaw"}, see
Fig. [9](#fig:10){reference-type="ref" reference="fig:10"}. Below the
separatrix the flow of $c_l$ is found to saturate at a finite value.
Whether an elastic first-order transition develops for the weak coupling
flow again depends on the value of the shear modulus and the boundary
conditions.

The $\phi$ degrees of freedom also generate an internal hydrostatic
pressure on the bulk strain. This pressure is proportional to the closed
loop of the $\phi$ propagator, see
Fig. [10](#fig:ballon){reference-type="ref" reference="fig:ballon"}. The
response of the system also depends on the boundary conditions. For
pinned boundary conditions, this internal pressure is compensated by the
external forces imposing the boundary conditions. For free boundary
conditions at constant $P$, the macroscopic bulk strain $E$ will respond
to the internal pressure. In this manner, the critical $\phi$
degrees of freedom cause a non-analytic dependence of the expansivity
$E(r,T)$ on the tuning parameter $r$ and the temperature $T$. This
results in a bulk thermal expansion $\partial_T E$ with characteristic
quantum critical signatures [@Zhu2003; @Garst2005]. However, if the bulk
modulus becomes small and the system is close to the isostructural
instability Hooke's law will break down and the elastic response will be
non-linear.
