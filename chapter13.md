# Quantum criticality on a compressible lattice

After developing a thorough understanding of how a classical phase transition changes through lattice coupling in [@sec:classical-criticality-review],
we can turn our attention to the quantum phase transition and ask how the story will be different.
The questions immediately come to mind whether the Larkin-Pikin mechanism (@sec:larkin-pikin-mechanism) still applies,
which allows to express the elastically coupled model in terms of the free energy of the rigid model
using an effective Landau theory, and whether there is a quantum equivalent of Fisher-renormalization (@sec:thermodynamics-compressible-lattice).
If the quantum theory can be described by a classical model in higher dimensions,
as is the case in the rigid $O(N)$ universality class,
we expect the Larkin-Pikin mechanism to hold.
However, it will turn out that this is not the case, because,
as will be explained in [@sec:larkin-pikin-quantum-breakdown],
with the inclusion of quantum fluctuations into the theory,
the elastic coupling may no longer be reduced to a single, macroscopic strain variable.

Analogous to the classical transition, we concentrate here on the case
where the leading coupling is quadratic in the order parameter.
In the case of linear coupling there is again a strong hybridization of strain and order parameter,
and the transition is governed by critical elasticity [@Zacharias_2015] with the respective consequences for the lattice [@Cowley_1976].
<!--TODO: maybe cite nematic quantum criticality as example? @Reiss2020 @Paul2017-->

A natural extension of the theory investigated by @LarkinPikin1969 and @BergmanHalperin1976
is to couple the Lorentz invariant model that was already analyzed in [@sec:example-phi4],
with a dynamical exponent $z=1$, quadratically to compressive strain.
An important feature of the elastic coupling is that it explicitly breaks Lorentz invariance.
This must necessarily be the case since the elastic medium makes this effectively an 'aether' theory.

The breaking of a symmetry, such as Lorentz invariance,
is often but not always associated with a change in universality class.
This is sufficient motivation to check if critical behavior is significantly changed,
provided that the elastic coupling is relevant.
The criterion for non-perturbative elastic coupling has a straightforward generalization to quantum criticality.
The scaling is governed by the effective dimension $d_\mathrm{eff} = d+z$.
If the specific heat exponent of the quantum transition
$$
     \alpha_q = 2 - \nu_q d_\mathrm{eff} = 2 - \nu_q (d+z) \;,
$$ {#eq:quantum-criterion}
is positive, then non-perturbative elastic coupling is expected [@Anfuso2008].
An equivalent criterion has been discussed by @Han_2021.
In [@tbl:universality-classes-alpha], some universality classes are shown with their specific heat exponents
and our expectation for the non-perturbative nature of elastic coupling from the above criterion.

  Model                         $d_\mathrm{eff}$   $\alpha_q$    Non-perturbative coupling
  ---------------------------- ------------------ ------------- --------------------------
  Ising                         2                  $0$                         logarithmic
  Tricritical Ising             2                  $\frac89$                           yes
  Tricritical Ising             3                  $\frac12$                           yes
  Three-state Potts             2                  $\frac13$                           yes
  Ising                         3                  $\sim 0.11$                         yes
  $O(N)$ with $N \geq 2$        3                  $<0$                                 no
  $O(N)$                        4                  $0$                         logarithmic

  Table: Selected universality classes and their specific heat exponent (TODO: citations). {#tbl:universality-classes-alpha}

The theory investigated here is directly relevant for the antiferromagnetic quantum phase transition,
which is well described by the $O(N)$ model.
For example the material \ch{TlCuCl_3},
which, when tuned across the quantum critical point using pressure, has a dynamical exponent $z = 1$ [@Ruegg_2008].

The contents of this chapter is structured as follows:
In [@sec:larkin-pikin-quantum-breakdown] we will first explain in more detail why the classical approach does not work.
We conclude that we need to take a deeper look at the effects of fluctuations and
perform and RG analysis of the quantum theory [@sec:quantum-criticality-compressible-lattice].
In the classical theory, one may argue, the approach of @BergmanHalperin1976 gives the most transparent picture
of the effect of elastic coupling, since it shows not only the effect of lattice fluctuations on the transition,
but also a the effect of the critical fluctuations on the lattice and allows reasoning about the nature of the appering instabilities.
We shall favor an analogous approach, not integrating out the phonons, but instead treating them on the same footing as the critical fluctuations.
Finally, we also discuss in detail the consequences for the lattice in [@sec:crystal-stability].

The contents of this chapter are an original part of this thesis
and the results of [@sec:quantum-criticality-compressible-lattice] have also been published [@Sarkar2023].


## Breakdown of the Larkin-Pikin mechanism at quantum criticality {#sec:larkin-pikin-quantum-breakdown}

To extend the Larkin-Pikin model to quantum criticality, we use imaginary time formalism,
adding imaginary time derivatives for both critical modes $\vphi = (\phi_1, \dots, \phi_N)$ and displacement field.
The strain is decomposed into the macroscopic modes $E$ and derivatives of the displacement field.
The full action is then
$$\begin{aligned}
    \mathcal{S} = \int d&\tau d^dx \Bigg(\frac12 \vphi^T \left(- \partial_\tau^2 - c^2\nabla^2 + r\right) \vphi
               + u (\phi^2)^2 + \lambda \phi^2 (\nabla \cdot u) \\
        & + \frac{K}{2} \tr\{E\}^2 + \frac\rho2 \left[
               (\partial_\tau\u)^2
               + c_l^2 (\nabla\cdot\u)^2
               + 2c_t^2 \tr\{\tilde\strain\tilde\strain\}
          \right]\Bigg) \;.
\end{aligned}$$
One might ask why this action does not contain time derivatives of the macroscopic strain $E$.
In fact, we assume that $E$ does not depend on time at all.
This assumption is well-founded in an infinite system
where $E$ is not dynamic, as was discussed in [@sec:continuum-mechanics].
In case of a finite system, $E$ is just a placeholder for a set of macroscopic modes
with wavelengths on the order of the system size,
the character of which depends sensitively on geometry and boundary conditions.
However, we will restrict ourselves to the thermodynamic limit, thinking of $E$ as static,
while leaving finite-size effects a topic of future works.

It is tempting to try and apply the Larkin-Pikin procedure from [@sec:larkin-pikin-mechanism] to this problem,
as the classical problem could, at least for the isotropic case, be completely solved by this mechanism.
However, after integrating out phonons, we obtain the much more complicated effective action
$$\begin{aligned}
    \mathcal{S} = \int d\tau &d^dx \frac12 \vphi^T \left(- \partial_\tau^2 - c^2\nabla^2 + r\right) \vphi
               + w V^{-1} \left(\int d\tau d^dx \phi^2\right)^2 \\
        &+ \int d\tau d^dx \int d\tau' d^dx' \phi(x,\tau)^2 \Gamma(x-x',\tau-\tau') \phi(x',\tau')^2
\end{aligned}$$ {#eq:quantum-action-integrated-phonons}
where $v$ is the same as in [@eq:non-local-interaction-constant],
and there is another non-local interaction with the vertex function in Fourier space given by
$$
     \Gamma(\q, \omega) = u + \frac{\lambda^2}{\rho} \frac{q^2}{\omega^2 + c_l^2q^2} \;.
$$
Note that $\Gamma$ is non-analytic around $(\q, \omega) = (0, 0)$.
This can be most easily seen by taking the non-commuting limits $\lim_{q\to 0} \Gamma = u$ and $\lim_{\omega\to 0} \Gamma = u + \lambda^2/\rho c_l^2$.
The latter corresponds to the renormalization of the self-interaction that we encountered in the classical theory.

Larkin-Pikin physics could be recovered by taking the classical limit only for phonons
by taking the mass density to vanish $\rho \to 0$.
The integration is then exactly as described in [@sec:larkin-pikin-mechanism].
The consequences of this limit have been explored by @Chandra2020.
Alternatively, if there was a manifestly Lorentz invariant coupling to strain in terms of a four-displacement $\phi^2 \partial_\mu u^\mu$,
this would lead to in a true quantum version of the Larkin-Pikin mechanism.
However, there is no time component of the displacement field, and it is not clear what such a field may represent.

If we take into account the quantum nature of elastic fluctuations, the integration of strain leaves us the non-analytic vertex function above.
Assuming that this interaction changes the critical behavior, and we will show later that it does,
the theory can no longer be written in terms of the free energy of the rigid system
using the Hubbard-Stratonovich transformation to a macroscopic strain-like variable.
Instead, the Hubbard-Stratonovich field would have to depend on space and time, effectively reintroducing the strain field.
Hence, there is no hidden thermodynamic variable, such as was assumed in Fisher's hidden variable approach,
and thus there is no renormalization of the critical exponents (@sec:thermodynamics-compressible-lattice).

The question of how the critical behavior is changed by lattice coupling is now open again.
Is there a quantum equivalent of Fisher-renormalization?
To learn about the critical behavior of the quantum system, we must resort to RG.
As in the classical theory, one could perform an RG procedure on the action with phonons already integrated out [@eq:quantum-action-integrated-phonons] [@Sak1974],
but this is complicated considerably by the non-analytic vertex function.
This approach was explored on a similar theory, but without the infinite range interaction $w$, by @Samanta2022.
They expand the vertex function in spherical harmonics,
at the cost of generating an infinite number of interaction terms, which are hard to manage.
The other option is to perform the RG procedure on the original action,
including phonons, which is what is done in the following.

<!--
   -It might be possible to make statements about the critical behavior
   -if we were able to solve the theory without the infinite range interaction $v$, with the action
   -$$\begin{aligned}
   -    \mathcal{S}_\Gamma
   -        = \int d\tau &d^dx \frac12 \vphi^T \left(- \partial_\tau^2 - c^2\nabla^2 + r\right) \vphi \\
   -        &+ \int d\tau d^dx \int d\tau' d^dx' \phi(x,\tau)^2 \Gamma(x-x',\tau-\tau') \phi(x',\tau')^2
   -\end{aligned}$$ {#eq:quantum-action-only-gamma}
   -->

<!--
   -\def\E{\mathcal{E}}
   -$$
   -    \mathcal{Z} = \int D\phi e^{\mathcal{S}_\Gamma[\phi] + w V^{-1} \left(\int d\tau d^dx \phi^2\right)^2}
   -        = \int D\phi e^{\F_\Gamma(r + 2\lambda \E) +  - \frac{\lambda^2\E^2V}{4v}}
   -$$
   -There is a "missing link": We don't know how the critical behavior of $\F_\Gamma$
   -depends on $\F_0$, the free energy of the rigid theory.
   -->


## RG analysis of quantum criticality in an isotropic elastic medium {#sec:quantum-criticality-compressible-lattice}

<!--
   -From the argument in the previous section, we can already see that the quantum phase transition
   -responds very differently to lattice coupling than the classical transition.
   -This section closely follows the contents of [@Sarkar2023].
   -->
We take the model already introduced in the previous section for an $O(N)$ quantum phase transition,
coupled to an isotropic elastic medium.
The only difference is that, since we do not integrate out strain,
we can ignore the $q = 0$ strain components,
i.e., we drop all terms depending on $E$ and write
$$\begin{aligned}
    \mathcal{S} = \int d\tau d^dx \Bigg(\frac12 &\vphi^T \left(- \partial_\tau^2 - c^2\nabla^2 + r\right) \vphi
        + u (\phi^2)^2 + \lambda \phi^2 (\nabla \cdot u) \\
        &+ \frac\rho2 \left[
               (\partial_\tau\u)^2
               + c_l^2 (\nabla\cdot\u)^2
               + 2c_t^2 \tr\{\tilde\strain^2\}
          \right]\Bigg) \;.
\end{aligned}$$
In $3+1$ dimensions, both the $u$ and the $\lambda$ coupling terms are marginal.
Following the same procedure that was outlined in [@sec:rg-anisotropic],
we perform a Wilsonian RG by calculating the self-energy and vertex corrections to one-loop,
followed by a rescaling of coordinates to derive RG flow around the Gaussian fixed point.

### Calculation of the corrections

The fluctuations of the order parameter field $0^\text{th}$ order are characterized
by the Green function
$$
     G^{(0)}_{\alpha \beta}(\q, \omega) = \frac{\delta_{\alpha \beta}}{\omega^2 + c^2 q^2 + r}\;.
$$
The fluctuations of the displacement field with $\q \neq 0$, on the other hand, are split into a longitudinal and a transversal contribution
$$
     F^{(0)}_{ij}(\q, \omega) = (\rho \omega^2 + D(\q))^{-1}_{ij}
          = \frac{1}{\rho} \Big[\frac{\hat q_i \hat q_j}{\omega^2 + c_l^2 q^2} + \frac{\delta_{ij} - \hat q_i \hat q_j}{\omega^2 + c_t^2 q^2} \Big] \;.
$$
As the strain enters the elastic coupling only via its trace,
analogous to [@sec:rg-anisotropic], this will project on the longitudinal modes.
The bare and dressed Greens functions are connected by
$$\begin{aligned}
     % TODO: maybe add diagrams?
     G^{-1}(\q, \omega) &= {G^{(0)}}^{-1}(\q, \omega) - \Sigma(\q, \omega) \;, \\
     F^{-1}(\q, \omega) &= {F^{(0)}}^{-1}(\q, \omega) - \Pi(\q, \omega) \;.
\end{aligned}$$
For notational convenience, we define the integrals
$$\begin{aligned}
     I_{mn}(\q, \omega) &= \int_{q', \omega'} (\frac1d \tr G^{(0)}(\q - \q',\omega - \omega'))^m
               (\q'^TF^{(0)}(\q', \omega')\q')^n \\
          &= \int_{q', \omega} \left(\frac{1}{(\omega-\omega')^2 + c^2(\q-\q')^2 + r}\right)^m
               \left(\frac1\rho \frac{q'^2}{\omega'^2 + c_l^2q'^2}\right)^n
\end{aligned}$$
such that the integrals from [@sec:example-phi4] are $I_1 = I_{10}$ and $I_2 = I_{20}$.
We obtain to one-loop order the self-energy corrections
$$\begin{aligned}
     \Sigma_{\alpha\beta}(\q, \omega) &=\quad \diagramPhiSelfEnergyV \quad+\quad \diagramPhiSelfEnergyLL \\
          &= - 2 (2N + 4) u I_{10} \delta_{\alpha\beta} + 4 \lambda^2 I_{11}(\q, \omega) \delta_{\alpha\beta} \;, \\
    \Pi_{ij}(\q, \omega) &=\quad \diagramUSelfEnergyLL \\
          &= 2N \lambda^2 I_{20} q_i q_j ,
\end{aligned}$$
and the vertex corrections
$$\begin{aligned}
    \diagramVDressed{}{}{}{} ~&=~
        \diagramVCorrectionVV{}{}{}{} %\\
        ~+~ \diagramVCorrectionVLL{}{}{}{}
        ~+~ \diagramVCorrectionLLLL{}{}{}{} \\
    u - u_0 &= - (4N + 32) u_0^2 I_{20} + 24\lambda_0^2 u_0 I_{21} - 4 \lambda_0^{4} I_{22}, \\
    \diagramLDressed{}{}{}{} ~&=~
        \diagramLCorrectionVL{}{}{}{}
        ~+~ \diagramLCorrectionLLL{}{}{}{} \\
     \lambda - \lambda_0 &= - (4N + 8) u \lambda I_{20} + 4\lambda^3 I_{21} \;.
\end{aligned}$$
The next step is to calculate the loop integrals.
Two of the integrals ($I_{10}$ and $I_{20}$) are already known from [@sec:example-phi4].
Similar to the realization that $I_{20}$ can be written as an $r$-derivative of $I_{10}$,
we can make our lives easier by writing $I_{21}$ as an $r$-derivative of $I_{11}$
and $I_{22}$ as the $c_l^2$-derivative of $I_{21}$.
In fact, we only need to calculate one additional integral, which is
$$\begin{aligned}
    I_{11}(\q, \omega) &= \frac{1}{\rho} \int_{\q',\omega'}
            \frac{1}{(\omega - \omega')^2 + c^2(\q - \q')^2 + r}
            \frac{q'^2}{\omega^2 + c_l^2 q^2} \;,
\end{aligned}$$
containing one phonon propagator and one critical propagator.
The dependence of the integrand on the relative momentum $\q - \q'$ complicates the calculation somewhat.
We solve this integral by introducing a Feynman parameter, using the formula
$$
     \frac{1}{AB} = \int_0^1 dx \frac{1}{xA + (1-x) B} \;.
$$
This simplifies the integrals over frequency and momentum considerably.
We first execute the frequency integral,
which may be simplified by completing the square in the denominator
and shifting $\omega' \to \omega' + (1-x)\omega$
$$\begin{aligned}
    \int_{-\infty}^\infty &d\omega' \; \frac{1}{(\omega - \omega')^2 + c^2(\q - \q')^2 + r} \; \frac{1}{\omega'^2 + c_l^2 q'^2} \\
        &= \int_{-\infty}^\infty d\omega' \int_0^1 dx \; \frac{1}{(x[\omega'^2 + c_l^2 q'^2] + (1-x)[(\omega - \omega')^2 + c^2(\q - \q')^2 + r])^2} \\
        &= \int_{-\infty}^\infty d\omega' \int_0^1 dx \; \frac{1}{(\omega'^2 + \Delta)^2} \;, \\
\end{aligned}$$
where we have defined the shorthand $\Delta$ for the $\omega'$-independent part of the denominator
$$
    \Delta = x(1-x)\omega^2 + x c_l^2 q'^2 + (1-x)[c^2(\q-\q')^2 + r] \;.
$$
Now we can use the integral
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
After defining another shorthand
$$
    \Theta = - \beta(x)^2 q^2 + (1-x)(x\Omega^2 + c^2q^2+r)
$$
we again complete the square in the denominator
and shift $\k \to \k + \beta\q$.
This creates a $\k\cdot\q$ term in the enumerator which is an odd function in $\k$,
thus giving no contribution to the integral
$$\begin{aligned}
     \int d^dk \; \frac{k^2}{[(k-\beta(x)q)^2 + \Theta]^\frac32}
        &\overset{k\to k + \beta q}{=} \int d^dk \; \frac{(k+\beta(x)q)^2}{[k^2 + \Theta]^\frac32} \\
        &\quad=\quad \int d^dk \; \frac{k^2 + \beta(x)^2q^2}{[k^2 + \Theta]^\frac32} \;.
\end{aligned}$$
We now have two integrals with trivial angle dependence.
Since we work in $d = 3$ spatial dimensions, the angular integral thus resolves to $S_3 = 4\pi$.
For the radial integrals, we can make our lives easier by only considering the cutoff dependence
since only these will enter the RG equations.
Thus, we get the integrals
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
        &\approx \frac32 \left(\alpha\Lambda^2 - \Theta \log\left(\frac{2\alpha\Lambda}{\sqrt{\Theta}}\right)\right) \;.
\end{aligned}$$
After this, only the $x$-integral is left.
The complete integral is then given by
$$
    I_{11} \simeq \frac{K_d}{4\rho} \int_0^1 dx \; \frac{1}{\alpha^{5}}
        \left[\left(\beta^2 q^2 - \frac{3\Theta}{2}\right) \log\left(\frac{2\alpha\Lambda}{\sqrt\Theta}\right)
        + \frac32 \alpha^2 \Lambda^2\right] \;.
$$
where the symbol $\simeq$ denotes equality up to cutoff-independent terms.
Using the integrals
$$\begin{aligned}
    \int_0^1 dx \; \frac{1}{\alpha^3} &= \frac{2}{cc_l(c+c_l)} &
    \int_0^1 dx \; \frac{5 \beta - 3(1-x)c^2}{2\alpha^5} &= \frac{2c}{3c_l(c+c_l)^3} \\
    \int_0^1 dx \; \frac{(1-x)}{\alpha^5} &= -\frac{2c + c_l}{c^3c_l(c+c_l)^3} &
    \int_0^1 dx \; \frac{(1-x)x}{\alpha^5} &= -\frac{2c}{c_l(c+c_l)^3}
\end{aligned}$$
the above expression can be completely resolved.
We finally give the result for $I_{11}$ as well as all the other derived integrals appearing in the self-energy and vertex correction
$$\begin{aligned}
     I_{10} &\simeq \frac{1}{8\pi^2 c^3} \left[c^2 \Lambda^2 - r \log\Lambda \right], \\
     I_{20} &= -\frac{\partial I_{10}}{\partial r} \simeq \frac{1}{8\pi^2 c^3} \log\Lambda, \\
     I_{11} &\simeq \frac{1}{8\pi^2\rho} \frac{1}{c^3 c_l (c + c_l)}
          \left[c^2 \Lambda^2 - \frac{2c + c_l}{c + c_l} r \log\Lambda \right] \nonumber \\
               &\qquad- \frac{1}{4 \pi^2 \rho} \frac{1}{c c_l(c+ c_l)^3} \left( \omega^2 - \frac{1}{3} c^2 q^2 \right)  \log\Lambda \\
     I_{21} &= - \frac{\partial I_{11}}{\partial r} \simeq \frac{1}{8\pi^2\rho} \frac{2c + c_l}{c^3 c_l (c + c_l)^2} \log\Lambda, \\
     I_{22} &= - \frac{1}{\rho} \frac{\partial I_{21}}{\partial c_l^2} \simeq \frac{1}{8\pi^2\rho^2} \frac{c^2 + 3 c c_l + c_l}{c^3 c_l^3 (c + c_l)^2} \log\Lambda \;.
\end{aligned}$$
Compared to the classical theory, where the projected phonon propagator depended only on the direction of external momentum, not its magnitude,
and was trivial in the isotropic case,
the evaluation of the integrals in the quantum theory turned out to be quite involved,
even in the case of isotropic elasticity.
The fact that there is no separation into an angle and magnitude dependent contributions
make the inclusion of lattice anisotropy unfeasible.
The non-trivial dependence on the velocities of both critical and elastic modes is yet another consequence of Lorentz symmetry breaking.

### RG flow equations
These results can be used to integrate out a momentum shell $q \in [\Lambda/b, \Lambda]$
with $b > 1$ and $\ell = \log b \ll 1$.
We then rescale momentum and frequencies according to
$$
     \q = \q'/b, \quad \omega = \omega'/ b^z\;.
$$
For now, we let the dynamical exponent $z$ be arbitrary.
The scaling transformation acts on the fields in the form
$$\begin{aligned}
     \vphi(\q, \omega) &= \sqrt{Z_\phi} b^{\frac{d + 3 z}{2}} \vphi'(\q', \omega'),\\
     \u(\q, \omega) &= \sqrt{Z_u} b^{\frac{d + 3 z}{2}} \u'(\q', \omega'),
\end{aligned}$$
where we introduced two wave function renormalizations, $Z_\phi$ and $Z_u$.
The parameters of the action are rescaled according to
$$\begin{aligned}
     c^2 & = c'^2/(Z_\phi b^{(2 z -2)}), \quad
     c_l^2 = c'^2_l/(Z_u b^{(2 z -2)}), \\
     u &= u'/(Z_\phi^2 b^{(3 z-d)}), \quad
     \lambda = \lambda'/(Z_\phi \sqrt{Z_u} b^{(5 z-d-2)/2}), \\
     r&= r'/(Z_\phi b^{2 z}) \;.
\end{aligned}$$
Imposing the RG conditions
$$\begin{aligned}
     G^{-1}(0, \omega)|_{r = 0} = \omega^2, \quad
     D^{-1}(\q, \omega)|_{r = 0} \overset{\q \to 0}{\to} \rho \omega^2,
\end{aligned}$$
we find the flow of the wave function renormalizations
$$\begin{aligned}
     \frac{d \log Z_\phi}{d \ell}
          &=- \frac{1}{\pi^2 \rho} \frac{\lambda^2}{c c_l (c + c_l)^3} \\
     \frac{d \log Z_u}{d \ell} &= 0 \;. \\
\end{aligned}$$
The full set of RG flow equations up to one-loop order is then complete with
$$\begin{aligned}
    \frac{d r}{d\ell}
        &= \bigg(2z
        + \frac{1}{2\pi^2\rho} \frac{3c + c_l}{c^3(c+c_l)^3} \lambda^2
        - \frac{N+2}{2\pi^2} \frac{u}{c^3}\bigg) r, \\
    \frac{d c^2}{d \ell}
        &= \left(2z - 2 - \frac{4}{3\pi^2\rho} \frac{\lambda^2}{cc_l(c+c_l)^3} \right) c^2, \\
    \frac{d c_l^2}{d \ell}
        &= \left(2z - 2 - \frac{N}{4\pi^2\rho} \frac{\lambda^2}{c_l^2c^3}\right)c_l^2, \\
    \frac{d u}{d \ell}
        &= (3z - d)u
        - \frac{(N+8)}{2\pi^2} \frac{u^2}{c^3} \\
        &\qquad\qquad+ \frac{1}{\pi^2\rho} \frac{4 c^2 + 9 c c_l + 3 c_l^2}{c^3 c_l(c+c_l)^3} u \lambda^2
        - \frac{1}{4\pi^2\rho^2} \frac{c^2 + 3cc_l + c_l^2}{c^3c_l^3(c+c_l)^3} \lambda^4, \\
    \frac{d\lambda}{d\ell}
        &= \left(\frac{5z - d - 2}{2}
        + \frac{1}{2\pi^2\rho} \frac{3 c + c_l}{c^3 (c+c_l)^3} \lambda^2
        - \frac{N+2}{2\pi^2} \frac{u}{c^3} \right) \lambda \;.
\end{aligned}$$ {#eq:qccl-rg-flow-dimful}
In contrast to the classical theory, we find a non-trivial RG flow not just for $c_l$ but also for $c$.
The flow of $c$ is caused by the explicit breaking of Lorentz invariance in the elastic coupling term.
Alternatively, we can reformulate the above RG flow as a running dynamical exponent $z$.
If we change the RG condition such that we demand $dc^2/d\ell$ to vanish, while $z$ is allowed to change,
we can derive an RG flow equation for $z$.
The bare value would of course be unity, but with a correction of order $\lambda^2$.
This would be equivalent to changing the RG condition to preserving the $c^2q^2$ term in the action.
We will, however, stick to our original RG condition.

Analogous to [@sec:rg-anisotropic], the above equations can be simplified by introducing dimensionless parameters
$$
    \vr = \frac{c_l}{c}, \qquad
    \tilde{u} = \frac{1}{2\pi^2} \frac{u}{c^3}, \qquad
    \tilde{\lambda}^2 = \frac{\lambda^2}{4\pi^2\rho c_l^2 c^3},
$$
where the new parameter $\vr$ represents the ratio of the velocities of phonons to critical modes.
In this representation, the RG flow is governed by only three equations
$$\begin{aligned}
    \frac{d\vr}{d\ell}
          &= \frac12 \left(\frac{16}{3} \frac{\vr^2}{(1+\vr)^3} - N\vr \right) \tilde{\lambda}^2, \\
    \frac{d\tilde{u}}{d\ell}
          &= \epsilon \tilde{u}
        - (N+8) \tilde{u}^2
        + \frac{12 \vr(2 + \vr)}{(1+\vr)^2} \tilde{u} \tilde{\lambda}^2
        - \frac{4\vr(1 + 3\vr + \vr^2)}{(1+\vr)^3} \tilde{\lambda}^4, \\
    \frac{d\tilde{\lambda}^2}{d\ell}
          &= \epsilon \tilde{\lambda}^2
        - 2(N+2) \tilde{u} \tilde{\lambda}^2
          + \left(N + 4 - \frac{4}{(1+\vr)^2}\right) \tilde{\lambda}^4,
\end{aligned}$$ {#eq:rg-flow-dimensionless}
where we have set $d = 3-\epsilon$.
Remarkably, the so far arbitrary dynamical exponent $z$ drops out of the equations with the above choice of variables,
which means these equations are independent of the above-mentioned change in the RG condition.
In a sense, that makes the chosen dimensionless representation the most natural representation of the RG flow.

<!--One may ask if there is deeper meaning to the fact that
	there is a unique dimensionless choice of variables that is independent of the RG condition.
	However, this has to remain open for future works.-->

Note that from the above RG equations, we can reproduce the isotropic limit
of the equations derived by @BergmanHalperin1976 in [@eq:bergman-halperin-rg-eq-dimless]
by taking the limit $\rho \to 0$ of a vanishing mass density,
which is equivalent to $c_l \to \infty$ or $\vr \to \infty$,
while keeping the dimensionless couplings constant.
Since quantum fluctuations are inherently dynamical, it seems fitting that their effect is connected to the relative velocities, which characterize the dynamics of each mode.
Neglecting phonon dynamics restores the classical equations.
However, we will see that neglecting dynamics is not permissible.

To calculate the critical exponents, we also need to know the RG flow equations for $Z_\phi$ and $r$,
which are in terms of the dimensionless variables
$$\begin{aligned}
     \frac{d \log Z_\phi}{d \ell} & =- \frac{4\vr}{(1 + \vr)^3} \tilde{\lambda}^2 \\
     \frac{d\log r}{d\ell} &= 2z
        - (N+2) \tilde{u}
        + \frac{2\vr^2(3 + \vr)}{(1+\vr)^3} \tilde{\lambda}^2 \;. \\
\end{aligned}$$ {#eq:dimensionless-Z-r-rg-equations}
<!--TODO: $\tilde{r} = r/c^2$-->
Note that $r$ is not dimensionless and the appearance of $z$ in its $\beta$-function is a result of the choice of RG condition.
Had we chosen to keep the gradient term fixed, this would correspond to a reparametrization that effectively scales $r$ with a factor of $c^2$.
This choice will, however, not affect the results, and we set $z = 1$ in the following.

### Fixed points
Compared to the classical case ([@eq:bh-rg-u-lambda-flow]), where at least in the isotropic case the flow of the couplings can be solved independently,
in the equations derived above, the situation is complicated by the dependence on $\vr$ in all terms
that stem from the elastic coupling $\tilde{\lambda}$.
To get a qualitative picture of the flow,
it is instructive to first look at the flow close to the $\tilde{\lambda} = 0$ surface,
where the RG equations reduce to the ones of the $O(N)$ model already known from [@sec:example-phi4]
with an unstable Gaussian (G) and a stable Wilson-Fisher (WF) fixed point.
We may then ask if the system is stable or unstable
with respect to an infinitesimal elastic coupling $\tilde{\lambda}$.
This can be checked by calculating its scaling dimension around $\tilde{\lambda}^2 = 0$ from [@eq:rg-flow-dimensionless],
$$
     \frac{d\log \tilde{\lambda}^2}{d\ell}\Big|_{\tilde{\lambda} = 0}
          = \frac{1}{\tilde{\lambda}^2} \frac{d\tilde{\lambda}^2}{d\ell}\Big|_{\tilde{\lambda} = 0}
          = \epsilon - 2(N+2) \tilde{u}.
$$
The elastic coupling is marginally relevant (positive scaling dimension of order $\epsilon$),
if the right-hand side is larger than zero.
We show that a positive scaling dimension of $\tilde{\lambda}^2$ coincides with the criterion given in [@eq:quantum-criterion], $\alpha_q > 0$.
The correlation length exponent of any fixed point on the $\tilde{\lambda}^2 = 0$ surface is given by
$$
     1/\nu = \frac{d\log r}{d\ell}|_{\tilde{\lambda} = 0} = 2 - (N+2) \tilde{u}^* \;.
$$
Assuming hyperscaling, the specific heat exponent is then
$$\begin{aligned}
     \alpha_q|_{\tilde{\lambda}^2 = 0} = \frac{\epsilon}{2} - (N+2) \tilde{u}^* \;.
\end{aligned}$$
Therefore, positive $\alpha_q$ corresponds to a flow away from the $\tilde{\lambda}^2 = 0$ surface.
Remembering the values for G and WF fixed points from [@sec:example-phi4],
we see that for $\epsilon > 0$ at G this condition is always fulfilled,
thus, the elastic coupling is relevant,
and at WF it is relevant for $N < 4$ and irrelevant for $N > 4$.

<!--TODO: more structure to the different cases-->
For finite elastic coupling $\tilde{\lambda} \neq 0$, we first consider the flow of the velocity ratio $\vr$.
Physically, its bare value $\vr_0$ should always be positive.
Then for $N \geq 1$ the RG flow of $\vr$ [@eq:rg-flow-dimensionless] is always negative,
only stopping for $\vr = 0$.
It follows that $c_l$ decreases faster than $c$ under RG.

Interestingly, if we allow for a moment for $N$ to be something else than a positive integer
[@eq:rg-flow-dimensionless] has a fixed point at a finite $\vr$ if $N \leq \frac{64}{81} \approx 0.79$.
This is significant in that the absence of a fixed point where both $\vr$ and $\lambda$ remain finite
seems to be, in some sense, incidental.
There is no obvious reason why in a theory that has analogs to the velocities $c$ and $c_l$,
but with slightly different combinatorics or differently formed integrals,
there should not be non-trivial fixed points.
However, in the case of the $O(N)$ model<!-- as well as in the theory considered in [@sec:ferroelectric-qc],
which includes long-range dipolar interactions,--> only the trivial fixed point exists.

We conclude that a true fixed point at finite elastic coupling can only exist in the limit $\vr \to 0$.
Formally, the RG flow equations have two additional solutions
with a finite value for the dimensionless elastic coupling $\tilde{\lambda}^2$,
corresponding to fixed points G${}^*$ and WF${}^*$, see [@tbl:qccl-fixed-points].
However, only one of them is positioned at a real value of $\tilde{\lambda}$;
which one depends on the sign of $\epsilon$.
<!--TODO: rephrase this part, maybe make bullet point list of cases.-->
Above the critical dimension ($\epsilon < 0$), there is a modified Gaussian fixed point G${}^*$ on the $\tilde{u} = 0$ axis.
Below the critical dimension ($\epsilon > 0$) there is a modified Wilson-Fisher fixed point WF${}^*$,
with finite values for $\tilde{u}$ and $\tilde{\lambda}^2$.

Since these new fixed points exist only in the limit $\vr \to 0$, we can see from [@eq:dimensionless-Z-r-rg-equations]
that all contributions from elastic coupling to the flow of $Z_\phi$ and $\r$ vanish.
Thus, G${}^*$ and WF${}^*$ will have the identical critical exponents to their counterparts G and WF.
<!--There is still no anomalous dimension at one-loop order, even though there is a non-trivial $Z$-fractor renormalization.-->
However, as we see later, the new fixed points are characterized
by a renormalized dynamical exponent of the phonon.


  Fixed point                        $\vr$                     $\tilde{u}$               $\tilde{\lambda}^2$                           $z_u$                   $\frac{d\log\tilde{\lambda}^2}{d\ell}|_{\tilde{\lambda} = \tilde{\lambda}^*}$
  --------------------------- ------------------- ------------------------------- ---------------------------------------- ---------------------------------- -------------------------------------------------------------------------------
  G                            $\mathbb{R}_{>0}$                 0                                   0                                     1                             $\epsilon$
  WF $(\epsilon >0)$           $\mathbb{R}_{>0}$   $\frac{\epsilon}{N+8}$                            0                                    $1$                    $\frac{4-N}{N+8}\epsilon$
  G$^* (\epsilon < 0)$                 0                         0                     $-\frac{\epsilon}{N}$                   $1 - \frac{1}{2}\epsilon$
  WF$^* (\epsilon >0, N>4)$            0           $\frac{\epsilon}{N+8}$          ${\frac{N-4}{N(N+8)}}\epsilon$           $1 - \frac{4-N}{2(N+8)}\epsilon$

  Table: Fixed points of the $O(N)$ model coupled to an isotropic elastic medium, with values of the dimensionless couplings,
  the renormalized dynamical exponent of the phonons $z_u$ and the scaling dimension of the dimensionless elastic coupling $\tilde{\lambda}$. {#tbl:qccl-fixed-points}

The stability of a given fixed point and the direction of the RG flow within the $(\tilde{u}, \tilde{\lambda}^2)$ plane around it are determined by the matrix
$$
     \frac{d}{d\ell} \begin{pmatrix}
          \delta\tilde{u} \\
          \delta\tilde{\lambda}^2
     \end{pmatrix}_{\vr \to 0} = \begin{pmatrix}
          \epsilon - 2(N+8) \tilde{u}^* & 0  \\
         -2(N+2) (\tilde{\lambda}^*)^2 & \epsilon + 2N (\tilde{\lambda}^*)^2 - 2(N+2) \tilde{u}^*
     \end{pmatrix} \begin{pmatrix}
          \delta\tilde{u} \\
          \delta\tilde{\lambda}^2
     \end{pmatrix}.
$$
For $\epsilon > 0$, there are two scenarios for the RG flow corresponding to positive and negative $\alpha_q$.
For $N < 4$, we have a positive $\alpha_{q,\mathrm{WF}}$, leading to relevant elastic coupling as expected.
The RG flow for this case in the small $\vr$ limit is shown in [@fig:rg_flow_N_below_4].
There is no stable fixed point, and instead we get runaway flow in $\tilde{\lambda}$.
We will talk about the meaning of runaway flow later on.

![RG flow for $\epsilon > 0$ and $1\leq N < 4$ in the $\vr \ll 1$ limit. The G and WF fixed points are unstable
  with respect to the dimensionless elastic coupling $\tilde{\lambda}^2$ resulting in runaway flow.](figures/qccl_figures/rg_flow_below_crit_dim_pos_alpha.pdf){#fig:rg_flow_N_below_4 width=60%}

For $N > 4$, where $\alpha_{q,\mathrm{WF}}$ is negative, the WF fixed point is stable.
The additional fixed point WF$^*$ is present in the $\vr \to 0$ limit, which is repulsive along the $\tilde{\lambda}^2$ axis.
The parameter space is split into a region of flow into WF and a region above a critical $\tilde{u}$-dependent threshold value of $\tilde{\lambda}^2$ where there is runaway flow again,
as can be seen in [@fig:rg_flow_N_above_4].
The separatrix between the two regions goes through the WF${}^*$ fixed point.

Lifting the $\vr \to 0$ restriction, we find that
in the three dimensional parameter space spanned by $\vr$, $\tilde{u}$ and $\tilde{\lambda}^2$,
the separatrix is a sheet the form of which can be found numerically.
It is shown in [@fig:separatrix-finite-vr].

![RG flow for $\epsilon > 0$ and $N > 4$ in the $\vr \ll 1$ limit. G is unstable, while WF is stable. The additional fixed point WF$^*$ is repulsive
  with respect to the dimensionless elastic coupling $\tilde{\lambda}^2$ leading to runaway flow for sufficiently large elastic coupling, and flow towards WF otherwise.](figures/qccl_figures/rg_flow_below_crit_dim_neg_alpha.pdf){#fig:rg_flow_N_above_4 width=60%}

<!--TODO: figure size should match font sizes-->

![Separatrix in $(\vr, \tilde{u}, \tilde{\lambda}^2)$ space for $\epsilon > 0$ and $N > 4$. Since G and WF are fixed points for every value of $\vr$ they are represented as lines in the $\tilde{\lambda} = 0$ plane.
  For initial values with $\tilde{\lambda}$ lower than the separatrix the flow is towards WF, above it is towards strong coupling.
  For initial values on the separatrix the flow stays on the separatrix and approaches WF${}^*$.](figures/qccl_separatrix_finite_vr.pdf){#fig:separatrix-finite-vr width=60%}

Above the upper critical dimension, $\epsilon < 0$, G is stable and G${}^*$ is present and repulsive.
Thus, the system is still unstable if elastic coupling is strong enough.
The flow in the small $\vr$ limit is shown in [@fig:rg_flow_N_below_4_3p01].

![RG flow above the upper critical dimension ($\epsilon < 0$) for $\vr \ll 1$ representative for all values $N \geq 1$.
The self-interaction $\tilde{u}$ is irrelevant and G is stable with respect to $\tilde{\lambda}^2$.
Still, the flow is towards strong coupling if the elastic coupling $\tilde{\lambda}^2$ exceeds a threshold value,
with a separatrix extending from the repulsive fixed point G$^*$.](figures/qccl_figures/rg_flow_above_crit_dim.pdf){#fig:rg_flow_N_below_4_3p01 width=60%}

To investigate the meaning of the instability that was encountered
for $\epsilon > 0$ and $N < 4$ already at infinitesimal elastic coupling
and in the other cases above some threshold value,
an example of a numerically determined solution is shown in [@fig:numerical_example].
In the RG flow diagrams, the instability manifests as a diverging dimensionless coupling $\tilde{\lambda}$.
A diverging $\tilde{\lambda}$ means that in terms of the dimensionful parameters $\lambda$, $c$, and $c_l$
either $\lambda$ diverges or at least one of the velocities vanishes.
Since we have already established the $\vr \to 0$ limit, it would be $c_l$ that vanishes.
It turns out that, as shown in the scenario of runaway flow, both $\lambda$ and $c_l$ decrease.
Since the flow in $c_l$ is driven by the elastic coupling at large enough initial coupling $\lambda_0$,
$c_l^2$ decreases faster than $\lambda^2$ and vanishes at a finite RG scale.
If the initial $\lambda$ is small enough, then the elastic coupling vanishes asymptotically,
but fast enough such that the flow of $c_l$ tends to a finite value.

![RG flow of the dimensionful parameters $c_l$ and $\lambda$ as well as the dimensionless variable $\tilde{\lambda}$
for $\epsilon=0.01$ and $N=5$ using initial values $c_0=1$, $c_{0,l}=0.1$, $u_0 = 0.5$,
and (b) $\lambda_0 = 0.015$ above the separatrix leading to runaway flow and a vanishing phonon velocity,
(c) $\lambda_0 = 0.009$ below the separatrix, and the flow is towards the WF fixed point with $c_l$ saturating at a finite value.](figures/qccl_figures/rg_numerics_instability.pdf){#fig:numerical_example width=65%}

An interesting case happens at the boundary between the region of runaway flow and the basin of attraction of the WF fixed point.
If initial values are on or sufficiently close to the separatrix shown in [@fig:separatrix-finite-vr], the flow is towards the WF${}^*$ fixed point.
The elastic coupling $\tilde{\lambda}^2$ then tends to a constant value $\tilde{\lambda}_{\mathrm{WF}^*}^2$.
Consequently, according to [@eq:qccl-rg-flow-dimful] while the RG flow is approaching WF${}^*$ the phonon velocity $c_l$ vanishes asymptotically with a power law of $b$
$$
     c_l(\ell) \sim e^{- \frac{N \tilde{\lambda}_{\mathrm{WF}^*}^2}{2} \ell} = b^{-\frac{4-N}{2(N+8)}\epsilon} \;.
$$
This can be seen as a modification of the phonon dynamical exponent, which is usually fixed by the dispersion relation $\omega = c_l q$.
The relation between correlation time and correlation length is then $\tau \propto c_l^{-1}(\xi) \xi = \xi^{z_u}$.
The dynamical exponent of the phonon $z_u = 1 + \delta z$ is thus modified by the correction from the scaling of the sound velocity
$$
     \delta z = \frac{4-N}{2(N+8)}\epsilon = \alpha_\mathrm{WF} \;.
$$
An example of the power law behavior in $c_l$ can be seen in [@fig:regimes] in the region of influence of WF${}^*$.

![RG flow in the domain of influence of the different fixed points, numerically calculated with $\epsilon=0.01$ and $N=5$.
Initial values of the parameters are chosen just below the separatrix, with $c_0=1$, $c_{l,0}=0.3$, $u_0 = 0.1$, and $\lambda_0 \approx0.0163$.
The flow is shown of (c) $c_l$, (d) $u$, (e) $\lambda$, and (f) $\tilde{\lambda}^2$ as a function of the RG scale $\ell$.
The shaded regions indicate the range of scale where the RG flow is governed by a specific fixed point with crossovers in between them.
Initially, the flow is influenced by G. There is a range where the flow is dominated by WF$^*$
leading to a power-law dependence of the phonon velocity shown in (b) with the exponent $\delta z = \frac12 \frac{N-4}{N+8} \epsilon \approx 3.846 \times10^{-4}$.
Eventually, the flow is governed by the WF.](figures/qccl_figures/rg_numerics_three_fixed_points.pdf){#fig:regimes width=65%}

An equivalent scenario plays out above the upper critical dimension
if the system's initial values lie on the separatrix where the flow is towards the G${}^*$ fixed point.
Each of the new fixed points is thus characterized by a modified dynamical exponent, which is listed in [@tbl:qccl-fixed-points].
In any case, the renormalization of the dynamical exponent $\delta z$ is given by the $\alpha_q$ exponent of the corresponding stable fixed point.
The connection between the dynamical and specific heat exponent
can be understood in terms of the perturbative argument brought forth in [@sec:thermodynamics-compressible-lattice]
that the bulk modulus and thus the phonon velocity receive a correction that is proportional to the specific heat
$$
     \delta c_l^2 \propto \delta K \propto \frac{\partial \F}{\partial \strain^2} \propto \lambda^2 \left\langle \phi^2 \phi^2 \right\rangle \propto r^{-\alpha_q} \;.
$$
Put in terms of the correction length, the connection is
$$
     \delta c_l \propto \xi^{-\frac{\alpha_q}{2\nu}}
$$
So we should expect the correction to the dynamical exponent to be $\alpha_q/2\nu$,
but since we only work in first order in $\epsilon$ and both $\alpha_\mathrm{G}$ and $\alpha_\mathrm{WF}$ are linear in $\epsilon$
our RG analysis is not sensitive to this factor.
<!--TODO: something is wrong with this argument-->

### RG flow at the upper critical dimension
As we have seen in [@sec:example-phi4] the corrections to scaling exponents at finite $\epsilon$
translate into logarithmic corrections at the upper critical dimension.
Additionally, the $\epsilon = 0$ sometimes allows for analytic solutions of the RG flow equations,
which can be interpreted more directly than the numerical examples we have seen so far.

The RG flow is still complicated by the flowing velocity ratio $\vr$.
However, in the limit of small $\vr$, the equations simplify to
$$\begin{aligned}
    \frac{d\tilde{u}}{d\ell} &\approx -\frac{(N+8) }{2\pi^2} \tilde{u}^2, \\
    \frac{d\tilde{\lambda}^2}{d\ell} &\approx -\frac{(N+2)}{\pi^2} \tilde{u}\tilde{\lambda}^2 + \frac{N}{2\pi^2} \tilde{\lambda}^4.
\end{aligned}$$
Notably, the RG flow of $\tilde{u}$ is now decoupled from the elastic coupling $\tilde{\lambda}^2$.
The solution is equivalent to the one we saw in [@sec:example-phi4]
$$
     \tilde{u}(\ell) = \frac{\tilde{u}_0}{(N+8)\tilde{u}_0 \ell + 1} \;,
$$ {#eq:u-solution-logarithmic}
where $\tilde{u}_0$ is the bare value, $\tilde{u}(0) = \tilde{u}_0$.
We may redefine the RG scale with a linear transformation
$$
     \tilde{\ell} = (N+8) \tilde{u}_0 \ell + 1 \;.
$$
Thus, we conclude that $\tilde{u} \sim \tilde{\ell}^{-1} \sim (\log b)^{-1}$ is marginally irrelevant.

At $\tilde{u}_0 = 0$ one finds a that $\tilde{\lambda}^2$ flow as
$$
     \tilde{\lambda}^2(\ell) = \frac{\tilde{\lambda}_0^2}{1 - N \tilde{\lambda}_0^2 \ell} \;.
$$
The above solution diverges at a finite RG scale $\ell^* = (\tilde{\lambda}^2_0 N)^{-1}$,
indicating a vanishing phonon velocity $c_l$.

For $\tilde{u}_0 \neq 0$ we may still find an analytic solution,
by plugging in the solution [@eq:u-solution-logarithmic].
The resulting first-order equation for $\tilde{\lambda}^2$ is solved by
$$
    \tilde{\lambda}^2(\ell) = \begin{dcases}
        \frac{\frac{N-4}{N} \tilde{u}_0}{
            \left(\frac{N-4}{N} \frac{\tilde{u}_0}{\tilde{\lambda}_0^2} - 1\right)
            \tilde{\ell}^{\frac{2 (N+2)}{N+8}}
            + \tilde{\ell}
        } & \text{for}~N \neq 4 \\
        \frac{3 \tilde{u}_0 \tilde{\lambda}_0^2}{\tilde{\ell} \left(3 \tilde{u}_0-\tilde{\lambda}_0^2
           \log \tilde{\ell}\right)} & \text{for}~N = 4 \;.
    \end{dcases}
$$
The behavior is quite similar to the finite $\epsilon$ case:
For $N \leq 4$, $\tilde{\lambda}^2$ is marginally relevant and diverges at a finite $\ell$.
For $N > 4$, the divergent behavior is only observed for sufficiently strong initial elastic coupling,
where the criterion can be read off the above solution
$$
     \tilde{\lambda}_0^2 > \frac{N-4}{N} \tilde{u}_0 \;.
$$
The separatrix seen earlier in the $\epsilon>0$ and $N > 4$ case thus survives the $\epsilon \to 0$ limit as shown in [@fig:rg_flow_N_above_4_at_critical_dimension].
Note that at finite $\vr$ the separatrix will be modified, analogous to the finite $\epsilon$ case.

The renormalization of the dynamical exponent also becomes a logarithmic correction at the upper critical dimension.
If the initial couplings are on the separatrix,
then $c_l$ vanishes logarithmically
$$
     c_l \sim (\log b)^{-\frac{N-4}{2(N+8)}} \sim \left(\log \frac{\xi}{\xi_0}\right)^{-\frac{N-4}{2(N+8)}} \;,
$$
see [@fig:rg_numerics_at_crit_dim].
Thus, there is a logarithmic correction to the dynamical exponent,
with the correlation time depending on the correlation length like
$\tau \sim \xi^{z}(\log \xi/\xi_0)^{-\hat{z}}$, where $\hat{z} = \frac{N-4}{2(N+8)}$.

![RG flow at the upper critical dimension $\epsilon = 0$ for $\vr \ll 1$ and $N>4$.
  There exists a separatrix below which the flow is towards the Gaussian fixed point.
  Above the separatrix the flow is towards strong coupling.](figures/qccl_figures/rg_flow_at_crit_dim.pdf){#fig:rg_flow_N_above_4_at_critical_dimension width=60%}

![RG flow at the upper critical dimension $\epsilon = 0$ for $N=5$.
  with the starting values $c_0=1$, $c_{l,0}=0.1$, $u_0 = 0.1$, and varying elastic couplings
  (c) $\lambda_0 = 0.006$, (d) $\lambda_0 \approx 0.0045$, and (e) $\lambda_0 = 0.003$
  located above, on, and below the separatrix, respectively.
  Shown are the flow in $c_l$,  $\lambda$, and $\tilde{\lambda}^2$ in each case.
  Above the separatrix (c) the phonon velocity vanishes at a finite RG scale.
  On the separatrix (d) the phonon velocity $c_l \sim \ell^{-\hat{z}}$ vanishes
  logarithmically with exponent $\hat{z} = \frac{N-4}{2(N+8)} = 0.03846..$, as illustrated in panel (b).
  Below the separatrix (e) $c_l$ tends to a finite value.](figures/qccl_figures/rg_numerics_at_crit_dim.pdf){#fig:rg_numerics_at_crit_dim width=65%}


## Microscopic and macroscopic instability of the crystal lattice {#sec:crystal-stability}

So far, we have discussed the RG flow of the parameters that govern the microscopic fluctuations
of both order parameter field $\vphi$ and the displacement field $\u$.
However, we still need to connect this to the macroscopic, observable, critical behaviour of the system.

From the previous section, we know that,
depending on the flavor number $N$ and the initial values of the parameters,
the flow can be either towards strong coupling $\tilde{\lambda}^2 \to \infty$,
towards weak coupling $\tilde{\lambda}^2 \to 0$ or, as an edge case,
if the coupling is exactly on the separatrix that exists for $N > 4$,
towards a finite fixed point value of $\tilde{\lambda}^2$.

In any case, the renormalization of the elastic constants, and therefore the fate of the crystal lattice,
is determined by the equation
$$
    \frac{d c_l^2}{d \ell}
        = - N \tilde{\lambda}^2 c_l^2 \;.
$$
As we have observed before, the right-hand side of this equation is always negative,
and the flow is always to smaller values.

If $\tilde{\lambda}^2$ diverges, the flow accelerates until $c_l$ vanishes at a finite RG scale.
Note that a diverging dimensionless coupling $\tilde{\lambda}$
this does not necessarily imply that the dimensionful elastic coupling $\lambda$ becomes large,
but rather that the longitudinal phonon velocity $c_l$ becomes small.
In other words, in an absolute sense, the interaction between lattice degrees of freedom does not become stronger,
but the lattice becomes softer, and therefore responds more strongly to the forces exerted on it.

With the phonon velocity $c_l$ vanishing,
the bulk crystal becomes unstable against longitudinal fluctuations,
which results in a phase transition of the lattice.
Since we are assuming an isotropic medium
and therefore the phonon velocity vanishes in all directions simultaneously
this transition would be isostructural,
meaning that on both sides of the transition the crystal symmetry is the same.
Isostructural transitions are generically first-order
and are associated with a jump in the lattice constant,
except for special points that require fine-tuning.
The nature of such transitions was discussed in detail by @Cowley_1976.

However, we may ask if this microscopic instability is ever reached.
At finite phonon velocity, the system is microscopically stable.
Microscopic stability is, however, not the same as macroscopic stability.
Even though in a truly infinite system all modes are stable at finite phonon velocity,
in reality, crystals are finite and have collective modes at a scale of the crystal size
that are not captured by the usual phonon picture.
The exact nature of these modes depends on geometry and boundary conditions.

In case of free boundary conditions, where the surface elements are allowed to adjust to applied forces,
one generally finds that some of the macroscopic modes become unstable when one of the moduli vanishes.
Therefore, the macroscopic stability of the crystal is not determined by the phonon velocities,
but by the elastic moduli, in the isotropic case only $K$ and $\mu$.
They are connected to the microscopic velocities via [@eq:isotropic-sound-velocities].
Since the transversal phonons do not couple to the order parameter field,
the transversal phonon velocity is not renormalized,
nor is the shear modulus.
Solving for $K$ yields
$$\begin{aligned}
     K(\ell) = \rho \left(c_l^2(\ell) - \frac43 c_t^2 \right).
\end{aligned}$$
Thus $K$ vanishes once $c_l$ reaches a threshold value given by $c_{l,\mathrm{cr}}^2 = 4\mu/3\rho$.
This would, analogous to the microscopic instability, trigger a first-order isostructural transition.

On the other extreme, we may apply pinned boundary conditions,
holding every surface element at a fixed position,
such as suggested by @BergmanHalperin1976 for the classical equivalent.
The pinned boundary stabilizes the crystal against the macroscopic instability.
In this case, we expect the critical behaviour to be determined by the microscopic degrees of freedom.

One may ask if pinning every single point on the surface is truly necessary to avoid the $K = 0$ instability,
since this is experimentally unfeasible and thus is more a thought experiment than an actual one.
The answer to this question is mostly unanswered and will depend on geometry.
For simple geometries like a cube, one can show that fixing two faces is enough to avoid unstable modes,
even at vanishing bulk modulus.
<!--TODO: this should be substantiated-->

Since in any scenario, the sound velocity is lowered close to the transition,
the discussion of the macroscopic instability also applies there.
If the flow is towards weak coupling $\tilde{\lambda}^2 \to 0$.
The phonon velocity is still renormalized, but tends to a finite value.
There is no microscopic instability since all phonon velocities remain finite.
However, if the phonon velocity is lowered below the threshold value,
the macroscopic instability may still be reached.

In the special case of flow on the separatrix towards
the finite $\tilde{\lambda}^2$ fixed points G$^*$ or WF$^*$, which is possible for $N > 4$,
the value that $c_l$ tends asymptotically to $0$.
This case is similar to the classical theory ([@sec:rg-anisotropic]) in the $N < 4$ case,
At any finite RG scale, the value bulk system remains microscopically stable,
but the system is guaranteed to encounter the macroscopic instability if boundary conditions allow it.
However, contrary to the classical phase transition, where one finds Fisher-renormalized exponent,
for the quantum transition, the exponents are Wilson-Fisher-type
except for the dynamical exponent for the phonon $z_u$,
which is renormalized as the phonon velocity vanishes as a power law
$$
     c_l \sim \xi^{-\delta z} \;,
$$ {#eq:phonon-velocity-power-law}
where $z_u = 1 + \delta z$.

The case $\epsilon = 0$ is quite similar, except that here the corrections are logarithmic.
For $N < 4$, the flow is towards strong coupling with logarithmically diverging $\tilde{\lambda}^2$.
The microscopic instability is still present, but at an exponentially large RG scale.
For $N > 4$, it again depends on the initial values of the parameters.
Flow is only towards strong coupling for sufficiently large values of $\tilde{\lambda}^2$.
For initial couplings on the separatrix in [@fig:rg_flow_N_above_4_at_critical_dimension]
the $\tilde{\lambda}^2$ logarithmically vanishes according to
$$
     \tilde{\lambda}^2(\ell) \approx \frac{2\pi^2(N-4)}{N(N+8)} \frac{1}{\ell}.
$$
and so does the phonon velocity
$$
     c_l \sim \left(\log \frac{\xi}{\xi_0}\right)^{- \frac{N-4}{2(N+8)}}
$$
as a function of $\xi = \xi_0 e^\ell$, resulting in a logarithmic correction to the phonon dynamical exponent.
If the initial elastic coupling is small, then $\tilde{\lambda}^2$ vanishes fast enough such that $c_l^2$
tends towards a finite value.
The argument of the macroscopic instability still applies in all cases
where $c_l$ is renormalized below the threshold value.

<!--
   -Ballon diagram generates an internal hydrostatic pressure
   -$$
   -     \diagramStressLBallon = - \lambda I_1 = \frac{1}{8\pi^2} \lambda r \log\Lambda
   -$$
   -$$
   -     \frac{d\sigma}{d\ell} = \left(2-\frac\epsilon2\right) \sigma - \frac{1}{8\pi^2} \lambda r
   -$$
   -
   -The $\vphi$ degrees of freedom also generate an internal hydrostatic pressure on the bulk strain.
   -This pressure is proportional to the closed loop of the $\vphi$ propagator.
   -The response of the system also depends on the boundary conditions.
   -For pinned boundary conditions, this internal pressure is compensated
   -by the external forces imposing the boundary conditions.
   -
   -TODO: understand expansivity and role of ballon term, read/skim Zhu2003, Garst2005
   -
   -In the case of free boundary conditions at constant $P$,
   -the macroscopic bulk strain $E$ will respond to the internal pressure.
   -In this manner, the critical $\vphi$ degrees of freedom cause a non-analytic dependence
   -of the expansivity $E(r)$ on the tuning parameter $r$.
   -This results in a bulk thermal expansion $\partial_r E$ with characteristic quantum critical signatures.
   -However, if the bulk modulus becomes small and the system is close to the isostructural instability,
   -Hooke's law will break down and the elastic response will be non-linear.
   -->

In conclusion, we find the critical behavior near the quantum critical point to be quite different from the classical transition.
In contrast to the finite temperature transition, the zero temperature transition does not show Fisher-renormalization, but instead is microscopically unstable for $\alpha_q > 0$.
In the inverse case $\alpha_q < 0$, we find that for small coupling, Wilson-Fisher physics is restored, analogous to the classical case,
while for not too small coupling we predict a microscopic instability, or with coupling at the threshold between the two cases, a renormalized dynamical exponent.
