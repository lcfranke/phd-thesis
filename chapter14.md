# Ferroelectric quantum criticality in an elastic medium {#sec:ferroelectric-qc}

Ferroelectric transitions are of fundamental interest
when it comes to questions of lattice effects on phase transitions
because it is itself a kind of structural transition in the class of ferrodistortive transitions.
The ferroelectric order is essentially a frozen optical phonon, which induces a net polarization.
Of course the condensing optical phonon branches couple to the acoustic phonons in ways dictated by the lattice symmetry.
The form of this coupling can be derived by continuing the expansion in [@eq:potential-expansion-quadratic] to the quartic level,
keeping only terms that are relevant in the RG sense.
The anharmonic coupling at the cubic level then represents the acoustic-optical phonon interaction
and at the quartic level a self-interaction of the optical phonon.

<!--TODO: cite Rechester and Larkin-Khmelnitskii paper-->
In ferroelectrics that are also piezoelectric, the leading coupling is linear, and as a result, the transition is dominated by critical elasticity [@Levanyuk_1970;@Villain_1970].
If on the other hand, piezoelectricity is forbidden by symmetry the leading coupling is quadratic.
An interesting set of materials where quadratic coupling dominates is the quantum paraelectrics,
such as \ch{SrTiO_3} and \ch{KTa0_3} [@Rowley_2014],
where ferroelectric order is suppressed by quantum fluctuations at low temperatures,
but may be driven across a ferroelectric quantum critical point using pressure [@Coak_2020].
They show an interesting temperature dependence that shows signatures of coupling to acoustic phonon in the low-temperature regime [@Rowley_2014;@Coak_2020;@KhmelnitskiiShneerson1971].
<!--The physics of the ferroelectric quantum critical point is an active field of research with many open questions.-->
<!--For example the role of flexoelectricity [@] is still a topic of investigation.-->
<!--TODO: flexoelectricity-->

An important ingredient for describing ferroelectric criticality
is the inclusion of long-range dipolar interaction.
It turns out that this significantly changes the critical behavior of the quantum $O(N)$ model.
@KhmelnitskiiShneerson1973 first did this calculation for an $O(3)$ model with dipolar interaction in $3+1$ dimensions.
They show that dipolar interaction changes the universality class of the transition
from Wilson-Fisher (WF) to what we will refer to as Khmel'nitskii-Shneerson (KS) universality class.
They also show that with the inclusion of dipolar interaction, cubic anisotropy becomes relevant,
indicating an instability, where the effective quartic self-interaction vanishes, leading to a first-order transition.

Besides dipolar interaction, there is an important difference to the generic $O(N)$ model analyzed in [@sec:quantum-criticality-compressible-lattice]
in that the order parameter,
representing an optical phonon is now a real space vector
and is therefore bound to transform the same as the displacement field $\u$ under rotations.
This allows for an isotropic coupling to shear strain,
which leads to a renormalization of the transversal acoustic phonon velocity, not just the longitudinal one.
This has important consequences for the critical behavior,
since not only the bulk modulus is renormalized, but the shear modulus as well.
In both the classical and quantum phase transition,
we encounter a new type of instability,
where the RG flow is towards a vanishing shear modulus.

<!--TODO: separate introduction to topic from structure of chapter paragraph-->

In this chapter, [@sec:phi4-dipolar] covers the work by @KhmelnitskiiShneerson1973 on the criticality with dipolar interaction.
After that, we move on to our own calculations.
The RG flow of the isotropic ferroelectric with quadratic lattice coupling is derived in [@sec:rg-isotropic-ferroelectric],
which combines KS physics with the insights we gained in [@sec:quantum-criticality-on-a-compressible-lattice].
We then take the classical limit and analyze the resulting RG equations in [@sec:classical-ferroelectric].
Finally, the instabilities found in the RG equations of the quantum transition are analyzed in [@sec:quantum-ferroelectric].
The contents of [@sec:rg-isotropic-ferroelectric], [@sec:classical-ferroelectric] and [@sec:quantum-ferroelectric]
are original to this thesis, they have not been published yet.


## Quantum criticality in the presence of dipolar interaction {#sec:phi4-dipolar}

If the order parameter field $\vphi$ represents a degree of freedom that is associated with a dipole moment,
such is the case in ferroelectrics or ferromagnets,
there is a long-range dipole-dipole interaction between $\vphi$ at different points.
This gives a contribution to the action that is in the isotropic case of the form
$$
    \mathcal{S}_\mathrm{dipolar} = s \int_q \frac{(q\cdot\vphi)^2}{q^2} \;.
$$
The above expression contains the scalar product between the reciprocal space vector $\q$ and the order parameter $\vphi$,
which is of course only meaningful if the flavor number is equal to the dimension $N = d$.

As a first step, we want to know what the effect of this term is in isolation,
postponing the discussion of elastic coupling to [@sec:rg-isotropic-ferroelectric].
We will also discuss how it changes the effect of cubic anisotropy.
<!--TODO: explain why-->
To not repeat ourselves too much we will include cubic anisotropy from the start,
see [@sec:cubic-fixed-point], obtaining the action
$$\begin{aligned}
    \mathcal{S} = \int_{\q,\omega} &\frac12 \vphi_{\q}^T \left(\omega^2 + c^2q^2 + r + s \hat{q}\hat{q}^T\right)\vphi_{-\q} \\
		&+ \int_{\q,\omega} \int_{\q',\omega'} \int_{\q'',\omega''} V_{ijkl} \phi_{i,\q} \phi_{j,\q'} \phi_{k,\q''} \phi_{l,-\q-\q'-\q''} \;,
\end{aligned}$$
where $\hat{q}_i = q_i/q$ is the unit vector in $\q$ direction and the quadratic interaction is given by the tensor
$$
    V_{ijkl} = u \delta_{ij}\delta_{kl} + v g_{ijkl} \;.
$$
At the Gaussian level, the dipolar term splits the $d$ modes of $\vphi$
into $d-1$ transversal modes ($\q\cdot\vphi = 0$) and one longitudinal mode ($\q\cdot\vphi \neq 0$).
The longitudinal mode is the only one that sees the dipolar interaction
in the form of a shifted gap $r_l = r + s$, while the transversal modes remain unchanged $r_t = r$.
In general, the bare propagator is given by [@Roussev_2003]
<!--TODO: citation should be Bruce Aharnoy-->
$$
    G_{ij}^{(0)}(\q, \omega)
        = \frac{1}{\omega^2 + c^2q^2 + r} \left(
            \delta_{ij} - \hat{q}_i \hat{q}_j \frac{s}{\omega^2 + c^2q^2 + r + s}
        \right)
$$
However, as the system approaches criticality the contribution of $\omega$, $q$, and $r$
will become negligible compared to the strength of dipolar interaction $s$.
Assuming $s$ is positive the longitudinal mode will be stabilized by dipolar interaction,
so only the transversal modes become critical as $r$ vanishes.
Therefore we consider the Green's function only for the transversal modes
$$
    G^{(0)}_{ij}(\q, \omega) \approx \frac{\delta_{ij} - \hat{q}_i \hat{q}_j}{\omega^2 + c^2q^2 + r} \;.
$$ {#eq:transversal-propagator}
We can now essentially repeat the RG analysis we made in [@sec:cubic-fixed-point] with this modified propagator.
We will need the following identities to solve the angle-dependent integrals
$$\begin{aligned}
    \int_{\hat{q}} \hat{q}_i \hat{q}_j &= \frac{S_d}{d} \delta_{ij} \\
    \int_{\hat{q}} \hat{q}_i \hat{q}_j \hat{q}_k \hat{q}_l
		&= \frac{S_d}{d(d+2)} (\delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}) \;.
\end{aligned}$$ {#eq:angle-integrals}
Using these relations we calculate the one-loop self-energy correction.
The rest of the calculation is simply about contracting the interaction tensors and projectors carefully.
We obtain
$$\begin{aligned}
    \diagramPhiSelfEnergyV
        &= \diagramPhiSelfEnergyVTadpole
        ~+~ \diagramPhiSelfEnergyVRainbow \\
    \Sigma^\mathrm{(1L)}_{ij} &= 2 (2V_{ijkl} + 4V_{iklj})\int_q G_{kl} \\
        &= 4 I_1 \int_{\hat{q}}\big[(u\delta_{ij}\delta_{kl} + vg_{ijkl})(\delta_{kl} - \hat{q}_k \hat{q}_l) + 2(u\delta_{ik}\delta_{jl} + vg_{iklj})(\delta_{kl} - \hat{q}_k \hat{q}_l) \big] \\
        &= 4 I_1 \Big[u\delta_{ij}(d-1) + v\delta_{ij} - \frac1d vg_{ijkl}\delta_{kl} \\
			&\qquad\quad+ 2\left(u\delta_{ij} + v\delta_{ij} - \frac1d u\delta_{ij} - \frac1d vg_{iklj}\delta_{kl}\right)\Big] \\
        &= 4 I_1 \left[\left(d+1-\frac2d\right)u + \left(3 - \frac3d\right)v\right] \delta_{ij} \;,
\end{aligned}$$
where the integral $I_n$ is known from [@eq:integral-n-definition].
<!--
   -We can already see that compared to result in [@sec:cubic-fixed-point]
   -the insertion of the transversal projector results in a change of factors, which here depend on dimension.
   -->
Similarly, we proceed with the vertex correction, which can be written as
$$\begin{aligned}
    \diagramVCorrectionVV{i}{j}{k}{l}
        \!\!&=\!\! \diagramVCorrectionVVLoop{i}{j}{k}{l}{i'}{j'}{k'}{l'}
            \!\!\!\!+\!\!\!\! \diagramVCorrectionVVPenguin{i}{j}{k}{l}{i'}{j'}{k'}{l'}
            \!\!\!\!+\!\!\!\! \diagramVCorrectionVVBox{i}{j}{k}{l}{i'}{j'}{k'}{l'} \\
    \Gamma^\mathrm{(1L)}_{ijkl} &= \left[2^2 V_{iji'k'} V_{j'l'kl}
		+ 2^4 V_{iji'k'}V_{j'kl'l} + 2^4 V_{ii'jk'}V_{j'kl'l}\right]\int_q G_{i'j'}G_{k'l'}
\end{aligned}$$
The calculation is somewhat involved,
but conceptually completely analogous to the previous calculation of the self-energy correction.
We skip the algebra and give the result for the overall vertex correction
$$\begin{aligned}
    \Gamma^\mathrm{(1L)}_{ijkl} &= 4\Bigg[\left(d + 2 - \frac8d + \frac{12}{d(d+2)} + \frac{d}{d+2} + \frac{6}{d+2}\right) u^2 \\
            &\qquad+ 6\left(1 - \frac2d + \frac{1}{d+2} + \frac{4}{d(d+2)}\right) u v + \frac{9}{d(d+2)} v^2\Bigg] \delta_{ij}\delta_{kl} \\
            &\qquad+ 16\left(1 - \frac2d + \frac{1}{d(d+2)}\right) u^2 \delta_{ik}\delta_{jl} \\
            &\qquad+ \frac{16}{d(d+2)} u^2 \delta_{il}\delta_{jk} \\
        &\qquad+ \Bigg[36\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) v^2 + 48\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) uv\Bigg] g_{ijkl} \;.
\end{aligned}$$
We have left the dimension $d$ arbitrary as a way of bookkeeping,
but since the expressions get unwieldy at a certain point we continue with $d = 3$.

Since the corrections only differ from the ones in [@sec:cubic-fixed-point] by constant factors,
the derivation of the RG equations is also analogous.
In terms of the dimensionless couplings
$$
	\tilde{u} = \frac{u}{2\pi^2c^3} \;,\qquad
	\tilde{v} = \frac{v}{2\pi^2c^3} \;,
$$
we obtain the RG equations 
$$\begin{aligned}
	\frac{dr}{dl} &= 2 r
		- \frac{10}{3} \tilde{u}r - 2 \tilde{v}r \\
	\frac{d\tilde{u}}{dl} &= \epsilon \tilde{u}
		- \frac{34}{5}\, \tilde{u}^2
		- \frac{24}{5}\, \tilde{u}\tilde{v}
		- \frac{3}{5} \tilde{v}^2 \\
	\frac{d\tilde{v}}{dl} &= \epsilon \tilde{v}
		- \frac{21}{5} \tilde{v}^{2} - \frac{28}{5} \tilde{u}\tilde{v}
\end{aligned}$$
These equations are in agreement with the ones obtained by @KhmelnitskiiShneerson1973 (equation (7)), up to a redefinition of the couplings.

Comparing these equations to [@eq:rg-flow-cubic-anisotropy],
we should note that, besides the change in numeric factors,
there is an additional $\tilde{v}^2$ term in $d\tilde{u}/d\ell$.
As we will see later this will have drastic consequences for the stability of the system.

### Isotropic case $v = 0$
We first look at the case of vanishing anisotropy $v = 0$, to find out what the effect of the dipolar interaction is in isolation.
The RG equations reduce to
$$\begin{aligned}
    \frac{dr}{dl} &= 2 r - \frac{10}{3} r \tilde{u} \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u} - \frac{34}{5} \tilde{u}^2 \;.
\end{aligned}$$
These equations have two fixed points, the Gaussian (G) and a second one
that we will call the Khmel'nitskii-Shneerson (KS) fixed point $\tilde{u}^* = \frac{5\epsilon}{34}$,
analogous to the Wilson-Fisher (WF) fixed point we found for the $O(N)$ model.
The KS fixed point is stable with respect to $\tilde{u}$ and has the correlation length exponent
$$
	\nu_\mathrm{KS} = \left(\frac{d\log r}{d\log b}\right)_{\tilde{u}=\tilde{u}^*_\mathrm{KS}}^{-1}
		= 2+\frac{25}{51}\epsilon
$$
and consequently the specific heat exponent
$$
	\alpha_\mathrm{KS} = 2 - (d+z)\nu_\mathrm{KS} = \frac{1}{102} \epsilon + \O(\epsilon^2)
$$
Note that these exponents are different from the Wilson-Fisher universality class,
where we would expect for the corresponding case of $N = 3$ a correlation length exponent of
$\nu_\mathrm{WF} = 2 + \frac{5}{11}\epsilon$
and a specific heat exponent $\alpha_\mathrm{WF} = \frac{1}{22}\epsilon$.
In both classes $\alpha$ is positive for $\epsilon > 0$.

At the upper critical dimension $\epsilon = 0$,
we have logarithmic corrections.
The RG flow equation for $r$ can then be solved exactly and we obtain
$$
    r \propto b^2 (\log b)^{-\frac{25}{51}}
$$
We can extract the log correction to the correlation length in a similar fashion as in [@sec:example-phi4],
by taking the $\log$ on both sides ignoring $\log\log$ terms and solving for $b$ evaluated at the correlation length.
The result is
$$
	\xi \propto r^{-\frac12} (\log r)^{\frac{25}{51}} \;,
$$
such that $\hat{\nu} = 25/51$.
This matches the result obtained by @KhmelnitskiiShneerson1973 for the logarithmic scaling in $3+1$ dimensions.
We can contrast this with the prediction of the $O(3)$ model in the absence of dipolar interaction,
which, as was shown in [@sec:example-phi4], has $\hat{\nu} = 5/22$.

### Relevance of cubic anisotropy in the presence of dipolar interaction {#sec:cubic-anisotropy-dipolar}
Including the cubic anisotropy, does not generate any additional fixed points.
This is in strong contrast to the case described in [@sec:cubic-fixed-point],
where an Ising and a Cubic fixed point appeared in the absence of dipolar interaction.
The situation is quite different here.
We check the stability of the two existing fixed points G and KS.
Expanding around the KS fixed point we obtain the linearized RG equations
$$
    \frac{d}{d\ell} \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix}
        = \begin{pmatrix} -\epsilon & -\frac{12}{17}\epsilon \\
			0 & \frac{3}{17}\epsilon \end{pmatrix}
        \begin{pmatrix} \delta \tilde{u} \\ \delta \tilde{v} \end{pmatrix} \;,
$$
where the eigenvalues can be read off the diagonal.
The positive eigenvalue indicates that the system is unstable with respect to the cubic anisotropy $\tilde{v}$.
In other words, if the system starts with a non-vanishing cubic anisotropy,
it will always eventually end up with runaway flow,
with $\tilde{v}$ diverging to $-\infty$.
The G fixed point is unstable in both $\tilde{u}$ and $\tilde{v}$ direction, each with eigenvalue $\epsilon$.
The RG flow in the $\tilde{u}$-$\tilde{v}$-plane is shown in [@fig:rg_flow_cubic_dipolar].

![RG flow in the presence of cubic anisotropy and dipolar interaction in $d = 3$ spatial dimensions.](figures/cubic_anisotropy_figures/cubic_anisotopy_with_dipolar_rg_flow_3d_mod_sw.pdf){#fig:rg_flow_cubic_dipolar width=68%}

Without dipolar interaction, we saw that above a certain flavor number ($N_c = 4$ at one-loop order),
the cubic fixed point becomes stable.
It turns out that, if we add dipolar interaction, there is also a critical flavor number
above which the RG flow is qualitatively different.
However, the flavor number is now tied to the spatial dimension.
At one-loop order, in $d = 8$ dimensions and above an equivalent of the Cubic fixed point appears.
Of course, this puts $d+z$ far above the upper critical dimension, and the Gaussian fixed point is stable.

It stands to reason that the critical flavor number will be modified,
if one includes higher-order corrections into the RG procedure.
However, in the limit of small $\epsilon$ the above results should be recovered.
We therefore conclude that in $3+1$ dimensions ($\epsilon \to 0$)
the cubic anisotropy diverges logarithmically in the presence of dipolar interactions.


## RG flow equations of an isotropic elastic ferroelectric {#sec:rg-isotropic-ferroelectric}

<!--TODO: comment on not including anisotropy-->
We now seek to describe a ferroelectric transition coupled to an elastic medium.
As usual, we use the minimal, most symmetric model that captures most of the physics.
In this case, the minimal model is an isotropic elastic medium coupled to a Lorentz invariant $\phi^4$ theory.
It couples to the strain tensor $\strain$, representing the acoustic branch, with a generic quadratic term.
$$\begin{aligned}
    \mathcal{S} = \int d^3r d\tau \Bigg[&
        \frac12 \vphi^T {G^{(0)}}^{-1} \vphi + u (\phi^2)^2 \\
        &+ \lambda_1 \tr\{\strain\} \phi^2 + 2\lambda_2 \vphi^T\strain\vphi \\
        &+ \frac\rho2 \left((\partial_\tau \mathbf{u})^2 + c_l^2\tr\{\strain\}^2 + 2c_t^2 \tr\{\tilde\strain\tilde\strain\}\right) \Bigg]
\end{aligned}$$
where $c_l$ and $c_t$ are the longitudinal and transversal sound velocity (see [@eq:isotropic-sound-velocities]).

As described in the previous section we consider the limit of strong dipolar interaction,
leading to a transversal projector in the bare propagator of the critical modes
$$
    G^{(0)}_{ij}(q, \omega) = \frac{\delta_{ij} - \hat{q}_i \hat{q}_j}{\omega^2 + c^2q^2 + r} \;.
$$
For the acoustic phonons on the other hand we have both longitudinal and transversal mode
$$
    \rho F^{(0)}_{ij}(\q, \omega) = \frac{\hat{q}_i \hat{q}_j}{\omega^2 + c_l^2q^2}
		+ \frac{\delta_{ij} - \hat{q}_i \hat{q}_j}{\omega^2 + c_t^2q^2} \;.
$$
In the previous chapter, we had ignored the second term,
but now because of the additional coupling term $\lambda_2$ that couples shear strain to the order parameter
we must include it and we expect a non-trivial RG flow for $c_t$.
For convenience, we define a rank 4 tensor for the coupling
$$
    \lambda_{ijkl} = \lambda_1 \delta_{ij} \delta_{kl}
        + \lambda_2 (\delta_{ik} \delta_{jl} + \delta_{il} \delta_{jk})
$$
analogous to the isotropic stiffness tensor [@eq:isotropic-stiffness-tensor].
The interaction can then be written as
$$
    \lambda_1 \tr\{\strain\} \phi^2 + 2\lambda_2 \vphi^T\strain\vphi =
        \lambda_{ijkl} \strain_{ij} \phi_k \phi_l \;.
$$
An important observation, that will become relevant later when we analyze the renormalization of the phonon velocities,
is that the $\lambda_2$ term is not purely determined by shear strain,
but instead a mixture of normal strain and shear strain.
We can see this by rewriting the coupling in terms of the traceless strain tensor $\tilde{\strain} = \strain - \frac1d \tr\{\strain\} \one$
$$\begin{aligned}
	\lambda_1\tr\{\strain\} \phi^2 + 2\lambda_2 \vphi^T\strain\vphi
        &= \left(\lambda_1 + \frac2d\lambda_2\right)\tr\{\strain\} \phi^2
			+ 2\lambda_2 \vphi^T\tilde{\strain}\vphi \\
        &\equiv \lambda_l \tr\{\strain\}\phi^2 + 2\lambda_t \vphi^T\tilde{\strain}\vphi \;.
\end{aligned}$$
So $\lambda_l = \lambda_1 + 2\lambda_2/d$ is the "longitudinal coupling"
and $\lambda_t = \lambda_2$ is the transversal coupling.

### Calculation of the corrections
The complete self-energy correction to one-loop order for the critical field amounts to
$$\begin{aligned}
    \diagramPhiSelfEnergyGeneral \quad&=\quad \diagramPhiSelfEnergyV \quad+\quad \diagramPhiSelfEnergyLL \\
    \Sigma^\mathrm{(1L)}_{ll'}(\q, \omega) &= 2u_0 \int_{q',\omega'}
		\left(2\delta_{ll'}G^{(0)}_{kk} + 4G^{(0)}_{ll'}\right) \\
        &- \frac{4}{\rho} \lambda_{0,ijkl} \lambda_{0,i'j'k'l'} \int_{q',\omega'} G^{(0)}_{kk'}(q'-q,\omega'-\omega) q'_i D^{(0)}_{jj'}(q',\omega) q'_{i'} \;.
\end{aligned}$$
The first of the two corrections was already calculated in [@sec:phi4-dipolar]
$$
    2u_0 \int_{q,\omega} \left(2\delta_{ij}G^{(0)}_{kk} + 4G^{(0)}_{ij}\right) =
        - \frac{1}{2\pi^2c_0^3} \left(d + 1 - \frac2d\right) u_0 r_0 \log\Lambda
$$
The second correction to the self-energy is more involved,
since it depends on an external momentum and therefore contains projectors of the form
$$
    G^{(0)}_{ij}(q'-q,\omega'-\omega)
		\propto \left(\delta_{ij} - \frac{(q'-q)_i (q'-q)_j}{(q'-q)^2}\right) \;.
$$
Together with the momentum dependence of the phonon propagator
it follows that the integrand has a complicated external momentum dependence.
To keep the discussion here at least somewhat compact,
the full calculation is done in [appendix @sec:appendix-self-energy-diagram],
while here we simply give the result for the corrections to the wave function renormalization,
the tuning parameter and the velocity of the critical mode
$$\begin{aligned}
    Z_\phi^{-1} &= Z_{\phi,0}^{-1} \left(1 + \frac{2}{3\pi^2\rho} \left[
        \frac{3d-5}{2(d-1)} \frac{\lambda_1^2}{cc_l(c+c_l)^3}
            + \frac{\lambda_2^2}{cc_t(c+c_t)^3}
    \right]_0 \log\Lambda \right) \\
    r &= r_0
        - \frac{1}{48\pi^2c_0^3} \left(d + 1 - \frac2d\right) u_0 r_0 \log\Lambda \\
        &\qquad+ \frac{1}{3\pi^2\rho} \left[
        \frac{3d-5}{2(d-1)} \frac{2c + c_l}{c^3c_l(c+c_l)^2}\lambda_1^2
            + \frac{2c + c_t}{c^3c_t(c+c_t)^2}\lambda_2^2
    \right]_0 r_0 \log\Lambda \\
    c^2 &= c_0^2 + \frac{1}{15\pi^2\rho(d-1)}
        \bigg[
            \frac{(5d-9) c - 2c_l}{c_l(c+c_l)^3}\lambda_1^2 \\
            &\qquad\qquad+
                %\frac{24}{cc_l(c+c_l)}
                %    \left(\lambda_1 + \frac43 \lambda_2\right)\lambda_2 \\
                \frac{8}{cc_l(c+c_l)^2} \left((c+2c_l)\lambda_1 + 4 (c+c_l)\lambda_2\right)\lambda_2 \\
            &\qquad\qquad+
                %10\frac{(4d - 6)c^2 + (5d-9) cc_t + 2(d-2)c_t^2}{cc_t(c+c_t)^3}\lambda_2^2
                2\frac{(4d-18)c^2 + (7d-33) cc_t + (4d-16)c_t^2}{cc_t(c+c_t)^3}\lambda_2^2
        \bigg]_0 \log\Lambda \;,
\end{aligned}$$
where for conciseness of notation we just put the index 0 behind the brackets
to mean that all parameters enclosed are bare parameters.

On the other hand, the acoustic phonon self-energy correction is given by
$$\begin{aligned}
    \diagramUSelfEnergyGeneral \quad&=\quad \diagramUSelfEnergyLL \\
    \Pi^\mathrm{(1L)}_{ii'} &= 2q_j q_{j'} \lambda_{0,ijkl} \lambda_{0,i'j'k'l'} \int_{q',\omega'} G^{(0)}_{kk'} G^{(0)}_{ll'} \;,
\end{aligned}$$
where we express the propagator in terms of the elastic tensor $C$, which in an isotropic solid is of the form
[@eq:isotropic-stiffness-tensor].
Using the relations [@eq:angle-integrals] we obtain
<!--
   -$$\begin{aligned}
   -    Z_u^{-1}\big(\rho\omega^2 \delta_{il} &+ C_{ijkl} q_j q_k\big)
   -        = Z_{u,0}^{-1} \big(\rho_0 \omega^2 \delta_{il} + C_{0,ijkl} q_j q_k\big) \\
   -            &- \frac{1}{8\pi^2c_0^3} \Bigg[ \left(2(d - 1) \lambda_{0,1}^2
   -                + 8\,\frac{d-1}{d} \lambda_{0,1}\lambda_{0,2}
   -                + \frac{8}{d(d+2)} \lambda_{0,2}^2\right) \delta_{ij}\delta_{kl} \\
   -            &\qquad\qquad\qquad+ 4\frac{d^2 - 2}{d(d+2)} \lambda_{0,2}^2 (\delta_{ik}\delta_{jl}
   -                + \delta_{il}\delta_{jk}) \Bigg] q_j q_k \log\Lambda \;.
   -\end{aligned}$$
   -->
the corrections to the phonon velocities, this amounts to
$$\begin{aligned}
    \rho c_l^2 &= \rho c_{l,0}^2 - \frac{1}{4\pi^2c_0^3} \left((d - 1) \lambda_{0,1}^2
        + 4\,\frac{d-1}{d} \lambda_{0,1}\lambda_{0,2}
        + \frac{4}{d(d+2)} \lambda_{0,2}^2\right) \log\Lambda \\
    \rho c_t^2 &= \rho c_{t,0}^2 - \frac{1}{4\pi^2c_0^3} \frac{d^2 - 2}{d(d+2)} \lambda_{0,2}^2 \log\Lambda
\end{aligned}$$
while $\rho = \rho_0$ is not renormalized (there is no non-trivial $Z$ factor as there was for $\vphi$).

A similar procedure is used for the corrections on $u$, $\lambda_1$ and $\lambda_2$.
Here we have to be careful with the different contractions again,
for example
\def\DiagramScale{0.45}
$$\begin{aligned}
    &\diagramVCorrectionVV{i}{j}{k}{l}
        \!\!=\!\! \diagramVCorrectionVVLoop{i}{j}{k}{l}{i'}{j'}{k'}{l'}
            \!\!+\!\! \diagramVCorrectionVVPenguin{i}{j}{k}{l}{i'}{j'}{k'}{l'}
            \!\!+\!\! \diagramVCorrectionVVBox{i}{j}{k}{l}{i'}{j'}{k'}{l'} \\
        &\quad= \frac12 u_0^2 \left(
            2^3 \delta_{ij}\delta_{kl} \int_{q,\omega} G^{(0)}_{mn} G^{(0)}_{mn}
            + 2^5 \delta_{ij} \int_{q,\omega} G^{(0)}_{km} G^{(0)}_{ml}
            + 2^5 \int_{q,\omega} G^{(0)}_{ij} G^{(0)}_{kl}
        \right)
\end{aligned}$$
and
$$\begin{aligned}
    \diagramVCorrectionVLL{i}{j}{k}{l}
        &= \diagramVCorrectionVLLPenguin{i}{j}{k}{l}{i'}{k'}{j'}{l'}
        + \diagramVCorrectionVLLBox{i}{j}{k}{l}{i'}{k'}{j'}{l'} \\
        &= \frac{u_0}{2\rho}  \lambda_{kk'mm'} \lambda_{ll'nn'}
            \!\int_{q,\omega}\!\! \left(2^4 \delta_{ij} G^{(0)}_{i'k'} G^{(0)}_{i'l'}
                + 2^5 G^{(0)}_{ik'} G^{(0)}_{jl'}\right) q_m D^0_{m'n} q_{n'} % \,.
\end{aligned}$$
So in total for the dressed $u$-vertex we get
\def\DiagramScale{0.6}
$$\begin{aligned}
    \diagramVDressed{}{}{}{} &=
        \diagramVCorrectionVV{}{}{}{}
        + \diagramVCorrectionVLL{}{}{}{}
        + \diagramVCorrectionLLLL{}{}{}{} \\
    u - u_0 &= - 4 \left(d + 7 - \frac{12}{d} + \frac{12}{d(d+2)}\right) u_0^2 I_{20} \\
        &+ \frac8\rho \left[ \frac{3d^2 + d - 4}{d(d + 2)} \lambda_1^2 I_{21}(c_l)
        + \frac{d^2 + 3d - 4}{d (d + 2)} \lambda_2^2 I_{21}(c_t) \right]_0 u_0 \\
        &- \frac{4}{\rho^2} %\frac{96}{4! \rho^2}
			\frac{d - 1}{d(d+2)} \bigg[(d + 1) \lambda_1^4 I_{22}(c_l, c_l)
            + 2 \lambda_1^2 \lambda_2^2 I_{22}(c_l, c_t) + 3 \lambda_2^4 I_{22}(c_t, c_t)\bigg]_0
\end{aligned} $$
We also defined
$$
    I_{mn}(\{c_i\}) =
        \int_{q,\omega} \left(\frac{1}{\omega^2 + c^2q^2 + r}\right)^m
            \prod_i^n \left(\frac{q^2}{\omega^2 + c_i^2 q^2}\right)
$$
where $c_i$ can be $c_l$ or $c_t$.
Now for the corrections to the $\lambda$-vertex we need
\def\DiagramScale{0.45}
$$\begin{aligned}
    \diagramLCorrectionVL{i}{j}{k}{l}
        &= \diagramLCorrectionVLLoop{i}{j}{k}{l}{}{}{}{}
            + \diagramLCorrectionVLPenguin{i}{j}{k}{l}{}{}{}{} \\
        &= \frac{2}{2!} u \lambda_{iji'j'}
            \int_{q,\omega} \left(4 \delta_{kl} G^{(0)}_{i'k'} G^{(0)}_{j'k'} + 8 G^{(0)}_{i'k} G^{(0)}_{j'l}\right) \;.
\end{aligned}$$
The dressed vertex is then given by
\def\DiagramScale{0.6}
$$\begin{aligned}
    \diagramLDressed{}{}{}{} &~=~ \diagramLBare{}{}{}{}
        + \diagramLCorrectionVL{}{}{}{}
        + \diagramLCorrectionLLL{}{}{}{} \\
    (\lambda_1-\lambda_{0,1}) &\delta_{ij}\delta_{kl} + (\lambda_2-\lambda_{0,2}) (\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}) \\
        =~&- u_0 \lambda_{iji'j'}
            \int_{q,\omega} \left(4 \delta_{kl} G^{(0)}_{i'k'} G^{(0)}_{j'k'} + 8 G^{(0)}_{i'k} G^{(0)}_{j'l}\right) \\
        &+ \frac4\rho \lambda_{iji'j'} \lambda_{kk'mm'} \lambda_{ll'nn'}
            \int_{q,\omega} G^{(0)}_{i'k'} G^{(0)}_{j'l'} q_m D^0_{m'n} q_{n'}
\end{aligned}$$
from which we obtain
$$\begin{aligned}
    \lambda_1 - \lambda_{0,1} =
        ~&- 4 \bigg[\frac{d^2 + d - 2}{d} \lambda_{0,1}
            + 2 \frac{d-1}{d+2} \lambda_{0,2}\bigg] u_0 I_{20} \\
        &+ \frac4\rho \bigg[\frac{d-1}{d} \lambda_1^3 I_{21}(c_l)
            + \frac{2}{d(d+2)} \lambda_1^2 \lambda_2 I_{21}(c_l) \\
            &\quad\qquad+ \frac{d-1}{d} \lambda_1 \lambda_2^2 I_{21}(c_t)
            + 2 \frac{d+1}{d(d+2)} \lambda_2^3 I_{21}(c_t) \bigg]_0
\end{aligned}$$
$$\begin{aligned}
    \lambda_2 - \lambda_{0,2} =
        ~&- 8 \frac{d^2 - 2}{d(d+2)}\lambda_{0,2} u_0 I_{20} \\
        &+ \frac4\rho \left[\frac{d^2 - 2}{d(d+2)} \lambda_1^2 \lambda_2 I_{21}(c_l)
            - \frac{2}{d(d+2)}\lambda_2^3 I_{21}(c_t)\right]_0
\end{aligned}$$
To arrive at the RG equations we need to evaluate the integrals appearing in the above expressions.
Most of them can be obtained from previous integrals as a derivative with respect to some parameter
like
$$
    I_{21}(c_i) = - \frac{\partial}{\partial r} I_{11}(0, 0; c_i)
        = \frac{1}{8\pi^2} \frac{2 c + c_i}{c^3 c_i (c+c_i)^2}\log\Lambda
$$
and
$$
    I_{22}(c_i, c_i) = - \frac{1}{2c_i}\frac{\partial}{\partial c_i} I_{21}(c_i)
        = \frac{1}{8\pi^2} \frac{c^2 + 3 cc_i + c_i^2}{c^3c_i^3(c + c_i)^3} \log\Lambda \;.
$$
The integral $I_{22}(c_l, c_t)$ can not be derived in this way.
However, extracting the logarithmic divergence is still possible by expanding in $r$ (only 0^th^ order contributes)
$$\begin{aligned}
    I_{22}(c_l, c_t) &= \int_{q,\omega} \frac{q^4}{(\omega^2 + c^2 q^2)^2 (\omega^2 + c_l^2 q^2) (\omega^2 + c_t^2 q^2)} + \mathcal{O}(r) \\
        &= \frac{1}{8\pi^2} \frac{2c^3 + (2c + c_l) (2c + c_t) (c_l + c_t)}{c^3 c_l c_t (c+c_l)^2 (c+c_t)^2 (c_l+c_t)} \log\Lambda
\end{aligned}$$
Note that in the case $c_l = c_t$ this is the same as $I_{22}(c_i, c_i)$.

### RG flow equations
In analogy with previous chapters we perform the rescaling transformation $k = k'/b$, $\omega = \omega'/b$,
which acts on the field with
$$\begin{aligned}
     \vphi(\q, \omega) &= \sqrt{Z_\phi} b^{\frac{d + 3 z}{2}} \vphi'(\q', \omega') \;,\\
     \u(\q, \omega) &= \sqrt{Z_u} b^{\frac{d + 3 z}{2}} \u'(\q', \omega') \;.
\end{aligned}$$
The parameters are the rescaled
$$\begin{aligned}
    c^2 &= c'^2/ (Z_\phi b^{2z-2}), \qquad
		&u &= u' / (Z_\phi^2 b^{3z-d}), \\
    c_l^2 &= c_l'^2 / (Z_u b^{2z-2}), \qquad
		&\lambda_1 &= \lambda_1' / (\sqrt{Z_u} Z_\phi b^{\frac{5z-d-2}{2}}), \\
    c_t^2 &= c_t'^2 / (Z_u b^{2z-2}), \qquad
		&\lambda_2 &= \lambda_2' / (\sqrt{Z_u} Z_\phi b^{\frac{5z-d-2}{2}}), \\
	r &= r'/ (Z_\phi b^{-2z}). \\
\end{aligned}$$
With $z = 1$ and $d = 3 - \epsilon$ we arrive at
$$\begin{aligned}
    \frac{d\log Z_\phi}{d\ell} &= -\frac{2}{3\pi^2\rho} \left[
        \frac{\lambda_1^2}{cc_l(c+c_l)^3} + \frac{\lambda_2^2}{cc_t(c+c_t)^3}
    \right] \\
    \frac{d\log r}{d\ell} &= 2
        - \frac{5}{3\pi^2c^3} u
        + \frac{1}{3\pi^2\rho c^3} \left[\frac{3c+c_l}{(c+c_l)^3} \lambda_1^2
            + \frac{3c+c_t}{(c+c_t)^3} \lambda_2^2\right] \\
    \frac{dc^2}{d\ell}
        &= - \frac{1}{15\pi^2\rho} \bigg[\frac{13 c - c_l}{c_l(c+c_l)^3}\lambda_1^2
            + \frac{4}{cc_l(c+c_l)^2} \big((c+2c_l)\lambda_1 + 4 (c+c_l)\lambda_2\big)\lambda_2 \\
		&\qquad\qquad\qquad+ \frac{4(c^2 - 3 c c_t - c_t^2)}{cc_t(c+c_t)^3}\lambda_2^2\bigg]
\end{aligned}$$ {#eq:ferroelectric-rg-equations-Zrc}
as well as the elastic constants
$$\begin{aligned}
    \frac{dc_l^2}{d\ell} &= - \frac{1}{2\pi^2\rho c^3} \left(\lambda_1^2
            + \frac43 \lambda_1\lambda_2 + \frac{16}{15}\lambda_2^2\right)
        %= - \frac{1}{2\pi^2\rho c^3} \left(\lambda_l^2 + \frac{28}{45}\lambda_t^2\right)
	\\ \frac{dc_t^2}{d\ell} &= - \frac{7}{30\pi^2\rho c^3} \lambda_2^2
\end{aligned}$$
where notably the flow of $c_t$ only depends on the shear coupling $\lambda_2$.
The cross term the first of the two equations is a result of the compressive contribution to $\lambda_2$
and can be removed by switching to the longitudinal and transversal couplings, $\lambda_l$ and $\lambda_t$.
The couplings
$$\begin{aligned}
    \frac{d\lambda_1}{d\ell} &= \frac\epsilon2 \lambda_1
        - \frac{1}{\pi^2c^3} \bigg(\frac{5}{3} \lambda_1
            + \frac{2}{5} \lambda_2\bigg) u
        + \frac{1}{3\pi^2\rho c^3} \left(
                \frac{3c + c_l}{(c+c_l)^3} \lambda_1^2
                + \frac{3c + c_t}{(c+c_t)^3} \lambda_2^2
            \right) \lambda_1 \\
        &\qquad+ \frac{1}{15\pi^2\rho c^3} \left(
                \frac{2 c + c_l}{c_l (c+c_l)^2} \lambda_1^2
                + 2 \frac{2 c + c_t}{c_t (c+c_t)^2} \lambda_2^2
            \right) \lambda_2 \\
    \frac{d\lambda_2}{d\ell} &= \frac\epsilon2 \lambda_2
        - \frac{7}{15\pi^2c^3} \lambda_2 u \\
        &\qquad+ \frac{1}{30\pi^2\rho c^3} \bigg(
            \frac{7 c_l^2 + 21 c c_l - 6 c^2}{c_l (c+c_l)^3} \lambda_1^2
            - 2\, \frac{c_t^2 + 3 c c_t + 12 c^2}{c_t (c+c_t)^3} \lambda_2^2
        \bigg) \lambda_2
\end{aligned}$$
and
$$\begin{aligned}
    \frac{du}{d\ell} = \epsilon u &- \frac{17}{5\pi^2c^3} u^2 \\
        &+ \frac{2}{15\pi^2\rho c^3} \bigg( \frac{21c^2 + 39 cc_l + 13 c_l^2}{c_l(c + c_l)^3} \lambda_1^2
			+ \frac{27 c^2 + 48 cc_t + 16 c_t^2}{c_t(c + c_t)^3} \lambda_2^2 \bigg) u \\
        &- \frac{1}{15\pi^2\rho c^3} \bigg(
            4 \frac{c^2 + 3 cc_l + c_l^2}{c_l^3(c + c_l)^3} \lambda_1^4
            + 3\, \frac{c^2 + 3 cc_t + c_t^2}{c_t^3(c + c_t)^3} \lambda_2^4 \\
            &\quad\qquad+ 2\,\frac{2 c^3+(c_l+2 c) (c_t+2 c) (c_l+c_t)}{
                c_l c_t (c_l+c)^2 (c_t+c)^2 (c_l+c_t)} \lambda_1^2 \lambda_2^2\bigg)
\end{aligned}$$
It becomes immediately obvious that the RG equations have expanded considerably in complexity
compared to the ones of the generic model [@eq:qccl-rg-flow-dimful].
The RG flow is fully described by a system of six coupled equations for the parameters
$c$, $c_l$, $c_t$, $\lambda_1$, $\lambda_2$ and $u$.
We can reduce this to a system of five coupled equations, by switching to dimensionless variables.
However, there is now no unique "natural" choice of dimensionless variables.
For example, it is unclear which ratios between the three velocity parameters
we should choose to describe the system.

We choose here a parametrization that is close to the one we had in the generic model, given by
$$\begin{aligned}
	\vr &= \frac{c_l}{c}, & 
	\tilde{\lambda}_l^2 &= \frac{(\lambda_1 + \frac23 \lambda_2)^2}{4\pi^2\rho c_l^2 c^3}, &
	\tilde{u} &= \frac{1}{2\pi^2} \frac{u}{c^3}, \\
	\zeta &= \frac{c_t}{c_l}, &
	\tilde{\lambda}_t^2 &= \frac{\lambda_2^2}{4\pi^2\rho c_t^2 c^3} \;. & &
\end{aligned}$$

### Stability conditions
To identify and characteristic possible instabilities
it helps to write down the stability requirements.
The lattice is microscopically stable as long as
$$
    c_l^2 > 0 \quad \text{and} \quad c_t^2 > 0 \;.
$$
If one of the phonon velocities vanishes the system becomes microscopically unstable
with respect to local distortions given by the corresponding phonon.
For the dimensionless parameters, this implies that both $\vr$ and $\zeta$ have to be positive in a stable solid.

On the other hand, for macroscopic stability, it must hold that the elastic moduli are positive
$$
    K = \rho\left(c_l^2 - \frac43 c_t^2\right) > 0
    \qquad \text{and} \qquad
    \mu = \rho c_t^2 > 0 \;.
$$
If open boundary conditions are applied, corresponding to constant pressure,
and the bulk modulus $K$ vanishes the system becomes unstable with respect to volume changes.
For the dimensionless parameter $\zeta$ the global stability condition reads
$$
    K > 0 \iff c_l^2 > \frac43 c_t^2 \iff \zeta < \frac{\sqrt{3}}{2} \;.
$$
If however the shear modulus $\mu$ vanishes the system is unstable with respect to changes in shape,
causing a solid-liquid transition, i.e. melting.
If $\mu$ vanishes, so does $c_t$ and so does $\zeta$.
Thus stability requires that at constant pressure/open boundary $\zeta$ only lives on the interval $(0,\sqrt{3}/2)$,
while at constant volume $\zeta$ lives on the positive real axis.

The RG flow equations for the bulk modulus $K = \rho (c_l^2 - \frac43 c_t^2)$ and shear modulus $\mu = \rho c_t^2$ are
$$\begin{aligned}
    \frac{dK}{d\ell} &= - \frac{1}{2\pi^2 c^3} \lambda_l^2 \;, \\
    \frac{d\mu}{d\ell} &= - \frac{7}{30\pi^2 c^3} \lambda_t^2 \;,
\end{aligned}$$
where $\lambda_l = \lambda_1 + \frac23\lambda_2$ is the longitudinal coupling and $\lambda_t = \lambda_2$ is the transversal coupling.

### RG flow equations in the absence of shear coupling $\lambda_2 = 0$
In the absence of shear coupling, the interaction is only with the longitudinal phonon mode.
As a result, the transversal phonon velocity remains constant.
We then have to deal only with three non-trivial RG equations in dimensionless variables,
which are
$$\begin{aligned}
	\frac{d\vr}{d\ell} &= - \frac{15\vr + 19\vr^2 + 47\vr^3 + 15\vr^4}{15(1+\vr)^3} \tilde{\lambda}_l^2 \\
	\frac{d\tilde{\lambda}_l^2}{d\ell} &= \epsilon\tilde{\lambda}_l^2
		- \frac{20}{3} \tilde{u}\tilde{\lambda}_l^2
		+ \frac{30 + 168\vr + 204\vr^2 + 70\vr^3}{15(1+\vr)^3} \tilde{\lambda}_l^4 \\
	\frac{d\tilde{u}}{d\ell} &= \epsilon\tilde{u}
		- \frac{34}{5} \tilde{u}^2
		+ \frac{246\vr + 306\vr^2 + 102\vr^3}{15(1+\vr)^3} \tilde{u}\tilde{\lambda}_l^2
		- \frac{32\vr + 96\vr^2 + 32\vr^3}{15(1+\vr)^3} \tilde{\lambda}_l^4 \;.
\end{aligned}$$
Except for the numeric factors these equations are quite similar to the system we encountered in the generic model [@eq:rg-flow-dimensionless], for $N<4$.
The same logic that applied then also applies here:
$\vr$ is lowered by the elastic coupling and for small $\vr$ the remaining equations imply runaway flow in $\tilde{\lambda}_l^2$.
The only stable trajectories start with $\tilde{\lambda}_l = 0$ where we recover Khmelnitskii-Shneerson physics.

If we take the limit $\vr \to \infty$, neglecting effectively the quantum nature of the elastic degree of freedom,
we obtain an RG flow analogous to the one found by @BergmanHalperin1976
with a stable Fisher-renormalized Khmelnitskii-Shneerson fixed point.
This is exactly what we would expect for the classical transition since $\alpha_\mathrm{KS} > 0$.
We will elaborate further on this in the next section.

Overall we can say that in the absence of shear coupling $\lambda_2$,
the overall critical behavior is quite similar to the generic model,
where a destabilization of the lattice and a subsequent first-order structural transition
preempts the second-order phase transition of the rigid system.


## Classical isotropic elastic ferroelectric criticality {#sec:classical-ferroelectric}

We first concentrate on the classical ferroelectric transition.
The corresponding RG equations can be derived from the quantum RG equations by taking the limit $\vr \to \infty$
in analogy to the situation that was discussed for the generic model in
[@sec:quantum-criticality-compressible-lattice].
In turns out that the critical behavior of the classical transition already shows rich physics,
when coupled to the elasticity.
We find a situation similar to the one described by @BergmanHalperin1976
in that there is a Fisher-renormalized fixed point at a finite value of the elastic coupling $\lambda_l$.
However, to our knowledge,
the theory of Fisher-renormalization has so far not been applied to models relevant to ferroelectric transition.
Additionally, the inclusion of shear coupling leads to a much more complicated picture,
which can not be explained by Fisher-renormalization.

We start by taking the classical limit of the RG flow equations in the previous section by $\vr \to \infty$.
As a result, we obtain the classical equations
$$\begin{aligned}
	\frac{d\zeta}{d\ell} &= \zeta \tilde{\lambda}_l^2 - \frac{7}{15} \zeta (1 - \frac43\zeta^2) \tilde{\lambda}_t^2 \\
	\frac{d\tilde{\lambda}_l}{d\ell} &= \frac\epsilon2 \tilde{\lambda}_l
		- \frac{10}{3} \tilde{u}\tilde{\lambda}_l
		+ \frac{4}{5} \zeta \tilde{u}\tilde{\lambda}_t
		+ \frac{7}{3} \tilde{\lambda}_l^3
		- \frac{8}{45} \zeta \tilde{\lambda}_l^2 \tilde{\lambda}_t
		+ \frac{72 + 452\zeta^2}{135} \tilde{\lambda}_l \tilde{\lambda}_t^2
		- \frac{4}{5} \zeta \tilde{\lambda}_t^3 \\
	\frac{d\tilde{\lambda}_t}{d\ell} &= \frac\epsilon2 \tilde{\lambda}_l^2
		- \frac{14}{15} \tilde{u}\tilde{\lambda}_t
		+ \frac{14}{15} \zeta \tilde{\lambda}_l^2 \tilde{\lambda}_t
		+ \frac{16}{45} \zeta \tilde{\lambda}_l \tilde{\lambda}_t^2
		- \frac{81 - 344\zeta^2}{135} \tilde{\lambda}_t^3 \\
	\frac{d\tilde{u}}{d\ell} &= \epsilon\tilde{u}
		- \frac{34}{5} \tilde{u}^2
		+ \frac{104}{15} \tilde{u} \tilde{\lambda}_l^2
		- \frac{272}{45} \zeta \tilde{u} \tilde{\lambda}_l \tilde{\lambda}_t
		+ \frac{8(117 + 124\zeta^2)}{135} \tilde{u} \tilde{\lambda}_t^2 \\ &\qquad
		- \frac{32}{15} \tilde{\lambda}_l^4
		+ \frac{256}{45} \zeta \tilde{\lambda}_l^3 \tilde{\lambda}_t
		- \frac{16(3+16\zeta^2)}{45} \tilde{\lambda}_l^2 \tilde{\lambda}_t^2 \\ &\qquad
		+ \frac{64\zeta(9 + 16\zeta^2)}{405} \tilde{\lambda}_l \tilde{\lambda}_t^3
		- \frac{8(243 + 72\zeta^2 + 64\zeta^4)}{1215} \tilde{\lambda}_t^4 \;.
\end{aligned}$$




  Fixed point   $\zeta$             $\tilde{u}$                     $\tilde{\lambda}_l^2$                    $\tilde{\lambda}_t^2$              $\nu$                              $\alpha$
  ------------ ------------------- ------------------------------- ---------------------------------------- ---------------------------------- ---------------------------------- -------------------------
  G             $\mathbb{R}_{>0}$   $0$                             $0$                                      $0$                                $\frac12$                          $\frac\epsilon2$
  KS            $\mathbb{R}_{>0}$   $\frac{5\epsilon}{34}$          $0$                                      $0$                                $\frac12+\frac{25\epsilon}{204}$   $\frac{\epsilon}{102}$
  Fr-G          $\mathbb{R}_{>0}$   $\frac\epsilon2$                $\frac\epsilon2$                         $0$                                $\frac12 + \frac\epsilon4$         $-\frac\epsilon2$
  Fr-KS         $\mathbb{R}_{>0}$   $\frac{8\epsilon}{51}$          $\frac{\epsilon}{102}$                   $0$                                $\frac12+\frac{13\epsilon}{102}$   $-\frac{\epsilon}{102}$
  L             0                   $\approx 0.37\epsilon$          $0$                                      $\approx 0.37\epsilon$             $\approx \frac12 + 0.29\epsilon$   $\approx -0.66\epsilon$ 
  L${}^*$       0                   $\approx 0.14\epsilon$          $0$                                      $\approx 0.61\epsilon$             $\approx \frac12 + 0.08\epsilon$   $\approx 0.20\epsilon$ 
  S            $\approx 0.84$      $\approx 4.00\epsilon$          $\approx 0.08\epsilon$                   $\approx 2.56\epsilon$             $\approx \frac12 + 1.56\epsilon$   $\approx -5.75\epsilon$

  Table: Fixed points of the classical ferroelectric transition coupled to an isotropic elastic medium, with values of the dimensionless couplings,
  as well as critical exponents $\nu$ and $\alpha$. {#tbl:classical-ferroelectric-fixed-points}


In the case $\tilde{\lambda}_t = 0$ the equations for the couplings become independent of $\zeta$,
we can define
$$
	\bar{u} = \tilde{u} - \tilde{\lambda}_l^2
$$
and obtain equations
$$\begin{aligned}
	%\frac{d\zeta}{d\ell} &= \zeta \tilde{\lambda}_l^2 \\
	\frac{d\bar{u}}{d\ell}\big|_{\lambda_t = 0} &= \epsilon\bar{u}
		- \frac{34}{5} \bar{u}^2 \\
	\frac{d\tilde{\lambda}_l^2}{d\ell}\big|_{\lambda_t = 0} &= \epsilon \tilde{\lambda}_l^2
		- \frac{20}{3} \bar{u}\tilde{\lambda}_l^2
		- 2 \tilde{\lambda}_l^4 \;.
\end{aligned}$$
which have the Fisher-renormalized Gaussian (Fr-G)
and Fisher-renormalized Khmelnitskii-Shneerson (Fr-KS) fixed points,
each with the corresponding renormalized critical exponents.

![RG flow of the classical elastic ferroelectric for small shear modulus, $\zeta << 1$.
  Shown are the $\tilde{\lambda}_l = 0$ plane and the $\tilde{\lambda}_t = 0$ plane, both of which have no out-of-plane flow.
  The G and WF fixed points are marked on the axis of vanishing coupling.
  The Fisher-renormalized fixed points exist in the plane of vanishing shear coupling
  but are both unstable with respect to infinitesimal $\tilde{\lambda}_t$.
  The L and L${}^*$ fixed points are shown in the plane of vanishing $\lambda_l$,
  L${}^*$ is stable in all directions. S is not shown since it is at finite $\zeta$](figures/classical_fe_rg_flow_3d_mod.png){#fig:rg_flow_classical_fe_3d width=90%}

Note that the converse case of finite $\tilde{\lambda}_t$ with vanishing longitudinal coupling $\tilde{\lambda}_l = 0$ is in general not stable,
since $d\tilde{\lambda}_l/d\ell$ remains in general non-zero, with its sign depending on the sign of $\tilde{u} - \tilde{\lambda}_t^2$.
$$
	\frac{d\tilde{\lambda}_l}{d\ell}\big|_{\lambda_l = 0} = \frac45 \zeta \tilde{\lambda}_t (\tilde{u} - \tilde{\lambda}_t^2) \;.
$$
However, the flow in $\lambda_l$ is small for small values of $\zeta$.

In the limit $\zeta \ll 1$ we can reframe the equations in the variable
$$
	\bar{\bar{u}} = \tilde{u} - \tilde{\lambda}_l^2 - \frac{61 - \sqrt{1945}}{74} \tilde{\lambda}_t^2
$$
where the coefficient of the last term is chosen such that the $\tilde{\lambda}_t^4$ in $d\bar{\bar{u}}/d\ell$ vanishes.
The resulting RG flow equations are
$$\begin{aligned}
	\frac{d\tilde{\lambda}_l^2}{d\ell}\big|_{\zeta \to 0} &= \epsilon \tilde{\lambda}_l^2 - \frac{20}{3} \bar{\bar{u}}\tilde{\lambda}_l^2
		- 2 \tilde{\lambda}_l^4 - \frac{1229 - 25\sqrt{1945}}{555} \tilde{\lambda}_l^2 \tilde{\lambda}_t^2 \\
	\frac{d\tilde{\lambda}_t^2}{d\ell}\big|_{\zeta \to 0} &= \epsilon \tilde{\lambda}_t^2
		- \frac{28}{15} \bar{\bar{u}}\tilde{\lambda}_t^2 - \frac{760 - 7\sqrt{1945}}{555} \tilde{\lambda}_t^4 \\
	\frac{d\bar{\bar{u}}}{d\ell}\big|_{\zeta \to 0} &= \epsilon\bar{\bar{u}} - \frac{34}{5} \bar{\bar{u}}^2
		- \frac{8(190 - 11\sqrt{1945})}{555} \bar{\bar{u}} \tilde{\lambda}_t^2 + \frac{24}{5} \tilde{\lambda}_l^2\tilde{\lambda}_t^2 \;.
\end{aligned}$$
These equations have additional fixed points at vanishing $\tilde{\lambda}_l = 0$ but finite $\tilde{\lambda}_t$,
which have been added to [@tbl:classical-ferroelectric-fixed-points].
These fixed points exist only at $\zeta = 0$, a vanishing shear modulus,
which corresponds to a liquid state,
and we call them the L and L${}^*$.

Additionally, we find a fixed point at finite $\zeta$ and finite shear coupling,
which we call the S fixed point.

<!--TODO: imporve clarity-->
By expanding the RG equations around the individual fixed points we can learn about their stability.
This way we can show that the Fr-KS fixed point, which would be stable in the case $\tilde{\lambda}_t = 0$,
is unstable with respect to shear coupling.
This can be seen in the form of a negative eigenvalue in the linearized equations,
but we can also solve the non-linear problem numerically.
In [@fig:classical-fe-frks-shear] the RG trajectory for initial values at the KS fixed point plus a small shear coupling is shown.
The asymptotic flow depends on the initial value of $\zeta$.
If $\zeta_0$ is small the flow is towards the L${}^*$ fixed point.
In this scenario, the longitudinal coupling $\tilde{\lambda}_l$ quickly goes to zero,
while the transversal coupling $\tilde{\lambda}_t$ approaches a finite value $\tilde{\lambda}_t^*$.
Thus $\zeta$, and with it the transversal phonon velocity and the shear modulus,
vanishes with a power law, where the exponent is determined by $\tilde{\lambda}_t^*$.
If on the other hand, $\zeta_0$ is above some critical value,
$\tilde{\lambda}_t$ grows exponentially and the couplings diverge at a finite RG scale.

The L${}^*$ fixed point is stable in all directions within the classical theory,
indicating that within its basin of attraction, the asymptotic flow is similar to the example outlined above for small $\zeta_0$.
This is supported by another numerical solution, shown in [@fig:classical-fe-ee-zeta],
with initial values around the repulsive fixed point S,
which is the only one that exits at both finite shear coupling and finite $\zeta$.
If $\zeta_0$ is slightly smaller than the fixed point value at S, the flow is again towards L${}^*$,
while for slightly larger $\zeta_0$ we encounter an instability at a finite RG scale.

![Numerical solutions of the classical RG equations for small perturbations around the Fr-KS fixed point with a shear coupling $\tilde{\lambda}_{t,0} = 0.01$.
  The upper panel has $\zeta_0 = 0.4$ in which case the system quickly approaches L${}^*$, and the lower panel has $\zeta_0 = 0.7$ for which the system becomes unstable at a finite RG scale because $\tilde{u}$ diverges.](figures/fe_rg_example_FrKS_shear.pdf){#fig:classical-fe-frks-shear width=77%}

![Numerical solutions of the classical RG equations for small perturbations around the S fixed point in $\zeta$ direction.
  Initial values are $\zeta_0 = \zeta^* - 0.01$ in the upper panel and $\zeta_0 = \zeta^* - 0.01$ in the lower one.](figures/fe_rg_example_EE_zeta.pdf){#fig:classical-fe-ee-zeta width=77%}


## Isotropic elastic ferroelectric quantum phase transition {#sec:quantum-ferroelectric}

The equations describing the quantum critical ferroelectric seem much more complicated.
However, the phase diagram is much simpler as indicated by the smaller number of fixed points.
The G and KS fixed points are still present at $\lambda_1 = \lambda_2 = 0$ independent of the values of $\eta$ and $\zeta$.
Thus each represents a sheet in the 5-dimensional parameter space,
on which the flow vanishes.
One can find only one other fixed point
$$
	\vr^* \approx 0.73, \quad
	\zeta^* \approx 0.84, \quad
	\tilde{\lambda}_l^* \approx \pm 0.26\sqrt{\epsilon}, \quad
	\tilde{\lambda}_t^* \approx \pm 1.47\sqrt{\epsilon}, \quad
	\tilde{u}^* \approx 2.03\epsilon
$$
or rather two fixed points, since the sign of the elastic coupling is ambiguous.
Notably, $\zeta^* < \sqrt{3}/2$ is below the threshold of macroscopic stability,
meaning that the fixed point is accessible for both open and pinned boundary conditions.

From an expansion of the RG equation around the fixed points, we can determine the matrix
$$
    \frac{d}{d\ell} \begin{pmatrix} \delta \vr \\ \delta \zeta \\ \delta \tilde{\lambda}_1 \\ \delta \tilde{\lambda}_2 \\ \delta \tilde{u} \end{pmatrix}
        \approx \begin{pmatrix}
			0.19\epsilon & -0.19\epsilon & \pm0.28\epsilon^{\frac12} & \pm0.11\epsilon^{\frac12} & 0 \\
			0 & 2.30\epsilon & \mp0.43\epsilon^{\frac12} & \mp0.17\epsilon^{\frac12} & 0 \\
			\pm0.74\epsilon^{\frac32} & \pm5.97\epsilon^{\frac32} & -3.01\epsilon & -3.19\epsilon & -1.75\epsilon^{\frac12} \\
			\mp0.70\epsilon^{\frac32} & \mp5.38\epsilon^{\frac32} & -0.10\epsilon & 2.75\epsilon & 2.74\epsilon^{\frac12} \\
			7.60\epsilon^2 & 12.79\epsilon^2 & 3.36\epsilon^{\frac32} & -13.80\epsilon^{\frac32} & -11.89\epsilon \end{pmatrix}
        \begin{pmatrix} \delta \vr \\ \delta \zeta \\ \delta \tilde{\lambda}_1 \\ \delta \tilde{\lambda}_2 \\ \delta \tilde{u} \end{pmatrix} \;,
$$
and since of the eigenvalues, two are positive and three are negative,
we conclude that the fixed points are repulsive.
From [@eq:ferroelectric-rg-equations-Zrc] we can extract the critical exponent, which are
$$
	\nu \approx 2 - 3.69\epsilon \qquad
	\eta \approx -0.96\epsilon
$$
which corresponds to an $\alpha \approx -3.19\epsilon$.

Much like the classical theory the KS fixed point becomes unstable with respect to elastic coupling,
as we have already seen in the $\lambda_2 = 0$ case.
We therefore conclude that there are no stable fixed points.

We use repulsive fixed point at finite elastic coupling as a starting point
to determine the fate of the system with numerical solutions, see [@fig:feq-nfp-zeta].
If $\zeta_0$ is slightly smaller than $\zeta^*$ then the flow is towards $\zeta = 0$.
This point is reached at a finite RG scale and the shear coupling $\tilde{\lambda}_t$ diverges at this point,
indicating a microscopic instability at which the transversal phonon velocity $c_t$ vanishes.
As discussed before this is associated with a solid-liquid transition.

If $\zeta_0$ is slightly larger than $\zeta^*$ the result is quite different.
In this scenario, $\zeta$ grows and finally diverges at a finite RG scale, along with all couplings $\tilde{\lambda}_l$, $\tilde{\lambda}_t$, and $\tilde{u}$.
Looking at the results of the equivalent numerical experiment for dimensionful parameters,
we can find that this divergence corresponds to both the longitudinal phonon velocity $c_l$ and the critical velocity $c$ vanishing.
In the case of open boundary conditions, the vanishing bulk modulus will trigger an isostructural transition already before that point.
If pinned boundary conditions are applied the microscopic instability is reached.
The vanishing of the critical velocity is generally associated with a Lifshitz point.
To describe such a point appropriately higher gradients up to $\O(q^4)$ must be considered in the action.

![Examples of the RG flow of a quantum critical elastic ferroelectric around the finite coupling fixed point.
  The upper panel is for $\zeta_0 = \zeta^* - 0.01$, where the flow is eventually to $\zeta = 0$. The lower panel is for $\zeta_0 = \zeta^* + 0.01$, where $\zeta$ diverges along with the couplings.](figures/feq_rg_example_nfp.pdf){#fig:feq-nfp-zeta width=90%}

<!--TODO: conclusion, further research is needed-->
