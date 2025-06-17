\def\E{\mathcal{E}}


# Tricritical elasticity

Usually, phase transitions can be reached by tuning a single exponential knob, 
such as temperature $T$ or pressure $P$, which is connected to the tuning parameter $r$.
The dependence of the other parameters on the knobs is, in general, not important,
since at the critical point $r(T_c) = 0$ the other parameters will remain finite
and thus will only change slowly
if we restrict ourselves to a sufficiently small interval around the critical point.

If however we can tune two parameters such that both the tuning parameter $r(P_c, T_c) = 0$
and the quartic interaction $u(P_c, T_c) = 0$ vanish,
then the critical behavior may change dramatically.
Such a point in the phase diagram is called a *tricritical point*.

In the vicinity of the of the tricritical point the critical fluctuations at described
by an action that includes the next leading order after the vanishing quartic interaction,
namely a $\phi^6$ term
$$
	\mathcal{S} = \int d^dx \left(\frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2
		+ u \phi^4 + v \phi^6\right) \;.
$$
From a simple scaling analysis one can see that the $\phi^6$ interaction $v$ is marginal in $d = 3$ dimensions.
In fact, the classical tricritical point is already at the upper critical dimension,
in $d = 3$ spatial dimensions,
and we can expect mean field theory to accurately predict the universal critical behavior
up to logarithmic corrections [@Riedel_1972].

Of course for small but finite $u$ this is not true.
Nonetheless, for simplicity we look at the problem only in term of the Landau-theory
$$
	\F_0^\mathrm{MF} = r \phi_0^2 + u \phi_0^4 + v \phi_0^6 + \dots \;,
$$
We may get rid of $v$ by defining $\tilde{r} = r/v$, $\tilde{u} = u/v$,
and $\tilde{\F}_0^\mathrm{MF} = \F_0^\mathrm{MF}/v$. We define $\psi_0 = \phi_0^2$
$$
	\tilde{\F}_0^\mathrm{MF} = \tilde{r} \psi_0 + \tilde{u} \psi_0^2 + \psi_0^3
$$
<!--TODO: tildes-->
Note that the symmetry of $\psi_0$ is different from $\phi_0$,
because $\psi_0 > 0$ by definition and odd powers are enter the Landau functional.

At $r < 0$ the system is always in the ordered phase
and a sign change in $u$ does not make a qualitative difference.
If $r > 0$ however, then there will be a first order transition as a function of $u$
as a result of the $\psi_0^3$ potential
at a critical value $u_c$ given by $u_c^2/4 = r$.
If $r = 0$ then we have a second order transition at $u_c = 0$.
This is the tricritical point.

since it lies on the border between a first order ($u < 0$) and second order ($u >0$) transition,
which means that with inclusion of the linear term in the free energy $h \phi_0$,
the second order line splits into two second order line, see [@fig:tricritical-phase-diagram].


<div id="fig:tricritical-phase-diagram">
![](figures/tricritical_landau_potential.pdf){#fig:tricritical-phase-diagram-a width=44%}
![](figures/tricritical_phase_diagram_3d.pdf){#fig:tricritical-phase-diagram-b width=50%}

(a) Landau potential at $r = 0$.
(b) Phase diagram near the tricritical point.
</div>

In the ordered phase $\psi_0$ is given by
$$
	\psi_0 = \frac13 \left(\sqrt{\tilde{u}^2 - 3\tilde{r}} - \tilde{u}\right)
$$
Inserting into free energy at $u = 0$ gives
$$
	\F_0^\mathrm{MF}(r < 0, u=0) = \frac{5(-\tilde{r})^\frac32}{3\sqrt{3}}
$$
second derivative gives a singular specific heat with the critical exponent $\alpha_t = \frac12$.
More generally, when not dealing with a mean field theory, but instead some model that on the second order transition line has the critical exponent $\alpha$
we can write the free energy as
$$
	\F_0(r, u) = -A r^{2-\alpha} \Phi\left(\frac{u}{r^\varphi}\right)
$$
with the crossover exponent $\varphi$ and the scaling function $\Phi$ needs to have the limits
$$
	\Phi\left(x\right) = \begin{dcases}
		x^{\frac{\alpha_t - \alpha}{\varphi}} & x \ll 1 \\
		\mathrm{const.} & x \gg 1 \;.
	\end{dcases}
$$
TODO

The inclusion of a quadratic elastic coupling $\strain \phi^2$,
can now be handled with Larkin-Pikin procedure that was outlined in [@sec:larkin-pikin-mechanism].
Integrating out strain is not affected by the inclusion of the $\phi^6$ term.

TODO: constant volume vs. constant pressure
For constant strain we obtain the effective Landau theory of the strain variable $\E$
$$
	\F(r, u, \E) = \F_0\left(r - \lambda \E, u - \frac{\lambda^2}{2\rho c_l^2}\right)
		- \frac{\E^2}{2}\left(\frac1K - \frac{1}{\rho c_l^2}\right)
$$
From the fact that the renormalization of $u$ does not depend on $\E$ follows that at constant $u$,
the critical behavior is unchanged.

assuming $\alpha > 0$ (Ising)

Constant pressure: Second order transition becomes first order, phase diagram is now two disconnected second order lines, TCP disappears
Constant volume: Fisher renormalized exponents for both $\alpha$ and $\alpha_t$, thus $\alpha_t' < 0$

TODO: phase diagram with two disconnected lines

for $\alpha < 0$ (Heisenberg)
however, $\alpha_t$ is still positive
If the TCP was still there that Larkin-Pikin would kick in and shift it, but same goes for the shifted TCP,
thus TCP must also disappear at constant pressure
