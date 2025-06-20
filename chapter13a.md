classical-criticality-review\def\E{\mathcal{E}}


# Tricritical elasticity

Usually, phase transitions can be reached by tuning a single exponential knob, 
such as temperature $T$ or pressure $P$, which is connected to the tuning parameter $r$.
The dependence of the other parameters on the knobs is, in general, not important,
since at the critical point $r(T_c) = 0$ the other parameters will remain finite
and thus will only change slowly
if we restrict ourselves to a sufficiently small interval around the critical point.

If, however, we can tune two parameters such that both the tuning parameter $r(P_c, T_c) = 0$
and the quartic interaction $u(P_c, T_c) = 0$ vanish,
then the critical behavior around this point is changed considerably.
Such a point in the phase diagram is called a *tricritical point*.

In the vicinity of the tricritical point, the critical fluctuations are described
by an action that includes the next leading order after the vanishing quartic interaction,
namely a $\phi^6$ term
$$
	\mathcal{S}_0 = \int d^dx \left(\frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2
		+ u \phi^4 + v \phi^6\right) \;.
$$
From a simple scaling analysis, one can see that the $\phi^6$ interaction $v$ is marginal in $d = 3$ dimensions.
Thus, the classical tricritical point is already at the upper critical dimension,
in $d = 3$ spatial dimensions,
and we can expect mean field theory to accurately predict the universal critical behavior
up to logarithmic corrections [@Riedel_1972].

Of course, for small but finite $u$ this is not true.
Nonetheless, for simplicity, we look at the problem only in terms of the Landau theory
$$
	\F_0^\mathrm{MF} = r \phi_0^2 + u \phi_0^4 + v \phi_0^6 + \dots \;,
$$
We may get rid of $v$ by defining $\tilde{r} = r/v$, $\tilde{u} = u/v$,
and $\tilde{\F}_0^\mathrm{MF} = \F_0^\mathrm{MF}/v$. We define $\psi_0 = \phi_0^2$
$$
	\tilde{\F}_0^\mathrm{MF} = \tilde{r} \psi_0 + \tilde{u} \psi_0^2 + \psi_0^3
$$ {#eq:psi-free-energy}
Note that the symmetry of $\psi_0$ is different from $\phi_0$,
because $\psi_0 > 0$ by definition and odd powers enter the Landau functional.

At $\tilde{r} < 0$ the system is always in the ordered phase
and a sign change in $u$ does not make a qualitative difference.
If $\tilde{r} > 0$ however, then there will be a first-order transition as a function of $\tilde{u}$
as a result of the $\psi_0^3$ potential
at a critical value $\tilde{u}_c$ given by $\tilde{u}_c^2/4 = \tilde{r}$.
If $\tilde{r} = 0$ then we have a second order transition at $\tilde{u}_c = 0$.
This is the tricritical point,
since it lies on the border between a first order ($\tilde{u} < 0$) and second order ($\tilde{u} >0$) transition,
With the inclusion of the linear term in the free energy $h \phi_0$,
the second-order line splits into two second-order lines, see [@fig:tricritical-phase-diagram],
which is where the tricritical point gets its name.

<div id="fig:tricritical-phase-diagram">
![](figures/tricritical_landau_potential.pdf){#fig:tricritical-phase-diagram-a width=44%}
![](figures/tricritical_phase_diagram_3d.pdf){#fig:tricritical-phase-diagram-b width=50%}

(a) Landau potential for the order parameter $\phi_0$ at $h = 0$.
The upper panel shows the case $u > 0$, where as a function of $r$ the minimum splits continuously,
while in the lower panel, where $u > 0$, a local minimum at finite $\phi_0$ becomes the global minimum at the transition, causing a jump in the order parameter.
(b) Phase diagram near the tricritical point as a function of $u$, $r$ and $h$.
</div>

We calculate the exponent $\alpha_t$ at the tricritical point.
In the ordered phase $\psi_0$ is given by
$$
	\psi_0 = \frac13 \left(\sqrt{\tilde{u}^2 - 3\tilde{r}} - \tilde{u}\right) \;.
$$
Inserting this into free energy [@eq:psi-free-energy] and setting $u = 0$ we obtain
$$
	\F_0^\mathrm{MF}(r < 0, u=0) = \frac{5(-\tilde{r})^\frac32}{3\sqrt{3}} \;.
$$
The specific heat can be calculated from the second derivative,
which has the critical exponent $\alpha_t = \frac12$.

More generally, when not dealing with a mean-field theory,
but instead, some model that on the second order transition line has the critical exponent $\alpha > 0$,
like for example the Ising model in 3 dimensions,
we can write the singular part of the free energy as
$$
	\F_0(r, u) = -A r^{2-\alpha} \Phi\left(\frac{u}{r^\varphi}\right)
$$
where $\varphi$ is a crossover exponent and the scaling function $\Phi$ needs to have the limits
$$
	\Phi\left(x\right) = \begin{dcases}
		x^{\frac{\alpha_t - \alpha}{\varphi}} & x \ll 1 \\
		\mathrm{const.} & x \gg 1 \;.
	\end{dcases}
$$
Such that in the vicinity of the tricritical point $\F_0(r, u \ll r^\varphi) \sim r^{2-\alpha_t}$,
while when approaching the second order transition line sufficiently far away from the tricritical point $\F_0(r, u \gg r^\varphi) \sim r^{2-\alpha}$.
In 3 dimensions it of course still holds that $\alpha_t = \frac12$.

The inclusion of a quadratic elastic coupling $\strain \phi^2$
can now be handled with the Larkin-Pikin procedure that was outlined in [@sec:larkin-pikin-mechanism].
Integrating out strain is not affected by the inclusion of the $\phi^6$ term.
We consider the action
$$
	\mathcal{S} = \mathcal{S}_0 + \int d^dx \left(\lambda \phi^2 \tr\{\strain\}
            + \frac12 \left(K - \frac2d\, \mu\right) \tr\{\strain\}^2 + \mu \tr\{\strain\strain\}\right)
$$
and integrate out strain.
As we have discussed in [@sec:classical-criticality-review] the result depends on boundary conditions.

For open boundary conditions (constant pressure)
we obtain after performing the Hubbard-Stratonovich transformation
the effective Landau potential of the strain variable $\E$
$$
	\mathcal{V}(\E) = \F_0\left(r - \lambda \E, u - \frac{\lambda^2}{2\rho c_l^2}\right)
		+ \frac{\E^2}{2}\left(\frac1K - \frac{1}{\rho c_l^2}\right) \;.
$$
Note that the renormalization of $u$ does not depend on $\E$,
thus $u$ is simply shifted by the elastic coupling.
The reasoning from [@sec:larkin-pikin-mechanism] applies without modification.
Assuming $\alpha > 0$, at constant pressure
the second order transition becomes first order.
The phase diagram in [@fig:tricritical-phase-diagram] is now modified such that
there are two disconnected second-order lines at finite field $h$
and there is no tricritical point.

For pinned boundary conditions (constant volume) we have Fisher renormalized exponents
for both $\alpha$ and $\alpha_t$, meaning
$$
	\alpha_t' = - \frac{\alpha_t}{1-\alpha_t} = -1 \;.
$$
The singularity in the specific heat at the tricritical point is thus completely suppressed.

<!--
   -TODO: phase diagram with two disconnected lines
   -
   -for $\alpha < 0$ (Heisenberg)
   -however, $\alpha_t$ is still positive
   -If the TCP was still there then Larkin-Pikin would kick in and shift it, but same goes for the shifted TCP,
   -thus TCP must also disappear at constant pressure
   -->
