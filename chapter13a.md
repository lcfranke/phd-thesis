\def\E{\mathcal{E}}

# Tricritical elasticity

To explore the theory of classical transition coupled to elasticity further
we discuss the particularly interesting case of the tricritical point.
The topic was investigated in TODO: citation.

Landau theory at zero external field $h = 0$
$$
	\F = r \phi_0^2 + u \phi_0^4 + w \phi_0^6
$$
We may get rid of $w$ by defining $\tilde{r} = r/w$ and $\tilde{u} = u/w$.
with $\psi_0 = \phi_0^2$
$$
	\F = \tilde{r} \psi_0 + \tilde{u} \psi_0^2 + \psi_0^3
$$
<!--TODO: tildes-->
where now $r$ plays the role of an external field for $\psi_0$ and $u$ is acting as a tuning parameter.
Note that the symmetry of $\psi_0$ is different from $\phi_0$,
because $\psi_0 > 0$ by definition and odd powers are enter the Landau functional.

At $r < 0$ the system is always in the ordered phase
and a sign change in $u$ does not make a qualitative difference.
If $r > 0$ however, then there will be a first order transition as a function of $u$
as a result of the $\psi_0^3$ potential
at a critical value $u_c$ given by $u_c^2/4 = r$.
If $r = 0$ then we have a second order transition at $u_c = 0$.
This is the tricritical point.

<!--TODO: phase diagram figure-->

In the ordered phase $\psi_0$ is given by
$$
	\psi_0(r, u) = \frac13 \left(\sqrt{u^2 - 3r} - u\right)
$$


Include fluctuations
$$
	\mathcal{S} = \int d^dr \left(\frac{r}{2} \phi^2 + \frac{c^2}{2} (\nabla\phi)^2
		+ u \phi^4 + w \phi^6\right)
$$
where $w$ is marginal in $d = 3$ dimensions.
Result is some free energy $\F_0(r, u)$

Now add quadratic coupling $\strain \phi^2$ and integrate out strain.
The procedure works the same as in [@sec:larkin-pikin-mechanism].
This leads to an effective Landau theory of the strain variable $\E$
$$
	\F(r, u, \E) = \F_0\left(r - \lambda \E, u - \frac{\lambda^2}{2\rho c_l^2}\right) - \frac{\E^2}{2}\left(\frac1K - \frac{1}{\rho c_l^2}\right)
$$
From the fact that the renormalization of $u$ does not depend on $\E$ follows that at constant $u$,
the critical behavior is unchanged.

TODO: open questions

* What is the universality class of the elastic tricritical point as a function of the rigid class?
* Including field $h$?
