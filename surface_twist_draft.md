# Surface twists in chiral magnets

$$
    \mathcal{H} = A(\partial_i\m)^2 + D\m\cdot(\nabla\times\m) - K (\e_a\cdot\m)^2 - \h\cdot\m
$$

## Surface twist in the field polarized phase
* $\h \parallel \e_a \parallel \y$, $\s \parallel \x$
* Ansatz
  $$
    \m = (\sin\theta(x), \cos\theta(x), 0)^T
  $$
  Can be written as rotation matrix times bulk state $R_\s(\theta(\s\cdot\r))\m_0$.
* if $K = 0$ then sin-Gordon-equation
  $$
    2A\theta'' = h \sin\theta
  $$
  BCs $\theta'(0) = D/(2A)$, $\theta(x\to\infty) = 0$
  $$
    \theta(x) = 4\arctan\left( e^{-\sqrt{\frac{h}{2A}} (x-x_0)} \right)
  $$
  where $x_0 = - \sqrt{h/(2A)} \acosh(2\sqrt{2Ah/D^2})$
* if $K \neq 0$ then double sine-Gordon-equation
  $$
    2A\theta'' = h \sin\theta + K \sin^2\theta
  $$
  see Müller et al.
* Something about bound magnon states?

## Surface twist in the helical phase
* $h = 0$, $\s \parallel \z$, maybe $\e_a \parallel \x$, $K < 0$ to stablize helix?
* ansatz
  $$
    \m = (\sin\chi(z), \sin\chi(z)\cos(Q x), \sin(Qx))^T
  $$
  Can be written again in rotation matricies $R_\s(\theta(\s\cdot\r)) R_\q(\theta(\q\cdot\r)) \m_0$.
  $m_0$ here is a constant vector tilted by cone angle, e.g. $\m_0 = (\cos\theta, \sin\theta, 0)^T$.
* Result is again a sine-Gordon-equation
  $$
    2A\chi'' = h\sin\chi
  $$
* TODO: when using conical ansatz this can include the FP state as the $\theta = 0$ case,
  maybe merge sections
* TODO: maybe cite marias thesis?

## Surface twist in the skyrmion phase
* $\s \parallel \h \parallel \e_a \parallel \z$
* Ansatz: triple-q-state
  $$
    \m(\r) = \sum_q \left( (\hat{\q} \sin\chi(z) + \z\times\hat{\q} \cos\chi(z)) \sin(\q\cdot\r)
        + \z \cos(\q\cdot\r) \right)
  $$
  TODO: check if definition of $\chi$ fits convention
* Result is again a sine-Gordon-equation
  $$
    2A\chi'' = 2 D Q \sin\chi
  $$
  BC is $\chi'(0) = -D/(2A)$
* Assuming $Q = D/(2A)$ we get
  $$
    \chi'' = 2 Q^2 \sin\chi
  $$
* Solution goes like
  $$
    \chi(z) = 4\arctan\left( e^{-\sqrt2Q(z-z_0)} \right)
  $$
  with a length scale $L_\text{twist} = 1/(\sqrt2Q)$
* Here the twist is independent of the magnetic field. This is because
  the twist is pruely in plane for Bloch-type DMI and, contrary to the FP and
  helix setup the magnetic field is perpendicular to the surface.

# Second order effects on the skyrmion surface twist

## Dipolar interaction
* Result of oommf/mumax3 calculation

## Magnetoelastic coupling
* Result of fenics_me calculation
* Infuence is of order $\lambda^2/C$
* Transition to FP state when $\lambda^2/C$ gets large
