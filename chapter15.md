# Ferroelectric quantum criticality

* cite Khmel'nitskii&Shneerson 1971 for temperature dependence

* combination of previous result for quantum criticality on compressible lattice with dipolar interaction

## Microscopic model from anharmonic lattice coupling
Naturally, one might ask what happens when the expansion of the interatomic potential
[@eq:potential-expansion-quadratic] is taken further than the harmonic approximation.
This is relevant beyond simple perturbation theory,
for example when considering a displacive ferroelectric transition,
where an optical phonon branch becomes soft.
To formulate a critical theory for the optical phonon modes
all terms that are relevant (or marginal) in the RG sense need to be included.
In 3+1 dimensions we therefore have to consider the 3rd and 4th order as well.

To simplify the notation a bit let us combine coordiante and index of the atom in the unit cell
to a single greek letter branch index, labeling the eigenmodes of the dynamical matrix.
<!--So $\alpha = 1, \dots, d$ refers to the acoustic branches while higher indices are optical branches.
    (This is not quite true bc branches are not the same as (atom, direction))-->
$$
\begin{aligned}
    U(\{\r\}) &= \frac12 \sum_{m,n} \sum_{\alpha,\beta}
            \left(\frac{\partial^2 U}{\partial r_{m,\alpha} \partial r_{n,\beta}}\right)_{\u = 0}
                u_{m,\alpha} u_{n,\beta} \\
        + \frac16 &\sum_{m,n,o} \sum_{\alpha,\beta,\gamma}
            \left(\frac{\partial^3 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma}}\right)_{\u = 0}
                u_{m,\alpha,i} u_{n,\beta} u_{l,\gamma} \\
        + \frac{1}{24} &\sum_{m,n,o,p} \sum_{\alpha,\beta,\gamma,\delta}
            \left(\frac{\partial^4 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma} \partial r_{p,\delta}}\right)_{\u = 0}
                u_{m,\alpha} u_{n,\beta} u_{o,\gamma} u_{p,\delta}
        + \mathcal{O}(u^5)
\end{aligned}
$$

In analogy to the dynamical matrix we define the coupling tensors
$$
    \Lambda_{mno,\alpha\beta\gamma} = \frac{1}{\sqrt{m_\alpha m_\beta m_\gamma}}
        \left(\frac{\partial^3 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma}}\right)_{\u = 0}
$$
and
$$
    V_{mnop,\alpha\beta\gamma\delta} = \frac{1}{\sqrt{m_\alpha m_\beta m_\gamma m_\delta}}
        \left(\frac{\partial^4 U}{\partial r_{m,\alpha} \partial r_{n,\beta} \partial r_{o,\gamma} \partial r_{p,\delta}}\right)_{\u = 0}
$$
Once again we can make use of translational invariance and Fourier transform the resulting tensors
$$
    \Lambda_{mno,\alpha\beta\gamma}
        \to \Lambda_{\alpha\beta\gamma}(\q_1, \q_2, \q_3)
            \delta(\q_1 + \q_2 + \q_3)
$$
$$
    V_{mnop,\alpha\beta\gamma\delta}
        \to V_{\alpha\beta\gamma\delta}(\q_1, \q_2, \q_3, \q_4)
            \delta(\q_1 + \q_2 + \q_3 + \q_4)
$$
<!--The general Hamiltonian is then-->
<!--
   -$$
   -\begin{aligned}
   -    H &= \sum_{\q,\gamma} \pi_{\alpha,i}(\q)\pi_{\alpha,i}(-\q) + \sum_{\q,\alpha,i} D_{\alpha\beta,ij}^2(\q) u_{\alpha,i}(\q) u_{\alpha,i}(-\q) \\
   -        &+ \sum_{\q_1,\q_2} \sum_{\alpha\beta\gamma} \sum_{i,j,k} \Lambda_{\alpha\beta\gamma,ijk}(\q_1,\q_2) u_{\alpha,i}(\q_1) u_{\beta,j}(\q_2) u_{\gamma,k}(-\q_1-\q_2) \\
   -        &+ \sum_{\q_1,\q_2,\q_3} \sum_{\alpha\beta\gamma\delta} \sum_{ijkl} V_{\alpha\beta\gamma\delta,ijkl}(\q_1,\q_2,\q_3) u_{\alpha,i}(\q_1) u_{\beta,j}(\q_2) u_{\gamma,k}(\q_3) u_{\delta,l}(-\q_1-\q_2-\q_3)
   -\end{aligned}
   -$$
   -->
<!--
   -$$
   -\begin{aligned}
   -    H &= \sum_{\q,\gamma} \left(\pi_{\gamma}(\q)\pi_{\gamma}(-\q) + \omega_{\gamma}^2(\q) \bar{u}_\gamma(\q)\bar{u}_\gamma(-\q)\right) \\
   -        &+ \sum_{\q_1,\q_2} \sum_{\alpha\beta\gamma} \sum_{ijk} \bar{\Lambda}_{\alpha\beta\gamma,ijk}(\q_1,\q_2) \bar{u}_\alpha(\q_1) \bar{u}_\beta(\q_2) \bar{u}_\gamma(-\q_1-\q_2) \\
   -        &+ \sum_{\q_1,\q_2,\q_3} \sum_{\alpha\beta\gamma\delta} \sum_{ijkl} \bar{V}_{\alpha\beta\gamma\delta}(\q_1,\q_2,\q_3) \bar{u}_\alpha(\q_1) \bar{u}_\beta(\q_2) \bar{u}_\gamma(\q_3) \bar{u}_\delta(-\q_1-\q_2-\q_3)
   -\end{aligned}
   -$$
   -->

TODO: assumption is that tensors are analytic functions of q

The momentum dependent parts of $V$
will only generate terms that are irrelevant in the RG sense.
Therefore we only consider the momentum independent part
$$
    V_{\alpha\beta\gamma\delta}(\q_1, \q_2, \q_3, \q_4) \simeq v_{\alpha\beta\gamma\delta} + \mathcal{O}(q^2)
$$
<!--TODO: Why does $v$ not depend on $\hat{q}$?-->
We indicate that the first order negelected is quadratic,
because the linear order would violate inversion symmetry.
From the definition of $V$ and $\Lambda$ in terms of derivatives of $U$
and the fact that we can arbitrarily change the order of derivatives
we can infer that they are symmetric with respect to exchange of branch indices
or more specificly
$$
    v_{\alpha\beta\gamma\delta} = v_{P(\alpha\beta\gamma\delta)}
$$
for any permutation $P$.
If the crystal lattice under consideration has cubic symmetry,
<!--
   -the space coordiantes can be permutated independently of the atom indices
   -and therefore
   -$$
   -    v_{(\alpha,x)(\beta,y)(\gamma,k)(\delta,l)} = 
   -$$
   -->
<!--(actually only mirror symmetry with respect to each basis vector is needed)-->
then $v$ is of the form
$$
    v_{\alpha\beta\gamma\delta}
        = \frac13 v_1 (\delta_{\alpha\beta}\delta_{\gamma\delta}
            + \delta_{\alpha\gamma}\delta_{\beta\delta}
            + \delta_{\alpha\delta}\delta_{\beta\gamma})
        + v_2 g_{\alpha\beta\gamma\delta}
$$
actually it should be (using inversion symmetry in each direction indiviually)
$$
    v_{\alpha\beta\gamma\delta,ijkl}
        = \frac13 v^\mathrm{iso}_{\alpha\beta\gamma\delta} (\delta_{ij}\delta_{kl}
            + \delta_{ik}\delta_{jl}
            + \delta_{il}\delta_{jk})
        + v^\mathrm{an}_{\alpha\beta\gamma\delta} g_{ijkl}
$$
where $g_{\alpha\beta\gamma\delta} = 1$ if $\alpha = \beta = \gamma = \delta$ and zero otherwise.

Inversion symmetry
$$
    \Lambda_{\alpha\beta\gamma}(\q_1, \q_2, \q_3) = \Lambda_{\alpha\beta\gamma}(-\q_1, -\q_2, -\q_3)
$$
Exchange of derivatives
$$
    \Lambda_{\alpha\beta\gamma}(\q_1, \q_2, \q_3) = \Lambda_{\beta\alpha\gamma}(\q_2, \q_1, \q_3)
$$
In combination
$$
    \Lambda_{\alpha\beta\beta}(0, \q, -\q) = 0
$$

With a similar argument as for the fourth order we can see that for the acoustic modes
$$
    \Lambda_{ijk}(\q_1, \q_2)
        = \sum_{n=1,2} \lambda_{ijkl} q_{n,l} + \mathcal{O}(q^3)
$$
where we omitted the momentum independent part,
since the resulting term would violate inversion symmetry,
as well as higher orders in $q$,
since they are irrelevant in the RG sense.

Next we will use the fact that contributions from $u(q=0)$ for acoustic modes can not appear in the final action,
because this part is actually undefined.
A constant contribution so an acoustic mode displacement $\langle u_\mathrm{ac} \rangle$
would be a shift of the whole system and is conventionally set to zero.
As a result the action can only depend on derivatives of $u_\mathrm{ac}$.
$$
\begin{aligned}
    H &= \sum_{\q,\gamma} \left(\pi_{\gamma}(\q)\pi_{\gamma}(-\q) + \omega_{\gamma}^2(\q) \bar{u}_\gamma(\q)\bar{u}_\gamma(-\q)\right) \\
        &+ \lambda \sum_{\q_1,\q_2} \sum_{\alpha}^\text{acoustic} q_{1,\alpha} \bar{u}_\alpha(\q_1) \sum_\beta^\text{optical} \bar{u}_\beta(\q_2) u_\beta(-\q_1-\q_2) \\
        &+ \sum_{\q_1,\q_2,\q_3} \Big(
            v_1 \sum_{\alpha,\beta} \bar{u}_\alpha(\q_1) \bar{u}_\alpha(\q_2) \bar{u}_\beta(\q_3) \bar{u}_\beta(-\q_1-\q_2-\q_3) \\
            &\qquad\qquad+ v_2 \sum_{\alpha} \bar{u}_\alpha(\q_1) \bar{u}_\alpha(\q_2) \bar{u}_\alpha(\q_3) \bar{u}_\alpha(-\q_1-\q_2-\q_3)
            \Big)
\end{aligned}
$$
If we now rename the optical phonon branches to $\phi$ we can write in the Lagrangian framework
$$
\begin{aligned}
    S = \int d\tau\,d^dx &\Bigg(
        \sum_i u_i (-\partial_\tau^2 - c_i^2 \nabla^2) u_i
        + \sum_i \phi_i (-\partial_\tau^2 - s_i^2 \nabla^2 + \omega_0^2) \phi_i \\
        &+ \lambda_{ijkl} \,\phi_k \phi_l  \,\partial_i u_j
        + v_1 \sum_{i,j} \phi_i^2 \phi_j^2 + v_2 \sum_{i} \phi_i^4
            \Bigg) \\
      = \int d\tau\,d^dx &\Bigg(
        \sum_i u_i (-\partial_\tau^2 - c_i^2 \nabla^2) u_i
        + \sum_i \phi_i (-\partial_\tau^2 - s_i^2 \nabla^2 + \omega_0^2) \phi_i \\
        &+ \lambda_{12} \,\phi^2  \,\nabla\cdot u
        + 2\lambda_{44} \sum_{ij} \phi_i \phi_j  \,\partial_i u_j
        + (\lambda_{11} \!-\! \lambda_{12} \!-\! 2\lambda_{44}) \sum_i \phi_i^2  \partial_i u_i \\
        &+ v_1 \sum_{i,j} \phi_i^2 \phi_j^2 + v_2 \sum_{i} \phi_i^4
            \Bigg)
\end{aligned}
$$
in the isotropic case this amounts to
$$
\begin{aligned}
    S = \int d\tau\,d^dx \Bigg(&
        \sum_i u_i \left(-\partial_\tau^2 - c_i^2 \nabla^2\right) u_i
        + \sum_i \phi_i \left(-\partial_\tau^2 - s_i^2 \nabla^2 + \omega_0^2\right) \phi_i \\
        &+ \lambda_{12} \,\phi^2  \,\nabla\cdot u
        + 2\lambda_{44} \sum_{ij} \phi_i \phi_j  \,\partial_i u_j
        + v_1 \sum_{i,j} \phi_i^2 \phi_j^2
    \Bigg)
\end{aligned}
$$

## Quantum criticality in uniaxial ferroelectrics
* maybe

## Quantum criticality in spherically symmetric ferroelectrics
