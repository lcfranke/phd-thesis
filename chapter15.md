# Ferroelectric quantum criticality on an elastic lattice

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

## RG procedure in an isotropic ferroelectric

The minimal model is a spherically symmetric elastic medium coupled to a Lorentz invariant $\phi^4$ theory
for a three dimensional vector field $\phi = (\phi_x, \phi_y, \phi_z)$ representing the optical phonon branch
that becomes soft at the transition.
It couples to the strain tensor $\varepsilon$, representing the acoustic branch, with a generic quadratic term.
$$
\begin{aligned}
    \mathcal{S} = \int d^3r d\tau \Bigg[&
        \frac12 \phi^T \left( -\partial_\tau^2 - c^2 \nabla^2 + r \right) \phi + \frac{u}{4!} (\phi\cdot\phi)^2 \\
        &+ \lambda_1 \tr\{\varepsilon\} \phi^2 + 2\lambda_2 \phi^T\varepsilon\phi \\
        &+ \frac12 \left(\rho (\partial_\tau \mathbf{u})^2 + \kappa\tr\{\varepsilon\}^2 + 2\mu \tr\{\varepsilon\varepsilon\}\right) \Bigg]
\end{aligned}
$$
where $\mu$ is the shear modulus
and the bulk modulus is $K = \kappa + 2\mu/d$.

Since we have a spherically symmetric system we can split the
propagators in transversal and the longitudinal modes.
The bare propagator of the critical modes only has the transversal mode
(in the limit of strong dipolar interaction)
$$
   G^0_{ij}(q, \omega) = \frac{\delta_{ij} - n_i n_j}{\omega^2 + c^2q^2 + r} \;.
$$
For the acoustic phonons on the other hand we have both
$$
   D^0_{ij}(q, \omega) = \frac{n_i n_j}{\omega^2 + c_l^2q^2} + \frac{\delta_{ij} - n_i n_j}{\omega^2 + c_t^2q^2} \;.
$$
where $c_l^2 = (\kappa + 2\mu)/\rho$ and $c_t^2 = \mu/\rho$
are the longitudinal and transversal phonon velocity respectively.
For convenience we define a rank 4 tensor for the coupling
$$
    \lambda_{ijkl} = \lambda_1 \delta_{ij} \delta_{kl}
        + \lambda_2 (\delta_{ik} \delta_{jl} + \delta_{il} \delta_{jk})
$$
so the interaction can we written as
$$
    \lambda_1 \phi^2 + 2\lambda_2 \phi^T\varepsilon\phi =
        \lambda_{ijkl} \varepsilon_{ij} \phi_k \phi_l \;.
$$
In principal the same could be done with the critical self interaction,
with the difference that there all three combinations
($\delta_{ij} \delta_{kl}$, $\delta_{ik} \delta_{jl}$ and $\delta_{il} \delta_{jk}$) are weighted the same.
We will not bother with this
and instead include the different contractions in the combinatorial factors.

### Traceless strain coupling
The additional coupling term containing shear forces
$$
    \mathcal{L}_\mathrm{int,s} = 2\lambda_2 \phi^T\varepsilon\phi
$$
is not purely determined by shear strain.
One can see this by writing
$$
    \varepsilon = \frac1d \tr\{\varepsilon\} \one + \tilde{\varepsilon}
$$
where is $\tilde{\varepsilon}$ is the traceless version of the strain tensor,
given by inverting the above equation.
We can then rewrite the coupling as
$$
    \mathcal{L}_\mathrm{int} =
        \left(\lambda_1 + \frac2d\lambda_2\right)\tr\{\varepsilon\} \phi^2
        + 2\lambda_2 \phi^T\tilde{\varepsilon}\phi \;.
$$
So $\lambda_B = \lambda_1 + 2\lambda_2/d$ is the "bulk coupling", in analogy to the bulk modulus $K = \kappa + 2\mu/d$.
Later we will use $\lambda_B$ in some equations.

### Self energy corrections
In the diagrams, we represent the vertex of the critical self interaction ($u$)
with wavy lines to represent the different contractions.
For example
$$
\begin{aligned}
    \diagramPhiSelfEnergyV
        \quad&=\quad \diagramPhiSelfEnergyVTadpole
        \quad+\quad \diagramPhiSelfEnergyVRainbow \\
        &= \frac{u_0}{4!} \int_{q,\omega} \left(2\delta_{ij}G^0_{kk} + 4G^0_{ij}\right) \;.
\end{aligned}
$$
The phonon propagator on the other hand is represented by a dashed line.
With this the complete self energy correction to one-loop order for the critical field amounts to
$$
    \diagramPhiDressed \quad=\quad \diagramPhiBare \quad+\quad \diagramPhiSelfEnergyV \quad+\quad \diagramPhiSelfEnergyLL
$$
$$
\begin{aligned}
    Z_\phi^{-1} (\omega^2 + c^2 q^2 + r)\delta_{ll'} &= (\omega^2 + c_0^2 q^2 + r_0)\delta_{ll'}
        + 2\,\frac{u_0}{4!} \int_{q',\omega'} \left(2\delta_{ll'}G^0_{kk} + 4G^0_{ll'}\right)\\
        &- \frac{4}{\rho} \lambda^0_{ijkl} \lambda^0_{i'j'k'l'} \int_{q',\omega'} G^0_{kk'}(q'-q,\omega'-\omega) q'_i D^0_{jj'}(q',\omega) q'_{i'} \;.
\end{aligned}
$$
Here a factor of 2 was included to compensate for the $1/2$ prefactor in the Gaussian term of the action
and the last term includes an extra factor of $1/2$ because it is second order in the coupling.
The first of the two corrections can be readily calculated
by using for the angle integral over $\hat{n}$ the relation
$$
    \int_{\hat{n}} n_i n_j = \frac{S_d}{d} \delta_{ij}
$$ {#eq:angle-integral-2n}
where $S_d$ is the volume of the $d$-dimensional unit sphere
and inserting the well known result for the remaining integral in 3+1 dimensions
in cut-off regularization
$$
    \int_{q,\omega} \frac{1}{\omega^2 + c^2 q^2 + r} = \frac{K_4}{c^3} \left(\Lambda^2 - r \log\Lambda\right) + \text{const.}
$$
with $K_d = S_d/(2\pi)^d$.
As a result we obtain
$$
\begin{aligned}
    2\,\frac{u_0}{4!} \int_{q,\omega} \left(2\delta_{ij}G^0_{kk} + 4G^0_{ij}\right) =
        - \frac{K_4}{6c_0^3} \left(d + 1 - \frac2d\right) u_0 r_0 \log\Lambda \\
\end{aligned}
$$
The second correction to the self-energy is more involved since it depends on an external momentum and therefore contains projectors of the form
$$
    G^0_{ij}(q'-q,\omega'-\omega) \propto \left(\delta_{ij} - \frac{(q'-q)_i (q'-q)_j}{(q'-q)^2}\right)
$$
The full calculation can be found in a separate document,
here we simply give the result
$$
\begin{aligned}
    Z_\phi^{-1} &= 1 + \frac{16K_4}{3\rho} \left[
        \frac{3d-5}{2(d-1)} \frac{\lambda_1^2}{cc_l(c+c_l)^3}
            + \frac{\lambda_2^2}{cc_t(c+c_t)^3}
    \right]_0 \log\Lambda \\
    r &= r_0
        - \frac{K_4}{6c_0^3} \left(d + 1 - \frac2d\right) u_0 r_0 \log\Lambda \\
        &\qquad+ \frac{8K_4}{3\rho} \left[
        \frac{3d-5}{2(d-1)} \frac{2c + c_l}{c^3c_l(c+c_l)^2}\lambda_1^2
            + \frac{2c + c_t}{c^3c_t(c+c_t)^2}\lambda_2^2
    \right]_0 r_0 \log\Lambda \\
    c^2 &= c_0^2 + \frac{8K_4}{15\rho(d-1)}
        \bigg[
            \frac{(5d-9) c - 2c_l}{c_l(c+c_l)^3}\lambda_1^2 \\
            &\qquad\qquad\qquad\qquad+
                %\frac{24}{cc_l(c+c_l)}
                %    \left(\lambda_1 + \frac43 \lambda_2\right)\lambda_2 \\
                \frac{8}{cc_l(c+c_l)^2} \left((c+2c_l)\lambda_1 + 4 (c+c_l)\lambda_2\right)\lambda_2 \\
            &\qquad\qquad\qquad\qquad+
                %10\frac{(4d - 6)c^2 + (5d-9) cc_t + 2(d-2)c_t^2}{cc_t(c+c_t)^3}\lambda_2^2
                2\frac{(4d - 18)c^2 + (7d-33) cc_t + (4d-16)c_t^2}{cc_t(c+c_t)^3}\lambda_2^2
        \bigg]_0 \log\Lambda
\end{aligned}
$$
where for conciseness of notation we just put the index 0 behind the brackets
to mean that all parameters enclosed are bare parameters.

On the other hand, the acoustic phonon self-energy correction is given by
$$
\begin{aligned}
    \diagramUDressed \quad&=\quad \diagramUBare \quad+\quad \diagramUSelfEnergyLL \\
    \rho\omega^2 \delta_{ii'} + C_{ijki'} q_j q_k &= \rho_0 \omega^2 \delta_{ii'} + C_{0,ijki'} q_j q_k \\
        &\qquad- 2q_j q_{j'} \lambda_{0,ijkl} \lambda_{0,i'j'k'l'} \int_{q',\omega'} G^0_{kk'} G^0_{ll'} \;,
\end{aligned}
$$
where we express the propagator in terms of the elastic tensor $C$ analogous to $\lambda$ with
$$
    C_{ijkl} = \kappa \delta_{ij}\delta_{kl} + \mu (\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk})
$$
Using the relation
$$
    \int_{\hat{n}} n_i n_j n_k n_l
        = \frac{S_d}{d(d+2)} (\delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk})
$$
and [@eq:angle-integral-2n] as well as
$$
    \int_{q,\omega} \left(\frac{1}{\omega^2 + c^2 q^2 + r}\right)^2 = \frac{K_4}{c^3} \log\Lambda + \text{const.}
$$
we obtain
$$
\begin{aligned}
    \rho\omega^2 \delta_{il} &+ C_{ijkl} q_j q_k = \rho_0 \omega^2 \delta_{il} + C_{0,ijkl} q_j q_k \\
        &- \frac{K_4}{c_0^3} \Bigg[ \left(2(d - 1) \lambda_{0,1}^2
            + 8\,\frac{d-1}{d} \lambda_{0,1}\lambda_{0,2}
            + \frac{8}{d(d+2)} \lambda_{0,2}^2\right) \delta_{ij}\delta_{kl} \\
        &\qquad\qquad\qquad+ 4\frac{d^2 - 2}{d(d+2)} \lambda_{0,2}^2 (\delta_{ik}\delta_{jl}
            + \delta_{il}\delta_{jk}) \Bigg] q_j q_k \log\Lambda \;.
\end{aligned}
$$
In terms of the parameters $\kappa$ and $\mu$ used in the initial action this amounts to
$$
\begin{aligned}
    \kappa &= \kappa_0 - \frac{2K_4}{c_0^3} \left((d - 1) \lambda_{0,1}^2
        + 4\,\frac{d-1}{d} \lambda_{0,1}\lambda_{0,2}
        + \frac{4}{d(d+2)} \lambda_{0,2}^2\right) \log\Lambda \\
    \mu &= \mu_0 - \frac{4K_4}{c_0^3} \frac{d^2 - 2}{d(d+2)} \lambda_{0,2}^2 \log\Lambda
\end{aligned}
$$
while $\rho = \rho_0$ is not renormalized (there is no nontrivial $Z$ factor as there was for $\phi$).

## Vertex corrections
A similar procedure is used for the corrections on $u$, $\lambda_1$ and $\lambda_2$.
Here we have to be careful with the different contractions again,
for example
\def\DiagramScale{0.45}
$$
\begin{aligned}
    &\diagramVCorrectionVV{i}{j}{k}{l}
        = \diagramVCorrectionVVLoop{i}{j}{k}{l}{i'}{j'}{k'}{l'}
            + \diagramVCorrectionVVPenguin{i}{j}{k}{l}{i'}{j'}{k'}{l'}
            + \diagramVCorrectionVVBox{i}{j}{k}{l}{i'}{j'}{k'}{l'} \\
        &\quad= \frac12 \left(\frac{u_0}{4!}\right)^2 \left(
            2^3 \delta_{ij}\delta_{kl} \int_{q,\omega} G^0_{mn} G^0_{mn}
            + 2^5 \delta_{ij} \int_{q,\omega} G^0_{km} G^0_{ml}
            + 2^5 \int_{q,\omega} G^0_{ij} G^0_{kl}
        \right)
\end{aligned}
$$
and
$$
\begin{aligned}
    \diagramVCorrectionVLL{i}{j}{k}{l}
        &= \diagramVCorrectionVLLPenguin{i}{j}{k}{l}{i'}{k'}{j'}{l'}
        + \diagramVCorrectionVLLBox{i}{j}{k}{l}{i'}{k'}{j'}{l'} \\
        &= \frac{1}{2\rho} \frac{u_0}{4!} \lambda_{kk'mm'} \lambda_{ll'nn'}
            \!\int_{q,\omega}\!\! \left(2^4 \delta_{ij} G^0_{i'k'} G^0_{i'l'}
                + 2^5 G^0_{ik'} G^0_{jl'}\right) q_m D^0_{m'n} q_{n'} % \,.
\end{aligned}
$$
So in total for the dressed $u$-vertex we get
\def\DiagramScale{0.6}
$$
\begin{aligned}
    \diagramVDressed{}{}{}{} &\quad=\qquad
        \diagramVBare{}{}{}{}
        ~+~ \diagramVCorrectionVV{}{}{}{} \\
        &\quad~+~ \diagramVCorrectionVLL{}{}{}{}
        ~+~ \diagramVCorrectionLLLL{}{}{}{}
\end{aligned}
$$
$$
\begin{aligned}
    u &= u_0 - \frac{4}{4!} \left(d + 7 - \frac{12}{d} + \frac{12}{d(d+2)}\right) u_0^2 I_{20} \\
        &+ \frac8\rho \left[ \frac{3d^2 + d - 4}{d(d + 2)} \lambda_1^2 I_{21}(c_l)
        + \frac{d^2 + 3d - 4}{d (d + 2)} \lambda_2^2 I_{21}(c_t) \right]_0 u_0 \\
        &- \frac{4! \cdot 96}{4! \rho^2} \frac{d - 1}{d(d+2)} \bigg[(d + 1) \lambda_1^4 I_{22}(c_l, c_l)
            + 2 \lambda_1^2 \lambda_2^2 I_{22}(c_l, c_t) + 3 \lambda_2^4 I_{22}(c_t, c_t)\bigg]_0
\end{aligned}
$$
where we multiplied both sides by $4!$.
We also defined
$$
    I_{mn}(\{c_i\}) =
        \int_{q,\omega} \left(\frac{1}{\omega^2 + c^2q^2 + r}\right)^m
            \prod_i^n \left(\frac{q^2}{\omega^2 + c_i^2 q^2}\right)
$$
where $c_i$ can be $c_l$ or $c_t$.
The expression for these integrals are given later.
Now for the corrections to the $\lambda$-vertex we need
\def\DiagramScale{0.45}
$$
\begin{aligned}
    \diagramLCorrectionVL{i}{j}{k}{l}
        &= \diagramLCorrectionVLLoop{i}{j}{k}{l}{}{}{}{}
            + \diagramLCorrectionVLPenguin{i}{j}{k}{l}{}{}{}{} \\
        &= \frac{2}{2!} \frac{u}{4!} \lambda_{iji'j'}
            \int_{q,\omega} \left(4 \delta_{kl} G^0_{i'k'} G^0_{j'k'} + 8 G^0_{i'k} G^0_{j'l}\right) \;.
\end{aligned}
$$
The full dressed vertex is then given by
\def\DiagramScale{0.6}
$$
    \diagramLDressed{}{}{}{} \quad=\quad \diagramLBare{}{}{}{}
        ~+~ \diagramLCorrectionVL{}{}{}{}
        ~+~ \diagramLCorrectionLLL{}{}{}{}
$$
$$
\begin{aligned}
    \lambda_1 \delta_{ij}\delta_{kl}& + \lambda_2 (\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}) \\
        =~ &\lambda_{0,1} \delta_{ij}\delta_{kl}
            + \lambda_{0,2} (\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}) \\
        &- \frac{u_0}{4!} \lambda_{iji'j'}
            \int_{q,\omega} \left(4 \delta_{kl} G^0_{i'k'} G^0_{j'k'} + 8 G^0_{i'k} G^0_{j'l}\right) \\
        &+ \frac4\rho \lambda_{iji'j'} \lambda_{kk'mm'} \lambda_{ll'nn'}
            \int_{q,\omega} G^0_{i'k'} G^0_{j'l'} q_m D^0_{m'n} q_{n'}
\end{aligned}
$$
from which we obtain
$$
\begin{aligned}
    \lambda_1 =~ \lambda_{0,1}
        &- \frac{4}{4!} \bigg[\frac{d^2 + d - 2}{d} \lambda_{0,1}
            + 2 \frac{d-1}{d+2} \lambda_{0,2}\bigg] u_0 I_{20} \\
        &+ \frac4\rho \bigg[\frac{d-1}{d} \lambda_1^3 I_{21}(c_l)
            + \frac{2}{d(d+2)} \lambda_1^2 \lambda_2 I_{21}(c_l) \\
            &\quad\qquad+ \frac{d-1}{d} \lambda_1 \lambda_2^2 I_{21}(c_t)
            + 2 \frac{d+1}{d(d+2)} \lambda_2^3 I_{21}(c_t) \bigg]_0
\end{aligned}
$$
$$
\begin{aligned}
    \lambda_2 = \lambda_{0,2}
        &- \frac{8}{4!} \frac{d^2 - 2}{d(d+2)}\lambda_{0,2} u_0 I_{20} \\
        &+ \frac4\rho \left[\frac{d^2 - 2}{d(d+2)} \lambda_1^2 \lambda_2 I_{21}(c_l)
            - \frac{2}{d(d+2)}\lambda_2^3 I_{21}(c_t)\right]_0
\end{aligned}
$$

## Integrals
To arrive at the RG equations we need to evaluate the integrals appearing in the above expressions.
Most of them can be obtained from previous integrals as a derivative with respect to some parameter
like
$$
    I_{21}(c_i) = - \frac{\partial}{\partial r} I_{11}(0, 0; c_i)
        = K_4 \frac{2 c + c_i}{c^3 c_i (c+c_i)^2}\log\Lambda
$$
and
$$
    I_{22}(c_i, c_i) = - \frac{1}{2c_i}\frac{\partial}{\partial c_i} I_{21}(c_i)
        = K_4 \frac{c^2 + 3 cc_i + c_i^2}{c^3c_i^3(c + c_i)^3} \log\Lambda \;.
$$
The integral $I_{22}(c_l, c_t)$ can not be derived in this way.
However, extracting the logarithmic divergence is still possible by expanding in $r$ (only 0th term contributes)
$$
\begin{aligned}
    I_{22}(c_l, c_t) &= \int_{q,\omega} \frac{q^4}{(\omega^2 + c^2 q^2)^2 (\omega^2 + c_l^2 q^2) (\omega^2 + c_t^2 q^2)} + \mathcal{O}(r) \\
        &= K_4 \frac{2c^3 + (2c + c_l) (2c + c_t) (c_l + c_t)}{c^3 c_l c_t (c+c_l)^2 (c+c_t)^2 (c_l+c_t)} \log\Lambda
\end{aligned}
$$
Note that in the case $c_l = c_t$ this is the same as $I_{22}(c_i, c_i)$.

## Scaling
In Kardanoff RG the integrals are not from $0$ to $\Lambda$, but from $\Lambda/b$ to $\Lambda$ for some $b > 1$.
Rescaling then with $k = k'/b$, $\omega = \omega'/b$ and $\phi_k = b^{\frac{d-3z}{2}} \sqrt{Z_\phi} \phi'_{k'}$ gives
$$
\begin{aligned}
    Z_\phi^{-1} &= 1 + \frac{16K_4}{3\rho} \left[
        \frac{3d-5}{2(d-1)} \frac{\lambda_1^2}{cc_l(c+c_l)^3}
            + \frac{\lambda_2^2}{cc_t(c+c_t)^3}
    \right] \log b \\
    c^2 &= Z_\phi b^{2-2z} \bigg(c^2 - \frac{8K_4}{15\rho(d-1)}
        %\bigg[\frac{(45d-73) c^2 + (45d - 71) cc_l + (15d - 23) c_l^2}{cc_l(c+c_l)^3}\lambda_1^2 \\
        %    &\qquad\qquad+ \frac{24}{cc_l(c+c_l)} \left(\lambda_1 + \frac43 \lambda_2\right)\lambda_2 \\
        %    &\qquad\qquad+ 10\frac{(4d - 6)c^2 + (5d-9) cc_t + 2(d-2)c_t^2}{cc_t(c+c_t)^3}\lambda_2^2\bigg]
        \bigg[
            \frac{(5d-9) c - 2c_l}{c_l(c+c_l)^3}\lambda_1^2 \\
            &\qquad\qquad\qquad+
                %\frac{24}{cc_l(c+c_l)}
                %    \left(\lambda_1 + \frac43 \lambda_2\right)\lambda_2 \\
                \frac{8}{cc_l(c+c_l)^2} \left((c+2c_l)\lambda_1 + 4 (c+c_l)\lambda_2\right)\lambda_2 \\
            &\qquad\qquad\qquad+
                %10\frac{(4d - 6)c^2 + (5d-9) cc_t + 2(d-2)c_t^2}{cc_t(c+c_t)^3}\lambda_2^2
                2\frac{(4d - 18)c^2 + (7d-33) cc_t + (4d-16)c_t^2}{cc_t(c+c_t)^3}\lambda_2^2
        \bigg] \log b\bigg) \\
    r &= Z_\phi b^{-2z} \bigg(r
        - \frac{K_4}{6c^3} \left(d + 1 - \frac2d\right) u r \log b \\
        &\qquad\qquad+ \frac{8K_4}{3\rho} \left[
        \frac{3d-5}{2(d-1)} \frac{2c + c_l}{c^3c_l(c+c_l)^2}\lambda_1^2
            + \frac{2c + c_t}{c^3c_t(c+c_t)^2}\lambda_2^2
    \right] r \log b\bigg)
\end{aligned}
$$

$$
\begin{aligned}
    \rho &= \rho \\
    \kappa &= b^{2-2z}\left(\kappa - \frac{2K_4}{c^3} \left[(d - 1) \lambda_1^2
        + 4\,\frac{d-1}{d} \lambda_1\lambda_2
        + \frac{4}{d(d+2)} \lambda_2^2\right] \log b\right) \\
    \mu &= b^{2-2z}\left(\mu - \frac{4K_4}{c^3} \frac{d^2 - 2}{d(d+2)} \lambda_2^2 \log b\right)
\end{aligned}
$$

$$
\begin{aligned}
    u = Z_\phi^2 b^{d-3z} \Bigg\{u &- \frac{K_4}{6c^3} \left(d + 7 - \frac{12}{d} + \frac{12}{d(d+2)}\right) u^2 \log b \\
        &+ \frac{8 K_4}{\rho} \bigg( \frac{3d^2 + d - 4}{d(d + 2)}
            \frac{2 c + c_l}{c^3 c_l (c+c_l)^2} \lambda_1^2 \\
        &\qquad+ \frac{d^2 + 3d - 4}{d (d + 2)}
            \frac{2 c + c_t}{c^3 c_t (c+c_t)^2} \lambda_2^2 \bigg) u \log b \\
        &- \frac{96 K_4}{\rho} \frac{d - 1}{d(d+2)} \bigg(
            (d + 1) \frac{c^2 + 3 cc_l + c_l^2}{c^3c_l^3(c + c_l)^3} \lambda_1^4 \\
            &\qquad+ 2\,\frac{2 c^3+(c_l+2 c) (c_t+2 c) (c_l+c_t)}{
                c^3 c_l c_t (c_l+c)^2 (c_t+c)^2 (c_l+c_t)} \lambda_1^2 \lambda_2^2 \\
            &\qquad+ 3\, \frac{c^2 + 3 cc_t + c_t^2}{c^3c_t^3(c + c_t)^3} \lambda_2^4
        \bigg) \log b \Bigg\}
\end{aligned}
$$

$$
\begin{aligned}
    \lambda_1 = Z_\phi b^{\frac{d+2-5z}{2}} \Bigg\{\lambda_1
        &- \frac{K_4}{6c^3} \bigg(\frac{d^2 + d - 2}{d} \lambda_1
            + 2 \frac{d-1}{d+2} \lambda_2\bigg) u \log b \\
        &+ \frac{4K_4 }{\rho} \bigg(
            \frac{2 c + c_l}{c^3 c_l (c+c_l)^2} \lambda_1^2 \left[
                \frac{d-1}{d} \lambda_1 + \frac{2}{d(d+2)} \lambda_2
            \right] \\
            &\quad\quad+ \frac{2 c + c_t}{c^3 c_t (c+c_t)^2} \lambda_2^2 \left[
                \frac{d-1}{d} \lambda_1 + 2 \frac{d+1}{d(d+2)} \lambda_2
            \right] \bigg)\log b \Bigg\} \\
    \lambda_2 = Z_\phi b^{\frac{d+2-5z}{2}} \Bigg\{\lambda_2
        &- \frac{K_4}{3c^3} \frac{d^2 - 2}{d(d+2)}\lambda_2 u \log b \\
        &+ \frac{4K_4}{\rho} \bigg(
            \frac{d^2 - 2}{d(d+2)} \frac{2 c + c_l}{c^3 c_l (c+c_l)^2} \lambda_1^2 \\
            &\qquad\quad- \frac{2}{d(d+2)} \frac{2 c + c_t}{c^3 c_t (c+c_t)^2} \lambda_2^2
        \bigg) \lambda_2 \log b \Bigg\}
\end{aligned}
$$

## RG Equations
We can now define $\ell = \log b > 0$ and determine the RG flow in linear order in $\ell$.
The $Z$-factor contributes to the RG equations via
$$
    Z_\phi \to 1 + \frac{dZ_\phi}{d\ell}\ell + \mathcal{O}(\ell^2)
$$
With $z = 1$ and $d = 3 - \epsilon$ we arrive at
$$
\begin{aligned}
    \frac{dZ_\phi}{d\ell} &= -\frac{2}{3\pi^2\rho} \left[
        \frac{\lambda_1^2}{cc_l(c+c_l)^3} + \frac{\lambda_2^2}{cc_t(c+c_t)^3}
    \right] \\
    \frac{dc^2}{d\ell}
        %&= - \frac{1}{15\pi^2\rho} \bigg[\frac{41 c^2 + 32 c c_l + 11 c_l^2}{cc_l(c+c_l)^3}\lambda_1^2
        %    + \frac{12}{cc_l(c+c_l)} \left(\lambda_1 + \frac43 \lambda_2\right)\lambda_2 \\
        %    &\qquad\qquad\qquad+ \frac{10(4c^2 + 3 c c_t + c_t^2)}{cc_t(c+c_t)^3}\lambda_2^2\bigg] \\
        &= - \frac{8K_4}{15\rho} \bigg[\frac{13 c - c_l}{c_l(c+c_l)^3}\lambda_1^2
            + \frac{4}{cc_l(c+c_l)^2} \big((c+2c_l)\lambda_1 + 4 (c+c_l)\lambda_2\big)\lambda_2 \\
            &\qquad\qquad\qquad+ \frac{4(c^2 - 3 c c_t - c_t^2)}{cc_t(c+c_t)^3}\lambda_2^2\bigg] \\
    \frac{dr}{d\ell} &= \bigg(2
        - \frac{5}{3\pi^2c^3} \frac{u}{4!}
        + \frac{1}{3\pi^2\rho c^3} \left[\frac{3c+c_l}{(c+c_l)^3} \lambda_1^2
            + \frac{3c+c_t}{(c+c_t)^3} \lambda_2^2\right]\bigg) r \\
\end{aligned}
$$
as well as the elastic constants
$$
\begin{aligned}
    \frac{d\kappa}{d\ell} &= - \frac{1}{2\pi^2c^3} \left[\lambda_1^2
            + \frac{4}{3} \lambda_1\lambda_2
            + \frac{2}{15} \lambda_2^2\right]
        = - \frac{1}{2\pi^2c^3} \left[\lambda_B^2
            - \frac{14}{45} \lambda_2^2\right] \\
    \frac{d\mu}{d\ell} &= - \frac{7}{30\pi^2c^3} \lambda_2^2
\end{aligned}
$$
with $\lambda_B = \lambda_1 + 2\lambda_2/d$.
The couplings
$$
\begin{aligned}
    \frac{d\lambda_1}{d\ell} &= \frac\epsilon2 \lambda_1
        - \frac{1}{\pi^2c^3} \bigg(\frac{5}{3} \lambda_1
            + \frac{2}{5} \lambda_2\bigg) \frac{u}{4!}
        + \frac{1}{3\pi^2\rho c^3} \left(
                \frac{3c + c_l}{(c+c_l)^3} \lambda_1^2
                + \frac{3c + c_t}{(c+c_t)^3} \lambda_2^2
            \right) \lambda_1 \\
        &\qquad\qquad+ \frac{1}{15\pi^2\rho c^3} \left(
                \frac{2 c + c_l}{c_l (c+c_l)^2} \lambda_1^2
                + 2 \frac{2 c + c_t}{c_t (c+c_t)^2} \lambda_2^2
            \right) \lambda_2 \\
    \frac{d\lambda_2}{d\ell} &= \frac\epsilon2 \lambda_2
        - \frac{7}{15\pi^2c^3} \lambda_2 \frac{u}{4!} \\
        &+ \frac{1}{30\pi^2\rho c^3} \bigg(
            \frac{7 c_l^2 + 21 c c_l - 6 c^2}{c_l (c+c_l)^3} \lambda_1^2
            - 2\, \frac{c_t^2 + 3 c c_t + 12 c^2}{c_t (c+c_t)^3} \lambda_2^2
        \bigg) \lambda_2
\end{aligned}
$$
and
$$
\begin{aligned}
    \frac{du}{d\ell} = \epsilon u &- \frac{17}{5\pi^2c^3} \frac{u^2}{4!}
        + \frac{2}{15\pi^2\rho c^3} \bigg( \frac{21c^2 + 39 cc_l + 13 c_l^2}{c_l(c + c_l)^3} \lambda_1^2
        + \frac{27 c^2 + 48 cc_t + 16 c_t^2}{c_t(c + c_t)^3} \lambda_2^2 \bigg) u \\
        &- \frac{8}{5\pi^2\rho c^3} \bigg(
            4 \frac{c^2 + 3 cc_l + c_l^2}{c_l^3(c + c_l)^3} \lambda_1^4
            + 3\, \frac{c^2 + 3 cc_t + c_t^2}{c_t^3(c + c_t)^3} \lambda_2^4 \\
            &\quad\qquad+ 2\,\frac{2 c^3+(c_l+2 c) (c_t+2 c) (c_l+c_t)}{
                c_l c_t (c_l+c)^2 (c_t+c)^2 (c_l+c_t)} \lambda_1^2 \lambda_2^2\bigg)
\end{aligned}
$$

### Derived RG equations
Flow of the microscopic parameters
$c_l^2 = (\kappa + 2\mu)/\rho$ and $c_t^2 = \mu/\rho$
$$
\begin{aligned}
    \frac{dc_l^2}{d\ell} &= - \frac{1}{2\pi^2\rho c^3} \left(\lambda_1^2
            + \frac43 \lambda_1\lambda_2 + \frac{16}{15}\lambda_2^2\right)
        = - \frac{1}{2\pi^2\rho c^3} \left(\lambda_B^2 + \frac{28}{45}\lambda_2^2\right) \\
    \frac{dc_t^2}{d\ell} &= - \frac{7}{30\pi^2\rho c^3} \lambda_2^2
\end{aligned}
$$
Flow of bulk modulus $K = \kappa + 2\mu/d$ and shear modulus
$$
\begin{aligned}
    \frac{dK}{d\ell} &= - \frac{1}{2\pi^2 c^3} \lambda_B^2 \\
    \frac{d\mu}{d\ell} &= - \frac{7}{30\pi^2 c^3} \lambda_2^2
\end{aligned}
$$

<!--
   -For $\eta_l = c_l/c$ and $\eta_t = c_t/c$
   -\def\lamt{\tilde{\lambda}}
   -$$
   -\begin{aligned}
   -    \frac{d\eta_l}{d\ell} &=
   -        \frac{64K_4}{9} \left(\frac{\lamt_1^2}{(1+\eta_l)^3}
   -            + \frac{\eta_l\lamt_2^2}{\eta_t(1+\eta_t)^3}\right)
   -            - \frac{4K_4}{\eta_l}\left(\lamt_1^2 + \frac43 \lamt_1\lamt_2 + \frac{16}{15}\lamt_2^2\right) \\
   -    \frac{d\eta_t}{d\ell} &=
   -        \frac{64K_4}{9} \left(\frac{\eta_t\lamt_1^2}{\eta_l(1+\eta_l)^3}
   -            + \frac{\lamt_2^2}{(1+\eta_t)^3}\right)
   -            - \frac{28K_4}{15\eta_l} \lamt_2^2
   -\end{aligned}
   -$$
   -with $\lamt_1^2 = \lambda_1^2/2\rho c_l^2 c^3$ and $\lamt_2^2 = \lambda_2/2\rho c_t^2 c^3$
   -->


## Stability requirements
The system is microscopically stable as long as
$$
    c_l^2 = \frac{\kappa + 2\mu}{\rho} > 0
    \qquad \text{and} \qquad
    c_t^2 = \frac{\mu}{\rho} > 0
$$
and macroscopically stable if
$$
    K = \kappa + \frac23 \mu > 0
    \qquad \text{and} \qquad
    \mu > 0 \;.
$$
It is convenient to look at the flow of the dimensionless parameters $\vartheta_l = c_l/c$ and $\vartheta_t = c_t/c$.
For them the global stability condition reads
$$
    %\vartheta_l < \vartheta_t \iff c_l^2 < c_t^2 \implies \kappa < -\mu \implies K < 0
    K > 0 \iff \kappa > -\frac23\mu \iff c_l^2 > \frac43 c_t^2 \iff \vartheta_l > \frac{2}{\sqrt{3}} \vartheta_t \;.
$$
<!--
   -$$
   -    c_l^2 = \frac1\rho\left(K + \frac43\mu\right)
   -$$
   -->

## RG flow of an isotropic ferroelectric
