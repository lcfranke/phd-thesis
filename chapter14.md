# Quantum criticality in the presence of dipolar interaction

* Khmel'nitskii-Shneerson universality class

\def\u{\tilde{u}}

## $\phi^4$-theory for only transversal modes
In systems were $N = d$ there can be dipole-dipole interaction, resulting in another contribution to the action
$$
    \mathcal{S}_\mathrm{dipolar} = \lambda \int_q \frac{(q\cdot\phi)^2}{q^2}
$$
This splits the $N = d$ modes of $\phi$ into $d-1$ transversal modes ($q\cdot\phi = 0$)
and one longitudinal mode ($q\cdot\phi \neq 0$).
The longitudinal mode is the only one that sees the dipolar interaction
in the form of a changed gap $r_l = r + \lambda$.
Assuming $\lambda$ is positive this means the longitudinal mode will be stabilized by dipolar interaction
when the transversal approach criticality ($r \to 0$).
Therefore we consider the Green's function only for the transversal modes
$$
    G_{ij}(q, \omega) = \frac{\delta_{ij} - n_i n_j}{\omega^2 + c_t^2q^2 + r}
$$
with $n_i = q_i/q$.
Using the identities
$$
\begin{aligned}
    \int_{\hat{q}} n_in_j &= \frac{S_d}{d} \delta_{ij} \\
    \int_{\hat{q}} n_in_jn_kn_l &= \frac{S_d}{d(d+2)} (\delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk})
\end{aligned}
$$
we can calculate the one loop self energy correction
$$
\begin{aligned}
    \Sigma^{(1)}_{ij} &= 2 \frac{u}{4!} \left(2\delta_{ij} \int_q G_{mm} + 4\int_q G_{ij}\right) \\
        &= 2 \frac{u}{4!} \left(2(d - 1) \delta_{ij} + 4\left(1-\frac{1}{d}\right) \delta_{ij}\right) I_1
\end{aligned}
$$
where we have defined
$$
    I_n = \int_q \frac{1}{(\omega^2 + c^2q^2 + r)^n}
$$
Similarly the vertex correction can be written as
$$
    \Gamma^{(2)}_{ijkl} = \frac12 \left(\frac{u}{4!}\right)^2 \left(2^3 \delta_{ij}\delta_{kl} \int_q G_{mn} G_{mn}
            + 2^5 \delta_{ij} \int_q G_{km} G_{ml}
            + 2^5 \int_q G_{ij} G_{kl}\right)
$$
As an example the last term is
$$
\begin{aligned}
    \int_q G_{ij} G_{kl} &= \int_q \frac{(\delta_{ij} - n_in_j)(\delta_{kl} - n_kn_l)}{(\omega^2 + c^2q^2 + r)^2} \\
        &= \left(\delta_{ij}\delta_{kl} - \frac{\delta_{ij}}{d}\delta_{kl} - \delta_{ij}\frac{\delta_{kl}}{d}
            + \frac{\delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}}{d(d+2)}\right) I_2
\end{aligned}
$$
and the others analogously, resulting in the overall vertex correction
$$
\begin{aligned}
    \Gamma^{(2)}_{ijkl} = \frac12 \left(\frac{u}{4!}\right)^2
        \Bigg(&2^3 (d-1) \delta_{ij}\delta_{kl} + 2^5 \left(1 - \frac1d\right) \delta_{ij}\delta_{kl} \\
            &+ 2^5 \left(\delta_{ij}\delta_{kl} \left(1 - \frac2d + \frac{1}{d(d+2)}\right)
                + \frac{\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}}{d(d+2)}\right)
        \Bigg) I_2 \\
\end{aligned}
$$
Except for the combinatorial factors the RG equations are unchanged
$$
\begin{aligned}
    \frac{dr}{dl} &= 2 r - \left(d + 1 - \frac{2}{d}\right) r \tilde{u} \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u} - \left(d + 7 - \frac{12}{d} + \frac{12}{d(d+2)}\right) \tilde{u}^2
\end{aligned}
$$
where again $\tilde{u} = \frac{K_4}{6c^3} u$.
The logarithmic corrections at the upper critical dimension has the same form as in the previous section
$$
    r \propto b^{-2} (-\log b)^{-\zeta}
$$
but now with the exponent
$$
    \zeta = \frac{d + 1 - \frac{2}{d}}{d + 7 - \frac{12}{d} + \frac{12}{d(d+2)}}
        = \frac{(2+d)^2}{12 + 10d + d^2}
$$
For $d=3$ we get the same result as Khmelnitskii and Shneerson
$$
    r \propto b^{-2} (-\log b)^{-\frac{25}{51}}
$$

## $\phi^4$-theory with cubic anisotropy
We now extend the model by including a cubic anisotropy term as is appears for ferroelectrics
$$
    \mathcal{S} = \int d^dr\,d\tau \left(\frac12 \phi^T(-\partial_\tau^2 - c^2\nabla^2 + r)\phi + u (\phi\cdot\phi)^2 + v \sum_i \phi_i^4\right)
$$
At first we will consider this theory without the effect of dipolar interaction
$$
   G_{ij}(q, \omega) = \frac{\delta_{ij}}{\omega^2 + c^2q^2 + r}
$$
The two interactions can be written as a single vertex
$$
    V_{ijkl} = u \delta_{ij}\delta_{kl} + v g_{ijkl}
$$
where $g_{ijlk}$ is $1$ for $i=j=k=l$ and zero otherwise.
We then have to generalize the definition of the self energy and vertex correction to this tensor notation
$$
    \frac{1}{n!}\left\langle \left(V_{ijkl}\phi_i\phi_j\phi_k\phi_l\right)^n \right\rangle
        = \frac12 \Sigma^{(n)}_{ij} \langle \phi_i \phi_j \rangle
        = \Gamma^{(n)}_{ijkl} \langle \phi_i\phi_j\phi_k\phi_l \rangle
$$
so
$$
\begin{aligned}
    \Sigma^{(1)}_{ij} &= 2 (2V_{ijkl} + 4V_{iklj})\int_q G_{kl} \\
        &= 2 \big(2(u\delta_{ij}N + vg_{ijkl}\delta_{kl})
            + 4(u\delta_{ik}\delta_{jk} + vg_{iklj}\delta_{kl}) \big) I_1 \\
        &= (4(N + 2)u + 12v) \delta_{ij} I_1
\end{aligned}
$$
where we used
$$
    g_{iklj}\delta_{kl} = g_{ijkl}\delta_{kl} = \delta_{ij}
$$
later we will also need
$$
    g_{ijkl}g_{klmn} = g_{ijmn}
$$
Calculating the vertex correction needs more attention to detail in this case.
Here we label the diagrams to make sure we get the indices right.
$$
\diagramVCorrectionVV{i}{j}{k}{l}
    = \diagramVCorrectionVVLoop{i}{j}{k}{l}{i'}{j'}{k'}{l'}
    + \diagramVCorrectionVVPenguin{i}{j}{k}{l}{i'}{j'}{k'}{l'}
    + \diagramVCorrectionVVBox{i}{j}{k}{l}{i'}{j'}{k'}{l'}
$$
$$
\begin{aligned}
    \Gamma^{(2)}_{ijkl}
        &= \frac12 \left[2^3 V_{iji'k'} V_{j'l'kl} + 2^5 V_{iji'k'}V_{j'kl'l} + 2^5 V_{ii'jk'}V_{j'kl'l}\right]\int_q G_{i'j'}G_{k'l'} \\
        %&= \frac12 \left[2^3 V_{iji'k'} V_{j'l'kl} \delta_{i'j'}\delta_{k'l'} + 2^5 V_{iji'k'}V_{j'kl'l} \delta_{i'j'}\delta_{k'l'} + 2^5 V_{ii'jk'}V_{j'kl'l} \delta_{i'j'}\delta_{k'l'}\right] I_2 \\
        &= \frac12 \big[2^3 (u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'l'}\delta_{kl} + vg_{j'l'kl}) \delta_{i'j'}\delta_{k'l'} \\
            &\qquad+ 2^5 (u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'k}\delta_{l'l} + vg_{j'kl'l}) \delta_{i'j'}\delta_{k'l'} \\
            &\qquad+ 2^5 (u\delta_{ii'}\delta_{jk'} + vg_{ii'jk'})(u\delta_{j'k}\delta_{l'l} + vg_{j'kl'l}) \delta_{i'j'}\delta_{k'l'}\big] I_2 \\
        %&= \frac12 \big[2^3 (u^2\delta_{ij}\delta_{i'k'}\delta_{j'l'}\delta_{kl} \delta_{i'j'}\delta_{k'l'} + uvg_{iji'k'}\delta_{j'l'}\delta_{kl}\delta_{i'j'}\delta_{k'l'} \\
        %        &\qquad\qquad+ uv\delta_{ij}\delta_{i'k'}g_{j'l'kl}\delta_{i'j'}\delta_{k'l'} + v^2g_{iji'k'}g_{j'l'kl} \delta_{i'j'}\delta_{k'l'}) \\
        %    &\qquad+ 2^5 (u^2\delta_{ij}\delta_{i'k'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} + uvg_{iji'k'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} \\
        %        &\qquad\qquad+ uv\delta_{ij}\delta_{i'k'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'} + v^2g_{iji'k'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'}) \\
        %    &\qquad+ 2^5 (u^2\delta_{ii'}\delta_{jk'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} + uvg_{ii'jk'}\delta_{j'k}\delta_{l'l} \delta_{i'j'}\delta_{k'l'} \\
        %        &\qquad\qquad+ uv\delta_{ii'}\delta_{jk'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'} + v^2g_{ii'jk'}g_{j'kl'l} \delta_{i'j'}\delta_{k'l'})\big] I_2 \\
        &= \frac12 \big[2^3 (Nu^2\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ij}\delta_{kl} + uvg_{ijkl} + uv\delta_{ij}\delta_{kl} + v^2g_{ijkl}) \\
            &\qquad+ 2^5 (u^2\delta_{ik}\delta_{jl} + uvg_{ikjl} + uvg_{ikjl} + v^2g_{ikjl})\big] I_2 \\
        %&= 4\big[ (Nu^2 + 2uv)\delta_{ij}\delta_{kl} + (v^2)g_{ijkl} \\
        %    &\qquad+ 4 (u^2 + uv)\delta_{ij}\delta_{kl} + 4(uv + v^2)g_{ijkl} \\
        %    &\qquad+ 4 (u^2)\delta_{ik}\delta_{jl} + 4(uv + uv + v^2)g_{ijkl})\big] I_2 \\
        &= 4\big[((N+8)u^2 + 6uv)\delta_{ij}\delta_{kl} + (12uv + 9v^2)g_{ijkl}\big] I_2 \\
\end{aligned}
$$
Again, we end up with the RG equations
for $(\tilde{u}, \tilde{v}) = (\frac{4K_4}{c^3} u, \frac{4K_4}{c^3} v)$
$$
\begin{aligned}
    \frac{dr}{dl} &= 2 r - (N + 2)\tilde{u}r - 3 \tilde{v}r \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u} - (N+8)\tilde{u}^2 - 6\tilde{u}\tilde{v} \\
    \frac{d\tilde{v}}{dl} &= \epsilon \tilde{v} - 12\tilde{u}\tilde{v} - 9\tilde{v}^2
\end{aligned}
$$
in agreement with the literature.

## $\phi^4$-theory with cubic anisotropy for only transversal modes
If we want to include dipolar interaction we again set
$$
    G_{ij}(q, \omega) = \frac{\delta_{ij} - n_i n_j}{\omega^2 + c_t^2q^2 + r}
$$
so
$$
\begin{aligned}
    \Sigma^{(1)}_{ij} &= 2 (2V_{ijkl} + 4V_{iklj})\int_q G_{kl} \\
        &= 4\int_{\hat{q}}\big[(u\delta_{ij}\delta_{kl} + vg_{ijkl})(\delta_{kl} - n_kn_l) + 2(u\delta_{ik}\delta_{jl} + vg_{iklj})(\delta_{kl} - n_kn_l) \big] I_1 \\
        %&= 4\int_{\hat{q}}\big[(u\delta_{ij}(d-1) + v\delta_{ij} - vg_{ijkl}n_kn_l) + 2(u\delta_{ij} + v\delta_{ij} - un_in_j - vg_{iklj}n_kn_l)\big] I_1 \\
        &= 4\big[(u\delta_{ij}(d-1) + v\delta_{ij} - \frac1d vg_{ijkl}\delta_{kl}) + 2(u\delta_{ij} + v\delta_{ij} - \frac1d u\delta_{ij} - \frac1d vg_{iklj}\delta_{kl})\big] I_1 \\
        &= 4\left[\left(d+1-\frac2d\right)u + \left(3 - \frac3d\right)v\right] \delta_{ij} I_1 \\
\end{aligned}
$$
The vertex function is again
$$
    \Gamma^{(2)}_{ijkl} = \frac12 \left[2^3 V_{iji'k'} V_{j'l'kl} + 2^5 V_{iji'k'}V_{j'kl'l} + 2^5 V_{ii'jk'}V_{j'kl'l}\right]\int_q G_{i'j'}G_{k'l'}
$$
for example
$$
\begin{aligned}
&\qquad\diagramVCorrectionVVLoop{i}{j}{k}{l}{i'}{j'}{k'}{l'}
    = 4 V_{iji'k'} V_{j'l'kl} \int_q G_{i'j'}G_{k'l'} \\
    %&= 4\int_q \frac{(u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'l'}\delta_{kl} + vg_{j'l'kl}) (\delta_{i'j'} - n_{i'}n_{j'}) (\delta_{k'l'} - n_{k'}n_{l'})}{(\omega^2 + c^2q^2 + r)^2} \\
    &= \frac{4I_2}{S_3} \int_{\hat{q}} (u\delta_{ij}\delta_{i'k'} + vg_{iji'k'})(u\delta_{j'l'}\delta_{kl} + vg_{j'l'kl}) (\delta_{i'j'} - n_{i'}n_{j'}) (\delta_{k'l'} - n_{k'}n_{l'}) \\
    &= \dots % TODO
\end{aligned}
$$
Result (see notebook):
$$
\begin{aligned}
    %\Gamma^{(2)}_{ijkl} &= 4\left(\left(d + 3 - \frac{4}{d} + \frac{4}{d^{2}}\right) u^2
    %        + 6\left(1 - \frac1d + \frac{2}{d^2}\right) u v + \frac{9}{d^2} v^2\right) \delta_{ij}\delta_{kl} \\
    %    &\qquad+ 16\left(1 -\frac{2}{d}\right) u^2 \delta_{ik}\delta_{jl} + 12\left(1 -\frac{2}{d}\right)(3v^2 + 4uv) g_{ijkl}
    \Gamma^{(2)}_{ijkl} &= 4\Bigg[\left(d + 2 - \frac8d + \frac{12}{d(d+2)} + \frac{d}{d+2} + \frac{6}{d+2}\right) u^2 \\
            &\qquad+ 6\left(1 - \frac2d + \frac{1}{d+2} + \frac{4}{d(d+2)}\right) u v + \frac{9}{d(d+2)} v^2\Bigg] \delta_{ij}\delta_{kl} \\
            &\qquad+ 16\left(1 - \frac2d + \frac{1}{d(d+2)}\right) u^2 \delta_{ik}\delta_{jl} \\
            &\qquad+ \frac{16}{d(d+2)} u^2 \delta_{il}\delta_{jk} \\
        &\qquad+ \Bigg[36\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) v^2 + 48\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) uv\Bigg] g_{ijkl}
\end{aligned}
$$
RG equations for $(\tilde{u}, \tilde{v}) = (\frac{4K_4}{c^3} u, \frac{4K_4}{c^3} v)$
$$
\begin{aligned}
    \frac{dr}{dl} &= 2 r
        - \left(d + 1 - \frac{2}{d}\right) \tilde{u}r - 3\left(1 - \frac1d\right) \tilde{v}r \\
    \frac{d\tilde{u}}{dl} &= \epsilon \tilde{u}
        - \frac{d^3 + 9 d^2 + 2 d - 12}{d \left(d + 2\right)}\, \tilde{u}^2
        - 6 \,\frac{d+1}{d+2}\, \tilde{u}\tilde{v}
        - \frac{9}{d(d+2)} \tilde{v}^2 \\
    \frac{d\tilde{v}}{dl} &= \epsilon \tilde{v}
        - 9\left(1 - \frac{2}{d} + \frac{2}{d(d+2)}\right) \tilde{v}^{2} - 12\left(1 - \frac2d + \frac{2}{d(d+2)}\right) \tilde{u}\tilde{v}
\end{aligned}
$$

## Relevance of cubic anisotropy in the presence of dipolar interaction

* shown by Khmel'nitskii&Shneerson 1973
