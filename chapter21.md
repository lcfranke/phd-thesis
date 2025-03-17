\part{Chiral Magnetoelasticity}

# Chiral magnets in the micromagnetic framework

## The continuum limit of magnetism
When describing ferromagnetism,
one often discusses a Heisenberg-type model,
with a symmetric exchange interaction.
In the case of chiral magnets, broken inversion symmetry allows also for an antisymmetric exchange,
which is called *Dzyaloshinsky-Moriya interaction* (DMI), resulting from spin orbit coupling
in second order perturbation theory [@Dzyaloshinsky_1958;@Moriya_1960].
The Hamiltonian is then of the form
$$
	H = - J \sum_{\langle mn\rangle} \S_m\cdot\S_n
		+ \sum_{\langle mn\rangle} \vec{D}_{mn}\cdot(\S_m\times\S_n) \;.
$$
A positive $J$ describes a ferromagnet, while a negative $J$ describes an antiferromagnet.
We will only consider ferromagnetic systems here.
The vector $\vec{D}_{mn}$ describes the DMI for the specific bond between the sites $m$ and $n$.

The Heisenberg exchange term favors aligned spins,
while the DMI term favors orthogonal spins, where the exact orientation depends on the vector $\vec{D}_{mn}$.
The competition between these to couplings, often together with other energy terms such as Zeeman or anisotropy,
can stabilize a variety of modulated spin textures,
such as TODO.
TODO: citations
If DMI is weak, which is to be expected in many systems (TODO: when is SOC weak?),
the length scale of the modulation becomes large.
One class of important systems, the so called B20 chiral magnets,
such as \ch{MnSi}, \ch{FeGe} and \ch{Cu_2OSeO_3},
has helices with a period of to order of $60\inu{nm}$.
TODO: length scales in other materials?
On these scales it makes little sense to consider every individual spin,
but instead we will move to a semi-classical, continuum description.

First, we interpolate spins to continuous functions of space $\S_n \to \S(\R_n)$,
with lattice site position $\R_n$.
We then suppose the distance between neighbouring spins is small
and use a series expansion in the lattice constants.
Rewriting the sum over pairs first as a sum over site and bond vectors $\nnvec$, then as an integral,
the exchange interaction becomes
$$\begin{aligned}
	\sum_{\langle mn\rangle} \S_m\cdot\S_n
		&= \frac12 \sum_{n}\sum_{\nnvec} \S(\R_n) \cdot \S(\R_n+\nnvec) \\
		%&= \frac12 \sum_{i}\sum_{\nnvec} \S(\R_i) \cdot \left(\S(\R_i)
		%	+ (\nnvec \cdot \nabla) \S(\R_i) + \frac12 (\nnvec \cdot \nabla)^2 \S(\R_i)\right) + \O(\delta^3)\\
		&= \frac{1}{2V_\mathrm{PUC}} \int d^3r \sum_{\nnvec} \left(\S(\r)^2
			 + \frac12 \S(\r) \cdot (\nnvec \cdot \nabla)^2 \S(\r)\right) + \O(\delta^3)
\end{aligned}$$
where $V_\mathrm{PUC}$ is the volume of the primitive unit cell.
The factor $1/2$ compensates the double counting of bonds
from summing over all bonds at every site.
Here, we already used the fact that the first order term vanishes, which can be seen by integrating by parts.
The quantity $\S^2$ is a partial constant that can be ignored. TODO: justification?
What is left is evaluating the sum over bonds for the specific crystal structure.
For a cubic system we find the exchange energy
TODO: $\S \to \M$, $M_s$
$$
	E_\mathrm{ex} = \int d^3r A \left(\partial_i \M(\r) \cdot \partial_i \M(\r)\right)
$$
with $A = J/(2a)$ for a simple cubic lattice with only nearest neighbour interaction
and lattice constant $a$.

For DMI we apply the analogous reasoning,
with the important distinction that the DMI vector is a function of the bond vector $\vec{D}(\nnvec)$.
We use this to define the DMI tensor $D_{ij} = D_i(\hat{e}_j)$ and write
$$\begin{aligned}
	\sum_{\langle mn\rangle} \vec{D}_{mn}\cdot(\S_m\times\S_n)
		&= \frac12 \sum_{n} \sum_{\nnvec}
			\epsilon_{ijk} D_i(\nnvec) S_j(\R_n) S_k(\R_n + \nnvec) \\
	&= \frac{1}{2V_\mathrm{PUC}} \int d^3r \sum_{\nnvec}
		\epsilon_{ijk} D_{il} S_j(\r) \partial_l S_k(\r) + \O(\delta^2)
\end{aligned}$$
where now the first order is leading.
The $0$th order term vanishes with $\S\times\S$.
We define the Lifshitz invariants
$$
	w_{ij} = \epsilon_{ikl} M_i \partial_j M_l(\r) \;.
$$
The DMI Energy can then be compactly written as
$$
	E_\mathrm{DMI} = \int d^3r D_{ij} w_{ij}
$$
<!--
 -For a simple cubic lattice we have six nearest neighbours
 -$\nnvec \in \{a\x, a\y, a\z, -a\x, -a\y, -a\z\}$.
 -->
There are different types of DMI, depending on the form of the tensor.
Assuming $D_{ij} = D\delta_{ij}$ (DMI vector parallel to bond) gives a Bloch-type coupling
$$
    E_\mathrm{Bloch}
        = \int d^3r D \tr\{w\}
        = \int d^3r D \M \cdot (\nabla \times \M)
$$
where $D$ is now just a constant number.
This is the most symmetric type of DMI, since it only breaks inversion symmetry,
but not rotational symmetry.
The sign of $D$ determines the chirality.

If on the other hand have $D_{ij} = D\epsilon_{ijk} d_k$
with some anisotropy axis $\hat{d}$, this gives a Neél-type DMI
$$
    E_\text{Neél}
        = \int d^3r D \epsilon_{ijk} w_{ij} d_k
        = \int d^3r D \left( (\M\cdot\nabla)(\hat{d}\times\M) - (\M\cdot\hat{d})(\nabla\cdot\M) \right)
$$

TODO: clarify sum convention (only used in some cases)


## The minimal micromagnetic model
TODO: chose symbol for classical energy density vs. energy $E$
$$
    \ed = A(\partial_i\m)^2 + D\m\cdot(\nabla\times\m) - K (\e_a\cdot\m)^2 - \mu_0 M_s \vec{H}\cdot\m
$$ {#eq:minimal-micromagnetic-model}
TODO: go to natural units $\r \to \frac{2A}{D}\r$
$$
    \tilde{\ed} = \frac{\ed}{\frac{D^2}{2A}} = \frac12(\partial_i\m)^2 + \m\cdot(\nabla\times\m)
		- \kappa (\e_a\cdot\m)^2 - \h\cdot\m
$$
where $\kappa = K/\frac{D^2}{2A}$ and $\h = \mu_0 M_s \vec{H}/\frac{D^2}{2A}$,
are now the only free parameters left.
When we want to compare to experiment, we also need the length scale $\frac{2A}{D}$ as another parameter,
but it will not qualitatively change the predictions of this model.

The phase diagram as a function of $\kappa$ and $\h$ has been explored in depth [@Wilson_2014].
Easy-plane anisotropy ($\kappa < 0$) favors a conical state,
while easy-axis anisotropy ($\kappa > 0$) can stabilize a helical, conical or skyrmion lattice phase,
depending on the parameters.
For every value of $\kappa$ there is a critical field above which
the ground state is uniformly polarized in the field direction.

TODO: discuss cone and skyrmion solutions
$$
	\m = (\sin\chi(z), \sin\chi(z)\cos(Q x), \sin(Qx))^T
$$

TODO: discuss cone angle as function of $h$

