# Conclusion and outlook {-}

Throughout this thesis,
we have seen several examples of elastic coupling to microscopic degrees of freedom influencing the physics at large scales.
Both in the case of continuous phase transitions and chiral magnetism, we have learned a lot. <!--TODO: phrasing-->

In part 1 we asked how the nature of continuous phase transitions is changed by elastic coupling.
For classical phase transitions, this question has been sufficiently answered in the literature [@Fisher1968;@LarkinPikin1969;@BergmanHalperin1976].
It was found that at constant pressure the transition becomes first order,
while at constant volume one expects Fisher-renormalized exponents.
@BergmanHalperin1976 pointed out that the condition of "constant volume" is more accurately described by pinned boundary conditions,
where all surface atoms are fixed to their position to stabilize the magnetoelastic crystal.
It is however unclear if this purely theoretical construct is truly necessary,
and we find that may warrant further research.
We applied the classical theory to the tricritical point in [@sec:tricritical-elasticity]
and saw that if the critical exponent of specific heat $\alpha$ is positive,
at constant pressure, the tricritical point is completely suppressed by elastic fluctuations through the Larkin-Pikin mechanism,
while at constant volume Fisher-renormalized tricritical exponents emerge.
In contrast, the effect of elastic coupling on quantum criticality turned out to be very different,
as we discussed in detail in [@sec:quantum-criticality-on-a-compressible-lattice] in the context of a generic $O(N)$ model.
In the quantum critical theory elastic coupling is also non-perturbative
if the corresponding critical exponent $\alpha_q$ is positive,
but unlike the classical theory the RG flow is not towards a stable fixed point with Fisher-renormalized exponents.
Instead, the lattice shows a microscopic instability at a finite RG scale through a vanish sound velocity.
At $\alpha_q < 0$ we found a new repulsive fixed point
that is characterized by a modified dynamical exponent for the longitudinal phonon.
Overall, these results emphasize how the quantum nature of the fluctuations that drive the transition
leads to fundamentally different and generally more singular critical behavior.

The elastic coupling at a ferroelectric transition,
which was the topic of [@sec:ferroelectric-qc],
allows for coupling to shear strain, additionally to the generic compressive coupling.
In the absence of this shear coupling, the ferroelectric critical behavior turned out to be modified
by elastic coupling in a completely analogous way to the generic $O(N)$ model:
The classical transition has a stable Fisher-renormalized fixed point,
while the quantum transition has runaway flow leading to a microscopic instability.
However, the theory turned out to be unstable with respect to above mentioned shear coupling in both cases,
leading to much richer physics.
The classical theory has an additional fixed point at finite shear coupling, but vanishing shear modulus,
indicating an instability towards a solid-liquid transition in the case of an isotropic medium.
The nature of these new fixed points is at this point poorly understood and will be the topic of future research.
The quantum theory has again no stable fixed points,
but there are two different kinds of microscopic instabilities,
one characterized by a vanishing longitudinal and the other by a vanishing transversal phonon velocity.
The consequences of these instabilities are at this point unclear and need to be studied in more detail.
Additionally, the role of flexoelectricity in relation to the theory outlined in [@sec:ferroelectric-qc] has not been addressed.

In part 2 we explored the effect of magnetoelastic coupling on the non-collinear phases in chiral magnets.
This is a partially unexplored field with many open questions.
We saw in [@sec:surface-twists] that the chiral surface twist in the field polarized phase 
has led to a non-trivial strain near the surface, which lowers the length scale of the surface twist.
In the case of the skyrmion surface twist, we have shown that magnetoelastic coupling is *not* the reason
for the large-scale surface reconstruction of the skyrmion lattice.
We saw that there are certain regions in the vast parameter space of the magnetoelastic couplings,
where the surface twist is enhanced,
but this is by no means enough to explain the order or magnitude difference
between the prediction of the purely micromagnetic theory and experimental results [@Zhang_2018].
The question of the actual reason for the stark discrepancy between theory and experiment is still open,
but in light of recent experimental results [@Tan_2024]
it is much more likely to be answered with temperature-dependent effects, such as thermal fluctuations.

The understanding of combined magnetic and elastic dynamics that we have gained in the process is a good starting point to investigate
a wide range of other phenomena.
For example, magnetoelastic coupling will cause a magnon phonon hybridization, and in the skyrmion lattice phase, this may have interesting effects on the mangon band structure.
<!--TODO: cite magnon band paper-->
The surface twist in the polarized phase is known to lead to magnon bound states [@Mueller_2016],
which may show interesting interactions with surface acoustic waves.
Hybridization between spin waves and surface acoustic waves is an active field at the moment [@Xu_2020],
and it would be interesting to see how this plays out in chiral magnets.
<!--maybe cite chiral magnetoacoustics paper?-->

# Acknowledgements {-}

I would like to thank all the people who have made this thesis possible.
First of all Markus Garst for giving me the opportunity to do this research in such a stimulating research environment.
I would also like to thank Indranil Paul who hosted me during my research stay in Paris,
where we worked together on the ferroelectric quantum criticality project.
Thanks go also to my co-authors Saheli Sarkar and Nikolas Grivas on the quantum criticality on a compressible lattice [@Sarkar_2023],
especially Saheli, who also helped me understand some of the older works on ferroelectric criticality.
Also thanks to Jan Masell for the discussions on the skyrmion surface twist.

Lastly, I would like to acknowledge all the people who proofread some of this work and gave me valuable feedback, namely Daniel Hauck, Riccardo Ciola, Konrad Scharff, Sopheak Sorn, and Mark Currle.
Also thanks to Kevin Klinge and Luzie Franke for finding my most embarrassing typos.
