\printunsrtglossary[type=symbols,style=long,title={List of symbols}]


# Introduction {-}

The ways in which physical processes are changed by elasticity is of fundamental interest
in many areas in condensed matter science.
In some cases elastic coupling is just a small perturbation,
in others the inclusion of elastic coupling drastically changes the outcomes.
<!--* We seek to understand which is which and why-->
The most interesting cases are of course the latter,
where elastic coupling does not just lead to purely quantitative change,
which may be absorbed into macroscopic model parameters,
but instead leads to a quantitative change 
through the breaking of a symmetry, introduction of a new length- or energy scale.
In this work we explore two topics in which
coupling to elasticity changes the physics at large scales:
Phase transitions and magnetism.
<!--continuous phase transitions and chiral magnetism.-->

<!--
   -* Identify common theme everything
   -    * Subtle ways in which coupling to an elastic medium changes the scale of physical processes
   -    * discussion of length scale, emphasize that this is not related to lattice scale
   -    * symmetry breaking: Lorentz symmetry in case of qccl, 
   -->

When a system is tuned close a continuous phase transitions,
critical fluctuations drive the system towards universal behavior,
which is only determined by symmetry and dimension.
In reality, phase transitions do not happen in perfect lattices,
where each degrees of freedom, <!--such as magnetic moments, polarization or ,-->
is rigidly pinned to a specific position in space,
as introductory statistical physics courses may have you believe.
Instead these degrees of freedom are usually carried by a medium,
which can move, bend, and stretch.
It is intuitive that the fluctuations of the degrees of freedom undergoing the transition,
and the fluctuations of the underlying lattice are intimately connected.
Thus, continuous phase transitions, where fluctuations strongly affect macroscopic properties,
the influence of elastic coupling can be felt.
We seek to understand under which conditions this coupling is non-perturbative, and thus changes the universal behavior,
i.e. does change the inclusion of lattice coupling change the universality class of a phase transition?
<!--We will explore this question for both classical and continuous phase transitions.-->

Another particularly interesting case
where the physics at large scales shows strong elastic influence is seen in chiral magnets.
The breaking of inversion symmetry in these materials allows for an antisymmetric exchange interaction
called Dzyaloshinsky-Moriya interaction (DMI) [@Dzyaloshinsky_1958;@Moriya_1960],
which favors a twist in the magnetization.
As a consequence chiral magnets host a diverse set of modulated spin textures,
such as magnetic helices, cycloids and skyrmions [@Bogdanov1989;@Muhlbauer_2009].
As a result of magnetoelastic coupling chiral magnets also host modulated strain textures.
The low symmetry of the crystal structure of chiral magnets with tetrahedral point group allows for chiral magnetoelastic coupling contributions
which can cause the strain texture to be of lower symmetry than the magnetic texture.

At the boundaries of bulk chiral magnets, uncompensated DMI leads to phenomena known as chiral surface twists.
Most phases in chiral show a surface twist such as the full polarized state [@Rybakov_2013]
and the skyrmion lattice [@Zhang_2018].
However, experimental observations show that the length scale on which the skyrmion surface twist
penetrates into the bulk is an order of magnitude larger than theory predicts [@Zhang_2018;@Schneider_2018;@Tan_2024].
We explore magnetoelastic coupling as a possible explanation.
However, it turns out that in this particular case the effect of the elastic coupling is perturbative,
meaning that it only leads to slight modifications of the surface twist on the order of the magnetoelastic energy scale.
Nonetheless the complicated interplay of magnetic and elastic degrees of freedom,
both coming with non-trivial boundary conditions, has some interesting surface effects.

The body of this thesis is structured as follows:
First, the basics of elasticity theory are covered in [@sec:theory-of-elasticity],
introducing concepts that will be used throughout the whole thesis.
It also introduces some non-standard notation, therefore it is recommended
that even readers with prior knowledge on elasticity at least skim the section on continuum mechanics.

The first part of the thesis is dedicated to critical phenomena and how they interact with elasticity,
with a focus on highly symmetric models with a generic quadratic coupling to strain.
An introduction chapter on critical phenomena is given in [@sec:intro-critical-phenomena], introducing the renormalization group (RG) method and how it is used to derive the universal properties of classical and quantum phase transitions.
Readers already familiar with the matter may safely skip this chapter, without loss of insight.
If in later chapters specific formulas are used, they will be referenced explicitly.
In [@sec:classical-criticality-review] we build up an understanding of the theory of classical phase transitions with lattice coupling, which was an active topic in the 60s and 70s.
This chapter is essentially a literature review,
that is concerned with some seminal contributions to this topic,
like the Fisher-renormalization of the critical exponents [@Fisher1968],
which is caused by lattice coupling at constant volume,
the Larkin-Pikin mechanism [@LarkinPikin1969],
which allows to express the free energy of the compressible system in terms of the free energy of the rigid system,
and an RG analysis of a phase transition on an anisotropic cubic lattice, performed by @BergmanHalperin1976,
which connects the Fisher-renormalized exponents correspond to Fisher-renormalized fixed points in the RG flow.
We go though these works in detail not just because they are interesting in their own right, which they are,
<!--* tricritical elasticity where the Larkin-Pikin mechanism is used explicitly-->
	<!--* chapter on tricritical elasticity-->
		<!--* uses Larkin-Pikin-->
but also because they are laying the ground work
for the understanding of the corresponding quantum phase transition,
coupling to a compressible lattice, which is the topic of [@sec:quantum-criticality-on-a-compressible-lattice].
Specifically, it is important to understand how some of the approaches to the classical theory fail,
because the breaking of Lorentz invariance by the elastic coupling introduces a non-analyticity that breaks,
some of the assumptions that lead to Fisher-renormalization.
In the RG analysis the quantum theory turns out to be quite different than the classical counterpart.
As one usually expects it is more singular, which leads to additional instabilities.
Finally, in [@sec:ferroelectric-qc] we discuss the ferroelectric quantum phase transition with lattice coupling,
where the order parameter represents an optical phonon which couples to the acoustic phonons in ways that go beyond a purely compressive interaction, by also allowing for coupling to shear modes.
Additionally, in a ferroelectric long-range dipolar interaction become important,
which already has interesting effects in the rigid model.
	<!--* taking the classical limit of the RG equations we can see that it follows the same mechanism as the generic model, with Fisher-renormalized fixed points-->
	<!--* the theme of asymptotic instabilities becoming instabilities at a finite scale continues here as case of -->

TODO: section references

The second part of the thesis explores the effects of elastic coupling on the non-collinar spin texture in chiral magnets.
In [@sec:chiral-magnets-in-the-micromagnetic-framework] a breef introduction on micromagnetism is given
and the relevant magnetic phases are discussed in a purely magnetic theory.

* [@sec:theory-of-magnetoelastic-coupling-in-chiral-magnets] introduces the different kinds of magnetoelastic coupling and categorises them, also shows examples where the two most important types of coupling have interesting effects
* [@sec:surface-twists] takes a look at surface twist and how they are affected by magnetoelastic coupling,
	* first the surface twist in the field polarized state
	* then the skyrmion surface twist
