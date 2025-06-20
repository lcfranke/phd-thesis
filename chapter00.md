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
through the breaking of a symmetry or the introduction of a new length- or energy scale.
In this work we explore two topics in which
elastic coupling to microscopic degrees of freedom changes the physics at large scales:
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
We should not be surprised that the fluctuations of the degrees of freedom undergoing the transition,
and the fluctuations of the underlying lattice are intimately connected.
Thus, continuous phase transitions, where fluctuations strongly affect macroscopic properties,
the influence of elastic coupling can be felt.
We seek to understand under which conditions this coupling is non-perturbative, and thus changes the universal behavior,
i.e. does change the inclusion of lattice coupling change the universality class of a phase transition?
<!--We will explore this question for both classical and continuous phase transitions.-->

For classical phase transitions this question was answered in the 60s and 70s [@Fisher1968;@LarkinPikin1969;@Sak1974;@BergmanHalperin1976;@de_Moura_1976;@Nattermann_1977],
but how this applies to quantum phase transitions has only recently become a focus of interest [@Chandra2020;@Han_2021;@Samanta2022;@Sarkar2023].
We will attempt to address this question in this work for the case of the case of high symmetry,
where the leading coupling is quadratic in the order parameter.
This case is relevant in quantum paraelectrics,
which are close the a ferroelectric quantum critical point [@Rowley_2014;@Coak_2020] and antiferromagnetic quantum phase transitions [@Ruegg_2008].
In the less symmetric case a bilinear coupling is present,
the order parameter strongly hybridizes with elastic excitations and critical elasticity is an effective description of the transition [@Cowley_1976;@Zacharias_2015],
such is the case in piezoelectric ferroelectrics [@Levanyuk_1970;@Villain_1970], Mott metal-insulator transitions [@Zacharias_2012;@Gati_2016]
and nematic quantum phase transitions [@Paul_2017;@Reiss_2019].

Another particularly interesting case
where the physics at large scales shows strong elastic influence is seen in chiral magnets.
The breaking of inversion symmetry in these materials allows for an antisymmetric exchange interaction
called Dzyaloshinsky-Moriya interaction (DMI) [@Dzyaloshinsky_1958;@Moriya_1960],
which favors a twist in the magnetization.
As a consequence chiral magnets host a diverse set of modulated spin textures,
such as magnetic helices, cycloids and skyrmions [@Bogdanov1989;@Muhlbauer_2009].
Through magnetoelastic coupling chiral magnets also host modulated strain textures.
The low symmetry of the crystal structure of chiral magnets with tetrahedral point group allows for chiral magnetoelastic coupling contributions
<!--which can cause the strain texture to be of lower symmetry than the magnetic texture.-->
which can cause strain textures of a similarly chiral nature. <!--TODO-->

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
In [@sec:classical-criticality-review] we build up an understanding of the theory of classical phase transitions with lattice coupling.
This chapter is essentially a literature review,
that is concerned with some seminal contributions to this topic,
like the Fisher-renormalization of the critical exponents [@Fisher1968],
which occurs in the presence of lattice coupling at constant volume,
the Larkin-Pikin mechanism [@LarkinPikin1969],
which allows to describe the compressible system
in terms of an effective Landau theory as a function of the free energy of the rigid system,
and an RG analysis of a phase transition on an anisotropic cubic lattice, performed by @BergmanHalperin1976,
which connects the Fisher-renormalized exponents to fixed points in the RG flow at finite elastic coupling.
We then apply this theory to the tricritical point in [@sec:tricritical-elasticity].
We go though the works on the classical transition on compressible lattices in detail
not just because they are interesting in their own right, which they are,
but also because they are laying the ground work
for the theory of the corresponding quantum phase transition
coupled to a compressible lattice, which is the topic of [@sec:quantum-criticality-on-a-compressible-lattice].
Specifically, it is important to understand how some of the approaches to the classical theory fail,
because the breaking of Lorentz invariance by the elastic coupling introduces a non-analyticity
that breaks some of the assumptions that lead to Fisher-renormalization.
In the RG analysis the quantum theory turns out to be quite different than the classical counterpart.
As one usually expects, it is more singular, which leads to additional instabilities.
Finally, in [@sec:ferroelectric-qc] we discuss the ferroelectric quantum phase transition with lattice coupling,
where the order parameter represents an optical phonon which couples to the acoustic phonons in ways that go beyond a purely compressive interaction, by also allowing for coupling to shear modes.
Additionally, in a ferroelectric long-range dipolar interaction become important,
which already has interesting effects in the rigid model.

The second part of the thesis explores the effects of elastic coupling on the non-collinear spin texture in chiral magnets.
In [@sec:chiral-magnets-in-the-micromagnetic-framework] a brief introduction on micromagnetism is given
and the relevant magnetic phases are discussed in a purely magnetic theory.
This is another introductory chapter that may be skipped if the reader feels they do not need it.
The nature of the lattice coupling in bulk chiral magnets
with tetrahedral symmetry is then discussed in [@sec:theory-of-magnetoelastic-coupling-in-chiral-magnets].
We find that a wide variety of different couplings may be considered
and we explore some examples in which the effects of the different couplings
such as magnetostriction and coupling to DMI-lik terms become apparent,
with a focus on the chiral symmetry breaking of these couplings.
Finally, in [@sec:surface-twists] we discuss chiral surface twists
both in the collinear and the skyrmion phase.
We show how they are affected by magnetoelastic coupling using a mix of analytical and numerical methods.
In the end we will see that magnetoelastic coupling can not explain experimental observations
of the skyrmion surface twist, leaving the question open for further investigations.
