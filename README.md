# The cyclic entropy inequality for five wedges of a disc at different times

**Arhan Canli** (Quantavane). Preprint, version 4.0, 26 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question, and whose it is
In a static holographic state the entropies of five regions obey the cyclic inequality

    S(A1A2A3) + S(A2A3A4) + S(A3A4A5) + S(A4A5A1) + S(A5A1A2)
        >=  S(A1A2) + S(A2A3) + S(A3A4) + S(A4A5) + S(A5A1) + S(A1A2A3A4A5).

It was found and proved for static states by N. Bao, S. Nezami, H. Ooguri, B. Stoica, J. Sully and M. Walter ([arXiv:1505.07839](https://arxiv.org/abs/1505.07839)). In a state that depends on time the entropy is the area of an extremal surface (Hubeny, Rangamani and Takayanagi, HRT). In three bulk dimensions B. Czech and X. Dong ([arXiv:1905.03787](https://arxiv.org/abs/1905.03787)) proved this inequality and many others for simply connected bulks. On 24 December 2026 T. Chen published a [proof in Lean](https://github.com/OpenRSI-Foundation/physics-commons/issues/6776) for five intervals that fill one boundary circle of a rotating AdS3 wormhole; we have not checked it. In four bulk dimensions some static inequalities [fail](https://github.com/arhancanli/quantavane-hrt-entropy-cone-violation), and for the cyclic one the question is open. G. Grimaldi ([arXiv:2611.41674](https://arxiv.org/abs/2611.41674)) and N. Bao and C. Ferko ([arXiv:2608.25287](https://arxiv.org/abs/2608.25287)) use it for equal wedges of a disc or ring.

Here the regions are wedges with straight edges in the vacuum of AdS4: six wedges that meet at one point, and a disc that is cut into five wedges by radii. The circle of the disc lies at one time, and each radius has its own time function.

## Results
The main results have different status.

| | What | Status |
|---|---|---|
| **Theorem 1** (a), (b) | Two rays from one point that are spacelike to each other, at any slopes in time: the extremal surface is unique in a natural class, and it is a cone. The coefficients of the logarithm of these cones obey strong subadditivity with strict sign. | proved |
| **Theorem 1** (c) | Six wedges that meet at one point, at any slopes: the logarithmic term of the cyclic inequality has the right sign, strictly. | proved under hypothesis (T) for the two regions with four edges |
| **Theorem D, Corollary E** | The disc with the times (g, g, l, -g, -l) or (g, g, g, -g, -g) on the radii, at suitable angles, slopes up to one: the cyclic inequality at every cutoff, for *maximin areas with a cutoff*. | proved, without a hypothesis on surfaces; that these numbers are areas of extremal surfaces is not shown |
| **Theorem 2** | The disc with general times, slopes less than one, no two neighbouring wedges with more than 180 degrees together, for example five equal wedges: the cyclic inequality with strict sign. | **conditional**, hypotheses (A), (B), (C) below; unchanged from version 1.0 |
| **Theorem G** | If all times are zero, the hypotheses of Theorem 2 hold, for every angle and every cone parameter 0 < s <= 1, with (B) in an integrated form. The finite part of the area is concave in s. | proved; the inequality itself was known for times zero |
| **Theorem H, Corollary I** | The disc with general times and *small* slopes, no two neighbouring wedges with more than 180 degrees together: for extremal surfaces the left side of the cyclic inequality exceeds the right side by at least c π. One bound on the slope and one c > 0 serve all angles. | proved, without hypotheses; the bound on the slope is not explicit |
| **Theorem K** | The disc with general times, *all slopes less than one*, no two neighbouring wedges with more than 180 degrees together, at every cutoff by a tube around the axis: extremal discs exist and are spacelike, and the cyclic inequality with strict sign holds for J, the **least area among extremal discs**. | proved, without (A), (B), (C); **not a statement on entropies**: J is at least the entropy, and equality for the three-wedge regions is not known |
| **Corollary L** | The same inequality for maximin areas at this cutoff. | conditional: (H) the maximin area of each three-wedge region is the area of an extremal disc |
| **Theorem Q, Corollary R** | The disc with radii that are *not too steep* (an explicit condition (E)), no two neighbouring wedges with more than 180 degrees together: the cyclic inequality with strict sign for **HRT entropies**, with the cutoff removed. For five equal wedges: all times with slopes up to 0.90; or four radii at one time and the fifth with any slope below one; in both cases with radii that are spacelike to each other. The extremal surfaces are discs and least on a slice, among surfaces of every genus. | proved, without (A), (B), (C), (H); the usual behaviour at the edges is part of the definition of the surfaces, as in Theorem H |
| **Theorem V** | An edge that is star-shaped in space-time for a Killing field bounds an extremal disc; it is the only surface with the least area, among extremal surfaces of every genus with the usual behaviour at the edge. | proved |
| **Proposition 8** | The same as Theorem 2 for equal wedges whose edges are congruent curves that turn with the radius. | conditional, one more hypothesis |

Theorem 2 is a statement on two radii: for a wedge Y of angle 180° − x, 0 < x < 180°, with any such times on its two radii,

    S(disc without Y) − S(Y)  >  (x / 180°) S(disc).

The same holds for every odd number of wedges. Theorem D is this inequality with "at least" for opposite times on the two radii, for maximin areas.

**Hypothesis (T)** says that the HRT surface of a region with four edges at the common point has tangent cones there and behaves near the edges as one expects. We do not prove it. Theorem 1 is no evidence that the cyclic inequality is special: it uses only strong subadditivity.

### The hypotheses of Theorem 2
Open the angle of the larger region step by step. This leads to spaces K_s, 0 < s <= 1, which are AdS4 with a line of cone points; K_1 is AdS4. Assumed is, for each pair of radii that is used:

- (A) for every s an extremal disc M_s in K_s, spacelike, not causally related to itself or to its edge, which bounds a region on a spacelike slice, crosses the line of cone points transversally and has the usual expansions there, at the edges and at the corners; for s = 1 it is the HRT surface;
- (B) the cut area of M_s is absolutely continuous in s, with the derivative given by the first variation, and the errors are uniform on s >= s_0 > 0;
- (C) the smaller region has a uniformly spacelike slice on which its surface has the least area, and which is regular near one point of the arc.

We prove these hypotheses only if all times are zero (Theorem G), with (B) in the integrated form that the proof uses. For times that are not all zero they are open for s < 1. Wall's theorem on maximin surfaces does not give them.

### All slopes below one: discs
Theorem K replaces the entropy by J, the least area among extremal *discs* with the same edge, where the edges lie on a tube around the axis as a cutoff. For a wedge Y of angle 180° − x with any times on its radii whose slope, measured between any two points of the edge, is below one,

    J(disc without Y)  >  J(Y) + (x / 180°) S(disc).

There is no hypothesis on surfaces. In return this is not yet an inequality for entropies. J is at least the entropy. For the small region this is the direction that one needs, for the large region it is not. Missing are (H), that the entropy of the large region is the area of an extremal disc at all, and the limit in which the cutoff is removed. (H) could fail in three ways: a surface with handles, a disc that is not extremal, or a gap between the maximin area and J. The discs are not shown to be embedded, to lie on a slice or to be unique. The cutoff takes a small disc around the centre away from the two-wedge regions and leaves it in the three-wedge regions.

### Small slopes
*Slope at most κ* means |f(p) − f(q)| <= κ |p − q| for all pairs of points p, q on the edge of a wedge, with the straight distance, also for p and q on different radii. If the two radii of a wedge Y of angle 180° − x satisfy this with a small number κ, then

    S(disc without Y) − S(Y) − (x / 180°) S(disc)  >=  c x        (in the limit of a small cutoff),

with the same κ and c > 0 for all 0 < x < 180°. The surfaces exist and are the least extremal ones in a class with the usual behaviour at the edge; surfaces that behave worse there are excluded by definition, not by a proof. For five wedges with fixed angles this is a statement of continuity and was known (inequality map, Theorem 21); new for five wedges is only that one bound serves all angles. For one pair of radii near 180 degrees continuity is not enough, because the static value goes to zero with x.

### The ideas
*Cones.* In terms of the arc length l every cone over two rays is U² = 1/2 + A cosh 2l, for spacelike and timelike planes alike, with one number A > 0. A minimum principle shows that one function J(A) is concave with J(0) = 1 and slope at most 2, and both laws that give strong subadditivity follow from this.

*Opposite times.* The angle that the large region has in excess is inserted into a slice as a flat strip at time zero. Every surface has to cross it, and the rest is the small region, used twice.

*Times zero.* The surface is a graph over a domain in the plane of directions, and it solves a problem of Jenkins and Serrin; existence is a theorem of A. Del Prete, J. M. Manzano and B. Nelli.

*Small slopes.* The angle that the large region has in excess is again inserted as a strip. Its price is larger than that of the hemisphere by an amount proportional to x, and the times cost less than that in proportion to x.

*Discs.* For a fixed map of a disc into space the energy has exactly one maximum over the times; this maximum is then minimized over the maps. For slopes below one it controls the energy of the map in space, so a least disc exists. The method is due to C. Greco for fixed boundary values. Light cones show that no tangent plane is light-like.

*General times.* If the larger region is opened by a small angle, its area grows by the flux of the rotation field through a section of its surface. The difference to the flux of the hemisphere has a potential on the surface which has no critical point away from the axis, by an argument with light cones and nodal domains. Counting the components of the sets where the potential is large gives the sign. No surfaces of different regions are cut with each other.

*From discs to entropies.* On an extremal surface the normal part of a Killing field solves an elliptic system whose two light-like components help each other (N. Engelhardt and S. Fischetti, [arXiv:1904.08423](https://arxiv.org/abs/1904.08423)). If the field is spacelike to the surface along the edge, it is so everywhere. Its flow then fills a slice with extremal surfaces, and each surface of such a family is least. For a wedge a translation of the hyperbolic plane is such a field, if the radii are not too steep.

## What was known before from our side
The [preprint on polygon symmetry](https://github.com/arhancanli/quantavane-hrt-polygon-symmetry), version 1.2, has the inequality for equal wedges with slopes below sin 36°, and for special combinations of times, under hypotheses on the regions themselves. The [inequality map](https://github.com/arhancanli/quantavane-hrt-inequality-map), Section 13, has it for wedges with any angles under the same condition, if all radii have the same time function, again under hypotheses on the regions themselves. Its Theorem 21 and Corollary 22 have it **without** hypotheses on the surfaces, for all angles, if the slopes are below a bound that is not explicit. Theorem 2 covers all slopes below one, but assumes more: surfaces in the auxiliary spaces K_s. The case of small slopes and fixed angles is a statement of continuity, since the static inequality is strict; in this sense it is trivial. Theorem H and Corollary I make the bound independent of the angles, if no two neighbours have more than 180 degrees together. The two families of Corollary E are in the preprint on polygon symmetry, Section 11, for extremal surfaces and under hypotheses on them.

## Work of others that the theorems rest on
The cones for rays in a spacelike plane are due to N. Drukker, D. J. Gross and H. Ooguri ([hep-th/9904191](https://arxiv.org/abs/hep-th/9904191)), for entropies to T. Hirata and T. Takayanagi ([hep-th/0608213](https://arxiv.org/abs/hep-th/0608213)). The cone for rays in a timelike plane was found by M. Kruczenski ([hep-th/0210115](https://arxiv.org/abs/hep-th/0210115)) for a Wilson loop; see also G. Cuomo, S. Giombi and L. Tizzano ([arXiv:2608.03704](https://arxiv.org/abs/2608.03704)). One of the two laws, for rays in a spacelike plane, was derived from strong subadditivity by H. Casini, M. Huerta and L. Leitao ([arXiv:0811.1968](https://arxiv.org/abs/0811.1968)); here it is derived from the surfaces.

Theorem G rests on the solution of the Jenkins-Serrin problem for graphs along a Killing field by A. Del Prete, J. M. Manzano and B. Nelli ([arXiv:2306.12195](https://arxiv.org/abs/2306.12195), Theorem 6.4), and Theorems G and H on the regularity theorems of R. Hardt and F.-H. Lin and of Y. Tonegawa at the edge.

The functional behind Theorem K, a maximum over times and then a minimum over maps of a disc, is due to C. Greco ([Ann. Inst. H. Poincaré 10 (1993) 239-252](https://www.numdam.org/item/AIHPC_1993__10_2_239_0/)), who solved the Dirichlet problem for harmonic maps into a product of the sphere and a time axis with it. N. Quien treated Plateau's problem in Minkowski space (Analysis 5 (1985) 43-60); we could not open that paper. That entropies are minimax values is in work of A. C. Wall, of M. Headrick and V. E. Hubeny ([arXiv:2208.10507](https://arxiv.org/abs/2208.10507)) and of B. Grado-White, G. Grimaldi, M. Headrick and V. E. Hubeny ([arXiv:2502.09894](https://arxiv.org/abs/2502.09894)).

Theorem V uses the elliptic system of N. Engelhardt and S. Fischetti ([arXiv:1904.08423](https://arxiv.org/abs/1904.08423)) and its maximum principle. For edges at one time existence is due to M. T. Anderson (Invent. Math. 69, 1982) and uniqueness for star-shaped edges to R. Hardt and F.-H. Lin (Invent. Math. 88, 1987).

Maximin areas are due to A. C. Wall ([arXiv:1211.3494](https://arxiv.org/abs/1211.3494)). Cutting and folding at a mirror was used in static states by M. Headrick ([arXiv:1312.6717](https://arxiv.org/abs/1312.6717)) and by H. Casini and M. Huerta ([arXiv:1203.4007](https://arxiv.org/abs/1203.4007)).

## What is not shown
- Hypothesis (T), and the hypotheses (A), (B), (C) of Theorem 2 if the times are not all zero. So for entropies all slopes below one are open without hypotheses; Corollary R covers equal wedges up to the slope 0.90.
- That J in Theorem K is the entropy of the three-wedge regions at a cutoff, hypothesis (H). For radii steeper than condition (E) allows it is open whether the surfaces of these regions are discs.
- Any value for the bound on the slope in Theorem H.
- That maximin areas with a cutoff are areas of extremal surfaces, and that the sign in Theorem D is strict.
- Five equal wedges at different times without hypotheses, if condition (E) fails. This can happen as soon as one radius has a slope above 0.90 near the centre.
- Whether Theorem V is known: we did not search for it.
- Two neighbours above 180 degrees in general, a circle that is not at one time, other states, general regions.
- The two static inequalities that fail near a null plane are not proved by these arguments. Section 7 shows where the proof of Theorem 2 stops, and a program checks this in fractions for 12 choices of the angles.
- The numerical tests of Section 6 have no error bounds. Those on the disc concern AdS4 only (s = 1). For edges that turn 27 of 30 cases were solved, on two meshes; the other three failed for a reason that lies in the solver. The values of the bracket B in the table for the disc change by less than 0.001 with the cutoff and the mesh; those of versions 1.0 and 2.0 were too small by up to 0.005. A second solver confirms the sign, and is one to two per cent off for large slopes because its mesh is coarse. That solver and the program for edges that turn are not in this repository. No program tests Theorems G, H, Q and V. Theorem K and the step that gives its sign (Proposition P) were tested numerically in some examples at one cutoff, also for different times with slope 0.93, without error bounds (end of Section 11.4); this program is not in this repository.

## Programs
Python 3.9 or newer with `numpy` and `scipy`. All seven contain controls that must be noticed. All except the last one use floating point without error bounds.

| Program | What it does |
|---|---|
| `cone12.py` | cones over two rays from two quadratures: one cone for each c < 1, the coefficient W(c), the two laws; writes the table for the next program |
| `q12.py` | six rays: the numbers of Section 6, and 1068 random arrangements; hypothesis (T) is not tested |
| `cones1.py` | the same cones from the differential equations: the function J, the laws, and that cones over pairs of rays without crossing are spacelike to each other |
| `half_disc_and_corner.py` | the exact slope 0.5274 of the bracket at 180 degrees if all times are zero, in two ways; Lemma 6 on the corners, for eight angles |
| `disc_table.py` | the table of Section 6 for the disc in AdS4: extremal surfaces with different times on two radii, the bracket and the difference of the potential; uses the module `extremal_disc_solver.py` |
| `disc_static_check.py` | the value 0.0932 of that table (144 degrees, times zero) by a program without common code, linear finite elements in place of polynomials, with the half-disc, where 0.2637 is exact, as a control |
| `which_inequalities.py` | exact fractions: what the brackets, strong subadditivity and monogamy imply together, and what they do not imply |

    cd programs && ./run_and_check.sh python3 cone12.py      # before q12.py
    ./run_and_check.sh python3 q12.py
    ./run_and_check.sh python3 cones1.py
    ./run_and_check.sh python3 half_disc_and_corner.py
    ./run_and_check.sh python3 disc_table.py
    ./run_and_check.sh python3 disc_static_check.py
    ./run_and_check.sh python3 which_inequalities.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. The search for earlier work was small; Section 13 of the paper says where we looked and where not. We are grateful for references. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Changes
**4.0** (26 December 2026). New Section 11. Theorem K and Corollary L: all slopes below one without the hypotheses (A), (B), (C), for the least area among extremal discs at a cutoff, not for entropies. Theorem Q and Corollary R: the cyclic inequality for HRT entropies, with strict sign and without a cutoff, for radii that are not too steep; for five equal wedges all slopes up to 0.90. Theorem V on star-shaped edges. Correction: version 3.0 said in Section 6 that the values of a program that is not used contradicted the known bracket. This reason was wrong; the values are compatible with what is proved. The program is still not used, for other reasons, which Section 6 now gives. No theorem and no number is affected. Theorems, lemmas and equations keep their numbers; the old Sections 11 and 12 are now 12 and 13.  
**3.0** (26 December 2026). Theorem G: the hypotheses of Theorem 2 hold if all times are zero; version 2.0 said that they are proved for no choice of the times. Theorem H and Corollary I: small slopes without hypotheses, with one bound for all angles. The value 0.0932 in Section 6 is confirmed by an independent program, and two programs for the disc are added. Correction: in the table for the disc the numbers B were too small by up to 0.005, because the cutoff was too large; no theorem uses them. Theorems, lemmas and equations keep their numbers; the old Sections 9 and 10 are now 11 and 12.
**2.0** (25 December 2026). Theorem 1: version 1.0 assumed that the surfaces exist and obey strong subadditivity; both are now proved, the sign is strict, and the remaining hypothesis (T) is stated. It was used in version 1.0 without being named. Section 8 on maximin areas and three programs are added. Theorem 2 is unchanged. Theorems, lemmas and equations of version 1.0 keep their numbers; the old Sections 8 and 9 are now 9 and 10.
**1.0** (25 December 2026).

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
