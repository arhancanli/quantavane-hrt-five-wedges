# The cyclic entropy inequality for five wedges of a disc at different times: a conditional proof

**Arhan Canli** (Quantavane). Preprint, version 2.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question, and whose it is
In a static holographic state the entropies of five regions obey the cyclic inequality

    S(A1A2A3) + S(A2A3A4) + S(A3A4A5) + S(A4A5A1) + S(A5A1A2)
        >=  S(A1A2) + S(A2A3) + S(A3A4) + S(A4A5) + S(A5A1) + S(A1A2A3A4A5).

It was found and proved for static states by N. Bao, S. Nezami, H. Ooguri, B. Stoica, J. Sully and M. Walter ([arXiv:1505.07839](https://arxiv.org/abs/1505.07839)). In a state that depends on time the entropy is the area of an extremal surface (Hubeny, Rangamani and Takayanagi, HRT). In three bulk dimensions B. Czech and X. Dong ([arXiv:1905.03787](https://arxiv.org/abs/1905.03787)) proved this inequality and many others for simply connected bulks. In four bulk dimensions some static inequalities [fail](https://github.com/arhancanli/quantavane-hrt-entropy-cone-violation), and for the cyclic one the question is open. G. Grimaldi ([arXiv:2611.41674](https://arxiv.org/abs/2611.41674)) and N. Bao and C. Ferko ([arXiv:2608.25287](https://arxiv.org/abs/2608.25287)) use it for equal wedges of a disc or ring.

Here the regions are wedges with straight edges in the vacuum of AdS4: six wedges that meet at one point, and a disc that is cut into five wedges by radii. The circle of the disc lies at one time, and each radius has its own time function.

## Results
The three main results have different status.

| | What | Status |
|---|---|---|
| **Theorem 1** (a), (b) | Two rays from one point that are spacelike to each other, at any slopes in time: the extremal surface is unique in a natural class, and it is a cone. The coefficients of the logarithm of these cones obey strong subadditivity with strict sign. | proved |
| **Theorem 1** (c) | Six wedges that meet at one point, at any slopes: the logarithmic term of the cyclic inequality has the right sign, strictly. | proved under hypothesis (T) for the two regions with four edges |
| **Theorem D, Corollary E** | The disc with the times (g, g, l, -g, -l) or (g, g, g, -g, -g) on the radii, at suitable angles, slopes up to one: the cyclic inequality at every cutoff, for *maximin areas with a cutoff*. | proved, without a hypothesis on surfaces; that these numbers are areas of extremal surfaces is not shown |
| **Theorem 2** | The disc with general times, slopes less than one, no two neighbouring wedges with more than 180 degrees together, for example five equal wedges: the cyclic inequality with strict sign. | **conditional**, hypotheses (A), (B), (C) below; unchanged from version 1.0 |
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

We prove these hypotheses for no choice of the times. For s < 1 they are open even if all times are zero. Wall's theorem on maximin surfaces does not give them.

### The ideas
*Cones.* In terms of the arc length l every cone over two rays is U² = 1/2 + A cosh 2l, for spacelike and timelike planes alike, with one number A > 0. A minimum principle shows that one function J(A) is concave with J(0) = 1 and slope at most 2, and both laws that give strong subadditivity follow from this.

*Opposite times.* The angle that the large region has in excess is inserted into a slice as a flat strip at time zero. Every surface has to cross it, and the rest is the small region, used twice.

*General times.* If the larger region is opened by a small angle, its area grows by the flux of the rotation field through a section of its surface. The difference to the flux of the hemisphere has a potential on the surface which has no critical point away from the axis, by an argument with light cones and nodal domains. Counting the components of the sets where the potential is large gives the sign. No surfaces of different regions are cut with each other.

## What was known before from our side
The [preprint on polygon symmetry](https://github.com/arhancanli/quantavane-hrt-polygon-symmetry), version 1.2, has the inequality for equal wedges with slopes below sin 36°, and for special combinations of times, under hypotheses on the regions themselves. The [inequality map](https://github.com/arhancanli/quantavane-hrt-inequality-map), Section 13, has it for wedges with any angles under the same condition, if all radii have the same time function, again under hypotheses on the regions themselves. Its Theorem 21 and Corollary 22 have it **without** hypotheses on the surfaces, for all angles, if the slopes are below a bound that is not explicit. Theorem 2 covers all slopes below one, but assumes more: surfaces in the auxiliary spaces K_s. The case of small slopes is a statement of continuity, since the static inequality is strict; in this sense it is trivial, and it is not repeated here. The two families of Corollary E are in the preprint on polygon symmetry, Section 11, for extremal surfaces and under hypotheses on them.

## Work of others that Theorems 1 and D rest on
The cones for rays in a spacelike plane are due to N. Drukker, D. J. Gross and H. Ooguri ([hep-th/9904191](https://arxiv.org/abs/hep-th/9904191)), for entropies to T. Hirata and T. Takayanagi ([hep-th/0608213](https://arxiv.org/abs/hep-th/0608213)). The cone for rays in a timelike plane was found by M. Kruczenski ([hep-th/0210115](https://arxiv.org/abs/hep-th/0210115)) for a Wilson loop; see also G. Cuomo, S. Giombi and L. Tizzano ([arXiv:2608.03704](https://arxiv.org/abs/2608.03704)). One of the two laws, for rays in a spacelike plane, was derived from strong subadditivity by H. Casini, M. Huerta and L. Leitao ([arXiv:0811.1968](https://arxiv.org/abs/0811.1968)); here it is derived from the surfaces.

Maximin areas are due to A. C. Wall ([arXiv:1211.3494](https://arxiv.org/abs/1211.3494)). Cutting and folding at a mirror was used in static states by M. Headrick ([arXiv:1312.6717](https://arxiv.org/abs/1312.6717)) and by H. Casini and M. Huerta ([arXiv:1203.4007](https://arxiv.org/abs/1203.4007)).

## What is not shown
- Hypothesis (T), and the hypotheses (A), (B), (C) of Theorem 2.
- That maximin areas with a cutoff are areas of extremal surfaces, and that the sign in Theorem D is strict.
- Five equal wedges at different times without hypotheses, beyond small slopes and what a symmetry of the disc makes of them (Section 9).
- Two neighbours above 180 degrees in general, a circle that is not at one time, other states, general regions.
- The two static inequalities that fail near a null plane are not proved by these arguments. Section 7 shows where the proof of Theorem 2 stops, and a program checks this in fractions for 12 choices of the angles.
- The numerical tests of Section 6 have no error bounds. Those on the disc concern AdS4 only (s = 1). For edges that turn 27 of 30 cases were solved, on one mesh; the other three failed for a reason that lies in the solver. A second solver confirms the sign, and is two to three per cent off for large slopes because its mesh is coarse. These solvers are not in this repository.

## Programs
Python 3.9 or newer with `numpy` and `scipy`. All five contain controls that must fail. The programs on cones and on the half-disc use floating point without error bounds.

| Program | What it does |
|---|---|
| `cone12.py` | cones over two rays from two quadratures: one cone for each c < 1, the coefficient W(c), the two laws; writes the table for the next program |
| `q12.py` | six rays: the numbers of Section 6, and 1068 random arrangements; hypothesis (T) is not tested |
| `cones1.py` | the same cones from the differential equations: the function J, the laws, and that cones over pairs of rays without crossing are spacelike to each other |
| `half_disc_and_corner.py` | the exact slope 0.5274 of the bracket at 180 degrees if all times are zero, in two ways; Lemma 6 on the corners, for eight angles |
| `which_inequalities.py` | exact fractions: what the brackets, strong subadditivity and monogamy imply together, and what they do not imply |

    cd programs && ./run_and_check.sh python3 cone12.py      # before q12.py
    ./run_and_check.sh python3 q12.py
    ./run_and_check.sh python3 cones1.py
    ./run_and_check.sh python3 half_disc_and_corner.py
    ./run_and_check.sh python3 which_inequalities.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. The search for earlier work was small; Section 10 of the paper says where we looked and where not. We are grateful for references. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Changes
**2.0** (25 December 2026). Theorem 1: version 1.0 assumed that the surfaces exist and obey strong subadditivity; both are now proved, the sign is strict, and the remaining hypothesis (T) is stated. It was used in version 1.0 without being named. Section 8 on maximin areas and three programs are added. Theorem 2 is unchanged. Theorems, lemmas and equations of version 1.0 keep their numbers; the old Sections 8 and 9 are now 9 and 10.
**1.0** (25 December 2026).

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
