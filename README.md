# The cyclic entropy inequality for five wedges of a disc at different times: a conditional proof

**Arhan Canli** (Quantavane). Preprint, version 1.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question, and whose it is
In a static holographic state the entropies of five regions obey the cyclic inequality

    S(A1A2A3) + S(A2A3A4) + S(A3A4A5) + S(A4A5A1) + S(A5A1A2)
        >=  S(A1A2) + S(A2A3) + S(A3A4) + S(A4A5) + S(A5A1) + S(A1A2A3A4A5).

It was found and proved for static states by N. Bao, S. Nezami, H. Ooguri, B. Stoica, J. Sully and M. Walter ([arXiv:1505.07839](https://arxiv.org/abs/1505.07839)). In a state that depends on time the entropy is the area of an extremal surface (Hubeny, Rangamani and Takayanagi, HRT). In three bulk dimensions B. Czech and X. Dong ([arXiv:1905.03787](https://arxiv.org/abs/1905.03787)) proved this inequality and many others for simply connected bulks. In four bulk dimensions some static inequalities [fail](https://github.com/arhancanli/quantavane-hrt-entropy-cone-violation), and for the cyclic one the question is open. G. Grimaldi ([arXiv:2611.41674](https://arxiv.org/abs/2611.41674)) and N. Bao and C. Ferko ([arXiv:2608.25287](https://arxiv.org/abs/2608.25287)) use it for equal wedges of a disc or ring.

Here a disc is cut into five wedges by straight radii, in the vacuum of AdS4. The circle lies at one time, and each radius has its own time function.

## Results
- **Theorem 2 (conditional).** Let the five radii be spacelike to each other, with the same time at the centre and with slopes less than one, and let no two neighbouring wedges have more than 180 degrees together. **Under the hypotheses below, which are assumed and not proved**, the cyclic inequality holds with strict sign. The proof is a statement on two radii: for a wedge Y of angle 180° − x, 0 < x < 180°, with any such times on its two radii,

      S(disc without Y) − S(Y)  >  (x / 180°) S(disc).

  The same holds for every odd number of wedges.
- **Theorem 1.** Six wedges that meet at one point, at any slopes in time: the coefficient of the logarithm of the cutoff in the cyclic inequality has the right sign. This assumes that the surfaces exist and obey strong subadditivity, and uses nothing else. It is no evidence that the cyclic inequality is special.
- **Proposition 8 (conditional, one more hypothesis).** The same as Theorem 2 for equal wedges whose edges are congruent curves that turn with the radius.

### The hypotheses of Theorem 2
Open the angle of the larger region step by step. This leads to spaces K_s, 0 < s <= 1, which are AdS4 with a line of cone points; K_1 is AdS4. Assumed is, for each pair of radii that is used:

- (A) for every s an extremal disc M_s in K_s, spacelike, not causally related to itself or to its edge, which bounds a region on a spacelike slice, crosses the line of cone points transversally and has the usual expansions there, at the edges and at the corners; for s = 1 it is the HRT surface;
- (B) the cut area of M_s is absolutely continuous in s, with the derivative given by the first variation, and the errors are uniform on s >= s_0 > 0;
- (C) the smaller region has a uniformly spacelike slice on which its surface has the least area, and which is regular near one point of the arc.

We prove these hypotheses for no choice of the times. For s < 1 they are open even if all times are zero. Wall's theorem on maximin surfaces does not give them.

### The idea
If the larger region is opened by a small angle, its area grows by the flux of the rotation field through a section of its surface. The difference to the flux of the hemisphere has a potential on the surface which has no critical point away from the axis, by an argument with light cones and nodal domains. Counting the components of the sets where the potential is large gives the sign. No surfaces of different regions are cut with each other.

## What was known before from our side
The [preprint on polygon symmetry](https://github.com/arhancanli/quantavane-hrt-polygon-symmetry), version 1.2, has the inequality for equal wedges with slopes below sin 36°, and for special combinations of times, under hypotheses on the regions themselves. The [inequality map](https://github.com/arhancanli/quantavane-hrt-inequality-map), Section 13, has it for wedges with any angles under the same condition, if all radii have the same time function, again under hypotheses on the regions themselves. Its Theorem 21 and Corollary 22 have it **without** hypotheses on the surfaces, for all angles, if the slopes are below a bound that is not explicit. The new theorem covers all slopes below one, but assumes more: surfaces in the auxiliary spaces K_s.

## What it does not say
- Nothing without the hypotheses, beyond small slopes and what a symmetry of the disc makes of them (Section 8).
- Two neighbours above 180 degrees, a circle that is not at one time, slopes equal to one, other states, other dimensions, general regions: open.
- The two static inequalities that fail near a null plane are not proved by this argument. Section 7 shows where it stops, and a program checks this in fractions for 12 choices of the angles.
- The numerical tests of Section 6 have no error bounds and concern AdS4 only (s = 1). For edges that turn 27 of 30 cases were solved, on one mesh; the other three failed for a reason that lies in the solver. A second solver confirms the sign, and is two to three per cent off for large slopes because its mesh is coarse. The solvers are not in this repository.

## Programs
Python 3.9 or newer with `numpy` and `scipy`. Both contain controls that must fail.

| Program | What it does |
|---|---|
| `half_disc_and_corner.py` | the exact slope 0.5274 of the bracket at 180 degrees if all times are zero, in two ways; Lemma 6 on the corners, for eight angles |
| `which_inequalities.py` | exact fractions: what the brackets, strong subadditivity and monogamy imply together, and what they do not imply |

    cd programs && ./run_and_check.sh python3 half_disc_and_corner.py
    ./run_and_check.sh python3 which_inequalities.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. The search for earlier work was small; Section 9 of the paper says where we looked and where not. We are grateful for references. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
