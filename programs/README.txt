Programs for "The cyclic entropy inequality for five wedges of a disc at different times: a conditional proof".
Python 3.9 or newer, numpy and scipy.  Run from this folder, cone12.py before q12.py:
    ./run_and_check.sh python3 cone12.py
    ./run_and_check.sh python3 q12.py
    ./run_and_check.sh python3 cones1.py
    ./run_and_check.sh python3 half_disc_and_corner.py
    ./run_and_check.sh python3 disc_table.py
    ./run_and_check.sh python3 disc_static_check.py
    ./run_and_check.sh python3 which_inequalities.py
The script shows the output and succeeds only if the program ends without an error and its one RESULT line is "RESULT ALL CHECKS PASSED".

cone12.py                 Section 2: the cones over two rays from two quadratures, one for |c| < 1 and one for c < -1, the coefficient W(c)
                          and the laws (C4).  Writes cone12_table.npz.  Floating point.  Controls: two wrong functions break a law.
q12.py                    Section 6: the coefficient of the logarithm for six rays.  Reads cone12_table.npz.  Floating point.  Control: a
                          pair function that violates (C4) gives the wrong sign in some arrangements.  Does not test hypothesis (T).
cones1.py                 Section 2: (C2), (C3), (C4) and Lemma C from the differential equations.  Floating point.  Controls: a wrong
                          function J breaks a law; cones over pairs of rays that cross are not spacelike to each other.
half_disc_and_corner.py   Section 6: the slope 0.5274 of the bracket at 180 degrees, all times zero, from the closed form and by
                          direct quadrature.  Lemma 6: the function lambda increases from -infinity to 0, for eight angles.
                          Floating point.  Controls: a wrong constant, a wrong angle, a wrong sign.
disc_table.py             Section 6: the table for the disc in AdS4 (s = 1): extremal surfaces with different times on two radii, the bracket B
                          and the difference of the potential Lambda, for four cut-offs and two meshes.  Uses extremal_disc_solver.py (a
                          module, not run by itself).  Floating point.  About four minutes.  Controls: the area without the term 2x, a wrong
                          slope at x = 0, the mesh and the cut-off of version 2.0.
disc_static_check.py      Section 6: the value 0.0932 (144 degrees, times zero) by a program without common code, linear finite elements on four
                          meshes.  Exact control: the half-disc, 1 - E0 = 0.2637.  Floating point.  Controls: a functional with a wrong
                          weight and the coarsest mesh are noticed.
which_inequalities.py     Section 7: the cyclic inequality is the sum of five brackets, and it does not follow from the brackets, SSA
                          and MMI if two neighbours have more than 180 degrees; the two inequalities that are violated near a null
                          plane do not follow in any of the 144 tested cases.  Exact fractions; a floating-point linear program only proposes the lists of numbers.
                          Controls: no list is found where the inequality follows; with half the coefficient it no longer follows.
output/                   the lines that the programs printed on 25 December 2026
disc_table.py finds extremal surfaces for s = 1 in floating point.  No program tests the spaces K_s with s < 1 or Theorems G, H and K.
