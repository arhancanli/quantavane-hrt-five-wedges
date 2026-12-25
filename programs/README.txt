Programs for "The cyclic entropy inequality for five wedges of a disc at different times: a conditional proof".
Python 3.9 or newer, numpy; the second program also needs scipy.  Run from this folder:
    ./run_and_check.sh python3 half_disc_and_corner.py
    ./run_and_check.sh python3 which_inequalities.py
The script shows the output and succeeds only if the program ends without an error and its one RESULT line is "RESULT ALL CHECKS PASSED".

half_disc_and_corner.py   Section 6: the slope 0.5274 of the bracket at 180 degrees, all times zero, from the closed form and by
                          direct quadrature.  Lemma 6: the function lambda increases from -infinity to 0, for eight angles.
                          Floating point.  Controls: a wrong constant, a wrong angle, a wrong sign.
which_inequalities.py     Section 7: the cyclic inequality is the sum of five brackets, and it does not follow from the brackets, SSA
                          and MMI if two neighbours have more than 180 degrees; the two inequalities that are violated near a null
                          plane do not follow in any of the 144 tested cases.  Exact fractions; a floating-point linear program only proposes the lists of numbers.
                          Controls: no list is found where the inequality follows; with half the coefficient it no longer follows.
output/                   the lines that the programs printed on 25 December 2026
Neither program computes an extremal surface at different times.  They test formulas, not the hypotheses of the theorem.
