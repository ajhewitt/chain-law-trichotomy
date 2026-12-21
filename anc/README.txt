Ancillary files for
A. Hewitt, A trichotomy for the chain law on orthocomplemented projective planes (2026).

Section 13 of the paper says what the script checks. The script's docstring gives the details and
the arguments of the recorded runs.

  sharpness_check.py       Section 11: the walk identity (12) for the cost pairs of the original
                           planes, checked as p(x, y) = p(x, j^perp) p(y, i^perp) on random walks of
                           the planes over Q, Q(i) and the rational quaternions; the graph Omega of
                           Table 1 and its cost pair; and the insertions of Lemma 11.4 and the rounds of
                           Lemma 11.5, run on finite initial data in eight runs.
  sharpness_check_run.txt  the recorded output of the script, without and with --mutate.

Statement map

  Section 11, original planes  A: (12) in multiplicative form, with the sum rule on lines, the Sasaki
                               projection and the chain law used in the paragraph; the octonionic
                               plane is not checked.
  Table 1, the graph Omega     B1: bipartite, any two lists share at most one vertex, no four-cycle;
                               B2: D = 2 and A = 1 form a cost pair satisfying (12).
  Lemma 11.4                   C1 to C8: (13), (14) and (15), with the agreement of the two
                               prescriptions (15), at every insertion; the conventions of a cost pair,
                               (12) on every walk and the absence of four-cycles after every round.
  Lemma 11.5                   C1 to C8: (16) at every insertion; after every round, the bound d/3 on
                               positive finite values at external pairs, at most one neighbour in each
                               fragment for every inserted vertex, and the initial values unchanged.
  Lemmas 11.1 to 11.3          not checked by the script.
  Theorem 4                    not checked: the script runs finitely many rounds on finite data.

The script uses exact arithmetic and needs only the Python 3 standard library. Run it from this
folder:

  python3 -I -B sharpness_check.py
  python3 -I -B sharpness_check.py --mutate

With --mutate it also runs altered versions of the claims it checks: a wrong factor in the identity
of part A, an extra edge in Omega, and seven changes to the construction (r_z = d, a pair that is not
eligible, a shift of the values (15), a changed initial value, an insertion for a pair that has a
common neighbour, a value below (16), and a second common neighbour). Each must be detected; the
recorded run includes this.

The script checks finite instances of one construction. It does not test the proofs, and the
infinite construction of Section 11 rests on the proof.
