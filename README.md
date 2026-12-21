# A trichotomy for the chain law on orthocomplemented projective planes

Alastair Hewitt (antÉ – Institute for Research in Anticipatory Systems), working draft, December 2026.

This repository is private while the details of the paper are worked out. The draft has not been released, and it has no DOI.

The repository holds the paper and the script that accompanies it:

- `chain_law_trichotomy.tex`: the paper, one file in the class `amsart`;
- `chain_law_trichotomy.pdf`: the compiled draft, 23 pages;
- `anc/`: the ancillary script of the section *Computer check* and its recorded runs; `anc/README.txt` says what the script checks, maps the statements of the paper to it, and gives the commands.

On an orthocomplemented projective plane, a grade gives each point x and each element P a number g(x, P) in [0, 1] that vanishes exactly when x is orthogonal to P and obeys the chain law g(x, Q) = g(x, P) g(x_P, Q) for Q ≤ P, where x_P is the Sasaki projection. No sum rule, symmetry or strict certainty is assumed. The paper shows that exactly one of three cases holds throughout the plane. In the case M the grade obeys the maximum on orthogonal joins. In the case A a unique positive power of the grade is a transition probability, and the plane is a subplane of the real, complex, quaternionic or octonionic projective plane, with that power equal to the standard weight. In the case V, from every point and along every line through it, there are orthogonal pairs of points on which both readings are arbitrarily small. One number, read from one point along one line, decides the case, and the sum rule holds exactly when that number is 1/2. The trichotomy extends to complete irreducible atomistic orthomodular lattices with the covering property of rank at least three, and to tables of grades with single exclusions. Classical structure does not exclude the case V: a plane that is not Moufang carries a symmetric strict grade with the chain law and contains every classical plane with every power of its standard weight.

The paper builds on *Transition probabilities with the chain law fix the scalars of a Hermitian space*, [ajhewitt/chain-law-hermitian](https://github.com/ajhewitt/chain-law-hermitian), [doi:10.5281/zenodo.25033266](https://doi.org/10.5281/zenodo.25033266), and *Transition probabilities on orthocomplemented projective planes*, [ajhewitt/chain-law-planes](https://github.com/ajhewitt/chain-law-planes), [doi:10.5281/zenodo.25033319](https://doi.org/10.5281/zenodo.25033319).

## Running the check

The script checks identities on planes where they must hold and the steps of one construction on finite data; it does not test the proofs. It needs Python 3 and only the standard library, and all arithmetic is exact:

```
cd anc
python3 -I -B sharpness_check.py
python3 -I -B sharpness_check.py --mutate
```

The script ends by reporting whether its checks passed, and `anc/sharpness_check_run.txt` holds the recorded runs.

## Building the PDF

Run `pdflatex chain_law_trichotomy.tex` three times, for the references. The source uses the class `amsart` and the packages `fontenc`, `inputenc`, `lmodern`, `amsmath`, `amssymb`, `amsthm`, `booktabs`, `geometry` and `hyperref`, all part of the standard LaTeX distributions.

## Versions

The working draft is on `main`; later changes will go to the branch `next` until they are merged. [`CHANGES.md`](CHANGES.md) will list the changes between versions once there is a release.

## Licence

The paper and the script are licensed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0); see [`LICENSE.md`](LICENSE.md).

## Contact

Alastair Hewitt, hewitt@ante.institute, ORCID [0009-0005-0373-993X](https://orcid.org/0009-0005-0373-993X).
