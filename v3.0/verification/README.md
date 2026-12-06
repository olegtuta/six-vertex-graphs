# Version 3.0 verification

The motif indices refer to [arXiv:2606.00290v4](https://arxiv.org/abs/2606.00290v4).
The earlier results for F26 and F74 are documented in the
[version 2.0 deposit](https://doi.org/10.5281/zenodo.24437581).

## Constructions and finite inequalities

Run from this directory with Python 3.11 or later. No third-party Python
packages are required.

```sh
python -B verify.py --csv comparison.recomputed.csv
python -B verify_regions.py
```

The first command recounts all 78 rational constructions. It checks that
the labelled isomorphism classes and their complements partition all
32,768 labelled graphs on six vertices. The exact values in
`comparison.csv` are densities of particular constructions. The last
numeric column is the numerical upper estimate printed by Bodnár et al.
where applicable. It is included for comparison. To recount selected
witnesses, run, for example, `python -B verify.py F46 F47 F74`.

The second command checks the 209 competing component pairs for F48
and the 737 stated weight regions for F47. The F47 input stores each
thirteen-vertex graph in graph6 together with its marked Petersen core.
This theorem applies to the supplied templates and the specified
region of weights.

## C++ certificates

On Linux or WSL with GCC or Clang, run:

```sh
g++ -O3 -std=c++17 verify_petersen.cpp -o verify_petersen
./verify_petersen
g++ -O3 -std=c++20 verify_f60.cpp -o verify_f60
gzip -dc f60-gram.txt.gz > f60-gram.txt
./verify_f60 f60-gram.txt
```

The first program should report 30,240 chambers and 149,688,000
nonnegative coefficients per motif for F26 and F47. The F60 program
should report 12,346 host classes, covering 268,435,456 labelled
graphs, and numerator 1514680202360914836760722552 at denominator
48743889046861848324153016320.

The F60 input is a plain-text export of integer Gram factors, flag
classifiers and host masks. Its header specifies the block count, host
count, and common scale. Each block gives the flag order, root order,
root mask, factor dimension, extension code width, classifier, and
integer factor. The remaining records give the 28-bit host masks and
their six-vertex copy counts. Host and root masks use lexicographic
order on unordered pairs. The starting numerical data are the
[F60 certificate of Bodnár et al.](https://github.com/bodnalev/supplementary_files/blob/9802d313e351a6a8150e99ecc615337d7a9369c6/graph_inducibility_6vtx/certs/inexact_60.pickle).
The archived source has SHA-256
`4cbe0389ebd79fdd5bf9f8f2633f0ff8cc9ec60c509eea02bee0b62d1d6fdbaa`.
The verifier uses the exported integers and does not load a pickle.

The Zenodo archive also includes `legacy-v2-certificates.zip`.
In the repository, the same earlier material is in
[`v2.0/certificates`](../../v2.0/certificates/).

## Construction data

`constructions.json` uses vertex labels starting at zero. Each row gives
the target's edges and its exact density. A step construction specifies
cell weights (normalized by their sum) and edge probabilities. A child
labelled `repeat` carries a copy of the complete construction at that
node. If children are omitted, the diagonal entries are the probabilities
of the constant interiors. A rook construction gives the row and
column counts and the extra edge probability. Thinning gives a retention
probability and a binary base matrix. A `complement` record replaces
every edge probability by its complement. In an `xor_clique` record,
the independent clique label flips the edge bit when its two values differ.
