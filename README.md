# Dependent sets beyond the linear MDS bound

**Bernardo Quintero** · [ORCID](https://orcid.org/0009-0001-4667-150X)

[Manuscript](arcs.pdf) · [TeX source](arcs.tex) · [Finite checks](checks/README.md)

For a matrix over the field of order q, how many maximal minors must vanish at length q+2? The manuscript gives the exact minimum with d+1 rows, 3 ≤ d ≤ c√q for an absolute c > 0. The optimizing family uses a classical Roth–Lempel extension. The lower bound allows all columns to change, including repetitions and zero columns. The constants giving the range are existential.

The argument starts with stability of arcs under errors in projective three-space. Two applications concern common four-sets in inversive planes and copies of a complete bipartite graph in two layers of a specific norm graph. The restrictions on the direction maps in Appendix A are essential.

The comparison after Corollary 7 gives another derivation of a known odd-secant minimum in the large-order range. See [the proof for all odd orders](https://doi.org/10.5281/zenodo.25289402), [the growing range](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/tree/cd104994c78e1ee00438546f65556e89fe9f1cdb/followup/arcs/odd/larger) and [the inverse problem](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/tree/cd104994c78e1ee00438546f65556e89fe9f1cdb/followup/arcs/odd/inverse) in the public archive of Alswek123.

## Reproduction

Run the following commands in this directory with Python 3.10 or later and a TeX installation including the packages in the preamble.

```sh
sha256sum --check SHA256SUMS
python3 -IB verify.py
mkdir -p build
for pass in 1 2 3; do pdflatex -no-shell-escape -halt-on-error -output-directory=build arcs.tex; done
```

The verifier uses only the Python standard library. It compares all three programs with the stored outputs in ordinary and optimized modes. The finite checks illustrate the argument. They do not prove the theorems or determine the absolute constants.

AI assisted in mathematical exploration, drafting, verification and preparation of the programs. The proofs in the manuscript are written mathematical arguments without a formal proof assistant.
