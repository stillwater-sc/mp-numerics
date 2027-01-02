# Reproducibility and data

## Running the study

```bash
cmake --build build --target decompositions_study
./build/benchmarks/linalg/decompositions/decompositions_study results/ --jobs 8
python3 benchmarks/linalg/decompositions/summarize.py results/
python3 benchmarks/linalg/decompositions/plot.py results/ figures/
```

The full run takes about 15 minutes on ten threads, most of it spent on exact
measurement and on condition numbers in quad-double arithmetic. The number of
threads, set by `--jobs`, does not affect the results. The option `--study` selects parts
of the study, out of `qr`, `schur`, `svd` and `band`. The least-squares problems belong to `qr`.
The option `--quick` runs a small sample, and `--family ieee,posit` selects families, out of `ieee`, `cfloat`,
`posit`, `lns`, `fixpnt`, `takum`, `dd` and `qd`.
`plot.py` requires matplotlib.

## Provenance

Each result file has a `.sysinfo` sidecar that records the platform, compiler,
sample counts and source commits. The committed results were produced with
Universal 39007ba, using GCC 15 on x86-64. QR and least squares used mp-numerics 5fe0fca
and MTL5 f52b129. The Hessenberg and Schur forms used mp-numerics ada7f26 and MTL5
5c932ab, the first version with the corrections described under
[convergence](eigen/convergence.md). The results before the correction were obtained with
`--study schur` and MTL5 f52b129, and are not in the repository.

The singular value decompositions used mp-numerics 9ebcfba and MTL5 a62d2a7, the first
version with the corrections described under [convergence](svd/convergence.md). The results
before the corrections were obtained with `--study svd` and MTL5 5c932ab, and are not in the
repository.

The structured matrices used mp-numerics 3f71e46 and MTL5 a62d2a7.

Random inputs are seeded from the class, size, parameter and sample index, and
not from the type, so every type receives the same matrices.

The results of a `--quick` run are byte-identical between GCC 15 and Clang 21 on
x86-64. A compiler that fuses multiplications and additions, as Clang does on
AArch64, changes the last digits.

## Complete data

The report shows selected types and sizes. The complete data are in the
repository:

- [`qr.csv`](../results/qr.csv), [`lstsq.csv`](../results/lstsq.csv),
  [`schur.csv`](../results/schur.csv) and [`svd.csv`](../results/svd.csv) hold one row per type, method, matrix class, size
  and condition number.
- [`band.csv`](../results/band.csv) holds one row per type, method, structure and grading, and
  [`band_cost.csv`](../results/band_cost.csv) the operation counts and the fill-in.
- [`summarize.py`](../summarize.py) prints the worst errors and usable ranges of
  every type and method.

## Supplementary figures

These figures have one panel for each of 20 representative types.

- [Columnwise backward error, n = 16](../figures/qr_backward_n16.svg)
- [Orthogonality of Q, n = 16](../figures/qr_orthogonality_n16.svg)
- [Forward error of least squares, 32 × 16](../figures/lstsq_forward_32x16.svg)
