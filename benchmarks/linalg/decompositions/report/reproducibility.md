# Reproducibility and data

## Running the study

```bash
cmake --build build --target decompositions_study
./build/benchmarks/linalg/decompositions/decompositions_study results/
python3 benchmarks/linalg/decompositions/summarize.py results/
python3 benchmarks/linalg/decompositions/plot.py results/ figures/
```

The full run takes about 11 minutes on one core, most of it spent on exact
measurement and on condition numbers in quad-double arithmetic. The option
`--quick` runs a small sample, and `--family ieee,posit,fixpnt` selects families.
`plot.py` requires matplotlib.

## Provenance

Each result file has a `.sysinfo` sidecar that records the platform, compiler,
sample counts and source commits. The committed results were produced with
mp-numerics 3f2d4f7, MTL5 cf2f8a5 (version 5.22.0) and Universal b1a135a, using
GCC 15 on x86-64.

Random inputs are seeded from the class, size, parameter and sample index, and
not from the type, so every type receives the same matrices.

The results of a `--quick` run are byte-identical between GCC 15 and Clang 21 on
x86-64. A compiler that fuses multiplications and additions, as Clang does on
AArch64, changes the last digits.

## Complete data

The report shows selected types and sizes. The complete data are in the
repository:

- [`qr.csv`](../results/qr.csv) and [`lstsq.csv`](../results/lstsq.csv) hold one
  row per type, method, matrix class, size and condition number.
- [`summarize.py`](../summarize.py) prints the worst errors and usable ranges of
  every type and method.

## Supplementary figures

These figures have one panel for each of the 12 types.

- [Columnwise backward error, n = 16](../figures/qr_backward_n16.svg)
- [Orthogonality of Q, n = 16](../figures/qr_orthogonality_n16.svg)
- [Forward error of least squares, 32 × 16](../figures/lstsq_forward_32x16.svg)
