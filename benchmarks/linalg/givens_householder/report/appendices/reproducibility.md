# Reproducibility and data

## Running the study

```bash
cmake --build build --target givens_householder_study
./build/benchmarks/linalg/givens_householder/givens_householder_study results/
python3 benchmarks/linalg/givens_householder/summarize.py results/
python3 benchmarks/linalg/givens_householder/plot.py results/ figures/
```

The full run takes about five minutes. The option `--quick` runs a small sample,
and `--family ieee,posit` restricts the run to the families named: `ieee`,
`posit`, `fixpnt`, `cfloat`, `lns`, `takum`, `dd` and `qd`. `plot.py` requires
matplotlib.

## Provenance

Each result file has a `.sysinfo` sidecar that records the platform, compiler,
sample counts and source commits.

The runs reported used these source commits:

- **Committed results, MTL5 5.21.0:** mp-numerics 6ffd94f, MTL5 d442189,
  Universal 2d5c785.
- **Rerun, MTL5 5.22.0:** mp-numerics 7fedb19, MTL5 cf2f8a5, Universal 85172d9.
- **Rerun, MTL5 main:** mp-numerics 92e26d0, MTL5 8b31047, Universal 85172d9.

Only the results of the first run are committed. To reproduce a run, check out
its three commits and direct CMake to them:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_DISABLE_FIND_PACKAGE_MTL5=ON \
  -DCMAKE_DISABLE_FIND_PACKAGE_universal=ON \
  -DFETCHCONTENT_SOURCE_DIR_MTL5=/path/to/mtl5 \
  -DFETCHCONTENT_SOURCE_DIR_UNIVERSAL=/path/to/universal
```

The commits are read when CMake configures, so the build must be reconfigured
before a run whose results are kept. A suffix `+dirty` marks uncommitted changes.

A run against MTL5 5.22.0 takes over two hours, because of the exponent search
described under [verification](../conclusions/mtl5-verification.md).

The committed results are byte-identical between GCC 15 and Clang 21 on x86-64.
On another platform, a different mathematics library can change an input by one
unit in the last place, and with it the last digits of the results.

## Complete data

The report shows representative types. The data for all 81 types are in the
repository:

- [`base.csv`](../../results/base.csv),
  [`scale.csv`](../../results/scale.csv),
  [`tail.csv`](../../results/tail.csv) and
  [`repeat.csv`](../../results/repeat.csv) hold one row per type, operator and
  input parameter.
- [`summarize.py`](../../summarize.py) prints the usable range and worst error of
  every type and operator.

## Supplementary figures

These figures cover every type, with one small panel or one line for each. They
are intended for reference and are best viewed at full size.

- Usable share of the range: [all types](../../figures/scale_clean_range.svg)
- Rotations, scale sweep:
  [IEEE, posit, fixpnt](../../figures/scale_rotations_ieee_posit_fixpnt.svg);
  [cfloat](../../figures/scale_rotations_cfloat.svg);
  [lns, takum, dd, qd](../../figures/scale_rotations_lns_takum_dd_qd.svg)
- Reflectors, scale sweep:
  [IEEE, posit, fixpnt](../../figures/scale_reflectors_ieee_posit_fixpnt.svg);
  [cfloat](../../figures/scale_reflectors_cfloat.svg);
  [lns, takum, dd, qd](../../figures/scale_reflectors_lns_takum_dd_qd.svg)
- Reflectors, tail sweep:
  [IEEE, posit, fixpnt](../../figures/tail_reflectors_ieee_posit_fixpnt.svg);
  [cfloat](../../figures/tail_reflectors_cfloat.svg);
  [lns, takum, dd, qd](../../figures/tail_reflectors_lns_takum_dd_qd.svg)
- Repeated application: [one operator](../../figures/repeat_power.svg);
  [accumulated operators](../../figures/repeat_product.svg)
