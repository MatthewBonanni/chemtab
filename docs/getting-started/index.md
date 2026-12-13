# Installation

chemtab needs Python 3.10 or newer. Install the `chemtab` command with [uv](https://docs.astral.sh/uv/):

```bash
uv tool install chemtab
```

or install the package with uv, into a uv environment of your own, to use it from Python too:

```bash
uv pip install chemtab
```

This brings Cantera, NumPy, SciPy and h5py. For the figures in these pages, add Matplotlib with
`uv pip install "chemtab[plot]"`. The development version installs from GitHub:
`uv pip install "chemtab @ git+https://github.com/MatthewBonanni/chemtab"`.

## Quick start

The `chemtab` command builds an FPV table for Mallard from a TOML input file. `init` writes a
preset, a diluted hydrogen flame against air on 201 nodes in mixture fraction:

```bash
chemtab init h2-air     # writes chemtab.toml
chemtab run chemtab.toml
```

In under a minute it solves the S-curve, builds the table and checks it. The rows of the S-curve
and off-table sections, one per flamelet, are cut short here:

```text
chemtab 0.1.0
  Input              chemtab.toml
  Mechanism          h2o2.yaml: 10 species, 29 reactions

== Case ====================================================================================
  Model              fpv, on Z, SZ, LAMBDA
  Source             counterflow_zspace: the S-curve on 201 nodes in Z
  Pressure           101325 Pa
  Fuel               H2 0.5, N2 0.5; 300 K
  Oxidizer           O2 0.21, N2 0.79; 300 K
  Progress variable  H2O
  Species            OH, H2O
  Grid               placed to the tolerance 1%, within 5.23 GiB (half the available memory)
  Precision          float64
  Output             h2_fpv.h5
  Flamelet store     h2_fpv.flamelets.h5

== S-curve =================================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.1052e-02    2014.9     3     527 ms
      2  burning       1.2840e-02    2014.0     3     551 ms
  ...
    153  extinguished  6.0471e+03     300.0     1     4.47 s
    154  extinguished  9.9699e+03     300.0     1     4.48 s

  burning      branch:   50 flamelets, chi_st 0.01 to 2754 1/s
  unstable     branch:   75 flamelets, chi_st 0.006296 to 2755 1/s
  extinguished branch:   31 flamelets, chi_st 0.01 to 9970 1/s
  extinction at chi_st = 2754.7 1/s, T_max = 1243.1 K

== Off-table states ========================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.0513e-02    2015.2     -    10.4 ms
      2  burning       1.1912e-02    2014.5     -    20.4 ms
  ...
    122  unstable      1.3325e-02     903.1     -     1.92 s
    123  unstable      8.0839e-03     887.3     -     1.94 s

== Grid ====================================================================================
  iteration      Z     SZ  LAMBDA      memory    error  field
          1     17      9      17    3.52 MiB      21%  Y_OH
          2     51     16      49    24.5 MiB       3%  E0
          3     67     22      81    53.8 MiB       2%  E0
          4     70     23      84    61.3 MiB     1.2%  E0
          5     70     24      85    64.4 MiB    0.92%  E0
  >> off-table error 0.76% at branch = 0, chi_st = 86.22: placing the grid again at the
     tolerance 0.53%
          1     70     24      85    64.4 MiB    0.92%  E0
          2    114     41     148     198 MiB     0.6%  GAMMA0
          3    135     44     156     246 MiB    0.43%  GAMMA0

== Table ===================================================================================
  Nodes              135 Z x 44 SZ x 156 LAMBDA
  Progress variable  every flamelet kept; C adjusted to rise along the S-curve
                     in 3,027 of 5,940 columns, by at most 0.18% of the range of C
  Largest error      0.43% (GAMMA0), within the tolerance 1%
  Interpolation error, the largest relative to each field's range:
    controlling      GAMMA0 0.0043, E0 0.004, KAPPA 0.0036, T0 0.0032, MU 0.0031, Y_OH 0.0022
                     OMEGA_C 0.0022, HRR 0.0019, CP 0.0017, RHO0 0.0017, R 0.00068, C_MAX 0.00062
                     Y_H2O 0.00062, C_MIN 0
    not controlling  T_A 0.92, A_KAPPA_CP 0.24, A_GAMMA 0.15, A_MU 0.0056

== Off-table check ================================================================== passed
  worst state at branch = 0, chi_st = 52.3: T0 within 0.33% of its peak, within 0.5%

== Summary ========================================================================== 20.6 s
  Table              h2_fpv.h5, 113 MiB, float64
  Largest error      0.43%, within the tolerance 1%
  Off-table check    passed, T0 within 0.33% of its peak
  Flamelet store     h2_fpv.flamelets.h5, 2.45 MiB
  Peak memory        425 MiB

  phase             wall time  of the total
  states               4.53 s         22.0%
  off-table states     1.94 s          9.4%
  grid and table       14.0 s         67.8%
  write                106 ms          0.5%
  format check        22.9 ms          0.1%
  total                20.6 s        100.0%

wrote h2_fpv.h5; it passes every check of Mallard's table format
```

The [tutorials](#tutorials) explain each section. `chemtab run -q` prints only warnings, errors
and the last line; `-v` adds the solvers' debug messages.

## In Mallard

Point Mallard's flamelet gas at the table:

```toml
[physics]
type = "navier_stokes"
gas = "flamelet"
table = "h2_fpv.h5"
```

Mallard's [tabulated chemistry guide](https://matthewbonanni.github.io/mallard/docs/guide/flamelet/)
covers the transported \(Z\) and \(C\) and their initial and inlet values.

## Tutorials

1. [A first S-curve](first-s-curve.md): trace the S-curve of a hydrogen flame from Python.
2. [A methane table](methane-table.md): the default methane table with FFCM-2, every section of its
   input and output, and the table in Mallard.

The [input reference](../input.md) lists every key of the input file.
