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
  Tolerance          1%
  Memory limit       8.69 GiB (half of available)
  Precision          float64
  Output             h2_fpv.h5
  Flamelet store     h2_fpv.flamelets.h5

== S-curve =================================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.1052e-02    2014.9     3     506 ms
      2  burning       1.2840e-02    2014.0     3     530 ms
  ...
    153  extinguished  6.0471e+03     300.0     1     4.50 s
    154  extinguished  9.9699e+03     300.0     1     4.52 s

  burning      branch:   50 flamelets, chi_st 0.01 to 2754 1/s
  unstable     branch:   75 flamelets, chi_st 0.006296 to 2755 1/s
  extinguished branch:   31 flamelets, chi_st 0.01 to 9970 1/s
  extinction at chi_st = 2754.7 1/s, T_max = 1243.1 K

== Off-table states ========================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.0513e-02    2015.2     -      11 ms
      2  burning       1.1912e-02    2014.5     -    21.3 ms
  ...
    122  unstable      1.3325e-02     903.1     -     1.96 s
    123  unstable      8.0839e-03     887.3     -     1.98 s

== Grid ====================================================================================
  iteration      Z     SZ  LAMBDA      memory    error  field
          1     17      9      17    3.52 MiB      21%  Y_OH
          2     51     16      49    24.5 MiB       3%  E0
          3     67     22      81    53.8 MiB       2%  E0
          4     70     23      84    61.3 MiB     1.2%  E0
          5     70     24      85    64.4 MiB    0.92%  E0
  >> off-table error 0.76% > 0.5%: regridding at tolerance 0.53%
          1     70     24      85    64.4 MiB    0.92%  E0
          2    114     41     148     198 MiB     0.6%  GAMMA0
          3    135     44     156     246 MiB    0.43%  GAMMA0

== Table ===================================================================================
  Nodes              135 Z x 44 SZ x 156 LAMBDA
  C adjusted         3,027 / 5,940 columns, to rise along the S-curve
  C shift            at most 0.18% of C's range
  Largest error      0.43% / 1% (GAMMA0)
  Error by field, relative to its range:
    sets the grid    GAMMA0      0.43%   E0           0.4%   KAPPA       0.36%   T0          0.32%
                     MU          0.31%   Y_OH        0.22%   OMEGA_C     0.22%   HRR         0.19%
                     CP          0.17%   RHO0        0.17%   R          0.068%   C_MAX      0.062%
                     Y_H2O      0.062%   C_MIN          0%
    reported only    T_A           92%   A_KAPPA_CP    24%   A_GAMMA       15%   A_MU        0.56%

== Off-table check ================================================================== passed
  Worst error        T0 0.33% / 0.5% of its peak
  At                 chi_st 52.3, burning

== Summary ========================================================================== 19.7 s
  Table              h2_fpv.h5, 113 MiB
  Largest error      0.43% / 1%
  Off-table check    passed, 0.33% / 0.5%
  Flamelet store     h2_fpv.flamelets.h5, 2.45 MiB
  Peak memory        421 MiB

  phase             wall time  of the total
  states               4.56 s         23.1%
  off-table states     1.98 s         10.0%
  grid and table       13.0 s         66.2%
  write               77.7 ms          0.4%
  format check        19.1 ms          0.1%
  total                19.7 s        100.0%

wrote h2_fpv.h5: Mallard table format OK
```

**Off-table states** are a held-out test set. Between every two neighboring flamelets on the
burning and unstable branches, chemtab solves one more, halfway in \(\ln \chi_{st}\), and leaves it
out of the table. Once the table is built, the **off-table check** looks each of these flamelets
up in the table and compares the temperature with its solution:

- **Largest error** measures interpolation between the flamelets the table was built from.
- **Off-table check** measures how well the table predicts flames it has not seen. It passes when
  every state is within 0.5% of its peak temperature. If one is not, chemtab tightens the grid
  tolerance and places the grid again (the `>>` line under Grid).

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
