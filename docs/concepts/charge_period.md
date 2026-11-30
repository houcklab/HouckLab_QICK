# Charge period: what `cd_period_mv` means

`ParityParams.cd_period_mv` (and the `cd_period_mv` keyword of `charge_sweep`,
`modified_ramsey_control` and `auto_coherence`) is the **period of the parity-doublet
splitting** in mV of charge-yoko voltage: the distance after which a charge sweep's pattern
of split and merged doublets repeats. With `cd_max_mhz` it describes

```
S(V) = cd_max · |cos(π (V − V0) / P)|,     P = cd_period_mv
```

where S is the splitting between the two parity branches of f01 and V0 is a bias where it is
largest.

## Why this number and not the 2e period

The transmon levels are periodic in the offset charge n_g with period 1 (2e). A
quasiparticle tunneling event shifts n_g by 1/2 (one e), so the two parity branches are the
same curve displaced by half a period, and their splitting repeats every e:

| quantity | period in n_g | Qcage Q1 (2026-11-25) |
|---|---|---|
| each parity branch f01(V) | 1 (2e) | about 12.74 mV (INT) |
| the splitting S(V), `cd_period_mv` | 1/2 (e) | 6.370 ± 0.024 mV (VAL) |

The splitting's period is what a charge sweep measures directly: an unlabeled doublet map does
not say which branch is which, and both look the same after one e. It is the number quoted as
"the gate period" in the lab records, and the one `run_charge_sweep` fits and reports as
`fit_cd_period_mv`. So that is what the device file stores.

## What the code does with it

| user | uses |
|---|---|
| `auto_coherence` / `modified_ramsey_control` sweet-spot search, Strategy A | jumps by `cd_period_mv / 2`: from near a maximum of S to near its zero (the sweet spot, where the doublet merges) |
| `charge_sweep` grid check | warns when the step exceeds `cd_period_mv / 8` |
| `charge_sweep` splitting fit | refuses a grid coarser than `cd_period_mv / 4` (alias); fits P and reports it as `fit_cd_period_mv` (`fit_s_period_mv` is the same number) |
| `undriven_single_shot` parity proof, `charge_period_v` | a different quantity: the **2e** period in V, 2 × `cd_period_mv` / 1000 (Qcage Q1: 0.01274). It is not filled from the device; pass it explicitly |

## History

Before 2026-11-29 the docs wrote the model as cd_max·|cos(2π(V − V0)/T)| with
T = `cd_period_mv`. That curve repeats every T/2, so it called the 2e period `cd_period_mv`.
The code disagreed with itself: the sweet-spot search jumped T/2, which under that reading
lands on an equal splitting rather than the sweet spot, while the charge-sweep check and fit
used T/2 as the splitting period. The device file, filled from the lab record, held the
splitting period (Qcage Q1: 6.37 mV). The convention above makes all three agree. The jump
code and every saved value are unchanged; the charge-sweep check and fit now take the splitting
period at face value, and `fit_cd_period_mv` reports it (it was twice it). The older CSTQ03
value 4.37 mV (`modified_ramsey_control` runner, undated) has no recorded convention.
