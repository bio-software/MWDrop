# MWDROP GROMACS optimization: partial results (round 2, paused)

**Status: unfinished.** Round 2 was paused on 2026-11-28 during the held-out validation. Nothing here has been
validated enough to change a default. This branch holds the pipeline changes the study needs, so it can be
resumed. **Every default is unchanged**: with no environment variables set, the pipeline behaves exactly as on
`master`.

Round 1 (25–27 Nov) is written up in full in `optimization/REPORT.md`, and the running lab notes are in
`optimization/NOTES.md` (in the research workspace, not in this repo). This file summarises both and lists
what is still open.

## Method in brief

- **Engine:** GROMACS only (2026.1, CPU build), Ryzen 7600X.
- **Sets:**
  - Screening set: 10 proteins (1UBQ 3NIR 3U7T 2FMA 1R6J 2O9S 2HC8 6LYZ 2VB1 1WLA).
  - Held-out validation set: the other 10 proteins.
  - Nucleic-acid set: 10 structures (1D45 1J9H 2GW0 3DW5 3OPI 463D 4U5M 5DHC 7EOG 8HZK).
- **Score (AVG4):** the mean of the pooled MER/IDa/IDe/POS SRs, where each pooled SR is
  100·Σmatches/Σreference-waters (Jeszenői et al. 2016, Eq. 1).
- **Inflation check:** MobyWat SR is pure recall (about 6.4 predictions per reference water). So every
  config is also checked on two other numbers:
  - SR@N: matches among the top N predictions, where N is the number of reference waters.
  - npred/N: the number of predictions per reference water.
- **Noise:** runs are bit-for-bit reproducible at a fixed seed. Changing the MD seed moves AVG4 by about ±1
  for proteins and about ±1.5 for nucleic acids.

## Results so far

Baseline for the screening set (L5 / int 0 / fin 0.1, TIP3P): **AVG4 78.04**, 1619 s.

### Round 1: parameters (3-seed replicated where it mattered)

| Lever | Result |
|---|---|
| Layers | 3/4/5 tied within noise (78.08 / 78.75 / 78.57, 3-seed means). 1–2 clearly worse, 6–7 no gain. |
| Intermediate MD | −1.5 and slower → keep 0. |
| wdrop sigma / weed-dist | Single-seed gains (weed 3.0: +1.9) shrank to noise over 3 seeds → keep 1.8 / 3.5. |
| MD timestep 2 fs | −0.7 to −1 → rejected. |
| Cutoff 2.0 / 3.0 nm | Worse and slower → rejected. |
| Temperature 280/320 K, position-restraint force constant 100/10000 | All worse → keep 300 K / 1000. |
| MobyWat `-ptol`/`-ctol`/`-dmax`/frame window | Only inflation (`-ptol 1.5`: SR 94.6 but npred/N 15.4, SR@N flat) or noise → keep defaults. |

### Round 2: code/physics levers (default seed only)

| Lever | Screening-set AVG4 | Note |
|---|---|---|
| Water model (`MWDROP_WATER_MODEL`) | TIP3P 78.04, SPC 77.63, TIP4P-Ew 77.22, OPC3 76.68, SPC/E 76.30, OPC 75.72 | TIP3P stays |
| Longer final MD | **L4 fin 0.3: 80.20** (1.61×), L5 fin 0.3: 79.31, L5 fin 0.2: 79.04 | no inflation (npred/N 6.4–6.6, SR@N up 2–2.6) |
| MD replicas (`MWDROP_MD_REPLICAS=3`, 3×0.1 ns) | L4 80.13, L5 79.07 | same as one MD run of equal total length; no throughput gain |
| Keep crystal ions (`MWDROP_KEEP_IONS=1`) | ion proteins 1R6J+2O9S: fin 0.1 71.05 → 72.72, fin 0.3 74.65 → 75.35 | the other 8 screening PDBs have no ions |
| Nucleic acids, ions kept, fin 0.3 | L5 **79.22** (+3.89 vs 75.33 baseline), L4 77.84 | nucleic acids need L5 |

Miss analysis (`misses.py`):
- Of 175 missed reference waters, only 26 were never sampled.
- 135 have a MER prediction 1.5–2.5 Å away.
- There is no systematic offset and no radial bias.
- So the misses are **sideways shifts of the predicted site**, not missing sampling.

Partial validation on the held-out proteins: L4 fin 0.3 has finished 16GS only. In round 1, L4 fin 0.1 lost
3.6 points to L5 on 4 held-out proteins, which is why validation is needed before L4 can be adopted.

## What is left

1. Held-out proteins, L4 fin 0.3 (9 PDBs left, about 3.9 h) and L5 fin 0.3 (about 5.7 h); ions kept in both arms.
2. `r2_ions_L4f03` (about 10 min).
3. Decision rule:
   - If L5 ≈ L4 on the held-out proteins → one unified protocol, **L5 / fin 0.3 / ions kept**.
   - Otherwise, report L4 fin 0.3 (proteins) against L5 fin 0.3 (nucleic acids).
   - Then make the winner the default (`--final-md-ns` in `mwdrop.sh`, the `MWDROP_KEEP_IONS` default) and
     strip the overrides that lost (below).

Resume (from the research workspace):

```bash
cd optimization && setsid nohup ./r2run.sh r2queue_a.txt >> r2run.log 2>&1 < /dev/null &
```

`r2run.sh` skips finished tags and resumes partial ones. **The installed pipeline must be this branch.**

## Code on this branch (all opt-in; unset = old behaviour)

| File | Change | Keep after the study? |
|---|---|---|
| `pipeline/pdb-preprocessor.py` | `MWDROP_KEEP_IONS=1`: keep Mg/Na/K/Ca/Zn/Cl in `--target`, moved to their own chain | **Yes**, likely as the default |
| `pipeline/gromacs.sh` | Ion support: Ca excluded from the `Fit` group, local `atommass.dat` with ion masses | **Yes**, together with the line above |
| `pipeline/gromacs.sh` | `MWDROP_MD_REPLICAS` (concurrent final-MD replicas, concatenated for MobyWat) | Only if the replica protocol wins |
| `pipeline/gromacs.sh` | `MWDROP_WATER_MODEL`, `MWDROP_FF`, 4-site water handling (HO4 → SOL, MW sites left out) | No: every alternative water model lost |
| `pipeline/forcefields/amber99sb-ildn-mw.ff` | amber99sb-ildn with OPC/OPC3 water parameters | No (goes with the water-model switch) |
| `pipeline/gromacs.sh` | `MWDROP_MD_SEED`, `MWDROP_MD_DT_PS`, `MWDROP_MD_CUTOFF_NM`, `MWDROP_MD_TEMP_K`, `MWDROP_MD_POSRES_FC`, `MWDROP_FIT_MODE` | Seed is useful for replicates; the rest lost |
| `pipeline/mwdrop.sh` | `WDROP_SIGMA`, `WDROP_WEED_DIST` | No (no robust gain) |
| `pipeline/research.sh` | `RESEARCH_COMBOS` replaces the built-in combo list (one per line) | Yes (handy for sweeps) |
| `NUCLEIC-ACID-COMPATIBILITY.md` | 10-structure DNA/RNA benchmark (2026-11-24) | Yes |

Branch `keep-ions` (`2cb14bd`) is an earlier, separate version of the ions change that keeps ions **by
default**. Here they are opt-in.

## Known issues on this branch

- `CLAUDE.md` and `installer/README.MD` say the main installer always rebuilds MobyWat. `installer/install.sh`
  was not changed and still skips MobyWat when it is already on `PATH`.
- The `--target` help text in `pdb-preprocessor.py` says ions are kept "unless MWDROP_KEEP_IONS=0". On this
  branch the default is to strip them.
- Runtimes measured on 26 Nov from about 15:30 onwards are inflated (host slowdown, concurrent ion study). The
  round-2 runtimes after the 28 Nov reboot are clean.
