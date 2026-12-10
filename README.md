# Limits of EIT-derived pendelluft indices: code, derived results and figures

This repository accompanies the manuscript

> H.N. Huynh, Q.T. Nguyen Diep, T.V. Huynh, C.T.S. Ching, T.N. Tran.
> *Limits of EIT-derived pendelluft indices: mechanism ambiguity and reconstruction dependence.*

It contains the MATLAB code of every analysis in the paper, the derived results that the tables and figures are built from, the run logs, the recording inventory with its quality-control exports, and the Python scripts that draw every figure and write its caption. The raw recordings are public and are not redistributed here (Section 3).

The project started as HK-dEIT, a dynamic EIT reconstruction with a Hellinger-Kantorovich (unbalanced optimal transport) prior. The HK-dEIT code is kept because the simulation benchmark of the paper uses it. The recordings are analyzed with the regional index on Gauss-Newton images (qGN).

---

## 1. Layout

| Path | Content |
|---|---|
| `*.m` (root) | HK-dEIT core, the experiment scripts E1 to E7, the revision analyses and QC scripts |
| `g4/` | functions of the revision analysis of the recordings (`run_G4_gn.m`) |
| `R2_results/` | row-space analysis, constructed pair of models, index responses (`run_R2_0203.m`) |
| `G4_results/` | qGN on all recordings, empirical references, injection, electrode mappings, E6 report, run manifests (`run_G4_gn.m`) |
| `E6_results.mat`, `E6_noise_results.mat`, `*_breath.csv` | simulation benchmark, 1 % noise and noise series (`run_E6_mechanism.m`) |
| `E2f_*`, `E2g_v2_*`, `E7_results_*.mat`, `E3_results/`, `E5_results/`, `E5b_results/` | earlier results that `run_G4_gn.m` reads as regression anchors, frozen breath segmentations and frozen analysis windows |
| `inventory/` | inventory of all attempted recordings and windows (96 rows), exclusion evidence, QC exports of reviewer rounds 12 and 15 |
| `logs/` | console logs of the earlier HK runs |
| `paper/figure_scripts/` | one Python script per figure, shared code, source validation |
| `paper/figures/`, `paper/figure_data/`, `paper/captions/`, `paper/tables/` | built figures (PDF and PNG), the data behind every panel, generated captions, supplementary table |
| `paper/figure_manifest.csv` | one row per panel: source file and SHA-256, statistic, unit, denominator, script and output hashes |
| `submission/` | three raster illustrations of the HK reconstruction reproduced in Fig. S9 |

Every MATLAB script locates its inputs and writes its outputs relative to its own folder. Keep the layout and run the scripts from the repository root.

---

## 2. Requirements

| Item | Version used | Notes |
|---|---|---|
| MATLAB | R2026b for the revision analyses (`run_G4_gn`, `run_R2_0203`, `qc_R12`, `qc_R15`) | core MATLAB; other releases were not tested |
| EIDORS | v3.12-ng | forward models, Jacobians, difference data, library thorax models |
| Python | 3.10 or later | `numpy`, `scipy`, `h5py`, `matplotlib`, `pypdfium2` (`paper/figure_scripts/requirements.txt`) |

Start EIDORS before running any MATLAB script:

```matlab
run('path/to/eidors-v3.12-ng/eidors/startup.m');
cd('path/to/this/repository');
```

---

## 3. Data

All recordings are public and distributed with or referenced by the EIDORS contributed data (http://eidors3d.sourceforge.net/data_contrib.shtml). Place them in `Data/` in the repository root:

```
Data/
├── baby/if-neonate-spontaneous (1)/P04P-1016.get                      E2   neonate, spontaneous breathing
├── child/cg_data_2012_p1/DATA/STUDYNAME/SUBJECT_1/YYYYMMDD/Eit/Viasys/1001_*.get
│                                                                      E3   child with ARDS, PEEP steps
├── child/cg_data_2012_p7/...                                          E3   second child (excluded, Table S1)
├── Pig_torso/g08-c003, g08-c017, g08-c035, g10-c005, g10-c019, g10-c029 (.get, .prl)
│                                                                      E5b  two piglets, three lung states
├── Draeger/ET_Test_File_Healthy_Lung_01.eit                           E7-A healthy adult
├── Midas_Medical_Ventom/EITData2024_10_31_08_43_09__S01.vtm           E7-B healthy adult
├── healthy_human/human-ventilation-2014.eit                           32-electrode adult (excluded)
└── normal_human/cg_invivo_1pl, cg_invivo_2pl                          adult one/two-plane (excluded)
```

Please cite the original publication of each recording as listed in Table 2 of the paper.

---

## 4. Reproducing the results

Run the steps in this order. Each step writes to its own folder and does not change the files of the steps before it.

1. **Unit tests of HK-dEIT.** `test_hk_unit` must pass before any reconstruction.
2. **Simulation benchmark (E6).** In `run_E6_mechanism.m` set `MODE = 'smoke'` and run, then `smoke_E6_r2` (regression gate); then `MODE = 'full'` (11 conditions, two seeds, 1 % noise, `E6_results.mat`) and `MODE = 'noise'` (0.3, 3 and 10 %, `E6_noise_results.mat`). `rep_r2('E6_results.mat')` prints the decomposition report. The HK solves take hours.
3. **Identifiability and index responses (R2).** `run_R2_0203` rebuilds the GN images of E6, checks them against `E6_results.mat`, and writes `R2_results/`.
4. **Recordings (G4).** In `run_G4_gn.m` set `SMOKE = false`, `BLOCKS = {'E2', 'E5b', 'E3', 'E7', 'E7reg'}` and `POST = true`, then run. Every block checks its numbers against the stored anchors listed in Section 1 and stops with an error if they differ. The log is `G4_results/G4_log.txt`.
5. **Quality control.** `qc_R12` and `qc_R15` read the frozen segmentations and `G4_results/` and write the exports in `inventory/`.
6. **Figures.**

   ```powershell
   cd paper/figure_scripts
   pip install -r requirements.txt
   python validate_sources.py          # refuses to continue if a source file changed
   $env:FIG_REQUIRE_ARIAL = "1"        # PowerShell; bash: export FIG_REQUIRE_ARIAL=1
   python build_all.py                 # or: python build_all.py fig03
   ```

   Each script reads only the canonical files of Section 1, writes the figure, the panel data in `paper/figure_data/` and the caption in `paper/captions/`, and records the hashes in `paper/figure_manifest.csv`.

The scripts `run_E1_*` to `run_E7_*`, `run_E2b_*` to `run_E2i_*`, `diag_*` and `make_figs_HK.m` are the earlier HK-dEIT experiments. They are kept for provenance. Their outputs, other than the anchors of Section 1, are not part of this release.

---

## 5. Figures and their sources

| Figure | Source files |
|---|---|
| Fig. 1 | `R2_results/R2_02_pair.csv`, `R2_02_pair_arrays.mat` |
| Fig. 2 | `R2_results/R2_02_pair*`, `R2_02_rowspace*` |
| Fig. 3 | `R2_results/R2_03_response.csv`, `R2_03_runs.csv` |
| Fig. 4 | `G4_results/G4_E6_report.csv` |
| Fig. 5 | `G4_results/G4_E2_*.csv`, `G4_pct_sensitivity_E2.csv` |
| Fig. 6 | `G4_results/G4_E2.mat` |
| Fig. 7 | `G4_results/G4_E5b_summary.csv`, `G4_E3_summary.csv` |
| Fig. 8 | `G4_results/E7reg_full/G4_E7reg_mappings.csv`, `G4_E7_summary.csv` |
| Fig. S1 | `inventory/exclusion_inventory.csv` |
| Fig. S2 | `R2_results/R2_02_pair*` |
| Fig. S3 | `R2_results/R2_02_rowspace.csv` |
| Fig. S4 | `R2_results/R2_03_response.csv`, `R2_03_response_lohdo.csv` |
| Fig. S5 | `G4_results/G4_E6_report.csv` |
| Fig. S6 | `G4_results/G4_E2_breaths.csv`, `G4_E5b_summary.csv`, `G4_pct_sensitivity_*.csv` |
| Fig. S7 | `G4_results/G4_E7*`, `E7reg_full/G4_E7reg_breaths.csv`, `G4_E2.mat` |
| Fig. S8 | `inventory/qc_R12_E5b_*.csv`, `qc_R15_E5b_breaths.csv` |
| Fig. S9 | `submission/Figure_1.pdf`, `Figure_4.pdf`, `Figure_6.pdf`, `inventory/exclusion_inventory.csv` |

The panel-level mapping, with row selectors, statistics, units and denominators, is in `paper/figure_manifest.csv`.

---

## 6. Integrity

`MANIFEST.sha256` lists the SHA-256 of every file in this release. Check it with

```bash
sha256sum -c MANIFEST.sha256
```
