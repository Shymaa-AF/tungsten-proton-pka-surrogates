# Paper 4: 3-30 MeV Proton-Neutron Primary Recoil Comparisons in Tungsten (SRIM Full Cascade, TENDL-2023p, and Unified Geant4)

**Authors:** Shymaa Ali Fathi Ali, Rahul Rayaprolu, Christoph Langer, Christian Linsmeier
**Affiliations:** Institute of Fusion Energy and Nuclear Waste Management, Plasma Physics (IFN-1), Forschungszentrum Juelich GmbH; Faculty of Chemistry and Biotechnology, FH Aachen University of Applied Sciences
**Target Journal:** *Nuclear Instruments and Methods in Physics Research Section B (NIMB)*

---

## 1. Scope of This Benchmark
In a fusion reactor (DEMO), 14 MeV neutrons damage tungsten plasma-facing walls. Laboratory experiments often use **3, 16, 20, and 30 MeV protons** to study near-surface (`15 um`) damage in tungsten.

This repository provides all verified scripts, CSV datasets, SRIM templates, Geant4 C++ simulation source code, and figures to quantify five effects in near-surface proton-neutron primary knock-on atom (PKA) comparisons:
1. SRIM-2013 transport artifacts (**5 um thin-foil buffering**, **Full Cascade vs. Quick mode**, and **native `E_d = 70 eV` vs. `90 eV`**).
2. Grid-independent **400-interval continuous metrics** (`D_cont` and log-energy Wasserstein-1 `W_1`, verified against 2,000 intervals to `<= 0.0002` in `W_1` and `<= 0.005` in `D_cont`).
3. Omitted **TENDL-2023p non-elastic heavy-recoil channels** (27 channels, 5-isotope natural W) and associated Re, Ta, He, and non-elastic H/d/t transmutation rates per NRT-dpa above the `~12 MeV` Coulomb barrier.
4. Bounding sensitivity to **five-isotope natural-W optical-model MT 2 nuclear-elastic scattering** above `10 keV`.
5. **Unified CERN Geant4 11.5.0 thin-foil benchmark** (`geant4/`, `G4EmStandardPhysicsSS` with `fNoneNF` + `QGSP_BIC_AllHP` wired to `G4TENDL1.4`) across 5 independent seeds per energy in `15 um` natural W, resolving the optical-model MT 2 cascade-tail uncertainty band and quantifying secondary light-ion (`p, d, t, He-3, He-4`) displacement damage (`<= 0.010%`).

---

## 2. Analysis Pipeline (`analysis/step0` to `step8`) & Geant4 Source (`geant4/`)

### Steps 0-1: DEMO Neutron Reference (`SPECTRA-PKA` + `TENDL-2023n`)
- **Scripts:** `analysis/step0_convert_demo_flux_to_tendl_grid.py`, `analysis/step1_audit_and_extract_neutron_spectra.py`.
- **Outputs:** `data/neutron_v2_W_bins.csv` (all-W DEMO neutron PKA spectrum, total rate `7.7200e-9 atom^-1 s^-1`, verified to `8.4e-6` summed bin residual against archived SPECTRA-PKA index 381) and `data/neutron_elastic.csv`.

### Steps 2-3: Clean Thin-Foil SRIM-2013 Suites (`TRIMAUTO = 1`, Fixed Archived Seeds)
- **Main suite (`FC_Ed90`, Full Cascade, `E_d = 90 eV`, 5 seeds/energy):**
  - `3 MeV`: `20 um` foil, `0-15 um` slab (`60,000` protons, `51,700` recoils, `95.6%` of analytical Rutherford).
  - `16 MeV`: `35 um` foil, `5-30 um` slab (`125,000` protons, `27,152` recoils, `98.0%` of Rutherford).
  - `20 MeV`: `45 um` foil, `5-40 um` slab (`150,000` protons, `37,046` recoils, `99.8%` of Rutherford).
  - `30 MeV`: `55 um` foil, `5-50 um` slab (`250,000` protons, `52,179` recoils, `99.4%` of Rutherford).
- **Sensitivity suites:** `FC_Ed70` (`E_d = 70 eV`, 3 seeds/energy) and `Q_Ed90` (Quick mode, `E_d = 90 eV`, 2 seeds/energy). Full seed and SHA-256 manifest: `data/srim_v4_manifest.csv`.

### Steps 5-8: Continuous Metrics, Natural-W MT 2 Bounds, Unified Geant4 Benchmark, Tables, and Figures
- **Scripts:** `analysis/step5_v4_nuclear_elastic_and_partition_bounds.py`, `analysis/step6_v4_continuous_metrics_and_tables.py`, `analysis/step7_v5_geant4_benchmark.py`, and `analysis/step8_v5_figures_and_tables.py`.
- **Geant4 C++ Simulation (`geant4/`):** `CMakeLists.txt`, `src/`, `include/`, and `analysis_v5/` summaries for the 20-run `15 um` natural-W benchmark (`100,000` protons/seed at `3 MeV`; `500,000` protons/seed at `16, 20, 30 MeV`).
- **Figures in `figures/`:**
  - `depth_and_mode_audit.pdf` (Figure 1): `(a)` 1-um depth profile (`FC_Ed90` vs. Rutherford) and `(b)` grouped bars comparing `10 keV` NRT `D_cont` for Full Cascade vs. Quick mode.
  - `srim_vs_hybrid_metrics.pdf` (Figure 2): 2x2 grouped bar chart of continuous NRT `D_cont` and `W_1` at `90 eV` and `10 keV` (`SRIM-only`, `Hybrid (FC+nonel)`, `Hybrid+Opt. MT 2`, and `Unified Geant4`) with 5-seed standard error bars.
  - `hybrid_cdf.pdf` (Figure 3): 2x4 cumulative NRT curves comparing `16, 20, 30 MeV` protons against DEMO neutrons (red dashed) across all four models at `90 eV` and `10 keV`.
  - `supp_arc_and_cutoffs.pdf` (Supplementary Figure A1): 2x3 grouped bar chart of arc-dpa `D_cont` and `W_1` across intermediate cutoffs (`500`, `1,000`, and `5,000 eV`).

---

## 3. Verified Continuous Key Results (400-Interval Grid, 5-Isotope Natural W)
- **SRIM audit:** Buffered `FC_Ed90` matches Rutherford yields to `95.6-99.8%`; Quick mode removes `90-100 eV` recoils (`3-7` vs. `2,754-5,134`) and adds `0.1888` error in `30 MeV` `10 keV` NRT `D_cont` (`0.3914` vs. `0.2026`).
- **Full spectrum (`>= 90 eV` NRT):** Non-elastic reactions (`27.66%` of `30 MeV` NRT) lower `30 MeV` `D_cont` from `0.4194` (SRIM-only) to `0.2693` (`W_1`: `0.9748` to `0.6402`; `30 - 20 MeV` `D_cont = -0.1185 [-0.1681, -0.0690]`, `W_1 = -0.2390 [-0.3394, -0.1385]`), while unified Geant4 gives `0.2968 +/- 0.0169` (`W_1 = 0.5834 +/- 0.0093`) at `30 MeV`.
- **Cascade tail (`>= 10 keV` NRT):** Non-elastic reactions (`49.28%` of `30 MeV` NRT) harden `30 MeV` past DEMO (`D_cont = 0.4637` hybrid; `0.5238 +/- 0.0209` Geant4), while baseline hybrid gives `16 MeV: 0.1329 (0.1092)` and `20 MeV: 0.1995 (0.1312)`. Replacing SRIM above `10 keV` with natural-W optical-model MT 2 raises `16-20 MeV` distances to `D_cont = 0.3023` and `0.2545`. Unified Geant4 (`data/v5_geant4_benchmark.csv`) resolves this band, yielding `D_cont = 0.1408 +/- 0.0073` (`W_1 = 0.1194 +/- 0.0036`) for NRT and `0.1461 +/- 0.0048` for arc-dpa at `16 MeV` (versus `0.2678 +/- 0.0161` at `20 MeV`), confirming `16 MeV` as the closest cascade-tail match.
- **Secondary light-ion displacements (`data/v5_geant4_light_ions.csv`):** Emitted `p, d, t, He-3, He-4` and secondary W recoils contribute `0.000%` (`3` & `20 MeV`), `0.001%` (`16 MeV`), and `0.010%` NRT (`0.007%` arc-dpa at `30 MeV`).
- **Transmutation-to-damage ratios (`data/v4_transmutation_rates.csv`):** `3 MeV: 0`; `16 MeV: 178.9 appm Re/dpa, 18.9 appm H/dpa`; `20 MeV: 304.8 appm Re/dpa, 40.3 appm H/dpa`; `30 MeV: 422.1 appm Re/dpa, 4.8 appm Ta/dpa, 4.7 appm He/dpa, 118.1 appm non-elastic H/d/t per NRT-dpa`.
