"""
===============================================================================
SCRIPT: step7_v5_geant4_benchmark.py
===============================================================================
Evaluates unified Geant4 (prod_v5, 5 independent seeds per energy at 3, 16, 20,
and 30 MeV in 15 um natural W) on the exact same 400-interval continuous grid
and Robinson-Lindhard / NRT / arc-dpa pipeline as Paper 4 (step6), quantifies
secondary light-ion displacement damage, audits SRIM >=100 keV tail counts,
and compares all 4 models side-by-side against DEMO first-wall neutrons.
===============================================================================
"""
import csv
import glob
import json
import math
import os
from pathlib import Path
import numpy as np

from step2_damage_weights_and_energy_bins import LABELS, rebin
import step3_v4_thinfoil_hybrid as s3


def make_cont_grid(n_bins=400, e_lo=90.0, e_hi=2e6):
    base = np.geomspace(e_lo, e_hi, n_bins + 1)
    must = np.array([
        70.0, 90.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0,
        10000.0, 20000.0, 50000.0, 100000.0, 200000.0, 500000.0, 1e6, 2e6
    ])
    must = must[must >= e_lo]
    return np.unique(np.concatenate([base, must]))


def cont_metrics_pair(p_bins, n_bins, edges, cut_ev):
    j = int(np.searchsorted(edges, cut_ev))
    dlog = np.diff(np.log10(edges[j:]))
    out = []
    for k in range(4):
        u = p_bins[k, j:]
        v = n_bins[k, j:]
        us, vs = float(u.sum()), float(v.sum())
        pt, nt = float(p_bins[k].sum()), float(n_bins[k].sum())
        if us <= 0 or vs <= 0:
            out.append((np.nan, np.nan, np.nan, 0.0, 0.0, us, vs))
            continue
        a = u / us
        b = v / vs
        diff = np.abs(np.cumsum(a) - np.cumsum(b))
        d_val = float(diff.max())
        edge_val = float(edges[j + 1 + int(diff.argmax())])
        f_prev = np.r_[0.0, diff[:-1]]
        w1_val = float(np.sum(0.5 * (f_prev + diff) * dlog))
        out.append((d_val, w1_val, edge_val, us / pt if pt > 0 else 0.0, vs / nt if nt > 0 else 0.0, us, vs))
    return out


def read_recoil_csv(csv_path: Path):
    energies = []
    procs = []
    with csv_path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            energies.append(float(row["E_eV"]))
            procs.append(row["process"])
    return np.array(energies, dtype=float), np.array(procs, dtype=object)


def main():
    gh_root = Path(__file__).resolve().parent.parent
    paper_root = gh_root.parent.parent
    data_dir = gh_root / "data"
    srim_root = paper_root / "03_SRIM_Simulations_v4"
    g4_prod = paper_root / "06_Geant4_Simulations" / "prod_20_runs"

    # 1. Audit SRIM FC_Ed90 >= 100 keV tail counts
    print("=== 1. SRIM FC_Ed90 HIGH-ENERGY (>= 100 keV) TAIL AUDIT ===")
    for e in [3, 16, 20, 30]:
        reps = s3.load_suite_replicates(srim_root, "FC_Ed90", e, s3.thickness_for(e))
        lo, hi = s3.slab_bounds(e)
        n100 = sum(((r["depth_um"] >= lo) & (r["depth_um"] < hi) & (r["recoil_eV"] >= 1e5)).sum() for r in reps)
        n10 = sum(((r["depth_um"] >= lo) & (r["depth_um"] < hi) & (r["recoil_eV"] >= 1e4)).sum() for r in reps)
        tot = sum(r["meta"]["n_ions"] for r in reps)
        print(f"  {e:2d} MeV: ions={tot:,} | slab >=10 keV={n10:,} | slab >=100 keV={n100:,}")

    # 2. Load DEMO neutron reference and existing v4 continuous metrics
    G90 = make_cont_grid(400, 90.0, 2e6)
    neut_raw = np.loadtxt(data_dir / "neutron_v2_W_bins.csv", delimiter=",", skiprows=1)[:, :3]
    neut_raw[:, :2] *= 1e6
    neut_90 = rebin(neut_raw, G90, "log", ed=90)

    v4_lookup = {}
    with (data_dir / "v4_continuous_metrics.csv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            key = (row["model"], int(row["energy_MeV"]), int(row["cutoff_eV"]), row["weight"])
            v4_lookup[key] = (
                float(row["D_cont"]), float(row["D_cont_se"]),
                float(row["W1_log"]), float(row["W1_log_se"]),
                float(row["eps_nonel"]), float(row["arc_over_nrt"]),
            )

    # 3. Process all 20 Geant4 replicates on the exact 400-interval grid
    cuts_all = [90, 100, 500, 1000, 5000, 10000]
    g4_variants = ["Geant4", "Geant4+LightIon", "Geant4_CoulombOnly", "Geant4_Coulomb+hadElastic"]
    g4_rep_bins = {v: {e: [] for e in [3, 16, 20, 30]} for v in g4_variants}
    g4_nonel_bins = {e: [] for e in [3, 16, 20, 30]}
    light_ion_rows = []

    for e in [3, 16, 20, 30]:
        run_dirs = sorted(Path(p) for p in glob.glob(str(g4_prod / f"E{e}MeV_rep*_seed*")))
        assert len(run_dirs) == 5, f"Expected 5 runs for {e} MeV, found {len(run_dirs)}"

        li_emitted_per_p = []
        li_recoil_per_p = []
        li_nrt_frac = []
        li_arc_frac = []

        for rdir in run_dirs:
            meta = json.loads((rdir / "summary.json").read_text(encoding="utf-8"))
            n_ev = float(meta["events"])

            pe, pp = read_recoil_csv(rdir / "primary_recoils.csv")
            le, _ = read_recoil_csv(rdir / "light_ion_recoils.csv")
            with (rdir / "light_ions.csv").open("r", encoding="utf-8") as fh:
                n_li_emit = sum(1 for _ in csv.DictReader(fh))

            b_all = s3.bin_events(pe, G90, ed=90) / n_ev
            b_li = s3.bin_events(le, G90, ed=90) / n_ev
            b_coul = s3.bin_events(pe[pp == "CoulombScat"], G90, ed=90) / n_ev
            b_cel = s3.bin_events(pe[(pp == "CoulombScat") | (pp == "hadElastic")], G90, ed=90) / n_ev
            b_nonel = s3.bin_events(pe[pp == "protonInelastic"], G90, ed=90) / n_ev

            g4_rep_bins["Geant4"][e].append(b_all)
            g4_rep_bins["Geant4+LightIon"][e].append(b_all + b_li)
            g4_rep_bins["Geant4_CoulombOnly"][e].append(b_coul)
            g4_rep_bins["Geant4_Coulomb+hadElastic"][e].append(b_cel)
            g4_nonel_bins[e].append(b_nonel)

            li_emitted_per_p.append(n_li_emit / n_ev)
            li_recoil_per_p.append(len(le) / n_ev)
            tot_nrt = float((b_all[2] + b_li[2]).sum())
            tot_arc = float((b_all[3] + b_li[3]).sum())
            li_nrt_frac.append(float(b_li[2].sum()) / tot_nrt if tot_nrt > 0 else 0.0)
            li_arc_frac.append(float(b_li[3].sum()) / tot_arc if tot_arc > 0 else 0.0)

        def m_se(arr):
            a = np.array(arr, dtype=float)
            return float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a)))

        em_m, em_s = m_se(li_emitted_per_p)
        rc_m, rc_s = m_se(li_recoil_per_p)
        nf_m, nf_s = m_se(li_nrt_frac)
        af_m, af_s = m_se(li_arc_frac)
        light_ion_rows.append([e, f"{em_m:.6e}", f"{em_s:.6e}", f"{rc_m:.6e}", f"{rc_s:.6e}", f"{100*nf_m:.4f}", f"{100*nf_s:.4f}", f"{100*af_m:.4f}", f"{100*af_s:.4f}"])

    with (data_dir / "v5_geant4_light_ions.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["energy_MeV", "emitted_light_ions_per_p", "emitted_se", "secondary_W_recoils_per_p", "recoil_se", "light_ion_NRT_pct", "light_ion_NRT_pct_se", "light_ion_arc_pct", "light_ion_arc_pct_se"])
        w.writerows(light_ion_rows)

    print("\n=== 2. SECONDARY LIGHT-ION DISPLACEMENT DAMAGE CONTRIBUTION (15 um W) ===")
    for r in light_ion_rows:
        print(f"  {r[0]:2d} MeV: emitted={float(r[1]):.3e}±{float(r[2]):.1e}/p | 2nd W recoils={float(r[3]):.3e}±{float(r[4]):.1e}/p | NRT share={float(r[5]):.3f}% | arc share={float(r[7]):.3f}%")

    # Compute continuous metrics for Geant4 variants and save v5_geant4_benchmark.csv
    g4_lookup = {}
    bench_rows = []
    for vname in g4_variants:
        for e in [3, 16, 20, 30]:
            pool_b = np.mean(g4_rep_bins[vname][e], axis=0)
            nonel_b = np.mean(g4_nonel_bins[e], axis=0)
            for cut in cuts_all:
                res = cont_metrics_pair(pool_b, neut_90, G90, float(cut))
                rres = [cont_metrics_pair(rb, neut_90, G90, float(cut)) for rb in g4_rep_bins[vname][e]]
                j = int(np.searchsorted(G90, float(cut)))
                arc_nrt = float(pool_b[3, j:].sum() / pool_b[2, j:].sum()) if pool_b[2, j:].sum() > 0 else 0.0
                for k, wlbl in enumerate(LABELS):
                    d_v, w1_v, edge_v, pret, nret, _, _ = res[k]
                    d_se = float(np.std([rr[k][0] for rr in rres], ddof=1) / math.sqrt(len(rres)))
                    w1_se = float(np.std([rr[k][1] for rr in rres], ddof=1) / math.sqrt(len(rres)))
                    eps_n = float(nonel_b[k, j:].sum() / pool_b[k, j:].sum()) if (vname in ["Geant4", "Geant4+LightIon"] and pool_b[k, j:].sum() > 0) else 0.0
                    g4_lookup[(vname, e, cut, wlbl)] = (d_v, d_se, w1_v, w1_se, eps_n, arc_nrt)
                    bench_rows.append([
                        vname, e, "0-15 um", cut, wlbl,
                        f"{d_v:.6f}", f"{d_se:.6f}", f"{w1_v:.6f}", f"{w1_se:.6f}",
                        f"{edge_v:.1f}", f"{pret:.6f}", f"{nret:.6f}", f"{eps_n:.6f}", f"{arc_nrt:.6f}",
                    ])

    with (data_dir / "v5_geant4_benchmark.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["model","energy_MeV","slab","cutoff_eV","weight","D_cont","D_cont_se","W1_log","W1_log_se","peak_edge_eV","proton_ret","neutron_ret","eps_nonel","arc_over_nrt"])
        w.writerows(bench_rows)

    print("\n=== 3. FOUR-MODEL CONTINUOUS COMPARISON (NRT & arc, 90 eV vs 10 keV) ===")
    for cut in [90, 10000]:
        print(f"\n--- Cutoff E >= {cut:,} eV ---")
        for wlbl in ["NRT", "arc"]:
            print(f"Weight: {wlbl}")
            print(f"  {'E':<6} {'SRIM-only D':<14} {'Hybrid D':<14} {'Hyb+OptMT2 D':<14} {'Geant4 D (±SE)':<20} {'Geant4 W1 (±SE)':<18}")
            for e in [3, 16, 20, 30]:
                ds = v4_lookup[("SRIM-only", e, cut, wlbl)][0]
                dh = v4_lookup[("Hybrid", e, cut, wlbl)][0]
                do = v4_lookup[("Hybrid+OptMT2", e, cut, wlbl)][0]
                dg, dgs, wg, wgs, _, _ = g4_lookup[("Geant4", e, cut, wlbl)]
                print(f"  {e:2d} MeV {ds:<14.4f} {dh:<14.4f} {do:<14.4f} {dg:.4f}±{dgs:.4f}       {wg:.4f}±{wgs:.4f}")


if __name__ == "__main__":
    main()
