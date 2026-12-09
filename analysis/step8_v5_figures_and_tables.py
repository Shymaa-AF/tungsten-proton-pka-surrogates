"""
===============================================================================
SCRIPT: step8_v5_figures_and_tables.py
===============================================================================
Generates updated Paper 4 (v5) figures and LaTeX table rows inside
Paper4_Final_Manuscript/ (leaving Paper4_Revised_v4/ untouched):
  1. Figure 2 (srim_vs_hybrid_metrics.pdf): 4-model grouped bars (SRIM-only,
     Baseline Hybrid, Hybrid+OptMT2, and green Unified Geant4) at 90 eV & 10 keV.
  2. Figure 3 (hybrid_cdf.pdf): 2x4 continuous NRT CDF panels adding the 4th
     Unified Geant4 column against DEMO W neutrons.
  3. Supplementary Figure A1 (supp_arc_and_cutoffs.pdf): arc-dpa D_cont & W1
     across intermediate cutoffs (500, 1,000, and 5,000 eV) for Editorial Req #3b.
  4. Updated Table 2 rows (hybrid_main_rows.tex) with Unified Geant4 columns
     and new Table 4 rows (geant4_summary_rows.tex) with channel & light-ion yields.
===============================================================================
"""
import csv
from decimal import Decimal, ROUND_HALF_UP
import glob
import json
import math
import os
import tarfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from step2_damage_weights_and_energy_bins import LABELS, rebin
import step3_v4_thinfoil_hybrid as s3
from step7_v5_geant4_benchmark import make_cont_grid, cont_metrics_pair, read_recoil_csv


def fmt_hu(val, ndigits):
    q = Decimal("1." + "0" * ndigits)
    return str(Decimal(f"{val:.8f}").quantize(q, rounding=ROUND_HALF_UP))


def main():
    gh_root = Path(__file__).resolve().parent.parent
    paper_root = gh_root.parent.parent
    data_dir = gh_root / "data"
    srim_root = paper_root / "03_SRIM_Simulations_v4"
    tar_path = paper_root / "04_Neutron_and_TENDL_Data" / "TENDL2023p-pka.tar.bz2"
    v5_man = paper_root / "01_Manuscript_and_Submission" / "Paper4_Final_Manuscript"
    sec_dir = v5_man / "sections"
    fig_dir = v5_man / "figures"
    g4_prod = paper_root / "06_Geant4_Simulations" / "prod_20_runs"
    g4_sum = json.loads(paper_root / "06_Geant4_Simulations" / "analysis_summaries" / "geant4_prod_v5_summary.json".read_text(encoding="utf-8"))

    # Load v4 and v5 metric tables
    m_lookup = {}
    se_lookup = {}
    for fname in ["v4_continuous_metrics.csv", "v5_geant4_benchmark.csv"]:
        with (data_dir / fname).open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                key = (row["model"], int(row["energy_MeV"]), int(row["cutoff_eV"]), row["weight"])
                m_lookup[key] = (float(row["D_cont"]), float(row["W1_log"]), float(row["eps_nonel"]))
                se_lookup[key] = (float(row["D_cont_se"]), float(row["W1_log_se"]))

    # 1. Write updated Table 2 (sections/hybrid_main_rows.tex) with Geant4 D_cont and W1
    t2_lines = []
    for cut in [90, 10000]:
        for wi, wlbl in [(0, "Count"), (1, "Kinetic energy"), (2, "NRT"), (3, "arc")]:
            w_disp = "Kinetic" if wlbl == "Kinetic energy" else wlbl
            for ei, e in enumerate([3, 16, 20, 30]):
                ds, ws, _ = m_lookup[("SRIM-only", e, cut, wlbl)]
                dh, wh, eps = m_lookup[("Hybrid", e, cut, wlbl)]
                do, wo, _ = m_lookup[("Hybrid+OptMT2", e, cut, wlbl)]
                dg, wg, _ = m_lookup[("Geant4", e, cut, wlbl)]
                c_str = f"{cut:,}" if (wi == 0 and ei == 0) else ""
                w_str = w_disp if ei == 0 else ""
                t2_lines.append(
                    f"{c_str} & {w_str} & {e} & {ds:.4f} & {ws:.4f} & {dh:.4f} & {wh:.4f} & {do:.4f} & {wo:.4f} & {dg:.4f} & {wg:.4f} & {100*eps:.2f} \\\\"
                )
        if cut == 90:
            t2_lines.append(r"\midrule")
    (sec_dir / "hybrid_main_rows.tex").write_text("\n".join(t2_lines) + "\n", encoding="utf-8")

    # 2. Write new Geant4 channel & light-ion summary rows (sections/geant4_summary_rows.tex)
    li_map = {}
    with (data_dir / "v5_geant4_light_ions.csv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            li_map[int(row["energy_MeV"])] = row

    g4_rows = []
    for e in [3, 16, 20, 30]:
        d = g4_sum[f"{e}MeV"]
        py = d["process_yield_per_proton"]
        c_m, c_s = py["CoulombScat"]["mean"], py["CoulombScat"]["sem"]
        he_m = py.get("hadElastic", {}).get("mean", 0.0)
        he_s = py.get("hadElastic", {}).get("sem", 0.0)
        in_m = py.get("protonInelastic", {}).get("mean", 0.0)
        in_s = py.get("protonInelastic", {}).get("sem", 0.0)
        tot_m, tot_s = d["metrics"]["yield_total"]["mean"], d["metrics"]["yield_total"]["sem"]
        li = li_map[e]
        li_nrt = float(li["light_ion_NRT_pct"])
        g4_rows.append(
            f"{e} & ${c_m:.4f}\\pm{c_s:.4f}$ & ${he_m*1e4:.2f}\\pm{he_s*1e4:.2f}$ & ${in_m*1e4:.2f}\\pm{in_s*1e4:.2f}$ & ${tot_m:.4f}\\pm{tot_s:.4f}$ & {li_nrt:.3f}\\% \\\\"
        )
    (sec_dir / "geant4_summary_rows.tex").write_text("\n".join(g4_rows) + "\n", encoding="utf-8")

    # 3. Regenerate Figure 2 (srim_vs_hybrid_metrics.pdf): 4 models including green Geant4 bars
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.6, "axes.linewidth": 0.8})
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 6.4), sharey="row")
    e_list = [3, 16, 20, 30]
    x_pos = np.arange(len(e_list))
    bw = 0.20
    bar_models = [
        ("SRIM-only", "SRIM-only (FC)", "#90A4AE", "#455A64"),
        ("Hybrid", "Hybrid (FC + TENDL nonel)", "#1565C0", "#0D47A1"),
        ("Hybrid+OptMT2", "Hybrid + Opt. MT 2 ($\\geq$10 keV)", "#EF6C00", "#BF360C"),
        ("Geant4", "Unified Geant4 (15 $\\mu$m)", "#2E7D32", "#1B5E20"),
    ]
    row_specs = [
        (0, "NRT $D_{\\mathrm{cont}}$ from DEMO\n(shorter bar = closer)", (0.0, 0.86), 0.020),
        (1, "NRT $W_1$ from DEMO ($\\log_{10}$ dec.)\n(shorter bar = closer)", (0.0, 1.62), 0.036),
    ]
    col_specs = [
        (90, "Full spectrum ($E \\geq 90$ eV)"),
        (10000, "Cascade tail ($E \\geq 10$ keV)"),
    ]
    panel_tags = [["(a)", "(b)"], ["(c)", "(d)"]]
    for ri, (mi, ylab, ylim, pad_y) in enumerate(row_specs):
        for ci, (cut, cttl) in enumerate(col_specs):
            ax = axes[ri, ci]
            for k, (mkey, mlbl, fc, ec) in enumerate(bar_models):
                vals = [m_lookup[(mkey, e, cut, "NRT")][mi] for e in e_list]
                errs = [se_lookup[(mkey, e, cut, "NRT")][mi] for e in e_list]
                bars = ax.bar(
                    x_pos + (k - 1.5) * bw, vals, width=bw * 0.88, color=fc, edgecolor=ec, lw=0.9,
                    yerr=errs, capsize=2.0, error_kw={"elinewidth": 0.85, "ecolor": "#263238"},
                    label=mlbl if (ri == 0 and ci == 0) else None, zorder=3
                )
                for b, v, err in zip(bars, vals, errs):
                    ax.text(
                        b.get_x() + b.get_width() / 2, v + err + pad_y, fmt_hu(v, 2),
                        ha="center", va="bottom", fontsize=6.2, fontweight="bold", color="#212121", rotation=90
                    )
            ax.set_xticks(x_pos)
            ax.set_xticklabels([f"{e} MeV" for e in e_list], fontsize=8.9, fontweight="bold")
            ax.set_ylim(*ylim)
            ax.grid(axis="y", alpha=0.25, zorder=0)
            ax.set_title(f"{panel_tags[ri][ci]} {cttl}", fontsize=9.4, fontweight="bold", pad=6)
            if ci == 0:
                ax.set_ylabel(ylab, fontsize=8.8, fontweight="bold")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=True, framealpha=0.95, fontsize=8.4, bbox_to_anchor=(0.5, 0.995))
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.93])
    fig.savefig(fig_dir / "srim_vs_hybrid_metrics.pdf", bbox_inches="tight")
    plt.close(fig)

    # 4. Build pooled 400-bin spectra for Figure 3 (2x4 CDFs with Geant4 column)
    G90 = make_cont_grid(400, 90.0, 2e6)
    i10_90 = int(np.searchsorted(G90, 10000.0))
    neut_raw = np.loadtxt(data_dir / "neutron_v2_W_bins.csv", delimiter=",", skiprows=1)[:, :3]
    neut_raw[:, :2] *= 1e6
    neut_90 = rebin(neut_raw, G90, "log", ed=90)

    mt_matrices = {}
    inc_edges = rec_edges = None
    with tarfile.open(tar_path, "r:*") as tf:
        for iso, abund in s3.NAT_W_ABUND.items():
            lines = tf.extractfile(f"pka/{iso}s.asc").read().decode("utf-8", errors="replace").splitlines()
            nums, idx = [], 1
            while idx < len(lines):
                parts = lines[idx].split()
                if len(parts) == 4 and parts[0].isdigit() and parts[1].isdigit():
                    break
                try:
                    nums.extend(float(x) for x in parts)
                except ValueError:
                    break
                idx += 1
            first_30 = nums.index(30.0)
            i_edges = np.array(nums[: first_30 + 1], dtype=float)
            second_block = nums[first_30 + 1 :]
            second_30 = second_block.index(30.0)
            r_edges = np.array(second_block[: second_30 + 1], dtype=float)
            if inc_edges is None:
                inc_edges, rec_edges = i_edges, r_edges
            active_mt = None
            for line in lines[idx:]:
                fields = line.split()
                if len(fields) >= 9 and fields[1:3] == ["recoil", "matrix"]:
                    active_mt = int(fields[3])
                    if active_mt not in mt_matrices:
                        mt_matrices[active_mt] = np.zeros((len(inc_edges) - 1, len(rec_edges) - 1), dtype=float)
                    continue
                if len(fields) != 4 or not (fields[0].isdigit() and fields[1].isdigit()):
                    if len(fields) >= 5 and ("matrix" in line or "cross section" in line):
                        active_mt = None
                    continue
                if active_mt is not None:
                    ig, jg, xs = int(fields[0]) - 1, int(fields[1]) - 1, float(fields[2])
                    if xs > 0.0 and 0 <= ig < len(inc_edges) - 1 and 0 <= jg < len(rec_edges) - 1:
                        mt_matrices[active_mt][ig, jg] += abund * xs

    nonel_mat = sum(mt_matrices[m] for m in mt_matrices if m not in s3.EXCLUDED_MT)
    mt2_nat = mt_matrices[2]

    pooled_cdf = {m: {} for m in ["SRIM-only", "Hybrid", "Hybrid+OptMT2", "Geant4"]}
    for e in [16, 20, 30]:
        th = s3.thickness_for(e)
        lo, hi = s3.slab_bounds(e)
        scale = 15.0 / (hi - lo)
        reps = s3.load_suite_replicates(srim_root, "FC_Ed90", e, th)
        tot_ions = sum(r["meta"]["n_ions"] for r in reps)
        s_pool = np.zeros((4, len(G90) - 1))
        for r in reps:
            ev = r["recoil_eV"][(r["depth_um"] >= lo) & (r["depth_um"] < hi) & (r["recoil_eV"] >= 90.0)]
            s_pool += s3.bin_events(ev, G90, ed=90)
        s_pool *= (scale / tot_ions)
        tb90, _, _ = s3.tendl_binned_yield(inc_edges, rec_edges, nonel_mat, e, G90, ed=90)
        ig = int(np.argmin(np.abs(inc_edges[1:] - e)))
        mt2_b = rebin(
            np.column_stack([rec_edges[:-1] * 1e6, rec_edges[1:] * 1e6, mt2_nat[ig] * 2.0 * math.pi * s3.BARN_TO_YIELD_15UM]),
            G90, "log", ed=90
        )
        h_pool = s_pool + tb90
        so_p = s_pool.copy()
        so_p[:, i10_90:] = mt2_b[:, i10_90:]
        ho_p = so_p + tb90

        g_list = []
        for rdir in sorted(Path(p) for p in glob.glob(str(g4_prod / f"E{e}MeV_rep*_seed*"))):
            meta = json.loads((rdir / "summary.json").read_text(encoding="utf-8"))
            pe, _ = read_recoil_csv(rdir / "primary_recoils.csv")
            g_list.append(s3.bin_events(pe, G90, ed=90) / float(meta["events"]))
        g_pool = np.mean(g_list, axis=0)

        pooled_cdf["SRIM-only"][e] = s_pool
        pooled_cdf["Hybrid"][e] = h_pool
        pooled_cdf["Hybrid+OptMT2"][e] = ho_p
        pooled_cdf["Geant4"][e] = g_pool

    cols = {16: "#2E7D32", 20: "#EF6C00", 30: "#7B1FA2"}
    fig, axes = plt.subplots(2, 4, figsize=(12.2, 5.5), sharex="row", sharey=True)
    cdf_cols = [
        ("SRIM-only", "SRIM-only (FC)"),
        ("Hybrid", "Hybrid (FC + TENDL nonel)"),
        ("Hybrid+OptMT2", "Hybrid + Opt. MT 2"),
        ("Geant4", "Unified Geant4"),
    ]
    cdf_rows = [
        (90.0, "Full spectrum ($E \\geq 90$ eV)"),
        (10000.0, "Cascade tail ($E \\geq 10$ keV)"),
    ]
    f3_tags = [["(a)", "(b)", "(c)", "(d)"], ["(e)", "(f)", "(g)", "(h)"]]
    for ri, (cut, rlbl) in enumerate(cdf_rows):
        j = int(np.searchsorted(G90, cut))
        x = G90[j + 1 :]
        n_cdf = np.cumsum(neut_90[2, j:]) / neut_90[2, j:].sum()
        for ci, (mkey, mlbl) in enumerate(cdf_cols):
            ax = axes[ri, ci]
            ax.plot(x, n_cdf, color="#D32F2F", ls="--", lw=2.1, label="DEMO W neutrons", zorder=6)
            for e in [16, 20, 30]:
                p_cdf = np.cumsum(pooled_cdf[mkey][e][2, j:]) / pooled_cdf[mkey][e][2, j:].sum()
                ax.plot(x, p_cdf, color=cols[e], lw=1.8, label=f"{e} MeV protons", zorder=4)
            ax.set_xscale("log")
            ax.set_ylim(-0.02, 1.03)
            ax.grid(alpha=0.25)
            cut_tag = "$E \\geq 90$ eV" if ri == 0 else "$E \\geq 10$ keV"
            ax.set_title(f"{f3_tags[ri][ci]} {mlbl} ({cut_tag})", fontsize=8.4, fontweight="bold", pad=5)
            if ri == 1:
                ax.set_xlabel("PKA kinetic energy $E$ (eV)", fontsize=8.5)
            if ci == 0:
                ax.set_ylabel(f"{rlbl}\nCumulative NRT fraction", fontsize=8.3, fontweight="bold")
    f3_handles = [
        Line2D([0], [0], color="#D32F2F", ls="--", lw=2.1, label="DEMO W neutrons (reference)"),
        Line2D([0], [0], color=cols[16], lw=1.8, label="16 MeV protons"),
        Line2D([0], [0], color=cols[20], lw=1.8, label="20 MeV protons"),
        Line2D([0], [0], color=cols[30], lw=1.8, label="30 MeV protons"),
    ]
    fig.legend(handles=f3_handles, loc="upper center", ncol=4, frameon=True, framealpha=0.95, fontsize=8.8, bbox_to_anchor=(0.5, 0.995))
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.92])
    fig.savefig(fig_dir / "hybrid_cdf.pdf", bbox_inches="tight")
    plt.close(fig)

    # 5. New Supplementary Figure A1 (supp_arc_and_cutoffs.pdf): arc-dpa & intermediate cutoffs (500, 1000, 5000 eV)
    fig, axes = plt.subplots(2, 3, figsize=(11.4, 5.8), sharey="row")
    inter_cuts = [500, 1000, 5000]
    supp_tags = [["(a)", "(b)", "(c)"], ["(d)", "(e)", "(f)"]]
    supp_rows = [
        (0, "arc-dpa $D_{\\mathrm{cont}}$ from DEMO\n(shorter bar = closer)", (0.0, 0.65)),
        (1, "arc-dpa $W_1$ from DEMO ($\\log_{10}$ dec.)\n(shorter bar = closer)", (0.0, 1.15)),
    ]
    for ri, (mi, ylab, ylim) in enumerate(supp_rows):
        for ci, cut in enumerate(inter_cuts):
            ax = axes[ri, ci]
            for k, (mkey, mlbl, fc, ec) in enumerate(bar_models):
                vals = [m_lookup[(mkey, e, cut, "arc")][mi] for e in e_list]
                errs = [se_lookup[(mkey, e, cut, "arc")][mi] for e in e_list]
                ax.bar(
                    x_pos + (k - 1.5) * bw, vals, width=bw * 0.88, color=fc, edgecolor=ec, lw=0.85,
                    yerr=errs, capsize=1.8, error_kw={"elinewidth": 0.8, "ecolor": "#263238"},
                    label=mlbl if (ri == 0 and ci == 0) else None, zorder=3
                )
            ax.set_xticks(x_pos)
            ax.set_xticklabels([f"{e} MeV" for e in e_list], fontsize=8.5, fontweight="bold")
            ax.set_ylim(*ylim)
            ax.grid(axis="y", alpha=0.25, zorder=0)
            ax.set_title(f"{supp_tags[ri][ci]} Cutoff $E \\geq {cut:,}$ eV (arc-dpa)", fontsize=8.8, fontweight="bold", pad=5)
            if ci == 0:
                ax.set_ylabel(ylab, fontsize=8.4, fontweight="bold")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=True, framealpha=0.95, fontsize=8.4, bbox_to_anchor=(0.5, 0.995))
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.92])
    fig.savefig(fig_dir / "supp_arc_and_cutoffs.pdf", bbox_inches="tight")
    plt.close(fig)
    print("ALL V5 FIGURES AND TABLES GENERATED IN Paper4_Final_Manuscript")


if __name__ == "__main__":
    main()
