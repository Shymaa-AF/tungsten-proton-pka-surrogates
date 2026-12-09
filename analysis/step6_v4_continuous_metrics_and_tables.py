"""
===============================================================================
SCRIPT: step6_v4_continuous_metrics_and_tables.py
===============================================================================
Unified grid-independent continuous analysis (400-bin fine log grid, verified
against 2,000 bins to <= 0.0002 in W1 and <= 0.005 in D_cont) across ALL tables
(Table 2, Table 3, Table 5) and ALL figures (Figure 1b, Figure 2, Figure 3),
using full five-isotope abundance-weighted natural tungsten for both non-elastic
(27 channels) and optical-model MT 2 elastic TENDL-2023p matrices.
===============================================================================
"""
import csv
from decimal import Decimal, ROUND_HALF_UP
import math
import tarfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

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


def welch_ci(a_vals, b_vals):
    a, b = np.array(a_vals, dtype=float), np.array(b_vals, dtype=float)
    diff = float(a.mean() - b.mean())
    va, vb = float(a.var(ddof=1)), float(b.var(ddof=1))
    na, nb = len(a), len(b)
    se = math.sqrt(va / na + vb / nb)
    if se == 0.0:
        return diff, 0.0, diff, diff
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    df_int = max(4, min(20, int(round(df))))
    t_c = s3.T_CRIT_95.get(df_int, 2.3060)
    return diff, se, diff - t_c * se, diff + t_c * se


def load_pooled_suite(srim_root, suite, e_mev, edges, ed):
    th = s3.thickness_for(e_mev)
    lo, hi = s3.slab_bounds(e_mev)
    scale = 15.0 / (hi - lo)
    reps = s3.load_suite_replicates(srim_root, suite, e_mev, th)
    tot_ions = sum(r["meta"]["n_ions"] for r in reps)
    pool = np.zeros((4, len(edges) - 1))
    rep_list = []
    for r in reps:
        ev = r["recoil_eV"][(r["depth_um"] >= lo) & (r["depth_um"] < hi) & (r["recoil_eV"] >= float(ed))]
        b = s3.bin_events(ev, edges, ed=ed)
        pool += b
        rep_list.append(b * (scale / r["meta"]["n_ions"]))
    return pool * (scale / tot_ions), rep_list


def main():
    gh_root = Path(__file__).resolve().parent.parent
    data_dir = gh_root / "data"
    gh_fig_dir = gh_root / "figures"
    v4_man = Path(r"C:\01Studies_2_12_2026\paper4\01_Manuscript_and_Submission\Paper4_Revised_v4")
    sec_dir = v4_man / "sections"
    man_fig_dir = v4_man / "figures"
    srim_root = Path(r"C:\01Studies_2_12_2026\paper4\03_SRIM_Simulations_v4")
    tar_path = Path(r"C:\01Studies_2_12_2026\paper4\04_Neutron_and_TENDL_Data\TENDL2023p-pka.tar.bz2")

    G90 = make_cont_grid(400, 90.0, 2e6)
    G70 = make_cont_grid(400, 70.0, 2e6)
    i10_90 = int(np.searchsorted(G90, 10000.0))

    neut_raw = np.loadtxt(data_dir / "neutron_v2_W_bins.csv", delimiter=",", skiprows=1)[:, :3]
    neut_raw[:, :2] *= 1e6
    neut_90 = rebin(neut_raw, G90, "log", ed=90)
    neut_70 = rebin(neut_raw, G70, "log", ed=70)

    # Parse full 5-isotope natural-W TENDL-2023p (both non-elastic and MT 2 elastic!)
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
    mt2_nat = mt_matrices[2]  # Full 5-isotope abundance-weighted natural-W MT 2!

    # Load FC_Ed90, Q_Ed90, and FC_Ed70 on continuous grids
    rep_store = {m: {} for m in ["SRIM-only", "Hybrid", "Hybrid+OptMT2"]}
    pooled_store = {m: {} for m in ["SRIM-only", "Hybrid", "Hybrid+OptMT2"]}
    tendl_90 = {}
    q90_pool = {}
    fc70_hyb = {}

    for e in [3, 16, 20, 30]:
        s_pool, s_reps = load_pooled_suite(srim_root, "FC_Ed90", e, G90, 90)
        q_pool, _ = load_pooled_suite(srim_root, "Q_Ed90", e, G90, 90)
        fc70_s, _ = load_pooled_suite(srim_root, "FC_Ed70", e, G70, 70)

        tb90, _, _ = s3.tendl_binned_yield(inc_edges, rec_edges, nonel_mat, e, G90, ed=90)
        tb70, _, _ = s3.tendl_binned_yield(inc_edges, rec_edges, nonel_mat, e, G70, ed=70)
        tendl_90[e] = tb90
        q90_pool[e] = q_pool
        fc70_hyb[e] = fc70_s + tb70

        ig = int(np.argmin(np.abs(inc_edges[1:] - e)))
        mt2_b = (
            rebin(
                np.column_stack([rec_edges[:-1] * 1e6, rec_edges[1:] * 1e6, mt2_nat[ig] * 2.0 * math.pi * s3.BARN_TO_YIELD_15UM]),
                G90, "log", ed=90
            ) if e > 3 else None
        )

        h_reps, o_reps = [], []
        for sb in s_reps:
            hb = sb + tb90
            if mt2_b is not None:
                so = sb.copy(); so[:, i10_90:] = mt2_b[:, i10_90:]; ho = so + tb90
            else:
                ho = hb
            h_reps.append(hb)
            o_reps.append(ho)

        h_pool = s_pool + tb90
        if mt2_b is not None:
            so_p = s_pool.copy(); so_p[:, i10_90:] = mt2_b[:, i10_90:]; ho_p = so_p + tb90
        else:
            ho_p = h_pool

        rep_store["SRIM-only"][e] = s_reps
        rep_store["Hybrid"][e] = h_reps
        rep_store["Hybrid+OptMT2"][e] = o_reps
        pooled_store["SRIM-only"][e] = s_pool
        pooled_store["Hybrid"][e] = h_pool
        pooled_store["Hybrid+OptMT2"][e] = ho_p

    # Build lookup & save v4_continuous_metrics.csv
    cuts_all = [90, 100, 500, 1000, 5000, 10000]
    m_lookup = {}
    se_lookup = {}
    metric_rows = []
    for mname in ["SRIM-only", "Hybrid", "Hybrid+OptMT2"]:
        for e in [3, 16, 20, 30]:
            lo, hi = s3.slab_bounds(e)
            p_arr = pooled_store[mname][e]
            tb = tendl_90[e]
            for cut in cuts_all:
                res = cont_metrics_pair(p_arr, neut_90, G90, float(cut))
                rres = [cont_metrics_pair(ra, neut_90, G90, float(cut)) for ra in rep_store[mname][e]]
                j = int(np.searchsorted(G90, float(cut)))
                arc_nrt = float(p_arr[3, j:].sum() / p_arr[2, j:].sum()) if p_arr[2, j:].sum() > 0 else 0.0
                for k, wlbl in enumerate(LABELS):
                    d_v, w1_v, edge_v, pret, nret, _, _ = res[k]
                    d_se = float(np.std([rr[k][0] for rr in rres], ddof=1) / math.sqrt(len(rres)))
                    w1_se = float(np.std([rr[k][1] for rr in rres], ddof=1) / math.sqrt(len(rres)))
                    eps_n = float(tb[k, j:].sum() / p_arr[k, j:].sum()) if (mname != "SRIM-only" and p_arr[k, j:].sum() > 0) else 0.0
                    m_lookup[(mname, e, cut, wlbl)] = (d_v, w1_v, eps_n)
                    se_lookup[(mname, e, cut, wlbl)] = (d_se, w1_se)
                    metric_rows.append([
                        mname, e, f"{int(lo)}-{int(hi)} um", cut, wlbl,
                        f"{d_v:.6f}", f"{d_se:.6f}", f"{w1_v:.6f}", f"{w1_se:.6f}",
                        f"{edge_v:.1f}", f"{pret:.6f}", f"{nret:.6f}", f"{eps_n:.6f}", f"{arc_nrt:.6f}",
                    ])

    with (data_dir / "v4_continuous_metrics.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["model","energy_MeV","slab","cutoff_eV","weight","D_cont","D_cont_se","W1_log","W1_log_se","peak_edge_eV","proton_ret","neutron_ret","eps_nonel","arc_over_nrt"])
        w.writerows(metric_rows)

    # Save continuous margins
    margin_rows = []
    for mname in ["SRIM-only", "Hybrid", "Hybrid+OptMT2"]:
        for pair_lbl, e_hi, e_lo in [("30-20 MeV", 30, 20), ("20-16 MeV", 20, 16)]:
            for cut in [90, 10000]:
                r_hi = [cont_metrics_pair(ra, neut_90, G90, float(cut)) for ra in rep_store[mname][e_hi]]
                r_lo = [cont_metrics_pair(ra, neut_90, G90, float(cut)) for ra in rep_store[mname][e_lo]]
                for k, wlbl in enumerate(LABELS):
                    for mi, mlbl in [(0, "D_cont"), (1, "W1_log")]:
                        delta, se, ci_l, ci_h = welch_ci([x[k][mi] for x in r_hi], [x[k][mi] for x in r_lo])
                        margin_rows.append([mname, pair_lbl, cut, wlbl, mlbl, f"{delta:.6f}", f"{se:.6f}", f"{ci_l:.6f}", f"{ci_h:.6f}"])
    with (data_dir / "v4_continuous_margins.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["model","pair","cutoff_eV","weight","metric","delta","se","ci95_low","ci95_high"])
        w.writerows(margin_rows)

    # 1. Table 2 (sections/hybrid_main_rows.tex)
    t2_lines = []
    for cut in [90, 10000]:
        for wi, wlbl in [(0, "Count"), (1, "Kinetic energy"), (2, "NRT"), (3, "arc")]:
            w_disp = "Kinetic" if wlbl == "Kinetic energy" else wlbl
            for ei, e in enumerate([3, 16, 20, 30]):
                ds, ws, _ = m_lookup[("SRIM-only", e, cut, wlbl)]
                dh, wh, eps = m_lookup[("Hybrid", e, cut, wlbl)]
                do, wo, _ = m_lookup[("Hybrid+OptMT2", e, cut, wlbl)]
                c_str = f"{cut:,}" if (wi == 0 and ei == 0) else ""
                w_str = w_disp if ei == 0 else ""
                t2_lines.append(
                    f"{c_str} & {w_str} & {e} & {ds:.4f} & {ws:.4f} & {dh:.4f} & {wh:.4f} & {do:.4f} & {wo:.4f} & {100*eps:.2f} \\\\"
                )
        if cut == 90:
            t2_lines.append(r"\midrule")
    (sec_dir / "hybrid_main_rows.tex").write_text("\n".join(t2_lines) + "\n", encoding="utf-8")

    # 2. Table 3 (sections/margins_rows.tex)
    t3_lines = []
    for cut in [90, 10000]:
        for wlbl, w_disp in [("NRT", "NRT"), ("arc", "arc")]:
            k = LABELS.index(wlbl)
            for mi, m_disp in [(0, r"$D_{\mathrm{cont}}$"), (1, r"$W_1$")]:
                s_hi = [cont_metrics_pair(ra, neut_90, G90, float(cut))[k][mi] for ra in rep_store["SRIM-only"][30]]
                s_lo = [cont_metrics_pair(ra, neut_90, G90, float(cut))[k][mi] for ra in rep_store["SRIM-only"][20]]
                h_hi = [cont_metrics_pair(ra, neut_90, G90, float(cut))[k][mi] for ra in rep_store["Hybrid"][30]]
                h_lo = [cont_metrics_pair(ra, neut_90, G90, float(cut))[k][mi] for ra in rep_store["Hybrid"][20]]
                sd, _, sl, sh = welch_ci(s_hi, s_lo)
                hd, _, hl, hh = welch_ci(h_hi, h_lo)
                t3_lines.append(
                    f"{cut:,} & {w_disp} & {m_disp} & ${sd:+.4f}$ & $[{sl:+.4f}, {sh:+.4f}]$ & ${hd:+.4f}$ & $[{hl:+.4f}, {hh:+.4f}]$ \\\\"
                )
        if cut == 90:
            t3_lines.append(r"\midrule")
    (sec_dir / "margins_rows.tex").write_text("\n".join(t3_lines) + "\n", encoding="utf-8")

    # 3. Table 5 (sections/mode_ed_rows.tex) — NOW 100% CONTINUOUS 400-BIN D_cont (matching Table 2!)
    t5_lines = []
    print("=== TABLE 5 (UNIFIED CONTINUOUS D_cont) ===")
    for e in [3, 16, 20, 30]:
        q_c90 = cont_metrics_pair(q90_pool[e], neut_90, G90, 90.0)[0][0]
        f_c90 = cont_metrics_pair(pooled_store["SRIM-only"][e], neut_90, G90, 90.0)[0][0]
        q_n10 = cont_metrics_pair(q90_pool[e], neut_90, G90, 10000.0)[2][0]
        f_n10 = cont_metrics_pair(pooled_store["SRIM-only"][e], neut_90, G90, 10000.0)[2][0]
        h_a90 = cont_metrics_pair(pooled_store["Hybrid"][e], neut_90, G90, 90.0)[3][0]
        h_a70 = cont_metrics_pair(fc70_hyb[e], neut_70, G70, 70.0)[3][0]
        an70  = float(fc70_hyb[e][3].sum() / fc70_hyb[e][2].sum())
        line = f"{e} & {q_c90:.4f} & {f_c90:.4f} & {q_n10:.4f} & {f_n10:.4f} & {h_a90:.4f} & {h_a70:.4f} & {an70:.3f} \\\\"
        t5_lines.append(line)
        print(" ", line)
    (sec_dir / "mode_ed_rows.tex").write_text("\n".join(t5_lines) + "\n", encoding="utf-8")

    # Print key natural-W OptMT2 numbers for text verification
    print("\n=== FULL NATURAL-W OPT-MT2 VERIFICATION ===")
    for cut in [90, 10000]:
        for e in [16, 20, 30]:
            dn, wn, _ = m_lookup[("Hybrid+OptMT2", e, cut, "NRT")]
            da, wa, _ = m_lookup[("Hybrid+OptMT2", e, cut, "arc")]
            print(f"  cut={cut:5d} {e:2d}MeV: NRT D_cont={dn:.4f} W1={wn:.4f} | arc D_cont={da:.4f} W1={wa:.4f}")

    # 4. Regenerate Figure 1 (depth_and_mode_audit.pdf): clean depth profile + Quick-vs-FC grouped bars
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.6, "axes.linewidth": 0.8})
    cols = {3: "#1565C0", 16: "#2E7D32", 20: "#EF6C00", 30: "#7B1FA2"}
    mk = {3: "o", 16: "s", 20: "^", 30: "D"}

    # Read depth profile CSV for panel (a)
    dp = {}
    with (data_dir / "v4_depth_profile.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["suite"] == "FC_Ed90":
                em = int(row["energy_MeV"])
                dp.setdefault(em, []).append((0.5 * (float(row["z_low_um"]) + float(row["z_high_um"])), float(row["yield_per_proton"])))

    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.8))
    ax = axes[0]
    for e in [16, 20, 30]:
        pts = sorted(dp[e])
        xs, ys = zip(*pts)
        ruth_1um = s3.rutherford_yield_15um(float(e), 90.0) / 15.0
        ax.plot(xs, [y * 1e4 for y in ys], color=cols[e], lw=1.7, marker=mk[e], ms=3.2, label=f"{e} MeV FC_Ed90")
        ax.axhline(ruth_1um * 1e4, color=cols[e], ls="--", lw=1.0, alpha=0.75)
    ax.axvspan(0, 5, color="#FFCDD2", alpha=0.45, label="0-5 $\\mu$m entry ramp")
    ax.set_ylim(0, 168)
    ax.set_xlabel("Depth $z$ ($\\mu$m)", fontsize=8.9)
    ax.set_ylabel("Primary W recoil yield ($10^{-4}$ proton$^{-1}\\,\\mu$m$^{-1}$)", fontsize=8.4)
    ax.set_title("(a) 1-$\\mu$m depth profile (FC_Ed90 vs. Rutherford)", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.4, frameon=True, framealpha=0.94)
    ax.grid(alpha=0.25)

    ax = axes[1]
    e_list = [3, 16, 20, 30]
    x_pos = np.arange(len(e_list))
    bw = 0.34
    fc_10k = [cont_metrics_pair(pooled_store["SRIM-only"][e], neut_90, G90, 10000.0)[2][0] for e in e_list]
    q_10k = [cont_metrics_pair(q90_pool[e], neut_90, G90, 10000.0)[2][0] for e in e_list]
    b1 = ax.bar(x_pos - bw / 2, fc_10k, width=bw * 0.92, color="#1565C0", edgecolor="#0D47A1", lw=1.0, label="Full Cascade (FC_Ed90)", zorder=3)
    b2 = ax.bar(x_pos + bw / 2, q_10k, width=bw * 0.92, color="#EF6C00", edgecolor="#BF360C", lw=1.0, label="Quick mode (Q_Ed90)", zorder=3)
    def fmt_hu(val, ndigits):
        q = Decimal("1." + "0" * ndigits)
        return str(Decimal(f"{val:.8f}").quantize(q, rounding=ROUND_HALF_UP))

    for bars_g in (b1, b2):
        for bar in bars_g:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.015, f"{h:.4f}", ha="center", va="bottom", fontsize=6.7, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"{e} MeV" for e in e_list], fontsize=8.8, fontweight="bold")
    ax.set_ylim(0, 0.82)
    ax.set_xlabel("Incident proton energy $E_0$", fontsize=8.9)
    ax.set_ylabel("10 keV NRT $D_{\\mathrm{cont}}$ (lower = closer)", fontsize=8.4)
    ax.set_title("(b) Full Cascade vs. Quick mode (SRIM-only)", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.94)
    ax.grid(axis="y", alpha=0.25, zorder=0)
    fig.tight_layout()
    for dst in [man_fig_dir / "depth_and_mode_audit.pdf", gh_fig_dir / "depth_and_mode_audit.pdf"]:
        fig.savefig(dst, bbox_inches="tight")
    plt.close(fig)

    # 5. Regenerate Figure 2 (srim_vs_hybrid_metrics.pdf): clean 2x2 grouped bar chart with 5-seed SE error bars
    fig, axes = plt.subplots(2, 2, figsize=(9.8, 6.2), sharey="row")
    e_list = [3, 16, 20, 30]
    x_pos = np.arange(len(e_list))
    bw = 0.25
    bar_models = [
        ("SRIM-only", "SRIM-only (FC)", "#90A4AE", "#455A64"),
        ("Hybrid", "Hybrid (FC + TENDL nonel)", "#1565C0", "#0D47A1"),
        ("Hybrid+OptMT2", "Hybrid + Opt. MT 2 ($\\geq$10 keV)", "#EF6C00", "#BF360C"),
    ]
    row_specs = [
        (0, "NRT $D_{\\mathrm{cont}}$ from DEMO\n(shorter bar = closer)", (0.0, 0.86), 0.024),
        (1, "NRT $W_1$ from DEMO ($\\log_{10}$ dec.)\n(shorter bar = closer)", (0.0, 1.62), 0.042),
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
                    x_pos + (k - 1) * bw, vals, width=bw * 0.88, color=fc, edgecolor=ec, lw=1.0,
                    yerr=errs, capsize=2.2, error_kw={"elinewidth": 0.9, "ecolor": "#263238"},
                    label=mlbl if (ri == 0 and ci == 0) else None, zorder=3
                )
                for ei_idx, (b, v, err) in enumerate(zip(bars, vals, errs)):
                    if ei_idx == 0:
                        if k == 1:
                            ax.text(
                                x_pos[0], v + err + pad_y, f"{fmt_hu(v, 2)} (all 3)",
                                ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#212121"
                            )
                    else:
                        ax.text(
                            b.get_x() + b.get_width() / 2, v + err + pad_y, fmt_hu(v, 2),
                            ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#212121"
                        )
            ax.set_xticks(x_pos)
            ax.set_xticklabels([f"{e} MeV" for e in e_list], fontsize=8.9, fontweight="bold")
            ax.set_ylim(*ylim)
            ax.grid(axis="y", alpha=0.25, zorder=0)
            if ri == 0:
                ax.set_title(f"{panel_tags[ri][ci]} {cttl}", fontsize=9.6, fontweight="bold", pad=7)
            else:
                ax.set_title(f"{panel_tags[ri][ci]} {cttl}", fontsize=9.4, fontweight="bold", pad=6)
            if ci == 0:
                ax.set_ylabel(ylab, fontsize=8.8, fontweight="bold")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=True, framealpha=0.95, fontsize=8.9, bbox_to_anchor=(0.5, 0.995))
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.93])
    for dst in [man_fig_dir / "srim_vs_hybrid_metrics.pdf", gh_fig_dir / "srim_vs_hybrid_metrics.pdf"]:
        fig.savefig(dst, bbox_inches="tight")
    plt.close(fig)

    # 6. Regenerate Figure 3 (hybrid_cdf.pdf): clean 2x3 panel layout (zero overlapping line styles)
    fig, axes = plt.subplots(2, 3, figsize=(10.2, 5.4), sharex="row", sharey=True)
    cdf_cols = [
        ("SRIM-only", "SRIM-only (FC)"),
        ("Hybrid", "Hybrid (FC + TENDL nonel)"),
        ("Hybrid+OptMT2", "Hybrid + Opt. MT 2"),
    ]
    cdf_rows = [
        (90.0, "Full spectrum ($E \\geq 90$ eV)"),
        (10000.0, "Cascade tail ($E \\geq 10$ keV)"),
    ]
    f3_tags = [["(a)", "(b)", "(c)"], ["(d)", "(e)", "(f)"]]
    for ri, (cut, rlbl) in enumerate(cdf_rows):
        j = int(np.searchsorted(G90, cut))
        x = G90[j + 1 :]
        n_cdf = np.cumsum(neut_90[2, j:]) / neut_90[2, j:].sum()
        for ci, (mkey, mlbl) in enumerate(cdf_cols):
            ax = axes[ri, ci]
            ax.plot(x, n_cdf, color="#D32F2F", ls="--", lw=2.2, label="DEMO W neutrons", zorder=6)
            for e in [16, 20, 30]:
                p_cdf = np.cumsum(pooled_store[mkey][e][2, j:]) / pooled_store[mkey][e][2, j:].sum()
                ax.plot(x, p_cdf, color=cols[e], lw=1.9, label=f"{e} MeV protons", zorder=4)
            ax.set_xscale("log")
            ax.set_ylim(-0.02, 1.03)
            ax.grid(alpha=0.25)
            if ri == 0:
                ax.set_title(f"{f3_tags[ri][ci]} {mlbl} ($E \\geq 90$ eV)", fontsize=9.0, fontweight="bold", pad=6)
            else:
                ax.set_title(f"{f3_tags[ri][ci]} {mlbl} ($E \\geq 10$ keV)", fontsize=9.0, fontweight="bold", pad=5)
                ax.set_xlabel("PKA kinetic energy $E$ (eV)", fontsize=8.7)
            if ci == 0:
                ax.set_ylabel(f"{rlbl}\nCumulative NRT fraction", fontsize=8.4, fontweight="bold")
    f3_handles = [
        Line2D([0], [0], color="#D32F2F", ls="--", lw=2.2, label="DEMO W neutrons (reference)"),
        Line2D([0], [0], color=cols[16], lw=1.9, label="16 MeV protons"),
        Line2D([0], [0], color=cols[20], lw=1.9, label="20 MeV protons"),
        Line2D([0], [0], color=cols[30], lw=1.9, label="30 MeV protons"),
    ]
    fig.legend(handles=f3_handles, loc="upper center", ncol=4, frameon=True, framealpha=0.95, fontsize=8.8, bbox_to_anchor=(0.5, 0.995))
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.92])
    for dst in [man_fig_dir / "hybrid_cdf.pdf", gh_fig_dir / "hybrid_cdf.pdf"]:
        fig.savefig(dst, bbox_inches="tight")
    plt.close(fig)
    print("ALL 3 FIGURES AND TABLES 2, 3, 5 UNIFIED ON 400-BIN CONTINUOUS NATURAL-W METRICS")


if __name__ == "__main__":
    main()
