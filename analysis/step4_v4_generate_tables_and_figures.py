"""
===============================================================================
SCRIPT: step4_v4_generate_tables_and_figures.py
===============================================================================
Generates all LaTeX table row files (sections/*_rows.tex) and publication PDF
figures (figures/*.pdf) for Paper 4 v4 directly from the CSV outputs of
step3_v4_thinfoil_hybrid.py.
===============================================================================
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
SECTIONS = ROOT / "sections"
FIGS = ROOT / "figures"
SECTIONS.mkdir(parents=True, exist_ok=True)
FIGS.mkdir(parents=True, exist_ok=True)


def load_csv(name):
    with (DATA / name).open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def save_tex(name, lines):
    (SECTIONS / f"{name}.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")


def fmt_int(x):
    return f"{int(x):,}"


def main():
    audit = load_csv("v4_audit.csv")
    depth = load_csv("v4_depth_profile.csv")
    metrics = load_csv("v4_metrics.csv")
    margins = load_csv("v4_margins.csv")
    bins = load_csv("v4_bin_weights.csv")
    mode_ed = load_csv("v4_mode_and_ed.csv")

    def mrow(model, e, cut, weight):
        for r in metrics:
            if (r["model"], int(r["energy_MeV"]), int(r["cutoff_eV"]), r["weight"]) == (model, e, cut, weight):
                return r
        raise KeyError((model, e, cut, weight))

    def medrow(suite, model, ed, e, cut, weight):
        for r in mode_ed:
            if (r["suite"], r["model"], int(r["ed_eV"]), int(r["energy_MeV"]), int(r["cutoff_eV"]), r["weight"]) == (suite, model, ed, e, cut, weight):
                return r
        raise KeyError((suite, model, ed, e, cut, weight))

    # --- Table 1: Thin-foil SRIM production audit (FC_Ed90 main + summary of FC_Ed70 & Q_Ed90) ---
    t1 = []
    for r in audit:
        if r["suite"] == "FC_Ed90":
            t1.append(" & ".join([
                r["energy_MeV"],
                r["thickness_um"],
                r["slab"].replace(" um", r"~$\mu$m").replace("-", "--"),
                fmt_int(r["total_ions"]),
                r["seed_range"].replace("-", "--"),
                fmt_int(r["slab_recoils"]),
                fmt_int(r["recoils_90_100eV"]),
                fmt_int(r["recoils_ge10keV"]),
                f"{float(r['obs_over_ruth']):.3f}",
            ]) + r" \\")
    save_tex("runs_rows", t1)

    # --- Table 2: Main SRIM-only vs Hybrid (FC + TENDL-2023p) at 90 eV and 10,000 eV ---
    t2 = []
    for idx_c, cut in enumerate([90, 10000]):
        for idx_w, w in enumerate(["Count", "Kinetic energy", "NRT", "arc"]):
            for idx_e, e in enumerate([3, 16, 20, 30]):
                rs = mrow("SRIM-only (FC)", e, cut, w)
                rh = mrow("Hybrid (FC+TENDL)", e, cut, w)
                cut_str = fmt_int(cut) if (idx_w == 0 and idx_e == 0) else ""
                w_str = w if idx_e == 0 else ""
                t2.append(" & ".join([
                    cut_str,
                    w_str,
                    str(e),
                    f"{float(rs['distance']):.4f}",
                    f"{float(rs['overlap']):.4f}",
                    f"{float(rh['distance']):.4f}",
                    f"{float(rh['overlap']):.4f}",
                    f"{100.0 * float(rh['eps_nonel']):.2f}",
                ]) + r" \\")
            if not (idx_c == 1 and idx_w == 3):
                t2.append(r"\addlinespace[2pt]")
    save_tex("hybrid_main_rows", t2)

    # --- Table 3: Independent-replicate margins (30-20 MeV and 20-16 MeV) SRIM-only vs Hybrid ---
    t3 = []
    sel_t3 = [
        (90, "Count", "Distance"),
        (90, "NRT", "Distance"),
        (90, "arc", "Distance"),
        (10000, "Kinetic energy", "Distance"),
        (10000, "Kinetic energy", "Overlap"),
        (10000, "NRT", "Distance"),
        (10000, "NRT", "Overlap"),
        (10000, "arc", "Distance"),
    ]
    def get_m(model, pair, cut, w, met):
        for r in margins:
            if (r["model"], r["pair"], int(r["cutoff_eV"]), r["weight"], r["metric"]) == (model, pair, cut, w, met):
                return r
        raise KeyError((model, pair, cut, w, met))

    for cut, w, met in sel_t3:
        rs = get_m("SRIM-only (FC)", "30-20 MeV", cut, w, met)
        rh = get_m("Hybrid (FC+TENDL)", "30-20 MeV", cut, w, met)
        t3.append(" & ".join([
            fmt_int(cut),
            w,
            met,
            f"{float(rs['delta']):+.4f}",
            f"[{float(rs['ci95_low']):+.4f}, {float(rs['ci95_high']):+.4f}]",
            f"{float(rh['delta']):+.4f}",
            f"[{float(rh['ci95_low']):+.4f}, {float(rh['ci95_high']):+.4f}]",
        ]) + r" \\")
    save_tex("margins_rows", t3)

    # --- Table 4: Tail retention at 5 keV (% of 90 eV baseline) ---
    t4 = []
    for w in ["Count", "Kinetic energy", "NRT", "arc"]:
        n_ret = 100.0 * float(mrow("SRIM-only (FC)", 30, 5000, w)["neutron_retention"])
        t4.append(" & ".join([
            w,
            *[f"{100.0 * float(mrow('SRIM-only (FC)', e, 5000, w)['proton_retention']):.2f}" for e in [3, 16, 20, 30]],
            *[f"{100.0 * float(mrow('Hybrid (FC+TENDL)', e, 5000, w)['proton_retention']):.2f}" for e in [16, 20, 30]],
            f"{n_ret:.2f}",
        ]) + r" \\")
    save_tex("retention_rows", t4)

    # --- Table 5: Quick vs Full Cascade (Ed=90) and Native Ed=70 eV arc-dpa check ---
    t5 = []
    for e in [3, 16, 20, 30]:
        fc90_c = mrow("SRIM-only (FC)", e, 90, "Count")
        q90_c = medrow("Q_Ed90", "SRIM-only", 90, e, 90, "Count")
        fc90_n10 = mrow("SRIM-only (FC)", e, 10000, "NRT")
        q90_n10 = medrow("Q_Ed90", "SRIM-only", 90, e, 10000, "NRT")
        fc90_arc = mrow("Hybrid (FC+TENDL)", e, 90, "arc")
        fc70_arc = medrow("FC_Ed70", "Hybrid", 70, e, 70, "arc")
        t5.append(" & ".join([
            str(e),
            f"{float(q90_c['distance']):.4f}",
            f"{float(fc90_c['distance']):.4f}",
            f"{float(q90_n10['distance']):.4f}",
            f"{float(fc90_n10['distance']):.4f}",
            f"{float(fc90_arc['distance']):.4f}",
            f"{float(fc70_arc['distance']):.4f}",
            f"{float(fc70_arc['proton_arc_over_nrt']):.3f}",
        ]) + r" \\")
    save_tex("mode_ed_rows", t5)

    # --- Shared plotting styling ---
    plt.rcParams.update({"font.size": 8.8, "axes.titlesize": 9.3, "axes.labelsize": 8.8})
    colors = {3: "#2d5a91", 16: "#b55226", 20: "#247448", 30: "#722554"}
    markers = {3: "o", 16: "s", 20: "^", 30: "D"}

    # --- Figure 1: (a) 1-um depth uniformity across 30 um foil; (b) Quick vs Full Cascade count D ---
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.35), layout="constrained")
    ax0, ax1 = axes

    # Panel (a): normalized 1-um yield across the thin tungsten foils (showing 0-5 um entry ramp & flat interior)
    slab_hi_map = {16: 30, 20: 40, 30: 50}
    ax0.axvspan(0, 5, color="#fde8e8", alpha=0.8, label="0–5 µm entry ramp")
    for e in [16, 20, 30]:
        sub = [r for r in depth if int(r["energy_MeV"]) == e]
        z_mid = np.array([0.5 * (float(r["z_low_um"]) + float(r["z_high_um"])) for r in sub])
        yld = np.array([float(r["yield_per_proton"]) for r in sub])
        mean_eq = yld[(z_mid >= 5) & (z_mid < slab_hi_map[e])].mean()
        ax0.plot(z_mid, yld / mean_eq, marker=markers[e], ms=2.6, lw=1.25, color=colors[e], label=f"{e} MeV ({slab_hi_map[e]+5} µm)")
    ax0.axhline(1.0, color="#333333", ls="--", lw=0.9)
    ax0.set_xlim(0, 55)
    ax0.set_ylim(0.0, 1.38)
    ax0.set_xlabel("Recoil birth depth $z$ ($\\mu$m)")
    ax0.set_ylabel("Relative recoil yield (interior slab mean = 1)")
    ax0.set_title("(a) SRIM free-flight equilibration in thin W foils", loc="left", fontweight="bold")
    ax0.grid(axis="y", alpha=0.25)
    ax0.legend(frameon=False, fontsize=7.6, loc="lower right", ncol=2)

    # Panel (b): Quick vs Full Cascade Count Distance D across cutoffs (3, 16, 20, 30 MeV)
    cuts_arr = np.array([90, 100, 500, 1000, 5000, 10000])
    for e in [3, 16, 20, 30]:
        fc_d = [float(mrow("SRIM-only (FC)", e, int(c), "Count")["distance"]) for c in cuts_arr]
        q_d = [float(medrow("Q_Ed90", "SRIM-only", 90, e, int(c), "Count")["distance"]) for c in cuts_arr]
        ax1.plot(cuts_arr, fc_d, "-", marker=markers[e], ms=3.4, lw=1.45, color=colors[e], label=f"{e} MeV FC")
        ax1.plot(cuts_arr, q_d, "--", marker=markers[e], ms=3.0, lw=1.05, color=colors[e], alpha=0.65)
    ax1.set_xscale("log")
    ax1.set_xlim(75, 13000)
    ax1.xaxis.set_major_locator(FixedLocator([90, 500, 1000, 5000, 10000]))
    ax1.xaxis.set_major_formatter(FixedFormatter(["90", "500", "1,000", "5,000", "10,000"]))
    ax1.xaxis.set_minor_locator(FixedLocator([]))
    ax1.set_xlabel("Lower recoil-energy cutoff (eV)")
    ax1.set_ylabel("Count-weighted distance $D$")
    ax1.set_title("(b) Full Cascade (solid) vs. Quick (dashed)", loc="left", fontweight="bold")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(frameon=False, fontsize=7.6, loc="lower left", ncol=2)

    fig.savefig(FIGS / "depth_and_mode_audit.pdf", metadata={"CreationDate": None})
    plt.close(fig)

    # --- Figure 2: 2x2 NRT and arc-dpa Distance D & Overlap O: SRIM-only (dashed) vs Hybrid (solid) ---
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 5.5), layout="constrained")
    specs = [
        (axes[0, 0], "NRT", "distance", "(a) NRT weight: Distance $D$"),
        (axes[0, 1], "NRT", "overlap", "(b) NRT weight: Overlap $O$"),
        (axes[1, 0], "arc", "distance", "(c) arc-dpa weight: Distance $D$"),
        (axes[1, 1], "arc", "overlap", "(d) arc-dpa weight: Overlap $O$"),
    ]
    for ax, w, field, title in specs:
        for e in [3, 16, 20, 30]:
            ys = [float(mrow("SRIM-only (FC)", e, int(c), w)[field]) for c in cuts_arr]
            yh = [float(mrow("Hybrid (FC+TENDL)", e, int(c), w)[field]) for c in cuts_arr]
            ax.plot(cuts_arr, yh, "-", marker=markers[e], ms=3.8, lw=1.6, color=colors[e], label=f"{e} MeV Hybrid")
            if e != 3:  # 3 MeV has sigma_nonel = 0 so SRIM-only == Hybrid
                ax.plot(cuts_arr, ys, ":", marker=markers[e], ms=2.8, lw=1.15, color=colors[e], alpha=0.65)
        ax.set_xscale("log")
        ax.set_xlim(75, 13000)
        ax.xaxis.set_major_locator(FixedLocator([90, 500, 1000, 5000, 10000]))
        ax.xaxis.set_major_formatter(FixedFormatter(["90", "500", "1,000", "5,000", "10,000"]))
        ax.xaxis.set_minor_locator(FixedLocator([]))
        ax.set_xlabel("Lower recoil-energy cutoff (eV)")
        ax.set_ylabel("Cumulative distance $D$" if field == "distance" else "Binned overlap $O$")
        ax.set_title(title, loc="left", fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
    axes[0, 0].legend(frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.92, fontsize=7.4, loc="center right", bbox_to_anchor=(0.98, 0.67), ncol=2)
    axes[0, 1].text(0.03, 0.05, "Solid: Hybrid (FC + TENDL-2023p)\nDotted: SRIM-only FC (3 MeV identical)",
                    transform=axes[0, 1].transAxes, fontsize=7.5, color="#333333",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.9))
    fig.savefig(FIGS / "srim_vs_hybrid_metrics.pdf", metadata={"CreationDate": None})
    plt.close(fig)

    # --- Figure 3: Cumulative NRT displacement curves at (a) 90 eV and (b) 10,000 eV ---
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.45), layout="constrained", sharey=True)
    for ax, cut, title, xlims in [
        (axes[0], 90, "(a) NRT cumulative distribution ($\\geq 90$ eV)", (82, 2.2e6)),
        (axes[1], 10000, "(b) NRT cumulative distribution ($\\geq 10,000$ eV)", (9400, 2.2e6)),
    ]:
        for e in [16, 20, 30]:
            sub = [r for r in bins if int(r["energy_MeV"]) == e and r["weight"] == "NRT" and float(r["low_eV"]) >= cut]
            edges = [float(sub[0]["low_eV"])] + [float(r["high_eV"]) for r in sub]
            ps = np.array([float(r["srim_fc_15um"]) for r in sub])
            ph = np.array([float(r["hybrid_15um"]) for r in sub])
            nn = np.array([float(r["neutron_rate"]) for r in sub])
            ax.step(edges, np.r_[0, np.cumsum(ph / ph.sum())], where="post",
                    color=colors[e], lw=1.65, ls="-", label=f"{e} MeV Hybrid")
            ax.step(edges, np.r_[0, np.cumsum(ps / ps.sum())], where="post",
                    color=colors[e], lw=1.1, ls=":", alpha=0.75)
            if e == 30:
                ax.step(edges, np.r_[0, np.cumsum(nn / nn.sum())], where="post",
                        color="#111111", lw=1.5, ls="--", label="DEMO neutron W")
        ax.set_xscale("log")
        ax.set_xlim(*xlims)
        ax.set_ylim(0, 1.03)
        ax.set_xlabel("Recoil kinetic energy (eV)")
        ax.set_title(title, loc="left", fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Conditional cumulative NRT weight")
    axes[0].legend(frameon=False, fontsize=7.6, loc="upper left")
    axes[1].text(0.97, 0.06, "Solid: Hybrid (FC+TENDL)\nDotted: SRIM-only FC",
                 transform=axes[1].transAxes, ha="right", fontsize=7.5, color="#333333",
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.9))
    fig.savefig(FIGS / "hybrid_cdf.pdf", metadata={"CreationDate": None})
    plt.close(fig)

    print("Generated all v4 LaTeX tables (5) and publication PDF figures (3) successfully!")


if __name__ == "__main__":
    main()
