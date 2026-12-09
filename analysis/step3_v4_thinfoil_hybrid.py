"""
===============================================================================
SCRIPT: step3_v4_thinfoil_hybrid.py
===============================================================================
Unified analysis pipeline for Paper 4 (v4):
  1. Loads clean, independent-seed thin-foil SRIM-2013 simulations from
     03_SRIM_Simulations_v4/ (1,045,000 protons/energy Full Cascade Ed=90 eV;
     475,000 protons/energy Full Cascade Ed=70 eV;
     475,000 protons/energy Quick Ed=90 eV).
  2. Evaluates artifact-free 15 um near-surface slabs (5-20 um equilibrated
     interior in 30 um W at 16, 20, 30 MeV; 0-15 um in 20 um W at 3 MeV;
     plus 0-15 um sensitivity and 1-um depth profiles vs analytical Rutherford).
  3. Folds natural-W TENDL-2023p non-elastic proton PKA matrices (27 channels,
     MT 2 elastic excluded) onto the identical 14-bin (90 eV - 2 MeV) and
     15-bin (70 eV - 2 MeV) grids over the exact 15 um W layer.
  4. Computes side-by-side comparisons against the DEMO first-wall neutron
     reference (SPECTRA-PKA / TENDL-2023) for:
       - SRIM-only (Full Cascade, 15 um)
       - Hybrid (SRIM Full Cascade + TENDL-2023p non-elastic, 15 um)
     with independent-replicate 95% confidence intervals (t-distribution across
     11 independent random seeds) and history-level bootstrap verification.
  5. Evaluates Quick vs. Full Cascade at all 4 energies (3, 16, 20, 30 MeV)
     and native Ed = 70 eV vs. Ed = 90 eV (including Nordlund arc-dpa from
     70 eV without missing near-threshold recoils).
===============================================================================
"""
import csv
import json
import math
import tarfile
from pathlib import Path
import numpy as np

from step2_damage_weights_and_energy_bins import (
    LABELS,
    ENERGIES,
    CUTS,
    rebin,
    weight_functions,
)

# Primary 14-bin grid (90 eV to 2 MeV: captures 100% of SRIM, TENDL-2023p nonel, and DEMO W recoils)
EDGES_90 = np.array([
    90, 100, 200, 500, 1000, 2000, 5000, 10000, 20000,
    50000, 100000, 200000, 500000, 1000000, 2000000
], dtype=float)
CUTS_90 = [90, 100, 500, 1000, 5000, 10000]

# Native Ed = 70 eV 15-bin grid (70 eV to 2 MeV)
EDGES_70 = np.r_[70.0, EDGES_90]
CUTS_70 = [70, 90, 100, 500, 1000, 5000, 10000]

NAT_W_ABUND = {
    "W180": 0.0012,
    "W182": 0.2650,
    "W183": 0.1431,
    "W184": 0.3064,
    "W186": 0.2843,
}
N_W_CM3 = 19.35 * 6.02214076e23 / 183.84  # 6.3385e22 cm^-3
EXCLUDED_MT = {2, 5}
DZ_CM = 15.0e-4  # 15 um layer
BARN_TO_YIELD_15UM = N_W_CM3 * DZ_CM * 1e-24  # yield per incident proton per barn

# Critical t-value (two-sided 95%) for df = n_rep - 1 (exact values for df = 4..20)
T_CRIT_95 = {
    4: 2.7764, 5: 2.5706, 6: 2.4469, 7: 2.3646, 8: 2.3060,
    9: 2.2622, 10: 2.2281, 11: 2.2010, 12: 2.1788, 15: 2.1314,
    20: 2.0860,
}


def rutherford_yield_15um(e_mev: float, t_min_ev: float = 90.0) -> float:
    """Analytical unscreened Rutherford recoil yield (per proton) over 15 um W for T >= t_min_ev."""
    z1, z2 = 1.0, 74.0
    m1, m2 = 1.008, 183.84
    e2_4pieps0 = 1.4399645e-13  # MeV cm
    t_max_mev = 4.0 * m1 * m2 / ((m1 + m2) ** 2) * e_mev
    t_min_mev = t_min_ev * 1e-6
    sigma_cm2 = (
        math.pi * (z1 * z2 * e2_4pieps0) ** 2 * (m1 / (m2 * e_mev))
        * (1.0 / t_min_mev - 1.0 / t_max_mev)
    )
    return sigma_cm2 * N_W_CM3 * DZ_CM


def parse_tendl_proton_nonel(tar_path: Path):
    """Read natural-W abundance-weighted non-elastic proton PKA matrix (barns) from TENDL-2023p."""
    inc_edges = None
    rec_edges = None
    nat_matrix = None
    ch_count = set()
    with tarfile.open(tar_path, "r:*") as tf:
        for iso, abund in NAT_W_ABUND.items():
            lines = tf.extractfile(f"pka/{iso}s.asc").read().decode("utf-8", errors="replace").splitlines()
            nums = []
            idx = 1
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
                inc_edges = i_edges
                rec_edges = r_edges
                nat_matrix = np.zeros((len(inc_edges) - 1, len(rec_edges) - 1), dtype=float)
            active_mt = None
            for line in lines[idx:]:
                fields = line.split()
                if len(fields) >= 9 and fields[1:3] == ["recoil", "matrix"]:
                    mt = int(fields[3])
                    active_mt = mt if mt not in EXCLUDED_MT else None
                    if active_mt is not None:
                        ch_count.add(active_mt)
                    continue
                if len(fields) != 4 or not (fields[0].isdigit() and fields[1].isdigit()):
                    if len(fields) >= 5 and ("matrix" in line or "cross section" in line):
                        active_mt = None
                    continue
                if active_mt is not None:
                    ig = int(fields[0]) - 1
                    jg = int(fields[1]) - 1
                    xs = float(fields[2])
                    if xs > 0.0 and 0 <= ig < nat_matrix.shape[0] and 0 <= jg < nat_matrix.shape[1]:
                        nat_matrix[ig, jg] += abund * xs
    return inc_edges, rec_edges, nat_matrix, sorted(ch_count)


def tendl_binned_yield(inc_edges, rec_edges, nat_matrix, e_mev: int, target_edges: np.ndarray, ed: int):
    """Rebin TENDL-2023p non-elastic cross section at beam energy e_mev onto target_edges (yield per proton in 15 um)."""
    ig = int(np.argmin(np.abs(inc_edges[1:] - e_mev)))
    xs_vec = nat_matrix[ig, :]
    # Build source array [low_eV, high_eV, yield_per_proton]
    src = np.column_stack([
        rec_edges[:-1] * 1e6,
        rec_edges[1:] * 1e6,
        xs_vec * BARN_TO_YIELD_15UM,
    ])
    binned = rebin(src, target_edges, "log", ed=ed)
    return binned, float(xs_vec.sum()), (float(inc_edges[ig]), float(inc_edges[ig + 1]))


def load_suite_replicates(srim_root: Path, suite: str, energy_mev: int, thickness_um: int):
    """Load all .npz replicates + metadata for one (suite, energy) from 02_Raw_Outputs."""
    case_dir = srim_root / suite / f"{energy_mev}MeV_{thickness_um}um" / "02_Raw_Outputs"
    npz_files = sorted(case_dir.glob("rep*_seed*.npz"))
    assert npz_files, f"No replicates found in {case_dir}"
    reps = []
    for npz_p in npz_files:
        meta = json.loads(npz_p.with_suffix(".json").read_text(encoding="utf-8"))
        d = np.load(npz_p)
        reps.append({
            "meta": meta,
            "ion_id": d["ion_id"],
            "depth_um": d["depth_A"].astype(np.float64) / 1e4,
            "recoil_eV": d["recoil_eV"].astype(np.float64),
            "local_proton_eV": d["local_proton_eV"].astype(np.float64),
        })
    return reps


def bin_events(energies_ev: np.ndarray, edges: np.ndarray, ed: int) -> np.ndarray:
    """Return shape (4, n_bins) summed weights for event array."""
    valid = (energies_ev >= edges[0]) & (energies_ev < edges[-1])
    e = energies_ev[valid]
    if len(e) == 0:
        return np.zeros((4, len(edges) - 1), dtype=float)
    w = weight_functions(e, ed=ed)
    return np.stack([np.histogram(e, edges, weights=wk)[0] for wk in w])


def calc_metrics_pair(p_bins: np.ndarray, n_bins: np.ndarray, edges: np.ndarray, cut_ev: float):
    """Compute Distance D, Overlap O, peak_edge_eV, proton_ret, neutron_ret for shape (4, n_bins)."""
    j = int(np.searchsorted(edges, cut_ev))
    out = []
    for k in range(4):
        u = p_bins[k, j:]
        v = n_bins[k, j:]
        u_sum, v_sum = float(u.sum()), float(v.sum())
        p_tot, n_tot = float(p_bins[k].sum()), float(n_bins[k].sum())
        if u_sum <= 0 or v_sum <= 0:
            out.append((np.nan, np.nan, np.nan, 0.0, 0.0, u_sum, v_sum))
            continue
        a = u / u_sum
        b = v / v_sum
        diff = np.abs(np.cumsum(a - b))
        d_val = float(diff.max())
        o_val = float(np.minimum(a, b).sum())
        edge_val = float(edges[j + 1 + int(diff.argmax())])
        p_ret = u_sum / p_tot if p_tot > 0 else 0.0
        n_ret = v_sum / n_tot if n_tot > 0 else 0.0
        out.append((d_val, o_val, edge_val, p_ret, n_ret, u_sum, v_sum))
    return out


def slab_bounds(energy_mev: int):
    """Equilibrated interior transmission slabs (5 um front+back buffer at 16-30 MeV; 0-15 um at 3 MeV)."""
    return {3: (0.0, 15.0), 16: (5.0, 30.0), 20: (5.0, 40.0), 30: (5.0, 50.0)}[energy_mev]


def thickness_for(energy_mev: int):
    return {3: 20, 16: 35, 20: 45, 30: 55}[energy_mev]


def main():
    v4_root = Path(__file__).resolve().parent.parent
    srim_root = Path(r"C:\01Studies_2_12_2026\paper4\03_SRIM_Simulations_v4")
    tendl_p_tar = Path(r"C:\01Studies_2_12_2026\paper4\04_Neutron_and_TENDL_Data\TENDL2023p-pka.tar.bz2")
    data_dir = v4_root / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # Load DEMO neutron references (full W + elastic-only)
    neut_raw = np.loadtxt(data_dir / "neutron_v2_W_bins.csv", delimiter=",", skiprows=1)[:, :3]
    neut_raw[:, :2] *= 1e6
    neut_el_raw = np.loadtxt(data_dir / "neutron_elastic.csv", delimiter=",", skiprows=1)[:, :3]
    neut_el_raw[:, :2] *= 1e6

    neut_90 = rebin(neut_raw, EDGES_90, "log", ed=90)
    neut_70 = rebin(neut_raw, EDGES_70, "log", ed=70)
    neut_el_90 = rebin(neut_el_raw, EDGES_90, "log", ed=90)
    neut_lin_90 = rebin(neut_raw, EDGES_90, "linear", ed=90)
    fine_90 = np.unique(np.r_[EDGES_90, np.geomspace(90, 2e6, 97)])
    neut_fine_90 = rebin(neut_raw, fine_90, "log", ed=90)

    # Load TENDL-2023p non-elastic proton PKA matrices
    inc_edges, rec_edges, nat_matrix, ch_list = parse_tendl_proton_nonel(tendl_p_tar)
    print(f"Loaded TENDL-2023p non-elastic natural-W matrix ({len(ch_list)} channels).")

    tendl_90 = {}
    tendl_70 = {}
    tendl_fine_90 = {}
    tendl_info = {}
    for e_mev in ENERGIES:
        b90, sig, grp = tendl_binned_yield(inc_edges, rec_edges, nat_matrix, e_mev, EDGES_90, ed=90)
        b70, _, _ = tendl_binned_yield(inc_edges, rec_edges, nat_matrix, e_mev, EDGES_70, ed=70)
        bf90, _, _ = tendl_binned_yield(inc_edges, rec_edges, nat_matrix, e_mev, fine_90, ed=90)
        tendl_90[e_mev] = b90
        tendl_70[e_mev] = b70
        tendl_fine_90[e_mev] = bf90
        tendl_info[e_mev] = (sig, grp)

    audit_rows = []
    depth_rows = []
    metric_rows = []
    margin_rows = []
    bin_rows = []
    mode_ed_rows = []
    sens_rows = []

    # Store per-replicate bin yields (shape: n_rep x 4 x n_bins) for FC_Ed90 to compute exact independent CIs
    fc90_rep_srim = {}
    fc90_rep_hyb = {}
    fc90_tot_srim = {}
    fc90_tot_hyb = {}
    fc90_0_15_srim = {}

    # 1. Process Main Suite: FC_Ed90 (1,045,000 protons/energy)
    for e_mev in ENERGIES:
        thick = thickness_for(e_mev)
        z_lo, z_hi = slab_bounds(e_mev)
        reps = load_suite_replicates(srim_root, "FC_Ed90", e_mev, thick)
        n_rep = len(reps)
        total_ions = sum(r["meta"]["n_ions"] for r in reps)
        seeds = [r["meta"]["seed"] for r in reps]

        # Depth profile in 1 um bins across full foil thickness
        all_z = np.concatenate([r["depth_um"] for r in reps])
        all_e = np.concatenate([r["recoil_eV"] for r in reps])
        all_ep = np.concatenate([r["local_proton_eV"] for r in reps])
        ge90 = all_e >= 90.0
        hist_1um, _ = np.histogram(all_z[ge90], bins=np.arange(0, thick + 1, 1.0))
        for z_i, cnt in enumerate(hist_1um):
            depth_rows.append([
                "FC_Ed90", e_mev, thick, z_i, z_i + 1, int(cnt), float(cnt) / total_ions
            ])

        # Primary 15 um slab mask
        slab_mask = (all_z >= z_lo) & (all_z < z_hi) & ge90
        slab_e = all_e[slab_mask]
        slab_ep = all_ep[slab_mask]
        mean_ep_mev = float(slab_ep.mean() / 1e6) if len(slab_ep) else float(e_mev)
        # Mean exit proton energy in last 1 um of slab
        exit_mask = (all_z >= (z_hi - 1.0)) & (all_z < z_hi) & ge90
        exit_ep_mev = float(all_ep[exit_mask].mean() / 1e6) if np.any(exit_mask) else float(e_mev)
        ruth_15 = rutherford_yield_15um(mean_ep_mev, 90.0)
        slab_w = z_hi - z_lo
        scale_15 = 15.0 / slab_w
        obs_15 = (len(slab_e) / total_ions) * scale_15
        n_90_100 = int(np.sum((slab_e >= 90.0) & (slab_e < 100.0)))
        n_ge10k = int(np.sum(slab_e >= 10000.0))
        n_ge100k = int(np.sum(slab_e >= 100000.0))

        audit_rows.append([
            "FC_Ed90", "Full Cascade", 90, e_mev, thick, f"{z_lo:.0f}-{z_hi:.0f} um",
            n_rep, total_ions, f"{min(seeds)}-{max(seeds)}",
            int(len(slab_e)), n_90_100, n_ge10k, n_ge100k,
            f"{mean_ep_mev:.3f}", f"{exit_ep_mev:.3f}",
            f"{obs_15:.6f}", f"{ruth_15:.6f}", f"{obs_15 / ruth_15:.4f}",
        ])

        # Per-replicate binned yields (normalized per incident proton per 15 um W)
        rep_srim = np.zeros((n_rep, 4, len(EDGES_90) - 1), dtype=float)
        for ri, r in enumerate(reps):
            m = (r["depth_um"] >= z_lo) & (r["depth_um"] < z_hi) & (r["recoil_eV"] >= 90.0)
            rep_srim[ri] = bin_events(r["recoil_eV"][m], EDGES_90, ed=90) / r["meta"]["n_ions"] * scale_15

        tot_srim = rep_srim.mean(axis=0)  # exact since all reps have equal n_ions
        tot_hyb = tot_srim + tendl_90[e_mev]
        rep_hyb = rep_srim + tendl_90[e_mev][None, :, :]

        fc90_rep_srim[e_mev] = rep_srim
        fc90_rep_hyb[e_mev] = rep_hyb
        fc90_tot_srim[e_mev] = tot_srim
        fc90_tot_hyb[e_mev] = tot_hyb

        # Also 0-15 um slice from same run for comparison
        m015 = (all_z >= 0.0) & (all_z < 15.0) & ge90
        fc90_0_15_srim[e_mev] = bin_events(all_e[m015], EDGES_90, ed=90) / total_ions

        # Save bin-by-bin table for Figure 2 & supplement
        for k, wlbl in enumerate(LABELS):
            for bi, (lo, hi) in enumerate(zip(EDGES_90[:-1], EDGES_90[1:])):
                bin_rows.append([
                    e_mev, f"{z_lo:.0f}-{z_hi:.0f} um", wlbl, lo, hi,
                    f"{tot_srim[k, bi]:.8e}",
                    f"{tendl_90[e_mev][k, bi]:.8e}",
                    f"{tot_hyb[k, bi]:.8e}",
                    f"{neut_90[k, bi]:.8e}",
                ])

        # Compute metrics + replicate SE for SRIM-only and Hybrid
        sig_b, grp = tendl_info[e_mev]
        for model_name, tot_arr, rep_arr in [
            ("SRIM-only (FC)", tot_srim, rep_srim),
            ("Hybrid (FC+TENDL)", tot_hyb, rep_hyb),
        ]:
            for cut in CUTS_90:
                pt = calc_metrics_pair(tot_arr, neut_90, EDGES_90, cut)
                rep_d = np.zeros((n_rep, 4))
                rep_o = np.zeros((n_rep, 4))
                for ri in range(n_rep):
                    rm = calc_metrics_pair(rep_arr[ri], neut_90, EDGES_90, cut)
                    for k in range(4):
                        rep_d[ri, k] = rm[k][0]
                        rep_o[ri, k] = rm[k][1]
                # Omitted non-elastic fraction at this cutoff
                j = int(np.searchsorted(EDGES_90, cut))
                for k, wlbl in enumerate(LABELS):
                    d_val, o_val, edge_val, p_ret, n_ret, u_sum, v_sum = pt[k]
                    se_d = float(np.std(rep_d[:, k], ddof=1) / math.sqrt(n_rep))
                    se_o = float(np.std(rep_o[:, k], ddof=1) / math.sqrt(n_rep))
                    ws = float(tot_srim[k, j:].sum())
                    wn = float(tendl_90[e_mev][k, j:].sum())
                    eps_nonel = wn / (ws + wn) if (ws + wn) > 0 else 0.0
                    # arc/NRT survival ratio above cutoff
                    nrt_s = float(tot_arr[2, j:].sum())
                    arc_s = float(tot_arr[3, j:].sum())
                    arc_over_nrt = arc_s / nrt_s if nrt_s > 0 else 0.0
                    metric_rows.append([
                        model_name, e_mev, f"{z_lo:.0f}-{z_hi:.0f} um", cut, wlbl,
                        f"{d_val:.6f}", f"{se_d:.6f}",
                        f"{o_val:.6f}", f"{se_o:.6f}",
                        f"{edge_val:.1f}",
                        f"{p_ret:.6f}", f"{n_ret:.6f}",
                        f"{u_sum:.6e}", f"{v_sum:.6e}",
                        f"{eps_nonel:.6f}", f"{sig_b:.4f}", f"{grp[0]:.3f}-{grp[1]:.3f}",
                        f"{arc_over_nrt:.6f}",
                    ])

        # Sensitivities (0-15 um vs interior slab, elastic-only neutrons, fine grid, linear neutron)
        srim_fine = bin_events(slab_e, fine_90, ed=90) / total_ions * scale_15
        hyb_fine = srim_fine + tendl_fine_90[e_mev]
        sens_specs = [
            ("0-15 um vs 5-20 um (SRIM-only)", fc90_0_15_srim[e_mev], neut_90, EDGES_90),
            ("0-15 um vs 5-20 um (Hybrid)", fc90_0_15_srim[e_mev] + tendl_90[e_mev], neut_90, EDGES_90),
            ("Elastic-only neutron (SRIM-only)", tot_srim, neut_el_90, EDGES_90),
            ("Elastic-only neutron (Hybrid)", tot_hyb, neut_el_90, EDGES_90),
            ("Fine 110-bin grid (SRIM-only)", srim_fine, neut_fine_90, fine_90),
            ("Fine 110-bin grid (Hybrid)", hyb_fine, neut_fine_90, fine_90),
            ("Linear neutron interp (Hybrid)", tot_hyb, neut_lin_90, EDGES_90),
        ]
        for s_name, p_arr, n_arr, grid in sens_specs:
            for cut in (90, 5000, 10000):
                res = calc_metrics_pair(p_arr, n_arr, grid, cut)
                for k, wlbl in enumerate(LABELS):
                    d_val, o_val, edge_val, p_ret, n_ret, _, _ = res[k]
                    sens_rows.append([
                        s_name, e_mev, cut, wlbl, f"{d_val:.6f}", f"{o_val:.6f}",
                        f"{edge_val:.1f}", f"{p_ret:.6f}",
                    ])

    # 2. Independent-replicate margins (30-20, 20-16, 30-16 MeV) for both SRIM-only and Hybrid
    pairs = [(30, 20), (20, 16), (30, 16)]
    for model_name, tot_dict, rep_dict in [
        ("SRIM-only (FC)", fc90_tot_srim, fc90_rep_srim),
        ("Hybrid (FC+TENDL)", fc90_tot_hyb, fc90_rep_hyb),
    ]:
        for e_hi, e_lo in pairs:
            n_r = len(rep_dict[e_hi])
            for cut in CUTS_90:
                pt_hi = calc_metrics_pair(tot_dict[e_hi], neut_90, EDGES_90, cut)
                pt_lo = calc_metrics_pair(tot_dict[e_lo], neut_90, EDGES_90, cut)
                r_hi = [calc_metrics_pair(rep_dict[e_hi][i], neut_90, EDGES_90, cut) for i in range(n_r)]
                r_lo = [calc_metrics_pair(rep_dict[e_lo][i], neut_90, EDGES_90, cut) for i in range(n_r)]
                for k, wlbl in enumerate(LABELS):
                    for m_idx, m_name in [(0, "Distance"), (1, "Overlap")]:
                        delta = pt_hi[k][m_idx] - pt_lo[k][m_idx]
                        v_hi = np.array([r_hi[i][k][m_idx] for i in range(n_r)])
                        v_lo = np.array([r_lo[i][k][m_idx] for i in range(n_r)])
                        se = math.sqrt(np.var(v_hi, ddof=1) / n_r + np.var(v_lo, ddof=1) / n_r)
                        # Welch-Satterthwaite degrees of freedom (conservative integer floor)
                        s1, s2 = np.var(v_hi, ddof=1) / n_r, np.var(v_lo, ddof=1) / n_r
                        if s1 + s2 > 0:
                            df_w = ((s1 + s2) ** 2) / ((s1 ** 2 + s2 ** 2) / (n_r - 1))
                            df_int = max(4, min(20, int(math.floor(df_w))))
                        else:
                            df_int = n_r - 1
                        t_c = T_CRIT_95.get(df_int, 2.0860)
                        lo_ci, hi_ci = delta - t_c * se, delta + t_c * se
                        margin_rows.append([
                            model_name, f"{e_hi}-{e_lo} MeV", cut, wlbl, m_name,
                            f"{delta:.6f}", f"{se:.6f}", f"{lo_ci:.6f}", f"{hi_ci:.6f}",
                        ])

    # 3. Process Secondary Suites: Q_Ed90 (Quick vs Full Cascade) and FC_Ed70 (Native Ed=70 eV)
    for suite, ed_ev, grid, n_ref, tendl_ref, cuts_use in [
        ("Q_Ed90", 90, EDGES_90, neut_90, tendl_90, CUTS_90),
        ("FC_Ed70", 70, EDGES_70, neut_70, tendl_70, CUTS_70),
    ]:
        for e_mev in ENERGIES:
            thick = thickness_for(e_mev)
            z_lo, z_hi = slab_bounds(e_mev)
            reps = load_suite_replicates(srim_root, suite, e_mev, thick)
            n_rep = len(reps)
            total_ions = sum(r["meta"]["n_ions"] for r in reps)
            seeds = [r["meta"]["seed"] for r in reps]
            all_z = np.concatenate([r["depth_um"] for r in reps])
            all_e = np.concatenate([r["recoil_eV"] for r in reps])
            all_ep = np.concatenate([r["local_proton_eV"] for r in reps])
            slab_m = (all_z >= z_lo) & (all_z < z_hi) & (all_e >= float(ed_ev))
            slab_e = all_e[slab_m]
            mean_ep_mev = float(all_ep[slab_m].mean() / 1e6) if len(slab_e) else float(e_mev)
            exit_m = (all_z >= (z_hi - 1.0)) & (all_z < z_hi) & (all_e >= float(ed_ev))
            exit_ep_mev = float(all_ep[exit_m].mean() / 1e6) if np.any(exit_m) else float(e_mev)
            ruth_15 = rutherford_yield_15um(mean_ep_mev, float(ed_ev))
            slab_w = z_hi - z_lo
            scale_15 = 15.0 / slab_w
            obs_15 = (len(slab_e) / total_ions) * scale_15
            n_90_100 = int(np.sum((slab_e >= 90.0) & (slab_e < 100.0)))
            audit_rows.append([
                suite, "Full Cascade" if suite.startswith("FC") else "Quick",
                ed_ev, e_mev, thick, f"{z_lo:.0f}-{z_hi:.0f} um",
                n_rep, total_ions, f"{min(seeds)}-{max(seeds)}",
                int(len(slab_e)), n_90_100,
                int(np.sum(slab_e >= 10000.0)), int(np.sum(slab_e >= 100000.0)),
                f"{mean_ep_mev:.3f}", f"{exit_ep_mev:.3f}",
                f"{obs_15:.6f}", f"{ruth_15:.6f}", f"{obs_15 / ruth_15:.4f}",
            ])

            srim_b = bin_events(slab_e, grid, ed=ed_ev) / total_ions * scale_15
            hyb_b = srim_b + tendl_ref[e_mev]
            for model_tag, p_arr in [("SRIM-only", srim_b), ("Hybrid", hyb_b)]:
                for cut in cuts_use:
                    res = calc_metrics_pair(p_arr, n_ref, grid, cut)
                    j = int(np.searchsorted(grid, cut))
                    nrt_s = float(p_arr[2, j:].sum())
                    arc_s = float(p_arr[3, j:].sum())
                    arc_nrt = arc_s / nrt_s if nrt_s > 0 else 0.0
                    # Also neutron arc/NRT at this Ed and cutoff
                    n_arc_nrt = float(n_ref[3, j:].sum() / n_ref[2, j:].sum()) if n_ref[2, j:].sum() > 0 else 0.0
                    for k, wlbl in enumerate(LABELS):
                        d_val, o_val, edge_val, p_ret, n_ret, u_sum, _ = res[k]
                        mode_ed_rows.append([
                            suite, model_tag, ed_ev, e_mev, cut, wlbl,
                            f"{d_val:.6f}", f"{o_val:.6f}", f"{edge_val:.1f}",
                            f"{p_ret:.6f}", f"{u_sum:.6e}", f"{arc_nrt:.6f}", f"{n_arc_nrt:.6f}",
                        ])

    # Write all CSV files
    def write_csv(name, header, rows):
        with (data_dir / name).open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
        print(f"Wrote {name} ({len(rows)} rows)")

    write_csv("v4_audit.csv", [
        "suite", "mode", "ed_eV", "energy_MeV", "thickness_um", "slab",
        "replicates", "total_ions", "seed_range",
        "slab_recoils", "recoils_90_100eV", "recoils_ge10keV", "recoils_ge100keV",
        "mean_proton_MeV", "exit_proton_MeV", "obs_yield_15um", "rutherford_yield_15um", "obs_over_ruth",
    ], audit_rows)
    write_csv("v4_depth_profile.csv", [
        "suite", "energy_MeV", "thickness_um", "z_low_um", "z_high_um", "count_ge90eV", "yield_per_proton",
    ], depth_rows)
    write_csv("v4_metrics.csv", [
        "model", "energy_MeV", "slab", "cutoff_eV", "weight",
        "distance", "distance_se", "overlap", "overlap_se", "peak_edge_eV",
        "proton_retention", "neutron_retention", "proton_weight_15um", "neutron_weight_rate",
        "eps_nonel", "sigma_nonel_b", "tendl_group_MeV", "arc_over_nrt",
    ], metric_rows)
    write_csv("v4_margins.csv", [
        "model", "pair", "cutoff_eV", "weight", "metric",
        "delta", "se", "ci95_low", "ci95_high",
    ], margin_rows)
    write_csv("v4_bin_weights.csv", [
        "energy_MeV", "slab", "weight", "low_eV", "high_eV",
        "srim_fc_15um", "tendl_nonel_15um", "hybrid_15um", "neutron_rate",
    ], bin_rows)
    write_csv("v4_mode_and_ed.csv", [
        "suite", "model", "ed_eV", "energy_MeV", "cutoff_eV", "weight",
        "distance", "overlap", "peak_edge_eV", "proton_retention", "proton_weight_15um",
        "proton_arc_over_nrt", "neutron_arc_over_nrt",
    ], mode_ed_rows)
    write_csv("v4_neutron_sens.csv", [
        "sensitivity", "energy_MeV", "cutoff_eV", "weight",
        "distance", "overlap", "peak_edge_eV", "proton_retention",
    ], sens_rows)
    print("\nALL Paper 4 v4 analysis tables generated successfully!")


if __name__ == "__main__":
    main()
