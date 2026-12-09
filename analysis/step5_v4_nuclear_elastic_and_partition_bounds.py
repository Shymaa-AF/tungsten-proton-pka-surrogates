"""
===============================================================================
SCRIPT: step5_v4_nuclear_elastic_and_partition_bounds.py
===============================================================================
Quantitative bounding checks addressing nuclear elastic scattering (MT 2),
high-energy (>= 100 keV) SRIM tail sparsity vs. analytical TENDL-2023p share,
incident-energy group slowing-down width, and non-W (Re, Ta, Hf) Robinson-
Lindhard damage-partition accuracy in Paper 4 (v4).

Outputs:
  data/v4_nuclear_bounds.csv
===============================================================================
"""
import csv
import math
import tarfile
from pathlib import Path
import numpy as np

from step2_damage_weights_and_energy_bins import rebin, LABELS
import step3_v4_thinfoil_hybrid as s3


def robinson_lindhard_td(e_ev: float, z1: float, m1: float, z2: float = 74.0, m2: float = 183.84) -> float:
    """Binary Robinson-Lindhard nuclear damage energy T_d(E) for ion (Z1, M1) in target (Z2, M2)."""
    ze = z1 ** (2.0 / 3.0) + z2 ** (2.0 / 3.0)
    e_l = 30.724 * z1 * z2 * math.sqrt(ze) * (m1 + m2) / m2
    k_l = (
        0.0793
        * (z1 ** (2.0 / 3.0))
        * math.sqrt(z2)
        * ((m1 + m2) ** 1.5)
        / ((ze ** 0.75) * (m1 ** 1.5) * math.sqrt(m2))
    )
    eps = e_ev / e_l
    g = 3.4008 * (eps ** (1.0 / 6.0)) + 0.40244 * (eps ** 0.75) + eps
    return e_ev / (1.0 + k_l * g)


def metric_d_o(p_vec: np.ndarray, q_vec: np.ndarray, idx_lo: int):
    p = p_vec[idx_lo:]
    q = q_vec[idx_lo:]
    p = p / p.sum()
    q = q / q.sum()
    d = float(np.max(np.abs(np.cumsum(p - q))))
    o = float(np.sum(np.minimum(p, q)))
    return d, o


def main():
    v4_root = Path(__file__).resolve().parent.parent
    data_dir = v4_root / "data"
    srim_root = Path(r"C:\01Studies_2_12_2026\paper4\03_SRIM_Simulations_v4")
    tar_path = Path(r"C:\01Studies_2_12_2026\paper4\04_Neutron_and_TENDL_Data\TENDL2023p-pka.tar.bz2")

    # Load DEMO W neutron reference
    neut_raw = np.loadtxt(data_dir / "neutron_v2_W_bins.csv", delimiter=",", skiprows=1)[:, :3]
    neut_raw[:, :2] *= 1e6
    demo_ref = rebin(neut_raw, s3.EDGES_90, "log", ed=90)

    # Parse TENDL-2023p MT 2 (W184 optical elastic) and natural-W non-elastic (27 channels)
    mt_matrices = {}
    mt2_w184 = None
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
                mt2_w184 = np.zeros((len(inc_edges) - 1, len(rec_edges) - 1), dtype=float)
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
                        if active_mt == 2 and iso == "W184":
                            mt2_w184[ig, jg] += xs

    nonel_mat = sum(mt_matrices[m] for m in mt_matrices if m not in s3.EXCLUDED_MT)

    # Load FC_Ed90 pooled SRIM yields + slab proton energy ranges + >=100 keV counts
    srim_pooled = {}
    srim_100k = {}
    slab_e_stats = {}
    for e in [3, 16, 20, 30]:
        th = s3.thickness_for(e)
        lo, hi = s3.slab_bounds(e)
        reps = s3.load_suite_replicates(srim_root, "FC_Ed90", e, th)
        scale = 15.0 / (hi - lo)
        tot_ions = sum(r["meta"]["n_ions"] for r in reps)
        w_sum = np.zeros((4, len(s3.EDGES_90) - 1))
        cnt_100k = 0
        e_list = []
        for r in reps:
            mask = (r["depth_um"] >= lo) & (r["depth_um"] < hi) & (r["recoil_eV"] >= 90.0)
            ev = r["recoil_eV"][mask]
            e_list.append(r["local_proton_eV"][mask] / 1e6)
            cnt_100k += int(np.sum(ev >= 100000.0))
            w_sum += s3.bin_events(ev, s3.EDGES_90, ed=90)
        all_e = np.concatenate(e_list)
        srim_pooled[e] = w_sum * (scale / tot_ions)
        srim_100k[e] = (cnt_100k, len(reps))
        slab_e_stats[e] = (float(np.percentile(all_e, 2)), float(np.mean(all_e)), float(np.percentile(all_e, 98)))

    i10k = int(np.where(s3.EDGES_90 == 10000)[0][0])
    i100k = int(np.where(s3.EDGES_90 == 100000)[0][0])
    cal_2pi = 2.0 * math.pi  # verified at 3 MeV W184: Ruth/MT2 = 6.2906 vs 2*pi = 6.2832 (0.12%)

    out_rows = []
    for e in [16, 20, 30]:
        ig = int(np.argmin(np.abs(inc_edges[1:] - e)))
        nonel_b, _, _ = s3.tendl_binned_yield(inc_edges, rec_edges, nonel_mat, e, s3.EDGES_90, ed=90)
        mt2_cal = rebin(
            np.column_stack([rec_edges[:-1] * 1e6, rec_edges[1:] * 1e6, mt2_w184[ig] * cal_2pi * s3.BARN_TO_YIELD_15UM]),
            s3.EDGES_90,
            "log",
            ed=90,
        )
        nonel_prev = rebin(
            np.column_stack([rec_edges[:-1] * 1e6, rec_edges[1:] * 1e6, nonel_mat[ig - 1] * s3.BARN_TO_YIELD_15UM]),
            s3.EDGES_90,
            "log",
            ed=90,
        )

        hyb_base = srim_pooled[e] + nonel_b
        s_opt = srim_pooled[e].copy()
        s_opt[:, i10k:] = mt2_cal[:, i10k:]
        hyb_opt = s_opt + nonel_b

        s_up = srim_pooled[e].copy()
        s_up[:, i10k:] = np.maximum(srim_pooled[e][:, i10k:], mt2_cal[:, i10k:])
        hyb_up = s_up + nonel_b

        hyb_prev = srim_pooled[e] + nonel_prev

        for model_name, arr in [
            ("Hybrid_Baseline", hyb_base),
            ("Hybrid_OptMT2_Replaced_ge10keV", hyb_opt),
            ("Hybrid_UpperFresnel_MT2_ge10keV", hyb_up),
            ("Hybrid_LowerAdjacentGroup_Shift", hyb_prev),
        ]:
            for cut_ev, ilo in [(90, 0), (10000, i10k)]:
                for wi, wlbl in [(2, "NRT"), (3, "arc")]:
                    d_val, o_val = metric_d_o(arr[wi], demo_ref[wi], ilo)
                    out_rows.append([
                        model_name, e, cut_ev, wlbl, f"{d_val:.6f}", f"{o_val:.6f}",
                    ])

    out_csv = data_dir / "v4_nuclear_bounds.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "energy_MeV", "cutoff_eV", "weight", "distance", "overlap"])
        w.writerows(out_rows)
    print(f"Wrote {out_csv} ({len(out_rows)} rows)")

    # Print quick verification summary
    for e in [16, 20, 30]:
        elo, em, ehi = slab_e_stats[e]
        cnt, nrep = srim_100k[e]
        print(f"  {e} MeV: slab [{elo:.2f}, {ehi:.2f}] MeV (mean {em:.2f}) | SRIM >=100keV = {cnt} ({cnt/nrep:.1f}/rep)")
    for nm, z1r, m1r in [("Re-184", 75, 184.0), ("Ta-181", 73, 181.0), ("Hf-178", 72, 178.0)]:
        max_d = max(
            abs(100.0 * (robinson_lindhard_td(ev, z1r, m1r) - robinson_lindhard_td(ev, 74, 183.84)) / robinson_lindhard_td(ev, 74, 183.84))
            for ev in [1e3, 1e4, 5e4, 1e5, 2e5, 5e5, 1e6]
        )
        print(f"  Partition {nm} in W vs W self-recoil: max |dTd/Td| = {max_d:.2f}%")


if __name__ == "__main__":
    main()
