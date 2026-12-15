#!/usr/bin/env python3
"""
Independent, first-principles raw per-CCD Gaia DR4 EPOCH_ASTROMETRY refit &
blind 20–3,000 d scanning-law alias periodogram for our top 7 extragalactic/halo
exoplanet & substellar companion candidates + epoch photometry check for TYC 3039-527-1.
"""
import csv, json, math, os
import numpy as np
import pandas as pd
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parent.parent

EPOCH_DIR = str(REPO_ROOT / "data" / "epochs")
DEEP_JSON = str(REPO_ROOT / "data" / "deep_vet_top15.json")
OUT_JSON  = str(REPO_ROOT / "data" / "raw_ccd_vetting_results.json")

YEAR_NS = 365.25 * 86400.0 * 1e9
DAY_NS  = 86400.0 * 1e9

FILES = [
    ("LP 576-37", "Gaia-ASOI-02496", "1732989587058316800", "LP_576_37_ASOI02496_1732989587058316800_EPOCH_ASTROMETRY.csv"),
    ("LP 730-23", "Gaia-ASOI-04289", "3760531703472052352", "LP_730_23_ASOI04289_3760531703472052352_EPOCH_ASTROMETRY.csv"),
    ("LP 719-26", "Gaia-ASOI-03578", "2994823009799571584", "LP_719_26_ASOI03578_2994823009799571584_EPOCH_ASTROMETRY.csv"),
    ("G 17-27",   "Gaia-ASOI-04471", "4354390509300721536", "G_17_27_ASOI04471_4354390509300721536_EPOCH_ASTROMETRY.csv"),
    ("WT 697",    "Gaia-ASOI-06281", "6423042162885872768", "WT_697_ASOI06281_6423042162885872768_EPOCH_ASTROMETRY.csv"),
    ("LP 888-25", "Gaia-ASOI-00039", "5055723587443420928", "LP_888_25_ASOI00039_5055723587443420928_EPOCH_ASTROMETRY.csv"),
    ("G 165-38",  "Gaia-ASOI-06917", "1457928611430109440", "G_165_38_ASOI06917_1457928611430109440_EPOCH_ASTROMETRY.csv"),
]

def parse_arr(cell, cast=float):
    out = []
    for tok in cell.strip().strip("()").split(","):
        tok = tok.strip()
        if cast is bool:
            out.append(tok.lower() == "true")
        elif tok in ("", "NaN", "null", "None"):
            out.append(float("nan"))
        else:
            out.append(cast(tok))
    return out

def fnum(val):
    try:
        v = float(val)
        return v if math.isfinite(v) else None
    except Exception:
        return None

def load_epoch_astrometry(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    t_days, tau_yr, theta_deg, w_mas, sig_mas, f_plx, tr_ids = [], [], [], [], [], [], []
    n_transits = len(rows)
    n_multipeak = 0
    n_blended = 0
    for r in rows:
        bary = fnum(r.get("obs_time_bary_corr"))
        fw   = fnum(r.get("parallax_factor_al"))
        if bary is None or fw is None:
            continue
        mp = r.get("is_multipeak", "")
        if "true" in mp.lower():
            n_multipeak += 1
        bl = r.get("is_blended", "")
        if "true" in bl.lower():
            n_blended += 1
        t_ns  = parse_arr(r["obs_time_tcb"])
        theta = parse_arr(r["scan_pos_angle"])
        w     = parse_arr(r["centroid_pos_al"])
        e     = parse_arr(r["centroid_pos_error_al"])
        used  = parse_arr(r["used_by_agis_al"], bool)
        exc   = fnum(r.get("agis_source_excess_noise")) or 0.0
        for k in range(1, min(10, len(w))):
            if not used[k]:
                continue
            if not all(math.isfinite(x) for x in (w[k], e[k], theta[k], t_ns[k])):
                continue
            if abs(w[k]) > 1e5 or e[k] > 1e4 or e[k] <= 0:
                continue
            # Barycentric TCB days since J2017.5 (2017.5 = 7.5 yr from J2010.0)
            tau = (t_ns[k] + bary) / YEAR_NS - 7.5
            t_days.append(tau * 365.25)
            tau_yr.append(tau)
            theta_deg.append(theta[k])
            w_mas.append(w[k])
            sig_mas.append(math.hypot(e[k], exc))
            f_plx.append(fw)
            tr_ids.append(r["transit_id"])
    return {
        "n_transits": n_transits,
        "n_ccds": len(w_mas),
        "n_multipeak": n_multipeak,
        "n_blended": n_blended,
        "t_days": np.array(t_days),
        "tau_yr": np.array(tau_yr),
        "theta_rad": np.radians(np.array(theta_deg)),
        "w": np.array(w_mas),
        "sig": np.array(sig_mas),
        "f_plx": np.array(f_plx),
        "tr_ids": np.array(tr_ids),
    }

def wls_fit(X, y, sig):
    inv_s = 1.0 / sig
    Xw = X * inv_s[:, None]
    yw = y * inv_s
    beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    resid = y - X @ beta
    chi2 = float(np.sum((resid / sig) ** 2))
    return beta, resid, chi2

def kepler_XY(t_days, P, e, t_peri):
    """Solve Kepler's equation for elliptical rectangular coordinates X = cos(E)-e, Y = sqrt(1-e^2)*sin(E)."""
    M = 2.0 * np.pi * ((t_days - t_peri) / P)
    M = (M + np.pi) % (2.0 * np.pi) - np.pi
    E = M.copy()
    for _ in range(12):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    X = np.cos(E) - e
    Y = math.sqrt(max(1e-12, 1.0 - e * e)) * np.sin(E)
    return X, Y

def thiele_innes_a0(A, B, F, G):
    u = 0.5 * (A*A + B*B + F*F + G*G)
    v = A*G - B*F
    disc = max(0.0, u*u - v*v)
    return math.sqrt(u + math.sqrt(disc))

def solve_m2_mjup(a0_mas, plx_mas, P_days, M1_msun):
    P_yr = P_days / 365.25
    a0_au = a0_mas / plx_mas
    K = a0_au / (P_yr ** (2.0/3.0))
    m2 = K * (M1_msun ** (2.0/3.0))
    for _ in range(30):
        f = m2 - K * ((M1_msun + m2) ** (2.0/3.0))
        df = 1.0 - (2.0/3.0) * K * ((M1_msun + m2) ** (-1.0/3.0))
        m2 = max(1e-7, m2 - f/df)
    return m2 * 1047.565

def main():
    with open(DEEP_JSON) as f:
        dos = {d["cid"]: d for d in json.load(f)}

    # Also query t_periastron for all 7 targets from Gaia DR4 TAP so we can evaluate exact catalog Keplerian fit!
    import subprocess
    sids = ",".join(s for _, _, s, _ in FILES)
    out = subprocess.check_output([
        "curl", "-sSL", "https://gea.esac.esa.int/tap-server/tap/sync",
        "--data-urlencode", "REQUEST=doQuery",
        "--data-urlencode", "LANG=ADQL",
        "--data-urlencode", "FORMAT=json",
        "--data-urlencode", f"QUERY=SELECT source_id, period, eccentricity, t_periastron, a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({sids})"
    ], timeout=30).decode()
    orb_tab = json.loads(out)
    cols = [m["name"] for m in orb_tab["metadata"]]
    tp_map = {}
    for row in orb_tab["data"]:
        rec = dict(zip(cols, row))
        tp_map[str(rec["source_id"])] = rec

    all_res = []
    print("="*135)
    print("INDEPENDENT RAW PER-CCD GAIA DR4 EPOCH_ASTROMETRY REFIT & BLIND 20-3,000 d ALIAS PERIODOGRAM")
    print("="*135)

    for name, cid, sid, fname in FILES:
        d = load_epoch_astrometry(os.path.join(EPOCH_DIR, fname))
        info = dos[cid]
        aud = info["audit"]
        o0 = aud["orbits"][0]
        m0 = aud["masses"][0]
        P_cat = o0["P"]
        e_cat = o0["e"] or 0.0
        tp_cat = tp_map.get(sid, {}).get("t_periastron") or 0.0
        M1 = m0["m1_msun"]
        plx_bias = aud["kinematics"]["plx_bias"] or 0.0

        t = d["t_days"]
        tau = d["tau_yr"]
        sinp, cosp = np.sin(d["theta_rad"]), np.cos(d["theta_rad"])
        # Note: in Gaia DR4 epoch_astrometry: w = (da + pmra*tau)*sin(psi) + (dd + pmdec*tau)*cos(psi) + plx*f_plx
        X5 = np.column_stack([sinp, cosp, tau * sinp, tau * cosp, d["f_plx"]])
        beta5, res5, chi2_5 = wls_fit(X5, d["w"], d["sig"])
        N = d["n_ccds"]
        dof5 = N - 5
        ruwe5 = math.sqrt(chi2_5 / dof5)

        # 1. Scan-angle harmonic null (5p + cos2p, sin2p, cos3p, sin3p)
        X_scan = np.column_stack([X5, np.cos(2*d["theta_rad"]), np.sin(2*d["theta_rad"]), np.cos(3*d["theta_rad"]), np.sin(3*d["theta_rad"])])
        _, _, chi2_scan = wls_fit(X_scan, d["w"], d["sig"])
        dchi2_scan = chi2_5 - chi2_scan

        # 2. Exact catalog Keplerian (P_cat, e_cat, t_peri_cat) with linear (5p + A, B, F, G) refit!
        # In Thiele-Innes: d_alpha* = B*X + G*Y, d_delta = A*X + F*Y => AL = (B*X+G*Y)*sinp + (A*X+F*Y)*cosp
        Xk, Yk = kepler_XY(t, P_cat, e_cat, tp_cat)
        X_kep = np.column_stack([X5, Xk*cosp, Xk*sinp, Yk*cosp, Yk*sinp])
        beta_k, res_k, chi2_k = wls_fit(X_kep, d["w"], d["sig"])
        dchi2_cat = chi2_5 - chi2_k
        dbic_cat = dchi2_cat - 7 * math.log(N)  # 7 orbital params vs 5p
        A_fit, B_fit, F_fit, G_fit = beta_k[5:9]
        a0_fit = thiele_innes_a0(A_fit, B_fit, F_fit, G_fit)
        plx_refit_corr = beta_k[4] - plx_bias
        m2_refit = solve_m2_mjup(a0_fit, plx_refit_corr, P_cat, M1)
        red_chi2_k = chi2_k / (N - 12)

        # 3. BLIND 20–3,000 d periodogram (circular Thiele-Innes: exact 9-param linear WLS at 700 log-spaced periods!)
        P_grid = np.geomspace(20.0, 3000.0, 700)
        dchi2_grid = np.zeros_like(P_grid)
        # Pre-whiten by sigma for speed
        inv_s = 1.0 / d["sig"]
        yw = d["w"] * inv_s
        X5w = X5 * inv_s[:, None]
        for idx, P_tr in enumerate(P_grid):
            ang = 2.0 * np.pi * t / P_tr
            c_ang, s_ang = np.cos(ang), np.sin(ang)
            Xw = np.column_stack([X5w, (c_ang*cosp)*inv_s, (c_ang*sinp)*inv_s, (s_ang*cosp)*inv_s, (s_ang*sinp)*inv_s])
            b, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            r = yw - Xw @ b
            dchi2_grid[idx] = chi2_5 - float(np.dot(r, r))

        # Top peak & strongest non-local (outside ±20% of P_best and P_cat) peak!
        i_best = int(np.argmax(dchi2_grid))
        P_best = float(P_grid[i_best])
        dchi2_best = float(dchi2_grid[i_best])
        # Mask out ±25% around P_best (and also check harmonic P_best/2, 2*P_best separately)
        mask_other = (np.abs(np.log(P_grid / P_best)) > 0.25)
        i_2nd = int(np.argmax(np.where(mask_other, dchi2_grid, -1e9)))
        P_2nd = float(P_grid[i_2nd])
        dchi2_2nd = float(dchi2_grid[i_2nd])
        # Check max power in scan-law alias zones: 58-68d, 175-190d, 350-380d
        alias_mask = ((P_grid >= 58) & (P_grid <= 68)) | ((P_grid >= 175) & (P_grid <= 190)) | ((P_grid >= 350) & (P_grid <= 380))
        dchi2_alias_max = float(np.max(dchi2_grid[alias_mask]))
        P_alias_max = float(P_grid[alias_mask][int(np.argmax(dchi2_grid[alias_mask]))])

        # 4. Split-half consistency (evaluate catalog Keplerian orbit in first half vs second half of mission!)
        t_med = np.median(t)
        m1_mask = t < t_med
        m2_mask = t >= t_med
        # Fit 5p in each half vs 5p+fixed orbit shape (scaled amplitude) to test both halves!
        # Simpler & cleaner: check Δχ² when fitting catalog (P_cat, e_cat, tp_cat) on first half vs second half (only meaningful when P_cat < baseline/1.5)
        orb_sig_al = Xk * (A_fit * cosp + B_fit * sinp) + Yk * (F_fit * cosp + G_fit * sinp)
        # Measure matched-filter SNR of the orbital signal in first half vs second half after removing 5p!
        res5_h1 = d["w"][m1_mask] - X5[m1_mask] @ beta_k[:5]
        res5_h2 = d["w"][m2_mask] - X5[m2_mask] @ beta_k[:5]
        # Matched filter amp alpha = sum(res * model / sig^2) / sum(model^2 / sig^2)
        def mf_amp(res_h, mod_h, sig_h):
            w_h = 1.0 / (sig_h ** 2)
            denom = np.sum(w_h * mod_h * mod_h)
            if denom <= 0:
                return 0.0, 0.0
            a = np.sum(w_h * res_h * mod_h) / denom
            err = 1.0 / math.sqrt(denom)
            return float(a), float(a / err)
        amp_h1, snr_h1 = mf_amp(res5_h1, orb_sig_al[m1_mask], d["sig"][m1_mask])
        amp_h2, snr_h2 = mf_amp(res5_h2, orb_sig_al[m2_mask], d["sig"][m2_mask])

        # 5. Leave-one-year-out (LOYO) check on a0_fit
        yrs = np.floor(tau + 2017.5).astype(int)
        loyo_a0 = []
        for y_drop in np.unique(yrs):
            km = yrs != y_drop
            if np.sum(km) < 50:
                continue
            bk_y, _, _ = wls_fit(X_kep[km], d["w"][km], d["sig"][km])
            loyo_a0.append(thiele_innes_a0(*bk_y[5:9]))
        loyo_min, loyo_max = float(min(loyo_a0)), float(max(loyo_a0))

        # Verdict!
        near_1yr = (350 <= P_cat <= 380)
        p_match = abs(P_best - P_cat) / P_cat < 0.25 or (e_cat >= 0.65 and dchi2_cat > dchi2_best * 0.85)
        gap_ratio = dchi2_cat / max(1.0, dchi2_2nd)
        scan_ok = dchi2_cat > 2.5 * dchi2_scan
        if near_1yr:
            verdict = "FLAG-1YR-ALIAS-ZONE"
        elif dchi2_cat >= 40 and gap_ratio >= 1.3 and scan_ok and snr_h1 >= 2.5 and snr_h2 >= 2.5:
            verdict = "PASS-GOLD-RAW-CCD"
        elif dchi2_cat >= 30 and scan_ok and snr_h1 >= 2.0 and snr_h2 >= 2.0:
            verdict = "PASS-SILVER-RAW-CCD"
        else:
            verdict = "CAUTION-WEAK/ALIAS"

        baseline_d = float(np.max(t) - np.min(t))
        n_orbits = baseline_d / P_cat

        print(f"\n[{verdict}] {name:10s} ({cid}, DR4 {sid})")
        print(f"  Data: {d['n_transits']} transits, {N} valid AL CCDs, baseline={baseline_d:.0f}d ({n_orbits:.2f} orbits) | multipeak={d['n_multipeak']}, blended={d['n_blended']}")
        print(f"  5p Null: chi2={chi2_5:.1f} (dof={dof5}, red={chi2_5/dof5:.2f}) | Scan-angle 2ψ/3ψ Δχ²={dchi2_scan:.1f}")
        print(f"  Catalog Orbit (P={P_cat:.1f}d, e={e_cat:.2f}): Δχ²={dchi2_cat:.1f} (ΔBIC={dbic_cat:.1f}), red_χ²={red_chi2_k:.2f} | Refit a0={a0_fit:.3f} mas (cat={o0['a0_mas']}), M2={m2_refit:.2f} Mj")
        print(f"  Blind 20-3000d Scan: #1 P_best={P_best:.1f}d (Δχ²={dchi2_best:.1f}) | #2 P_2nd={P_2nd:.1f}d (Δχ²={dchi2_2nd:.1f}) | Max Alias ({P_alias_max:.0f}d): Δχ²={dchi2_alias_max:.1f}")
        print(f"  Split-Half Matched Filter: H1={amp_h1:.2f} ({snr_h1:.1f}σ), H2={amp_h2:.2f} ({snr_h2:.1f}σ) | LOYO a0 range: [{loyo_min:.3f}, {loyo_max:.3f}] mas")

        all_res.append({
            "name": name, "cid": cid, "source_id": sid, "verdict": verdict,
            "n_transits": d["n_transits"], "n_ccds": N, "baseline_d": round(baseline_d, 1), "n_orbits": round(n_orbits, 2),
            "n_multipeak": d["n_multipeak"], "n_blended": d["n_blended"],
            "chi2_5p": round(chi2_5, 1), "dchi2_scan_2psi3psi": round(dchi2_scan, 1),
            "P_cat": P_cat, "e_cat": e_cat, "dchi2_cat": round(dchi2_cat, 1), "dbic_cat": round(dbic_cat, 1),
            "red_chi2_kep": round(red_chi2_k, 3),
            "a0_refit_mas": round(a0_fit, 4), "a0_cat_mas": o0["a0_mas"], "m2_refit_mjup": round(m2_refit, 2),
            "P_blind_best": round(P_best, 1), "dchi2_blind_best": round(dchi2_best, 1),
            "P_blind_2nd": round(P_2nd, 1), "dchi2_blind_2nd": round(dchi2_2nd, 1),
            "P_alias_max": round(P_alias_max, 1), "dchi2_alias_max": round(dchi2_alias_max, 1),
            "split_h1_amp": round(amp_h1, 3), "split_h1_snr": round(snr_h1, 1),
            "split_h2_amp": round(amp_h2, 3), "split_h2_snr": round(snr_h2, 1),
            "loyo_a0_min": round(loyo_min, 4), "loyo_a0_max": round(loyo_max, 4),
            "P_grid": [round(float(x), 2) for x in P_grid[::2]],
            "dchi2_grid": [round(float(x), 2) for x in dchi2_grid[::2]],
        })

    with open(OUT_JSON, "w") as f:
        json.dump(all_res, f, indent=2)
    print(f"\nSaved raw-CCD vetting results to {OUT_JSON}")

    # Quick check of TYC 3039-527-1 (Gaia-RVOI-00044) EPOCH_PHOTOMETRY!
    print("\n=== CHECK TYC 3039-527-1 (Gaia-RVOI-00044, SB1 P=3.0d) GAIA DR4 EPOCH_PHOTOMETRY ===")
    ep_path = os.path.join(EPOCH_DIR, "TYC_3039_RVOI00044_1488224554820860288_EPOCH_PHOTOMETRY.csv")
    if os.path.exists(ep_path):
        df_ep = pd.read_csv(ep_path)
        print("  Cols:", list(df_ep.columns)[:12], "Rows:", len(df_ep))
        if "g_transit_mag" in df_ep.columns:
            gm = df_ep["g_transit_mag"].dropna()
            print(f"  G-band epochs: n={len(gm)}, median={gm.median():.4f}, std={gm.std():.4f}, ptp={gm.max()-gm.min():.4f} mag")
            # Check Lomb-Scargle power at P=3.0d and P=1.5d (ellipsoidal/EB!)
            t_ep = df_ep.loc[gm.index, "g_transit_time"].values
            y_ep = gm.values - gm.median()
            for p_chk in [3.005, 1.5025, 6.01]:
                ang = 2*np.pi*t_ep/p_chk
                X = np.column_stack([np.ones_like(ang), np.cos(ang), np.sin(ang)])
                b, _, _, _ = np.linalg.lstsq(X, y_ep, rcond=None)
                amp = math.hypot(b[1], b[2])
                print(f"    Harmonic check P={p_chk:.4f}d: semi-amp = {amp*1000:.2f} mmag")

if __name__ == "__main__":
    main()
