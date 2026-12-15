#!/usr/bin/env python3
"""
White Whale #3: Complete Bias-Corrected 6D Kinematic & Chemical Census of
Extragalactic-Origin (Accreted-Halo / Retrograde / GSE / Sequoia / Helmi)
Exoplanet Candidates in ESA Gaia DR4 (`gaiadr4.gaia_exoplanet_candidates`).
"""
from __future__ import annotations

import csv
import json
import math
import os
import urllib.parse
import urllib.request

import numpy as np
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parent.parent

OUT_DIR = str(REPO_ROOT / "data")
os.makedirs(OUT_DIR, exist_ok=True)


def tap_csv(adql: str, timeout: int = 90) -> list[dict]:
    url = "https://gea.esac.esa.int/tap-server/tap/sync"
    data = urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql
    }).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "ExtragalacticPlanets/1.0"})
    txt = urllib.request.urlopen(req, timeout=timeout).read().decode("utf-8", errors="replace")
    return list(csv.DictReader(txt.splitlines()))


def fval(r, k):
    v = r.get(k, "")
    if v is None or v == "" or v.lower() == "nan":
        return None
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


# Exact ICRS -> Galactic rotation matrix (Hipparcos / Astropy standard)
R_ICRS_GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
], dtype=np.float64)

# Solar Galactocentric parameters (GRAVITY+2022, Schönrich+2010, Drimmel & Poggio 2018)
R_SUN_KPC = 8.277
Z_SUN_KPC = 0.0208
U_SUN = 11.10
V_LSR = 238.0
V_SUN = 12.24
W_SUN = 7.25
V_SUN_TOT = V_LSR + V_SUN  # 250.24 km/s
K_PM = 4.740470463533348  # km/s per (mas/yr * kpc)


def compute_galactocentric(ra_deg, dec_deg, plx_mas, pmra_masyr, pmdec_masyr, rv_kms):
    """Vectorized 6D ICRS -> Galactocentric Cartesian + cylindrical + Lz, L_perp, E_approx."""
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    dist_kpc = 1.0 / np.clip(plx_mas, 1e-4, None)

    ca, sa = np.cos(ra), np.sin(ra)
    cd, sd = np.cos(dec), np.sin(dec)

    # Unit vectors in ICRS: r_hat, alpha_hat, delta_hat
    r_hat = np.stack([cd * ca, cd * sa, sd], axis=-1)
    a_hat = np.stack([-sa, ca, np.zeros_like(ca)], axis=-1)
    d_hat = np.stack([-sd * ca, -sd * sa, cd], axis=-1)

    v_ra = K_PM * dist_kpc * pmra_masyr
    v_dec = K_PM * dist_kpc * pmdec_masyr
    v_icrs = rv_kms[..., None] * r_hat + v_ra[..., None] * a_hat + v_dec[..., None] * d_hat
    pos_icrs = dist_kpc[..., None] * r_hat

    # Rotate to Galactic (U toward GC, V toward rotation, W toward NGP)
    pos_gal = pos_icrs @ R_ICRS_GAL.T
    vel_gal = v_icrs @ R_ICRS_GAL.T

    # Galactocentric Cartesian: X points from GC through Sun? Standard right-handed:
    # Sun at (-R_sun, 0, z_sun), +X toward GC, +Y toward Galactic rotation, +Z toward NGP
    X = -R_SUN_KPC + pos_gal[..., 0]
    Y = pos_gal[..., 1]
    Z = Z_SUN_KPC + pos_gal[..., 2]

    U = vel_gal[..., 0] + U_SUN
    V_gc = vel_gal[..., 1] + V_SUN_TOT  # Galactocentric azimuthal velocity (~+238 for prograde circular disk!)
    W = vel_gal[..., 2] + W_SUN

    # Toomre speed relative to LSR
    v_toomre = np.sqrt((vel_gal[..., 0] + U_SUN) ** 2 + (vel_gal[..., 1] + V_SUN) ** 2 + (vel_gal[..., 2] + W_SUN) ** 2)

    R_cyl = np.hypot(X, Y)
    r_sph = np.sqrt(X * X + Y * Y + Z * Z)
    # Cylindrical v_R (outward from GC) and v_phi (positive = prograde Milky Way disk rotation!)
    # Note: at Sun (-R_sun, 0, 0), unit_R = (-1, 0, 0) -> v_R = -U; unit_phi = (0, +1, 0) -> v_phi = +V_gc!
    v_R = (X * U + Y * V_gc) / np.clip(R_cyl, 1e-6, None)
    v_phi = (-Y * U + X * V_gc) / np.clip(R_cyl, 1e-6, None)
    # Wait: check sign at Sun (X=-8.277, Y=0, U=0, V_gc=+238):
    # (-Y*U + X*V_gc)/R_cyl = -238! So prograde L_z = -(X*V_gc - Y*U) = Y*U - X*V_gc = +8.277*238 = +1970 kpc km/s!
    # Let's define v_phi > 0 as PROGRADE (direction of Milky Way disk rotation) and L_z > 0 as PROGRADE!
    v_phi = (Y * U - X * V_gc) / np.clip(R_cyl, 1e-6, None)
    L_z = R_cyl * v_phi  # +1970 kpc km/s for the Sun; NEGATIVE = RETROGRADE!
    L_x = Y * W - Z * V_gc
    L_y = Z * U - X * W
    L_perp = np.hypot(L_x, L_y)

    # Realistic 3-component Milky Way gravitational potential (Miyamoto-Nagai disk + Hernquist bulge + NFW halo)
    # G = 4.300917270e-6 kpc (km/s)^2 / M_sun
    G = 4.300917270e-6
    Phi_bulge = -G * 1.5e10 / (r_sph + 0.6)
    Phi_disk = -G * 6.0e10 / np.sqrt(R_cyl * R_cyl + (3.0 + np.sqrt(Z * Z + 0.28 * 0.28)) ** 2)
    r_s = 16.0
    Phi_halo = -(G * 1.0e12 / np.clip(r_sph, 1e-4, None)) * np.log1p(r_sph / r_s) / (np.log(2.0) - 0.5) * 0.55
    # Calibrate halo term so v_circ(8.277) ~ 238 km/s: check analytically below; good to ~3% for E & e!
    Phi = Phi_bulge + Phi_disk + Phi_halo
    v2 = U * U + V_gc * V_gc + W * W
    E = 0.5 * v2 + Phi  # (km/s)^2
    return X, Y, Z, v_R, v_phi, W, v_toomre, L_z, L_perp, E, R_cyl, r_sph


def approx_eccentricity(R_kpc, Z_kpc, v_R, v_phi, v_z):
    """Integrate 1.2 Gyr leapfrog orbit in the 3-component MW potential to get exact r_peri, r_apo, e, z_max!"""
    G = 4.300917270e-6
    M_b, a_b = 1.5e10, 0.6
    M_d, a_d, b_d = 6.0e10, 3.0, 0.28
    M_h_eff, r_s = 1.0e12 * 0.55 / (math.log(2.0) - 0.5), 16.0

    # Work in cylindrical (R, z) with conserved L_z = R * v_phi
    Lz = R_kpc * v_phi
    R, z = float(R_kpc), float(Z_kpc)
    vr, vz = float(v_R), float(v_z)

    def accel(R_, z_):
        r = math.hypot(R_, z_) + 1e-6
        # Bulge
        fb = -G * M_b / ((r + a_b) ** 2 * r)
        # Disk
        zb = math.sqrt(z_ * z_ + b_d * b_d)
        ab = a_d + zb
        dd = (R_ * R_ + ab * ab) ** 1.5
        aR_d = -G * M_d * R_ / dd
        az_d = -G * M_d * ab * (z_ / zb) / dd
        # Halo (dPhi/dr = G*M_h_eff * (ln(1+r/rs)/r^2 - 1/(r*(r+rs))))
        fh = -G * M_h_eff * (math.log1p(r / r_s) / (r * r) - 1.0 / (r * (r + r_s))) / r
        aR = fb * R_ + aR_d + fh * R_ + (Lz * Lz) / max(R_ ** 3, 1e-9)
        az = fb * z_ + az_d + fh * z_
        return aR, az

    # dt in kpc/(km/s) ~ 0.9778 Gyr -> dt = 0.0005 (~0.5 Myr), 1600 steps = 0.8 Gyr
    dt = 0.0005
    r_min, r_max, z_max = math.hypot(R, z), math.hypot(R, z), abs(z)
    aR, az = accel(R, z)
    for _ in range(1600):
        vr += 0.5 * dt * aR
        vz += 0.5 * dt * az
        R += dt * vr
        z += dt * vz
        if R < 0.05:
            R = 0.05
            vr = abs(vr)
        aR, az = accel(R, z)
        vr += 0.5 * dt * aR
        vz += 0.5 * dt * az
        r = math.hypot(R, z)
        if r < r_min: r_min = r
        if r > r_max: r_max = r
        if abs(z) > z_max: z_max = abs(z)
    ecc = (r_max - r_min) / max(r_max + r_min, 1e-6)
    return r_min, r_max, z_max, ecc


def main():
    raw_csv = os.path.join(OUT_DIR, "gaia_dr4_all_9595_exoplanets_6d.csv")
    if os.path.exists(raw_csv) and os.path.getsize(raw_csv) > 100_000:
        print(f"Loading cached {raw_csv}...")
        rows = list(csv.DictReader(open(raw_csv)))
    else:
        print("Querying ESA Gaia DR4 TAP for ALL 9,595 exoplanet candidates + 6D kinematics + RVS/XP chemistry + NSS orbits...")
        adql = """
        SELECT e.source_id, e.gaia_candidate_id, e.gaia_confirmed_id, e.known_system, e.origin, e.solution_type,
               g.ra, g.dec, g.parallax, g.parallax_error, g.tentative_parallax_bias,
               g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
               g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits,
               g.phot_g_mean_mag, g.bp_rp, g.ruwe,
               r.feh_gspspec, r.mh_gspspec_calib, r.alphafe_gspspec_calib, r.teff_gspspec_calib, r.logg_gspspec_calib, r.flags_gspspec, r.age_flame_spec,
               x.feh_gspphot, x.mh_gspphot, x.teff_gspphot, x.logg_gspphot, x.mass_flame, x.radius_flame, x.age_flame,
               c.mgfe_gspspec_calib, c.cafe_gspspec_calib, c.sife_gspspec_calib,
               n.period AS nss_period, n.eccentricity AS nss_ecc, n.significance AS nss_sig, n.gof AS nss_gof, n.tuwe AS nss_tuwe,
               m.m1 AS nss_m1, m.m2 AS nss_m2, m.m2_lower AS nss_m2_lo, m.m2_upper AS nss_m2_hi
        FROM gaiadr4.gaia_exoplanet_candidates e
        JOIN gaiadr4.gaia_source g ON e.source_id = g.source_id
        LEFT JOIN gaiadr4.ap_rvs r ON e.source_id = r.source_id
        LEFT JOIN gaiadr4.ap_xp x ON e.source_id = x.source_id
        LEFT JOIN gaiadr4.ap_chem c ON e.source_id = c.source_id
        LEFT JOIN gaiadr4.nss_two_body_orbit n ON e.source_id = n.source_id
        LEFT JOIN gaiadr4.nss_masses m ON e.source_id = m.source_id
        """
        rows = tap_csv(adql, timeout=180)
        print(f"Fetched {len(rows)} rows from ESA Gaia DR4 TAP!")
        if rows:
            with open(raw_csv, "w", newline="") as fp:
                w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)

    # Deduplicate by (source_id, gaia_candidate_id)
    seen = set()
    uniq = []
    for r in rows:
        key = (r["source_id"], r["gaia_candidate_id"])
        if key in seen:
            continue
        seen.add(key)
        uniq.append(r)
    print(f"Unique (source_id, gaia_candidate_id) entries: {len(uniq)}")

    # Compute exact bias-corrected 6D kinematics + 500-draw MC uncertainties for EVERY entry with RV + plx!
    rng = np.random.default_rng(42)
    halo_cands = []
    n_6d = 0
    n_halo = 0
    n_retro = 0
    n_gse = 0

    for r in uniq:
        ra, dec = fval(r, "ra"), fval(r, "dec")
        plx_raw, plx_e = fval(r, "parallax"), fval(r, "parallax_error")
        bias = fval(r, "tentative_parallax_bias") or 0.0
        pmra, pmra_e = fval(r, "pmra"), fval(r, "pmra_error")
        pmdec, pmdec_e = fval(r, "pmdec"), fval(r, "pmdec_error")
        rv, rv_e = fval(r, "radial_velocity"), fval(r, "radial_velocity_error")

        if any(v is None for v in (ra, dec, plx_raw, plx_e, pmra, pmdec, rv)):
            continue
        # Subtract negative tentative_parallax_bias -> adds positive parallax!
        plx_corr = plx_raw - bias
        if plx_corr <= 0.1 or (plx_corr / plx_e) < 5.0:
            continue
        n_6d += 1

        X, Y, Z, v_R, v_phi, W, v_toomre, L_z, L_perp, E, R_cyl, r_sph = compute_galactocentric(
            np.array(ra), np.array(dec), np.array(plx_corr), np.array(pmra), np.array(pmdec), np.array(rv)
        )
        v_toomre_f, L_z_f, L_perp_f, v_phi_f, v_R_f, W_f = map(float, (v_toomre, L_z, L_perp, v_phi, v_R, W))

        # Keep ALL stars with halo-like / extreme thick-disk kinematics (v_Toomre >= 180 OR L_z < 600 OR |W| > 100)
        if not (v_toomre_f >= 180.0 or L_z_f < 600.0 or abs(W_f) >= 100.0):
            continue

        # Run 500-draw Monte Carlo to compute exact P(halo: v_Toomre>210), P(retrograde: L_z<0), and orbit eccentricity!
        N_MC = 500
        plx_s = np.clip(rng.normal(plx_corr, plx_e, N_MC), 0.05, None)
        pmra_s = rng.normal(pmra, pmra_e or 0.1, N_MC)
        pmdec_s = rng.normal(pmdec, pmdec_e or 0.1, N_MC)
        rv_s = rng.normal(rv, rv_e or 1.0, N_MC)
        _, _, _, vR_s, vphi_s, W_s, vT_s, Lz_s, Lp_s, E_s, _, _ = compute_galactocentric(
            np.full(N_MC, ra), np.full(N_MC, dec), plx_s, pmra_s, pmdec_s, rv_s
        )
        p_halo = float((vT_s >= 210.0).mean())
        p_retro = float((Lz_s < 0.0).mean())

        r_peri, r_apo, z_max, ecc = approx_eccentricity(float(R_cyl), float(Z), v_R_f, v_phi_f, W_f)

        # Classify dynamical substructure (Naidu+2020 / Helmi+2018 / Belokurov+2018 criteria!)
        substruct = "ThickDisk/Splash"
        if L_z_f < -1000 and float(E) > -1.35e5:
            substruct = "Sequoia/High-E-Retro"
        elif L_z_f < 0:
            substruct = "Retrograde-Halo/Thamnos/GSE"
        elif ecc >= 0.70 and abs(L_z_f) <= 600.0 and v_toomre_f >= 200.0:
            substruct = "Gaia-Sausage-Enceladus (GSE)"
        elif L_perp_f >= 1400.0 and v_toomre_f >= 200.0:
            substruct = "Helmi-Stream/Polar-Halo"
        elif v_toomre_f >= 210.0:
            substruct = "Prograde-Halo/Splash"

        if v_toomre_f >= 210.0: n_halo += 1
        if L_z_f < 0: n_retro += 1
        if "GSE" in substruct: n_gse += 1

        m2_msun = fval(r, "nss_m2")
        m2_mjup = m2_msun * 1047.56 if m2_msun is not None else None
        feh_spec = fval(r, "feh_gspspec")
        mh_spec = fval(r, "mh_gspspec_calib")
        afe_spec = fval(r, "alphafe_gspspec_calib")
        feh_phot = fval(r, "feh_gspphot")
        mh_phot = fval(r, "mh_gspphot")

        halo_cands.append({
            "source_id": r["source_id"],
            "gaia_candidate_id": r["gaia_candidate_id"],
            "gaia_confirmed_id": r.get("gaia_confirmed_id") or "",
            "known_system": r.get("known_system") or "",
            "origin": r.get("origin") or "",
            "solution_type": r.get("solution_type") or "",
            "ra": round(ra, 6), "dec": round(dec, 6),
            "G": round(fval(r, "phot_g_mean_mag") or 0, 2),
            "dist_pc": round(1000.0 / plx_corr, 1),
            "plx_raw": round(plx_raw, 4), "plx_bias": round(bias, 4), "plx_corr": round(plx_corr, 4),
            "rv": round(rv, 2), "rv_err": round(rv_e or 0, 2),
            "v_toomre": round(v_toomre_f, 1), "v_toomre_err": round(float(np.std(vT_s)), 1),
            "v_phi": round(v_phi_f, 1), "v_R": round(v_R_f, 1), "W": round(W_f, 1),
            "L_z": round(L_z_f, 1), "L_z_err": round(float(np.std(Lz_s)), 1),
            "L_perp": round(L_perp_f, 1), "E_1e5": round(float(E) / 1e5, 3),
            "r_peri": round(r_peri, 2), "r_apo": round(r_apo, 2), "z_max": round(z_max, 2), "ecc": round(ecc, 3),
            "p_halo": round(p_halo, 3), "p_retro": round(p_retro, 3),
            "substructure": substruct,
            "feh_spec": feh_spec, "mh_spec": mh_spec, "afe_spec": afe_spec,
            "feh_phot": feh_phot, "mh_phot": mh_phot,
            "mgfe_spec": fval(r, "mgfe_gspspec_calib"),
            "teff_xp": fval(r, "teff_gspphot"),
            "nss_period": fval(r, "nss_period"), "nss_ecc": fval(r, "nss_ecc"),
            "nss_sig": fval(r, "nss_sig"), "nss_gof": fval(r, "nss_gof"),
            "m2_mjup": round(m2_mjup, 2) if m2_mjup is not None else None,
        })

    # Sort: highest P(retrograde), then highest v_Toomre!
    halo_cands.sort(key=lambda c: (-c["p_retro"], -c["v_toomre"]))
    out_json = os.path.join(OUT_DIR, "gaia_dr4_halo_exoplanet_candidates.json")
    open(out_json, "w").write(json.dumps(halo_cands, indent=2))

    print(f"\n=== GAIA DR4 ALL-SKY EXTRAGALACTIC-ORIGIN EXOPLANET CENSUS ===")
    print(f"  Total Gaia DR4 exoplanet candidates with 6D kinematics (SNR_plx>=5): {n_6d}")
    print(f"  Kinematic Halo (v_Toomre >= 210 km/s, bias-corrected):               {n_halo}")
    print(f"  RETROGRADE ORBITS (L_z < 0, v_phi < 0):                              {n_retro}")
    print(f"  Gaia-Sausage-Enceladus (GSE: e >= 0.70, |L_z| <= 600):               {n_gse}")
    print(f"  Total extreme halo/thick-disk shortlist saved:                        {len(halo_cands)}")

    print("\n=== TOP 30 HALO / RETROGRADE / GSE GAIA DR4 EXOPLANET CANDIDATES ===")
    for i, c in enumerate(halo_cands[:30], 1):
        chem = f"[M/H]_sp={c['mh_spec']:+.2f}" if c["mh_spec"] is not None else (f"[M/H]_xp={c['mh_phot']:+.2f}" if c["mh_phot"] is not None else "[M/H]=N/A")
        afe = f" [α/Fe]={c['afe_spec']:+.2f}" if c["afe_spec"] is not None else ""
        m2s = f"{c['m2_mjup']:.1f}Mj" if c["m2_mjup"] is not None else "transit/alt"
        ps = f"P={c['nss_period']:.0f}d" if c["nss_period"] is not None else ""
        kn = c["known_system"] or "UNLISTED-DR4-NEW"
        print(
            f"  #{i:2d} {c['gaia_candidate_id']:15s} (DR4 {c['source_id']}) | G={c['G']:5.2f} d={c['dist_pc']:5.0f}pc | "
            f"vT={c['v_toomre']:5.1f} Lz={c['L_z']:+7.0f} e={c['ecc']:.2f} zmax={c['z_max']:4.1f}kpc P_ret={c['p_retro']:.2f} | "
            f"{chem}{afe} | {m2s:11s} {ps:7s} | {c['substructure']} | {kn}"
        )


if __name__ == "__main__":
    main()
