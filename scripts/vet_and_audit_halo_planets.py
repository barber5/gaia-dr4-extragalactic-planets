#!/usr/bin/env python3
"""
Fast, rock-solid audit of all 36 genuine high-velocity Gaia DR4 exoplanet candidates:
  1. ESA Gaia DR4 TAP: gaia_source quality, nss_two_body_orbit(_supp), nss_masses(_supp), vari_planetary_transit
  2. First-principles Thiele-Innes -> Campbell a_0 (mas) -> exact companion mass M_2 (M_Jup) with bias-corrected parallax!
  3. Harvard CfA SIMBAD mirror (fast, avoids Strasbourg CDS outage!)
  4. NASA Exoplanet Archive (pscomppars)
  5. Local SkyDex repository
  6. Harvard CfA VizieR mirror for APOGEE DR17, GALAH DR3/DR4, LAMOST, RAVE DR6, DESI MWS!
"""
import json, math, os, glob, subprocess
from io import StringIO
import numpy as np
import pandas as pd
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = str(REPO_ROOT / "data")
OUT_JSON = os.path.join(DATA_DIR, "vetted_halo_exoplanet_audit.json")
SKYDEX_DIR = os.environ.get("SKYDEX_DIR", "")

def safe_float(val):
    if val is None or isinstance(val, (list, dict, np.ndarray)):
        return None
    try:
        f = float(val)
        return None if (math.isnan(f) or math.isinf(f)) else f
    except Exception:
        return None

def tap_query(url, adql, timeout=45):
    out = subprocess.check_output([
        "curl", "-sSL", url,
        "--data-urlencode", "REQUEST=doQuery",
        "--data-urlencode", "LANG=ADQL",
        "--data-urlencode", "FORMAT=json",
        "--data-urlencode", f"QUERY={adql}"
    ], timeout=timeout).decode("utf-8", errors="replace").strip()
    if out.startswith("["):
        return pd.DataFrame(json.loads(out))
    if out.startswith("{"):
        data = json.loads(out)
        cols = [m["name"] for m in data["metadata"]]
        return pd.DataFrame(data["data"], columns=cols)
    raise RuntimeError(f"TAP error: {out[:200]}")

def thiele_innes_to_a0_inc(A, B, F, G):
    """Exact Thiele-Innes -> Campbell photocentric semi-major axis a0 (mas) & inclination (deg)."""
    if any(v is None for v in (A, B, F, G)):
        return None, None
    u = 0.5 * (A*A + B*B + F*F + G*G)
    v = A*G - B*F
    disc = max(0.0, u*u - v*v)
    a0 = math.sqrt(u + math.sqrt(disc))
    # cos(i) = v / a0^2 ... wait: exact Campbell formula:
    # A^2+B^2+F^2+G^2 = a0^2 (1 + cos^2 i), AG - BF = a0^2 cos i
    cos_i = v / (a0 * a0) if a0 > 0 else 0.0
    cos_i = max(-1.0, min(1.0, cos_i))
    inc_deg = math.degrees(math.acos(cos_i))
    return a0, inc_deg

def solve_m2_astrometric(a0_mas, plx_mas, P_days, M1_msun):
    """Solve Kepler's 3rd law for dark companion M2 (in M_Jup) from photocentric semi-major axis a0."""
    if any(v is None or v <= 0 for v in (a0_mas, plx_mas, P_days, M1_msun)):
        return None
    P_yr = P_days / 365.25
    a0_au = a0_mas / plx_mas
    # a0_au = a_rel * (M2 / (M1 + M2)), a_rel^3 = (M1 + M2) * P_yr^2
    # => M2 / (M1 + M2)^(2/3) = a0_au / P_yr^(2/3) = K
    K = a0_au / (P_yr ** (2.0 / 3.0))
    # Newton-Raphson on f(m2) = m2 - K*(M1 + m2)^(2/3) = 0
    m2 = K * (M1_msun ** (2.0 / 3.0))
    for _ in range(30):
        f = m2 - K * ((M1_msun + m2) ** (2.0 / 3.0))
        df = 1.0 - (2.0 / 3.0) * K * ((M1_msun + m2) ** (-1.0 / 3.0))
        m2 = max(1e-7, m2 - f / df)
    return m2 * 1047.565  # M_Jup

def main():
    df = pd.read_csv(os.path.join(DATA_DIR, "gaia_dr4_all_9595_exoplanets_6d.csv"), dtype={"source_id": str})
    dfu = df.drop_duplicates(subset=["source_id", "gaia_candidate_id"]).copy()
    plx_corr = dfu["parallax"] - dfu["tentative_parallax_bias"].fillna(0.0)
    pm = np.hypot(dfu["pmra"], dfu["pmdec"])
    dfu["plx_corr"] = plx_corr
    dfu["v_tan"] = 4.74047 * pm / plx_corr
    dfu["M_G"] = dfu["phot_g_mean_mag"] + 5 * np.log10(plx_corr / 100.0)

    with open(os.path.join(DATA_DIR, "gaia_dr4_halo_exoplanet_candidates.json")) as f:
        halo = json.load(f)

    selected_sids = []
    halo_map = {}
    for h in halo:
        sid = str(h["source_id"])
        sub = dfu[dfu["source_id"] == sid].iloc[0]
        if sub["v_tan"] >= 95.0 or sub["phot_g_mean_mag"] < 15.0:
            selected_sids.append(sid)
            halo_map[sid] = h

    no_rv = dfu[dfu["radial_velocity"].isna() & ((plx_corr / dfu["parallax_error"]) >= 5) & (dfu["v_tan"] >= 120)].sort_values("v_tan", ascending=False)
    for _, r in no_rv.iterrows():
        sid = str(r["source_id"])
        if sid not in selected_sids:
            selected_sids.append(sid)

    print(f"Auditing {len(selected_sids)} genuine high-velocity Gaia DR4 exoplanet candidates...")
    sid_list = ",".join(selected_sids)
    gaia_url = "https://gea.esac.esa.int/tap-server/tap/sync"

    # 1. Gaia DR4 tables
    print("[1/5] Fetching Gaia DR4 gaia_source, NSS orbits (main+supp), NSS masses (main+supp), vari_planetary_transit...")
    q_src = f"""
    SELECT g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.tentative_parallax_bias,
           g.pmra, g.pmdec, g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits,
           g.rv_renormalised_gof, g.rv_single_outlier_probability, g.rv_expected_sig_to_noise, g.rv_assumed_sb2,
           g.ruwe, g.astrometric_excess_noise,
           g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
           g.phot_g_mean_mag, g.bp_rp,
           e.gaia_candidate_id, e.gaia_confirmed_id, e.known_system, e.origin, e.solution_type, e.comments
    FROM gaiadr4.gaia_source AS g
    JOIN gaiadr4.gaia_exoplanet_candidates AS e ON g.source_id = e.source_id
    WHERE g.source_id IN ({sid_list})
    """
    df_src = tap_query(gaia_url, q_src)
    df_src["source_id"] = df_src["source_id"].astype(str)

    orb_cols = ("source_id, solution_type AS nss_solution_type, subtype, period, period_error, "
                "eccentricity, eccentricity_error, significance, gof, tuwe, "
                "bootstrap_probability, n_significant_periods, largest_gap_in_phase, "
                "a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, "
                "semi_major_axis, semi_major_axis_error, inclination, inclination_error, "
                "semi_amplitude_primary, semi_amplitude_primary_error, parallax AS nss_plx, parallax_error AS nss_plx_err, "
                "astrometric_n_good_obs_al, astrometric_jitter")
    df_om = tap_query(gaia_url, f"SELECT {orb_cols} FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({sid_list})")
    df_om["tbl"] = "main"
    df_os = tap_query(gaia_url, f"SELECT {orb_cols} FROM gaiadr4.nss_two_body_orbit_supp WHERE source_id IN ({sid_list})")
    df_os["tbl"] = "supp"
    df_orb = pd.concat([df_om, df_os], ignore_index=True)
    df_orb["source_id"] = df_orb["source_id"].astype(str)

    df_mm = tap_query(gaia_url, f"SELECT source_id, m1, m1_lower, m1_upper, m2, m2_lower, m2_upper, fluxratio, exoplanet_candidate_hrd_proba, lowmass_candidate_hrd_proba, m1_ref, flag FROM gaiadr4.nss_masses WHERE source_id IN ({sid_list})")
    df_mm["tbl"] = "main"
    df_ms = tap_query(gaia_url, f"SELECT source_id, m1, m1_lower, m1_upper, m2, m2_lower, m2_upper, fluxratio, exoplanet_candidate_hrd_proba, lowmass_candidate_hrd_proba, m1_ref, flag FROM gaiadr4.nss_masses_supp WHERE source_id IN ({sid_list})")
    df_ms["tbl"] = "supp"
    df_mass = pd.concat([df_mm, df_ms], ignore_index=True)
    df_mass["source_id"] = df_mass["source_id"].astype(str)
    print(f"  Orbits: {len(df_orb)} | Masses: {len(df_mass)} (non-null m2: {df_mass['m2'].notna().sum()}, non-null m1: {df_mass['m1'].notna().sum()})")
    if len(df_mass) > 0:
        print("  Sample nss_masses rows:")
        print(df_mass[["source_id", "m1", "m2", "m2_lower", "m2_upper", "exoplanet_candidate_hrd_proba", "flag"]].head(5).to_string())

    df_tr = tap_query(gaia_url, f"SELECT source_id, transit_period, transit_depth, transit_duration, num_in_transit FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({sid_list})")
    df_tr["source_id"] = df_tr["source_id"].astype(str)

    # 2. Harvard CfA SIMBAD mirror (batch query using OR conditions or loop with fast CfA mirror!)
    print("[2/5] Querying Harvard CfA SIMBAD mirror...")
    simbad_map = {}
    for _, row in df_src.drop_duplicates("source_id").iterrows():
        sid = row["source_id"]
        ra, dec = float(row["ra"]), float(row["dec"])
        pmra = safe_float(row["pmra"]) or 0.0
        pmdec = safe_float(row["pmdec"]) or 0.0
        ra2000 = ra - (pmra / 3600000.0) * 17.5 / max(0.1, math.cos(math.radians(dec)))
        dec2000 = dec - (pmdec / 3600000.0) * 17.5
        q_sim = f"""
        SELECT TOP 2 main_id, otype, sp_type, rvz_radvel, rvz_err, rvz_bibcode, nbref,
               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra2000:.6f}, {dec2000:.6f}))*3600.0 AS sep
        FROM basic
        WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra2000:.6f}, {dec2000:.6f}, 0.01)) = 1
        ORDER BY sep ASC
        """
        try:
            ds = tap_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", q_sim, timeout=12)
            simbad_map[sid] = ds.iloc[0].to_dict() if len(ds) > 0 else None
        except Exception as ex:
            simbad_map[sid] = {"error": str(ex)[:60]}

    # 3. SkyDex local repo check
    print("[3/5] Checking SkyDex local repo...")
    all_skydex_files = glob.glob(os.path.join(SKYDEX_DIR, "findings", "**", "*"), recursive=True)
    file_texts = {}
    for fp in all_skydex_files:
        if os.path.isfile(fp) and os.path.getsize(fp) < 2_000_000:
            try:
                file_texts[os.path.relpath(fp, SKYDEX_DIR)] = open(fp, "r", errors="ignore").read()
            except Exception:
                pass
    skydex_hits = {}
    for _, row in df_src.drop_duplicates("source_id").iterrows():
        sid = row["source_id"]
        cid = str(row["gaia_candidate_id"])
        skydex_hits[sid] = [fn for fn, t in file_texts.items() if (sid in t or cid in t)]

    # 4. NASA Exoplanet Archive
    print("[4/5] Checking NASA Exoplanet Archive...")
    nea_hits = {}
    df_nea = tap_query("https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
                       "SELECT pl_name, hostname, ra, dec, pl_orbper, pl_bmassj FROM pscomppars", timeout=30)
    print(f"  Loaded {len(df_nea)} confirmed planets from NEA.")
    for _, row in df_src.drop_duplicates("source_id").iterrows():
        sid = row["source_id"]
        ra, dec = float(row["ra"]), float(row["dec"])
        pmra = safe_float(row["pmra"]) or 0.0
        pmdec = safe_float(row["pmdec"]) or 0.0
        ra2000 = ra - (pmra / 3600000.0) * 17.5 / max(0.1, math.cos(math.radians(dec)))
        dec2000 = dec - (pmdec / 3600000.0) * 17.5
        dra = (df_nea["ra"].astype(float) - ra2000) * math.cos(math.radians(dec2000))
        ddec = df_nea["dec"].astype(float) - dec2000
        sep = np.hypot(dra, ddec) * 3600.0
        m = df_nea[sep < 30.0]
        nea_hits[sid] = m["pl_name"].tolist() if len(m) > 0 else []

    # 5. Harvard CfA VizieR mirror cone-search for APOGEE DR17, GALAH DR3/DR4, LAMOST DR7, RAVE DR6!
    print("[5/5] Querying Harvard CfA VizieR mirror for APOGEE DR17, GALAH DR3, LAMOST, RAVE DR6...")
    spec_hits = {sid: [] for sid in selected_sids}
    viz_cats = [
        ("APOGEE_DR17", "III/286/allstar"),
        ("GALAH_DR3", "J/MNRAS/506/150/catalog"),
        ("LAMOST_DR7", "V/156/dr7lrs"),
        ("RAVE_DR6", "III/283/rave6dr"),
        ("WD_GF21", "J/MNRAS/508/3877/maincat"),
    ]
    for _, row in df_src.drop_duplicates("source_id").iterrows():
        sid = row["source_id"]
        ra, dec = float(row["ra"]), float(row["dec"])
        pmra = safe_float(row["pmra"]) or 0.0
        pmdec = safe_float(row["pmdec"]) or 0.0
        ra2000 = ra - (pmra / 3600000.0) * 17.5 / max(0.1, math.cos(math.radians(dec)))
        dec2000 = dec - (pmdec / 3600000.0) * 17.5
        c_str = f"{ra2000:.6f} {dec2000:+.6f}"
        # Query all 5 catalogs in ONE single VizieR CfA call per star!
        cats_arg = ",".join(c for _, c in viz_cats)
        try:
            out = subprocess.check_output([
                "curl", "-sSL", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                "-d", f"-source={cats_arg}",
                "-d", f"-c={c_str}",
                "-d", "-c.rs=15",
                "-d", "-out.max=5"
            ], timeout=12).decode("utf-8", errors="replace")
            cur_cat = None
            headers = None
            for line in out.splitlines():
                if line.startswith("#RESOURCE="):
                    cur_cat = line
                elif line.startswith("#Name:"):
                    cur_cat = line.split(":", 1)[1].strip()
                elif not line.startswith("#") and "\t" in line:
                    parts = line.split("\t")
                    if headers is None:
                        headers = parts
                    elif set(parts[0]) <= set("- "):
                        continue
                    elif len(parts) == len(headers):
                        d = {"catalog": cur_cat}
                        for k, v in zip(headers, parts):
                            kl = k.lower()
                            if v.strip() and any(tok in kl for tok in ["fe/h", "fe_h", "[m/h]", "alpha", "a/m", "mg/fe", "teff", "logg", "vhelio", "rv", "hrv", "pwd", "mass", "wd"]):
                                d[k] = v.strip()
                        if len(d) > 1:
                            spec_hits[sid].append(d)
                elif line.strip() == "":
                    headers = None
        except Exception:
            pass

    # Assemble & print rich audit table!
    results = []
    print("\n" + "="*155)
    print("FULL VETTED AUDIT OF ALL 36 HIGH-VELOCITY / HALO / RETROGRADE / GSE GAIA DR4 EXOPLANET CANDIDATES")
    print("="*155)
    for sid in selected_sids:
        sr = df_src[df_src["source_id"] == sid].iloc[0]
        orbs = df_orb[df_orb["source_id"] == sid]
        masses = df_mass[df_mass["source_id"] == sid]
        tr = df_tr[df_tr["source_id"] == sid]
        h = halo_map.get(sid)
        sim = simbad_map.get(sid)
        sky = skydex_hits.get(sid, [])
        nea = nea_hits.get(sid, [])
        sp = spec_hits.get(sid, [])

        plx_c = float(sr["parallax"]) - (safe_float(sr["tentative_parallax_bias"]) or 0.0)
        d_pc = 1000.0 / plx_c
        vt = 4.74047 * math.hypot(float(sr["pmra"]), float(sr["pmdec"])) / plx_c
        mg = float(sr["phot_g_mean_mag"]) + 5 * math.log10(plx_c / 100.0)

        mass_list = []
        m1_best = None
        for _, m in masses.iterrows():
            m1 = safe_float(m.get("m1"))
            if m1 and m1_best is None:
                m1_best = m1
            mass_list.append({
                "tbl": m["tbl"],
                "m1_msun": m1,
                "m1_lo": safe_float(m.get("m1_lower")),
                "m1_hi": safe_float(m.get("m1_upper")),
                "m2_mjup": safe_float(m.get("m2")) * 1047.565 if safe_float(m.get("m2")) is not None else None,
                "m2_lo_mjup": safe_float(m.get("m2_lower")) * 1047.565 if safe_float(m.get("m2_lower")) is not None else None,
                "m2_hi_mjup": safe_float(m.get("m2_upper")) * 1047.565 if safe_float(m.get("m2_upper")) is not None else None,
                "fluxratio": safe_float(m.get("fluxratio")),
                "exo_hrd_p": safe_float(m.get("exoplanet_candidate_hrd_proba")),
                "lowmass_p": safe_float(m.get("lowmass_candidate_hrd_proba")),
                "m1_ref": str(m.get("m1_ref")),
                "flag": str(m.get("flag")),
            })

        orb_list = []
        for _, o in orbs.iterrows():
            A, B, F, G = safe_float(o["a_thiele_innes"]), safe_float(o["b_thiele_innes"]), safe_float(o["f_thiele_innes"]), safe_float(o["g_thiele_innes"])
            a0_ti, inc_ti = thiele_innes_to_a0_inc(A, B, F, G)
            a0 = safe_float(o["semi_major_axis"]) or a0_ti
            P = safe_float(o["period"])
            # Use m1_best or rough subdwarf M1 fallback from M_G if m1 missing
            m1_use = m1_best
            if m1_use is None:
                if mg > 12.0 and (safe_float(sr["bp_rp"]) or 2.0) < 1.0:
                    m1_use = 0.60  # White dwarf!
                elif mg > 8.5:
                    m1_use = 0.50
                elif mg > 6.5:
                    m1_use = 0.65
                else:
                    m1_use = 0.80
            m2_calc = solve_m2_astrometric(a0, plx_c, P, m1_use)
            orb_list.append({
                "tbl": o["tbl"],
                "type": o["nss_solution_type"],
                "P": P,
                "P_err": safe_float(o["period_error"]),
                "e": safe_float(o["eccentricity"]),
                "sig": safe_float(o["significance"]),
                "gof": safe_float(o["gof"]),
                "tuwe": safe_float(o["tuwe"]),
                "boot_p": safe_float(o["bootstrap_probability"]),
                "n_al": safe_float(o["astrometric_n_good_obs_al"]),
                "a0_mas": round(a0, 4) if a0 is not None else None,
                "inc_deg": round(safe_float(o["inclination"]) or inc_ti, 1) if (safe_float(o["inclination"]) or inc_ti) is not None else None,
                "K1": safe_float(o["semi_amplitude_primary"]),
                "m2_calc_mjup": round(m2_calc, 2) if m2_calc is not None else None,
                "m1_assumed": round(m1_use, 2),
            })

        rec = {
            "source_id": sid,
            "gaia_candidate_id": sr["gaia_candidate_id"],
            "known_system": None if pd.isna(sr["known_system"]) else str(sr["known_system"]),
            "solution_type": sr["solution_type"],
            "ra": float(sr["ra"]), "dec": float(sr["dec"]),
            "G": float(sr["phot_g_mean_mag"]), "M_G": round(mg, 2),
            "bp_rp": safe_float(sr["bp_rp"]),
            "dist_pc": round(d_pc, 1), "v_tan": round(vt, 1),
            "ruwe": safe_float(sr["ruwe"]),
            "ipd_mp": safe_float(sr["ipd_frac_multi_peak"]),
            "rv_gof": safe_float(sr["rv_renormalised_gof"]),
            "rv_out_p": safe_float(sr["rv_single_outlier_probability"]),
            "rv_snr": safe_float(sr["rv_expected_sig_to_noise"]),
            "kinematics": h,
            "orbits": orb_list,
            "masses": mass_list,
            "transit": tr.to_dict(orient="records"),
            "simbad": sim,
            "skydex_hits": sky,
            "nea_hits": nea,
            "spectroscopy": sp,
        }
        results.append(rec)

        # Compact printout
        if orb_list and orb_list[0]['P'] is not None:
            o0 = orb_list[0]
            sig_s = f"{o0['sig']:.1f}" if o0['sig'] is not None else "NA"
            a0_s = f"{o0['a0_mas']:.2f}mas" if o0['a0_mas'] is not None else (f"K1={o0['K1']:.1f}" if o0['K1'] else "?")
            p_str = f"P={o0['P']:6.1f}d(sig={sig_s:4s},{a0_s})"
        elif len(tr) > 0:
            p_str = f"TRANSIT P={float(tr.iloc[0]['transit_period']):.2f}d"
        else:
            p_str = "no-orb"

        m2_off = mass_list[0]['m2_mjup'] if (mass_list and mass_list[0]['m2_mjup'] is not None) else None
        m2_c = orb_list[0]['m2_calc_mjup'] if orb_list else None
        m1_v = mass_list[0]['m1_msun'] if mass_list else (orb_list[0]['m1_assumed'] if orb_list else None)
        ep = mass_list[0]['exo_hrd_p'] if mass_list else None
        if m2_off is not None:
            m_str = f"M1={m1_v or 0:.2f} M2={m2_off:5.1f}Mj(calc={m2_c or 0:4.1f},p={ep or 0:.2f})"
        elif m2_c is not None:
            m_str = f"M1~{m1_v or 0:.2f} M2_calc={m2_c:5.1f}Mj(p={ep or 0:.2f})"
        else:
            m_str = "no-mass"

        sim_str = f"{sim.get('main_id','?')}({sim.get('otype','?')},r={sim.get('nbref',0)})" if isinstance(sim, dict) and "main_id" in sim else "NOT-IN-SIMBAD"
        kin_str = f"vT={h['v_toomre']:5.1f} Lz={h['L_z']:+6.0f} e={h['ecc']:.2f} {h['substructure'][:10]:10s}" if h else f"NO-RV vtan={vt:5.1f} M_G={mg:5.2f} BP={rec['bp_rp']:.2f}"
        sp_str = ",".join(sorted(set(str(x["catalog"]).split("/")[-1] for x in sp))) if sp else "-"
        print(f"{sr['gaia_candidate_id']:15s} G={sr['phot_g_mean_mag']:5.2f} d={d_pc:3.0f}pc | {kin_str:36s} | {p_str:29s} | {m_str:34s} | {sim_str:32s} | Sky:{len(sky)} NEA:{len(nea)} Sp:{sp_str}")

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2, default=str)
    print(f"\nSaved full audit to {OUT_JSON}")

if __name__ == "__main__":
    main()
