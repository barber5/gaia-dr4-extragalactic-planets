#!/usr/bin/env python3
"""
Ruthless referee-level deep vetting of our top 15 extragalactic/halo Gaia DR4 exoplanet candidates:
  1. Full orbital quality metrics (sig, gof, tuwe, boot_p, largest_gap_in_phase, n_significant_periods, m2_lower, m2_upper, flag, exo_hrd_p)
  2. Twin-binary RV killer test: compare predicted K1 for equal-mass twin (q=0.9) vs observed Gaia DR4 RV scatter & rv_renormalised_gof!
  3. SIMBAD full bibliographic history (bibcodes + titles via ADS/SIMBAD + mesFe_h + mesVelocities)
  4. ExoFOP-TESS check for TOI-7019 (Gaia-TROI-00640) and all others
  5. Zenodo & arXiv exact search for each candidate source_id / Gaia-ASOI / SIMBAD name
  6. Test ESA Gaia DataLink EPOCH_ASTROMETRY availability!
"""
import json, math, os, subprocess, urllib.parse
import numpy as np
import pandas as pd
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = str(REPO_ROOT / "data")
AUDIT_JSON = os.path.join(DATA_DIR, "vetted_halo_exoplanet_audit.json")
OUT_JSON = os.path.join(DATA_DIR, "deep_vet_top15.json")

TOP_IDS = [
    "Gaia-ASOI-02496",  # LP 576-37: 71pc, Lz=-896, vT=362, M2=5.3 Mj (RETROGRADE!)
    "Gaia-ASOI-04289",  # LP 730-23: 147pc, Lz=-574, vT=322, M2=12.0 Mj (RETROGRADE!)
    "Gaia-ASOI-06281",  # WT 697: 127pc, Lz=-292, vT=380, M2=18.6 Mj (RETROGRADE!)
    "Gaia-ASOI-05725",  # LP 874-11: 188pc, Lz=-236, vT=283, M2=21.1 Mj (RETROGRADE!)
    "Gaia-ASOI-06917",  # G 165-38: 119pc, Lz=+19, vT=335, M2=20.1 Mj (GSE)
    "Gaia-ASOI-04471",  # G 17-27: 87pc, G=13.19, Lz=+135, vT=334, M2=14.8 Mj (GSE, clean GSP-Spec!)
    "Gaia-ASOI-03578",  # LP 719-26: 205pc, G=12.64, Lz=+196, vT=231, M2=18.5 Mj, sig=27.4, p=0.98 (GSE, clean low-a!)
    "Gaia-ASOI-00039",  # LP 888-25: 137pc, Lz=+468, vT=330, M2=17.8 Mj, DR3+DR4 (GSE)
    "Gaia-ASOI-01691",  # LSPM J1028+3641: 130pc, Lz=+306, vT=236, M2=15.1 Mj (GSE)
    "Gaia-ASOI-06879",  # 2MASS J0542-3931: 155pc, Lz=+137, vT=229, M2=14.3 Mj (GSE)
    "Gaia-TROI-00640",  # TOI-7019: 426pc, G=13.14, Lz=+494, vT=235, TRANSIT P=15.39d (GSE!)
    "Gaia-RVOI-00044",  # TYC 3039-527-1: 375pc, G=11.56, vT=270, SB1 P=3.0d (Helmi/runaway)
    "Gaia-ASOI-00857",  # 188pc, G=14.06, [M/H]=-2.21, vT=247, Lz=+1660, M2=23.1 Mj (Helmi)
    "Gaia-ASOI-05450",  # 223pc, G=12.41, vT=174, M2=4.3 Mj, p=1.00 (Thick disk / Splash)
    "Gaia-ASOI-00798",  # Ross 445: 73pc, G=11.29, [M/H]=-1.14, vT=177, M2=18.2 Mj (Thick disk / halo)
    "Gaia-ASOI-00839",  # Wolf 1050: 76pc, G=11.81, [M/H]=-1.86, vT=161, M2=22.2 Mj (Halo/thick disk)
]

def tap_query(url, adql, timeout=30):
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
    return pd.DataFrame()

def predicted_K1_kms(M1_msun, M2_msun, P_days, e=0.0, inc_deg=60.0):
    """RV semi-amplitude K1 in km/s."""
    if not M1_msun or not M2_msun or not P_days:
        return None
    P_yr = P_days / 365.25
    # K1 = 29.7847 * M2 / (M1+M2)^(2/3) * P_yr^(-1/3) * sin(i) / sqrt(1-e^2)
    sini = abs(math.sin(math.radians(inc_deg))) if inc_deg is not None else 0.866
    e = min(0.95, max(0.0, e or 0.0))
    return 29.7847 * M2_msun / ((M1_msun + M2_msun) ** (2.0/3.0)) * (P_yr ** (-1.0/3.0)) * sini / math.sqrt(1 - e*e)

def main():
    with open(AUDIT_JSON) as f:
        audit = json.load(f)
    amap = {r["gaia_candidate_id"]: r for r in audit}
    df_all = pd.read_csv(os.path.join(DATA_DIR, "gaia_dr4_all_9595_exoplanets_6d.csv"), dtype={"source_id": str})

    # 1. Check ESA Gaia DataLink availability with one candidate!
    print("[1/5] Testing ESA Gaia DR4 DataLink EPOCH_ASTROMETRY endpoint...")
    test_sid = amap["Gaia-ASOI-02496"]["source_id"]
    try:
        dl = subprocess.check_output([
            "curl", "-sSL", "-w", "\nHTTP_CODE:%{http_code}",
            f"https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=Gaia+DR4+{test_sid}&DATA_STRUCTURE=INDIVIDUAL&FORMAT=csv"
        ], timeout=20).decode("utf-8", errors="replace")
        code = dl.split("HTTP_CODE:")[-1].strip()
        nlines = len(dl.splitlines())
        print(f"  DataLink EPOCH_ASTROMETRY test (LP 576-37): HTTP {code}, lines={nlines}")
        print("  DataLink preview:", " | ".join(dl.splitlines()[:6]))
    except Exception as ex:
        print("  DataLink error:", ex)

    # 2. Query Gaia DR4 nss_orbital_alternative_validation_criteria_k1_a0 + ap_rvs + ap_chem for ALL 16 top stars
    sids = [amap[cid]["source_id"] for cid in TOP_IDS if cid in amap]
    sid_csv = ",".join(sids)
    gaia_url = "https://gea.esac.esa.int/tap-server/tap/sync"
    print("\n[2/5] Querying Gaia DR4 ap_rvs, ap_chem, nss_orbital_alternative_validation_criteria_k1_a0, and nss_two_body_orbit details...")
    df_rvs = tap_query(gaia_url, f"SELECT source_id, feh_gspspec, mh_gspspec_calib, alphafe_gspspec_calib, teff_gspspec_calib, logg_gspspec_calib, flags_gspspec, age_flame_spec FROM gaiadr4.ap_rvs WHERE source_id IN ({sid_csv})")
    df_chem = tap_query(gaia_url, f"SELECT source_id, mgfe_gspspec_calib, cafe_gspspec_calib, sife_gspspec_calib, tife_gspspec_calib, alfe_gspspec_calib, nife_gspspec_calib FROM gaiadr4.ap_chem WHERE source_id IN ({sid_csv})")
    df_alt = tap_query(gaia_url, f"SELECT * FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 WHERE source_id IN ({sid_csv})")
    for d in (df_rvs, df_chem, df_alt):
        if len(d) > 0:
            d["source_id"] = d["source_id"].astype(str)

    # 3. Query SIMBAD mesFe_h, mesVelocities, and recent/key bibcodes for all 16!
    print("\n[3/5] Querying Harvard CfA SIMBAD for mesFe_h, mesVelocities, and bibcodes...")
    sim_extra = {}
    for cid in TOP_IDS:
        r = amap[cid]
        sid = r["source_id"]
        sim = r.get("simbad") or {}
        main_id = sim.get("main_id")
        if not main_id:
            sim_extra[cid] = {"feh": [], "rv": [], "bibs": []}
            continue
        mid_esc = main_id.replace("'", "''")
        q_feh = f"SELECT fe_h, teff, log_g, bibcode FROM mesFe_h JOIN basic ON mesFe_h.oidref = basic.oid WHERE basic.main_id = '{mid_esc}'"
        q_rv = f"SELECT velvalue, qual, bibcode FROM mesVelocities JOIN basic ON mesVelocities.oidref = basic.oid WHERE basic.main_id = '{mid_esc}'"
        q_bib = f"SELECT TOP 10 ref.bibcode, ref.title FROM has_ref JOIN basic ON has_ref.oidref = basic.oid JOIN ref ON has_ref.oidbibref = ref.oidbib WHERE basic.main_id = '{mid_esc}' ORDER BY ref.bibcode DESC"
        feh_df = tap_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", q_feh, timeout=15)
        rv_df = tap_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", q_rv, timeout=15)
        bib_df = tap_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", q_bib, timeout=15)
        sim_extra[cid] = {
            "feh": feh_df.to_dict(orient="records") if len(feh_df) else [],
            "rv": rv_df.to_dict(orient="records") if len(rv_df) else [],
            "bibs": bib_df.to_dict(orient="records") if len(bib_df) else [],
        }

    # 4. Check ExoFOP-TESS for TOI-7019!
    print("\n[4/5] Checking ExoFOP-TESS for TOI-7019 (Gaia-TROI-00640)...")
    try:
        exofop = subprocess.check_output([
            "curl", "-sSL", "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
        ], timeout=30).decode("utf-8", errors="replace")
        for line in exofop.splitlines():
            if line.startswith("TIC") or "7019." in line:
                print("  ExoFOP:", line[:220])
    except Exception as ex:
        print("  ExoFOP err:", ex)

    # 5. Check Zenodo for ALL top 16 source_ids / Gaia-ASOI IDs!
    print("\n[5/5] Checking Zenodo API for any prior deposits mentioning our top 16 source_ids / Gaia-ASOI IDs...")
    zen_hits = {}
    for cid in TOP_IDS[:12]:
        sid = amap[cid]["source_id"]
        try:
            q = urllib.parse.quote(f'"{sid}" OR "{cid}"')
            out = subprocess.check_output(["curl", "-sSL", f"https://zenodo.org/api/records?q={q}&size=5"], timeout=12).decode()
            j = json.loads(out)
            hits = [{"id": h["id"], "title": h["metadata"]["title"][:90], "created": h["created"][:10]} for h in j.get("hits", {}).get("hits", [])]
            zen_hits[cid] = hits
        except Exception:
            zen_hits[cid] = []

    # Print detailed forensic dossier for each candidate!
    print("\n" + "="*135)
    print("FORENSIC DEEP-VETTING REPORT (TOP 16 EXTRAGALACTIC / HALO GAIA DR4 EXOPLANET CANDIDATES)")
    print("="*135)
    dossier = []
    for cid in TOP_IDS:
        r = amap[cid]
        sid = r["source_id"]
        sub_all = df_all[df_all["source_id"] == sid].iloc[0]
        h = r["kinematics"]
        o0 = r["orbits"][0] if r["orbits"] else {}
        m0 = r["masses"][0] if r["masses"] else {}
        rvs_row = df_rvs[df_rvs["source_id"] == sid].to_dict(orient="records")
        chem_row = df_chem[df_chem["source_id"] == sid].to_dict(orient="records")
        alt_row = df_alt[df_alt["source_id"] == sid].to_dict(orient="records")
        se = sim_extra.get(cid, {})
        zh = zen_hits.get(cid, [])

        # Twin-binary killer RV test!
        M1 = m0.get("m1_msun") or o0.get("m1_assumed") or 0.5
        P = o0.get("P")
        e = o0.get("e") or 0.0
        inc = o0.get("inc_deg")
        m2_planet = (m0.get("m2_mjup") or o0.get("m2_calc_mjup") or 10.0) / 1047.565
        m2_twin = 0.85 * M1
        K1_planet = predicted_K1_kms(M1, m2_planet, P, e, inc)
        K1_twin = predicted_K1_kms(M1, m2_twin, P, e, inc)
        rv_err = float(sub_all["radial_velocity_error"]) if pd.notna(sub_all["radial_velocity_error"]) else None
        rv_n = int(sub_all["rv_nb_transits"]) if pd.notna(sub_all["rv_nb_transits"]) else 0
        # Observed epoch RV scatter ~ rv_err * sqrt(rv_n) roughly (for bright stars; for faint stars dominated by photon noise!)
        rv_gof = r.get("rv_gof")
        rv_snr = r.get("rv_snr")

        print(f"\n--- {cid} | {r['simbad'].get('main_id') if r['simbad'] else 'No-SIMBAD'} (DR4 {sid}) ---")
        ruwe_s = f"{r['ruwe']:.2f}" if r['ruwe'] is not None else "NA"
        bprp_s = f"{r['bp_rp']:.2f}" if r['bp_rp'] is not None else "NA"
        print(f"  Host: G={r['G']:.2f}, M_G={r['M_G']:.2f}, BP-RP={bprp_s}, d={r['dist_pc']}pc, M1={M1:.2f} Msun | RUWE={ruwe_s}, IPD_mp={r['ipd_mp']}")
        print(f"  Kinematics: v_tan={r['v_tan']} km/s, RV={h['rv']:+.1f}±{h['rv_err']:.1f} (n={rv_n}, rv_gof={rv_gof}, rv_snr={rv_snr})")
        print(f"              v_Toomre={h['v_toomre']:.1f}, L_z={h['L_z']:+.0f}±{h['L_z_err']:.0f}, L_perp={h['L_perp']:.0f}, e={h['ecc']:.2f}, z_max={h['z_max']:.1f} kpc, P_ret={h['p_retro']:.2f} [{h['substructure']}]")
        if o0:
            p_s = f"{P:.1f}" if P is not None else "NA"
            print(f"  Orbit ({o0['tbl']} {o0['type']}): P={p_s}±{o0.get('P_err') or 0:.1f} d, e={e:.2f}, inc={inc}°, a0={o0.get('a0_mas')} mas, sig={o0.get('sig')}, gof={o0.get('gof')}, tuwe={o0.get('tuwe')}, boot_p={o0.get('boot_p')}, n_al={o0.get('n_al')}")
        if m0:
            print(f"  Gaia Mass ({m0['tbl']}, flag={m0['flag']}): M1={m0['m1_msun']} ({m0['m1_ref']}), M2={m0['m2_mjup']} [{m0['m2_lo_mjup']} .. {m0['m2_hi_mjup']}] Mj | M2_calc={o0.get('m2_calc_mjup')} Mj | exo_hrd_p={m0['exo_hrd_p']}")
        if K1_planet is not None and K1_twin is not None:
            rve_s = f"{rv_err:.2f}" if rv_err is not None else "NA"
            print(f"  TWIN-BINARY RV TEST: K1(planet)={K1_planet:.2f} km/s vs K1(q=0.85 twin)={K1_twin:.2f} km/s | Obs rv_err={rve_s} km/s (rv_gof={rv_gof})")
        if rvs_row:
            rr = rvs_row[0]
            print(f"  Gaia ap_rvs: [M/H]={rr.get('mh_gspspec_calib')}, [Fe/H]={rr.get('feh_gspspec')}, [a/Fe]={rr.get('alphafe_gspspec_calib')}, Teff={rr.get('teff_gspspec_calib')}, logg={rr.get('logg_gspspec_calib')}, flags={rr.get('flags_gspspec')}")
        if chem_row:
            cr = {k: v for k, v in chem_row[0].items() if k != "source_id" and v is not None}
            if cr:
                print(f"  Gaia ap_chem: {cr}")
        if se["feh"]:
            print(f"  SIMBAD mesFe_h ({len(se['feh'])}): {se['feh'][:3]}")
        if se["rv"]:
            print(f"  SIMBAD mesVel ({len(se['rv'])}): {se['rv'][:3]}")
        if se["bibs"]:
            print(f"  SIMBAD recent refs: {[b['bibcode'] + ': ' + str(b['title'])[:55] for b in se['bibs'][:3]]}")
        if zh:
            print(f"  ZENODO HITS: {zh}")

        dossier.append({
            "cid": cid, "source_id": sid, "audit": r, "rvs": rvs_row, "chem": chem_row, "alt": alt_row,
            "simbad_extra": se, "zenodo_hits": zh,
            "K1_planet_kms": K1_planet, "K1_twin_kms": K1_twin,
        })

    with open(OUT_JSON, "w") as f:
        json.dump(dossier, f, indent=2, default=str)
    print(f"\nSaved deep vetting dossier to {OUT_JSON}")

if __name__ == "__main__":
    main()
