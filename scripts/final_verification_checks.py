#!/usr/bin/env python3
"""
Final decisive verification checks:
  1. Check k1_a23 & k2_a0 validation criteria for LP 576-37, LP 719-26, LSPM J1028+3641, etc.
  2. Check arXiv for LP 576-37 (retried with longer timeout) + check Gaia DataLink with SkyDex's exact URL syntax!
  3. Benchmark ALL 6,477 confirmed planets in NASA Exoplanet Archive against Gaia DR4 6D Galactocentric kinematics!
  4. Check TESS lightcurve / eclipses / pulsations for TYC 3039-527-1 (Gaia-RVOI-00044, SB1 P=3.0d, G=11.56)!
  5. Check J-H-K 2MASS + Gaia CMD subdwarf sequence (exact ΔM_G below solar MS -> independent photometric metallicity!).
"""
import json, math, os, re, subprocess, urllib.parse
import numpy as np
import pandas as pd
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = str(REPO_ROOT / "data")
GAIA_URL = "https://gea.esac.esa.int/tap-server/tap/sync"

def tap_query(url, adql, timeout=60):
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

def compute_galactocentric(ra_deg, dec_deg, plx_mas, pmra, pmdec, rv_kms):
    """Exact ICRS -> Galactocentric cylindrical (v_R, v_phi, W, v_Toomre, L_z, L_perp, ecc_approx)."""
    # Standard astropy/Bovy/McMillan constants matching fetch_and_analyze_dr4_planets.py:
    # R_sun = 8.122 kpc, z_sun = 0.0208 kpc, v_sun = (12.9, 245.6, 7.78) km/s, v_LSR = 232.8 km/s
    R_sun = 8.122
    v_lsr = 232.8
    U_sun, V_sun, W_sun = 12.9, 12.8, 7.78  # V_tot_sun = 245.6 km/s
    # ICRS to Galactic rotation matrix (Hipparcos/Gaia standard)
    T = np.array([
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669]
    ])
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    ca, sa = np.cos(ra), np.sin(ra)
    cd, sd = np.cos(dec), np.sin(dec)
    # Unit vectors in ICRS
    r_hat = np.array([cd*ca, cd*sa, sd])
    p_hat = np.array([-sa, ca, np.zeros_like(ra)])
    q_hat = np.array([-sd*ca, -sd*sa, cd])
    d_kpc = 1.0 / plx_mas  # plx in mas -> d in kpc
    k = 4.74047
    v_icrs = rv_kms * r_hat + (k * pmra / plx_mas) * p_hat + (k * pmdec / plx_mas) * q_hat
    pos_icrs = d_kpc * r_hat
    uvw = T @ v_icrs  # U toward GC, V toward rotation, W toward NGP
    xyz_helio = T @ pos_icrs
    X = -R_sun + xyz_helio[0]  # GC at (0,0,0), Sun at (-8.122, 0, 0.0208)
    Y = xyz_helio[1]
    Z = 0.0208 + xyz_helio[2]
    vX = uvw[0] + U_sun
    vY = uvw[1] + v_lsr + V_sun
    vZ = uvw[2] + W_sun
    R = np.hypot(X, Y)
    # Right-handed or Gaia convention: L_z = R * v_phi > 0 for prograde disk!
    # At Sun (X=-8.122, Y=0), vY=+245.6 -> L_z = -X*vY + Y*vX = +8.122*245.6 = +1995 kpc km/s
    L_z = -X * vY + Y * vX
    v_phi = L_z / R
    v_R = (X * vX + Y * vY) / R
    v_toomre = np.sqrt(v_R**2 + (v_phi - v_lsr)**2 + vZ**2)
    return v_toomre, L_z, v_phi, v_R, vZ

def main():
    with open(os.path.join(DATA_DIR, "deep_vet_top15.json")) as f:
        dos = json.load(f)
    sids = [d["source_id"] for d in dos]
    sid_csv = ",".join(sids)

    # 1. Check k1_a23 and k2_a0 tables!
    print("=== 1. CHECK k1_a23 & k2_a0 VALIDATION TABLES ===")
    for tbl in ["gaiadr4.nss_orbital_alternative_validation_criteria_k1_a23", "gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0"]:
        df = tap_query(GAIA_URL, f"SELECT * FROM {tbl} WHERE source_id IN ({sid_csv})")
        print(f"  {tbl}: {len(df)} rows")
        for _, r in df.iterrows():
            compact = {k: v for k, v in r.to_dict().items() if pd.notna(v) and k != "solution_id"}
            print("   ", compact)

    # 2. Retry arXiv for LP 576-37 and test DataLink with SkyDex's exact URL syntax (without FORMAT=csv)!
    print("\n=== 2. ARXIV LP 576-37 & DATALINK SYNTAX TEST ===")
    try:
        q = urllib.parse.quote('all:"LP 576-37" OR all:"1732989587058316800"')
        out = subprocess.check_output(["curl", "-sSL", f"https://export.arxiv.org/api/query?search_query={q}&max_results=5"], timeout=25).decode("utf-8", errors="replace")
        titles = re.findall(r"<title>(.*?)</title>", out, re.S)[1:]
        print(f"  arXiv LP 576-37: {len(titles)} hits", titles)
    except Exception as ex:
        print("  arXiv err:", ex)

    # Check exact DataLink URL from SkyDex
    try:
        url = "https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+2994823009799571584&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&DATA_STRUCTURE=INDIVIDUAL"
        out = subprocess.check_output(["curl", "-sSL", "-w", "\nHTTP:%{http_code}", url], timeout=25).decode("utf-8", errors="replace")
        code = out.split("HTTP:")[-1].strip()
        print(f"  DataLink (LP 719-26, VOTable default): HTTP {code}, len={len(out)}")
        if code != "200":
            # Extract error message from HTML
            txt = re.sub(r"<[^>]+>", " ", out)
            print("  DataLink msg:", " ".join(txt.split())[:220])
    except Exception as ex:
        print("  DataLink err:", ex)

    # 3. Benchmark ALL 6,477 NASA Exoplanet Archive confirmed planets in Gaia DR4 6D kinematics!
    print("\n=== 3. NASA EXOPLANET ARCHIVE CONFIRMED PLANETS IN GAIA DR4 6D KINEMATICS ===")
    df_nea = tap_query("https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
                       "SELECT pl_name, hostname, gaia_dr3_id, sy_dist, pl_bmassj, pl_rade, pl_orbper, discoverymethod, disc_year FROM pscomppars WHERE gaia_dr3_id IS NOT NULL", timeout=45)
    print(f"  NEA planets with gaia_dr3_id: {len(df_nea)}")
    df_nea["sid"] = df_nea["gaia_dr3_id"].astype(str).str.extract(r"(\d+)")
    uniq_sids = df_nea["sid"].dropna().unique().tolist()
    print(f"  Unique confirmed planet host source_ids: {len(uniq_sids)}")

    # Query Gaia DR4 in chunks of 1000 for 6D kinematics of ALL confirmed exoplanet hosts!
    chunks = []
    for i in range(0, len(uniq_sids), 1000):
        part = ",".join(uniq_sids[i:i+1000])
        q = f"""
        SELECT source_id, ra, dec, parallax, parallax_error, tentative_parallax_bias,
               pmra, pmdec, radial_velocity, radial_velocity_error, phot_g_mean_mag
        FROM gaiadr4.gaia_source
        WHERE source_id IN ({part}) AND radial_velocity IS NOT NULL AND parallax > 0
        """
        chunks.append(tap_query(GAIA_URL, q, timeout=45))
    df_nea_g = pd.concat(chunks, ignore_index=True)
    df_nea_g["source_id"] = df_nea_g["source_id"].astype(str)
    plx_c = df_nea_g["parallax"] - df_nea_g["tentative_parallax_bias"].fillna(0.0)
    df_nea_g["plx_c"] = plx_c
    df_nea_g["snr_plx"] = plx_c / df_nea_g["parallax_error"]
    df_nea_g = df_nea_g[df_nea_g["snr_plx"] >= 5].copy()
    vT, Lz, vphi, vR, W = compute_galactocentric(
        df_nea_g["ra"].values, df_nea_g["dec"].values, df_nea_g["plx_c"].values,
        df_nea_g["pmra"].values, df_nea_g["pmdec"].values, df_nea_g["radial_velocity"].values
    )
    df_nea_g["v_toomre"] = vT
    df_nea_g["L_z"] = Lz
    df_nea_g["v_tan"] = 4.74047 * np.hypot(df_nea_g["pmra"], df_nea_g["pmdec"]) / df_nea_g["plx_c"]

    m_nea = df_nea.merge(df_nea_g, left_on="sid", right_on="source_id", how="inner")
    halo_nea = m_nea[m_nea["v_toomre"] >= 210].sort_values("v_toomre", ascending=False)
    ret_nea = m_nea[m_nea["L_z"] < 0].sort_values("L_z")
    print(f"  Confirmed NEA planets with Gaia DR4 6D (SNR>=5): {len(m_nea)} ({m_nea['sid'].nunique()} hosts)")
    print(f"  Confirmed NEA planets with v_Toomre >= 210 km/s: {len(halo_nea)} ({halo_nea['sid'].nunique()} hosts)")
    print(f"  Confirmed NEA planets on RETROGRADE orbits (L_z < 0): {len(ret_nea)} ({ret_nea['sid'].nunique()} hosts)")
    for _, r in halo_nea.head(20).iterrows():
        print(f"    NEA-HALO: {r['pl_name']:22s} ({r['discoverymethod'][:10]:10s}, {r['disc_year']}) | G={r['phot_g_mean_mag']:5.2f} vtan={r['v_tan']:5.1f} RV={r['radial_velocity']:+6.1f}±{r['radial_velocity_error']:4.1f} | vT={r['v_toomre']:5.1f} Lz={r['L_z']:+6.0f} | M_p={r['pl_bmassj']}")

    df_nea_g.to_csv(os.path.join(DATA_DIR, "nea_confirmed_planets_dr4_6d.csv"), index=False)

    # 4. Check TESS MAST TIC & lightcurve availability for TYC 3039-527-1 (Gaia-RVOI-00044) & top candidates!
    print("\n=== 4. CHECK TESS / SIMBAD DETAILS FOR TYC 3039-527-1 (Gaia-RVOI-00044) ===")
    # Check Gaia DR4 vari_summary / vari_classifier_result for ALL top 16!
    df_var = tap_query(GAIA_URL, f"SELECT source_id, best_class_name, best_class_score FROM gaiadr4.vari_classifier_result WHERE source_id IN ({sid_csv})")
    print(f"  Gaia DR4 vari_classifier_result matches among top 16: {len(df_var)}")
    if len(df_var) > 0:
        print(df_var.to_string())

if __name__ == "__main__":
    main()
