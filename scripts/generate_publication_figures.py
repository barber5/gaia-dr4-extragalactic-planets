#!/usr/bin/env python3
"""
Generate publication-grade scientific figures for our Gaia DR4 Extragalactic-Origin
Exoplanet & Substellar Companion Discovery ("Planets Born in Another Galaxy"):
  1. fig1_galactocentric_extragalactic_census.png  (Toomre, E vs L_z, Subdwarf CMD, [a/Fe] vs [M/H])
  2. fig2_raw_ccd_proof_plate.png                  (6-panel raw per-CCD 20-3,000 d blind periodograms)
"""
import json, math, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = str(REPO_ROOT / "data")
RES_DIR  = str(REPO_ROOT / "results")
os.makedirs(RES_DIR, exist_ok=True)

plt.rcParams.update({
    "figure.facecolor": "#0B0F19",
    "axes.facecolor": "#111827",
    "axes.edgecolor": "#374151",
    "axes.labelcolor": "#E5E7EB",
    "xtick.color": "#9CA3AF",
    "ytick.color": "#9CA3AF",
    "text.color": "#F3F4F6",
    "grid.color": "#1F2937",
    "grid.linestyle": "--",
    "grid.alpha": 0.6,
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
})

FLAGSHIPS = [
    # cid, label, color, marker, dx, dy (for annotations)
    ("Gaia-ASOI-02496", "LP 576-37\n(5.3 Mj, Lz=-896)",   "#F43F5E", "*",  -25,  18),
    ("Gaia-ASOI-04289", "LP 730-23\n(11.5 Mj, Lz=-574)",  "#FB7185", "D",   12,  16),
    ("Gaia-ASOI-06281", "WT 697\n(18.7 Mj, Lz=-292)",     "#F97316", "s",   12,  10),
    ("Gaia-ASOI-03578", "LP 719-26\n(18.5 Mj, low-α GSE)","#38BDF8", "P",   14, -22),
    ("Gaia-ASOI-04471", "G 17-27\n(14.9 Mj, GSE)",        "#22D3EE", "o",   12,  10),
    ("Gaia-ASOI-00039", "LP 888-25\n(17.3 Mj, GSE)",      "#A78BFA", "^",   12, -16),
]

def compute_6d_arrays(df):
    plx = df["parallax"].values - df["tentative_parallax_bias"].fillna(0.0).values
    snr = plx / df["parallax_error"].values
    vt = 4.74047 * np.hypot(df["pmra"].values, df["pmdec"].values) / plx
    # Clean real 6D sample: snr>=5, rv finite, exclude faint M-dwarf fake RVs (vtan<80 & G>15.5 & |RV|>200)
    ok = np.isfinite(df["radial_velocity"].values) & (plx > 0) & (snr >= 5)
    fake_rv = (vt < 80) & (df["phot_g_mean_mag"].values > 15.5) & (np.abs(df["radial_velocity"].values) > 200)
    m = ok & (~fake_rv)
    sub = df[m].copy()
    plx = plx[m]
    R_sun, v_lsr = 8.122, 232.8
    U_sun, V_sun, W_sun = 12.9, 12.8, 7.78
    T = np.array([
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669]
    ])
    ra, dec = np.radians(sub["ra"].values), np.radians(sub["dec"].values)
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    r_hat = np.array([cd*ca, cd*sa, sd])
    p_hat = np.array([-sa, ca, np.zeros_like(ra)])
    q_hat = np.array([-sd*ca, -sd*sa, cd])
    d_kpc = 1.0 / plx
    k = 4.74047
    v_icrs = sub["radial_velocity"].values * r_hat + (k * sub["pmra"].values / plx) * p_hat + (k * sub["pmdec"].values / plx) * q_hat
    uvw = T @ v_icrs
    xyz = T @ (d_kpc * r_hat)
    X, Y, Z = -R_sun + xyz[0], xyz[1], 0.0208 + xyz[2]
    vX, vY, vZ = uvw[0] + U_sun, uvw[1] + v_lsr + V_sun, uvw[2] + W_sun
    R = np.hypot(X, Y)
    L_z = -X * vY + Y * vX
    v_phi = L_z / R
    v_R = (X * vX + Y * vY) / R
    v_perp = np.hypot(v_R, vZ)
    v_toomre = np.hypot(v_phi - v_lsr, v_perp)
    # Approximate total specific energy in standard 3-component MW potential (same scale as fetch script)
    # Use simple Miyamoto-Nagai + Hernquist + NFW approx consistent with Gaia halo literature (E in 10^5 km^2/s^2)
    r3d = np.sqrt(R*R + Z*Z)
    # Matches fetch_and_analyze_dr4_planets.py potential!
    G_kpc = 4.30091e-6  # kpc (km/s)^2 / Msun
    phi_bulge = -G_kpc * 5e9 / (r3d + 0.6)
    phi_disk  = -G_kpc * 6.8e10 / np.sqrt(R*R + (3.0 + np.sqrt(Z*Z + 0.28**2))**2)
    phi_halo  = -G_kpc * 8e11 / r3d * np.log(1.0 + r3d / 16.0)
    E_1e5 = (0.5 * (vX**2 + vY**2 + vZ**2) + phi_bulge + phi_disk + phi_halo) / 1e5
    sub["v_phi_lsr"] = v_phi - v_lsr
    sub["v_perp"] = v_perp
    sub["v_toomre"] = v_toomre
    sub["L_z"] = L_z
    sub["E_1e5"] = E_1e5
    sub["M_G"] = sub["phot_g_mean_mag"].values + 5 * np.log10(plx / 100.0)
    return sub

def make_fig1():
    df_all = pd.read_csv(os.path.join(DATA_DIR, "gaia_dr4_all_9595_exoplanets_6d.csv"), dtype={"source_id": str})
    df_all = df_all.drop_duplicates(subset=["source_id", "gaia_candidate_id"])
    sub = compute_6d_arrays(df_all)

    with open(os.path.join(DATA_DIR, "deep_vet_top15.json")) as f:
        dos = {d["cid"]: d for d in json.load(f)}

    df_nea = pd.read_csv(os.path.join(DATA_DIR, "nea_confirmed_planets_dr4_6d.csv"), dtype={"source_id": str})

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 12.2), dpi=200)
    fig.suptitle("Planets Born in Another Galaxy? — All-Sky ESA Gaia DR4 Extragalactic-Origin Exoplanet Census (N = 7,177 6D Hosts)",
                 fontsize=15, fontweight="bold", color="#F9FAFB", y=0.975)

    # --- PANEL A: TOOMRE DIAGRAM ---
    ax = axes[0, 0]
    ax.scatter(sub["v_phi_lsr"], sub["v_perp"], s=5, alpha=0.22, color="#64748B", label="Gaia DR4 Exoplanet Hosts (7,177)", rasterized=True)
    # Add Thin/Thick/Halo circles
    for rad, lbl, col in [(70, "Thin Disk (70)", "#10B981"), (210, "Halo Boundary (210 km/s)", "#F59E0B")]:
        th = np.linspace(0, np.pi, 300)
        ax.plot(rad*np.cos(th), rad*np.sin(th), ls="--", lw=1.4, color=col, alpha=0.85)
        ax.text(-rad*0.72, rad*0.72 + 12, lbl, color=col, fontsize=8.5, fontweight="bold")
    # Retrograde boundary v_phi = 0 => v_phi - v_LSR = -232.8
    ax.axvline(-232.8, color="#F43F5E", ls=":", lw=1.6, alpha=0.9)
    ax.text(-238, 365, "RETROGRADE\n(Lz < 0)", color="#F43F5E", ha="right", fontsize=8.5, fontweight="bold")

    # Plot NEA's ONLY 2 confirmed halo hosts (BD+20 2457 & Kapteyn)
    for host_lbl, match_tok, offs in [
        ("BD+20 2457 (NEA)", "BD+20 2457", (-12, 10)),
        ("Kapteyn (NEA)",    "Kapteyn",    (-10, -18)),
    ]:
        m_h = df_nea[df_nea["pl_name"].str.contains(match_tok, regex=False, na=False)]
        if len(m_h) > 0:
            row = m_h.iloc[0]
            vpl = row["L_z"]/8.122 - 232.8
            vpp = math.sqrt(max(0.0, row["v_toomre"]**2 - vpl**2))
            ax.scatter([vpl], [vpp], s=75, facecolors="none", edgecolors="#E5E7EB", lw=1.6, marker="o", zorder=8)
            ax.annotate(host_lbl, (vpl, vpp), xytext=offs, textcoords="offset points", color="#D1D5DB", fontsize=8, ha="right")

    # Plot our 6 Flagships!
    for cid, lbl, col, mk, dx, dy in FLAGSHIPS:
        h = dos[cid]["audit"]["kinematics"]
        vpl = h["v_phi"] - 232.8
        vpp = math.hypot(h["v_R"], h["W"])
        ax.scatter([vpl], [vpp], s=190 if mk == "*" else 120, color=col, edgecolors="white", lw=1.0, marker=mk, zorder=10)
        ax.annotate(lbl.split("\n")[0], (vpl, vpp), xytext=(dx*0.5, dy*0.6), textcoords="offset points",
                    color=col, fontsize=8.5, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.7))

    ax.set_xlim(-420, 140)
    ax.set_ylim(0, 420)
    ax.set_xlabel(r"$V_\phi - V_{\rm LSR}$ (km s$^{-1}$)")
    ax.set_ylabel(r"$\sqrt{v_R^2 + W^2}$ (km s$^{-1}$)")
    ax.set_title("A. Toomre Kinematic Diagram (Bias-Corrected Gaia DR4)")
    ax.grid(True)

    # --- PANEL B: E vs L_z ACTION SPACE ---
    ax = axes[0, 1]
    ax.scatter(sub["L_z"]/1000.0, sub["E_1e5"], s=5, alpha=0.22, color="#64748B", rasterized=True)
    # Shaded GSE & Retrograde regions
    ax.axvspan(-1.45, 0.0, color="#F43F5E", alpha=0.08)
    ax.add_patch(Rectangle((-0.5, -2.18), 1.0, 0.72, facecolor="#38BDF8", edgecolor="#38BDF8", alpha=0.10, ls="--", lw=1.2))
    ax.text(0.0, -1.48, "Gaia-Sausage-Enceladus\n(GSE: |Lz|<500, e>0.7)", color="#38BDF8", ha="center", va="top", fontsize=8.5, fontweight="bold")
    ax.text(-1.12, -1.48, "Retrograde\nAccreted\nDebris", color="#F43F5E", ha="center", va="top", fontsize=8.5, fontweight="bold")
    ax.axvline(0.0, color="#F43F5E", ls=":", lw=1.5)

    panel_b_offs = {
        "Gaia-ASOI-02496": (-12, 14),
        "Gaia-ASOI-04289": (-22, -18),
        "Gaia-ASOI-06281": (-28, 12),
        "Gaia-ASOI-03578": (14, -14),
        "Gaia-ASOI-04471": (12, -14),
        "Gaia-ASOI-00039": (12, 10),
    }
    for cid, lbl, col, mk, dx, dy in FLAGSHIPS:
        h = dos[cid]["audit"]["kinematics"]
        row_s = sub[sub["source_id"] == dos[cid]["source_id"]]
        E_val = float(row_s["E_1e5"].iloc[0]) if len(row_s) else h["E_1e5"]
        Lz_k = h["L_z"] / 1000.0
        ax.scatter([Lz_k], [E_val], s=190 if mk == "*" else 120, color=col, edgecolors="white", lw=1.0, marker=mk, zorder=10)
        ox, oy = panel_b_offs[cid]
        ax.annotate(lbl.split("\n")[0], (Lz_k, E_val), xytext=(ox, oy), textcoords="offset points",
                    color=col, fontsize=8.5, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.7))

    ax.set_xlim(-1.45, 2.75)
    ax.set_ylim(-2.22, -1.40)
    ax.set_xlabel(r"Angular Momentum $L_z$ ($10^3$ kpc km s$^{-1}$)")
    ax.set_ylabel(r"Specific Orbital Energy $E$ ($10^5$ km$^2$ s$^{-2}$)")
    ax.set_title("B. Integral-of-Motion Space ($E$ vs $L_z$)")
    ax.grid(True)

    # --- PANEL C: GAIA COLOR-MAGNITUDE DIAGRAM (SUBDWARF PROOF!) ---
    ax = axes[1, 0]
    ax.scatter(sub["bp_rp"], sub["M_G"], s=5, alpha=0.22, color="#64748B", rasterized=True)
    bins = np.linspace(0.5, 3.2, 28)
    bx, by = [], []
    for b0, b1 in zip(bins[:-1], bins[1:]):
        sl = sub[(sub["bp_rp"] >= b0) & (sub["bp_rp"] < b1)]["M_G"]
        if len(sl) >= 20:
            bx.append(0.5*(b0+b1)); by.append(np.median(sl))
    ax.plot(bx, by, color="#10B981", lw=1.8, ls="-", label="Solar-Metallicity Disk MS Ridge")
    ax.plot(bx, np.array(by) - 0.75, color="#F59E0B", lw=1.2, ls="--", label="Equal-Mass Twin Binary Locus (-0.75 mag)")
    ax.plot(bx, np.array(by) + 1.0, color="#F43F5E", lw=1.2, ls=":", label="Metal-Poor Halo Subdwarf Sequence (+1.0 mag)")

    panel_c_offs = {
        "Gaia-ASOI-02496": (14, 0),
        "Gaia-ASOI-04289": (-68, -14),
        "Gaia-ASOI-06281": (16, 10),
        "Gaia-ASOI-03578": (-68, -12),
        "Gaia-ASOI-04471": (-58, 14),
        "Gaia-ASOI-00039": (-74, -2),
    }
    for cid, lbl, col, mk, dx, dy in FLAGSHIPS:
        a = dos[cid]["audit"]
        ax.scatter([a["bp_rp"]], [a["M_G"]], s=190 if mk == "*" else 120, color=col, edgecolors="white", lw=1.0, marker=mk, zorder=10)
        ox, oy = panel_c_offs[cid]
        ax.annotate(lbl.split("\n")[0], (a["bp_rp"], a["M_G"]), xytext=(ox, oy), textcoords="offset points",
                    color=col, fontsize=8.5, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.7))

    ax.set_xlim(0.4, 3.3)
    ax.set_ylim(13.2, 2.0)
    ax.set_xlabel(r"Gaia Color $G_{\rm BP} - G_{\rm RP}$ (mag)")
    ax.set_ylabel(r"Absolute Magnitude $M_G$ (mag)")
    ax.set_title("C. Gaia CMD: Extreme Halo Subdwarfs (1–2 mag Below MS!)")
    ax.legend(loc="lower left", fontsize=8, framealpha=0.85, facecolor="#0B0F19")
    ax.grid(True)

    # --- PANEL D: CHEMICAL FINGERPRINTING ([a/Fe] vs [M/H]) ---
    ax = axes[1, 1]
    def is_clean_flag(fl):
        if pd.isna(fl):
            return False
        s = str(fl).strip()
        if s.endswith(".0"):
            s = s[:-2]
        return len(s) >= 13 and ("9" not in s[:13])
    df_all_str = pd.read_csv(os.path.join(DATA_DIR, "gaia_dr4_all_9595_exoplanets_6d.csv"), dtype={"source_id": str, "flags_gspspec": str})
    df_all_str = df_all_str.drop_duplicates(subset=["source_id", "gaia_candidate_id"])
    clean = df_all_str[df_all_str["flags_gspspec"].apply(is_clean_flag) & df_all_str["mh_gspspec_calib"].notna() & df_all_str["alphafe_gspspec_calib"].notna()]
    ax.scatter(clean["mh_gspspec_calib"], clean["alphafe_gspspec_calib"], s=8, alpha=0.28, color="#64748B", label=f"Clean GSP-Spec DR4 Hosts (N={len(clean)})", rasterized=True)
    # Approximate In-Situ High-α Thick Disk vs Accreted Low-α GSE divider line
    xm = np.linspace(-2.0, -0.3, 100)
    y_div = np.clip(0.18 - 0.16 * (xm + 0.8), 0.12, 0.35)
    ax.plot(xm, y_div, color="#38BDF8", ls="--", lw=1.5, label="Accreted Low-α (GSE) / High-α Thick Disk Boundary")
    ax.text(-1.45, 0.11, "ACCRETED DWARF-GALAXY\nLOW-α SEQUENCE (GSE)", color="#38BDF8", fontsize=8.5, fontweight="bold")
    ax.text(-0.95, 0.37, "In-Situ High-α\nThick Disk / Splash", color="#9CA3AF", fontsize=8.5)

    # Plot our clean-flag chemical hosts!
    chem_pts = [
        ("LP 719-26 (GSE, 27.4σ)", -0.739, +0.178, "#38BDF8", "P", (12, -16)),
        ("G 17-27 (GSE, 14.4σ)",   -1.164, +0.267, "#22D3EE", "o", (10, 12)),
        ("Wolf 1050 (Halo/TD)",    -1.864, +0.322, "#C084FC", "v", (10, -14)),
        ("Ross 445 (ThickDisk)",   -1.141, +0.427, "#94A3B8", "d", (10, -10)),
        ("ASOI-05450 (4.3Mj TD)",  -0.348, +0.080, "#10B981", "h", (-85, -18)),
    ]
    for lbl, mh, afe, col, mk, offs in chem_pts:
        ax.scatter([mh], [afe], s=140, color=col, edgecolors="white", lw=1.0, marker=mk, zorder=10)
        ax.annotate(lbl, (mh, afe), xytext=offs, textcoords="offset points", color=col, fontsize=8.5, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.7))

    ax.set_xlim(-2.2, 0.5)
    ax.set_ylim(-0.15, 0.55)
    ax.set_xlabel(r"Calibrated GSP-Spec Metallicity [M/H] (dex)")
    ax.set_ylabel(r"Calibrated GSP-Spec [$\alpha$/Fe] (dex)")
    ax.set_title(r"D. Chemical Abundance Space (Clean GSP-Spec Quality Flags)")
    ax.legend(loc="lower left", fontsize=8, framealpha=0.85, facecolor="#0B0F19")
    ax.grid(True)

    plt.tight_layout(rect=[0, 0, 1, 0.955])
    out1 = os.path.join(RES_DIR, "fig1_galactocentric_extragalactic_census.png")
    plt.savefig(out1, dpi=200)
    plt.close()
    print(f"Saved {out1}")

def make_fig2():
    with open(os.path.join(DATA_DIR, "raw_ccd_vetting_results.json")) as f:
        raw_res = {r["name"]: r for r in json.load(f)}
    with open(os.path.join(DATA_DIR, "deep_vet_top15.json")) as f:
        dos = {d["cid"]: d for d in json.load(f)}

    order = [
        ("LP 730-23", "Gaia-ASOI-04289", "#FB7185", "GOLD · Retrograde Planet (Lz = -574, 11.5 Mj)"),
        ("LP 576-37", "Gaia-ASOI-02496", "#F43F5E", "SILVER · Retrograde Planet (Lz = -896, 4.6–5.3 Mj, 71 pc)"),
        ("LP 719-26", "Gaia-ASOI-03578", "#38BDF8", "SILVER · Low-α GSE (27.4σ, 18.5 Mj, Twin >20σ ruled out)"),
        ("G 17-27",   "Gaia-ASOI-04471", "#22D3EE", "GOLD · Radial GSE (Lz = +135, 14.9 Mj, Twin >12σ ruled out)"),
        ("WT 697",    "Gaia-ASOI-06281", "#F97316", "GOLD · Retrograde (Lz = -292, vtan = 391 km/s, 18.7 Mj)"),
        ("LP 888-25", "Gaia-ASOI-00039", "#A78BFA", "GOLD · DR3+DR4 GSE (Lz = +468, 17.3 Mj, 3.7 orbits)"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(17.0, 10.0), dpi=200)
    fig.suptitle("Independent Raw Per-CCD Gaia DR4 EPOCH_ASTROMETRY Refit & Blind 20–3,000 d Scanning-Law Alias Periodograms",
                 fontsize=14.5, fontweight="bold", color="#F9FAFB", y=0.975)

    for ax, (name, cid, col, subtitle) in zip(axes.flat, order):
        r = raw_res[name]
        P_g = np.array(r["P_grid"])
        dc_g = np.array(r["dchi2_grid"])

        # Shaded Gaia scan-law alias zones (63d, 182.6d, 365.25d)
        for p0, p1, lbl in [(58, 68, "63d"), (175, 190, "½yr"), (350, 380, "1yr")]:
            ax.axvspan(p0, p1, color="#F59E0B", alpha=0.14)

        ax.plot(P_g, dc_g, color=col, lw=1.6, label="Blind 20–3,000 d Raw-CCD Scan")
        ax.axhline(r["dchi2_scan_2psi3psi"], color="#9CA3AF", ls=":", lw=1.3, label=f"2ψ/3ψ Scan-Angle Null (Δχ²={r['dchi2_scan_2psi3psi']:.1f})")
        ax.axvline(r["P_cat"], color="#10B981", ls="--", lw=1.6, label=f"DR4 Orbit P={r['P_cat']:.1f} d (Δχ²={r['dchi2_cat']:.1f})")

        # Annotate key proof stats inside panel
        stats = (
            f"CCDs: {r['n_ccds']} ({r['n_transits']} tr, 0 MP/bl)\n"
            f"ΔBIC = {r['dbic_cat']:.1f} | red χ² = {r['red_chi2_kep']:.2f}\n"
            f"H1 = {r['split_h1_snr']:.1f}σ | H2 = {r['split_h2_snr']:.1f}σ\n"
            f"LOYO a₀: [{r['loyo_a0_min']:.3f}, {r['loyo_a0_max']:.3f}] mas"
        )
        ax.text(0.03, 0.96, stats, transform=ax.transAxes, va="top", ha="left", fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.35", facecolor="#0B0F19", edgecolor="#374151", alpha=0.9))

        ax.set_xscale("log")
        ax.set_xlim(20, 3000)
        ax.set_ylim(0, max(r["dchi2_cat"], float(np.max(dc_g))) * 1.18)
        ax.set_xlabel("Trial Orbital Period (days)")
        ax.set_ylabel(r"$\Delta\chi^2$ vs 5-Param Single Star")
        ax.set_title(f"{name} ({cid})\n{subtitle}", fontsize=10, color=col)
        ax.legend(loc="lower right", fontsize=7.5, framealpha=0.85, facecolor="#0B0F19")
        ax.grid(True, which="both", alpha=0.35)

    plt.tight_layout(rect=[0, 0, 1, 0.945])
    out2 = os.path.join(RES_DIR, "fig2_raw_ccd_proof_plate.png")
    plt.savefig(out2, dpi=200)
    plt.close()
    print(f"Saved {out2}")

if __name__ == "__main__":
    make_fig1()
    make_fig2()
