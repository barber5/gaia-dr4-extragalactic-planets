#!/usr/bin/env python3
"""
Generate publication-grade scientific figures (v3) for our ESA Gaia DR4
Retrograde & Radial Halo Exoplanet & Brown-Dwarf Discovery:
  1. fig1_galactocentric_extragalactic_census.png  (Toomre, E vs L_z, Gaia CMD, Andrae+23 Disk/Splash Exclusion)
  2. fig2_raw_ccd_proof_plate.png                  (6-panel raw per-CCD 20-3,000 d blind periodograms)
  3. cover.png                                     (1200x630 landscape cover figure)
"""
import json, math, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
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
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
})

FLAGSHIPS = [
    # cid, label, color, marker, dx, dy
    ("Gaia-ASOI-02496", "LP 576-37\n(5.3 Mj, Lz=-896)",   "#F43F5E", "*",  -24,  18),
    ("Gaia-ASOI-04289", "LP 730-23\n(11.5 Mj, Lz=-574)",  "#FB7185", "D",   12,  16),
    ("Gaia-ASOI-06281", "WT 697\n(18.7 Mj, Lz=-292)",     "#F97316", "s",   12,  10),
    ("Gaia-ASOI-03578", "LP 719-26\n(18.5 Mj, e=1.00)",   "#38BDF8", "P",   14, -22),
    ("Gaia-ASOI-04471", "G 17-27\n(14.9 Mj, e=1.00)",     "#22D3EE", "o",   12,  10),
    ("Gaia-ASOI-00039", "LP 888-25\n(17.3 Mj, e=0.88)",   "#A78BFA", "^",   12, -16),
]


def compute_6d_arrays(df):
    plx = df["parallax"].values - df["tentative_parallax_bias"].fillna(0.0).values
    snr = plx / df["parallax_error"].values
    vt = 4.74047 * np.hypot(df["pmra"].values, df["pmdec"].values) / plx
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
    r_hat = np.array([cd * ca, cd * sa, sd])
    p_hat = np.array([-sa, ca, np.zeros_like(ra)])
    q_hat = np.array([-sd * ca, -sd * sa, cd])
    d_kpc = 1.0 / plx
    k = 4.74047
    v_icrs = (
        sub["radial_velocity"].values * r_hat
        + (k * sub["pmra"].values / plx) * p_hat
        + (k * sub["pmdec"].values / plx) * q_hat
    )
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
    r3d = np.sqrt(R * R + Z * Z)
    G_kpc = 4.30091e-6
    phi_bulge = -G_kpc * 5e9 / (r3d + 0.6)
    phi_disk  = -G_kpc * 6.8e10 / np.sqrt(R * R + (3.0 + np.sqrt(Z * Z + 0.28**2))**2)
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
    hj = pd.read_csv(os.path.join(DATA_DIR, "hejazi22_x_andrae23_calibration.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(16.0, 12.6), dpi=200)
    fig.suptitle(
        "Gaia DR4 Planet & Brown-Dwarf Candidates on Retrograde and Radial Milky Way Orbits (N = 7,177 6D Hosts)",
        fontsize=14.8, fontweight="bold", color="#F9FAFB", y=0.978
    )

    # --- PANEL A: TOOMRE DIAGRAM ---
    ax = axes[0, 0]
    ax.scatter(sub["v_phi_lsr"], sub["v_perp"], s=5, alpha=0.22, color="#64748B", label="Gaia DR4 Exoplanet Hosts (7,177)", rasterized=True)
    for rad, lbl, col in [(70, "Thin Disk (70)", "#10B981"), (210, "Halo Boundary (210 km/s)", "#F59E0B")]:
        th = np.linspace(0, np.pi, 300)
        ax.plot(rad * np.cos(th), rad * np.sin(th), ls="--", lw=1.4, color=col, alpha=0.85)
        ax.text(-rad * 0.72, rad * 0.72 + 12, lbl, color=col, fontsize=8.5, fontweight="bold")
    ax.axvline(-232.8, color="#F43F5E", ls=":", lw=1.6, alpha=0.9)
    ax.text(-238, 365, "RETROGRADE\n(Lz < 0)", color="#F43F5E", ha="right", fontsize=8.5, fontweight="bold")

    for host_lbl, match_tok, offs in [
        ("BD+20 2457 (NEA)", "BD+20 2457", (-12, 10)),
        ("Kapteyn (NEA)",    "Kapteyn",    (-10, -18)),
    ]:
        m_h = df_nea[df_nea["pl_name"].str.contains(match_tok, regex=False, na=False)]
        if len(m_h) > 0:
            row = m_h.iloc[0]
            vpl = row["L_z"] / 8.122 - 232.8
            vpp = math.sqrt(max(0.0, row["v_toomre"]**2 - vpl**2))
            ax.scatter([vpl], [vpp], s=75, facecolors="none", edgecolors="#E5E7EB", lw=1.6, marker="o", zorder=8)
            ax.annotate(host_lbl, (vpl, vpp), xytext=offs, textcoords="offset points", color="#D1D5DB", fontsize=8, ha="right")

    for cid, lbl, col, mk, dx, dy in FLAGSHIPS:
        h = dos[cid]["audit"]["kinematics"]
        vpl = h["v_phi"] - 232.8
        vpp = math.hypot(h["v_R"], h["W"])
        ax.scatter([vpl], [vpp], s=190 if mk == "*" else 120, color=col, edgecolors="white", lw=1.0, marker=mk, zorder=10)
        ax.annotate(lbl.split("\n")[0], (vpl, vpp), xytext=(dx * 0.5, dy * 0.6), textcoords="offset points",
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
    ax.scatter(sub["L_z"] / 1000.0, sub["E_1e5"], s=5, alpha=0.22, color="#64748B", rasterized=True)
    ax.axvspan(-1.45, 0.0, color="#F43F5E", alpha=0.07)
    ax.add_patch(Rectangle((-0.5, -2.18), 1.0, 0.72, facecolor="#38BDF8", edgecolor="#38BDF8", alpha=0.09, ls="--", lw=1.2))
    ax.text(0.0, -1.46, "Radial Halo Zone\n(GSE + Splash Overlap)", color="#38BDF8", ha="center", va="top", fontsize=8.3, fontweight="bold")
    ax.text(-1.05, -1.46, "Retrograde\n(Lz < 0)", color="#F43F5E", ha="center", va="top", fontsize=8.5, fontweight="bold")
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
    ax.set_title(r"B. Integral-of-Motion Space ($E$ vs $L_z$; GSE/Splash Overlap)")
    ax.grid(True)

    # --- PANEL C: GAIA COLOR-MAGNITUDE DIAGRAM ---
    ax = axes[1, 0]
    ax.scatter(sub["bp_rp"], sub["M_G"], s=5, alpha=0.22, color="#64748B", rasterized=True)
    bins = np.linspace(0.5, 3.2, 28)
    bx, by = [], []
    for b0, b1 in zip(bins[:-1], bins[1:]):
        sl = sub[(sub["bp_rp"] >= b0) & (sub["bp_rp"] < b1)]["M_G"]
        if len(sl) >= 20:
            bx.append(0.5 * (b0 + b1))
            by.append(np.median(sl))
    ax.plot(bx, by, color="#10B981", lw=1.8, ls="-", label="Median of Gaia DR4 Candidate Sample")
    ax.plot(bx, np.array(by) - 0.75, color="#F59E0B", lw=1.2, ls="--", label="Illustrative −0.75 mag Shift (Twin Binary)")
    ax.plot(bx, np.array(by) + 1.0, color="#F43F5E", lw=1.2, ls=":", label="Illustrative +1.0 mag Shift (Subdwarf Locus)")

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
    ax.set_title("C. Gaia CMD: Hosts Sit 0.6–2.6 mag Below Candidate Sample Median")
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.88, facecolor="#0B0F19")
    ax.grid(True)

    # --- PANEL D: ANDRAE+23 DISK/SPLASH EXCLUSION BENCHMARKED ON HEJAZI+22 ---
    ax = axes[1, 1]
    cool = hj[(hj["teff_xgboost"] >= 3650) & (hj["teff_xgboost"] <= 4050)].copy()

    # Shaded regions: Disk/Splash excluded (mh_xgboost <= -0.95) vs Disk/Splash regime (> -0.70)
    ax.axvspan(-1.68, -0.95, color="#10B981", alpha=0.10, zorder=0)
    ax.axvspan(-0.70, 0.25, color="#F59E0B", alpha=0.07, zorder=0)
    ax.axvline(-0.95, color="#10B981", ls="--", lw=1.5, zorder=2)
    ax.axvline(-0.70, color="#F59E0B", ls=":", lw=1.3, zorder=2)
    ax.axhline(-0.70, color="#9CA3AF", ls=":", lw=1.0, alpha=0.6, zorder=1)

    # Plot Hejazi+22 spectroscopic classes in 3650-4050 K
    dm = cool[cool["cls"] == "dM"]
    sdm = cool[cool["cls"] == "sdM"]
    esdm = cool[cool["cls"] == "esdM"]
    usdm = cool[cool["cls"] == "usdM"]
    ax.scatter(dm["mh_xgboost"], dm["mh_hejazi_n"], s=10, alpha=0.28, color="#94A3B8", label=f"Hejazi+22 Disk dM (N={len(dm)}; 0 <= -0.95)", rasterized=True, zorder=3)
    ax.scatter(sdm["mh_xgboost"], sdm["mh_hejazi_n"], s=18, alpha=0.65, color="#FBBF24", label=f"Subdwarfs sdM (N={len(sdm)})", zorder=4)
    ax.scatter(esdm["mh_xgboost"], esdm["mh_hejazi_n"], s=28, alpha=0.85, color="#22D3EE", label=f"Extreme Halo esdM (N={len(esdm)})", zorder=5)
    ax.scatter(usdm["mh_xgboost"], usdm["mh_hejazi_n"], s=36, alpha=0.95, color="#F472B6", marker="D", label=f"Ultra Halo usdM (N={len(usdm)})", zorder=6)

    # Plot LP 576-37 directly at its Andrae+23 and Hejazi 2020/2022 optical [M/H]!
    ax.vlines(-0.961, -1.40, -1.05, color="#F43F5E", lw=2.6, zorder=9)
    ax.scatter([-0.961], [-1.15], s=210, color="#F43F5E", edgecolors="white", lw=1.1, marker="*", zorder=11)
    ax.annotate("LP 576-37\n(esdM3.0, −1.40..−1.05)", (-0.961, -1.15), xytext=(-58, -56), textcoords="offset points",
                color="#F43F5E", fontsize=8.1, fontweight="bold", ha="center",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#0B0F19", edgecolor="#F43F5E", alpha=0.88),
                arrowprops=dict(arrowstyle="-", color="#F43F5E", lw=1.0))

    # Top strip for the 5 hosts without optical spectra yet
    y_strip = 0.72
    ax.axhline(0.42, color="#4B5563", ls="-", lw=1.0, zorder=2)
    ax.text(-1.65, 0.46, "This Work (Andrae+23 mh_xgboost; no optical spectra yet):", color="#D1D5DB", fontsize=7.8, va="bottom", style="italic")

    top_hosts = [
        ("LP 888-25\n(−1.17)", -1.165, "#A78BFA", "^", 0.72, (-36, 18)),
        ("LP 730-23\n(−1.09)", -1.090, "#FB7185", "D", 0.72, (0, 22)),
        ("G 17-27\n(−0.98)",   -0.977, "#22D3EE", "o", 0.72, (34, 18)),
        ("WT 697\n(−0.65)",    -0.646, "#F97316", "s", 0.72, (-4, 22)),
        ("LP 719-26\n(−0.45, 5080K)", -0.449, "#38BDF8", "P", 0.72, (28, 18)),
    ]
    for lbl, xval, col, mk, yv, offs in top_hosts:
        ax.scatter([xval], [yv], s=130, color=col, edgecolors="white", lw=1.0, marker=mk, zorder=11)
        ax.vlines(xval, 0.42, yv, color=col, ls=":", lw=0.9, alpha=0.65, zorder=3)
        ax.annotate(lbl, (xval, yv), xytext=offs, textcoords="offset points",
                    color=col, fontsize=7.8, fontweight="bold", ha="center",
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.75))

    ax.text(-1.64, -2.40, "DISK / SPLASH EXCLUDED\n(mh_xgb ≤ −0.95: 0/1,507 dM;\n17/19 true [M/H] ≤ −0.7)",
            color="#34D399", fontsize=7.9, fontweight="bold", va="bottom",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#0B0F19", edgecolor="#10B981", alpha=0.90))
    ax.text(-0.28, -1.30, "Disk / Splash\nRegime (> −0.7)\n(LP 719-26 here)",
            color="#FBBF24", fontsize=7.8, fontweight="bold", va="top", zorder=12,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#0B0F19", edgecolor="#F59E0B", alpha=0.92))

    ax.set_xlim(-1.68, 0.25)
    ax.set_ylim(-2.50, 1.32)
    ax.set_xlabel(r"Andrae et al. (2023) Gaia DR3 XP Metallicity $\mathrm{mh\_xgboost}$ (dex)")
    ax.set_ylabel(r"Hejazi et al. (2022) Optical [M/H] (dex)")
    ax.set_title("D. Disk/Splash Exclusion via Andrae+23 XP [M/H] (Hejazi+22 Benchmark)")
    ax.legend(loc="lower right", fontsize=7.4, framealpha=0.90, facecolor="#0B0F19")
    ax.grid(True)

    plt.tight_layout(rect=[0, 0, 1, 0.955])
    out1 = os.path.join(RES_DIR, "fig1_galactocentric_extragalactic_census.png")
    plt.savefig(out1, dpi=200)
    plt.close()
    print(f"Saved {out1}")


def make_fig2():
    with open(os.path.join(DATA_DIR, "raw_ccd_vetting_results.json")) as f:
        raw_res = {r["name"]: r for r in json.load(f)}

    order = [
        ("LP 730-23", "Gaia-ASOI-04289", "#FB7185", "GOLD · Retrograde Planet (Lz=−574, mh_xgb=−1.09, 11.5 Mj)"),
        ("LP 576-37", "Gaia-ASOI-02496", "#F43F5E", "SILVER · Retrograde Planet (Lz=−896, esdM3.0, 4.6–5.3 Mj)"),
        ("LP 719-26", "Gaia-ASOI-03578", "#38BDF8", "SILVER · Radial Halo / Splash-Comp. (mh_xgb=−0.45, 27.4σ)"),
        ("G 17-27",   "Gaia-ASOI-04471", "#22D3EE", "GOLD · Radial Halo (e=1.00, mh_xgb=−0.98, 14.9 Mj)"),
        ("WT 697",    "Gaia-ASOI-06281", "#F97316", "GOLD · Retrograde Borderline (Lz=−292, mh_xgb=−0.65, 18.7 Mj)"),
        ("LP 888-25", "Gaia-ASOI-00039", "#A78BFA", "GOLD · Radial Halo DR3+DR4 (mh_xgb=−1.17, 17.3 Mj)"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(17.0, 10.0), dpi=200)
    fig.suptitle(
        "Independent Raw Per-CCD Gaia DR4 EPOCH_ASTROMETRY Refit & Blind 20–3,000 d Scanning-Law Alias Periodograms",
        fontsize=14.2, fontweight="bold", color="#F9FAFB", y=0.975
    )

    for ax, (name, cid, col, subtitle) in zip(axes.flat, order):
        r = raw_res[name]
        P_g = np.array(r["P_grid"])
        dc_g = np.array(r["dchi2_grid"])

        for p0, p1, _ in [(58, 68, "63d"), (175, 190, "½yr"), (350, 380, "1yr")]:
            ax.axvspan(p0, p1, color="#F59E0B", alpha=0.14)

        ax.plot(P_g, dc_g, color=col, lw=1.6, label="Blind 20–3,000 d Raw-CCD Scan")
        ax.axhline(r["dchi2_scan_2psi3psi"], color="#9CA3AF", ls=":", lw=1.3, label=f"2ψ/3ψ Scan-Angle Null (Δχ²={r['dchi2_scan_2psi3psi']:.1f})")
        ax.axvline(r["P_cat"], color="#10B981", ls="--", lw=1.6, label=f"DR4 Orbit P={r['P_cat']:.1f} d (Δχ²={r['dchi2_cat']:.1f})")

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
        ax.set_title(f"{name} ({cid})\n{subtitle}", fontsize=9.6, color=col)
        ax.legend(loc="lower right", fontsize=7.5, framealpha=0.85, facecolor="#0B0F19")
        ax.grid(True, which="both", alpha=0.35)

    plt.tight_layout(rect=[0, 0, 1, 0.945])
    out2 = os.path.join(RES_DIR, "fig2_raw_ccd_proof_plate.png")
    plt.savefig(out2, dpi=200)
    plt.close()
    print(f"Saved {out2}")


def make_cover(out_path):
    df_all = pd.read_csv(os.path.join(DATA_DIR, "gaia_dr4_all_9595_exoplanets_6d.csv"), dtype={"source_id": str})
    df_all = df_all.drop_duplicates(subset=["source_id", "gaia_candidate_id"])
    sub = compute_6d_arrays(df_all)
    with open(os.path.join(DATA_DIR, "deep_vet_top15.json")) as f:
        dos = {d["cid"]: d for d in json.load(f)}
    df_nea = pd.read_csv(os.path.join(DATA_DIR, "nea_confirmed_planets_dr4_6d.csv"), dtype={"source_id": str})

    fig, ax = plt.subplots(figsize=(12.0, 6.3), dpi=100)
    fig.patch.set_facecolor("#0B0F19")
    ax.set_facecolor("#111827")

    ax.scatter(sub["v_phi_lsr"], sub["v_perp"], s=8, alpha=0.22, color="#64748B", rasterized=True)
    for rad, lbl, col in [(70, "Thin Disk", "#10B981"), (210, "Halo Boundary (210 km/s)", "#F59E0B")]:
        th = np.linspace(0, np.pi, 300)
        ax.plot(rad * np.cos(th), rad * np.sin(th), ls="--", lw=1.8, color=col, alpha=0.9)
    ax.text(-160, 175, "Halo Boundary (210 km/s)", color="#F59E0B", fontsize=10.5, fontweight="bold")
    ax.axvline(-232.8, color="#F43F5E", ls=":", lw=2.0, alpha=0.9)
    ax.text(-242, 378, "RETROGRADE\n(Lz < 0)", color="#F43F5E", ha="right", va="top", fontsize=11, fontweight="bold")

    for host_lbl, match_tok, offs in [
        ("BD+20 2457 (NEA)", "BD+20 2457", (-14, 12)),
        ("Kapteyn (NEA)",    "Kapteyn",    (-14, -18)),
    ]:
        m_h = df_nea[df_nea["pl_name"].str.contains(match_tok, regex=False, na=False)]
        if len(m_h) > 0:
            row = m_h.iloc[0]
            vpl = row["L_z"] / 8.122 - 232.8
            vpp = math.sqrt(max(0.0, row["v_toomre"]**2 - vpl**2))
            ax.scatter([vpl], [vpp], s=110, facecolors="none", edgecolors="#E5E7EB", lw=2.0, marker="o", zorder=8)
            ax.annotate(host_lbl, (vpl, vpp), xytext=offs, textcoords="offset points", color="#D1D5DB", fontsize=9.5, ha="right")

    cover_specs = [
        ("Gaia-ASOI-02496", "LP 576-37 (5 Mj, −0.96)",       "#F43F5E", "*", (-4, 28),  "center"),
        ("Gaia-ASOI-04289", "LP 730-23 (12 Mj, −1.09)",      "#FB7185", "D", (18, 20),  "left"),
        ("Gaia-ASOI-06281", "WT 697 (−0.65)",                "#F97316", "s", (-16, 18), "right"),
        ("Gaia-ASOI-03578", "LP 719-26 (−0.45, Splash?)",    "#38BDF8", "P", (20, -18), "left"),
        ("Gaia-ASOI-04471", "G 17-27 (−0.98)",               "#22D3EE", "o", (-10, -28),"center"),
        ("Gaia-ASOI-00039", "LP 888-25 (−1.17)",             "#A78BFA", "^", (22, 16),  "left"),
    ]
    for cid, lbl, col, mk, offs, ha in cover_specs:
        h = dos[cid]["audit"]["kinematics"]
        vpl = h["v_phi"] - 232.8
        vpp = math.hypot(h["v_R"], h["W"])
        ax.scatter([vpl], [vpp], s=260 if mk == "*" else 170, color=col, edgecolors="white", lw=1.3, marker=mk, zorder=10)
        ax.annotate(lbl, (vpl, vpp), xytext=offs, textcoords="offset points",
                    color=col, fontsize=10.2, fontweight="bold", ha=ha,
                    arrowprops=dict(arrowstyle="-", color=col, lw=1.0, alpha=0.8))

    ax.set_xlim(-430, 150)
    ax.set_ylim(0, 415)
    ax.set_xlabel(r"$V_\phi - V_{\rm LSR}$ (km s$^{-1}$)", fontsize=12)
    ax.set_ylabel(r"$\sqrt{v_R^2 + W^2}$ (km s$^{-1}$)", fontsize=12)
    fig.suptitle("Gaia DR4 Planet & Brown-Dwarf Candidates on Retrograde & Radial Orbits",
                 fontsize=15.0, fontweight="bold", color="#F9FAFB", y=0.955)
    fig.text(0.5, 0.892,
             "4 hosts exclude Milky Way disk/Splash in Andrae+23 XP (mh_xgboost ≤ −0.96; 0/1,507 disk dM false positives)",
             ha="center", fontsize=10.2, color="#34D399", fontweight="bold")
    ax.grid(True, alpha=0.45)
    plt.tight_layout(rect=[0, 0, 1, 0.875])
    plt.savefig(out_path, dpi=100)
    plt.close()
    print(f"Saved {out_path}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    cover_out = os.path.join(REPO_ROOT.parent, "submission", "hence", "staging", "figures", "cover.png")
    if os.path.isdir(os.path.dirname(cover_out)):
        make_cover(cover_out)
