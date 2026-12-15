# Six Planet & Brown-Dwarf Candidates Around Stars on Retrograde or Highly Radial Milky Way Orbits

**Live Entries:** [SkyDex (`extragalactic-origin-host-planets` Hunt)](https://skydex.org/gaia-dr4-extragalactic-lp-730-23) · [Hence Finding](https://www.hence.pub/f/26d9501c-37c3-4e53-ac2a-8d43c0e735ae)

An all-sky 6D Galactocentric kinematic, chemical, and raw per-CCD astrometric vetting census of all **9,595 ESA Gaia DR4 exoplanet candidates** (`gaiadr4.gaia_exoplanet_candidates`), identifying **6 previously unreported planet and low-mass brown-dwarf candidates orbiting stars on retrograde ($L_z < 0$) or highly radial ($e \ge 0.88$) Milky Way halo orbits** — benchmarked against the entire NASA Exoplanet Archive (`5,465` confirmed planets with Gaia DR4 6D kinematics, of which only **2** contested hosts occupy the kinematic halo).

> **v1.1.0 Scientific Clarification (2026-12-15):** Following feedback from Rohan Naidu and an independent chemistry audit, we explicitly separate **kinematic selection** (retrograde / radial halo orbits) from **accreted vs. heated Milky Way ("Splash") origin**. None of the six hosts passes ESA Gaia DR4's recommended medium-quality spectroscopic RVS selection, `LP 719-26`'s RVS `[α/Fe]` 16th–84th percentile interval spans `-0.04` to `+0.34`, `G 17-27`'s calibrated `ap_chem [Ca/Fe]` lacks an uncalibrated underlying value and is excluded, and `LP 576-37`'s published optical spectrum (Hejazi et al. 2020/2022) confirms low metallicity while showing a `0.30 dex` model-dependent shift in `[α/Fe]` (`+0.425` → `+0.200` → `+0.125`). **The hosts' birthplaces (accreted dwarf galaxy vs. heated Milky Way Splash) remain open pending high-resolution spectroscopy.**

![All-Sky Gaia DR4 Halo Orbit Exoplanet Census](results/fig1_galactocentric_extragalactic_census.png)

---

## Key Findings

Using bias-corrected Gaia DR4 parallaxes (`plx_corr = parallax - tentative_parallax_bias`), 6D Galactocentric orbit integration, independent raw per-CCD ESA Gaia DR4 `EPOCH_ASTROMETRY` (`DATA_STRUCTURE=DATAMODEL_STANDARD`) refits + blind `20–3,000 d` scanning-law alias scans, equal-mass twin-binary RV falsification, and optical cutout checks (`LS-DR10` / `PS1`):

| Tier | Star (`Gaia-ASOI`) | Gaia DR4 `source_id` | `d` (`G`) | Galactic Orbit (`L_z`, `v_Toomre`, `e`) | Host Chemistry Status (All 6 Fail ESA DR4 MQ RVS Cut) | Orbit (`P`, `M_2`) | Independent Raw-CCD & Twin-Binary Proof |
|---|---|---|---|---|---|---|---|
| **GOLD** | **LP 730-23** (`Gaia-ASOI-04289`) | `3760531703472052352` | `147 pc` (`15.13`) | **Retrograde** (`L_z = -574`, `v_T = 322 km/s`, `e = 0.82`) | RVS flagged (withheld); `XP [M/H] = -0.76`; 2MASS `J-H = 0.486`, `ΔM_G = +1.34`; birthplace open | `P = 1,260.9 d`, **`M_2 = 11.5–12.0 M_Jup`** (`<13 M_Jup`) | `488` AL CCDs (`0` MP/bl), blind `#1` = `1,251 d`, `Δχ² = 122.7`, joint `2ψ/3ψ` resid `4.4`, `H1=13.8σ/H2=14.3σ`, ESA `T1` `p_dark=98.9%` |
| **GOLD** | **G 17-27** (`Gaia-ASOI-04471`) | `4354390509300721536` | `87 pc` (`13.19`) | **Highly Radial** (`L_z = +135`, `v_T = 334 km/s`, `e = 1.00`) | RVS `[M/H] = -1.16`, `[α/Fe] = +0.27 (+0.23..+0.30)` (fails MQ `T=3696K<3800K`; ANN `+0.14`); `ap_chem [Ca/Fe]` excluded; birthplace open | `P = 244.1 d` (`6.9` orbits), `M_2 = 14.9–15.3 M_Jup` | `768` AL CCDs, blind `#1` = `244.1 d`, `Δχ² = 468.7`, joint `2ψ/3ψ` resid `2.1`, **twin binary >12σ ruled out** (`K_1=8.1` vs `rv_err=0.62 km/s`), ESA `T1` |
| **GOLD** | **WT 697** (`Gaia-ASOI-06281`) | `6423042162885872768` | `127 pc` (`14.67`) | **Retrograde** (`L_z = -292`, `v_tan = 391 km/s`, `e = 1.00`) | RVS flagged (withheld); `XP [M/H] = -0.33`; 2MASS `J-H = 0.565`, `ΔM_G = +0.63`; birthplace open | `P = 298.0 d` (`6.2` orbits), `M_2 = 18.6–18.7 M_Jup` | `1,023` AL CCDs, blind `#1` = `298.3 d`, `Δχ² = 319.0`, `2ψ/3ψ` null `1.1`, **twin binary >7σ ruled out** (`K_1=12.4` vs `rv_err=1.65 km/s`), ESA `T1` |
| **GOLD** | **LP 888-25** (`Gaia-ASOI-00039`) | `5055723587443420928` | `137 pc` (`14.61`) | **Highly Radial** (`L_z = +468`, `v_T = 330 km/s`, `e = 0.88`) | RVS flagged (withheld); `XP [M/H] = -0.66`; 2MASS `J-H = 0.536`, `ΔM_G = +1.03`; birthplace open | `P = 516.4 d` (`3.7` orbits, DR3+DR4), `M_2 = 17.3–17.8 M_Jup` | `945` AL CCDs, blind `#1` = `518.1 d`, `Δχ² = 395.9` (+236 over `#2`), joint `2ψ/3ψ` resid `2.7`, `H1=18.5σ/H2=17.9σ`, ESA `T1` |
| **SILVER** | **LP 576-37** (`Gaia-ASOI-02496`) | `1732989587058316800` | `71 pc` (`15.39`) | **Strongly Retrograde** (`L_z = -896`, `v_T = 362 km/s`, `e = 0.67`) | RVS flagged (withheld); Hejazi+2020/2022 `esdM3.0` confirms low `[M/H]` (`-1.40` to `-1.05`) but `[α/Fe]` shifts with fit (`+0.425` → `+0.200` → `+0.125`); birthplace open | `P = 1,776.1 d`, **`M_2 = 4.6–5.3 M_Jup`** (planet!) | `490` AL CCDs, `Δχ² = 226.0`, `H1=13.8σ/H2=18.4σ`, `exo_hrd_p=0.76`. *Caveat:* `1.05` orbits covered (`P_err=246 d`), needs RV/DR5 |
| **SILVER** | **LP 719-26** (`Gaia-ASOI-03578`) | `2994823009799571584` | `205 pc` (`12.64`) | **Highly Radial** (`L_z = +196`, `v_T = 231 km/s`, `e = 1.00`, `z_max = 19.9 kpc`) | RVS `[M/H] = -0.74`, `[α/Fe] = +0.18 (-0.04..+0.34)` (fails MQ `T_hw=438K>375K`; ANN `+0.10`); Zhang+23 XP `-0.40`; SkyMapper raw `m_i=0.527`; birthplace open | `P = 1,670.9 d` (`27.4σ`), `M_2 = 18.5 M_Jup` | `581` AL CCDs, `Δχ² = 441.3`, `H1=32.0σ/H2=23.1σ`, **twin binary >20σ ruled out** (`K_1=14.7` vs `rv_err=0.70 km/s, rv_gof=-0.18`). *Caveat:* `1.04` orbits (`e=0.79`) |

All 6 flagship candidates returned **0 prior exoplanet/substellar listings** across SIMBAD, NASA Exoplanet Archive, ExoFOP-TESS, SkyDex, Zenodo, and arXiv (verified 2026-12-14).

![Raw Per-CCD Gaia DR4 Epoch Astrometry Proof Plate](results/fig2_raw_ccd_proof_plate.png)

![Optical Cutout Proper-Motion Track Check](results/fig3_pm_track_blend_audit.png)

---

## Documented Exclusions & Controls

- **`Gaia-ASOI-06917` (`G 165-38`, `P = 371.6 d`)**: Held back as a `~1-year` alias-zone control (`semi_major_axis_h3 = NaN` in ESA `k1_a0`).
- **`Gaia-RVOI-00044` (`TYC 3039-527-1`, `SB1 P = 2.951 d`, `v_T = 270 km/s`)**: Gaia DR4 epoch photometry (`111` epochs) is flat to `2.79 mmag` (ruling out an EB/ellipsoidal variable), but solar metallicity (`[M/H] = -0.05`) and `T_eff = 6754 K` indicate a likely runaway/ejected disk F-star or halo blue straggler.
- **`Gaia-ASOI-05450` (`UCAC4 066-016486`, `G = 12.41`)**: Thick-disk/Splash control with an exact Gaia DR4 `nss_masses` planetary mass `M_2 = 4.29 [3.62–5.18] M_Jup` (`exo_hrd_p = 1.00`, GALAH `[Fe/H] = -0.45`).
- **`Gaia-ASOI-02222` (`EGGR 199`)** and **`Gaia-TROI-00640` (`TOI-7019`, `arXiv:2512.06069`)**: Excluded as previously reported prior literature.
- **Faint M-dwarf RVS RV outliers (9 rejected)**: Candidates with `G > 15.5`, low tangential velocity (`v_tan < 80 km/s`), and spurious `|RV| > 200 km/s` were excluded via `v_tan` checks.

---

## Quick Offline Reproduction

Zero network calls are needed to verify all core results from the frozen ESA Gaia DR4 & NASA Exoplanet Archive datasets in `data/`:

```bash
pip install -r requirements.txt
python3 scripts/verify_offline.py
```

---

## Data Credits & License

- **ESA Gaia DR4** (`gaiadr4.gaia_source`, `gaia_exoplanet_candidates`, `nss_two_body_orbit`, `nss_masses`, `nss_orbital_alternative_validation_criteria_k1_a0`, `ap_rvs`, `ap_chem`, `ap_xp`, DataLink `EPOCH_ASTROMETRY` & `EPOCH_PHOTOMETRY`).
- **NASA Exoplanet Archive** (`pscomppars`), **SIMBAD**, **2MASS**, **SkyMapper DR4**, **Legacy Surveys DR10**, **Pan-STARRS DR2**, **Hejazi et al. (2020, 2022)**, **Zhang, Green & Rix (2023)**, and **Hattori (2024)**.
- Code released under the [MIT License](LICENSE).
