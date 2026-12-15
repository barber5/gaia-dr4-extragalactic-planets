# Six Planet & Brown-Dwarf Candidates Around Stars on Retrograde or Highly Radial Milky Way Orbits

**Live Entries:** [SkyDex (`extragalactic-origin-host-planets` Hunt)](https://skydex.org/gaia-dr4-extragalactic-lp-730-23) · [Hence Finding](https://www.hence.pub/f/26d9501c-37c3-4e53-ac2a-8d43c0e735ae)

An all-sky 6D Galactocentric kinematic, chemical, and raw per-CCD astrometric vetting census of all **9,595 ESA Gaia DR4 exoplanet candidates** (`gaiadr4.gaia_exoplanet_candidates`), identifying **6 previously unreported planet and low-mass brown-dwarf candidates orbiting stars on retrograde ($L_z < 0$) or highly radial ($e \ge 0.88$) Milky Way halo orbits** — benchmarked against the entire NASA Exoplanet Archive (`5,465` confirmed planets with Gaia DR4 6D kinematics, of which only **2** contested hosts occupy the kinematic halo).

> **v1.2.0 Disk/Splash Exclusion via Andrae+23 XP `[M/H]` (2026-12-15):** Following Rohan Naidu's suggestion to exclude the Milky Way disk(s)/Splash (`[Fe/H] > -0.7`, Belokurov et al. 2020) using coarse data-driven Gaia DR3 XP metallicities, we queried **Andrae, Rix & Chandra (2023)** (`external.xgboost_table1`) plus APOGEE DR17, GALAH DR4, LAMOST DR9, Gaia-ESO, and RAVE DR6 (`0` spectroscopic survey hits for all 6 hosts) and empirically benchmarked `mh_xgboost` against **`2,956` Hejazi et al. (2022) M dwarfs/subdwarfs** (`1,720` in `3650–4050 K`, where **`0 / 1,507` (`0.00%`)** disk `dM` stars reach `mh_xgboost ≤ -0.95` and **`17 / 19` (`89.5%`)** in Hejazi's reliable `Teff ≤ 3550 K` range have true optical `[M/H] ≤ -0.70`, median `-1.20`). This cleanly splits our six hosts: **four exclude the disk/Splash** (`LP 888-25` `-1.165`, `LP 730-23` `-1.090`, `G 17-27` `-0.977`, `LP 576-37` `-0.961` + Hejazi optical `-1.05` to `-1.40` `esdM3.0`), **`WT 697`** (`-0.646`) sits on the boundary, and warm K-dwarf **`LP 719-26`** (`-0.449`; Zhang+23 `-0.40`, RVS ANN `-0.42`) falls squarely in the Milky Way Splash metallicity regime (`> -0.7`). *(None of the six passes ESA DR4 medium-quality RVS cuts; high-resolution spectroscopy remains needed to pinpoint individual progenitor galaxies.)*

![All-Sky Gaia DR4 Halo Orbit Exoplanet Census](results/fig1_galactocentric_extragalactic_census.png)

---

## Key Findings

Using bias-corrected Gaia DR4 parallaxes (`plx_corr = parallax - tentative_parallax_bias`), 6D Galactocentric orbit integration, independent raw per-CCD ESA Gaia DR4 `EPOCH_ASTROMETRY` (`DATA_STRUCTURE=DATAMODEL_STANDARD`) refits + blind `20–3,000 d` scanning-law alias scans, equal-mass twin-binary RV falsification, and optical cutout checks (`LS-DR10` / `PS1`):

| Tier | Star (`Gaia-ASOI`) | Gaia DR4 `source_id` | `d` (`G`) | Galactic Orbit (`L_z`, `v_Toomre`, `e`) | Andrae+23 `mh_xgboost` & Chemistry Status (0 APOGEE/GALAH/LAMOST) | Orbit (`P`, `M_2`) | Independent Raw-CCD & Twin-Binary Proof |
|---|---|---|---|---|---|---|---|
| **GOLD** | **LP 730-23** (`Gaia-ASOI-04289`) | `3760531703472052352` | `147 pc` (`15.13`) | **Retrograde** (`L_z = -574`, `v_T = 322 km/s`, `e = 0.82`) | **`mh_xgb = -1.090`** (`3941 K`) — **Disk/Splash excluded** (`0/1,507 dM ≤ -0.95`); RVS flagged; 2MASS `J-H = 0.486` | `P = 1,260.9 d`, **`M_2 = 11.5–12.0 M_Jup`** (`<13 M_Jup`) | `488` AL CCDs (`0` MP/bl), blind `#1` = `1,251 d`, `Δχ² = 122.7`, joint `2ψ/3ψ` resid `4.4`, `H1=13.8σ/H2=14.3σ`, ESA `T1` `p_dark=98.9%` |
| **GOLD** | **LP 888-25** (`Gaia-ASOI-00039`) | `5055723587443420928` | `137 pc` (`14.61`) | **Highly Radial** (`L_z = +468`, `v_T = 330 km/s`, `e = 0.88`) | **`mh_xgb = -1.165`** (`3923 K`) — **Disk/Splash excluded** (most metal-poor primary in Andrae+23); RVS flagged | `P = 516.4 d` (`3.7` orbits, DR3+DR4), `M_2 = 17.3–17.8 M_Jup` | `945` AL CCDs, blind `#1` = `518.1 d`, `Δχ² = 395.9` (+236 over `#2`), joint `2ψ/3ψ` resid `2.7`, `H1=18.5σ/H2=17.9σ`, ESA `T1` |
| **GOLD** | **G 17-27** (`Gaia-ASOI-04471`) | `4354390509300721536` | `87 pc` (`13.19`) | **Highly Radial** (`L_z = +135`, `v_T = 334 km/s`, `e = 1.00`) | **`mh_xgb = -0.977`** (`3965 K`) — **Disk/Splash excluded**; RVS `[M/H] = -1.16` (fails MQ `3800 K` cut; `ap_chem [Ca/Fe]` excluded) | `P = 244.1 d` (`6.9` orbits), `M_2 = 14.9–15.3 M_Jup` | `768` AL CCDs, blind `#1` = `244.1 d`, `Δχ² = 468.7`, joint `2ψ/3ψ` resid `2.1`, **twin binary >12σ ruled out** (`K_1=8.1` vs `rv_err=0.62 km/s`), ESA `T1` |
| **SILVER** | **LP 576-37** (`Gaia-ASOI-02496`) | `1732989587058316800` | `71 pc` (`15.39`) | **Strongly Retrograde** (`L_z = -896`, `v_T = 362 km/s`, `e = 0.67`) | **`mh_xgb = -0.961`** (`3844 K`) + **Hejazi+20/22 `esdM3.0` optical `−1.05..−1.40`** — **Disk/Splash excluded** (`[α/Fe]` fit-dependent) | `P = 1,776.1 d`, **`M_2 = 4.6–5.3 M_Jup`** (planet!) | `490` AL CCDs, `Δχ² = 226.0`, `H1=13.8σ/H2=18.4σ`, `exo_hrd_p=0.76`. *Caveat:* `1.05` orbits covered (`P_err=246 d`), needs RV/DR5 |
| **GOLD** | **WT 697** (`Gaia-ASOI-06281`) | `6423042162885872768` | `127 pc` (`14.67`) | **Retrograde** (`L_z = -292`, `v_tan = 391 km/s`, `e = 1.00`) | **`mh_xgb = -0.646`** (`3732 K`) — **Borderline** (near `−0.7` Splash floor; RVS flagged) | `P = 298.0 d` (`6.2` orbits), `M_2 = 18.6–18.7 M_Jup` | `1,023` AL CCDs, blind `#1` = `298.3 d`, `Δχ² = 319.0`, `2ψ/3ψ` null `1.1`, **twin binary >7σ ruled out** (`K_1=12.4` vs `rv_err=1.65 km/s`), ESA `T1` |
| **SILVER** | **LP 719-26** (`Gaia-ASOI-03578`) | `2994823009799571584` | `205 pc` (`12.64`) | **Highly Radial** (`L_z = +196`, `v_T = 231 km/s`, `e = 1.00`, `z_max = 19.9 kpc`) | **`mh_xgb = -0.449`** (`5080 K`), Zhang+23 `−0.40`, RVS ANN `−0.42` — **Splash-compatible (`> −0.7`)**; RVS `[α/Fe]` spans `−0.04..+0.34` | `P = 1,670.9 d` (`27.4σ`), `M_2 = 18.5 M_Jup` | `581` AL CCDs, `Δχ² = 441.3`, `H1=32.0σ/H2=23.1σ`, **twin binary >20σ ruled out** (`K_1=14.7` vs `rv_err=0.70 km/s, rv_gof=-0.18`). *Caveat:* `1.04` orbits (`e=0.79`) |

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
- **NASA Exoplanet Archive** (`pscomppars`), **SIMBAD**, **Andrae, Rix & Chandra (2023)** (`external.xgboost_table1`, Zenodo `7945154`), **Hejazi et al. (2020, 2022)**, **Zhang, Green & Rix (2023)**, **Hattori (2024)**, **2MASS**, **SkyMapper DR4**, **Legacy Surveys DR10**, and **Pan-STARRS DR2**.
- Code released under the [MIT License](LICENSE).
