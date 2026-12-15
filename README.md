# Gaia DR4 Extragalactic-Origin Exoplanet & Substellar Companion Census

**Live Entries:** [SkyDex (`extragalactic-origin-host-planets` Hunt)](https://skydex.org/gaia-dr4-extragalactic-lp-730-23) · [Hence Finding](https://www.hence.pub/f/26d9501c-37c3-4e53-ac2a-8d43c0e735ae)

An all-sky 6D Galactocentric kinematic, chemical, and raw per-CCD astrometric vetting census of all **9,595 ESA Gaia DR4 exoplanet candidates** (`gaiadr4.gaia_exoplanet_candidates`), identifying **6 previously unreported retrograde and Gaia-Sausage-Enceladus (GSE) extragalactic-origin exoplanet & substellar companion candidates** — benchmarked against the entire NASA Exoplanet Archive (`5,465` confirmed planets with Gaia DR4 6D kinematics, of which only **2** contested hosts sit in the kinematic halo).

![All-Sky Gaia DR4 Extragalactic Exoplanet Census](results/fig1_galactocentric_extragalactic_census.png)

---

## Key Findings

Using bias-corrected Gaia DR4 parallaxes (`plx_corr = parallax - tentative_parallax_bias`), full 6D Galactocentric orbit integration, clean-flag Gaia GSP-Spec `[M/H]` & `[α/Fe]` chemistry, equal-mass twin-binary RV falsification, and independent raw per-CCD ESA Gaia DR4 `EPOCH_ASTROMETRY` (`DATA_STRUCTURE=DATAMODEL_STANDARD`) refits + blind `20–3,000 d` scanning-law alias scans:

| Tier | Star (`Gaia-ASOI`) | Gaia DR4 `source_id` | `d` (`G`) | Accreted Orbit (`L_z`, `v_Toomre`, `e`) | Host Chemistry / Subdwarf Locus | Orbit (`P`, `M_2`) | Independent Raw-CCD & Twin-Binary Proof |
|---|---|---|---|---|---|---|---|
| **GOLD** | **LP 730-23** (`Gaia-ASOI-04289`) | `3760531703472052352` | `147 pc` (`15.13`) | **Retrograde** (`L_z = -574`, `v_T = 322 km/s`, `e = 0.82`) | Halo M0.5 subdwarf (`M_G = 9.30`, `[M/H] ≈ -1.86`) | `P = 1,260.9 d`, **`M_2 = 11.5–12.0 M_Jup`** (planet `<13 M_Jup`) | `488` AL CCDs (`0` MP/bl), blind `#1` = `1,251 d`, `Δχ² = 122.7`, joint `2ψ/3ψ` resid `4.4`, `H1=13.8σ/H2=14.3σ`, ESA `T1` `p_dark=98.9%` |
| **GOLD** | **G 17-27** (`Gaia-ASOI-04471`) | `4354390509300721536` | `87 pc` (`13.19`) | **Pure Radial GSE** (`L_z = +135`, `v_T = 334 km/s`, `e = 1.00`) | Clean GSP-Spec (`[M/H] = -1.16`, `[α/Fe] = +0.27`) | `P = 244.1 d` (`6.9` orbits), `M_2 = 14.9–15.3 M_Jup` | `768` AL CCDs, blind `#1` = `244.1 d`, `Δχ² = 468.7`, joint `2ψ/3ψ` resid `2.1`, **twin binary >12σ ruled out** (`K_1=8.1` vs `rv_err=0.62 km/s`), ESA `T1` |
| **GOLD** | **WT 697** (`Gaia-ASOI-06281`) | `6423042162885872768` | `127 pc` (`14.67`) | **Extreme Retrograde** (`L_z = -292`, `v_tan = 391 km/s`, `e = 1.00`) | Halo M-subdwarf (`M_G = 9.16`, `[M/H] ≈ -1.08`) | `P = 298.0 d` (`6.2` orbits), `M_2 = 18.6–18.7 M_Jup` | `1,023` AL CCDs, blind `#1` = `298.3 d`, `Δχ² = 319.0`, `2ψ/3ψ` null `1.1`, **twin binary >7σ ruled out** (`K_1=12.4` vs `rv_err=1.65 km/s`), ESA `T1` |
| **GOLD** | **LP 888-25** (`Gaia-ASOI-00039`) | `5055723587443420928` | `137 pc` (`14.61`) | **Radial GSE** (`L_z = +468`, `v_T = 330 km/s`, `e = 0.88`) | Halo M-subdwarf (`M_G = 8.93`, `[M/H] ≈ -1.79`) | `P = 516.4 d` (`3.7` orbits, DR3+DR4), `M_2 = 17.3–17.8 M_Jup` | `945` AL CCDs, blind `#1` = `518.1 d`, `Δχ² = 395.9` (+236 over `#2`), joint `2ψ/3ψ` resid `2.7`, `H1=18.5σ/H2=17.9σ`, ESA `T1` |
| **SILVER** | **LP 576-37** (`Gaia-ASOI-02496`) | `1732989587058316800` | `71 pc` (`15.39`) | **Most Retrograde** (`L_z = -896`, `v_T = 362 km/s`, `e = 0.67`) | Extreme M-subdwarf (`M_G = 11.14`, **2.0 mag below MS**) | `P = 1,776.1 d`, **`M_2 = 4.6–5.3 M_Jup`** (planet!) | `490` AL CCDs, `Δχ² = 226.0`, `H1=13.8σ/H2=18.4σ`, `exo_hrd_p=0.76`. *Caveat:* `1.05` orbits covered (`P_err=246 d`), needs RV/DR5 |
| **SILVER** | **LP 719-26** (`Gaia-ASOI-03578`) | `2994823009799571584` | `205 pc` (`12.64`) | **Pure Radial GSE** (`L_z = +196`, `v_T = 231 km/s`, `e = 1.00`) | **Clean Low-α GSE** (`[M/H] = -0.74`, `[α/Fe] = +0.18`) | `P = 1,670.9 d` (`27.4σ`), `M_2 = 18.5 M_Jup` | `581` AL CCDs, `Δχ² = 441.3`, `H1=32.0σ/H2=23.1σ`, **twin binary >20σ ruled out** (`K_1=14.7` vs `rv_err=0.70 km/s, rv_gof=-0.18`). *Caveat:* `1.04` orbits (`e=0.79`) |

All 6 flagship candidates returned **0 prior entries** across SIMBAD exoplanets, NASA Exoplanet Archive, SkyDex, Zenodo, and arXiv (verified 2026-12-14).

![Raw Per-CCD Gaia DR4 Epoch Astrometry Proof Plate](results/fig2_raw_ccd_proof_plate.png)

---

## Documented Exclusions & Controls

- **`Gaia-ASOI-06917` (`G 165-38`, `P = 371.6 d`)**: Held back as a `~1-year` alias-zone control (`semi_major_axis_h3 = NaN` in ESA `k1_a0`).
- **`Gaia-RVOI-00044` (`TYC 3039-527-1`, `SB1 P = 2.951 d`, `v_T = 270 km/s`)**: Gaia DR4 epoch photometry (`111` epochs) is flat to `2.79 mmag` (ruling out an EB/ellipsoidal variable), but solar metallicity (`[M/H] = -0.05`) and `T_eff = 6754 K` indicate a likely runaway/ejected disk F-star or halo blue straggler rather than an ancient accreted dwarf-galaxy star.
- **`Gaia-ASOI-05450` (`UCAC4 066-016486`, `G = 12.41`)**: Thick-disk/Splash control with an exact Gaia DR4 `nss_masses` planetary mass `M_2 = 4.29 [3.62–5.18] M_Jup` (`exo_hrd_p = 1.00`, GALAH `[Fe/H] = -0.45`).
- **`Gaia-ASOI-02222` (`EGGR 199`)** and **`Gaia-TROI-00640` (`TOI-7019`, `arXiv:2512.06069`)**: Excluded as previously reported prior literature.
- **Faint M-dwarf RVS RV outliers**: Candidates with `G > 15.5`, low tangential velocity (`v_tan < 80 km/s`), and spurious `|RV| > 200 km/s` were explicitly filtered out via `v_tan` cross-checks.

---

## Quick Offline Reproduction

Zero network calls are needed to verify all core results and regenerate the figures from the frozen ESA Gaia DR4 & NASA Exoplanet Archive datasets in `data/`:

```bash
pip install -r requirements.txt

# 1. Run offline verification (NEA 6D benchmark, raw-CCD refits, 2psi/3psi orthogonality, epoch photometry)
python3 scripts/verify_offline.py

# 2. Regenerate both publication figures
python3 scripts/generate_publication_figures.py
```

---

## Repository Contents

- `data/extragalactic_planet_candidates.csv` — Curated table of the 6 Gold/Silver flagship candidates + 3 documented controls.
- `data/gaia_dr4_all_9595_exoplanets_6d.csv` — Full ESA Gaia DR4 exoplanet candidate catalog (`9,586` unique entries).
- `data/nea_confirmed_planets_dr4_6d.csv` — NASA Exoplanet Archive confirmed planets cross-matched to Gaia DR4 6D kinematics (`5,465` planets).
- `data/epochs/*.csv` — Raw per-CCD ESA Gaia DR4 `EPOCH_ASTROMETRY` (7 hosts) and `EPOCH_PHOTOMETRY` (`TYC 3039-527-1`).
- `data/*.json` — Full kinematic, SIMBAD, ESA `k1_a0`, and raw-CCD periodogram audit trails.
- `scripts/` — End-to-end data acquisition, literature audit, raw-CCD refitting, offline verification, and plotting scripts.
- `results/` — Publication figures (`fig1_galactocentric_extragalactic_census.png`, `fig2_raw_ccd_proof_plate.png`).

---

## Data Credits & License

- **ESA Gaia DR4** (`gaiadr4.gaia_source`, `gaia_exoplanet_candidates`, `nss_two_body_orbit`, `nss_masses`, `nss_orbital_alternative_validation_criteria_k1_a0`, `ap_rvs`, `ap_chem`, DataLink `EPOCH_ASTROMETRY` & `EPOCH_PHOTOMETRY`).
- **NASA Exoplanet Archive** (`pscomppars`), **SIMBAD** (CDS/Harvard CfA mirror), and **ExoFOP-TESS**.
- Code released under the [MIT License](LICENSE).
