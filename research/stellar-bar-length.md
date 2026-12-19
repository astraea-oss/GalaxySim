# Length of the stellar bar

Research for [#33](https://github.com/astraea-oss/GalaxySim/issues/33) (map: [#3](https://github.com/astraea-oss/GalaxySim/issues/3); follows [#26](https://github.com/astraea-oss/GalaxySim/issues/26), which already ties the gas zones to measured positions, whatever the bar does).
Researched 2026-12-19. Sources are arXiv abstracts and full texts. Anything I derived myself, rather than read in a paper, is marked *(derived)*.

## Answer in one paragraph

**Keep the 5 kpc, 27° bar density as it is.** It reproduces the observed star counts: the red-clump excess that Wegg et al. (2015) traced to 5.0 ± 0.2 kpc is real, and Lucey et al. (2023) also see an overdensity out to ~4.8 kpc. What is still argued over is how much of that excess is the bar itself (stars on trapped x1 orbits) and how much is a spiral arm attached to its end. The "short bar" papers measure a **dynamical** length of ~3.2–4 kpc. They do not say the stars beyond it are missing. The debate is **not settled**:
- Vislosky et al. (2024) find a 3.6 kpc bar plus a moderate arm and a 5.2 kpc bar with weak arms fit Gaia DR3 equally well.
- Langford et al. (2026, MNRAS) find dynamical lengths of 3.2 kpc and 5.2–5.9 kpc consistent with APOGEE + Gaia data to within 5%.
- Jiménez-Arranz et al. (2026, submitted) still put the scatter in length, angle and pattern speed at ~20%, and find the kinematic length proxy used for the "4 kpc" estimate reads 0.3–1 kpc short in mocks.
- The review by Hunt & Vasiliev (2025) concludes that "most studies now favour R_b ≈ 4–5 kpc".

Current best values:
- **Half-length**: 5.0 ± 0.2 kpc photometric (Wegg 2015); 3.2–4 kpc dynamical (Lucey 2023; Zhang 2024; Langford 2026).
- **Bar angle**: α ≈ 25 ± 5° (Hunt & Vasiliev 2025); 28–33° for the long-bar component (Wegg 2015); 19–24° from Gaia disc kinematics (Gaia Collaboration, Drimmel et al. 2023; Jiménez-Arranz 2026).
- **Pattern speed**: Ω_b ≈ 33–41 km s⁻¹ kpc⁻¹, with most estimates converging on 35–40 (Hunt & Vasiliev 2025). Outliers: 24 ± 3 (Horta et al.), and 29.3 ± 2.3 after mock-calibrated bias correction (Jiménez-Arranz 2026).
- **Corotation**: R_CR ≈ 5.7–7.5 kpc (Sanders 2019: 5.7 ± 0.4; Portail 2017: 6.1 ± 0.5; Clarke & Gerhard 2022: 6.5–7.5).

**The repo-side finding matters more than the number.** `BAR_HALF_LENGTH_PC` does not set the bar's density at all. The density is a separate fit, `BAR_TAPER_END_PC` = 6300 in `model.rs`. What the constant does set is the **phase of the broad stellar arms at every radius**: shortening it to 3.5 kpc would rotate both arms by **73°** across the whole disc *(derived)*. So the recommendation is:
1. Leave the value at 5000 and document it as the *apparent* bar end.
2. Decouple the arm anchor from it before anyone tunes it.
3. Add three geometric checks (half-length, angle, profile) so a future change is gated by the scorecard.

## 1. What the literature says

### 1.1 Half-length

| Study | Value | What is measured |
|---|---|---|
| [Wegg, Gerhard & Portail 2015](https://arxiv.org/abs/1504.01401) (MNRAS, doi 10.1093/mnras/stv745) | **5.0 ± 0.2 kpc** (two-component bar); 4.6 ± 0.3 kpc for the thin bar alone | Face-on extent of the red-clump density (UKIDSS/2MASS/VVV/GLIMPSE). The value is the mean of four definitions (ellipticity drop, m=2 at 20% of its maximum, major/minor profiles within 30%, and the 1/e excess point), which give 4.73–5.23 kpc ([§ results, ar5iv](https://ar5iv.labs.arxiv.org/html/1504.01401)). The authors "presume that the bar ends in this region, possibly transitioning into the spiral arms" (l ≈ 26–30°). |
| [Hilmi et al. 2020](https://arxiv.org/abs/2003.05457) (MNRAS 497, 933) | Apparent length "fluctuate[s] on a dynamical timescale by up to 100%". Milky Way: "recent direct measurements may be overestimating its length by 1–1.5 kpc" | Cosmological simulations. When a spiral arm connects to a bar end, the measured length jumps. The Scutum–Centaurus arm is probably connected now. The same paper says the present pattern speed "may be 5–10 km/s/kpc smaller than its time-averaged value". |
| [Lucey et al. 2023](https://arxiv.org/abs/2206.01798) (MNRAS, doi 10.1093/mnras/stad406) | **≈3.5 kpc** dynamical (R_Freq); overdensity to ≈4.8 kpc | Integrates the orbits of ~210 000 APOGEE DR17 + Gaia eDR3 stars in trial potentials and keeps the self-consistent one. The abstract gives no uncertainty. Hunt & Vasiliev note that the visual extent of non-trapped orbits in that model is ~5 kpc. |
| [Vislosky et al. 2024](https://arxiv.org/abs/2312.03854) (MNRAS, accepted Dec 2023) | Best match R_b ≈ 3.6 kpc; data allow **~3 to ~5.2 kpc** | Gaia DR3 v_R(x,y) field compared with simulations. A short bar needs inner spirals of A₂/A₀ ≈ 0.25, a 5.2 kpc bar needs ≈ 0.1. Distance errors above 10–15% distort the bar's shape. |
| [Zhang et al. 2024](https://arxiv.org/abs/2406.06678) (MNRAS) | R_b ≈ **4.0 kpc** (no uncertainty given) | Gaia DR3 long-period variables. The length proxy is the radius where ⟨\|v_R/v_tot\|⟩ ≈ 0.3. |
| [Jiménez-Arranz et al. 2026](https://arxiv.org/abs/2604.18329) (submitted to A&A) | No Milky Way value | In mocks, the Zhang ⟨\|v_R/v_tot\|⟩ proxy **underestimated the true length by 0.3–1 kpc (10–24%)**, so they declined to apply it ([html §](https://arxiv.org/html/2604.18329v1)). Corrected by that bias, Zhang's 4.0 kpc would be ~4.3–5 kpc *(derived)*. |
| [Langford, Sanderson, Lucey & Hunt 2026](https://arxiv.org/abs/2605.12424) (MNRAS, doi 10.1093/mnras/stag1435) | "multiple bar lengths and pattern speeds are consistent with the data to within 5 percent" | Warm-ILR dynamical lengths of the best potentials: 3.24 kpc at Ω = 35.9; 5.19 kpc at 26.1; 5.94 kpc at 25.3 ([Table 2](https://arxiv.org/html/2605.12424v1)). The authors call the 3.2 kpc solution "more in line with most measurements" but apply no prior, and they fix the angle at 27°. |
| [Hunt & Vasiliev 2025](https://arxiv.org/abs/2501.04075) (New Astron. Rev. 100, 101721), review | "Most studies now favour R_b ≈ 4–5 kpc", disagreeing over the dynamical extent | §4.3, §4.8. Resolving short vs long "will likely require mapping the Milky Way's spiral structure into the inner Galaxy". |

**Why the papers disagree.** Wegg measures where the *stars* are. Lucey, Zhang and Langford measure how far the *trapped orbits* reach. Those are different quantities, and in a barred galaxy with an attached arm both can be right. For a static density model such as `gx_galaxy`, the photometric number is the one that constrains the output. The dynamical number would matter only for orbits, resonances or gas flow.

### 1.2 Bar angle

All from Hunt & Vasiliev 2025 §4.3.1 unless linked:
- [Wegg 2015](https://ar5iv.labs.arxiv.org/html/1504.01401): long bar 28–33° (fitted: 28.4° for one component, 29.1° thin, 30.0° super-thin). Its N-body bulge model is placed at 27°.
- Bland-Hawthorn & Gerhard 2016: 27 ± 2° (box/peanut bulge).
- Simion et al. 2021: 29 ± 3°.
- Bovy et al. 2019: 25°. Zhang et al. 2024: 25°.
- Gaia Collaboration, Drimmel et al. 2023 ([A&A 674, A37](https://arxiv.org/abs/2206.06207)): 19.2 ± 1.5°.
- [Jiménez-Arranz 2026](https://arxiv.org/html/2604.18329v1): 19–24° from Gaia DR3 RGB kinematics. Their own mocks show some of these estimators are biased by several degrees.
- Anders et al. 2019: ~40–45°. Queiroz et al. 2021: ~20°. The spread is driven by distance errors.

Working range: **α_b ≈ 25 ± 5°** (Hunt & Vasiliev). The model's 27° sits inside it, and near the box/peanut value the density model was built on.

### 1.3 Pattern speed and corotation

| Study | Ω_b (km s⁻¹ kpc⁻¹) | Corotation |
|---|---|---|
| [Portail et al. 2017](https://arxiv.org/abs/1608.07954) (M2M fit to bulge/bar) | 39.0 ± 3.5 | **6.1 ± 0.5 kpc** |
| [Sanders, Smith & Evans 2019](https://arxiv.org/abs/1903.02009) (continuity, VIRAC + Gaia DR2) | 41 ± 3 stat; systematics 5–10 | **5.7 ± 0.4 kpc** |
| [Bovy et al. 2019](https://arxiv.org/abs/1905.11404) (APOGEE + Gaia) | 41 ± 3 | n/a |
| [Leung et al. 2023](https://arxiv.org/abs/2204.12551) (same method, DR17) | 40.08 ± 1.78 | n/a (R₀ = 8.23 ± 0.12 kpc) |
| [Clarke & Gerhard 2022](https://arxiv.org/abs/2107.10875) (M2M grid vs VIRAC + Gaia) | 33.29 ± 1.81 | **6.5–7.5 kpc**; OLR 10.7–12.4 kpc |
| Gaia Collaboration, Drimmel et al. 2023 (via Hunt & Vasiliev) | 38.1 (+2.6/−2.0) | n/a |
| [Zhang et al. 2024](https://arxiv.org/abs/2406.06678) (continuity, LPVs) | 34.1 ± 2.4 | n/a |
| [Li et al. 2016](https://arxiv.org/abs/1603.09650) (gas (l,v) hydrodynamics) | 33 | n/a |
| [Horta, Petersen & Peñarrubia 2024](https://arxiv.org/abs/2402.07986) | 24 ± 3 (outlier) | 9.4–9.8 kpc; ℛ ≈ 1.8–2 |
| [Jiménez-Arranz 2026](https://arxiv.org/abs/2604.18329) | 43.7 ± 0.1 raw (upper limit); **29.3 ± 2.3** after a +14.4 ± 2.3 mock bias correction | n/a |

Consensus: Hunt & Vasiliev see "a definite trend towards a longer slower bar", with most estimates converging on **35–40**, inside a 34–42 cluster. Jiménez-Arranz conclude that "current measurements … are significantly affected by systematics". With a flat V_c of 230–235 km s⁻¹, Ω_b = 33–41 gives R_CR ≈ 5.6–7.1 kpc *(derived)*. Corotation/length ratios *(derived)*:
- 5 kpc bar: ℛ ≈ 1.1–1.4, a fast-to-moderate bar.
- 3.5 kpc bar: ℛ ≈ 1.6–2.0, a slow bar.

Wegg 2015 already noted that the bar cannot extend past corotation, which caps Ω_b at ≲ 45 for a 5 kpc bar. Every estimate above satisfies that cap.

### 1.4 Is it settled?

No. Both the 2026 papers that address it directly (Langford; Jiménez-Arranz) leave the length open. The two scenarios predict the same star counts near l ≈ 25–30° and differ in whether the stars there are on bar orbits or arm orbits. Better inner-disc distances (Gaia DR4/DR5, GaiaNIR) and mapping the inner spiral structure are named as the way to separate them.

## 2. What changing the half-length would touch in this repo

`BAR_HALF_LENGTH_PC` (`crates/gx_galaxy/src/morphology.rs:10`) and the bar density are **independent constants**:

| Use | Location | Effect of 5000 → 3500 |
|---|---|---|
| Phase of the broad stellar arms: `BAR_ANGLE − ln(R / BAR_HALF_LENGTH_PC) / tan(15.6°)` | `morphology.rs:407–409` | Rotates both arm crests by ln(5/3.5)/tan 15.6° = **73°** at *every* radius *(derived; 22° for 4.5 kpc, 46° for 4.0 kpc)*. The Model 19 arms ([spec](../specs/generator-model.md), "Model 19") are a Drimmel & Spergel (2001) K-band fit. Their crest was placed at the bar ends by construction, not fitted to tangent longitudes. The Sun-region and far-side arm/interarm pattern would move. |
| Inner start of the arm contrast (zero inside, smoothstep to full at 8 kpc) | `morphology.rs:453–462` | Arm contrast starts at 3.5 kpc and ramps over 3.5–8 kpc, overlapping the bar density between 3.5 and 6.3 kpc. Ring means are preserved, so the ring masses are unchanged. |
| Bar line exported to the map | `crates/gx_system/src/map.rs:399` (`bar_pc`) | Cosmetic. The Godot map draws a shorter bar. |
| Long-bar density | `crates/gx_galaxy/src/model.rs:109–114, 217–231` | **None.** `BAR_TAPER_END_PC` = 6300, `BAR_RADIAL_SCALE_PC` = 1191, `BAR_INNER_SCALE_PC` = 1516, `BAR_WIDTH_PC` = 626, `BAR_HEIGHT_PC` = 180, `LONG_BAR_DENSITY` = 50.45 came from fitting Portail et al. 2017 Fig. 21 along/across surface density over 0.9–6.3 kpc (Model 11, [spec](../specs/generator-model.md)). The taper (1 − (R/6300)⁸)² falls to 1/e at **5.6 kpc**. That is roughly Wegg's L_mod definition, so the density's own "length" is ~5–5.6 kpc *(derived)*. `BAR_HEIGHT_PC` is also used by `sectors.rs`, `gx_stats/src/structure.rs:109` and `map.rs:255,277`. |
| Inner-disc break | `model.rs` `INNER_DISK_BREAK_PC` = 5250, `INNER_DISK_TRANSITION_PC` = (4800, 7200) | None directly. These were fitted around the 5 kpc bar end (Model 23), so a shorter *density* bar would need them refitted against Lian and Chiu. |

**Scorecard** (`crates/gx_stats/src/structure.rs:96–147`, `reports/scorecard.json`). Three of its rows sample the arms through `disc_structure`, and only one is sensitive to a phase change:
- `along_across_12kpc`: density along ÷ across the bar axis at 12 kpc, reference 1.03, accepted [0.95, 1.10], Portail 2017. Now 1.39, **outside the range** and an open Phase 2 residual (PLAN.md). At 12 kpc, along vs across the bar axis mostly measures the **arm phase**, so a 73° rotation would move this row a lot. Fixing a residual by changing the bar length would be tuning the wrong parameter.
- `total_mass_12kpc` and `tail_decline` use 240-direction ring means and should barely move. The arm contrast has unit ring mean except near Sol.
- `giant_region_error` and `giant_height_error` (Gaia giants by region) and the Wu et al. red-clump directional check may move through the arm phase. None of them touches the bar.
- No scorecard row checks the bar's own length, angle or inner along/across profile. The Portail Fig. 21 fit lives only in the Python prototype benchmark (`prototype.galaxy_lab.structure_benchmark`, per the spec).

`crates/gx_galaxy/tests/golden.rs` hashes would change. Per project policy that is an alarm to re-baseline, not a blocker.

**Interstellar medium plan.** The bar end is where the *molecular ring* (4–6 kpc) and the *bar lanes* attach (GLOSSARY on `wayfinder/interstellar-medium-map`). #26 already decoupled the gas zones from the bar by tying them to measured positions, so a bar-length change does not move the gas.

## 3. Recommendation

1. **Do not shorten the bar density.** The star counts it reproduces exist whichever scenario is right. Shortening it would remove observed stars between 3.5 and 5 kpc, or force the arm model to carry them. The arm is a ±20% ring-mean-preserving modulation (`STELLAR_ARM_AMPLITUDE` = 0.20), which cannot produce the bar's along/across contrast. If the short-bar picture wins, the right change is to **relabel** the 3.5–5 kpc excess as an attached arm segment, with a separate density term. Total density stays the same. That is not worth doing until the debate settles.
2. **Keep `BAR_HALF_LENGTH_PC` = 5000 and `BAR_ANGLE` = 27°**, and add a doc comment saying it is the *photometric* half-length (Wegg 2015, 5.0 ± 0.2 kpc), not the dynamical one (3.2–4 kpc). 27° is inside every current range except the Gaia-kinematic 19–24°. Wegg's fitted long-bar angle (28–33°) suggests 28–29° would match the density slightly better, but that is within the scatter and not worth a hash change on its own.
3. **Decouple the arm anchor** (small refactor, behaviour-preserving): give `stellar_arm_phase` its own anchor constants, e.g. `STELLAR_ARM_ANCHOR_PC` = 5000 and an anchor azimuth. Changing the bar length then no longer rotates the arms. If the arm phase needs refitting for the `along_across_12kpc` residual, fit it against arm tangent longitudes (e.g. Drimmel & Spergel 2001) as its own parameter.
4. **Record a pattern speed for later use** (not consumed today): Ω_b = 37 ± 4 km s⁻¹ kpc⁻¹, R_CR = 6.3 ± 0.7 kpc *(derived from §1.3)*. Gas dynamics or moving groups (e.g. Hercules) would need it, and it keeps R_CR > R_b for the 5 kpc bar.
5. **Revisit** when Gaia DR4-based inner-disc work, or a follow-up to Langford 2026 that adds outside priors or varies the angle, breaks the 3.2 vs 5+ kpc degeneracy.

## 4. Proposed scorecard checks

Measure these on the model's face-on stellar surface density (bulge + long bar + discs, arms on), so they test the output and not the constants:

| Key (proposed) | Quantity | Reference | Accepted | Source | Note |
|---|---|---|---|---|---|
| `bar_half_length` | Bar half-length from the model's face-on density, using Wegg's definitions (mean of: m=2 amplitude at 20% of max; major/minor profiles within 30%; 1/e of the excess) | 5.0 kpc | **[4.4, 5.4]** | [Wegg et al. 2015](https://arxiv.org/abs/1504.01401) | Range spans the thin-bar value 4.6 ± 0.3 and Wegg's per-method spread (4.73–5.23). Photometric definition; do not compare with dynamical lengths. |
| `bar_angle` | Phase of the m=2 Fourier mode of face-on density, 1–4 kpc, from the Sun–GC line | 27° | **[20°, 33°]** | [Hunt & Vasiliev 2025](https://arxiv.org/abs/2501.04075) §4.3.1 (25 ± 5°); [Wegg 2015](https://arxiv.org/abs/1504.01401) (28–33°) | Low end covers Gaia DR3 kinematics (19–24°). |
| `bar_profile_inner` | Along ÷ across surface density at 3, 4 and 5 kpc (mean of opposing sides, log) | Portail Fig. 21 read-off at those radii | ±20% per radius (model choice) | [Portail et al. 2017, Fig. 21](https://arxiv.org/html/1608.07954#S9.F21) | Ports the Python Model 11 benchmark into the Rust scorecard. Use the reserved interleaved radii as held-out checks. This is the row that would actually gate a bar-length change. |
| `bar_mass` (optional) | Long-bar stellar mass | 5.4 × 10⁹ M☉ | ±15% (model choice) | [Portail 2017, Table 2](https://arxiv.org/abs/1608.07954) | Already a fit target (spec, Model 10). A row catches drift. |

Don't add a pattern-speed or corotation row: the model has no dynamics to measure them from. If a constant is introduced (recommendation 4), check its consistency instead: R_CR/R_b ∈ [1.0, 2.0].

## Sources

- Wegg, Gerhard & Portail 2015, MNRAS, [arXiv:1504.01401](https://arxiv.org/abs/1504.01401)
- Portail, Gerhard, Wegg & Ness 2017, MNRAS, [arXiv:1608.07954](https://arxiv.org/abs/1608.07954)
- Li, Gerhard, Shen, Portail & Wegg 2016, ApJ 824, 13, [arXiv:1603.09650](https://arxiv.org/abs/1603.09650)
- Sanders, Smith & Evans 2019, MNRAS, [arXiv:1903.02009](https://arxiv.org/abs/1903.02009)
- Bovy et al. 2019, MNRAS, [arXiv:1905.11404](https://arxiv.org/abs/1905.11404)
- Hilmi et al. 2020, MNRAS 497, 933, [arXiv:2003.05457](https://arxiv.org/abs/2003.05457)
- Clarke & Gerhard 2022, MNRAS, [arXiv:2107.10875](https://arxiv.org/abs/2107.10875)
- Leung et al. 2023, MNRAS, [arXiv:2204.12551](https://arxiv.org/abs/2204.12551)
- Lucey et al. 2023, MNRAS, [arXiv:2206.01798](https://arxiv.org/abs/2206.01798)
- Gaia Collaboration, Drimmel et al. 2023, A&A 674, A37, [arXiv:2206.06207](https://arxiv.org/abs/2206.06207)
- Vislosky et al. 2024, MNRAS, [arXiv:2312.03854](https://arxiv.org/abs/2312.03854)
- Horta, Petersen & Peñarrubia 2024, [arXiv:2402.07986](https://arxiv.org/abs/2402.07986)
- Zhang, Belokurov, Evans, Kane & Sanders 2024, MNRAS, [arXiv:2406.06678](https://arxiv.org/abs/2406.06678)
- Hunt & Vasiliev 2025, New Astron. Rev. 100, 101721, [arXiv:2501.04075](https://arxiv.org/abs/2501.04075)
- Jiménez-Arranz et al. 2026, submitted to A&A, [arXiv:2604.18329](https://arxiv.org/abs/2604.18329)
- Langford, Sanderson, Lucey & Hunt 2026, MNRAS, [arXiv:2605.12424](https://arxiv.org/abs/2605.12424)
- Not used for numbers: Pandey et al. 2026, [arXiv:2612.04516](https://arxiv.org/abs/2612.04516) (bar-dipole diagnostic in mocks, no Milky Way values).
