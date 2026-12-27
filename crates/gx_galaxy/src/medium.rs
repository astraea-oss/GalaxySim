//! The **interstellar medium**: one scale-consistent continuous function of position (ADR 0004),
//! canonical (ADR 0005), asked through two queries:
//!
//! - [`Medium::sample`]: the mean density of each **gas phase**, the **interstellar dust** it
//!   carries, and the identity of the **molecular cloud** containing the query centre (if any),
//!   over a cube of a chosen size, with each phase's derived temperature, ionisation state and
//!   filling factor at the centre;
//! - [`Medium::column`]: the column of each phase, of hydrogen and of **interstellar dust** along a
//!   straight line, and from the interstellar dust the **reddening** E(B−V) and the **extinction** in any
//!   [`Band`].
//!
//! Two more point queries describe what threads the gas: [`Medium::magnetic_field`], the Galactic
//! magnetic field (UF23's coherent field ensemble with UF26's random field, the disc on the gas
//! warp; see `field`), and [`Medium::cosmic_rays`], the proton, electron and positron spectra
//! (see `cosmic_rays`). The **Fermi bubbles** and **eROSITA bubbles** add their hot gas to hot halo
//! gas, heating it as their shocks do, and the Fermi bubbles add their electrons and field
//! (see `bubbles`).
//!
//! Callers never see how the medium is built. Today it holds all six gas phases: **cold atomic gas**,
//! **warm atomic gas**, **warm ionised gas** and **hot disc gas** as smooth components centred on the
//! warped and rippled **gas warp** mid-plane, **hot halo gas** as an unwarped sphere with the bubbles' gas in it, **seeded**
//! **molecular clouds** carrying all **molecular gas** (ADR 0001; there is no smooth molecular
//! layer), the **interstellar dust** each phase carries, with **dust lanes** on the inner edges
//! of the arms, and the **Magellanic Stream**'s atomic gas as warm atomic gas and its ionised gas as
//! warm ionised gas. Near Sol the clouds are **catalogued** (ADR 0002): within 1.25 kpc every cloud
//! above the completeness limit [`catalogue_completeness_mass`] comes from our own segmentation of the
//! Edenhofer et al. 2024 dust map (`data/catalogued_clouds.json`, `data/README.md`), each a molecular
//! core inside an envelope of cold atomic gas, and seeded molecular clouds are drawn only below that
//! limit. Around the Sun the **Local Bubble** empties the smooth layers out to a shell re-derived
//! from the same map with O'Neill et al. 2024's method (`data/local_bubble.json`), Loop I empties
//! its interior beyond the bubble's wall toward Sco–Cen, and the **Local Interstellar Cloud** and
//! its warm neighbours (Linsky et al. 2022) and known Bok globules are catalogued
//! (`data/local_clouds.json`); see `local`. No seeded cloud lies inside either bubble.
//! **H II regions** blow ionised bubbles into their parent clumps, and their leaking light
//! reshapes the spiral-arm warm ionised gas around them (below).
//! **Supernova remnants**, **superbubbles** and **pulsar wind nebulae** ([`Medium::remnants`],
//! `medium/remnants.rs`) come from the sim's own recently dead massive stars, seeded field collapses
//! and Type Ia supernovae, with Green's catalogued remnants replacing derived ones where that
//! catalogue is complete; [`Medium::sample`] reports the remnant containing its centre and gives its
//! hot disc gas the remnant's interior temperature.
//!
//! **Turbulent structure** (#46, ADR 0004) is carried by discrete objects with exact integrals, so
//! every query stays scale-consistent: each molecular cloud, and each **complex** of cold atomic,
//! warm atomic and warm ionised gas (seeded spheres holding a share of those phases, whose smooth
//! layers keep the rest), splits into five sub-clumps of half its radius, recursively down to its
//! phase's floor (0.1 pc for molecular gas, 0.5 to 6 pc for the diffuse phases), each level
//! handing on the share of mass that gives the phase's measured power spectrum and fractal dimension
//! (`clouds::hierarchy`, whose floors depart from ADR 0004: see its note). Hot gas is subsonic and stays smooth. Within the catalogue's 1.25 kpc
//! reach of Sol the catalogued clouds are the atomic gas's structure: they hold the dust map's excess
//! over the whole smooth layers, so there the layers keep their whole mass and no atomic complexes
//! are seeded, and the two together reproduce the map with no gas counted twice.
//!
//! Inside ~3.3 kpc the gas follows the bar ([`InnerZone`], `inner.rs`; Ferrière, Gillard & Jean
//! 2007, A&A 467, 611): the **central molecular zone**, a lopsided ring at 100–200 pc holding
//! 3.5×10⁷ M☉ of molecular hydrogen, ¾ at positive longitude, with its named clouds (Sgr B2, Sgr C,
//! the Brick, the 20 and 50 km/s clouds) catalogued from published numbers (ADR 0002) and its seeded
//! clouds denser, more turbulent and warmer than the disc's; the tilted, holed **x₁ disc** out to
//! ~1.6 kpc; two **bar lanes** on the bar's leading edges carrying ~1.2 M☉ yr⁻¹ inward as static mass;
//! and the near and far **3-kpc arms** as atomic and molecular arcs. Each zone's molecular gas is
//! seeded clouds (ADR 0001), its atomic gas a smooth component; the axisymmetric atomic and
//! molecular discs are cleared inside ~1.2 kpc, and the molecular disc keeps only a low floor in the
//! 1.3–3 kpc depression. A dense warm ionised disc (YMW16's Galactic-centre component) sits on the
//! central molecular zone.
//!
//! **CO-dark gas** (ADR 0010) is the molecular hydrogen CO surveys miss, all of it in complexes, over
//! 3.5–13 kpc ([`co_dark_surface_density`]).
//!
//! Temperatures, ionisation state and filling factors are derived from phase, density and height
//! at query time (see `State`), never stored.
//!
//! A third query, [`Medium::local_group`], gives the **Local Group galaxies** (catalogued, and the
//! four brightest as diffuse 3D models) and the Magellanic Stream's atomic and ionised gas, at a
//! point or along a line (`medium/local_group.rs`). The galaxies' own gas and dust stay out of the
//! phases above: they are other galaxies, and their dust dims only their own light.
//!
//! Positions are galactocentric parsecs (the frame of `model::SUN`). Densities count hydrogen nuclei
//! (cm⁻³) and columns count hydrogen nuclei per cm²; masses derived from them are hydrogen only, with
//! helium an explicit ×1.36 for whoever needs it.
//!
//! Atomic gas (Kalberla & Kerp 2009, ARA&A 47, 27, "KK09"; the sources are gathered in
//! `research/gas-phases.md` on branch `research/gas-phases`). Formulas KK09 quote with R₀ = 8.5 kpc
//! are evaluated at the model's R₀ = 8.178 kpc.
//! - Surface density 1 + 5.9·(1 − e^{−(R/6.1 kpc)⁵})/(1 − e^{−(R₀/6.1 kpc)⁵}) M☉ pc⁻² inside the
//!   solar circle (before the inner clearing above, which hands the centre to the bar region's own
//!   atomic gas): about 1 at the centre, 2.9 at 5 kpc, 6.2 at 7 kpc and exactly 6.9 at R₀, then flat
//!   (within 1.1%) to the outer disc. The inner disc follows Marasco et al. 2017 (A&A 607, A106,
//!   arXiv:1707.00743, Table 1), who fit the LAB 21 cm data and Dame's CO ring by ring, with the
//!   21 cm opacity of an effective 152 K spin temperature: 4.5 ± 1.1 ± 1.6 M☉ pc⁻² of hydrogen
//!   (helium excluded) averaged over 3 kpc < R < R₀, and 9.0×10⁸ M☉ inside R₀. The 6.1 kpc
//!   length makes the area-weighted mean over 3 kpc–R₀ exactly 4.5, which gives 8.5×10⁸ M☉
//!   inside R₀. The power 5 is the smallest for which the rise is complete at R₀ without a
//!   plateau above the local value beyond it. Marasco et al. extrapolate 4.5 ± 0.7 to R₀ itself,
//!   against the local census below. The model keeps the local value at R₀ and puts the inner
//!   Galaxy's deficit at 3–7 kpc, so the rise is steeper there than their "fairly flat, between 3
//!   and 7 M☉ pc⁻²" beyond 3 kpc. Earlier references read the inner plateau higher: Kalberla &
//!   Dedes 2008's saturation at ~10 M☉ pc⁻² includes helium (McKee et al. 2015 §5.2, citing Kalberla)
//!   and Marasco et al. find their profile "well below" it. Dickey & Lockman 1990's 4–8 kpc layer
//!   is 6.2×10²⁰ cm⁻², 5.0 M☉ pc⁻² (via MPH15 §5.2), and Nakanishi & Sofue 2016 (PASJ 68, 5) find
//!   7.5×10⁸ M☉ inside the solar circle, optically thin.
//!   Beyond 13.7 kpc, where it is smaller, the profile is 30·e^{−(R−R₀)/3.75 kpc} (KK09 §3.1.3;
//!   Kalberla & Dedes 2008, A&A 487, 951), joined by a smooth minimum. The rise and the join are
//!   smooth so that cube means nest (ADR 0004). About 6.5×10⁹ M☉ inside 35 kpc.
//! - The plateau is the adopted local value, 6.9 M☉ pc⁻² hydrogen only, not the ~10 of KK09 §3.1.3
//!   that #37 quotes. It lies between Heiles 1976's optically thin 6.0 and the opacity-corrected
//!   7.8 ± 1.1 of McKee, Parravano & Hollenbach 2015 (ApJ 814, 13, "MPH15", Table 2: a column of
//!   (9.7 ± 1.5)×10²⁰ cm⁻², or 10.9 ± 1.6 M☉ pc⁻² with helium and heavier elements, ×1.4). The 6.9
//!   itself came from reading that 9.7 column as M☉ pc⁻² with helium.
//!   MPH15 report (from Kalberla, private communication) that the Kalberla & Dedes surface densities
//!   behind that 10 include helium; read as hydrogen only, 10 gave a polar 21 cm column from the Sun
//!   of 5.8×10²⁰ cm⁻², against 3.7×10²⁰ outside the Local Bubble from Heiles 1976's fit (via MPH15
//!   eq. 13: 7.45×10²⁰ through the whole disc), and polar reddening 5–6× SFD's. The outer
//!   exponential is kept as KK09 give it: the helium remark is second-hand and names only the
//!   inner value, so nothing justifies rescaling it.
//! - The layer flares by e^{(R−R₀)/9.8 kpc}, KK09 §3.1.4's flare of the half width at half maximum,
//!   softened on the axis and held flat beyond 35 kpc where the fit ends.
//! - By mass, 28% of atomic gas is cold, 20% thermally unstable and 52% warm (Murray et al. 2018,
//!   ApJS 238, 14; arXiv:1806.06065). The gas phases have no unstable phase, so unstable gas
//!   (250–1000 K) counts as warm atomic gas. The cold share is the same at every radius: Dickey et
//!   al. 2009 (ApJ 693, 1250) find the ratio of 21 cm absorption to emission roughly constant out to
//!   25 kpc, and KK09 §5.2 conclude the cold-to-warm mixture is constant throughout the Galaxy. It
//!   varies with height only, because the cold layer is thinner.
//! - Vertically, at R₀, cold atomic gas (28%) is a two-sided exponential of scale height 150 pc
//!   (KK09 §3.2.2, exponential per KK09 §5.1, from Kalberla 2003) and the warm disc (62%) one of
//!   200 pc. The warm height is derived, not quoted: it is the height at which Σ = 6.9 M☉ pc⁻² keeps
//!   the mid-plane density at 0.70 cm⁻³ (between Dickey & Lockman 1990's 0.57, via Ferrière 2001
//!   eq. 2, and KK09's 0.9; MPH15's optically thin 0.68), i.e. an effective thickness Σ/(2n₀) of
//!   199 pc, near Dickey & Lockman's 177 pc and MPH15's ~205 pc. KK09 §3.2.2's own 400 pc warm
//!   height came with mid-plane densities (0.3 and 0.1 cm⁻³) that imply about half the mass cold and
//!   only ~4 M☉ pc⁻², contradicting Murray+18's measured 28%; with 400 pc and Σ = 6.9 the mid-plane
//!   density would fall to 0.49 and the polar column barely change. The layer's half width at half
//!   maximum comes out at 126 pc at R₀, against KK09 §3.1.4's 150 pc and Dickey & Lockman's 127 pc.
//! - The other 10% of atomic gas (the anomalous or extraplanar share, KK09 §3.1; Kalberla & Dedes
//!   2008) is a warm extraplanar layer, exponential with scale height 1.6 kpc at R₀ (Marasco &
//!   Fraternali 2011, A&A 525, A134; arXiv:1010.3563), who measure this layer directly from its
//!   lagging kinematics. KK09 §3.2.2's faint 4 kpc component (0.001 cm⁻³, about 5% of the column) is
//!   a hydrostatic fit to all high-latitude emission, not the extraplanar layer itself, so it is not
//!   used. KK09 §3.1 note that much of this layer is cold and clumpy; the model counts it as warm
//!   until structure arrives.
//! - Every component flares by the same factor, so the shape is the same at every radius.
//!
//! Interstellar dust follows each gas phase through that phase's own dust per hydrogen:
//! - **Depletion** sets how the phases differ. Jenkins 2009 (ApJ 700, 1299, Table 4) puts 0.0095 u
//!   of C, O, Mg, Si, Fe and Ni in grains per H atom in the most depleted diffuse gas (F* = 1, the
//!   ζ Oph cold cloud) and 0.0040 u in the least (F* = 0). **Cold atomic gas** is fully depleted
//!   (F* = 1); **warm atomic gas** carries 0.42 of its dust per H (F* = 0). Dust per hydrogen
//!   therefore rises with the gas's density, as depletions do (Jenkins 2009 §10.2: F* = 0.772 +
//!   0.461 log⟨n_H⟩ along sight lines), through the phases: a sight line's F* is its mix of cold and
//!   warm gas.
//! - **The gas-to-dust ratio** sets the absolute scale: the local interstellar medium has a gas-to-dust
//!   mass ratio γ (gas including helium, ×1.36) of 136, a hydrogen-to-dust ratio of ~100 (Giannetti
//!   et al. 2017, A&A 606, L12, §1), every phase's gas over every phase's dust. The mid-plane mix at
//!   R₀ (37% cold, 63% warm by hydrogen) carries it, so fully depleted gas has γ ≈ 86 and warm atomic
//!   gas ≈ 205. Jenkins' absolute grain masses would give γ ≈ 143 and ≈ 340 instead, ≈ 225 for the
//!   mix: dust masses summed from depletions fall short of the dust the local interstellar
//!   medium is measured to hold (carbon's depletion in particular is measured on few sight lines), so the table sets only
//!   the contrast between the phases and the measured local ratio sets the scale.
//! - γ's log rises 0.087 dex/kpc outward (Giannetti et al. 2017, eq. 2; γ ∝ Z^−1.4) in every phase.
//!   Giannetti's eq. 2 gives 147 at their R₀ = 8.34 kpc; the model keeps 136 at its own R₀ and their
//!   slope. Their fit is poorly constrained inside ~4 kpc (research/interstellar-dust.md on branch
//!   research/interstellar-dust), so the ratio stops rising inward there, through a smooth minimum.
//! - Warm ionised gas carries about a third of warm atomic gas's dust per H (West, Gaensler &
//!   Miville-Deschênes 2023, arXiv:2311.09434: τ₃₅₃/N_H 0.3 ± 0.3 against 1.0 ± 0.1 ×10⁻²⁶ cm²), and
//!   hot disc and hot halo gas none (grains sputter at ~10⁶ K). The local ratio of 136 is set on the
//!   atomic mid-plane mix that Giannetti et al.'s gas tracers see; the ionised phases raise the
//!   point value at the Sun to ~139.
//! - **Dust lanes** sit 300 pc inside the gas arm ridge (Vallée 2016, ApJ 821, 53: hot dust 340 ± 56
//!   pc inside the CO mid-arm; Vallée 2018, arXiv:1808.01379: ~315 pc; inside for every arm, Vallée
//!   2017, arXiv:1711.05228). Molecular clouds and warm ionised gas follow the gas arms
//!   ([`morphology::GasArmRing`], ADR 0009), but the smooth atomic gas, which holds most of the dust, is
//!   axisymmetric. Its arms wait for a contrast measured on these arms: beyond R₀ Levine, Blitz & Heiles
//!   2006 (Science 312, 1773) find about 3, on four arms of their own 20–25° pitch, and nothing is
//!   published for the inner Galaxy. So dust carries the lane: dust per hydrogen is modulated by the gas
//!   arms taken 300 pc radially inward at each azimuth, 1.5 times as high on a lane as far from the arms
//!   (the gas arm contrast of #37), with unit ring mean, so ring-averaged gas-to-dust ratios are
//!   untouched. It fades out within 1.5 kpc of Sol, about the reach of the catalogued clouds that replace
//!   the seeded medium there (ADR 0002: Edenhofer 2024 within 1.25 kpc), so the Sun keeps the mean dust of
//!   its ring, on which the extinction scale below is set. The fade moves the ring mean near the solar
//!   circle by under 1%. When atomic gas gets its own arm contrast, the lane stays defined against the
//!   same ridge.
//!
//! Extinction (crate::extinction): reddening E(B−V) is proportional to the dust column, A_V = R_V ·
//! E(B−V) with R_V = 3.1, and every band follows Gordon et al. 2023. The scale is set by the atomic
//! gas as a whole: the solar circle's atomic layer, 28% cold and 72% warm by mass, has N_HI/E(B−V) =
//! 8.8×10²¹ cm⁻² mag⁻¹ (Lenz, Hensley & Doré 2017, ApJ 846, 38, measured on diffuse, almost wholly
//! atomic gas), so fully depleted gas has 5.1×10²¹ at R₀, near the 5.8×10²¹ that Bohlin, Savage &
//! Drake 1978 (ApJ 224, 132) measure on reddened sight lines, which include molecular gas. The
//! reddening scale is set on hydrogen, not on dust mass, so the gas-to-dust scale above does not
//! move it.
//!
//! **H II regions** stay discrete objects ([`HiiRegion`], [`Medium::hii_regions`]): one for each
//! young group of [`crate::nebulae`] (younger than 8 Myr, at least 350 M☉, with stars hot enough to
//! ionise), centred on its stars' ionising-photon centroid. The groups are born
//! in the medium's molecular clouds (ADR 0006, ADR 0008); the medium reads them, and the point query
//! names the region whose bubble holds its centre.
//! - **The bubble** is blown into the region's parent clump at the density [`crate::nebulae`] draws
//!   for it (30–900 cm⁻³). The clump holds M★(1 − ε)/ε of gas, with the star-formation efficiency ε
//!   uniform in 10–30% (Lada & Lada 2003, ARA&A 41, 57). The bubble grows as Hosokawa & Inutsuka
//!   2006's R_St (1 + (7/4)√(4/3) c_i t/R_St)^{4/7} (Bisbas et al. 2015, MNRAS 453, 1324, StarBench,
//!   eq. 13; c_i = 11.4 km/s, Bertoldi 1989 as adopted by Morgan et al. 2004). It is joined by a
//!   smooth minimum to the radius where the clump's turbulent ram pressure stalls it, R_St (8/3)^{2/3}
//!   (c_i/c_o)^{4/3} (StarBench eq. 17), with c_o the clump's turbulent speed from the size–linewidth
//!   relation σ = 0.72 S^0.5 km/s (Solomon et al. 1987, ApJ 319, 730) and its 15 K sound speed.
//! - **The shell**: the ionised gas lies in a shell whose seen thickness (its density's full width at
//!   half maximum) is 0.25–0.4 of the radius (#37; Churchwell et al. 2006, ApJ 649, 759: 90% of
//!   bubbles 0.2–0.4). Its profile is ((r² − r_in²)(R² − r²))², smooth at both edges, so points, cubes
//!   and lines through it are exact and consistent at every scale. Inside the shell is the stars'
//!   cavity (its hot wind gas is #52's).
//! - **Ionising leakage**: the shell absorbs every ionising photon if the gas swept up can, and the
//!   region is radiation bounded. Its shell is then the photoevaporating skin of the neutral wall, an
//!   **ionised rim**: its recombinations absorb the incident flux, Bertoldi 1989's Φ = η α_B n² r_c with
//!   r_c = R, which is exact recombination balance in the shell. Otherwise the whole parent clump is
//!   ionised and density bounded, the rest of the light leaks out (the region's own leak fraction)
//!   and, with no ionisation front left, the region has no [S II] rim. Leakage rises with the stars'
//!   output against their clump's mass, so bright regions leak most, as Pellegrini et al. 2012 (ApJ
//!   755, 40) find. The luminosity-weighted leak fraction comes out ≥ 40% (their ≥ 0.42 and ≥ 0.40 in
//!   the Magellanic Clouds; `hii_leak_fraction`). [`ionised_rim_density`] gives the rim density on
//!   any other lit surface (η = 0.2, r_c its radius of curvature).
//! - **Leaked light reshapes the spiral-arm warm ionised gas** around leaky regions rather than adding
//!   to it. Each region's leaked photons Q_esc keep a Strömgren volume of the clumped warm ionised gas
//!   ionised: clouds of density n_c = n/f hold Q_esc m_H/(α_B n_c) of hydrogen, here the layer's
//!   density n and filling factor f at the region before reshaping. Of that, the spiral-arm share
//!   n_arm/n becomes the region's halo, a (1 − r²/R_h²)² ball at mean density n_arm. YMW16's
//!   smooth arms keep only what the halos did not take (≈ 0.79 of their 2.3×10⁸ M☉ for seed 42), so
//!   the warm ionised mass is unchanged, and the arms are now lumpy around their leaky regions. The
//!   rest of the leaked light ionises the thick disc and ring, which keep their fitted shapes.
//!   H II region gas counts as warm ionised gas, carrying that phase's dust per hydrogen.
//! - **Leaked light on clouds**: a **molecular cloud** inside a leaky region's reach stops its share
//!   of that light, which boils an **ionised rim** off its lit face. The rims' gas comes out of the
//!   same spiral-arm layer (1% of it), and a stopped photon ionises no halo.
//!
//! **Pillars**, **cometary globules** and **globulettes** (#51) are what a region's ionisation front
//! leaves of the **filaments** and **prestellar cores** it has overrun; none are placed (see
//! `clouds::pillars`). Each **prestellar core** the front met keeps the filament's gas around it in its
//! shadow, a **pillar** as long as the front has run on since. The magnetic field holds it up against the
//! gas boiling off it. Once its neck is worn through, or the front leaves the cloud, it is a **cometary
//! globule**. Every solar mass in them, their rims and their feet on the wall is taken off the filament.
//! A tip's stars are those of its core, by the core's ordinary rule.
//!
//! **Bok globules** (#51) are small isolated molecular clouds: 3.2×10⁵ within 15 kpc (Clemens, Yun &
//! Heyer 1991, ApJS 75, 877), seeded as the clouds are and taking 0.26% of their gas. The known ones
//! near Sol (#49) each stand in for the nearest seeded one. The point query names all of them.

mod bubbles;
mod catalogue;
mod clouds;
mod cosmic_rays;
mod field;
mod globules;
mod hii;
mod inner;
mod local;
mod local_group;
mod pieces;
mod polar;
mod remnants;
mod rims;

pub use clouds::{CRITICAL_LINE_MASS, Filament, FilamentId, MolecularCloud, MolecularCloudId, Pillar, PillarId, PrestellarCore, PrestellarCoreId, ball_central_density};
pub use cosmic_rays::{CosmicRays, lis};
pub use field::{CoherentField, FieldModel, MagneticField, RandomField, unwarped_coherent_field};
pub use globules::{Globule, GlobuleId, GlobuleKind};
pub use hii::{HiiRegion, HiiRegionId, ionised_rim_density};
pub use inner::Zone as InnerZone;
pub use local::Bubble;
pub use local_group::{CataloguedGalaxy, LocalGroup, LocalGroupColumn, LocalGroupGalaxy, LocalGroupGas, LocalGroupSample, POWER_21CM_PER_ATOM, STARLIGHT_BANDS, StreamPart, Subgroup, equatorial_direction};
pub use pieces::{DustBody, DustPiece, DustShell, DustSphere};
pub use rims::IonisedRim;
pub use remnants::{CompactObject, Remnant, RemnantId, RemnantKind, RemnantStage, SupernovaCounts, SupernovaType};

pub(crate) use clouds::formation;
pub(crate) use hii::KM_S_PC_MYR;

use crate::extinction::Band;
use crate::morphology::{self, SOLAR_RADIUS_PC};
use clouds::{CloudGas, GasDust, CloudIndex, PointMolecular, Population, ShadowIndex};
use globules::BokIndex;
use hii::{HiiIndex, WarmIonisedAt};
use local::LocalMedium;
use remnants::RemnantIndex;
use gx_core::PerSeed;
use gx_core::quadrature::{GAUSS_LEGENDRE_4, GAUSS_LEGENDRE_5, GAUSS_LEGENDRE_8};
use gx_core::rng::Rng;
use gx_core::units::{GAS_PER_HYDROGEN, HYDROGEN_CM2_PER_SOLAR_MASS_PC2, HYDROGEN_MASS, PC_CM};
use libm::{atan2, cos, erfc, exp, hypot, log, log1p, pow, sin, sqrt};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};
use std::ops::{Add, Index, Mul};
use std::sync::{Arc, OnceLock};

/// A **gas phase** the medium holds: the seven of `GLOSSARY.md`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Phase {
    ColdAtomic,
    WarmAtomic,
    Molecular,
    WarmIonised,
    HotDisc,
    HotHalo,
    /// **CO-dark gas**: molecular hydrogen outside the CO-bright clouds.
    CoDark,
}

impl Phase {
    pub const ALL: [Phase; PHASES] =
        [Phase::ColdAtomic, Phase::WarmAtomic, Phase::Molecular, Phase::WarmIonised, Phase::HotDisc, Phase::HotHalo, Phase::CoDark];
}

const PHASES: usize = 7;

/// One value for each gas phase.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PerPhase([f64; PHASES]);

impl PerPhase {
    /// The sum over every phase.
    pub fn total(&self) -> f64 {
        self.0.iter().sum()
    }

    /// Each phase with its value, in the order of [`Phase::ALL`].
    pub fn iter(&self) -> impl Iterator<Item = (Phase, f64)> + '_ {
        Phase::ALL.into_iter().zip(self.0)
    }

    fn add_scaled(&mut self, other: PerPhase, weight: f64) {
        for (a, b) in self.0.iter_mut().zip(other.0) {
            *a += weight * b;
        }
    }

    fn scaled(mut self, weight: f64) -> PerPhase {
        for a in &mut self.0 {
            *a *= weight;
        }
        self
    }
}

impl Add for PerPhase {
    type Output = PerPhase;
    fn add(mut self, other: PerPhase) -> PerPhase {
        self.add_scaled(other, 1.0);
        self
    }
}

impl Mul<f64> for PerPhase {
    type Output = PerPhase;
    fn mul(self, weight: f64) -> PerPhase {
        self.scaled(weight)
    }
}

impl Index<Phase> for PerPhase {
    type Output = f64;
    fn index(&self, phase: Phase) -> &f64 {
        &self.0[phase as usize]
    }
}

/// What the medium is like, averaged over a cube.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Sample {
    /// Hydrogen nuclei per cm³ in each phase. The warm ionised slot also carries the ionised gas of
    /// **H II regions** (see [`Sample::hii_region`]), and a column's likewise.
    pub density: PerPhase,
    /// Interstellar dust carried by each phase (grams per cm³).
    pub dust: PerPhase,
    /// Identity of the **molecular cloud** containing the query centre, if any.
    pub molecular_cloud: Option<MolecularCloudId>,
    /// Identity of the **filament** whose gas holds the query centre, if any; the densest there when
    /// several cross.
    pub filament: Option<FilamentId>,
    /// Identity of the **prestellar core** holding the query centre, if any.
    pub prestellar_core: Option<PrestellarCoreId>,
    /// Identity of the **pillar** holding the query centre, if any.
    pub pillar: Option<PillarId>,
    /// Identity of the **globule** holding the query centre, if any: a **cometary globule**, a
    /// **globulette** or a **Bok globule**.
    pub globule: Option<GlobuleId>,
    /// The bubble whose emptied interior holds the query centre: the **Local Bubble**'s cavity or
    /// Loop I's interior.
    pub bubble: Option<Bubble>,
    /// The warm cloud of the **Local Interstellar Cloud**'s family holding the query centre, by
    /// name ("LIC", "G", "Blue", …).
    pub warm_cloud: Option<&'static str>,
    /// Kinetic temperature (K) of each phase at the query centre, derived from the phase, its
    /// density there and the centre's height above the gas mid-plane; never stored.
    pub temperature: PerPhase,
    /// Ionisation state: the fraction of each phase's hydrogen that is ionised, at the query centre.
    pub ionised_fraction: PerPhase,
    /// Share of the volume each phase occupies at the query centre. Warm ionised gas is clumped into
    /// clouds (Gaensler et al. 2008) and hot disc gas into cavities; molecular gas fills its
    /// **molecular clouds** (1 inside one, 0 outside); the atomic phases and hot halo gas report 1:
    /// their turbulent structure (#46) is resolved in the density itself, down to each phase's floor.
    /// Inside a **supernova remnant** or **superbubble** hot disc gas fills the volume at its interior
    /// temperature.
    pub filling_factor: PerPhase,
    /// Identity of the **H II region** whose bubble (its ionised shell and the cavity inside it)
    /// holds the query centre, if any.
    pub hii_region: Option<HiiRegionId>,
    /// Identity of the smallest **supernova remnant** or **superbubble** containing the query
    /// centre, if any.
    pub remnant: Option<RemnantId>,
}

/// What lies along a line.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Column {
    /// Hydrogen nuclei per cm² in each phase.
    pub phase: PerPhase,
    /// Hydrogen nuclei per cm² in all phases (N_H).
    pub hydrogen: f64,
    /// Interstellar dust carried by each phase (grams per cm²).
    pub dust: PerPhase,
    /// Reddening E(B−V) (mag) on the extinction law's own scale: A_V / R_V, where Gordon et al. 2023
    /// define R_V = A(V)/E(B−V) at the law's monochromatic B and V (0.44 and 0.55 µm). Compare this
    /// with reddening maps and N_H/E(B−V) measurements (on their true scale, e.g. SFD × 0.86), and
    /// multiply by a band's A/E(B−V) for its extinction, as [`Column::extinction`] does.
    ///
    /// It is not quite the reddening a Landolt B − V colour shows: [`Column::extinction`] takes each
    /// band at its effective wavelength (0.4329 and 0.5422 µm for a 7000 K source), and A_B − A_V
    /// there is 1.0057 × E(B−V). To redden a synthetic B − V colour, use
    /// `extinction(Band::LandoltB) - extinction(Band::LandoltV)`, as for any other pair of bands.
    pub reddening: f64,
}

impl Column {
    /// Extinction (mag) in a band: E(B−V) × the band's A/E(B−V) under G23 at its effective wavelength.
    pub fn extinction(&self, band: Band) -> f64 {
        self.reddening * band.extinction_per_reddening()
    }
}

/// The interstellar medium of one galaxy seed.
#[derive(Clone, Debug)]
pub struct Medium {
    seed: u64,
    ripples: MidplaneRipples,
    clouds: Arc<OnceLock<CloudIndex>>,
    complexes: Arc<OnceLock<Vec<CloudIndex>>>,
    field_model: FieldModel,
    local_group: Arc<OnceLock<LocalGroup>>,
    hii: Arc<OnceLock<HiiIndex>>,
    local: Arc<OnceLock<LocalMedium>>,
    remnants: Arc<OnceLock<Arc<RemnantIndex>>>,
    shadows: Arc<OnceLock<ShadowIndex>>,
    bok: Arc<OnceLock<BokIndex>>,
}

const CORRUGATION_WAVES: usize = 4;
/// Outer scalloping (Levine, Blitz & Heiles 2006 §3.1.2, §3.2): modes m = 10 and 15 in the outer
/// disc (smooth analytic onset around 18 kpc, held flat past 30 kpc), with amplitudes well below
/// the 1–2.5 kpc warp modes.
const SCALLOP_MID_KPC: f64 = 18.0;
const SCALLOP_WIDTH_KPC: f64 = 1.5;
const SCALLOP_M10_RANGE_PC: (f64, f64) = (135.0, 165.0);
const SCALLOP_M15_RANGE_PC: (f64, f64) = (90.0, 110.0);
/// Inner/disc corrugations (Nakanishi & Sofue 2016 §3.1; Spicker & Feitzinger 1986; Malhotra 1994):
/// vertical undulations of tens of pc across the disc, tapering analytically to 0 at the Galactic
/// centre (as R²/(R² + R_c²)) and outside the inner disc.
const CORRUGATION_AMPLITUDE_PC: f64 = 25.0;
const CORRUGATION_WAVELENGTH_RANGE_PC: (f64, f64) = (4000.0, 7000.0);
const CORRUGATION_INNER_CORE_KPC2: f64 = 4.0;
const CORRUGATION_OUTER_MID_KPC: f64 = 14.0;
const CORRUGATION_OUTER_WIDTH_KPC: f64 = 1.5;
/// Skip evaluating mid-plane ripple sums once their envelope has decayed below this floor.
const ENVELOPE_CUTOFF: f64 = 1e-15;

#[derive(Clone, Copy, Debug)]
struct ScallopMode {
    amplitude_pc: f64,
    phase: f64,
}

impl ScallopMode {
    fn sample(rng: &mut Rng, range_pc: (f64, f64)) -> Self {
        Self { amplitude_pc: rng.uniform(range_pc.0, range_pc.1), phase: rng.uniform(0.0, TAU) }
    }

    fn height_pc(self, m: f64, phi: f64) -> f64 {
        self.amplitude_pc * sin(m * phi - self.phase)
    }
}

#[derive(Clone, Copy, Debug)]
struct CorrugationWave {
    kx: f64,
    ky: f64,
    phase: f64,
}

/// Seeded outer scalloping and inner disc corrugations of the gas mid-plane.
#[derive(Clone, Copy, Debug)]
struct MidplaneRipples {
    scallop_m10: ScallopMode,
    scallop_m15: ScallopMode,
    corrugations: [CorrugationWave; CORRUGATION_WAVES],
}

impl MidplaneRipples {
    fn new(galaxy_seed: u64) -> Self {
        let mut rng = Rng::keyed(galaxy_seed, b"gas_midplane_ripples", &[]);
        let scallop_m10 = ScallopMode::sample(&mut rng, SCALLOP_M10_RANGE_PC);
        let scallop_m15 = ScallopMode::sample(&mut rng, SCALLOP_M15_RANGE_PC);
        let corrugations = std::array::from_fn(|_| {
            let theta = rng.uniform(0.0, TAU);
            let wavelength = rng.uniform(CORRUGATION_WAVELENGTH_RANGE_PC.0, CORRUGATION_WAVELENGTH_RANGE_PC.1);
            let k = TAU / wavelength;
            let phase = rng.uniform(0.0, TAU);
            CorrugationWave { kx: k * cos(theta), ky: k * sin(theta), phase }
        });
        Self { scallop_m10, scallop_m15, corrugations }
    }

    fn height_pc(&self, ring: &WarpRing, x: f64, y: f64, phi: f64) -> f64 {
        let mut z = 0.0;

        // Outer scalloping (m = 10, 15), analytic logistic onset, tapered smoothly at the origin
        // and held flat beyond 30 kpc.
        if ring.scallop_envelope > ENVELOPE_CUTOFF {
            z += ring.scallop_envelope * (self.scallop_m10.height_pc(10.0, phi) + self.scallop_m15.height_pc(15.0, phi));
        }

        // Inner/disc corrugations (tens of pc), real-analytic in Cartesian (x, y).
        if ring.corrugation_envelope > ENVELOPE_CUTOFF {
            let wave_sum: f64 = self.corrugations.iter().map(|w| cos(w.kx * x + w.ky * y + w.phase)).sum();
            z += ring.corrugation_envelope * CORRUGATION_AMPLITUDE_PC * wave_sum;
        }

        z
    }
}

const ATOMIC_CENTRE_SURFACE_DENSITY: f64 = 1.0;
/// The inner rise 1 + 5.9·(1 − e^{−(R/L)⁵})/(1 − e^{−(R₀/L)⁵}): exactly 6.9 at R₀, with L set so
/// the area-weighted mean over 3 kpc–R₀ is Marasco et al. 2017's 4.5 M☉ pc⁻² (see the module doc).
const ATOMIC_INNER_RISE_PC: f64 = 6100.0;
/// The power of the rise: the smallest that keeps the plateau beyond R₀ within 1% of 6.9
/// (a lower power needs a plateau above the local value to reach 6.9 at R₀).
const ATOMIC_INNER_RISE_POWER: f64 = 5.0;
const ATOMIC_PLATEAU_SURFACE_DENSITY: f64 = 6.9;
const ATOMIC_OUTER_SURFACE_DENSITY_AT_R0: f64 = 30.0;
const ATOMIC_OUTER_SCALE_LENGTH_PC: f64 = 3750.0;
const ATOMIC_FLARE_SCALE_LENGTH_PC: f64 = 9800.0;
const ATOMIC_FLARE_LIMIT_PC: f64 = 35000.0;
const ATOMIC_FLARE_CORE_PC: f64 = 1000.0;
const SOFT_MIN_POWER: f64 = 20.0;
const COLD_SHARE: f64 = 0.28;
const EXTRAPLANAR_SHARE: f64 = 0.10;
const WARM_DISC_SHARE: f64 = 1.0 - COLD_SHARE - EXTRAPLANAR_SHARE;
const COLD_SCALE_HEIGHT_PC: f64 = 150.0;
const WARM_SCALE_HEIGHT_PC: f64 = 200.0;
const EXTRAPLANAR_SCALE_HEIGHT_PC: f64 = 1600.0;

/// Gas-to-dust mass ratio of the local interstellar medium as a whole, gas including helium, every phase's gas over
/// every phase's dust (Giannetti et al. 2017, §1: hydrogen-to-dust ~100).
const GAS_TO_DUST_LOCAL: f64 = 136.0;
/// d log₁₀ γ / dR (per pc): 0.087 dex/kpc (Giannetti et al. 2017, eq. 2).
const GAS_TO_DUST_GRADIENT_PER_PC: f64 = 0.087e-3;
/// Inside this radius the gas-to-dust ratio stops falling inward.
const GAS_TO_DUST_INNER_LIMIT_PC: f64 = 4000.0;
/// Dust per H of each phase relative to fully depleted gas: cold atomic F* = 1, warm atomic F* = 0
/// (Jenkins 2009, Table 4: 0.0040 against 0.0095 u per H; checked in the tests below), molecular
/// gas fully depleted (F* = 1).
/// Warm ionised gas carries a third of warm atomic gas's (West, Gaensler & Miville-Deschênes 2023),
/// and hot disc and hot halo gas none: grains sputter at ~10⁶ K.
pub(super) const DUST_PER_HYDROGEN: [f64; PHASES] = [1.0, 0.42, 1.0, 0.42 / 3.0, 0.0, 0.0, 1.0];
/// N_HI/E(B−V) (cm⁻² mag⁻¹) of the solar circle's atomic layer as a whole (Lenz et al. 2017).
const ATOMIC_HYDROGEN_PER_REDDENING: f64 = 8.8e21;
/// The same for fully depleted gas at R₀: the atomic layer's dust per H is its mass-weighted mean.
const DEPLETED_HYDROGEN_PER_REDDENING: f64 =
    ATOMIC_HYDROGEN_PER_REDDENING * (COLD_SHARE * DUST_PER_HYDROGEN[0] + (1.0 - COLD_SHARE) * DUST_PER_HYDROGEN[1]);
/// Share of hydrogen in cold atomic gas in the mid-plane at R₀: each component's mid-plane density is
/// its share of the column over twice its scale height.
const LOCAL_COLD_SHARE: f64 = (COLD_SHARE / COLD_SCALE_HEIGHT_PC)
    / (COLD_SHARE / COLD_SCALE_HEIGHT_PC + WARM_DISC_SHARE / WARM_SCALE_HEIGHT_PC + EXTRAPLANAR_SHARE / EXTRAPLANAR_SCALE_HEIGHT_PC);
/// Dust per H of the local mid-plane mix relative to fully depleted gas (0.64).
const LOCAL_DUST_PER_HYDROGEN: f64 = LOCAL_COLD_SHARE * DUST_PER_HYDROGEN[0] + (1.0 - LOCAL_COLD_SHARE) * DUST_PER_HYDROGEN[1];
/// Dust mass (g) per hydrogen nucleus of fully depleted gas at R₀: the local mix carries γ = 136, so
/// fully depleted gas has γ = 136 × 0.64 ≈ 86.
const DEPLETED_DUST_PER_HYDROGEN_G: f64 = GAS_PER_HYDROGEN * HYDROGEN_MASS * 1000.0 / (GAS_TO_DUST_LOCAL * LOCAL_DUST_PER_HYDROGEN);
/// The dust lanes hold 1.5 times as much dust per hydrogen as the gas far from the arms.
const DUST_LANE_EXCESS: f64 = 0.5;
/// The dust lanes' crests lie this far (pc) radially inside the gas arm ridge.
const DUST_LANE_OFFSET_PC: f64 = 300.0;
/// The dust lanes fade out within this distance (pc) of Sol.
const DUST_LANE_SOLAR_FADE_PC: f64 = 1500.0;

/// Levine, Blitz & Heiles 2006 (ApJ 643, 881, Table 1, §3.1.1, Fig. 11) gas warp:
/// W(R, φ) = W₀(R) + W₁(R) sin(φ − φ₁) + W₂(R) sin(2φ − φ₂), with
/// W_m(R) = k₀ + k₁ (R − R_k) + k₂ (R − R_k)² (R in kpc, W_m in pc), held flat beyond 30 kpc.
/// Phases φ₁ = −5°, φ₂ = 68° are not tabulated in Table 1 and are chosen within Levine+06 §3.1.1's
/// bounds: the m = 1 line of zeros lies within ±15° of the Sun–Galactic centre line, and the m = 1
/// line of maxima (φ₁ + 90° = 85°) is aligned with an m = 2 line of maxima (φ₂/2 + 45° = 79°)
/// within 6° (< 12°).
const GAS_WARP_CAP_KPC: f64 = 30.0;
const GAS_WARP_CAP_SOFT_KPC: f64 = 0.05;
const GAS_WARP_PHI1: f64 = (-5.0_f64).to_radians();
const GAS_WARP_PHI2: f64 = 68.0_f64.to_radians();
/// Smooth origin taper scale R_t² (kpc²) applied to all angular modes (m = 1, 2, 10, 15) so their
/// azimuthal dependence vanishes continuously as O(R²) at the Galactic centre (ADR 0004) while
/// staying > 0.999 by 18 kpc.
const ORIGIN_TAPER_KPC2: f64 = 0.25;

/// Smoothing scale (pc) of the analytic softplus turn-on of each warp mode, keeping amplitudes
/// strictly non-negative everywhere and C^∞ for 2D quadrature (ADR 0004).
const GAS_WARP_ONSET_SOFT_PC: f64 = 40.0;

/// One radial mode of the Levine, Blitz & Heiles 2006 Table 1 gas warp.
struct WarpMode {
    rk_kpc: f64,
    k0_pc: f64,
    k1_pc_per_kpc: f64,
    k2_pc_per_kpc2: f64,
}

impl WarpMode {
    fn amplitude(&self, r_kpc: f64) -> f64 {
        let dr = r_kpc - self.rk_kpc;
        let poly = self.k0_pc + self.k1_pc_per_kpc * dr + self.k2_pc_per_kpc2 * dr * dr;
        softplus(poly, GAS_WARP_ONSET_SOFT_PC)
    }
}

const GAS_WARP_M0: WarpMode = WarpMode { rk_kpc: 15.0, k0_pc: -66.0, k1_pc_per_kpc: 150.0, k2_pc_per_kpc2: -0.47 };
const GAS_WARP_M1: WarpMode = WarpMode { rk_kpc: 10.0, k0_pc: 9.0, k1_pc_per_kpc: 197.0, k2_pc_per_kpc2: -3.1 };
const GAS_WARP_M2: WarpMode = WarpMode { rk_kpc: 15.0, k0_pc: -70.0, k1_pc_per_kpc: 171.0, k2_pc_per_kpc2: -5.3 };

/// Smooth non-negative ramp `s * ln(1 + e^{x/s})`, overflow-free and real-analytic.
fn softplus(x: f64, s: f64) -> f64 {
    x.max(0.0) + s * log1p(exp(-x.abs() / s))
}

/// Analytic logistic sigmoid 1 / (1 + e^{−x}), overflow-free.
fn logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + exp(-x))
    } else {
        let e = exp(x);
        e / (1.0 + e)
    }
}

/// Real-analytic smooth cap of galactocentric radius (kpc) to 30 kpc: `r_eff(30) = 29.975 kpc`
/// (< 6.5 pc from asymptotic flat at 30 kpc and < 1.5 pc by 30.5 kpc).
fn gas_warp_radius_kpc(r_kpc: f64) -> f64 {
    let diff = GAS_WARP_CAP_KPC - r_kpc;
    GAS_WARP_CAP_KPC - 0.5 * (diff + hypot(diff, GAS_WARP_CAP_SOFT_KPC))
}

/// What the gas warp and mid-plane ripples share around one galactocentric ring: every factor that
/// depends on the radius alone.
#[derive(Clone, Copy)]
struct WarpRing {
    taper: f64,
    /// Amplitudes (pc) of the m = 0, 1 and 2 warp modes.
    modes: [f64; 3],
    scallop_envelope: f64,
    corrugation_envelope: f64,
}

impl WarpRing {
    /// The ring of squared radius `r_sq_kpc2`; none at the Galactic centre, where the mid-plane is at 0.
    fn new(r_sq_kpc2: f64) -> Option<Self> {
        if r_sq_kpc2 == 0.0 {
            return None;
        }
        let r_kpc = sqrt(r_sq_kpc2);
        let r_eff_kpc = gas_warp_radius_kpc(r_kpc);
        let taper = r_sq_kpc2 / (r_sq_kpc2 + ORIGIN_TAPER_KPC2);
        let inner = r_sq_kpc2 / (r_sq_kpc2 + CORRUGATION_INNER_CORE_KPC2);
        let outer = logistic((CORRUGATION_OUTER_MID_KPC - r_kpc) / CORRUGATION_OUTER_WIDTH_KPC);
        Some(Self {
            taper,
            modes: [GAS_WARP_M0, GAS_WARP_M1, GAS_WARP_M2].map(|mode| mode.amplitude(r_eff_kpc)),
            scallop_envelope: taper * logistic((r_eff_kpc - SCALLOP_MID_KPC) / SCALLOP_WIDTH_KPC),
            corrugation_envelope: inner * outer,
        })
    }

    /// Height (pc) of the smooth warp at Levine+06 azimuth `phi`.
    fn smooth_height(&self, phi: f64) -> f64 {
        self.modes[0] + self.taper * (self.modes[1] * sin(phi - GAS_WARP_PHI1) + self.modes[2] * sin(2.0 * phi - GAS_WARP_PHI2))
    }
}

/// Levine+06 azimuth φ, which converges with Galactic longitude ℓ at large R: φ = 90° is +y (North
/// warp, +z), φ = 270° is −y (South warp, −z), φ = 180° is +x (Sun).
fn warp_azimuth(x: f64, y: f64) -> f64 {
    atan2(y, -x)
}

/// Height (pc) of the unrippled Levine, Blitz & Heiles 2006 (Table 1) smooth component of the
/// **gas warp** at galactocentric `(x, y)` in parsecs, separate from the **stellar warp** in
/// [`morphology`].
///
/// Includes the `m = 0, 1, 2` modes with phases and quadratic terms, used to 30 kpc and held flat
/// beyond. Does not include the seeded outer scalloping or inner disc corrugations; use
/// [`Medium::midplane_pc`] for the full **gas warp** surface (`GLOSSARY.md`) shared by every disc
/// **gas phase**, **interstellar dust** and the Galactic magnetic-field disc.
pub fn smooth_gas_warp_pc(x: f64, y: f64) -> f64 {
    WarpRing::new((x * x + y * y) * 1e-6).map_or(0.0, |ring| ring.smooth_height(warp_azimuth(x, y)))
}

/// See [`Medium::midplane_pc`].
fn midplane_height(ripples: &MidplaneRipples, x: f64, y: f64) -> f64 {
    WarpRing::new((x * x + y * y) * 1e-6).map_or(0.0, |ring| {
        let phi = warp_azimuth(x, y);
        ring.smooth_height(phi) + ripples.height_pc(&ring, x, y, phi)
    })
}

/// Atomic surface density (M☉ pc⁻², hydrogen) at a galactocentric radius.
fn atomic_surface_density(radius: f64) -> f64 {
    static SOLAR_RISE: OnceLock<f64> = OnceLock::new();
    let rise = |r: f64| -libm::expm1(-libm::pow(r / ATOMIC_INNER_RISE_PC, ATOMIC_INNER_RISE_POWER));
    let inner = ATOMIC_CENTRE_SURFACE_DENSITY
        + (ATOMIC_PLATEAU_SURFACE_DENSITY - ATOMIC_CENTRE_SURFACE_DENSITY) * rise(radius) / *SOLAR_RISE.get_or_init(|| rise(SOLAR_RADIUS_PC));
    let outer = ATOMIC_OUTER_SURFACE_DENSITY_AT_R0 * exp(-(radius - SOLAR_RADIUS_PC) / ATOMIC_OUTER_SCALE_LENGTH_PC);
    soft_min(inner, outer)
}

/// A smooth minimum of two positive values: `(a⁻ᵏ + b⁻ᵏ)^(−1/k)` with `k = SOFT_MIN_POWER`.
fn soft_min(a: f64, b: f64) -> f64 {
    soft_min_with_power(a, b, SOFT_MIN_POWER)
}

/// A smooth minimum of two positive values: `(a⁻ᵏ + b⁻ᵏ)^(−1/k)`. It has no kink, so cube averages
/// stay consistent across the change of regime (ADR 0004).
pub(super) fn soft_min_with_power(a: f64, b: f64, power: f64) -> f64 {
    let (low, high) = if a < b { (a, b) } else { (b, a) };
    low * libm::pow(1.0 + libm::pow(low / high, power), -1.0 / power)
}

/// The flare is a function of hypot(R, 1 kpc) rather than R, so the layer has no cusp on the axis;
/// it differs from KK09's e^{(R−R₀)/9.8 kpc} by under 1% outside 5 kpc and is exactly 1 at R₀.
fn atomic_flare(radius: f64) -> f64 {
    static SOLAR: OnceLock<f64> = OnceLock::new();
    let soft = |r: f64| hypot(soft_min(r, ATOMIC_FLARE_LIMIT_PC), ATOMIC_FLARE_CORE_PC);
    exp((soft(radius) - *SOLAR.get_or_init(|| soft(SOLAR_RADIUS_PC))) / ATOMIC_FLARE_SCALE_LENGTH_PC)
}

/// Gaussian smoothing width (in units of scale height h) of the vertical two-sided exponential
/// profile (Normal–Laplace distribution): removes the V-cusp at the warped mid-plane so vertical
/// means are C^∞ functions of (x, y) and 2D adaptive quadrature converges quickly (ADR 0004),
/// while preserving the exact exponential tail e^{−|z|/h} and mid-plane/HWHM values within published ranges.
const VERTICAL_SMOOTH_SIGMA: f64 = 0.20;
/// Beyond this many smoothing widths from the mid-plane, the Normal–Laplace PDF and tail coincide
/// with the exact exponential tail `0.5 * e^{σ²/2 − |u|}` to machine precision.
const NORMAL_LAPLACE_TAIL_SIGMA: f64 = 9.0;

/// Scaled complementary error function e^{a²} erfc(a) for `erfc_arg` ∈ [0, 6.51].
fn erfcx(erfc_arg: f64) -> f64 {
    exp(erfc_arg * erfc_arg) * erfc(erfc_arg)
}

/// e^{σ²/2 − u} erfc(σ/√2 − u/(σ√2)), overflow-free for `|u| < NORMAL_LAPLACE_TAIL_SIGMA * σ`.
fn normal_laplace_term(u: f64, sigma: f64) -> f64 {
    let erfc_arg = sigma * FRAC_1_SQRT_2 - u * FRAC_1_SQRT_2 / sigma;
    if erfc_arg <= 0.0 {
        exp(0.5 * sigma * sigma - u) * erfc(erfc_arg)
    } else {
        let gauss_exp = -0.5 * (u / sigma) * (u / sigma);
        exp(gauss_exp) * erfcx(erfc_arg)
    }
}

/// Complementary CDF P(Z > u) for u ≥ 0 of a unit-scale Normal–Laplace variable (Laplace(0, 1) * N(0, σ²)).
fn normal_laplace_tail(u: f64, sigma: f64) -> f64 {
    if u >= NORMAL_LAPLACE_TAIL_SIGMA * sigma {
        return 0.5 * exp(0.5 * sigma * sigma - u);
    }
    0.5 * erfc(u * FRAC_1_SQRT_2 / sigma) + 0.25 * (normal_laplace_term(u, sigma) - normal_laplace_term(-u, sigma))
}

/// PDF at u of a unit-scale Normal–Laplace variable.
fn normal_laplace_pdf(u: f64, sigma: f64) -> f64 {
    let abs_u = u.abs();
    if abs_u >= NORMAL_LAPLACE_TAIL_SIGMA * sigma {
        return 0.5 * exp(0.5 * sigma * sigma - abs_u);
    }
    0.25 * (normal_laplace_term(abs_u, sigma) + normal_laplace_term(-abs_u, sigma))
}

/// Mean over [low, high] of a unit-mass Gaussian-smoothed two-sided exponential of scale height h.
fn exponential_mean(low: f64, high: f64, h: f64) -> f64 {
    let width = high - low;
    if width <= 1e-6 * h {
        return normal_laplace_pdf(0.5 * (low + high) / h, VERTICAL_SMOOTH_SIGMA) / h;
    }
    let (u_low, u_high) = (low / h, high / h);
    let mass = if u_low >= 0.0 {
        normal_laplace_tail(u_low, VERTICAL_SMOOTH_SIGMA) - normal_laplace_tail(u_high, VERTICAL_SMOOTH_SIGMA)
    } else if u_high <= 0.0 {
        normal_laplace_tail(-u_high, VERTICAL_SMOOTH_SIGMA) - normal_laplace_tail(-u_low, VERTICAL_SMOOTH_SIGMA)
    } else {
        1.0 - normal_laplace_tail(u_high, VERTICAL_SMOOTH_SIGMA) - normal_laplace_tail(-u_low, VERTICAL_SMOOTH_SIGMA)
    };
    mass / width
}

/// The smooth layers around one galactocentric ring: every factor that depends on the radius alone,
/// so that cube averages work it out once per circle of their quadrature.
struct Ring {
    atomic: AtomicRing,
    ionised: IonisedRing,
    /// Hot disc gas's column about the mid-plane.
    hot_disc: f64,
    dust: DustRing,
}

/// The atomic layers around one galactocentric ring.
struct AtomicRing {
    /// Hydrogen column (cm⁻³ pc).
    column: f64,
    flare: f64,
    /// Complexes' shares of the cold atomic and warm atomic disc, outside the catalogue's reach.
    shares: [f64; 2],
}

/// Dust per H of fully depleted gas around one galactocentric ring, relative to its value at R₀.
struct DustRing {
    metallicity: f64,
    lane: morphology::ArmLaneRing,
}

/// The smooth layers' density averaged over a range of heights, before the factors that vary around
/// the ring other than through the mid-plane.
struct VerticalMeans {
    cold: f64,
    warm_disc: f64,
    extraplanar: f64,
    ionised: IonisedMeans,
    hot_disc: f64,
}

impl AtomicRing {
    fn new(radius: f64) -> AtomicRing {
        AtomicRing {
            column: atomic_surface_density(radius) * inner::clearing(radius) * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM,
            flare: atomic_flare(radius),
            shares: [COLD_COMPLEX_SHARE, WARM_COMPLEX_SHARE].map(|share| complex_share(share, radius)),
        }
    }

    /// Share per pc of the column in the cold and in the warm atomic disc over heights [low, high]
    /// from the mid-plane.
    fn disc_means(&self, low: f64, high: f64) -> (f64, f64) {
        (
            COLD_SHARE * exponential_mean(low, high, COLD_SCALE_HEIGHT_PC * self.flare),
            WARM_DISC_SHARE * exponential_mean(low, high, WARM_SCALE_HEIGHT_PC * self.flare),
        )
    }

    /// Density (cm⁻³) of the cold and of the warm atomic gas that complexes hold, outside the
    /// catalogue's reach, over heights [low, high] from the mid-plane.
    fn complexes(&self, low: f64, high: f64) -> [f64; 2] {
        let (cold, warm) = self.disc_means(low, high);
        [self.column * cold * self.shares[0], self.column * warm * self.shares[1]]
    }
}

impl DustRing {
    fn new(radius: f64) -> DustRing {
        DustRing {
            metallicity: dust_metallicity_scale(radius),
            lane: morphology::ArmLaneRing::new(radius, DUST_LANE_EXCESS, DUST_LANE_OFFSET_PC),
        }
    }

    /// The scale at `azimuth`, with `solar_fade` of the dust lanes' contrast left near the Sun.
    fn scale(&self, azimuth: f64, solar_fade: f64) -> f64 {
        self.metallicity * self.lane.contrast(azimuth, solar_fade)
    }
}

/// The **dust lanes**' modulation of dust per hydrogen at (x, y), 1 on average around a ring: what
/// the smooth layers' dust carries there, and that of a complex drawn from them.
fn dust_lane_contrast(x: f64, y: f64) -> f64 {
    let (radius, azimuth) = (hypot(x, y), atan2(y, x));
    let fade = morphology::solar_fade(radius, azimuth, SOLAR_RADIUS_PC, DUST_LANE_SOLAR_FADE_PC);
    morphology::ArmLaneRing::new(radius, DUST_LANE_EXCESS, DUST_LANE_OFFSET_PC).contrast(azimuth, fade)
}

impl Ring {
    fn new(radius: f64) -> Ring {
        Ring { atomic: AtomicRing::new(radius), ionised: IonisedRing::new(radius), hot_disc: hot_disc_column(radius), dust: DustRing::new(radius) }
    }

    /// Means over heights [low, high] from the gas mid-plane.
    fn vertical_means(&self, low: f64, high: f64) -> VerticalMeans {
        let (cold, warm_disc) = self.atomic.disc_means(low, high);
        VerticalMeans {
            cold,
            warm_disc,
            extraplanar: EXTRAPLANAR_SHARE * exponential_mean(low, high, EXTRAPLANAR_SCALE_HEIGHT_PC * self.atomic.flare),
            ionised: self.ionised.vertical_means(low, high),
            hot_disc: self.hot_disc * exponential_mean(low, high, HOT_DISC_SCALE_HEIGHT_PC),
        }
    }

    /// Density of each disc phase (cm⁻³) at `azimuth`, with `complexes` of the atomic complexes' share
    /// ([`catalogue_fade`]) and `arm_scale` of the spiral-arm warm ionised gas left. Hot halo gas and the bar region's own gas are not included.
    fn gas(&self, means: &VerticalMeans, azimuth: f64, complexes: f64, arm_scale: f64) -> PerPhase {
        // Complexes take their share of the disc layers; the extraplanar layer and the thin warm
        // ionised ring, thinner or more diffuse than any complex, stay whole, and the warm ionised arm
        // gas is the H II regions' (#50).
        let AtomicRing { column, shares, .. } = self.atomic;
        let warm = means.warm_disc * (1.0 - shares[1] * complexes) + means.extraplanar;
        let (smooth, arms) = self.ionised.parts(&means.ionised, azimuth);
        PerPhase([
            column * means.cold * (1.0 - shares[0] * complexes),
            column * warm,
            0.0,
            smooth + arm_scale * arms - self.ionised.complexes(&means.ionised),
            means.hot_disc,
            0.0,
            0.0,
        ])
    }
}

/// The dust each phase of `gas` carries where fully depleted gas carries `scale`.
fn dust_of(gas: PerPhase, scale: f64) -> PerPhase {
    PerPhase(std::array::from_fn(|k| gas.0[k] * DUST_PER_HYDROGEN[k] * scale))
}

/// Hot disc gas (Nakashima et al. 2018, ApJ 862, 34, Table 3, EM_disk; arXiv:1806.04832):
/// n = n₀ e^{−R/R₀} e^{−|z|/z₀} with n₀ = 3.8×10⁻³ cm⁻³, R₀ = 7.0 kpc, z₀ = 2.7 kpc, about the warped
/// gas mid-plane. Their n counts every particle (their eq. 11 weighs it by μ m_p with μ = 0.61), so
/// hydrogen nuclei are 0.61/1.36 of it: n₀ = 1.70×10⁻³ H cm⁻³. Their ~5×10⁷ M☉ integrates z ≥ 0 only;
/// both sides hold ~1.0×10⁸ M☉ of gas, 7×10⁷ M☉ of hydrogen. The layer is the exponential smoothed at
/// the mid-plane like the atomic layers (column kept), and R is softened on the axis.
const HOT_DISC_CENTRE_DENSITY: f64 = 3.8e-3 * 0.61 / GAS_PER_HYDROGEN;
const HOT_DISC_SCALE_LENGTH_PC: f64 = 7000.0;
const HOT_DISC_SCALE_HEIGHT_PC: f64 = 2700.0;

/// Hot disc gas's column (cm⁻³ pc) at a galactocentric radius.
fn hot_disc_column(radius: f64) -> f64 {
    let radial = exp(-(hypot(radius, AXIS_CORE_PC) - AXIS_CORE_PC) / HOT_DISC_SCALE_LENGTH_PC);
    HOT_DISC_CENTRE_DENSITY * 2.0 * HOT_DISC_SCALE_HEIGHT_PC * radial
}

/// Hot halo gas (Miller & Bregman 2015, ApJ 800, 14; arXiv:1412.3116): a β model, n ∝ (1 + r²/r_c²)^{−3β/2}
/// with β = 0.50 about the Galactic centre, spherical and not warped. Its core radius is 2.4 kpc
/// (Nakashima et al. 2018's, within Miller & Bregman's ≲ 5 kpc). The density is normalised to their
/// mass, 3.8×10⁹ M☉ of gas within 50 kpc (2.79×10⁹ M☉ of hydrogen at ×1.36); their quoted n₀r_c^{3β}
/// assumes solar emissivities, and the 0.3 Z☉ their mass assumes raises the density to match.
const HOT_HALO_CORE_DENSITY: f64 = 0.010_495_5;
const HOT_HALO_CORE_PC: f64 = 2400.0;
/// t-panels (z = a sinh t) of the halo's vertical integral are at most this wide (8-point rule;
/// the integrand's nearest singularity is π/2 away, so a panel's error is ~10⁻¹³), and a range
/// this narrow needs only a 4-point rule.
const HOT_HALO_PANEL: f64 = 1.0;
const HOT_HALO_NARROW: f64 = 0.05;

fn hot_halo_point(r_sq: f64) -> f64 {
    HOT_HALO_CORE_DENSITY * pow(1.0 + r_sq / (HOT_HALO_CORE_PC * HOT_HALO_CORE_PC), -0.75)
}

/// Mean hot halo density over heights [low, high] above (x, y) at cylindrical radius R: with
/// a² = r_c² + R² and z = a sinh t, ∫ n dz = n_c r_c^{3/2} a^{−1/2} ∫ cosh^{−1/2} t dt, integrated by
/// Gauss–Legendre on panels in t (the integrand is analytic, so it converges to rounding).
fn hot_halo_mean(radius: f64, low: f64, high: f64) -> f64 {
    let a = hypot(HOT_HALO_CORE_PC, radius);
    let width = high - low;
    if width <= 1e-6 * a {
        let z = 0.5 * (low + high);
        return hot_halo_point(radius * radius + z * z);
    }
    let (t_low, t_high) = (libm::asinh(low / a), libm::asinh(high / a));
    let integrand = |t: f64| 1.0 / sqrt(libm::cosh(t));
    let mut sum = 0.0;
    if t_high - t_low <= HOT_HALO_NARROW {
        let (mid, half) = (0.5 * (t_low + t_high), 0.5 * (t_high - t_low));
        for (u, w) in GAUSS_LEGENDRE_4 {
            sum += w * half * integrand(mid + half * u);
        }
    } else {
        let panels = libm::ceil((t_high - t_low) / HOT_HALO_PANEL).max(1.0) as usize;
        let step = (t_high - t_low) / panels as f64;
        for k in 0..panels {
            let mid = t_low + step * (k as f64 + 0.5);
            for (u, w) in GAUSS_LEGENDRE_8 {
                sum += w * 0.5 * step * integrand(mid + 0.5 * step * u);
            }
        }
    }
    HOT_HALO_CORE_DENSITY * pow(HOT_HALO_CORE_PC, 1.5) / sqrt(a) * sum / width
}

/// Warm ionised gas (YMW16 = Yao, Manchester & Wang 2017, ApJ 835, 29, Table 2 and eqs. 3–5): the
/// thick disc, sech² in height with n₁₀ = 0.01132 cm⁻³ and H₁ = 1673 pc, flat inside B_d = 15 kpc
/// and falling as sech²((R − B_d)/2.5 kpc) beyond; and the thin disc, a ring of n₂₀ = 0.404 cm⁻³ at
/// B₂ = 4 kpc, sech²((R − B₂)/1.2 kpc) wide and K₂·H(R) thick (K₂ = 1.54, H(R) = 32 + 1.6×10⁻³ R +
/// 4.0×10⁻⁷ R² pc, the CO layer's flare). YMW16's n_e is the hydrogen density: the gas is 95%
/// ionised in hydrogen (Reynolds et al. 1998, ApJ 494, L99: H⁺/H ≳ 0.9) and helium about half
/// singly ionised (Madsen, Reynolds & Haffner 2006, ApJ 652, 401: He⁺/He 0.3–0.6), one free
/// electron per hydrogen nucleus.
const WARM_IONISED_THICK_DENSITY: f64 = 0.01132;
const WARM_IONISED_THICK_HEIGHT_PC: f64 = 1673.0;
const WARM_IONISED_CUTOFF_RADIUS_PC: f64 = 15_000.0;
const WARM_IONISED_CUTOFF_WIDTH_PC: f64 = 2500.0;
/// The cut-off's onset is softened over this (pc) so the profile is smooth for quadrature (ADR 0004).
const WARM_IONISED_CUTOFF_SOFT_PC: f64 = 200.0;
const WARM_IONISED_RING_DENSITY: f64 = 0.404;
const WARM_IONISED_RING_RADIUS_PC: f64 = 4000.0;
const WARM_IONISED_RING_WIDTH_PC: f64 = 1200.0;
const WARM_IONISED_RING_HEIGHT_FACTOR: f64 = 1.54;
/// Radii are softened on the axis by this (pc), removing the cone a function of R has there.
const AXIS_CORE_PC: f64 = 200.0;

fn sech2(u: f64) -> f64 {
    let e = exp(-2.0 * u.abs());
    4.0 * e / ((1.0 + e) * (1.0 + e))
}

/// 1 − tanh(u) for u ≥ 0, without cancellation in the tail.
fn tanh_tail(u: f64) -> f64 {
    2.0 / (1.0 + exp(2.0 * u))
}

/// Mean of sech²(z/h) over heights [low, high].
fn sech2_mean(low: f64, high: f64, h: f64) -> f64 {
    let width = high - low;
    if width <= 1e-6 * h {
        return sech2(0.5 * (low + high) / h);
    }
    let (u_low, u_high) = (low / h, high / h);
    let mass = if u_low >= 0.0 {
        tanh_tail(u_low) - tanh_tail(u_high)
    } else if u_high <= 0.0 {
        tanh_tail(-u_high) - tanh_tail(-u_low)
    } else {
        libm::tanh(u_high) - libm::tanh(u_low)
    };
    mass * h / width
}

/// YMW16's radial cut-off of the thick disc g_d(R), its onset softened.
fn warm_ionised_cutoff(radius: f64) -> f64 {
    sech2(softplus(radius - WARM_IONISED_CUTOFF_RADIUS_PC, WARM_IONISED_CUTOFF_SOFT_PC) / WARM_IONISED_CUTOFF_WIDTH_PC)
}

/// YMW16's H(R) (pc), the thin disc's height before K₂.
fn ymw16_height(radius: f64) -> f64 {
    32.0 + 1.6e-3 * radius + 4.0e-7 * radius * radius
}

/// YMW16's spiral-arm ionised gas (Table 2 and eq. 8; arm tracks from Hou & Han 2014 in their
/// Table 1): per arm n_a sech²(s/w_a) sech²((R − B₂ₛ)/A_a) sech²(z/(K_a H(R))) g_d(R), with B₂ₛ = 4 kpc,
/// A_a = 11.68 kpc and K_a = 5.015. Pulsar dispersion measures see this gas between the H II regions
/// (which stay discrete), so it is warm ionised gas. Each arm is a log spiral r = r_min e^{φ tan p}
/// that crosses every ring once, and around a ring an arm of width w_a and pitch p averages
/// n_a 2w_a / (2πR sin p); the medium keeps that ring mean of all four major arms and lays it on its
/// own gas arms' lines (ADR 0009) rather than on Hou & Han's four, with YMW16's widths and profile and,
/// as they have it, nothing between arms ([`morphology::GasArmRing::warm_ionised`]). It starts at
/// the bar's end (5 kpc; YMW16's arms start at r_min = 3.35–3.71 kpc, inside the bar region of #45). YMW16 runs
/// Norma–Outer and Perseus over φ ∈ [0, 4π − θ_min) and Carina–Sagittarius and Crux–Scutum over
/// [0, 4π) (`spiral.cpp`), out to 23–38 kpc, so the arms are ended by g_d and the gas arms' own
/// outer window (18.5 kpc), not by their tracks. Their fifth arm, the Local Arm, is far less dense, so it
/// is not part of the ring mean: it keeps its own density along the gas arms' Local Arm. About 4×10⁸ M☉
/// of hydrogen.
/// (n_a cm⁻³, w_a pc, pitch °, r_min pc)
const WARM_IONISED_ARMS: [(f64, f64, f64, f64); 4] =
    [(0.135, 300.0, 11.43, 3350.0), (0.129, 500.0, 9.84, 3707.0), (0.103, 300.0, 10.38, 3560.0), (0.116, 500.0, 10.54, 3670.0)];
const WARM_IONISED_ARM_RADIUS_PC: f64 = 4000.0;
const WARM_IONISED_ARM_RADIAL_SCALE_PC: f64 = 11_680.0;
const WARM_IONISED_ARM_HEIGHT_FACTOR: f64 = 5.015;
/// YMW16's Local Arm: n_a (cm⁻³, Table 2, ± 0.0013).
const WARM_IONISED_LOCAL_ARM_DENSITY: f64 = 0.0057;
/// Carina–Sagittarius (`WARM_IONISED_ARMS[2]`): YMW16's θ_min (radians, in its frame: Sol at θ = 90°) and
/// tan p (`spiral.txt`).
const WARM_IONISED_CARINA_THETA_MIN: f64 = 3.81;
const WARM_IONISED_CARINA_TAN_PITCH: f64 = 0.183;
/// YMW16's Carina enhancement (n_cn, θ_cn °, w_cn °, applied in full beyond R_cn pc) and
/// Sagittarius gap (n_sg, θ_sg °, w_sg °) (Table 2; `ymw16par.txt`).
const WARM_IONISED_CARINA_ENHANCEMENT: (f64, f64, f64, f64) = (2.4, 109.0, 8.2, 6000.0);
const WARM_IONISED_SAGITTARIUS_GAP: (f64, f64, f64) = (0.626, 75.8, 20.0);
/// YMW16's enhancement stops where its azimuth wraps through 0° (R = 17.6 kpc along the arm); the
/// step is smoothed logistically over this scale (pc) so the profile suits quadrature (ADR 0004).
const WARM_IONISED_CARINA_WRAP_SMOOTH_PC: f64 = 500.0;
/// Beyond R_cn YMW16 holds the Carina enhancement at its peak for θ > θ_cn, a join whose curvature
/// jumps and stalls adaptive quadrature; the angular distance short of θ_cn is softened over this
/// (degrees), which lowers the enhancement at the join by 0.7% (×3.38 for ×3.40).
const WARM_IONISED_CARINA_JOIN_SOFT_DEG: f64 = 1.0;
/// Hydrogen mass (M☉) of the spiral-arm warm ionised gas before leakage reshapes it, from the
/// constants above (checked by the tests below).
const WARM_IONISED_ARM_HYDROGEN_SOLAR: f64 = 4.0875e8;

/// YMW16's Carina–Sagittarius density factor (`spiral.cpp` l.160–161) at azimuth θ (degrees, its
/// frame) and radius R: the Sagittarius gap 1 − n_sg e^{−((θ − θ_sg)/w_sg)²} times the Carina
/// enhancement, 1 + n_cn where R > R_cn and θ > θ_cn, else 1 + n_cn e^{−((θ − θ_cn)/w_cn)²} (the
/// join softened by `WARM_IONISED_CARINA_JOIN_SOFT_DEG`).
fn carina_sagittarius_factor(theta_deg: f64, radius: f64) -> f64 {
    let (n_cn, theta_cn, w_cn, radius_cn) = WARM_IONISED_CARINA_ENHANCEMENT;
    let (n_sg, theta_sg, w_sg) = WARM_IONISED_SAGITTARIUS_GAP;
    let gap = 1.0 - n_sg * exp(-((theta_deg - theta_sg) / w_sg) * ((theta_deg - theta_sg) / w_sg));
    let short = if radius > radius_cn { softplus(theta_cn - theta_deg, WARM_IONISED_CARINA_JOIN_SOFT_DEG) } else { theta_cn - theta_deg };
    let enhancement = 1.0 + n_cn * exp(-(short / w_cn) * (short / w_cn));
    gap * enhancement
}

/// The Carina–Sagittarius factor where that arm crosses the ring of radius R: at φ = ln(R/r_min)/tan p,
/// YMW16 azimuth θ_min + φ. Folded into the ring mean, the gap and enhancement become radial bands of
/// the medium's arm gas (gap at 7.2 kpc, ×3.4 from 8.0 to 17.6 kpc) spread around the ring, rather
/// than lying at YMW16's azimuths on its own Carina–Sagittarius track: the medium carries one set of
/// arms, and this keeps YMW16's mass at every radius. The first turn's azimuths (218°–360°, R < 5.6
/// kpc) are continued as −142° to 0°, where YMW16's factor and this one are both 1 to within
/// 4×10⁻⁷, so only the wrap at 4π needs smoothing.
fn carina_sagittarius_ring_factor(radius: f64) -> f64 {
    let (_, _, _, r_min) = WARM_IONISED_ARMS[2];
    let unwrapped = (WARM_IONISED_CARINA_THETA_MIN + log(radius / r_min) / WARM_IONISED_CARINA_TAN_PITCH).to_degrees();
    let wrap_radius = r_min * exp((2.0 * TAU - WARM_IONISED_CARINA_THETA_MIN) * WARM_IONISED_CARINA_TAN_PITCH);
    let after = logistic((radius - wrap_radius) / WARM_IONISED_CARINA_WRAP_SMOOTH_PC);
    (1.0 - after) * carina_sagittarius_factor(unwrapped - 360.0, radius) + after * carina_sagittarius_factor(unwrapped - 720.0, radius)
}

/// Ring mean (cm⁻³) of YMW16's four major arms at radius R on the mid-plane, before g_d.
fn warm_ionised_arm_ring_mean(radius: f64) -> f64 {
    // n_a 2w_a / sin p per arm, fixed by the constants above.
    static ARMS: OnceLock<[f64; 4]> = OnceLock::new();
    let arms = ARMS.get_or_init(|| WARM_IONISED_ARMS.map(|(density, width, pitch_deg, _)| density * 2.0 * width / sin(pitch_deg.to_radians())));
    let crossing = arms[0] + arms[1] + arms[2] * carina_sagittarius_ring_factor(radius) + arms[3];
    crossing / (TAU * radius) * warm_ionised_arm_decline(radius)
}

/// How every arm's density changes with radius.
fn warm_ionised_arm_decline(radius: f64) -> f64 {
    sech2((radius - WARM_IONISED_ARM_RADIUS_PC) / WARM_IONISED_ARM_RADIAL_SCALE_PC)
}

/// YMW16's warm ionised gas around one galactocentric ring: every factor that depends on the radius
/// alone.
struct IonisedRing {
    cutoff: f64,
    /// Mid-plane density of the thin ring and its height (pc).
    ring: (f64, f64),
    /// Where the arms run.
    arms: Option<IonisedArms>,
    /// Complexes' share of the thick disc.
    complex_share: f64,
}

/// The spiral arms' warm ionised gas around one ring.
struct IonisedArms {
    /// The major arms, with their gas's mid-plane density averaged around the ring (cm⁻³).
    major: (morphology::GasArmRing, f64),
    /// The Local Arm, with its density on the ridge.
    local: (morphology::GasArmRing, f64),
    height_pc: f64,
}

/// Means over a range of heights of the thick disc and thin ring (before the radial cut-off), and
/// of the arms' vertical profile.
struct IonisedMeans {
    thick_profile: f64,
    ring: f64,
    arms: f64,
}

impl IonisedRing {
    fn new(radius: f64) -> IonisedRing {
        let window = morphology::gas_arm_window(radius);
        let soft = hypot(radius, AXIS_CORE_PC);
        let arms = (window > 0.0)
            .then(|| {
                let [major, local] = morphology::GasArmRing::warm_ionised(radius);
                IonisedArms {
                    major: (major, window * warm_ionised_arm_ring_mean(soft)),
                    local: (local, WARM_IONISED_LOCAL_ARM_DENSITY * warm_ionised_arm_decline(soft)),
                    height_pc: WARM_IONISED_ARM_HEIGHT_FACTOR * ymw16_height(soft),
                }
            });
        IonisedRing {
            cutoff: warm_ionised_cutoff(soft),
            ring: (WARM_IONISED_RING_DENSITY * sech2((soft - WARM_IONISED_RING_RADIUS_PC) / WARM_IONISED_RING_WIDTH_PC), WARM_IONISED_RING_HEIGHT_FACTOR * ymw16_height(soft)),
            arms,
            complex_share: complex_share(WARM_IONISED_COMPLEX_SHARE, radius),
        }
    }

    fn vertical_means(&self, low: f64, high: f64) -> IonisedMeans {
        IonisedMeans {
            thick_profile: sech2_mean(low, high, WARM_IONISED_THICK_HEIGHT_PC),
            ring: self.ring.0 * sech2_mean(low, high, self.ring.1),
            arms: self.arms.as_ref().map_or(0.0, |arms| sech2_mean(low, high, arms.height_pc)),
        }
    }

    /// (thick disc and ring, spiral arms) at `azimuth`.
    fn parts(&self, means: &IonisedMeans, azimuth: f64) -> (f64, f64) {
        let thick = WARM_IONISED_THICK_DENSITY * means.thick_profile;
        let arms = self.arms.as_ref().map_or(0.0, |IonisedArms { major, local, .. }| {
            (major.0.alone(azimuth) * major.1 + local.0.ridge(azimuth) * local.1) * means.arms
        });
        (self.cutoff * (thick + means.ring), self.cutoff * arms)
    }

    /// The thick disc's gas that complexes hold.
    fn complexes(&self, means: &IonisedMeans) -> f64 {
        self.complex_share * (self.cutoff * WARM_IONISED_THICK_DENSITY * means.thick_profile)
    }
}

/// YMW16's warm ionised gas at (x, y) over heights [low, high] from the mid-plane: (thick disc and
/// ring, spiral arms).
fn warm_ionised_parts(x: f64, y: f64, low: f64, high: f64) -> (f64, f64) {
    let ring = IonisedRing::new(hypot(x, y));
    ring.parts(&ring.vertical_means(low, high), atan2(y, x))
}

/// The warm ionised thick disc alone at (x, y) over heights [low, high] (H cm⁻³): the layer the
/// warm ionised complexes (#46) take their share of. The thin ring is thinner than any complex,
/// and the arm gas is the H II regions' (#50).
fn warm_ionised_thick_mean(x: f64, y: f64, low: f64, high: f64) -> f64 {
    warm_ionised_cutoff(hypot(hypot(x, y), AXIS_CORE_PC)) * WARM_IONISED_THICK_DENSITY * sech2_mean(low, high, WARM_IONISED_THICK_HEIGHT_PC)
}

/// **Complexes** (#46): the share of each diffuse phase that carries its turbulent structure, as
/// seeded spheres splitting into sub-clumps down to the phase's floor (`clouds::hierarchy`); the
/// smooth layers keep the rest. A complex starts at its layer's mean density, so a share s gives the
/// phase a density variance ⟨δ²⟩ = s⟨n²⟩/⟨n⟩² taken inside one: about 4 in cold atomic, 1.3 in warm
/// atomic and 1.1 in warm ionised gas. Turbulence gives ⟨δ²⟩ = b²M² (b = 1/3 solenoidal to ~1/2 mixed
/// forcing; Federrath et al. 2010; Price, Federrath & Brunt 2011), so the warm ionised share stands
/// for a sonic Mach number of 2.1–3.1, against the 1.4–2.4 Hill et al. 2008 infer: at the top of what
/// is measured. The atomic shares have no such measurement behind them. The share fades to nothing
/// between 22 and 24 kpc, inside the 25 kpc reach of the seeding grid.
const COLD_COMPLEX_SHARE: f64 = 0.5;
const WARM_COMPLEX_SHARE: f64 = 0.25;
const WARM_IONISED_COMPLEX_SHARE: f64 = 0.15;
const COMPLEX_FADE_PC: (f64, f64) = (22_000.0, 24_000.0);
/// Complex radii (pc): the outer scale of each phase's measured structure. Atomic: H I power
/// spectra run to 130 pc (Dickey et al. 2001), cold complexes are 128 pc across; warm atomic and
/// warm ionised gas reach ~100 pc between the arms (Haverkorn et al. 2008) and further in the
/// extraplanar and thick layers, so their complexes are 512 pc across.
const COLD_COMPLEX_RADIUS_PC: f64 = 64.0;
const WARM_COMPLEX_RADIUS_PC: f64 = 256.0;
const WARM_IONISED_COMPLEX_RADIUS_PC: f64 = 256.0;
/// A complex at the R₀ mid-plane has its phase's mid-plane density there (H cm⁻³): cold atomic
/// 0.26, warm atomic 0.44 and warm ionised 0.0113 (YMW16's thick disc). Elsewhere a complex keeps
/// its mass and takes the radius at which its mean density is its layer's local mean density
/// (clamped to ½–4 of the R₀ radius), so complexes in the flared outer disc or high in a layer are
/// as dilute as the gas around them instead of dense knots at the solar mid-plane's density.
const COLD_COMPLEX_DENSITY: f64 = 0.26;
const WARM_COMPLEX_DENSITY: f64 = 0.44;
const WARM_IONISED_COMPLEX_DENSITY: f64 = 0.0113;

/// Inside the catalogue's reach of Sol the dust map is the atomic gas's structure: the catalogued
/// clouds hold the dust in excess of the whole smooth atomic layers (`gx_stats reduce-clouds`
/// subtracts [`Medium::smooth_reddening_per_pc`]), so there the layers keep their whole mass and no
/// atomic complexes are seeded, and the smooth layers plus the catalogue reproduce the map. The
/// share returns over the 250 pc beyond the 1.25 kpc reach (horizontal distance from the Sun).
const CATALOGUE_REACH_PC: f64 = 1250.0;
const CATALOGUE_REACH_FADE_PC: f64 = 250.0;

/// An atomic phase's complex share at (x, y): [`complex_share`], absent inside the catalogue's reach.
fn atomic_complex_share(share: f64, x: f64, y: f64) -> f64 {
    complex_share(share, hypot(x, y)) * catalogue_fade(x, y)
}

/// 0 inside the catalogue's reach of Sol, 1 beyond its fade.
fn catalogue_fade(x: f64, y: f64) -> f64 {
    let from_sun = hypot(x - crate::model::SUN[0], y - crate::model::SUN[1]);
    morphology::smooth_transition((from_sun - CATALOGUE_REACH_PC) / CATALOGUE_REACH_FADE_PC)
}

fn complex_share(share: f64, radius: f64) -> f64 {
    share * morphology::smooth_transition((COMPLEX_FADE_PC.1 - radius) / (COMPLEX_FADE_PC.1 - COMPLEX_FADE_PC.0))
}

/// Mean hydrogen mass (M☉) of a sphere of radius R (pc) at density n (H cm⁻³).
fn sphere_mass(radius_pc: f64, density: f64) -> f64 {
    density * (4.0 / 3.0) * std::f64::consts::PI * radius_pc * radius_pc * radius_pc * PC_CM / HYDROGEN_CM2_PER_SOLAR_MASS_PC2
}

/// A two-sided exponential deviate of scale `h` from two uniforms.
fn laplace(h: f64, u: f64, v: f64) -> f64 {
    let magnitude = -h * libm::log(1.0 - v);
    if u < 0.5 { -magnitude } else { magnitude }
}

fn complex_populations() -> [Population; 4] {
    [
        Population {
            phase: Phase::ColdAtomic,
            stage: b"cold atomic complexes",
            kind: 8,
            radius_pc: COLD_COMPLEX_RADIUS_PC,
            mean_mass_solar: sphere_mass(COLD_COMPLEX_RADIUS_PC, COLD_COMPLEX_DENSITY),
            surface_density: |x, y| {
                let radius = hypot(x, y);
                atomic_complex_share(COLD_COMPLEX_SHARE, x, y) * COLD_SHARE * atomic_surface_density(radius) * inner::clearing(radius)
            },
            height: |x, y, u, v| laplace(COLD_SCALE_HEIGHT_PC * atomic_flare(hypot(x, y)), u, v),
            local_density: |x, y, dz| {
                let radius = hypot(x, y);
                let column = atomic_surface_density(radius) * inner::clearing(radius) * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;
                column * COLD_SHARE * exponential_mean(dz, dz, COLD_SCALE_HEIGHT_PC * atomic_flare(radius))
            },
            catalogued_near_sol: true,
        },
        Population {
            phase: Phase::WarmAtomic,
            stage: b"warm atomic complexes",
            kind: 9,
            radius_pc: WARM_COMPLEX_RADIUS_PC,
            mean_mass_solar: sphere_mass(WARM_COMPLEX_RADIUS_PC, WARM_COMPLEX_DENSITY),
            surface_density: |x, y| {
                let radius = hypot(x, y);
                atomic_complex_share(WARM_COMPLEX_SHARE, x, y) * WARM_DISC_SHARE * atomic_surface_density(radius) * inner::clearing(radius)
            },
            height: |x, y, u, v| laplace(WARM_SCALE_HEIGHT_PC * atomic_flare(hypot(x, y)), u, v),
            local_density: |x, y, dz| {
                let radius = hypot(x, y);
                let column = atomic_surface_density(radius) * inner::clearing(radius) * HYDROGEN_CM2_PER_SOLAR_MASS_PC2 / PC_CM;
                column * WARM_DISC_SHARE * exponential_mean(dz, dz, WARM_SCALE_HEIGHT_PC * atomic_flare(radius))
            },
            catalogued_near_sol: false,
        },
        Population {
            phase: Phase::WarmIonised,
            stage: b"warm ionised complexes",
            kind: 10,
            radius_pc: WARM_IONISED_COMPLEX_RADIUS_PC,
            mean_mass_solar: sphere_mass(WARM_IONISED_COMPLEX_RADIUS_PC, WARM_IONISED_COMPLEX_DENSITY),
            surface_density: |x, y| {
                // A sech² layer of mid-plane density n and height h holds 2nh (cm⁻³ pc).
                let column = 2.0 * warm_ionised_thick_mean(x, y, 0.0, 0.0) * WARM_IONISED_THICK_HEIGHT_PC;
                complex_share(WARM_IONISED_COMPLEX_SHARE, hypot(x, y)) * column * PC_CM / HYDROGEN_CM2_PER_SOLAR_MASS_PC2
            },
            height: |_, _, _, v| {
                // A logistic deviate: sech²(z/h) is the logistic density of scale h/2.
                let v = v.clamp(1e-300, 1.0 - 1e-16);
                0.5 * WARM_IONISED_THICK_HEIGHT_PC * libm::log(v / (1.0 - v))
            },
            local_density: |x, y, dz| warm_ionised_thick_mean(x, y, dz, dz),
            catalogued_near_sol: false,
        },
        Population {
            phase: Phase::CoDark,
            stage: b"co-dark complexes",
            kind: 11,
            radius_pc: CO_DARK_RADIUS_PC,
            mean_mass_solar: CO_DARK_MASS_SOLAR,
            surface_density: co_dark_surface_density,
            height: |x, y, u, v| {
                clouds::centre_sigma_z(hypot(x, y), CO_DARK_RADIUS_PC) * sqrt(-2.0 * log1p(-v)) * cos(TAU * u)
            },
            // Every one keeps the size measured near Sol.
            local_density: |_, _, _| 1.0,
            catalogued_near_sol: true,
        },
    ]
}

/// **CO-dark gas**: molecular hydrogen whose carbon is still C⁺, which CO surveys miss, so it is in none
/// of the clouds seeded from them. Pineda et al. 2013 (A&A 554, A103, Fig. 21) measure it in [C II]: 1.1 to
/// 2.2 M☉ pc⁻² with helium in every ring from 4.7 to 11 kpc, 1.54 on average (1.13 of hydrogen), against
/// none inside 3.5 kpc and 0.4 at 12.6 kpc. Their uncertainty is 30%.
const CO_DARK_SURFACE_DENSITY: f64 = 1.54 / GAS_PER_HYDROGEN;
const CO_DARK_INNER_PC: (f64, f64) = (3500.0, 4750.0);
const CO_DARK_OUTER_PC: (f64, f64) = (10_500.0, 13_000.0);
/// Radius (pc) and hydrogen mass (M☉) of its complexes: the medians, by atomic mass, of the catalogued
/// clouds' envelopes within 1.2 kpc of Sol (`data/catalogued_clouds.json`), the diffuse gas around the
/// CO-bright clouds that a dust map does see.
const CO_DARK_RADIUS_PC: f64 = 14.7;
const CO_DARK_MASS_SOLAR: f64 = 2340.0;

/// Surface density (M☉ pc⁻², hydrogen only) of CO-dark gas at (x, y). It follows the gas arms as the
/// CO-bright clouds do, and near Sol the catalogued clouds hold it.
fn co_dark_surface_density(x: f64, y: f64) -> f64 {
    let radius = hypot(x, y);
    let rise = morphology::smooth_transition((radius - CO_DARK_INNER_PC.0) / (CO_DARK_INNER_PC.1 - CO_DARK_INNER_PC.0));
    let fall = morphology::smooth_transition((CO_DARK_OUTER_PC.1 - radius) / (CO_DARK_OUTER_PC.1 - CO_DARK_OUTER_PC.0));
    CO_DARK_SURFACE_DENSITY * rise * fall * clouds::molecular_arm_contrast(radius, atan2(y, x)) * catalogue_fade(x, y)
}

/// Radial metallicity factor for interstellar dust per H, relative to R₀ (Giannetti et al. 2017,
/// eq. 2), floored smoothly inside 4 kpc.
pub(super) fn dust_metallicity_scale(radius: f64) -> f64 {
    let dex = |r: f64| pow(10.0, -GAS_TO_DUST_GRADIENT_PER_PC * (r - SOLAR_RADIUS_PC));
    static INNER: OnceLock<f64> = OnceLock::new();
    soft_min(dex(radius), *INNER.get_or_init(|| dex(GAS_TO_DUST_INNER_LIMIT_PC)))
}

/// The completeness limit M_min (M☉, hydrogen) of the **catalogued** clouds near Sol at
/// heliocentric distance `distance_pc` toward Galactic longitude and latitude (degrees): Σ_min Ω_min d²
/// of the catalogue whose footprint holds that point, infinite outside every footprint (ADR 0002).
/// Every cloud at least this massive there is catalogued; seeded **molecular clouds** are drawn only
/// below it.
pub fn catalogue_completeness_mass(distance_pc: f64, longitude_deg: f64, latitude_deg: f64) -> f64 {
    let (l, b) = (longitude_deg.to_radians(), latitude_deg.to_radians());
    let h = [distance_pc * cos(b) * cos(l), distance_pc * cos(b) * sin(l), distance_pc * sin(b)];
    catalogue::Catalogue::get().completeness_mass(h)
}

/// Hydrogen nuclei per unit reddening, N_H/E(B−V) (cm⁻² mag⁻¹), of fully depleted gas at
/// galactocentric `(x, y)`: the gas of **molecular clouds** and of the atomic envelopes of
/// **catalogued** clouds. The catalogue reduction turns a dust map's reddening into hydrogen with
/// it, so the medium gives the map's reddening back.
pub fn cloud_hydrogen_per_reddening(x: f64, y: f64) -> f64 {
    DEPLETED_HYDROGEN_PER_REDDENING / dust_metallicity_scale(hypot(x, y))
}

/// Temperatures (K), from Ferrière 2001 (Rev. Mod. Phys. 73, 1031, Table I) unless noted: cold
/// atomic gas 50–100 K (80 K; Heiles & Troland 2003, ApJ 586, 1067, find a mass-weighted ~70 K),
/// molecular gas 10–20 K (15 K). Warm atomic gas mixes the warm neutral medium (6000–10 000 K;
/// 8000 K) with the thermally unstable gas counted with it (250–1000 K; 500 K): 20 of the warm
/// disc's 62 parts are unstable (Murray et al. 2018), the extraplanar layer is all warm neutral, so
/// warm atomic gas warms from ~5600 K at the plane to 8000 K high above it.
const COLD_ATOMIC_TEMPERATURE: f64 = 80.0;
const MOLECULAR_TEMPERATURE: f64 = 15.0;
/// CO-dark gas: what Pineda et al. 2013 (§5.2.1) take to turn [C II] into its column.
const CO_DARK_TEMPERATURE: f64 = 100.0;
const WARM_NEUTRAL_TEMPERATURE: f64 = 8000.0;
const UNSTABLE_TEMPERATURE: f64 = 500.0;
const UNSTABLE_SHARE: f64 = 0.20;
const WARM_DISC_TEMPERATURE: f64 =
    (UNSTABLE_SHARE * UNSTABLE_TEMPERATURE + (WARM_DISC_SHARE - UNSTABLE_SHARE) * WARM_NEUTRAL_TEMPERATURE) / WARM_DISC_SHARE;
/// Hot disc gas: the median of Nakashima et al. 2018, 0.26 keV; hot halo gas: Miller & Bregman 2015,
/// log T = 6.3.
const HOT_DISC_TEMPERATURE: f64 = 3.0e6;
const HOT_HALO_TEMPERATURE: f64 = 2.0e6;
/// Warm ionised gas is photoionised and heated at a rate per volume ∝ n², plus a supplemental
/// heating ∝ n that cooling (∝ n²) balances at a higher temperature where the gas is thinner
/// (Reynolds, Haffner & Tufte 1999, ApJ 525, L21). Its temperature therefore rises as the density
/// inside its clouds, n_c = n / f, falls: T = T_p + ΔT x/(1 + x) with x = n_s / n_c, from T_p =
/// 6000 K (photoionisation alone) to T_p + ΔT = 12 000 K. n_s = 0.0565 cm⁻³ puts YMW16's mid-plane
/// clouds (n₁₀/f₀ = 0.28 cm⁻³) at 7000 K, which then gives ~9200 K at 1 kpc, as [N II]/Hα shows
/// (Haffner, Reynolds & Tufte 1999, ApJ 523, 223: ~7000 K at the plane, > 9000 K by |z| ≈ 1 kpc).
const WARM_IONISED_PHOTOIONISED_TEMPERATURE: f64 = 6000.0;
const WARM_IONISED_SUPPLEMENTAL_RISE: f64 = 6000.0;
const WARM_IONISED_SUPPLEMENTAL_DENSITY: f64 = 0.0565;
/// Warm ionised filling factor f(z) = 0.04 e^{|z|/0.70 kpc}, reaching 0.30 at 1–1.5 kpc (Gaensler et
/// al. 2008, PASA 25, 184), joined to its ceiling by a smooth minimum.
const WARM_IONISED_FILLING_MIDPLANE: f64 = 0.04;
const WARM_IONISED_FILLING_HEIGHT_PC: f64 = 700.0;
const WARM_IONISED_FILLING_MAX: f64 = 0.30;
/// Hot disc gas fills cavities at the Local Bubble's interior density: n_e = 4.68×10⁻³ cm⁻³ (Snowden
/// et al. 2014, ApJ 791, L14), 1.2 electrons per hydrogen nucleus in fully ionised gas. Near the Sun
/// that gives ~12% of the volume, against Ferrière 1998's ~20% (via Ferrière 2001).
const HOT_CAVITY_DENSITY: f64 = 4.68e-3 / 1.2;
/// The fraction of each phase's hydrogen that is ionised: typical values in the cold and warm
/// neutral media (Wolfire et al. 2003, ApJ 587, 278: x_e ~ 10⁻³ and ~ 10⁻²) and in molecular clouds
/// (~10⁻⁷, Dalgarno 2006, PNAS 103, 12269); warm ionised gas 0.95 (H⁺/H ≳ 0.9, Reynolds et al. 1998);
/// hot gas fully ionised; in CO-dark gas the carbon alone is ionised (Sofia et al. 2004: 1.6×10⁻⁴ per H).
const IONISED_FRACTION: PerPhase = PerPhase([5e-4, 0.02, 1e-7, 0.95, 1.0, 1.0, 1.5e-4]);

/// Warm ionised filling factor at height `z_rel` above the gas mid-plane.
fn warm_ionised_filling(z_rel: f64) -> f64 {
    soft_min(WARM_IONISED_FILLING_MIDPLANE * exp(z_rel.abs() / WARM_IONISED_FILLING_HEIGHT_PC), WARM_IONISED_FILLING_MAX)
}

/// How many galaxy seeds' media (about 31 MiB each, fully built) stay in memory between uses.
const SEEDS_KEPT: usize = 4;

/// Each seed's H II regions are built once and shared by every [`Medium`] of that seed.
fn hii_cache(seed: u64) -> Arc<OnceLock<HiiIndex>> {
    static CACHE: PerSeed<OnceLock<HiiIndex>> = PerSeed::new(SEEDS_KEPT);
    CACHE.get(seed, OnceLock::new)
}

/// Temperature (K) of warm ionised gas of mean density `density` (cm⁻³) where its filling factor is
/// `filling`: photoionised gas warmed by the supplemental heating that dominates where it is sparse.
fn warm_ionised_temperature(filling: f64, density: f64) -> f64 {
    let x = WARM_IONISED_SUPPLEMENTAL_DENSITY * filling / density.max(f64::MIN_POSITIVE);
    WARM_IONISED_PHOTOIONISED_TEMPERATURE + WARM_IONISED_SUPPLEMENTAL_RISE * x / (1.0 + x)
}

/// The derived state of each phase at a point.
#[derive(Clone, Copy)]
struct State {
    temperature: PerPhase,
    filling_factor: PerPhase,
}

impl State {
    /// At radius R and height `z_rel` above the gas mid-plane, where each phase has density `gas`.
    /// `in_molecular_cloud` says whether the centre is in a molecular cloud's molecular gas, and
    /// `central` whether that cloud is in the **central molecular zone**. `gas` holds the smooth
    /// phases; the **Fermi** and **eROSITA bubbles**' hot gas, `bubble`, joins hot halo gas at its
    /// own temperature.
    fn at(radius: f64, z_rel: f64, gas: PerPhase, in_molecular_cloud: bool, central: bool, bubble: bubbles::Gas) -> State {
        let flare = atomic_flare(radius);
        let disc = WARM_DISC_SHARE * exponential_mean(z_rel, z_rel, WARM_SCALE_HEIGHT_PC * flare);
        let extraplanar = EXTRAPLANAR_SHARE * exponential_mean(z_rel, z_rel, EXTRAPLANAR_SCALE_HEIGHT_PC * flare);
        let warm = if disc + extraplanar > 0.0 {
            (disc * WARM_DISC_TEMPERATURE + extraplanar * WARM_NEUTRAL_TEMPERATURE) / (disc + extraplanar)
        } else {
            WARM_NEUTRAL_TEMPERATURE
        };
        let wim_filling = warm_ionised_filling(z_rel);
        let wim = warm_ionised_temperature(wim_filling, gas[Phase::WarmIonised]);
        let cavity = gas[Phase::HotDisc] / HOT_CAVITY_DENSITY;
        let hot_filling = cavity / sqrt(sqrt(1.0 + cavity * cavity * cavity * cavity));
        let molecular = if central { inner::CMZ_MOLECULAR_TEMPERATURE } else { MOLECULAR_TEMPERATURE };
        let hot_halo = bubbles::halo_temperature(gas[Phase::HotHalo], bubble, HOT_HALO_TEMPERATURE);
        State {
            temperature: PerPhase([COLD_ATOMIC_TEMPERATURE, warm, molecular, wim, HOT_DISC_TEMPERATURE, hot_halo, CO_DARK_TEMPERATURE]),
            filling_factor: PerPhase([1.0, 1.0, if in_molecular_cloud { 1.0 } else { 0.0 }, wim_filling, hot_filling, 1.0, if gas[Phase::CoDark] > 0.0 { 1.0 } else { 0.0 }]),
        }
    }
}

/// The smooth layers at one place in the plane: every factor that does not depend on height, so that a
/// vertical line works them out once.
struct PlaneFactors {
    x: f64,
    y: f64,
    radius: f64,
    azimuth: f64,
    ring: Ring,
    lane_fade: f64,
    complexes_fade: f64,
    midplane_pc: f64,
}

impl PlaneFactors {
    fn new(x: f64, y: f64, midplane_pc: f64) -> PlaneFactors {
        let (radius, azimuth) = (hypot(x, y), atan2(y, x));
        PlaneFactors {
            x,
            y,
            radius,
            azimuth,
            ring: Ring::new(radius),
            lane_fade: morphology::solar_fade(radius, azimuth, SOLAR_RADIUS_PC, DUST_LANE_SOLAR_FADE_PC),
            complexes_fade: catalogue_fade(x, y),
            midplane_pc,
        }
    }

    /// See [`Contents::vertical_mean`].
    fn vertical_mean(&self, low: f64, high: f64, arm_scale: f64) -> Contents {
        let means = self.ring.vertical_means(low - self.midplane_pc, high - self.midplane_pc);
        let mut gas = self.ring.gas(&means, self.azimuth, self.complexes_fade, arm_scale) + inner::smooth_gas(self.x, self.y, low, high, self.midplane_pc);
        gas.0[Phase::HotHalo as usize] = hot_halo_mean(self.radius, low, high);
        let dust = dust_of(gas, self.ring.dust.scale(self.azimuth, self.lane_fade));
        Contents { gas, dust }
    }
}

/// What the quadratures carry: each phase's gas, and the dust it carries in units of fully depleted
/// gas at R₀ (H nuclei of that gas per cm³, or per cm² for a column).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Contents {
    gas: PerPhase,
    dust: PerPhase,
}

impl Contents {
    /// The mean contents over heights [low, high] above (x, y), with the vertical profile centred
    /// on the warped and rippled gas mid-plane `midplane_pc`.
    fn vertical_mean(x: f64, y: f64, low: f64, high: f64, midplane_pc: f64, arm_scale: f64) -> Contents {
        PlaneFactors::new(x, y, midplane_pc).vertical_mean(low, high, arm_scale)
    }

    /// Every phase's gas, then every phase's dust.
    fn values(&self) -> impl Iterator<Item = f64> {
        self.gas.0.into_iter().chain(self.dust.0)
    }

    /// Whether a coarser estimate agrees with this one to `tolerance` of `scale` (or of this one,
    /// where that is larger) in every phase's gas and dust.
    fn settles(&self, coarse: &Contents, scale: &Contents, tolerance: f64) -> bool {
        coarse.values().zip(self.values()).zip(scale.values()).all(|((c, q), s)| (q - c).abs() <= tolerance * s.max(q.abs()) || q == c)
    }

    fn add_scaled(&mut self, other: Contents, weight: f64) {
        self.gas.add_scaled(other.gas, weight);
        self.dust.add_scaled(other.dust, weight);
    }

    /// Add the **Magellanic Stream**'s gas: its atomic gas is warm atomic gas of the medium and its
    /// ionised gas warm ionised gas, each with the Stream's own (metal-poor) dust.
    fn add_stream(&mut self, stream: local_group::StreamGas) {
        self.gas.0[Phase::WarmAtomic as usize] += stream.atomic;
        self.dust.0[Phase::WarmAtomic as usize] += stream.atomic_dust;
        self.gas.0[Phase::WarmIonised as usize] += stream.ionised;
        self.dust.0[Phase::WarmIonised as usize] += stream.ionised_dust;
    }

    /// Molecular gas lives only in clouds (ADR 0001) and CO-dark gas in complexes (the smooth layers hold neither); catalogued
    /// clouds' atomic envelopes and the diffuse phases' complexes add to the smooth layers.
    fn add_clouds(&mut self, clouds: CloudGas) {
        for (k, p) in clouds.phase.iter().enumerate() {
            self.gas.0[k] += p.gas;
            self.dust.0[k] += p.dust;
        }
    }

    /// H II regions' ionised gas is warm ionised gas.
    fn add_hii(&mut self, hii: GasDust) {
        self.gas.0[Phase::WarmIonised as usize] += hii.gas;
        self.dust.0[Phase::WarmIonised as usize] += hii.dust;
    }

    /// Pillars, globules and what they took from filaments are molecular gas.
    fn add_molecular(&mut self, gas: GasDust) {
        self.gas.0[Phase::Molecular as usize] += gas.gas;
        self.dust.0[Phase::Molecular as usize] += gas.dust;
    }

    fn sample(&self, clouds: &PointMolecular, small: SmallClouds, hii_region: Option<HiiRegionId>, state: State, centre: [f64; 3], remnant: Option<RemnantId>) -> Sample {
        Sample {
            remnant,
            density: self.gas,
            dust: self.dust * DEPLETED_DUST_PER_HYDROGEN_G,
            molecular_cloud: clouds.molecular_cloud,
            filament: clouds.filament,
            prestellar_core: clouds.prestellar_core,
            pillar: small.pillar,
            globule: small.globule,
            bubble: local::bubble_at(centre),
            warm_cloud: local::warm_cloud_at(centre),
            temperature: state.temperature,
            ionised_fraction: IONISED_FRACTION,
            filling_factor: state.filling_factor,
            hii_region,
        }
    }
}

/// The **pillar** and **globule** at a point.
#[derive(Clone, Copy, Default)]
struct SmallClouds {
    pillar: Option<PillarId>,
    globule: Option<GlobuleId>,
}

impl Add for Contents {
    type Output = Contents;
    fn add(mut self, other: Contents) -> Contents {
        self.add_scaled(other, 1.0);
        self
    }
}

impl Mul<f64> for Contents {
    type Output = Contents;
    fn mul(self, weight: f64) -> Contents {
        Contents { gas: self.gas * weight, dust: self.dust * weight }
    }
}

/// Horizontal quadrature: a cube no wider than this (pc) first tries an 8×8-point Gauss–Legendre rule
/// on its square, halved at most `SQUARE_MAX_DEPTH` times. Wider cubes, and those the rule does not
/// settle, integrate over their square in polar coordinates (`polar`), in which the layers' narrow
/// radial transitions lie along one axis.
const SQUARE_MAX_PC: f64 = 3200.0;
const SQUARE_MAX_DEPTH: u32 = 2;
/// A square is settled once the rule on it agrees with the same rule on its four quarters to this
/// fraction of the cube's mean density (or of the square's own, where that is larger), phase by
/// phase; the polar quadrature's radial panels, likewise with their two halves. The finer estimate,
/// which is kept, is far closer still.
const SAMPLE_TOLERANCE: f64 = 1e-10;
/// Line panels start at most this long (pc) and split until two halves agree to this fraction.
const LINE_PANEL_PC: f64 = 2000.0;
const LINE_TOLERANCE: f64 = 1e-11;
/// A panel whose column is below this (cm⁻³ pc) is not refined further.
const LINE_FLOOR: f64 = 1e-12;
const LINE_MAX_DEPTH: u32 = 40;

/// Step size (pc) for bracketing crossings of the warped and rippled mid-plane along a sight line.
const LINE_CROSSING_STEP_PC: f64 = 1000.0;
const LINE_BISECTION_STEPS: usize = 50;

impl Medium {
    pub fn new(galaxy_seed: u64) -> Medium {
        Medium {
            seed: galaxy_seed,
            ripples: MidplaneRipples::new(galaxy_seed),
            clouds: Arc::new(OnceLock::new()),
            complexes: Arc::new(OnceLock::new()),
            field_model: FieldModel::default(),
            local_group: Arc::new(OnceLock::new()),
            hii: hii_cache(galaxy_seed),
            local: Arc::new(OnceLock::new()),
            remnants: Arc::new(OnceLock::new()),
            shadows: Arc::new(OnceLock::new()),
            bok: Arc::new(OnceLock::new()),
        }
    }

    /// The medium of a galaxy seed that every caller shares, so its indexes (seconds to build, about
    /// 31 MiB) are built once. The last few seeds used stay in memory. [`Medium::new`] is for
    /// callers that need indexes of their own.
    pub fn shared(galaxy_seed: u64) -> Arc<Medium> {
        static CACHE: PerSeed<Medium> = PerSeed::new(SEEDS_KEPT);
        CACHE.get(galaxy_seed, || Medium::new(galaxy_seed))
    }

    /// The same medium with another member of the published **Galactic magnetic field** ensembles.
    pub fn with_field_model(mut self, field_model: FieldModel) -> Medium {
        self.field_model = field_model;
        self
    }

    /// Which UF23 and UF26 models the **Galactic magnetic field** uses.
    pub fn field_model(&self) -> FieldModel {
        self.field_model
    }

    /// The **Galactic magnetic field** at `p` (galactocentric pc): the UF23 coherent field with its
    /// striation and the UF26 random field, their discs following the **gas warp**, plus the
    /// random field inside the **Fermi bubbles**.
    pub fn magnetic_field(&self, p: [f64; 3]) -> MagneticField {
        let bubble_field = bubbles::FERMI_FIELD_RMS * bubbles::fermi_template(p);
        field::magnetic_field(self.field_model, p, self.midplane_pc(p[0], p[1]), bubble_field)
    }

    /// **Cosmic rays** at `p` (galactocentric pc): proton, electron and positron spectra.
    pub fn cosmic_rays(&self, p: [f64; 3]) -> CosmicRays {
        let sun = crate::model::SUN;
        CosmicRays::new(p, self.midplane_pc(p[0], p[1]), sun, self.midplane_pc(sun[0], sun[1]))
    }

    /// Height (pc) of the full **gas warp** (`GLOSSARY.md`) at galactocentric `(x, y)` in parsecs:
    /// the smooth Levine, Blitz & Heiles 2006 component ([`smooth_gas_warp_pc`]) plus seeded outer
    /// scalloping (`m = 10, 15`) and inner disc corrugations.
    ///
    /// Shared by every disc **gas phase** (their flares are measured from this surface),
    /// **interstellar dust**, and available to the Galactic magnetic-field disc. **Hot halo gas**
    /// does not warp, and the **stellar warp** in [`morphology`] is separate.
    pub fn midplane_pc(&self, x: f64, y: f64) -> f64 {
        midplane_height(&self.ripples, x, y)
    }

    fn point(&self, p: [f64; 3]) -> Contents {
        Contents::vertical_mean(p[0], p[1], p[2], p[2], self.midplane_pc(p[0], p[1]), self.hii_index().arm_scale)
    }

    fn hii_index(&self) -> &HiiIndex {
        self.hii.get_or_init(|| {
            let warm_ionised = |p: [f64; 3]| {
                let z = p[2] - self.midplane_pc(p[0], p[1]);
                let (smooth, arms) = warm_ionised_parts(p[0], p[1], z, z);
                WarmIonisedAt { total: smooth + arms, arms, filling: warm_ionised_filling(z) }
            };
            HiiIndex::build(self.seed, warm_ionised, WARM_IONISED_ARM_HYDROGEN_SOLAR, self.cloud_index())
        })
    }

    fn shadows(&self) -> &ShadowIndex {
        self.shadows.get_or_init(|| ShadowIndex::new(self.hii_index().regions()))
    }

    fn region_shadows(&self, region_index: usize) -> Arc<clouds::RegionShadows> {
        self.shadows().get(region_index, self.cloud_index(), self.hii_index().regions())
    }

    fn bok_index(&self) -> &BokIndex {
        self.bok.get_or_init(|| {
            let known: Vec<_> = self.cloud_index().known_globules().map(|c| (c.id, c.centre_pc, c.radius_pc, c.mass_solar)).collect();
            BokIndex::build(self.seed, &known, |x, y| self.midplane_pc(x, y))
        })
    }

    /// Every **pillar** in the galaxy's **H II regions**, in canonical order.
    pub fn pillars(&self) -> impl Iterator<Item = Pillar> + '_ {
        ShadowIndex::stream_regions(self.cloud_index(), self.hii_index().regions()).flat_map(|rs| rs.pillars)
    }

    /// Every **globule** in the galaxy, in canonical order: the **cometary globules** and
    /// **globulettes** of its **H II regions**, then its **Bok globules** (some 300 000).
    pub fn globules(&self) -> impl Iterator<Item = Globule> + '_ {
        ShadowIndex::stream_regions(self.cloud_index(), self.hii_index().regions())
            .flat_map(|rs| rs.globules)
            .chain(self.bok_index().globules())
    }

    /// Look up one **pillar** by its [`PillarId`].
    pub fn pillar(&self, id: PillarId) -> Option<Pillar> {
        self.shadows().pillar(id, self.cloud_index(), self.hii_index().regions())
    }

    /// Look up one **globule** by its [`GlobuleId`].
    pub fn globule(&self, id: GlobuleId) -> Option<Globule> {
        self.globules().find(|g| g.id == id)
    }

    /// Every **ionised rim** on a **pillar**, a **cometary globule** or a **molecular cloud** lit by light
    /// leaking from an **H II region**. The rim of a region's own wall is its shell ([`HiiRegion`]).
    pub fn ionised_rims(&self) -> impl Iterator<Item = IonisedRim> + '_ {
        ShadowIndex::stream_regions(self.cloud_index(), self.hii_index().regions())
            .flat_map(|rs| rs.rims.into_rims())
            .chain(self.hii_index().cloud_rims().rims().iter().copied())
    }

    /// Ionised rims whose region or cloud sphere overlaps the shell `[near_pc, far_pc)` around
    /// `observer_pc`. Avoids computing pillars for distant H II regions when baking a near layer.
    pub fn ionised_rims_in_range(&self, observer_pc: [f64; 3], near_pc: f64, far_pc: f64) -> Vec<IonisedRim> {
        let overlaps = |c: [f64; 3], r: f64| -> bool {
            let d = sqrt(
                (c[0] - observer_pc[0]).powi(2)
                    + (c[1] - observer_pc[1]).powi(2)
                    + (c[2] - observer_pc[2]).powi(2),
            );
            d + r >= near_pc && d - r <= far_pc
        };
        let regions = self.hii_index().regions();
        let mut out = Vec::new();
        for (idx, region) in regions.iter().enumerate() {
            let (c, r) = clouds::region_bound(region);
            if overlaps(c, r) {
                let rs = self.region_shadows(idx);
                out.extend(rs.rims.rims().iter().copied().filter(|rim| overlaps(rim.centre_pc, rim.outer_radius_pc)));
            }
        }
        out.extend(
            self.hii_index()
                .cloud_rims()
                .rims()
                .iter()
                .copied()
                .filter(|rim| overlaps(rim.centre_pc, rim.outer_radius_pc)),
        );
        out
    }

    /// Look up one **H II region** by its [`HiiRegionId`].
    pub fn hii_region(&self, id: HiiRegionId) -> Option<HiiRegion> {
        self.hii_index().region(id)
    }

    /// Every **H II region** in the galaxy, in canonical order (by young group).
    pub fn hii_regions(&self) -> impl Iterator<Item = HiiRegion> + '_ {
        self.hii_index().regions().iter().copied()
    }

    /// Hydrogen density (cm⁻³) at a point of the warm ionised gas **H II regions** hold: their
    /// bubbles, the **ionised rims** they light, and the halos of spiral-arm gas their leaked light
    /// ionises. [`Medium::sample`] includes it in the warm ionised phase; the rest of that phase is the
    /// diffuse layer.
    pub fn hii_density(&self, p: [f64; 3]) -> f64 {
        self.hii_index().point(p).0.gas + self.shadows().rim_point(p, self.cloud_index(), self.hii_index().regions()).gas
    }

    /// Hydrogen column (cm⁻²) along the straight line between two points of the warm ionised gas
    /// **H II regions** hold (their bubbles and halos): the part of [`Medium::column`]'s warm ionised
    /// column that [`Medium::hii_density`] describes.
    pub fn hii_column(&self, from_pc: [f64; 3], to_pc: [f64; 3]) -> f64 {
        let d = [to_pc[0] - from_pc[0], to_pc[1] - from_pc[1], to_pc[2] - from_pc[2]];
        let length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        if length == 0.0 {
            return 0.0;
        }
        let rims = self.shadows().rim_column(from_pc, d.map(|v| v / length), length, self.cloud_index(), self.hii_index().regions()).gas;
        (self.hii_index().column(from_pc, to_pc, length).gas + rims) * PC_CM
    }

    /// Temperature (K) and volume filling factor of warm ionised gas of mean density `density`
    /// (cm⁻³) at `p`, as [`Medium::sample`] derives them for its own density there.
    pub fn warm_ionised_conditions(&self, p: [f64; 3], density: f64) -> (f64, f64) {
        let filling = warm_ionised_filling(p[2] - self.midplane_pc(p[0], p[1]));
        (warm_ionised_temperature(filling, density), filling)
    }

    /// Temperature (K) of warm ionised clouds of hydrogen density `cloud_density` (cm⁻³, the mean
    /// density over the filling factor): the rule [`Medium::warm_ionised_conditions`] applies.
    pub fn warm_ionised_cloud_temperature(cloud_density: f64) -> f64 {
        warm_ionised_temperature(1.0, cloud_density)
    }

    /// Reddening E(B−V) per parsec (mag pc⁻¹) of the smooth layers at `p`, atomic and warm ionised,
    /// without any cloud. The catalogue reduction (`gx_stats reduce-clouds`) subtracts it from a dust map so
    /// that **catalogued** clouds carry only the dust in excess of the smooth medium, and the two
    /// together reproduce the map instead of double counting it.
    pub fn smooth_reddening_per_pc(&self, p: [f64; 3]) -> f64 {
        self.point(p).dust.total() * PC_CM / DEPLETED_HYDROGEN_PER_REDDENING
    }

    /// The catalogued medium nearest Sol: the bubbles carving this seed's smooth layers, their
    /// shells and the warm clouds.
    fn local(&self) -> &LocalMedium {
        self.local.get_or_init(|| LocalMedium::build(|p| self.point(p)))
    }

    fn cloud_index(&self) -> &CloudIndex {
        self.clouds.get_or_init(|| CloudIndex::build(self.seed, |x, y| self.midplane_pc(x, y)))
    }

    fn complexes(&self) -> &[CloudIndex] {
        self.complexes.get_or_init(|| {
            complex_populations().iter().map(|population| CloudIndex::complexes(self.seed, population, |x, y| self.midplane_pc(x, y))).collect()
        })
    }

    /// The gas of every population of complexes at a point.
    fn complexes_point(&self, p: [f64; 3]) -> CloudGas {
        self.complexes().iter().fold(CloudGas::default(), |sum, index| sum.add(index.point(p).total))
    }

    /// Look up one **molecular cloud** by its [`MolecularCloudId`].
    pub fn molecular_cloud(&self, id: MolecularCloudId) -> Option<MolecularCloud> {
        self.cloud_index().molecular_cloud(id)
    }

    /// Every **filament** of a molecular cloud, with its **prestellar cores**, in canonical order.
    /// A 10⁴ M☉ cloud has some hundreds, a 10⁶ M☉ cloud some tens of thousands.
    pub fn filaments(&self, cloud: MolecularCloudId) -> Vec<Filament> {
        self.cloud_index().filaments(cloud)
    }

    /// Look up one **filament**, with its **prestellar cores**, by its [`FilamentId`].
    pub fn filament(&self, id: FilamentId) -> Option<Filament> {
        self.cloud_index().filament(id)
    }

    /// Look up one **prestellar core** by its [`PrestellarCoreId`].
    pub fn prestellar_core(&self, id: PrestellarCoreId) -> Option<PrestellarCore> {
        self.filament(id.filament())?.cores.into_iter().find(|core| core.id == id)
    }

    /// Every **filament** whose gas reaches within `radius_pc` of `centre_pc`, with its **prestellar
    /// cores**, in canonical order: the dense structure around a point, such as in the wall of an
    /// **H II region**.
    pub fn filaments_within(&self, centre_pc: [f64; 3], radius_pc: f64) -> Vec<Filament> {
        self.cloud_index().filaments_within(centre_pc, radius_pc)
    }

    /// Hydrogen column (cm⁻²) along the straight line between two points of the molecular gas in
    /// **filaments** and their **prestellar cores**, and in the **pillars** and **globules** ionisation
    /// fronts made of them: a part of [`Medium::column`]'s molecular column.
    pub fn filament_column(&self, from_pc: [f64; 3], to_pc: [f64; 3]) -> f64 {
        let d = [to_pc[0] - from_pc[0], to_pc[1] - from_pc[1], to_pc[2] - from_pc[2]];
        let length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        if length == 0.0 {
            return 0.0;
        }
        (self.cloud_index().columns(from_pc, to_pc, length).1
            + self.shadows().column(from_pc, d.map(|v| v / length), length, self.cloud_index(), self.hii_index().regions()).gas)
            * PC_CM
    }

    /// The **Local Group galaxies** and the **Magellanic Stream**: the catalogued galaxies, and the
    /// density and emissivity of the four modelled in 3D and of the Stream at a point or along a line.
    pub fn local_group(&self) -> &LocalGroup {
        self.local_group.get_or_init(|| LocalGroup::new(self.seed))
    }

    /// Every **molecular cloud** in the galaxy, in canonical order.
    pub fn molecular_clouds(&self) -> impl Iterator<Item = MolecularCloud> + '_ {
        self.cloud_index().molecular_clouds()
    }

    fn remnant_index(&self) -> &RemnantIndex {
        self.remnants.get_or_init(|| RemnantIndex::get(self))
    }

    /// Every **supernova remnant** and **superbubble** in the galaxy today, in canonical order:
    /// remnants of young-group stars, of older field stars and of Type Ia supernovae, then
    /// superbubbles, then catalogued remnants.
    pub fn remnants(&self) -> impl Iterator<Item = Remnant> + '_ {
        self.remnant_index().remnants().iter().copied()
    }

    /// The derived **supernova remnants** the catalogue replaced: those a radio survey from Sol
    /// would have catalogued (above Green's surface-brightness limit, and within 1 kpc or at least
    /// 4′ across). They are not in the medium; with its derived remnants they are the model's own
    /// population, to compare with the catalogue.
    pub fn replaced_remnants(&self) -> impl Iterator<Item = Remnant> + '_ {
        self.remnant_index().replaced().iter().copied()
    }

    /// Look up one **supernova remnant** or **superbubble** by its [`RemnantId`].
    pub fn remnant(&self, id: RemnantId) -> Option<Remnant> {
        self.remnant_index().remnant(id)
    }

    /// Supernovae of each type in the last `within_yr` years (at most 10⁶), whether or not their
    /// remnants survive.
    pub fn supernova_counts(&self, within_yr: f64) -> SupernovaCounts {
        self.remnant_index().supernova_counts(within_yr)
    }

    /// Mean density of each phase, and of its interstellar dust, over the axis-aligned cube of side
    /// `scale_pc` centred on `centre_pc` (a point when the scale is 0). The mean over a cube equals
    /// the mean of the means over its eight half-size cubes at every scale: exactly in height, where
    /// the profiles are integrated analytically, and to well within 10⁻⁹ across, where adaptive
    /// quadrature holds every cube to the same tolerance of its own mean.
    pub fn sample(&self, centre_pc: [f64; 3], scale_pc: f64) -> Sample {
        let half = 0.5 * scale_pc.max(0.0);
        let mut clouds = self.cloud_index().point(centre_pc);
        let shadow = self.shadows().point(centre_pc, self.cloud_index(), self.hii_index().regions());
        // A filament whose gas here has all gone into a shadow is no longer here.
        if shadow.taken.is_some_and(|(id, n)| clouds.filament == Some(id) && clouds.filament_density - n <= 1e-9 * n) {
            clouds.filament = None;
        }
        let (bok, bok_globule) = self.bok_index().point(centre_pc);
        let known = || clouds.molecular_cloud.and_then(|id| self.bok_index().known(id));
        let small = SmallClouds { pillar: shadow.pillar, globule: shadow.globule.or(bok_globule).or_else(known) };
        let molecular_cloud = clouds.molecular_cloud;
        let mut point = self.point(centre_pc) + self.local().point(centre_pc);
        point.add_clouds(clouds.total);
        point.add_molecular(shadow.gas);
        point.add_molecular(bok);
        point.add_clouds(self.complexes_point(centre_pc));
        point.add_stream(local_group::magellanic_stream().point(centre_pc));
        let midplane = self.midplane_pc(centre_pc[0], centre_pc[1]);
        // A catalogued cloud's atomic envelope reports the cloud but holds no molecular gas.
        let in_molecular_gas = point.gas[Phase::Molecular] > 0.0;
        let central = in_molecular_gas && molecular_cloud.is_some_and(MolecularCloudId::is_central);
        let bubble_gas = bubbles::point(centre_pc);
        let (hii_point, hii_region) = self.hii_index().point(centre_pc);
        point.add_hii(hii_point);
        point.add_hii(self.shadows().rim_point(centre_pc, self.cloud_index(), self.hii_index().regions()));
        let mut state = State::at(hypot(centre_pc[0], centre_pc[1]), centre_pc[2] - midplane, point.gas, in_molecular_gas, central, bubble_gas);
        let remnant = self.remnant_index().point(centre_pc);
        if let Some(r) = remnant {
            state.temperature.0[Phase::HotDisc as usize] = r.interior_temperature_k;
            state.filling_factor.0[Phase::HotDisc as usize] = 1.0;
        }
        let remnant = remnant.map(|r| r.id);
        if half == 0.0 {
            point.gas.0[Phase::HotHalo as usize] += bubble_gas.total();
            return point.sample(&clouds, small, hii_region, state, centre_pc, remnant);
        }
        let (low, high) = (centre_pc[2] - half, centre_pc[2] + half);
        let mut contents = self.smooth_mean([centre_pc[0], centre_pc[1]], scale_pc, low, high);
        contents.add_clouds(self.cloud_index().cube_mean(centre_pc, scale_pc));
        for index in self.complexes() {
            contents.add_clouds(index.cube_mean(centre_pc, scale_pc));
        }
        contents.gas.0[Phase::HotHalo as usize] += bubbles::cube_mean(centre_pc, scale_pc);
        contents.add_stream(local_group::magellanic_stream().cube(centre_pc, scale_pc));
        contents.add_hii(self.hii_index().cube_mean(centre_pc, scale_pc));
        let (corner, end) = (centre_pc.map(|c| c - half), centre_pc.map(|c| c + half));
        let share = 1.0 / (scale_pc * scale_pc * scale_pc);
        contents.add_molecular(self.shadows().box_integral(corner, end, self.cloud_index(), self.hii_index().regions()).scaled(share));
        contents.add_molecular(self.bok_index().box_integral(corner, end).scaled(share));
        contents.add_hii(self.shadows().rim_box_integral(corner, end, self.cloud_index(), self.hii_index().regions()).scaled(share));
        contents.add_scaled(self.local().cube_mean(centre_pc, scale_pc), 1.0);
        contents.sample(&clouds, small, hii_region, state, centre_pc, remnant)
    }

    /// Mean of the smooth layers over the square of side `side` centred on (x, y), between heights
    /// `low` and `high` above the Galactic plane.
    fn smooth_mean(&self, [x, y]: [f64; 2], side: f64, low: f64, high: f64) -> Contents {
        let arm_scale = self.hii_index().arm_scale;
        let half = 0.5 * side;
        if side <= SQUARE_MAX_PC {
            let f = |x: f64, y: f64| Contents::vertical_mean(x, y, low, high, self.midplane_pc(x, y), arm_scale);
            let square = Square::new(&f, x - half, y - half, side);
            if let Some(mean) = square.refine(&f, square.fine, 0) {
                return mean;
            }
        }
        polar::mean(&self.ripples, arm_scale, [x - half, x + half, y - half, y + half], low, high)
    }

    /// Column of each phase, of hydrogen and of interstellar dust along the straight line between
    /// two points (the integral of the point densities along it), with the reddening and extinction
    /// of that interstellar dust.
    pub fn column(&self, from_pc: [f64; 3], to_pc: [f64; 3]) -> Column {
        let d = [to_pc[0] - from_pc[0], to_pc[1] - from_pc[1], to_pc[2] - from_pc[2]];
        let length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        let mut column = Contents::default();
        if length > 0.0 {
            let pos = |t: f64| [from_pc[0] + t * d[0], from_pc[1] + t * d[1], from_pc[2] + t * d[2]];
            // A vertical line stays over one place in the plane.
            let vertical = (d[0] == 0.0 && d[1] == 0.0).then(|| PlaneFactors::new(from_pc[0], from_pc[1], self.midplane_pc(from_pc[0], from_pc[1])));
            let arm_scale = self.hii_index().arm_scale;
            let at = |t: f64| {
                let p = pos(t);
                match &vertical {
                    Some(plane) => plane.vertical_mean(p[2], p[2], arm_scale),
                    None => self.point(p),
                }
            };
            let signed_height = |t: f64| {
                let p = pos(t);
                p[2] - vertical.as_ref().map_or_else(|| self.midplane_pc(p[0], p[1]), |plane| plane.midplane_pc)
            };
            // Break where the line crosses the warped/rippled mid-plane and where it passes closest to the axis.
            let mut breaks = vec![0.0, 1.0];
            let steps = libm::ceil(length / LINE_CROSSING_STEP_PC).max(1.0) as usize;
            let mut prev_t = 0.0;
            let mut prev_dz = signed_height(0.0);
            for k in 1..=steps {
                let t = k as f64 / steps as f64;
                let dz = signed_height(t);
                if dz == 0.0 {
                    breaks.push(t);
                } else if (prev_dz < 0.0 && dz > 0.0) || (prev_dz > 0.0 && dz < 0.0) {
                    let (mut lo, mut hi, mut dz_lo) = (prev_t, t, prev_dz);
                    for _ in 0..LINE_BISECTION_STEPS {
                        let mid = 0.5 * (lo + hi);
                        let dz_mid = signed_height(mid);
                        if (dz_lo < 0.0 && dz_mid < 0.0) || (dz_lo > 0.0 && dz_mid > 0.0) {
                            lo = mid;
                            dz_lo = dz_mid;
                        } else {
                            hi = mid;
                        }
                    }
                    breaks.push(0.5 * (lo + hi));
                }
                prev_t = t;
                prev_dz = dz;
            }
            let planar = d[0] * d[0] + d[1] * d[1];
            if planar > 0.0 {
                breaks.push(-(from_pc[0] * d[0] + from_pc[1] * d[1]) / planar);
            }
            breaks.retain(|t| (0.0..=1.0).contains(t));
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            for pair in breaks.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                let panels = libm::ceil((b - a) * length / LINE_PANEL_PC).max(1.0) as usize;
                for k in 0..panels {
                    let (t0, t1) = (a + (b - a) * k as f64 / panels as f64, a + (b - a) * (k + 1) as f64 / panels as f64);
                    let whole = gauss_panel(&at, t0, t1);
                    column.add_scaled(adaptive(&at, t0, t1, whole, length, 0), length * PC_CM);
                }
            }
            column.add_clouds(self.cloud_index().column(from_pc, to_pc, length).scaled(PC_CM));
            for index in self.complexes() {
                column.add_clouds(index.column(from_pc, to_pc, length).scaled(PC_CM));
            }
            column.gas.0[Phase::HotHalo as usize] += bubbles::column(from_pc, to_pc);
            column.add_stream(local_group::magellanic_stream().column(from_pc, to_pc));
            let hii = self.hii_index().column(from_pc, to_pc, length);
            column.add_hii(hii.scaled(PC_CM));
            let dir = d.map(|v| v / length);
            column.add_molecular(self.shadows().column(from_pc, dir, length, self.cloud_index(), self.hii_index().regions()).scaled(PC_CM));
            column.add_molecular(self.bok_index().column(from_pc, dir, length).scaled(PC_CM));
            column.add_hii(self.shadows().rim_column(from_pc, dir, length, self.cloud_index(), self.hii_index().regions()).scaled(PC_CM));
            column.add_scaled(self.local().column(from_pc, to_pc), PC_CM);
        }
        let Contents { gas, dust } = column;
        Column {
            phase: gas,
            hydrogen: gas.total(),
            dust: dust * DEPLETED_DUST_PER_HYDROGEN_G,
            reddening: dust.total() / DEPLETED_HYDROGEN_PER_REDDENING,
        }
    }
}

/// One horizontal square of a cube with the 8×8-point Gauss–Legendre mean of the density over it
/// (`coarse`) and over each of its quarters.
struct Square {
    x: f64,
    y: f64,
    side: f64,
    coarse: Contents,
    quarters: [Contents; 4],
    /// The mean of the quarters.
    fine: Contents,
}

impl Square {
    fn new(f: &impl Fn(f64, f64) -> Contents, x: f64, y: f64, side: f64) -> Square {
        Square::with_coarse(f, x, y, side, gauss_square(f, x, y, side))
    }

    fn with_coarse(f: &impl Fn(f64, f64) -> Contents, x: f64, y: f64, side: f64, coarse: Contents) -> Square {
        let h = 0.5 * side;
        let quarters = [(0.0, 0.0), (h, 0.0), (0.0, h), (h, h)].map(|(dx, dy)| gauss_square(f, x + dx, y + dy, h));
        let fine = quarters.iter().fold(Contents::default(), |sum, &q| sum + q * 0.25);
        Square { x, y, side, coarse, quarters, fine }
    }

    /// The mean contents over the square, to `SAMPLE_TOLERANCE` of `scale` in every phase's gas and
    /// dust, or none if `SQUARE_MAX_DEPTH` halvings do not reach it.
    fn refine(&self, f: &impl Fn(f64, f64) -> Contents, scale: Contents, depth: u32) -> Option<Contents> {
        if self.fine.settles(&self.coarse, &scale, SAMPLE_TOLERANCE) {
            return Some(self.fine);
        }
        if depth >= SQUARE_MAX_DEPTH {
            return None;
        }
        let h = 0.5 * self.side;
        [(0.0, 0.0), (h, 0.0), (0.0, h), (h, h)].iter().zip(self.quarters).try_fold(Contents::default(), |sum, (&(dx, dy), coarse)| {
            Some(sum + Square::with_coarse(f, self.x + dx, self.y + dy, h, coarse).refine(f, scale, depth + 1)? * 0.25)
        })
    }
}

/// 8×8-point Gauss–Legendre mean of f over the square with corner (x, y).
fn gauss_square(f: &impl Fn(f64, f64) -> Contents, x: f64, y: f64, side: f64) -> Contents {
    let h = 0.5 * side;
    let mut sum = Contents::default();
    for (u, wu) in GAUSS_LEGENDRE_8 {
        for (v, wv) in GAUSS_LEGENDRE_8 {
            sum.add_scaled(f(x + h * (1.0 + u), y + h * (1.0 + v)), 0.25 * wu * wv);
        }
    }
    sum
}

fn gauss_panel(f: &impl Fn(f64) -> Contents, a: f64, b: f64) -> Contents {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = Contents::default();
    for (x, w) in GAUSS_LEGENDRE_5 {
        sum.add_scaled(f(mid + half * x), w * half);
    }
    sum
}

/// ∫ f dt over [a, b] given the one-panel estimate, splitting until the halves agree in every
/// phase's gas and dust.
fn adaptive(f: &impl Fn(f64) -> Contents, a: f64, b: f64, whole: Contents, length: f64, depth: u32) -> Contents {
    let mid = 0.5 * (a + b);
    let (left, right) = (gauss_panel(f, a, mid), gauss_panel(f, mid, b));
    let mut halves = left;
    halves.add_scaled(right, 1.0);
    let floor = LINE_FLOOR * (b - a) * length;
    let settled = whole.values().zip(halves.values()).all(|(c, q)| ((q - c) * length).abs() <= (LINE_TOLERANCE * (q * length).abs()).max(floor));
    if depth >= LINE_MAX_DEPTH || settled {
        return halves;
    }
    let mut sum = adaptive(f, a, mid, left, length, depth + 1);
    sum.add_scaled(adaptive(f, mid, b, right, length, depth + 1), 1.0);
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Grain mass per H atom (u) at depletion strength F*, from Jenkins 2009 Table 4: for each element,
    /// protosolar abundance log(X/H) + 12, A_X, B_X, z_X and atomic mass; the gas keeps
    /// 10^(B_X + A_X (F* − z_X)) of the element and grains hold the rest.
    fn grain_mass_per_hydrogen(depletion: f64) -> f64 {
        const TABLE_4: [(f64, f64, f64, f64, f64); 7] = [
            (8.46, -0.101, -0.193, 0.803, 12.011), // C
            (7.90, -0.000, -0.109, 0.550, 14.007), // N
            (8.76, -0.225, -0.145, 0.598, 15.999), // O
            (7.62, -0.997, -0.800, 0.531, 24.305), // Mg
            (7.61, -1.136, -0.570, 0.305, 28.086), // Si
            (7.54, -1.285, -1.513, 0.437, 55.845), // Fe
            (6.29, -1.490, -1.829, 0.599, 58.693), // Ni
        ];
        TABLE_4
            .iter()
            .map(|&(abundance, a, b, z, mass)| pow(10.0, abundance - 12.0) * mass * (1.0 - pow(10.0, b + a * (depletion - z))))
            .sum()
    }

    /// Area-weighted mean of the atomic surface density over [a, b] (pc), on 10 pc rings.
    fn mean_atomic_surface_density(a: f64, b: f64) -> f64 {
        let n = ((b - a) / 10.0) as usize;
        let (mut sum, mut area) = (0.0, 0.0);
        for k in 0..n {
            let r = a + (b - a) * (k as f64 + 0.5) / n as f64;
            sum += atomic_surface_density(r) * r;
            area += r;
        }
        sum / area
    }

    #[test]
    fn inner_atomic_disc_follows_marasco_et_al_2017_and_keeps_the_local_value_at_r0() {
        // Marasco et al. 2017, Table 1: 4.5 M☉ pc⁻² of hydrogen over 3 kpc < R < R₀.
        let inner = mean_atomic_surface_density(3000.0, SOLAR_RADIUS_PC);
        assert!((inner - 4.5).abs() < 0.05, "mean over 3 kpc–R₀: {inner}");
        // The adopted local 6.9 at R₀, and the plateau beyond R₀ unchanged up to the outer exponential.
        assert!((atomic_surface_density(SOLAR_RADIUS_PC) - 6.9).abs() < 1e-9, "{}", atomic_surface_density(SOLAR_RADIUS_PC));
        for r in [9000.0, 10_000.0, 12_000.0] {
            assert!((atomic_surface_density(r) / 6.9 - 1.0).abs() < 0.015, "Σ({r}) = {}", atomic_surface_density(r));
        }
        // About 1 at the centre, and rising monotonically to R₀.
        assert!((atomic_surface_density(0.0) - 1.0).abs() < 1e-9);
        let mut last = 0.0;
        for k in 0..=80 {
            let s = atomic_surface_density(100.0 * k as f64);
            assert!(s >= last, "falls at {} pc", 100 * k);
            last = s;
        }
    }

    /// The mean warm ionised layer (before complexes and H II regions take their shares) at `dz` above the mid-plane.
    fn wim(x: f64, y: f64, dz: f64) -> f64 {
        let (smooth, arms) = warm_ionised_parts(x, y, dz, dz);
        smooth + arms
    }

    #[test]
    fn the_mean_warm_ionised_layer_is_ymw16s_thick_sech2_disc_and_thin_ring() {
        // YMW16 (Yao, Manchester & Wang 2017, Table 2): thick disc n₁₀ = 0.01132 cm⁻³, H₁ = 1673 pc,
        // sech²; at the Sun the thin ring's tail adds a little, staying below Gaensler et al. 2008's
        // 0.014 ± 0.001 cm⁻³.
        let solar = wim(SOLAR_RADIUS_PC, 0.0, 0.0);
        assert!((0.01132..0.015).contains(&solar), "mid-plane warm ionised density at R₀: {solar}");
        let one_h = wim(SOLAR_RADIUS_PC, 0.0, 1673.0);
        assert!((one_h / (0.01132 * sech2(1.0)) - 1.0).abs() < 0.01, "thick disc at one scale height: {one_h}");
        let ring = wim(4000.0, 0.0, 0.0) - 0.01132;
        assert!((ring - 0.404).abs() < 0.05, "thin ring peak at 4 kpc: {ring}");
        assert!((wim(0.0, 22_000.0, 900.0) - wim(0.0, 22_000.0, -900.0)).abs() <= 1e-12 * wim(0.0, 22_000.0, 900.0));
        // No warm ionised gas far beyond the YMW16 radial cut-off (15 kpc, sech² over 2.5 kpc).
        assert!(wim(40_000.0, 0.0, 0.0) < 1e-9);
    }

    #[test]
    fn the_mean_warm_ionised_arm_gas_lies_on_the_gas_arms_with_ymw16s_ring_mean() {
        let ring = |radius: f64| -> Vec<f64> { (0..720).map(|k| { let a = k as f64 * TAU / 720.0; wim(radius * cos(a), radius * sin(a), 0.0) }).collect() };
        // At 9 kpc the thick disc gives 0.01132 cm⁻³ everywhere; YMW16's four arms (Table 2: n_a, w_a,
        // pitch; A_a = 11.68 kpc about B₂ₛ = 4 kpc) average Σ n_a 2w_a / (2πR sin p) sech²((R − 4 kpc)/A_a)
        // = 0.0439 cm⁻³ around the ring (Carina–Sagittarius ×3.4 there), here carried on the medium's
        // gas arms.
        let arm_mean = ymw16_arm_ring_mean(9000.0);
        assert!((arm_mean - 0.0439).abs() < 0.0001, "YMW16's ring mean at 9 kpc: {arm_mean}");
        let at_9 = ring(9000.0);
        let mean = at_9.iter().sum::<f64>() / at_9.len() as f64;
        let (low, high) = at_9.iter().fold((f64::MAX, f64::MIN), |(a, b), &n| (a.min(n), b.max(n)));
        assert!(((mean - 0.01132) / arm_mean - 1.0).abs() < 0.03, "ring-mean arm gas at 9 kpc: {}", mean - 0.01132);
        assert!(low >= 0.01132 && low < 0.01132 + 0.2 * arm_mean, "inter-arm trough holds little but the thick disc: {low}");
        assert!(high > 0.01132 + 1.5 * arm_mean, "arm crest: {high}");
        // The crest sits on the ridge of a gas arm.
        let arms = morphology::GasArmRing::new(9000.0);
        let crest = (0..720).map(|k| k as f64 * TAU / 720.0).max_by(|&a, &b| arms.ridge(a).total_cmp(&arms.ridge(b))).unwrap();
        assert!((wim(9000.0 * cos(crest), 9000.0 * sin(crest), 0.0) - high).abs() < 0.002 * high, "crest at the arm phase");
        // Inside the arms' start at the bar's end (5 kpc) the layer is axisymmetric.
        let inner = ring(4000.0);
        assert!(inner.iter().all(|&n| (n - inner[0]).abs() < 1e-12 * inner[0]), "no arm gas inside 5 kpc");
        // Arm gas is thin (K_a H(R) = 5.015 × 78.8 = 395 pc at 9 kpc): 3 kpc up on the crest it has gone.
        let up = wim(9000.0 * cos(crest), 9000.0 * sin(crest), 3000.0);
        assert!(up - 0.01132 * sech2(3000.0 / 1673.0) < 0.01 * arm_mean, "arm gas 3 kpc up");
    }

    #[test]
    fn the_local_arm_holds_ymw16s_thin_gas_and_none_lies_between_the_arms() {
        // On the Local Arm's line, 24.5° around from the Sun at 7.77 kpc, YMW16's 0.0057 cm⁻³ fallen off
        // from 4 kpc (sech²(3.77/11.68) = 0.90), a few per cent lower for the map's blur.
        let azimuth = 24.5_f64.to_radians();
        let [major, local] = morphology::GasArmRing::warm_ionised(7770.0);
        let peak = local.ridge(azimuth) * WARM_IONISED_LOCAL_ARM_DENSITY * warm_ionised_arm_decline(7770.0);
        assert!((0.0047..0.0052).contains(&peak), "Local Arm: {peak}");
        // Sol lies between the major arms: only the wings of their profiles reach it.
        assert!(morphology::GasArmRing::warm_ionised(SOLAR_RADIUS_PC)[0].alone(0.0) < 0.03);
        assert!(major.alone(azimuth) < 1.0);
        let (_, arms) = warm_ionised_parts(SOLAR_RADIUS_PC, 0.0, 0.0, 0.0);
        assert!(arms < 0.0025, "arm gas at Sol: {arms}");
    }

    /// YMW16's ring mean (cm⁻³) of its four major arms at radius R on the mid-plane, before g_d, straight
    /// from `spiral.cpp` and `ymw16par.txt`: each log-spiral arm r = r_min e^{φ tan p} crosses the ring
    /// once, at φ = ln(R/r_min)/tan p and azimuth θ = θ_min + φ, contributing n_a 2w_a / (2πR sin p);
    /// Norma–Outer and Perseus run over φ ∈ [0, 4π − θ_min), Carina–Sagittarius and Crux–Scutum over
    /// [0, 4π). Carina–Sagittarius carries (1 − n_sg e^{−((θ−θ_sg)/w_sg)²}) times 1 + n_cn e^{−((θ−θ_cn)/w_cn)²},
    /// or 1 + n_cn where R > 6 kpc and θ > θ_cn (degrees, θ in [0°, 360°)).
    fn ymw16_arm_ring_mean(radius: f64) -> f64 {
        use std::f64::consts::PI;
        // (r_min pc, θ_min rad, tan p, n_a, w_a pc, φ_max)
        let arms = [
            (3350.0, 0.77, 0.202, 0.135, 300.0, 4.0 * PI - 0.77),
            (3707.0, 2.093, 0.173, 0.129, 500.0, 4.0 * PI - 2.093),
            (3560.0, 3.81, 0.183, 0.103, 300.0, 4.0 * PI),
            (3670.0, 5.76, 0.186, 0.116, 500.0, 4.0 * PI),
        ];
        let mut sum = 0.0;
        for (i, &(r_min, theta_min, tan_p, n, w, phi_max)) in arms.iter().enumerate() {
            let phi: f64 = (radius / r_min).ln() / tan_p;
            if !(0.0..phi_max).contains(&phi) {
                continue;
            }
            let sin_p = tan_p / (1.0_f64 + tan_p * tan_p).sqrt();
            let mut f = 1.0;
            if i == 2 {
                let theta = ((theta_min + phi) % TAU).to_degrees();
                let gap = 1.0 - 0.626 * (-((theta - 75.8) / 20.0_f64).powi(2)).exp();
                let spur = if radius > 6000.0 && theta > 109.0 { 3.4 } else { 1.0 + 2.4 * (-((theta - 109.0) / 8.2_f64).powi(2)).exp() };
                f = gap * spur;
            }
            sum += n * 2.0 * w / (TAU * radius * sin_p) * f;
        }
        sum / ((radius - 4000.0) / 11_680.0_f64).cosh().powi(2)
    }

    #[test]
    fn the_mean_warm_ionised_arm_gas_follows_ymw16s_full_arm_tracks_and_carina_enhancement() {
        // The medium lays YMW16's ring mean on its own gas arms, so the ring mean of the arm gas is
        // YMW16's times the arms' radial window.
        let ring_arm_gas = |radius: f64| -> (f64, f64) {
            let mut gas = 0.0;
            let n = 1440;
            for k in 0..n {
                let azimuth = k as f64 * TAU / n as f64;
                let ring = 0.404 / ((radius.hypot(200.0) - 4000.0) / 1200.0_f64).cosh().powi(2);
                gas += wim(radius * cos(azimuth), radius * sin(azimuth), 0.0) - 0.01132 - ring;
            }
            (gas / n as f64, morphology::gas_arm_window(radius))
        };
        // 9 kpc: Carina–Sagittarius is beyond θ_cn there, ×3.4. 13 kpc: beyond where one turn of
        // Norma–Outer (11.9 kpc) and Perseus (11.0 kpc) would end; YMW16 runs them on to 36 and 23 kpc.
        for radius in [9000.0, 13_000.0] {
            let (gas, window) = ring_arm_gas(radius);
            let expected = ymw16_arm_ring_mean(radius) * window;
            assert!((gas / expected - 1.0).abs() < 0.03, "ring-mean arm gas at {radius} pc: {gas} against YMW16's {expected}");
        }
    }

    #[test]
    fn hot_halo_gas_holds_miller_and_bregman_s_mass_within_50_kpc() {
        // 4π ∫₀^50 kpc r² n(r) dr by Gauss–Legendre on 1 kpc panels, in M☉ of hydrogen.
        let mut sum = 0.0;
        for k in 0..50 {
            for (u, w) in GAUSS_LEGENDRE_8 {
                let r = 1000.0 * (k as f64 + 0.5 + 0.5 * u);
                sum += 0.5 * 1000.0 * w * 4.0 * std::f64::consts::PI * r * r * hot_halo_point(r * r);
            }
        }
        let mass = sum * PC_CM / HYDROGEN_CM2_PER_SOLAR_MASS_PC2;
        assert!((mass / (3.8e9 / GAS_PER_HYDROGEN) - 1.0).abs() < 1e-5, "hot halo hydrogen within 50 kpc: {mass:e}");
    }

    #[test]
    fn hot_halo_vertical_mean_is_the_integral_of_its_points() {
        for (radius, low, high) in [(0.0, -500.0, 700.0), (8000.0, -100_000.0, 300_000.0), (3000.0, 2000.0, 2000.5), (5000.0, 100.0, 300.0)] {
            let n = 200_000;
            let h = (high - low) / n as f64;
            let simpson: f64 = (0..=n)
                .map(|i| {
                    let z: f64 = low + h * i as f64;
                    let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
                    w * hot_halo_point(radius * radius + z * z)
                })
                .sum::<f64>()
                * h
                / 3.0
                / (high - low);
            let mean = hot_halo_mean(radius, low, high);
            assert!((mean / simpson - 1.0).abs() < 1e-9, "R={radius} [{low}, {high}]: {mean:e} vs {simpson:e}");
        }
    }

    #[test]
    fn the_spiral_arm_warm_ionised_gas_holds_its_stated_mass() {
        // Σ over a polar grid of the arm gas's vertical column (the sech² integrates to 2KH).
        let (nr, nphi) = (600, 720);
        let (r_max, height) = (24_000.0, 100_000.0);
        let mut sum = 0.0;
        for i in 0..nr {
            let r = r_max * (i as f64 + 0.5) / nr as f64;
            let ring: f64 = (0..nphi)
                .map(|j| {
                    let phi = TAU * (j as f64 + 0.5) / nphi as f64;
                    warm_ionised_parts(r * cos(phi), r * sin(phi), -height, height).1 * 2.0 * height
                })
                .sum();
            sum += ring / nphi as f64 * TAU * r * r_max / nr as f64;
        }
        let mass = sum * PC_CM / HYDROGEN_CM2_PER_SOLAR_MASS_PC2;
        assert!((mass / WARM_IONISED_ARM_HYDROGEN_SOLAR - 1.0).abs() < 2e-3, "spiral-arm warm ionised hydrogen: {mass:e}");
    }

    #[test]
    fn ionising_leakage_moves_spiral_arm_gas_into_halos_and_cloud_rims_without_adding_any() {
        let medium = Medium::new(42);
        let index = medium.hii_index();
        let halos: f64 = medium.hii_regions().map(|r| r.halo_mass_solar).sum();
        let rims: f64 = index.cloud_rims().rims().iter().map(IonisedRim::mass_solar).sum();
        assert!(halos > 0.0 && rims > 0.0 && index.arm_scale < 1.0);
        let moved = (1.0 - index.arm_scale) * WARM_IONISED_ARM_HYDROGEN_SOLAR;
        assert!((moved / (halos + rims) - 1.0).abs() < 1e-12, "arm gas moved {moved:e} against halos {halos:e} and rims {rims:e}");
        assert!((index.halo_hydrogen_solar() / halos - 1.0).abs() < 1e-9, "halo bodies hold their stated mass");
    }

    #[test]
    fn warm_atomic_gas_carries_the_dust_of_the_weakest_depletions() {
        let ratio = grain_mass_per_hydrogen(0.0) / grain_mass_per_hydrogen(1.0);
        assert!((DUST_PER_HYDROGEN[1] - ratio).abs() < 0.005, "Jenkins F* = 0 against F* = 1: {ratio}");
    }

    #[test]
    fn gas_warp_mode_amplitudes_are_non_negative_and_negligible_inside_onset() {
        for step in 0..=120 {
            let r_kpc = 0.25 * step as f64;
            for (name, mode) in [("m0", &GAS_WARP_M0), ("m1", &GAS_WARP_M1), ("m2", &GAS_WARP_M2)] {
                let amp = mode.amplitude(r_kpc);
                assert!(amp >= 0.0, "{name} amplitude at {r_kpc} kpc was negative: {amp}");
            }
        }
        assert!(GAS_WARP_M1.amplitude(9.0) < 0.5, "W_1(9.0 kpc) = {}", GAS_WARP_M1.amplitude(9.0));
        assert!(GAS_WARP_M0.amplitude(14.0) < 0.5, "W_0(14.0 kpc) = {}", GAS_WARP_M0.amplitude(14.0));
        assert!(GAS_WARP_M2.amplitude(14.0) < 0.5, "W_2(14.0 kpc) = {}", GAS_WARP_M2.amplitude(14.0));
    }

    #[test]
    fn smooth_gas_warp_is_negligible_inside_solar_circle() {
        assert_eq!(smooth_gas_warp_pc(0.0, 0.0), 0.0);
        for (x, y) in [(SOLAR_RADIUS_PC, 0.0), (0.0, SOLAR_RADIUS_PC), (-7000.0, 0.0)] {
            assert!(smooth_gas_warp_pc(x, y).abs() < 5.0, "smooth gas warp at ({x}, {y}): {}", smooth_gas_warp_pc(x, y));
        }
    }

    #[test]
    fn smooth_gas_warp_matches_levine_2006_table_1_and_phases_at_tabulated_radii() {
        // Levine, Blitz & Heiles 2006 (ApJ 643, 881, Table 1 & §3.1.1 / Fig. 11):
        // line of zeros within ±15° of the Sun–Galactic centre line, and m = 1 / m = 2 maxima
        // aligned within < 12°.
        assert!(GAS_WARP_PHI1.to_degrees().abs() <= 15.0);
        let m1_max_deg = GAS_WARP_PHI1.to_degrees() + 90.0;
        let m2_max_deg = 0.5 * GAS_WARP_PHI2.to_degrees() + 45.0;
        assert!((m1_max_deg - m2_max_deg).abs() < 12.0, "m=1 max {m1_max_deg}° vs m=2 max {m2_max_deg}°");

        // W(R, phi) = W0(R) + W1(R) sin(phi - phi1) + W2(R) sin(2 phi - phi2), phi = atan2(y, -x).
        // Tabulated W_m(R) = k0 + k1 (R - Rk) + k2 (R - Rk)^2 in pc (R in kpc):
        let table = [
            (12_000.0, 0.0, 390.6, 0.0),
            (18_000.0, 379.77, 1386.6, 395.3),
            (20_000.0, 672.25, 1669.0, 652.5),
            (22_000.0, 960.97, 1926.6, 867.3),
            (25_000.0, 1387.0, 2266.5, 1110.0),
            (28_000.0, 1804.57, 2550.6, 1257.3),
        ];
        for (r, w0, w1, w2) in table {
            let tol = 10.0; // smooth analytic onset, origin taper & 30 kpc cap stay within < 10 pc (< 1.5%)
            for phi_deg in [0.0_f64, 45.0, 85.0, 90.0, 180.0, 270.0, 315.0] {
                let phi = phi_deg.to_radians();
                let (x, y) = (-r * cos(phi), r * sin(phi));
                let expected = w0 + w1 * sin(phi - GAS_WARP_PHI1) + w2 * sin(2.0 * phi - GAS_WARP_PHI2);
                let got = smooth_gas_warp_pc(x, y);
                assert!((got - expected).abs() < tol, "R={r} phi={phi_deg}°: got {got}, expected {expected}");
            }
        }
    }

    #[test]
    fn smooth_gas_warp_is_held_flat_beyond_thirty_kpc() {
        // Exact Levine+06 Table 1 values at R = 30 kpc: W0 = 2078.25, W1 = 2709.0, W2 = 1302.5.
        let (w0, w1, w2) = (2078.25, 2709.0, 1302.5);
        for angle_deg in [0.0_f64, 45.0, 90.0, 180.0, 270.0, 315.0] {
            let a = angle_deg.to_radians();
            let phi = atan2(sin(a), -cos(a));
            let cap_value = w0 + w1 * sin(phi - GAS_WARP_PHI1) + w2 * sin(2.0 * phi - GAS_WARP_PHI2);
            let height_at = |r: f64| smooth_gas_warp_pc(r * cos(a), r * sin(a));
            let at_30 = height_at(30_000.0);
            let at_30_5 = height_at(30_500.0);
            let at_31 = height_at(31_000.0);
            let at_50 = height_at(50_000.0);
            assert!((at_30 - at_50).abs() < 6.5, "angle {angle_deg}: 30kpc={at_30}, 50kpc={at_50}");
            assert!((at_30_5 - at_50).abs() < 1.5, "angle {angle_deg}: 30.5kpc={at_30_5}, 50kpc={at_50}");
            assert!((at_31 - cap_value).abs() < 1.5, "angle {angle_deg}: 31kpc={at_31}, cap={cap_value}");
            assert!((at_50 - cap_value).abs() < 1.0, "angle {angle_deg}: 50kpc={at_50}, cap={cap_value}");
        }
    }

    #[test]
    fn midplane_is_continuous_at_the_galactic_centre() {
        let medium = Medium::new(42);
        assert_eq!(smooth_gas_warp_pc(0.0, 0.0), 0.0);
        assert_eq!(medium.midplane_pc(0.0, 0.0), 0.0);
        for radius_pc in [1e-3, 1.0] {
            for k in 0..8 {
                let angle = TAU * k as f64 / 8.0;
                let (x, y) = (radius_pc * cos(angle), radius_pc * sin(angle));
                assert!(smooth_gas_warp_pc(x, y).abs() < 1e-4, "smooth warp at R={radius_pc} pc, k={k}");
                assert!(medium.midplane_pc(x, y).abs() < 1e-4, "midplane at R={radius_pc} pc, k={k}");
            }
        }
    }

    #[test]
    fn atomic_phases_and_interstellar_dust_peak_symmetrically_on_the_warped_midplane() {
        // The smooth layers (the complexes' turbulent structure, #46, scatters single points).
        let medium = Medium::new(42);
        for (x, y) in [(5000.0, 3000.0), (0.0, 25_000.0), (0.0, -25_000.0)] {
            let z0 = medium.midplane_pc(x, y);
            let smooth = |z: f64| Contents::vertical_mean(x, y, z, z, z0, 1.0);
            let (peak, above, below) = (smooth(z0), smooth(z0 + 200.0), smooth(z0 - 200.0));
            for phase in [Phase::ColdAtomic, Phase::WarmAtomic] {
                assert!(peak.gas[phase] > above.gas[phase], "{phase:?} at ({x}, {y})");
                assert!((above.gas[phase] - below.gas[phase]).abs() <= 1e-12 * peak.gas[phase]);
                assert!(peak.dust[phase] > above.dust[phase], "{phase:?} interstellar dust at ({x}, {y})");
                assert!((above.dust[phase] - below.dust[phase]).abs() <= 1e-12 * peak.dust[phase]);
            }
        }
    }
}
