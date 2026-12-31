//! Binary interaction (Phase 5b): which pairs overflow their Roche lobes, when and how.
//!
//! Milestone 5b.0 classifies interactions without changing any generated star.

use crate::multiplicity::Orbit;
use crate::stellar::{PHASE_GROUPS, RadiusHistory};
use libm::{cbrt, log, pow};

pub const SOLAR_RADII_PER_AU: f64 = 215.032;

/// Roche-lobe radius over separation for the star of mass ratio q = M_star / M_other (Eggleton 1983).
pub fn roche_lobe_fraction(q: f64) -> f64 {
    let q23 = cbrt(q) * cbrt(q);
    0.49 * q23 / (0.6 * q23 + log(1.0 + cbrt(q)))
}

/// Separation used for overflow: tides circularise at fixed angular momentum first (provisional).
pub fn circularised_au(orbit: &Orbit) -> f64 {
    orbit.semimajor_au * (1.0 - orbit.eccentricity * orbit.eccentricity)
}

/// Core mass (M☉) of a giant of initial mass `mass` with luminosity `luminosity` (L☉): degenerate
/// helium cores from L = 2.3e5 Mc⁶ (Boothroyd & Sackmann 1988), AGB cores from Paczyński (1970)
/// L = 5.9e4 (Mc − 0.522), non-degenerate cores 0.1 M (provisional).
pub fn core_mass(mass: f64, luminosity: f64, group: usize) -> f64 {
    let core = match group {
        0 => 0.0,
        3 => (luminosity / 5.9e4 + 0.522).max(pow(luminosity / 2.3e5, 1.0 / 6.0)),
        _ if mass < 2.0 => pow(luminosity / 2.3e5, 1.0 / 6.0),
        _ => 0.1 * mass,
    };
    core.max(if mass >= 2.0 { 0.1 * mass } else { 0.0 }).min(0.95 * mass)
}

/// Hurley, Tout & Pols (2002) critical mass ratio M_donor / M_accretor above which transfer is
/// unstable. Giant-branch donors below 2 M☉ have convective envelopes; above, the phase-2 span is the
/// radiative Hertzsprung gap.
pub fn critical_mass_ratio(mass: f64, group: usize, core: f64) -> f64 {
    let convective = |core: f64| (1.67 - 0.3 + 2.0 * pow(core / mass, 5.0)) / 2.13;
    match group {
        0 if mass <= 0.7 => 0.695,
        0 => 3.0,
        1 if mass >= 2.0 => 4.0,
        _ => convective(core),
    }
}

/// The first overflow of `donor` (initial mass, [Fe/H]) towards a companion of `other` M☉ at
/// circularised separation `a_au`, over the star's whole life: (phase group, onset log age, Roche
/// radius in R☉), or None if it never fills its lobe.
pub fn first_overflow(history: &RadiusHistory, donor: f64, feh: f64, other: f64, a_au: f64) -> Option<(usize, f64, f64)> {
    let lobe = roche_lobe_fraction(donor / other) * a_au * SOLAR_RADII_PER_AU;
    (0..PHASE_GROUPS.len())
        .filter_map(|g| history.span(donor, feh, g).map(|s| (g, s)))
        .find(|(_, s)| s.max_radius >= lobe)
        .map(|(g, s)| (g, s.onset_log_age, lobe))
}

// --- Phase 5b.2: interaction outcomes -----------------------------------------------------

use crate::multiplicity::DAYS_PER_YEAR;
use crate::sampler::Birth;
use crate::stellar::{Evolution, InteractionRecord, Rejuvenated, Runaway, StellarGrid, Stripped};
use gx_core::rng::{draw, subkey};
use libm::{cos, sin, sqrt};
use std::f64::consts::{PI, TAU};

/// Pair evolution on (the generator) or off (before/after comparisons in `gx_stats` only).
pub static PAIR_EVOLUTION: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);

/// Common-envelope efficiency and envelope binding parameter (Webbink 1984; literature values).
const CE_ALPHA: f64 = 1.0;
const CE_LAMBDA: f64 = 0.5;
/// Share of the transferred envelope the accretor keeps in stable transfer (literature value).
const ACCRETED_SHARE: f64 = 0.5;
/// Main-sequence mergers keep 90% of the mass and mix 10% of the burnt hydrogen (Glebbeek et al.
/// 2008; Hurley et al. 2002 eq. 80).
const MERGER_MASS_KEPT: f64 = 0.9;
const MERGER_MIXING: f64 = 0.1;
/// Effective temperature of a giant at overflow, for its luminosity (core masses, provisional).
const GIANT_TEMPERATURE: f64 = 4000.0;
/// Helium core left by a main-sequence (case A) donor: 10% of its mass, at least 0.15 M☉ (provisional).
const CASE_A_CORE: (f64, f64) = (0.1, 0.15);
/// Helium stars burn for about a tenth of their main-sequence lifetime before collapsing (provisional).
const HELIUM_STAR_SHARE: f64 = 0.1;
/// Stars at least this massive at birth end in core collapse.
const COLLAPSE_MASS: f64 = 8.0;
/// Stars at least this massive collapse to a black hole rather than a neutron star.
const BLACK_HOLE_MASS: f64 = 25.0;
/// 1D dispersion (km/s) of the neutron-star natal kick Maxwellian (Hobbs et al. 2005).
const NS_KICK_SIGMA_KMS: f64 = 265.0;
/// Neutron-star mass (M☉) used for kicks and post-supernova orbits.
const NEUTRON_STAR_MASS: f64 = 1.4;
/// Maximum orbital period (days) for a wind-fed high-mass X-ray binary (Liu et al. 2006).
const HMXB_WIND_MAX_PERIOD_DAYS: f64 = 300.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// Unstable transfer from a main-sequence star: the pair merged.
    Merger,
    /// Unstable transfer from a giant; the companion spiralled in and survived.
    CommonEnvelope,
    /// Unstable transfer from a giant; the companion did not survive the spiral-in.
    EnvelopeMerger,
    /// Stable transfer finished: a stripped core and a star that gained mass.
    StableTransfer,
    /// Stable transfer still under way today (a semi-detached pair, an Algol).
    Transferring,
    /// Orbital decay brought two main-sequence stars into contact; still in contact today (W UMa).
    Contact,
    /// A contact pair that reached the Darwin instability and merged.
    ContactMerger,
    /// Orbital decay brought a main-sequence or brown-dwarf donor into contact with a white dwarf.
    Cataclysmic,
    /// A member collapsed in a supernova; the pair survived bound on a kicked orbit.
    SupernovaBound,
    /// A member collapsed in a supernova; the kick unbound the pair (survivor is a runaway).
    SupernovaDisrupted,
    /// A member collapsed in a supernova whose kick drove it directly into its companion.
    SupernovaCollision,
    /// A neutron star or black hole accreting from a close companion today (X-ray binary).
    XrayBinary,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Interaction {
    pub outcome: Outcome,
    /// System age at onset (Gyr).
    pub time_gyr: f64,
    /// Donor phase group at onset (`PHASE_GROUPS`).
    pub group: usize,
    pub donor_mass: f64,
    pub accretor_mass: f64,
}

#[derive(Clone, Copy, Debug)]
struct Body {
    /// Mass it evolves as (or its core, once stripped).
    mass: f64,
    /// Effective age = system age − shift.
    shift: f64,
    birth_mass: f64,
    /// Original component index in the birth hierarchy (preserved across swaps/removals).
    orig_component: u8,
    evolution: Evolution,
    stripped: bool,
    /// Already collapsed to a neutron star or black hole.
    collapsed: bool,
    busy: bool,
    /// System age of its last interaction.
    last: f64,
}

fn zams_radius(mass: f64) -> f64 {
    0.1f64.max(if mass < 1.0 { pow(mass, 0.8) } else { pow(mass, 0.57) })
}

/// Main-sequence lifetime (Gyr): onset of the first later phase, else 10 Gyr M^−2.5.
fn main_sequence_gyr(history: &RadiusHistory, mass: f64, feh: f64) -> f64 {
    (1..PHASE_GROUPS.len())
        .find_map(|g| history.span(mass, feh, g))
        .map_or(10.0 * pow(mass, -2.5), |s| pow(10.0, s.onset_log_age - 9.0))
}

/// When (system age) this star first fills its Roche lobe, in which phase group, and the lobe (R☉).
/// On the main sequence the radius is taken to grow linearly in time from the ZAMS radius to the
/// largest main-sequence radius (provisional).
fn overflow(history: &RadiusHistory, body: &Body, other: f64, feh: f64, a_au: f64) -> Option<(f64, usize, f64)> {
    let lobe = roche_lobe_fraction(body.mass / other) * a_au * SOLAR_RADII_PER_AU;
    (0..PHASE_GROUPS.len()).find_map(|g| {
        let span = history.span(body.mass, feh, g)?;
        if span.max_radius < lobe {
            return None;
        }
        let effective = if g == 0 {
            let r0 = zams_radius(body.mass);
            let share = ((lobe - r0) / (span.max_radius - r0).max(1e-9)).clamp(0.0, 1.0);
            share * main_sequence_gyr(history, body.mass, feh)
        } else {
            pow(10.0, span.onset_log_age - 9.0)
        };
        Some((effective + body.shift, g, lobe))
    })
}

fn host_range(orbits: &[Orbit], k: usize) -> (usize, usize) {
    if k == 0 { (0, 0) } else { (orbits[k - 1].host[0] as usize, orbits[k - 1].host.len()) }
}

/// When (system age, Gyr) `body` collapses to a neutron star or black hole, its remnant mass (M☉)
/// and whether it is a black hole.
fn collapse_event(body: &Body, feh: f64) -> Option<(f64, f64, bool)> {
    if body.collapsed {
        return None;
    }
    if body.stripped {
        let t_sn = body.evolution.stripped?.collapse_gyr?;
        let is_bh = body.birth_mass >= BLACK_HOLE_MASS;
        let rem = if is_bh { body.mass } else { NEUTRON_STAR_MASS };
        return Some((t_sn.max(body.last), rem, is_bh));
    }
    if body.mass < COLLAPSE_MASS {
        return None;
    }
    let life = StellarGrid::get().pre_remnant_end_gyr(&Birth::single(body.mass, 1.0, feh));
    let t_sn = (body.shift + life).max(body.last);
    let is_bh = body.mass >= BLACK_HOLE_MASS;
    let rem = if is_bh { body.mass * 0.2 } else { NEUTRON_STAR_MASS };
    Some((t_sn, rem, is_bh))
}

/// 3D Maxwellian natal kick (km/s) from Hobbs et al. (2005), scaled by 1.4 M☉ / M for black holes,
/// plus a deterministic mean anomaly (rad) for the pre-supernova orbital phase, drawn from a
/// per-system, per-explosion subkey.
fn natal_kick_and_phase(key: &[u8; 16], index: u64, draw_n: u64, remnant_mass: f64, is_bh: bool) -> ([f64; 3], f64) {
    let sn_key = subkey(key, b"sn-kick", &[index as i64, draw_n as i64]);
    let sigma = if is_bh { NS_KICK_SIGMA_KMS * (NEUTRON_STAR_MASS / remnant_mass).min(1.0) } else { NS_KICK_SIGMA_KMS };
    let pair = |offset: u64| {
        let u1 = (1.0 - draw(&sn_key, b"v", offset)).max(1e-15);
        let u2 = draw(&sn_key, b"v", offset + 1);
        let r = sigma * sqrt(-2.0 * log(u1));
        (r * cos(TAU * u2), r * sin(TAU * u2))
    };
    let (wx, wy) = pair(0);
    let (wz, _) = pair(2);
    let mean_anomaly = TAU * draw(&sn_key, b"phase", 0);
    ([wx, wy, wz], mean_anomaly)
}

/// Solve Kepler's equation `M = E - e sin(E)` for eccentric anomaly `E` using bracketed
/// Newton–Raphson with bisection fallback, guaranteed to converge for all `0 <= e < 1`.
fn eccentric_anomaly(mean_anomaly: f64, e: f64) -> f64 {
    let m_norm = mean_anomaly.rem_euclid(TAU);
    if e <= 0.0 || m_norm == 0.0 {
        return m_norm;
    }
    let mirror = m_norm > PI;
    let m = if mirror { TAU - m_norm } else { m_norm };
    let (mut lo, mut hi) = (0.0, PI);
    let mut ea = (m + e * sin(m)).clamp(lo, hi);
    for _ in 0..40 {
        let f = ea - e * sin(ea) - m;
        if f.abs() < 1e-13 {
            break;
        }
        if f < 0.0 {
            lo = ea;
        } else {
            hi = ea;
        }
        let df = 1.0 - e * cos(ea);
        let next = if df > 1e-12 { ea - f / df } else { 0.5 * (lo + hi) };
        ea = if next > lo && next < hi { next } else { 0.5 * (lo + hi) };
    }
    if mirror { TAU - ea } else { ea }
}

/// Current radius (au) of a body at system age `t` (0 for compact/stripped cores).
fn current_radius_au(body: &Body, t: f64, feh: f64) -> f64 {
    if body.stripped || body.collapsed {
        return 0.0;
    }
    let eff_age = (t - body.shift).max(1e-4);
    let r_rsun = StellarGrid::get()
        .evolve(&Birth::single(body.mass, eff_age, feh))
        .radius()
        .unwrap_or_else(|| zams_radius(body.mass));
    r_rsun / SOLAR_RADII_PER_AU
}

/// Stars evolve in pairs: each innermost pair of single stars is followed from birth to `age_gyr`
/// through Roche-lobe overflow, orbital decay, supernovae and their outcomes (§2.2–2.6 of the
/// Phase 5b spec), up to three times per star. Mergers and disrupted supernovae remove a component
/// (hosts renumbered); orbits shrink, widen, circularise or receive kicks; orbits around a pair
/// widen adiabatically as it loses mass. `masses` stay birth masses.
/// Returns each remaining component's evolution and the interactions in order.
pub fn evolve_system(masses: &mut Vec<f64>, orbits: &mut Vec<Orbit>, age_gyr: f64, feh: f64, key: &[u8; 16], index: u64) -> (Vec<Evolution>, Vec<Interaction>) {
    let history = RadiusHistory::get();
    let mut bodies: Vec<Body> = masses
        .iter()
        .enumerate()
        .map(|(i, &m)| Body {
            mass: m,
            shift: 0.0,
            birth_mass: m,
            orig_component: i as u8,
            evolution: Evolution::default(),
            stripped: false,
            collapsed: false,
            busy: false,
            last: 0.0,
        })
        .collect();
    let mut events = Vec::new();
    let mut kick_n = 0u64;
    let mut next_event_id = 0u16;
    for _ in 0..3 * masses.len() {
        let n = bodies.len();
        let mut next: Option<(f64, usize, usize, usize, f64)> = None; // time, donor, accretor, group, lobe
        let mut decayed: Option<(f64, usize, usize, f64)> = None; // time, filler, other, a (au)
        let mut sn: Option<(f64, usize, usize, f64, bool)> = None; // time, exploder, companion, remnant_mass, is_bh
        for (lo, k, hi) in gx_core::hierarchy::subsystems(|c| host_range(orbits, c), n) {
            if k - lo != 1 || hi - k != 1 || bodies[lo].busy || bodies[k].busy {
                continue;
            }
            let a = circularised_au(&orbits[k - 1]);
            let mut nuclear = age_gyr;
            for (d, c) in [(lo, k), (k, lo)] {
                if let Some((t_sn, rem, is_bh)) = collapse_event(&bodies[d], feh) {
                    nuclear = nuclear.min(t_sn);
                    if t_sn <= age_gyr && sn.is_none_or(|x| t_sn < x.0) {
                        sn = Some((t_sn, d, c, rem, is_bh));
                    }
                }
                if bodies[d].stripped {
                    continue;
                }
                if let Some((t, g, lobe)) = overflow(history, &bodies[d], bodies[c].mass, feh, a) {
                    let t = t.max(bodies[d].last).max(bodies[c].last);
                    nuclear = nuclear.min(t);
                    if t <= age_gyr && next.is_none_or(|x| t < x.0) {
                        next = Some((t, d, c, g, lobe));
                    }
                }
            }
            // Orbital decay first? Main-sequence pairs, and main-sequence stars around compact remnants.
            let t0 = bodies[lo].last.max(bodies[k].last);
            let on_ms = |b: &Body| !b.stripped && t0 - b.shift < main_sequence_gyr(history, b.mass, feh);
            let compact = |b: &Body| b.collapsed || (b.stripped && b.evolution.stripped.is_some_and(|x| x.collapse_gyr.is_none()));
            let (p, q) = (&bodies[lo], &bodies[k]);
            let ms = [on_ms(p), on_ms(q)];
            if !((ms[0] && ms[1]) || (ms[0] && compact(q)) || (ms[1] && compact(p))) {
                continue;
            }
            let ms_end = [p, q].iter().zip(ms).filter(|(_, m)| *m).map(|(b, _)| b.shift + main_sequence_gyr(history, b.mass, feh)).fold(f64::INFINITY, f64::min);
            let t1 = nuclear.min(ms_end).min(age_gyr);
            if t1 <= t0 {
                continue;
            }
            if let (t, Some(i), a_now) = decay(history, [p, q], ms, feh, a, t0, t1)
                && t < nuclear
                && decayed.is_none_or(|x| t < x.0)
            {
                let (f, o) = if i == 0 { (lo, k) } else { (k, lo) };
                decayed = Some((t, f, o, a_now));
            }
        }
        // 1. Supernova in a pair (Phase 5b.5): mass loss + natal kick on actual eccentric orbit.
        if let Some((t_sn, e, c, rem, is_bh)) = sn
            && decayed.is_none_or(|x| t_sn <= x.0)
            && next.is_none_or(|x| t_sn <= x.0)
        {
            let (lo, k) = (e.min(c), e.max(c));
            let event_id = next_event_id;
            next_event_id = next_event_id.saturating_add(1);
            let (me, mc) = (bodies[e].mass, bodies[c].mass);
            let m0 = me + mc;
            let a0 = orbits[k - 1].semimajor_au;
            let e0 = orbits[k - 1].eccentricity.clamp(0.0, 0.9999);
            let ([wx, wy, wz], mean_anomaly) = natal_kick_and_phase(key, index, kick_n, rem, is_bh);
            kick_n += 1;
            let ea = eccentric_anomaly(mean_anomaly, e0);
            let one_minus_ecos = (1.0 - e0 * cos(ea)).max(1e-9);
            let r0 = a0 * one_minus_ecos;
            let h0 = sqrt(GM_SUN_AU_KMS2 * m0 * a0 * (1.0 - e0 * e0).max(0.0));
            let v_t = h0 / r0;
            let v_r = sqrt(GM_SUN_AU_KMS2 * m0 / a0) * (e0 * sin(ea)) / one_minus_ecos;
            let (vrx, vty, vz) = (v_r + wx, v_t + wy, wz);
            let v2 = vrx * vrx + vty * vty + vz * vz;
            let mf = rem + mc;
            let energy = 0.5 * v2 - GM_SUN_AU_KMS2 * mf / r0;
            let before: Vec<f64> = bodies.iter().map(|b| b.mass).collect();
            let mut event = Interaction { outcome: Outcome::SupernovaBound, time_gyr: t_sn, group: 3, donor_mass: me, accretor_mass: mc };
            if energy >= 0.0 {
                // Unbound: the remnant leaves the system and the companion becomes a runaway.
                event.outcome = Outcome::SupernovaDisrupted;
                let v_rel_0 = sqrt(v_r * v_r + v_t * v_t);
                let speed = v_rel_0 * me / m0;
                bodies[c].evolution.runaway = Some(Runaway {
                    from_gyr: t_sn,
                    speed_km_s: speed,
                    presupernova_mass: me,
                    remnant_mass: rem,
                    original_component: bodies[e].orig_component,
                    black_hole: is_bh,
                });
                bodies[c].evolution.last_outcome = Some(Outcome::SupernovaDisrupted);
                bodies[c].evolution.push_event(InteractionRecord { outcome: Outcome::SupernovaDisrupted, time_gyr: t_sn, event_id, is_donor: false });
                bodies[c].last = t_sn;
                if e == lo {
                    bodies.swap(lo, k);
                    masses.swap(lo, k);
                }
                remove(masses, orbits, &mut bodies, k, &before);
            } else {
                let a_f = -GM_SUN_AU_KMS2 * mf / (2.0 * energy);
                let h2 = r0 * r0 * (vty * vty + vz * vz);
                let e_phys = sqrt((1.0 - h2 / (GM_SUN_AU_KMS2 * mf * a_f)).max(0.0));
                let r_peri = a_f * (1.0 - e_phys);
                let companion_r = current_radius_au(&bodies[c], t_sn, feh);
                bodies[e].mass = rem;
                bodies[e].stripped = true;
                bodies[e].collapsed = true;
                bodies[e].last = t_sn;
                bodies[c].last = t_sn;
                if r_peri <= companion_r {
                    // Direct post-kick collision: companion is destroyed by the compact remnant.
                    event.outcome = Outcome::SupernovaCollision;
                    if e != lo {
                        bodies.swap(lo, k);
                        masses.swap(lo, k);
                    }
                    remove(masses, orbits, &mut bodies, k, &before);
                    tag(&mut bodies, lo, k, Some(lo), event.outcome, t_sn, event_id);
                } else {
                    let e_f = e_phys.min(0.999);
                    let orbit = &mut orbits[k - 1];
                    orbit.semimajor_au = a_f;
                    orbit.eccentricity = e_f;
                    orbit.period_days = DAYS_PER_YEAR * sqrt(a_f * a_f * a_f / mf);
                    widen_around(orbits, &bodies, &before, lo, k + 1);
                    tag(&mut bodies, lo, k, Some(e), event.outcome, t_sn, event_id);
                }
            }
            events.push(event);
            continue;
        }
        // 2. Orbital decay into contact, a cataclysmic variable, or a low-mass X-ray binary.
        if let Some((t, f, o, a_now)) = decayed
            && next.is_none_or(|x| t < x.0)
        {
            let (lo, k) = (f.min(o), f.max(o));
            let event_id = next_event_id;
            next_event_id = next_event_id.saturating_add(1);
            let before: Vec<f64> = bodies.iter().map(|b| b.mass).collect();
            let mut event = Interaction { outcome: Outcome::Contact, time_gyr: t, group: 0, donor_mass: bodies[f].mass, accretor_mass: bodies[o].mass };
            let mut donor_tag = Some(f);
            if bodies[o].stripped {
                // Cataclysmic variable (white dwarf) or low-mass X-ray binary (NS/BH).
                match cataclysmic(bodies[o].mass, bodies[f].mass, t, age_gyr) {
                    Some((donor_now, a_today)) => {
                        event.outcome = if bodies[o].collapsed { Outcome::XrayBinary } else { Outcome::Cataclysmic };
                        let b = bodies[f];
                        bodies[f].evolution.rejuvenated = Some(Rejuvenated { from_gyr: t, mass: donor_now, shift_gyr: b.shift });
                        bodies[f].mass = donor_now;
                        bodies[f].busy = true;
                        bodies[o].busy = true;
                        set_pair_orbit(orbits, &bodies, k, a_today);
                        widen_around(orbits, &bodies, &before, lo, k + 1);
                    }
                    None => {
                        if bodies[o].collapsed {
                            event.outcome = Outcome::EnvelopeMerger;
                            donor_tag = None; // surviving compact remnant was the accretor, not the donor
                            compact_merger(masses, orbits, &mut bodies, o, f, t, &before);
                        } else {
                            event.outcome = Outcome::Merger;
                            donor_tag = Some(lo);
                            merge_pair(masses, orbits, &mut bodies, lo, k, t, history, feh, &before);
                        }
                    }
                }
            } else if bodies[f].mass / bodies[o].mass > critical_mass_ratio(bodies[f].mass, 0, 0.0) {
                // Unstable from the start: the pair merges.
                event.outcome = Outcome::Merger;
                donor_tag = Some(lo);
                merge_pair(masses, orbits, &mut bodies, lo, k, t, history, feh, &before);
            } else {
                // A contact binary, merging at the Darwin instability.
                let (m1, m2) = (bodies[lo].mass.max(bodies[k].mass), bodies[lo].mass.min(bodies[k].mass));
                let (merged_at, p_now, s_now, a_today) = contact(m1, m2, t, age_gyr);
                if let Some(tm) = merged_at {
                    event.outcome = Outcome::ContactMerger;
                    event.time_gyr = tm;
                    donor_tag = Some(lo);
                    merge_pair(masses, orbits, &mut bodies, lo, k, tm, history, feh, &before);
                } else {
                    let heavy = if bodies[lo].mass >= bodies[k].mass { lo } else { k };
                    for (i, m) in [(heavy, p_now), (lo + k - heavy, s_now)] {
                        let b = bodies[i];
                        bodies[i].evolution.rejuvenated = Some(Rejuvenated { from_gyr: t, mass: m, shift_gyr: b.shift });
                        bodies[i].mass = m;
                        bodies[i].busy = true;
                    }
                    set_pair_orbit(orbits, &bodies, k, a_today);
                    widen_around(orbits, &bodies, &before, lo, k + 1);
                }
            }
            let _ = a_now;
            tag(&mut bodies, lo, k, donor_tag, event.outcome, event.time_gyr, event_id);
            events.push(event);
            continue;
        }
        let Some((t, d, c, g, lobe)) = next else { break };
        let (md, ma) = (bodies[d].mass, bodies[c].mass);
        let a_i = circularised_au(&orbits[d.max(c) - 1]);
        let r_au = lobe / SOLAR_RADII_PER_AU;
        let luminosity = lobe * lobe * pow(GIANT_TEMPERATURE / 5772.0, 4.0);
        let core = if g == 0 { (CASE_A_CORE.0 * md).max(CASE_A_CORE.1).min(md) } else { core_mass(md, luminosity, g) };
        let t_ms = |m: f64| main_sequence_gyr(history, m, feh);
        let collapse = |body: &Body, from: f64| (body.birth_mass >= COLLAPSE_MASS).then(|| from + HELIUM_STAR_SHARE * t_ms(body.mass));
        let mut event = Interaction { outcome: Outcome::Merger, time_gyr: t, group: g, donor_mass: md, accretor_mass: ma };
        let before: Vec<f64> = bodies.iter().map(|b| b.mass).collect();
        let (lo, k) = (d.min(c), d.max(c));
        let event_id = next_event_id;
        next_event_id = next_event_id.saturating_add(1);
        let mut donor_tag = Some(d);
        if md / ma > critical_mass_ratio(md, g, core) {
            if g == 0 {
                if bodies[c].collapsed {
                    // Unstable case-A overflow onto an NS/BH keeps the compact remnant intact.
                    event.outcome = Outcome::EnvelopeMerger;
                    donor_tag = None; // surviving compact remnant was the accretor, not the donor
                    compact_merger(masses, orbits, &mut bodies, c, d, t, &before);
                } else {
                    // Main-sequence merger, rejuvenated.
                    donor_tag = Some(lo);
                    merge_pair(masses, orbits, &mut bodies, lo, k, t, history, feh, &before);
                }
            } else {
                // Common envelope (α λ formalism).
                let envelope = md - core;
                let a_f = 1.0 / (2.0 / (core * ma) * (md * envelope / (CE_ALPHA * CE_LAMBDA * r_au) + md * ma / (2.0 * a_i)));
                let accretor_r = if bodies[c].stripped { 0.0 } else { zams_radius(ma) / SOLAR_RADII_PER_AU };
                let fits = accretor_r <= roche_lobe_fraction(ma / core) * a_f;
                let donor = bodies[d];
                bodies[d].evolution.stripped = Some(Stripped { from_gyr: t, mass: core, collapse_gyr: collapse(&donor, t) });
                bodies[d].mass = core;
                bodies[d].stripped = true;
                bodies[d].last = t;
                bodies[c].last = t;
                if fits {
                    event.outcome = Outcome::CommonEnvelope;
                    set_pair_orbit(orbits, &bodies, k, a_f);
                    widen_around(orbits, &bodies, &before, lo, k + 1);
                } else {
                    event.outcome = Outcome::EnvelopeMerger;
                    donor_tag = Some(lo);
                    if d != lo {
                        bodies.swap(lo, k);
                        masses.swap(lo, k);
                    }
                    remove(masses, orbits, &mut bodies, k, &before);
                }
            }
        } else {
            let duration = if g == 0 {
                (t_ms(md) - (t - bodies[d].shift)).max(0.0)
            } else {
                0.031 * md * md / (lobe * luminosity) // thermal timescale, Gyr
            };
            let t_end = t + duration;
            if t_end > age_gyr {
                event.outcome = if bodies[c].collapsed { Outcome::XrayBinary } else { Outcome::Transferring };
                bodies[d].busy = true;
                bodies[c].busy = true;
            } else {
                event.outcome = Outcome::StableTransfer;
                let lost = md - core;
                let gain = if bodies[c].stripped { 0.0 } else { ACCRETED_SHARE * lost };
                let a_f = a_i * transfer_widening(md, ma, core, gain);
                let donor = bodies[d];
                bodies[d].evolution.stripped = Some(Stripped { from_gyr: t_end, mass: core, collapse_gyr: collapse(&donor, t_end) });
                bodies[d].mass = core;
                bodies[d].stripped = true;
                bodies[d].last = t_end;
                if gain > 0.0 {
                    let acc = bodies[c];
                    let new_mass = ma + gain;
                    let age_then = t_end - acc.shift;
                    let shift = if age_then < t_ms(ma) {
                        // Fresh hydrogen mixed in: the burnt fraction scales by M/M' (Hurley et al. 2002).
                        let burnt = (age_then / t_ms(ma)).clamp(0.0, 1.0) * ma / new_mass;
                        t_end - burnt * t_ms(new_mass)
                    } else {
                        acc.shift
                    };
                    bodies[c].evolution.rejuvenated = Some(Rejuvenated { from_gyr: t_end, mass: new_mass, shift_gyr: shift });
                    bodies[c].mass = new_mass;
                    bodies[c].shift = shift;
                }
                bodies[c].last = t_end;
                set_pair_orbit(orbits, &bodies, k, a_f);
                widen_around(orbits, &bodies, &before, lo, k + 1);
            }
        }
        tag(&mut bodies, lo, k, donor_tag, event.outcome, event.time_gyr, event_id);
        events.push(event);
    }
    wind_pollution(orbits, &mut bodies, history, age_gyr, feh);
    wind_xray_binaries(orbits, &mut bodies, &mut events, age_gyr, &mut next_event_id);
    (bodies.iter().map(|b| b.evolution).collect(), events)
}

// --- Phase 5b.3 / 5c.2: orbital decay, contact binaries, cataclysmic variables ---------------

const G_CGS: f64 = 6.674e-8;
const C_CGS: f64 = 2.998e10;
const MSUN_G: f64 = 1.989e33;
const RSUN_CM: f64 = 6.957e10;
const AU_CM: f64 = 1.496e13;
const GYR_S: f64 = 3.156e16;
/// Magnetic braking (Rappaport, Verbunt & Joss 1983, γ = 3) acts on stars with a convective
/// envelope and a radiative core: 0.35–1.3 M☉ on the main sequence.
const BRAKING: (f64, f64) = (0.35, 1.3);
const RVJ: f64 = 3.8e-30;
/// Tidal synchronisation (Zahn 1977 convective envelopes): t ≈ 10⁴ yr ((1 + q)/2q)² P⁴ (P in days).
const SYNC_YR: f64 = 1e4;
/// Squared gyration radius of main-sequence stars for the Darwin instability (Rasio 1995).
const GYRATION_SQUARED: f64 = 0.06;
/// Below this mass donors are degenerate: R ∝ M^−1/3.
const DEGENERATE_MASS: f64 = 0.07;

fn ms_radius_rsun(mass: f64) -> f64 {
    if mass >= DEGENERATE_MASS { zams_radius(mass) } else { zams_radius(DEGENERATE_MASS) * pow(mass / DEGENERATE_MASS, -1.0 / 3.0) }
}

fn radius_exponent(mass: f64) -> f64 {
    if mass >= DEGENERATE_MASS { if mass < 1.0 { 0.8 } else { 0.57 } } else { -1.0 / 3.0 }
}

/// Orbital angular-momentum loss (cgs, positive) of a circular pair: gravitational radiation, plus
/// magnetic braking from each synchronised star in the braking range.
fn jdot(m1: f64, m2: f64, a_cm: f64, brakes: [bool; 2], radii_rsun: [f64; 2]) -> f64 {
    let (g1, g2, total) = (m1 * MSUN_G, m2 * MSUN_G, (m1 + m2) * MSUN_G);
    let gr = 32.0 / 5.0 * pow(G_CGS, 3.5) / pow(C_CGS, 5.0) * g1 * g1 * g2 * g2 * sqrt(total) / pow(a_cm, 3.5);
    let omega = sqrt(G_CGS * total / (a_cm * a_cm * a_cm));
    let mut mb = 0.0;
    for (i, &(m, r)) in [(g1, radii_rsun[0]), (g2, radii_rsun[1])].iter().enumerate() {
        if brakes[i] {
            mb += RVJ * m * pow(RSUN_CM, 4.0) * pow(r, 3.0) * pow(omega, 3.0);
        }
    }
    gr + mb
}

fn orbital_j(m1: f64, m2: f64, a_cm: f64) -> f64 {
    m1 * m2 * MSUN_G * MSUN_G * sqrt(G_CGS * a_cm / ((m1 + m2) * MSUN_G))
}

fn synchronised(mass: f64, other: f64, period_days: f64, elapsed_gyr: f64) -> bool {
    let q = other / mass;
    SYNC_YR * pow((1.0 + q) / (2.0 * q), 2.0) * pow(period_days, 4.0) < elapsed_gyr * 1e9
}

/// Detached decay of a circular pair from `t0` until a main-sequence member fills its Roche lobe or
/// `t1`: (time, filler or None, final a in au). `ms[i]`: still a main-sequence star (radius from
/// `radius_at`), otherwise compact. Steps adapt to the angular-momentum loss timescale.
fn decay(history: &RadiusHistory, bodies: [&Body; 2], ms: [bool; 2], feh: f64, a_au: f64, t0: f64, t1: f64) -> (f64, Option<usize>, f64) {
    let (m1, m2) = (bodies[0].mass, bodies[1].mass);
    let radius = |i: usize, t: f64| {
        let b = bodies[i];
        let r0 = zams_radius(b.mass);
        let r_max = history.span(b.mass, feh, 0).map_or(r0, |s| s.max_radius);
        let share = ((t - b.shift) / main_sequence_gyr(history, b.mass, feh)).clamp(0.0, 1.0);
        r0 + share * (r_max - r0)
    };
    let (mut t, mut a) = (t0, a_au * AU_CM);
    for _ in 0..4000 {
        let radii = [radius(0, t), radius(1, t)];
        for i in 0..2 {
            let (mass, other) = if i == 0 { (m1, m2) } else { (m2, m1) };
            if ms[i] && radii[i] >= roche_lobe_fraction(mass / other) * a / RSUN_CM {
                return (t, Some(i), a / AU_CM);
            }
        }
        if t >= t1 {
            break;
        }
        let period = DAYS_PER_YEAR * sqrt(pow(a / AU_CM, 3.0) / (m1 + m2));
        let brakes = [0, 1].map(|i| {
            let (mass, other) = if i == 0 { (m1, m2) } else { (m2, m1) };
            ms[i] && (BRAKING.0..=BRAKING.1).contains(&mass) && synchronised(mass, other, period, t - t0)
        });
        let j = orbital_j(m1, m2, a);
        let loss = jdot(m1, m2, a, brakes, radii);
        let timescale = j / loss / GYR_S;
        // Stop early when radiation is negligible over the window and no star can ever brake in it.
        let can_brake = [0, 1].iter().any(|&i| {
            let (mass, other) = if i == 0 { (m1, m2) } else { (m2, m1) };
            ms[i] && (BRAKING.0..=BRAKING.1).contains(&mass) && synchronised(mass, other, period, t1 - t0)
        });
        if !can_brake && timescale > 1e3 * (t1 - t0) {
            break;
        }
        let dt = (0.02 * timescale).min((t1 - t0) / 400.0).min(t1 - t).max(1e-6);
        let next_j = j - loss * dt * GYR_S;
        if next_j <= 0.0 {
            return (t + dt, Some(if radii[0] >= radii[1] { 0 } else { 1 }), a / AU_CM * 0.5);
        }
        a *= pow(next_j / j, 2.0);
        t += dt;
    }
    (t.min(t1), None, a / AU_CM)
}

/// Contact phase from `t0`: angular-momentum loss at fixed total mass moves mass onto the primary
/// (q falls, both stars on the main-sequence mass–radius relation, the primary filling its lobe)
/// until orbital angular momentum drops below three times the spin angular momentum (the Darwin
/// instability, Rasio 1995): (merger time or None if still in contact at `t1`, M1, M2, a in au).
fn contact(m1: f64, m2: f64, t0: f64, t1: f64) -> (Option<f64>, f64, f64, f64) {
    let total = m1 + m2;
    let geometry = |q: f64| {
        let (p, s) = (total / (1.0 + q), total * q / (1.0 + q));
        let a = ms_radius_rsun(p) * RSUN_CM / roche_lobe_fraction(p / s);
        (p, s, a)
    };
    let darwin = |q: f64| {
        let (p, s, a) = geometry(q);
        let omega = sqrt(G_CGS * total * MSUN_G / (a * a * a));
        let spin = GYRATION_SQUARED * (p * pow(ms_radius_rsun(p), 2.0) + s * pow(ms_radius_rsun(s), 2.0)) * MSUN_G * RSUN_CM * RSUN_CM * omega;
        orbital_j(p, s, a) < 3.0 * spin
    };
    let solve = |j: f64| {
        // J_orb(q) rises with q on 0 < q ≤ 1.
        let (mut lo, mut hi) = (1e-4, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let (p, s, a) = geometry(mid);
            if orbital_j(p, s, a) < j { lo = mid } else { hi = mid }
        }
        0.5 * (lo + hi)
    };
    let mut q = (m2 / m1).min(1.0);
    let (p, s, a) = geometry(q);
    let mut j = orbital_j(p, s, a);
    let mut t = t0;
    for _ in 0..4000 {
        if darwin(q) {
            let (p, s, a) = geometry(q);
            return (Some(t), p, s, a / AU_CM);
        }
        if t >= t1 {
            break;
        }
        let (p, s, a) = geometry(q);
        let brakes = [(BRAKING.0..=BRAKING.1).contains(&p), (BRAKING.0..=BRAKING.1).contains(&s)];
        let loss = jdot(p, s, a, brakes, [ms_radius_rsun(p), ms_radius_rsun(s)]);
        let dt = (0.01 * j / loss / GYR_S).min(t1 - t).max(1e-6);
        j -= loss * dt * GYR_S;
        if j <= 0.0 {
            return (Some(t + dt), p, s, a / AU_CM);
        }
        q = solve(j);
        t += dt;
    }
    let (p, s, a) = geometry(q);
    (None, p, s, a / AU_CM)
}

/// A main-sequence (or brown-dwarf) donor filling its lobe around a white dwarf from `t0` to `t1`:
/// mass loss set by angular-momentum loss, −Ṁ₂/M₂ = (J̇/J) / (5/6 + ξ/2 − q) (conservative transfer;
/// nova ejecta keep the white dwarf's mass). Returns (donor mass, a in au) at `t1`, or None if the
/// transfer is unstable.
fn cataclysmic(white_dwarf: f64, donor: f64, t0: f64, t1: f64) -> Option<(f64, f64)> {
    let mut m2 = donor;
    let mut t = t0;
    let a_of = |m2: f64| ms_radius_rsun(m2) * RSUN_CM / roche_lobe_fraction(m2 / white_dwarf);
    for _ in 0..20000 {
        let q = m2 / white_dwarf;
        let zeta = 5.0 / 6.0 + radius_exponent(m2) / 2.0 - q;
        if zeta <= 0.0 {
            return None;
        }
        if t >= t1 || m2 < 0.005 {
            break;
        }
        let a = a_of(m2);
        let brakes = [false, (BRAKING.0..=BRAKING.1).contains(&m2)];
        let rate = jdot(white_dwarf, m2, a, brakes, [0.01, ms_radius_rsun(m2)]) / orbital_j(white_dwarf, m2, a) / zeta; // per second, fractional
        let dt = (0.01 / rate / GYR_S).min(t1 - t).max(1e-7);
        m2 *= 1.0 - rate * dt * GYR_S;
        t += dt;
    }
    Some((m2, a_of(m2) / AU_CM))
}

/// Record the outcome on the pair's survivors (after a merger only `lo` remains).
fn tag(bodies: &mut [Body], lo: usize, k: usize, donor: Option<usize>, outcome: Outcome, time_gyr: f64, event_id: u16) {
    let merged = matches!(outcome, Outcome::Merger | Outcome::EnvelopeMerger | Outcome::ContactMerger | Outcome::SupernovaCollision);
    for i in [lo, k] {
        if let Some(b) = bodies.get_mut(i) {
            if i == k && merged {
                continue;
            }
            b.evolution.last_outcome = Some(outcome);
            b.evolution.push_event(InteractionRecord { outcome, time_gyr, event_id, is_donor: donor == Some(i) });
        }
    }
}

/// Unstable merger onto a collapsed compact remnant (NS/BH): the compact object survives intact
/// (never reset to a main-sequence star) and the donor is destroyed.
fn compact_merger(masses: &mut Vec<f64>, orbits: &mut Vec<Orbit>, bodies: &mut Vec<Body>, compact_idx: usize, donor_idx: usize, t: f64, before: &[f64]) {
    let (lo, k) = (compact_idx.min(donor_idx), compact_idx.max(donor_idx));
    bodies[compact_idx].last = t;
    if compact_idx != lo {
        bodies.swap(lo, k);
        masses.swap(lo, k);
    }
    remove(masses, orbits, bodies, k, before);
}

/// Two main-sequence stars (or one around a white dwarf) merge at `t`: one star of 90% of the mass,
/// rejuvenated with 10% of the burnt hydrogen mixed in (Glebbeek et al. 2008; Hurley et al. 2002).
#[allow(clippy::too_many_arguments)]
fn merge_pair(masses: &mut Vec<f64>, orbits: &mut Vec<Orbit>, bodies: &mut Vec<Body>, lo: usize, k: usize, t: f64, history: &RadiusHistory, feh: f64, before: &[f64]) {
    let t_ms = |m: f64| main_sequence_gyr(history, m, feh);
    let burnt = |b: &Body| if b.stripped { 1.0 } else { ((t - b.shift) / t_ms(b.mass)).clamp(0.0, 1.0) };
    let (m1, m2) = (bodies[lo].mass, bodies[k].mass);
    let m3 = MERGER_MASS_KEPT * (m1 + m2);
    let effective = MERGER_MIXING * t_ms(m3) * (m1 * burnt(&bodies[lo]) + m2 * burnt(&bodies[k])) / m3;
    let shift = t - effective;
    let birth_mass = bodies[lo].birth_mass.max(bodies[k].birth_mass);
    let orig_component = bodies[lo].orig_component;
    let mut evolution = bodies[lo].evolution;
    evolution.rejuvenated = Some(Rejuvenated { from_gyr: t, mass: m3, shift_gyr: shift });
    evolution.stripped = None;
    bodies[lo] = Body { mass: m3, shift, birth_mass, orig_component, evolution, stripped: false, collapsed: false, busy: false, last: t };
    remove(masses, orbits, bodies, k, before);
}

// --- Phase 5b.4 / 5c.2: barium stars from wind accretion --------------------------------------

/// AGB wind speed (Höfner & Olofsson 2018: 5–20 km s⁻¹) and the Bondi–Hoyle factor.
const AGB_WIND_KMS: f64 = 15.0;
const BONDI_HOYLE_ALPHA: f64 = 1.0;
/// GM☉ in au (km s⁻¹)².
const GM_SUN_AU_KMS2: f64 = 887.1;
/// Surface [Ba/Fe] at the end of the AGB at solar metallicity, by initial mass: an approximate
/// reading of the FRUITY models (Cristallo et al. 2011, 2015). No third dredge-up below 1.3 M☉.
const AGB_BARIUM: [(f64, f64); 8] = [(1.3, 0.3), (1.5, 0.7), (2.0, 1.0), (2.5, 1.05), (3.0, 0.95), (4.0, 0.5), (5.0, 0.2), (6.0, 0.0)];
/// FRUITY s-process enrichment grows towards low metallicity: about −0.6 dex per dex of [Fe/H]
/// (approximate, clipped to ±0.5 dex).
const AGB_BARIUM_METALLICITY: f64 = -0.6;

fn agb_barium(mass: f64, feh: f64) -> f64 {
    if mass < AGB_BARIUM[0].0 {
        return 0.0;
    }
    let i = AGB_BARIUM.partition_point(|p| p.0 <= mass).clamp(1, AGB_BARIUM.len() - 1);
    let ((m0, b0), (m1, b1)) = (AGB_BARIUM[i - 1], AGB_BARIUM[i]);
    let base = if mass >= AGB_BARIUM[AGB_BARIUM.len() - 1].0 { 0.0 } else { b0 + (mass - m0) / (m1 - m0) * (b1 - b0) };
    if base <= 0.0 { 0.0 } else { base + (AGB_BARIUM_METALLICITY * feh).clamp(-0.5, 0.5) }
}

/// Share of an AGB wind a companion catches (Bondi–Hoyle–Lyttleton; Boffin & Jorissen 1988):
/// α/(2a²) (G M_a/v_w²)² / (1 + (v_orb/v_w)²)^{3/2}, at most one half.
fn wind_capture(accretor: f64, total: f64, a_au: f64) -> f64 {
    let radius = GM_SUN_AU_KMS2 * accretor / (AGB_WIND_KMS * AGB_WIND_KMS);
    let v_orb2 = GM_SUN_AU_KMS2 * total / a_au;
    (BONDI_HOYLE_ALPHA / (2.0 * a_au * a_au) * radius * radius / pow(1.0 + v_orb2 / (AGB_WIND_KMS * AGB_WIND_KMS), 1.5)).min(0.5)
}

/// AGB photosphere and dust condensation temperatures; R_dust = (R/2)(T/T_cond)^{(4+p)/2}, p = 1
/// (Höfner 2007). Wind Roche-lobe overflow efficiency (Abate et al. 2013, eq. 9):
/// β = 25/9 q² (c₁x² + c₂x + c₃), x = R_dust/R_L, q = M_a/M_d, at most 0.5.
const AGB_TEMPERATURE: f64 = 3000.0;
const DUST_TEMPERATURE: f64 = 1500.0;
const WRLOF: [f64; 3] = [-0.284, 0.918, -0.234];

fn wind_roche_capture(donor: f64, accretor: f64, agb_radius_rsun: f64, a_au: f64) -> f64 {
    let dust = 0.5 * agb_radius_rsun * pow(AGB_TEMPERATURE / DUST_TEMPERATURE, 2.5);
    let x = dust / (roche_lobe_fraction(donor / accretor) * a_au * SOLAR_RADII_PER_AU);
    let q = accretor / donor;
    (25.0 / 9.0 * q * q * (WRLOF[0] * x * x + WRLOF[1] * x + WRLOF[2])).clamp(0.0, 0.5)
}

/// Companions of AGB stars that never overflowed catch part of the wind (Phase 5b.4): the larger of
/// Bondi–Hoyle capture and wind Roche-lobe overflow.
fn wind_pollution(orbits: &[Orbit], bodies: &mut [Body], history: &RadiusHistory, age_gyr: f64, feh: f64) {
    for (lo, k, hi) in gx_core::hierarchy::subsystems(|c| host_range(orbits, c), bodies.len()) {
        if k - lo != 1 || hi - k != 1 {
            continue;
        }
        for (d, c) in [(lo, k), (k, lo)] {
            let (donor, accretor) = (bodies[d], bodies[c]);
            if donor.stripped || accretor.stripped || donor.busy || accretor.busy {
                continue;
            }
            let Some(agb) = history.span(donor.mass, feh, 3) else { continue };
            let t_agb = pow(10.0, agb.onset_log_age - 9.0) + donor.shift;
            let ba = agb_barium(donor.mass, feh);
            if t_agb > age_gyr || ba <= 0.0 {
                continue;
            }
            let a = circularised_au(&orbits[k - 1]);
            let share = wind_capture(accretor.mass, donor.mass + accretor.mass, a).max(wind_roche_capture(donor.mass, accretor.mass, agb.max_radius, a));
            let caught = share * (donor.mass - crate::stellar::white_dwarf_mass(donor.mass));
            if caught > 0.0 {
                bodies[c].evolution.accreted = Some(crate::stellar::Accreted { from_gyr: t_agb, mass: caught, agb_ba_dex: ba });
            }
        }
    }
}

/// Close bound pairs of a neutron star or black hole with a living massive star (≥ 8 M☉, P ≤ 300 d)
/// accrete from the companion's stellar wind as high-mass X-ray binaries (Phase 5b.5).
fn wind_xray_binaries(orbits: &[Orbit], bodies: &mut [Body], events: &mut Vec<Interaction>, age_gyr: f64, next_event_id: &mut u16) {
    for (lo, k, hi) in gx_core::hierarchy::subsystems(|c| host_range(orbits, c), bodies.len()) {
        if k - lo != 1 || hi - k != 1 || bodies[lo].busy || bodies[k].busy {
            continue;
        }
        if orbits[k - 1].period_days > HMXB_WIND_MAX_PERIOD_DAYS {
            continue;
        }
        for (c, d) in [(lo, k), (k, lo)] {
            if bodies[c].collapsed && !bodies[d].stripped && !bodies[d].collapsed && bodies[d].mass >= COLLAPSE_MASS {
                let t_xrb = bodies[c].last.min(age_gyr);
                let event_id = *next_event_id;
                *next_event_id = next_event_id.saturating_add(1);
                tag(bodies, lo, k, Some(d), Outcome::XrayBinary, t_xrb, event_id);
                events.push(Interaction {
                    outcome: Outcome::XrayBinary,
                    time_gyr: t_xrb,
                    group: 0,
                    donor_mass: bodies[d].mass,
                    accretor_mass: bodies[c].mass,
                });
                break;
            }
        }
    }
}

/// Semimajor-axis factor for stable transfer from `donor` down to `core`, the accretor keeping
/// `gain`; lost mass leaves with the accretor's specific orbital angular momentum (isotropic
/// re-emission): d ln a = −2 (dM_d/M_d) [1 − β q − (1 − β)(q + ½) q/(1 + q)], q = M_d/M_a.
fn transfer_widening(donor: f64, accretor: f64, core: f64, gain: f64) -> f64 {
    let steps = 200;
    let beta = gain / (donor - core).max(1e-12);
    let (mut md, mut ma, mut ln_a) = (donor, accretor, 0.0);
    let dm = (donor - core) / steps as f64;
    for _ in 0..steps {
        let q = md / ma;
        ln_a += 2.0 * (dm / md) * (1.0 - beta * q - (1.0 - beta) * (q + 0.5) * q / (1.0 + q));
        md -= dm;
        ma += beta * dm;
    }
    libm::exp(ln_a)
}

fn set_pair_orbit(orbits: &mut [Orbit], bodies: &[Body], k: usize, a_au: f64) {
    let total = bodies[k - 1].mass + bodies[k].mass;
    let orbit = &mut orbits[k - 1];
    orbit.semimajor_au = a_au;
    orbit.eccentricity = 0.0;
    orbit.period_days = DAYS_PER_YEAR * sqrt(a_au * a_au * a_au / total);
}

/// Orbits around stars [lo, hi) widen as a ∝ 1/M_total (slow mass loss).
fn widen_around(orbits: &mut [Orbit], bodies: &[Body], before: &[f64], lo: usize, hi: usize) {
    let n = bodies.len();
    let now: Vec<f64> = bodies.iter().map(|b| b.mass).collect();
    let levels = gx_core::hierarchy::subsystems(|c| host_range(orbits, c), n);
    for (plo, pk, phi) in levels {
        if plo <= lo && hi <= phi && (plo, phi) != (lo, hi) {
            let old: f64 = before[plo..phi].iter().sum();
            let new: f64 = now[plo..phi].iter().sum();
            let orbit = &mut orbits[pk - 1];
            orbit.semimajor_au *= old / new;
            orbit.period_days = DAYS_PER_YEAR * sqrt(orbit.semimajor_au.powi(3) / new);
        }
    }
}

/// Drop component k (absorbed into k − 1 = lo), renumber hosts, widen the orbits around the pair.
fn remove(masses: &mut Vec<f64>, orbits: &mut Vec<Orbit>, bodies: &mut Vec<Body>, k: usize, before: &[f64]) {
    let lo = k - 1;
    // Mass before, with the two merged stars' old masses counted on the survivor.
    let mut old: Vec<f64> = before.to_vec();
    old[lo] += old[k];
    old.remove(k);
    masses.remove(k);
    bodies.remove(k);
    orbits.remove(k - 1);
    for orbit in orbits.iter_mut() {
        orbit.host = orbit.host.iter().filter(|&&c| c as usize != k).map(|&c| if c as usize > k { c - 1 } else { c }).collect();
    }
    widen_around(orbits, bodies, &old, lo, lo + 1);
}

#[cfg(test)]
mod tests {
    use super::*;

    const TEST_KEY: [u8; 16] = [0u8; 16];

    fn orbit(host: Vec<u8>, a: f64, total: f64) -> Orbit {
        Orbit { host, period_days: DAYS_PER_YEAR * libm::sqrt(a * a * a / total), semimajor_au: a, eccentricity: 0.0 }
    }

    #[test]
    fn pair_outcomes() {
        // 5 + 1 M☉ main-sequence pair 0.05 au apart: unstable case A, one rejuvenated star.
        let (mut m, mut o) = (vec![5.0, 1.0], vec![orbit(vec![0], 0.05, 6.0)]);
        let (ev, events) = evolve_system(&mut m, &mut o, 1.0, 0.0, &TEST_KEY, 0);
        assert_eq!(events[0].outcome, Outcome::Merger);
        assert_eq!((m.len(), o.len()), (1, 0));
        assert!((ev[0].rejuvenated.unwrap().mass - 5.4).abs() < 1e-9);
        // 1 + 0.3 M☉ at 1 au, 13 Gyr: the giant engulfs the red dwarf; a short-period white dwarf pair.
        let (mut m, mut o) = (vec![1.0, 0.3], vec![orbit(vec![0], 1.0, 1.3)]);
        let (ev, events) = evolve_system(&mut m, &mut o, 13.0, 0.0, &TEST_KEY, 1);
        assert_eq!(events[0].outcome, Outcome::CommonEnvelope, "{events:?}");
        let core = ev[0].stripped.unwrap().mass;
        assert!((0.2..0.5).contains(&core), "core {core}");
        assert!(o[0].period_days < 10.0, "post-common-envelope period {}", o[0].period_days);
        // 3 + 2.5 M☉ at 0.2 au, donor crossing the gap: stable transfer (an Algol), the companion gains
        // mass and the orbit widens. A 1.2 M☉ giant donor onto 1.0 M☉ would be unstable instead.
        let (mut m, mut o) = (vec![3.0, 2.5], vec![orbit(vec![0], 0.2, 5.5)]);
        let (ev, events) = evolve_system(&mut m, &mut o, 0.45, 0.0, &TEST_KEY, 2);
        assert_eq!(events[0].outcome, Outcome::StableTransfer, "{events:?}");
        assert!(ev[1].rejuvenated.unwrap().mass > 2.5 && o[0].semimajor_au > 0.2, "{o:?}");
        // Wide pairs never interact.
        let (mut m, mut o) = (vec![1.0, 0.5], vec![orbit(vec![0], 100.0, 1.5)]);
        assert!(evolve_system(&mut m, &mut o, 13.0, 0.0, &TEST_KEY, 3).1.is_empty());
    }

    #[test]
    fn decay_makes_contact_binaries_and_cataclysmic_variables() {
        let period_au = |p_days: f64, total: f64| libm::cbrt(total * (p_days / DAYS_PER_YEAR).powi(2));
        // 1.0 + 0.8 M☉ on a 2-day orbit: magnetic braking brings them into contact within a few Gyr.
        let (mut m, mut o) = (vec![1.0, 0.8], vec![orbit(vec![0], period_au(2.0, 1.8), 1.8)]);
        let (_, events) = evolve_system(&mut m, &mut o, 9.0, 0.0, &TEST_KEY, 4);
        assert!(matches!(events[0].outcome, Outcome::Contact | Outcome::ContactMerger), "{events:?}");
        let started = events[0].time_gyr;
        assert!(started > 0.0 && started < 9.0);
        if events[0].outcome == Outcome::Contact {
            assert!((0.2..0.5).contains(&o[0].period_days), "contact period {} d", o[0].period_days);
        }
        // 0.2 + 0.15 M☉ fully convective dwarfs on 2 days: no braking, no contact.
        let (mut m, mut o) = (vec![0.2, 0.15], vec![orbit(vec![0], period_au(2.0, 0.35), 0.35)]);
        assert!(evolve_system(&mut m, &mut o, 12.0, 0.0, &TEST_KEY, 5).1.is_empty());
        // Unequal pairs end at the Darwin instability.
        let (merged, _, _, _) = contact(1.0, 0.3, 1.0, 13.0);
        assert!(merged.is_some());
        // White dwarf + 0.5 M☉ dwarf on 8 hours: a cataclysmic variable whose donor loses mass.
        let (donor, a) = cataclysmic(0.75, 0.5, 1.0, 5.0).unwrap();
        assert!(donor < 0.5, "donor {donor}");
        let period_h = 24.0 * DAYS_PER_YEAR * libm::sqrt(a * a * a / (0.75 + donor));
        assert!((0.5..8.0).contains(&period_h), "CV period {period_h} h with donor {donor}");
    }

    #[test]
    fn agb_winds_make_barium_stars() {
        // 2 M☉ + 1.5 M☉ on 15 au: the AGB star never overflows; its companion catches enough wind to
        // be a barium star once mixed through a giant's envelope; at 200 au it does not.
        let (mut m, mut o) = (vec![2.0, 1.5], vec![orbit(vec![0], 15.0, 3.5)]);
        let (ev, events) = evolve_system(&mut m, &mut o, 2.0, 0.0, &TEST_KEY, 6);
        assert!(events.is_empty(), "{events:?}");
        let acc = ev[1].accreted.expect("wind caught");
        assert!(acc.barium_dex(0.8 * 1.5) >= 0.25, "[Ba/Fe] {}", acc.barium_dex(1.2));
        let (mut m, mut o) = (vec![2.0, 1.5], vec![orbit(vec![0], 200.0, 3.5)]);
        let (ev, _) = evolve_system(&mut m, &mut o, 2.0, 0.0, &TEST_KEY, 7);
        assert!(ev[1].accreted.is_none_or(|a| a.barium_dex(1.2) < 0.25));
        assert_eq!(agb_barium(1.0, 0.0), 0.0);
    }

    #[test]
    fn supernovae_in_pairs_disrupt_most_and_make_runaways_and_xrbs() {
        // Wide 15 + 10 M☉ pair (50 au, no pre-SN overflow): Hobbs 265 km/s kicks unbind nearly
        // every pair and launch the 10 M☉ companion as a runaway.
        let (mut disrupted, mut bound) = (0, 0);
        for i in 0..200u64 {
            let (mut m, mut o) = (vec![15.0, 10.0], vec![orbit(vec![0], 50.0, 25.0)]);
            let (ev, events) = evolve_system(&mut m, &mut o, 0.02, 0.0, &TEST_KEY, i);
            if events.iter().any(|e| e.outcome == Outcome::SupernovaDisrupted) {
                disrupted += 1;
                assert_eq!(m.len(), 1);
                assert!(ev[0].runaway.is_some_and(|r| r.speed_km_s > 1.0 && !r.black_hole));
            } else if events.iter().any(|e| e.outcome == Outcome::SupernovaBound) {
                bound += 1;
                if !events.iter().any(|e| matches!(e.outcome, Outcome::Merger | Outcome::EnvelopeMerger)) {
                    assert_eq!(m.len(), 2);
                }
            }
        }
        assert!(disrupted > 160, "expected most wide NS pairs to disrupt, got {disrupted}/200 (bound {bound})");
        // Tight 35 + 15 M☉ pair (0.25 au, at 7 Myr — after the 35 M☉ primary strips and collapses
        // to a BH, while the rejuvenated companion is still alive): black hole kick is scaled down
        // by 1.4/M_bh, so bound pairs become high-mass X-ray binaries.
        let mut xrb = 0;
        for i in 0..100u64 {
            let (mut m, mut o) = (vec![35.0, 15.0], vec![orbit(vec![0], 0.25, 50.0)]);
            let (ev, events) = evolve_system(&mut m, &mut o, 0.007, 0.0, &TEST_KEY, 1000 + i);
            if events.iter().any(|e| e.outcome == Outcome::XrayBinary) {
                xrb += 1;
                assert_eq!(m.len(), 2);
                assert!(ev.iter().all(|e| e.last_outcome == Some(Outcome::XrayBinary)));
            }
        }
        assert!(xrb > 5, "expected bound BH+O/B pairs to form XRBs, got {xrb}/100");
    }

    #[test]
    fn eccentric_kick_and_compact_merger_and_departed_identity_invariants() {
        let grid = StellarGrid::get();
        // 1. Eccentricity + orbital phase changes pre-SN separation/velocity and runaway speed.
        let mut speeds_circ = Vec::new();
        let mut speeds_ecc = Vec::new();
        for i in 0..40u64 {
            let (mut m, mut o) = (vec![15.0, 10.0], vec![orbit(vec![0], 50.0, 25.0)]);
            let (ev, _) = evolve_system(&mut m, &mut o, 0.02, 0.0, &TEST_KEY, 2000 + i);
            if let Some(r) = ev[0].runaway {
                speeds_circ.push(r.speed_km_s);
                assert_eq!(r.original_component, 0, "departed star was original component 0");
                assert!((r.remnant_mass - NEUTRON_STAR_MASS).abs() < 1e-9);
                assert!(r.presupernova_mass >= 14.0);
            }
            let mut o_ecc = vec![Orbit { host: vec![0], period_days: DAYS_PER_YEAR * libm::sqrt(50.0f64.powi(3) / 25.0), semimajor_au: 50.0, eccentricity: 0.8 }];
            let mut m_ecc = vec![15.0, 10.0];
            let (ev_e, _) = evolve_system(&mut m_ecc, &mut o_ecc, 0.02, 0.0, &TEST_KEY, 2000 + i);
            if let Some(r) = ev_e[0].runaway {
                speeds_ecc.push(r.speed_km_s);
            }
        }
        assert!(speeds_circ.len() > 20 && speeds_ecc.len() > 20);
        // Circular orbit has constant runaway speed; eccentric orbit produces a spread of speeds.
        let span = |v: &[f64]| v.iter().copied().fold(f64::NEG_INFINITY, f64::max) - v.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(span(&speeds_circ) < 1e-6, "circular runaway speed should be constant");
        assert!(span(&speeds_ecc) > 5.0, "eccentric runaway speed should vary with orbital phase: {}", span(&speeds_ecc));

        // 2. Bound SN followed by XRB retains BOTH dated events in `Evolution::events`.
        let mut saw_both = false;
        for i in 0..100u64 {
            let (mut m, mut o) = (vec![35.0, 15.0], vec![orbit(vec![0], 0.25, 50.0)]);
            let (ev, _) = evolve_system(&mut m, &mut o, 0.007, 0.0, &TEST_KEY, 1000 + i);
            if ev.len() == 2 && ev[0].last_outcome == Some(Outcome::XrayBinary) {
                let outcomes: Vec<Outcome> = ev[0].events.iter().flatten().map(|r| r.outcome).collect();
                assert!(outcomes.contains(&Outcome::SupernovaBound), "missing SupernovaBound in {outcomes:?}");
                assert!(outcomes.contains(&Outcome::XrayBinary), "missing XrayBinary in {outcomes:?}");
                saw_both = true;
                break;
            }
        }
        assert!(saw_both, "expected at least one bound SN -> XRB retaining both events");

        // 3. Kepler solver converges to < 1e-12 even at extreme eccentricity e = 0.999, small M.
        for &(m_anom, ecc) in &[(0.00488, 0.999), (0.0001, 0.9999), (PI - 0.001, 0.999), (TAU - 0.00488, 0.999)] {
            let ea = eccentric_anomaly(m_anom, ecc);
            let residual = (ea - ecc * sin(ea) - m_anom).abs();
            assert!(residual < 1e-12, "Kepler residual {residual:e} at M={m_anom}, e={ecc}");
        }

        // 4. Unstable merger onto a collapsed NS/BH keeps the compact remnant (never resets to MS).
        // Use a tight 35 + 15 M☉ pair at 0.25 au evolved to 0.05 Gyr so the rejuvenated massive
        // companion later overflows onto the collapsed BH and triggers a compact merger.
        let mut saw_compact_merger = false;
        for i in 0..200u64 {
            let (mut m, mut o) = (vec![35.0, 15.0], vec![orbit(vec![0], 0.25, 50.0)]);
            let (ev, events) = evolve_system(&mut m, &mut o, 0.05, 0.0, &TEST_KEY, 1000 + i);
            if m.len() == 1
                && events.iter().any(|e| e.outcome == Outcome::SupernovaBound)
                && events.iter().any(|e| matches!(e.outcome, Outcome::EnvelopeMerger | Outcome::SupernovaCollision))
            {
                saw_compact_merger = true;
                let mut b = Birth::single(m[0], 0.05, 0.0);
                b.evolution = ev[0];
                let star = grid.evolve(&b);
                assert!(matches!(star.kind, crate::stellar::Kind::NeutronStar | crate::stellar::Kind::BlackHole), "post-SN merger became {:?}", star.kind);
            }
        }
        assert!(saw_compact_merger, "expected at least one post-SN compact merger to be exercised");
    }

    /// Merging the inner pair of a triple and of a two-pairs quadruple keeps a valid hierarchy.
    #[test]
    fn mergers_renumber_hosts() {
        let (mut m, mut o) = (vec![5.0, 1.0, 0.5, 0.4], vec![orbit(vec![0], 0.05, 6.0), orbit(vec![0, 1], 200.0, 6.9), orbit(vec![2], 0.5, 0.9)]);
        let a_wide = o[1].semimajor_au;
        evolve_system(&mut m, &mut o, 1.0, 0.0, &TEST_KEY, 8);
        assert_eq!(m.len(), 3);
        assert_eq!(o[1].host, vec![1]);
        assert!(gx_core::hierarchy::valid(|k| host_range(&o, k), 3));
        assert!(o[0].semimajor_au > a_wide, "the wide orbit widens after the merger's mass loss");
    }

    #[test]
    fn roche_lobe_matches_eggleton() {
        // Equal masses: 0.379 a (Eggleton's table).
        assert!((roche_lobe_fraction(1.0) - 0.3789).abs() < 1e-3);
        assert!(roche_lobe_fraction(10.0) > roche_lobe_fraction(1.0));
    }

    #[test]
    fn the_sun_reaches_giant_sizes_and_red_dwarfs_do_not() {
        let history = RadiusHistory::get();
        let ms = history.span(1.0, 0.0, 0).unwrap();
        assert!((1.2..1.8).contains(&ms.max_radius), "Sun's main-sequence radius {}", ms.max_radius);
        let rgb = history.span(1.0, 0.0, 1).unwrap();
        assert!((100.0..300.0).contains(&rgb.max_radius), "Sun's red-giant tip {}", rgb.max_radius);
        assert!((9.9..10.2).contains(&rgb.onset_log_age), "Sun leaves the main sequence at {}", rgb.onset_log_age);
        assert!(history.span(0.3, 0.0, 1).is_none());
        // A 1 M☉ star with a 1 M☉ companion 1 au away overflows on the giant branch.
        let (group, _, lobe) = first_overflow(history, 1.0, 0.0, 1.0, 1.0).unwrap();
        assert_eq!(group, 1, "lobe {lobe}");
        assert!(first_overflow(history, 1.0, 0.0, 1.0, 50.0).is_none());
    }
}

#[cfg(test)]
mod print {
    #[test]
    #[ignore]
    fn print_radius_table() {
        let h = crate::stellar::RadiusHistory::get();
        for m in [0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 15.0, 25.0, 40.0, 60.0] {
            let row: Vec<String> = (0..4)
                .map(|g| h.span(m, 0.0, g).map_or("-".into(), |s| format!("{:.0} R at {:.2} Gyr", s.max_radius, libm::pow(10.0, s.onset_log_age - 9.0))))
                .collect();
            println!("{m:>5}: {}", row.join(" | "));
        }
    }
}
