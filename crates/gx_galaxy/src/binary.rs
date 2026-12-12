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
use crate::stellar::{Evolution, Rejuvenated, Stripped};
use libm::sqrt;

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
    evolution: Evolution,
    stripped: bool,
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

/// Stars evolve in pairs: each innermost pair of single stars is followed from birth to `age_gyr`
/// through Roche-lobe overflow and its outcome (§2.2–2.4 of the Phase 5b spec), up to three times
/// per star. Mergers remove a component (hosts renumbered); orbits shrink, widen or circularise;
/// orbits around a pair widen adiabatically as it loses mass. `masses` stay birth masses.
/// Returns each remaining component's evolution and the interactions in order.
pub fn evolve_system(masses: &mut Vec<f64>, orbits: &mut Vec<Orbit>, age_gyr: f64, feh: f64) -> (Vec<Evolution>, Vec<Interaction>) {
    let history = RadiusHistory::get();
    let mut bodies: Vec<Body> = masses
        .iter()
        .map(|&m| Body { mass: m, shift: 0.0, birth_mass: m, evolution: Evolution::default(), stripped: false, busy: false, last: 0.0 })
        .collect();
    let mut events = Vec::new();
    for _ in 0..3 * masses.len() {
        let n = bodies.len();
        let mut next: Option<(f64, usize, usize, usize, f64)> = None; // time, donor, accretor, group, lobe
        for (lo, k, hi) in gx_core::hierarchy::subsystems(|c| host_range(orbits, c), n) {
            if k - lo != 1 || hi - k != 1 || bodies[lo].busy || bodies[k].busy {
                continue;
            }
            let a = circularised_au(&orbits[k - 1]);
            for (d, c) in [(lo, k), (k, lo)] {
                if bodies[d].stripped {
                    continue;
                }
                if let Some((t, g, lobe)) = overflow(history, &bodies[d], bodies[c].mass, feh, a) {
                    let t = t.max(bodies[d].last).max(bodies[c].last);
                    if t <= age_gyr && next.is_none_or(|x| t < x.0) {
                        next = Some((t, d, c, g, lobe));
                    }
                }
            }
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
        if md / ma > critical_mass_ratio(md, g, core) {
            if g == 0 {
                // Main-sequence merger, rejuvenated.
                let burnt = |b: &Body| if b.stripped { 1.0 } else { ((t - b.shift) / t_ms(b.mass)).clamp(0.0, 1.0) };
                let m3 = MERGER_MASS_KEPT * (md + ma);
                let effective = MERGER_MIXING * t_ms(m3) * (md * burnt(&bodies[d]) + ma * burnt(&bodies[c])) / m3;
                let shift = t - effective;
                let birth_mass = bodies[lo].birth_mass.max(bodies[k].birth_mass);
                let mut evolution = bodies[lo].evolution;
                evolution.rejuvenated = Some(Rejuvenated { from_gyr: t, mass: m3, shift_gyr: shift });
                evolution.stripped = None;
                bodies[lo] = Body { mass: m3, shift, birth_mass, evolution, stripped: false, busy: false, last: t };
                remove(masses, orbits, &mut bodies, k, &before);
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
                event.outcome = Outcome::Transferring;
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
        events.push(event);
    }
    (bodies.iter().map(|b| b.evolution).collect(), events)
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

    fn orbit(host: Vec<u8>, a: f64, total: f64) -> Orbit {
        Orbit { host, period_days: DAYS_PER_YEAR * libm::sqrt(a * a * a / total), semimajor_au: a, eccentricity: 0.0 }
    }

    #[test]
    fn pair_outcomes() {
        // 5 + 1 M☉ main-sequence pair 0.05 au apart: unstable case A, one rejuvenated star.
        let (mut m, mut o) = (vec![5.0, 1.0], vec![orbit(vec![0], 0.05, 6.0)]);
        let (ev, events) = evolve_system(&mut m, &mut o, 1.0, 0.0);
        assert_eq!(events[0].outcome, Outcome::Merger);
        assert_eq!((m.len(), o.len()), (1, 0));
        assert!((ev[0].rejuvenated.unwrap().mass - 5.4).abs() < 1e-9);
        // 1 + 0.3 M☉ at 1 au, 13 Gyr: the giant engulfs the red dwarf; a short-period white dwarf pair.
        let (mut m, mut o) = (vec![1.0, 0.3], vec![orbit(vec![0], 1.0, 1.3)]);
        let (ev, events) = evolve_system(&mut m, &mut o, 13.0, 0.0);
        assert_eq!(events[0].outcome, Outcome::CommonEnvelope, "{events:?}");
        let core = ev[0].stripped.unwrap().mass;
        assert!((0.2..0.5).contains(&core), "core {core}");
        assert!(o[0].period_days < 10.0, "post-common-envelope period {}", o[0].period_days);
        // 3 + 2.5 M☉ at 0.2 au, donor crossing the gap: stable transfer (an Algol), the companion gains
        // mass and the orbit widens. A 1.2 M☉ giant donor onto 1.0 M☉ would be unstable instead.
        let (mut m, mut o) = (vec![3.0, 2.5], vec![orbit(vec![0], 0.2, 5.5)]);
        let (ev, events) = evolve_system(&mut m, &mut o, 0.45, 0.0);
        assert_eq!(events[0].outcome, Outcome::StableTransfer, "{events:?}");
        assert!(ev[1].rejuvenated.unwrap().mass > 2.5 && o[0].semimajor_au > 0.2, "{o:?}");
        // Wide pairs never interact.
        let (mut m, mut o) = (vec![1.0, 0.5], vec![orbit(vec![0], 100.0, 1.5)]);
        assert!(evolve_system(&mut m, &mut o, 13.0, 0.0).1.is_empty());
    }

    /// Merging the inner pair of a triple and of a two-pairs quadruple keeps a valid hierarchy.
    #[test]
    fn mergers_renumber_hosts() {
        let (mut m, mut o) = (vec![5.0, 1.0, 0.5, 0.4], vec![orbit(vec![0], 0.05, 6.0), orbit(vec![0, 1], 200.0, 6.9), orbit(vec![2], 0.5, 0.9)]);
        let a_wide = o[1].semimajor_au;
        evolve_system(&mut m, &mut o, 1.0, 0.0);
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
