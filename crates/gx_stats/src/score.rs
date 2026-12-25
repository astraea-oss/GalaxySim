//! Scorecard rows. Rows with a committed published target (`data/published_targets.json`) are judged
//! on its accepted range; the others compare Rust's value with Python's published Model 27 value.

use serde_json::{Value, json};

/// Per-seed measurements of one metric and how they combine into the published value.
#[derive(Clone, Debug)]
pub enum Estimate {
    /// Mean of per-seed values.
    Mean(Vec<f64>),
    /// Median of per-seed values.
    Median(Vec<f64>),
    /// A pooled ratio Σ numerator / Σ denominator over seeds.
    Ratio(Vec<(f64, f64)>),
    /// One value with a known standard error (0 for exact rules).
    Value(f64, f64),
    /// A pooled value with its delete-one-seed jackknife standard error over n seeds.
    Jackknife(f64, f64, usize),
}

/// Jackknife over seeds: `metric` computes the statistic from any subset of per-seed data.
pub fn jackknife<S>(seeds: &[S], metric: impl Fn(&[&S]) -> Option<f64>) -> Estimate {
    let all: Vec<&S> = seeds.iter().collect();
    let full = metric(&all).unwrap_or(f64::NAN);
    let n = seeds.len();
    let leave_out: Vec<f64> = (0..n)
        .filter_map(|skip| {
            let subset: Vec<&S> = seeds.iter().enumerate().filter(|(i, _)| *i != skip).map(|(_, s)| s).collect();
            metric(&subset)
        })
        .collect();
    let m = leave_out.iter().sum::<f64>() / leave_out.len() as f64;
    let variance = (n as f64 - 1.0) / n as f64 * leave_out.iter().map(|v| (v - m) * (v - m)).sum::<f64>();
    Estimate::Jackknife(full, variance.sqrt(), n)
}

/// The median, the mean of the middle two of an even number; NaN of none.
pub(crate) fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    if n == 0 { f64::NAN } else { 0.5 * (values[(n - 1) / 2] + values[n / 2]) }
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

fn sd(values: &[f64]) -> f64 {
    let m = mean(values);
    (values.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (values.len() as f64 - 1.0).max(1.0)).sqrt()
}

impl Estimate {
    /// (value, per-seed standard deviation scaled to one seed, number of seeds)
    pub fn summary(&self) -> (f64, f64, usize) {
        match self {
            Estimate::Mean(v) => (mean(v), sd(v), v.len()),
            Estimate::Median(v) => (median(v.clone()), 1.2533 * sd(v), v.len()),
            Estimate::Ratio(pairs) => {
                let num: f64 = pairs.iter().map(|p| p.0).sum();
                let den: f64 = pairs.iter().map(|p| p.1).sum();
                let ratio = num / den;
                // Linearised per-seed spread of the ratio, scaled to an average seed.
                let mean_den = den / pairs.len() as f64;
                let residuals: Vec<f64> = pairs.iter().map(|(n, d)| (n - ratio * d) / mean_den).collect();
                (ratio, sd(&residuals), pairs.len())
            }
            Estimate::Value(v, se) => (*v, *se, 1),
            Estimate::Jackknife(v, se, n) => (*v, se * (*n as f64).sqrt(), *n),
        }
    }
}

pub struct Row {
    pub key: String,
    pub label: String,
    pub estimate: Estimate,
    /// Seeds Python used for its published value (to estimate its own noise).
    pub python_seeds: usize,
    /// The later work this row waits for, if the model cannot meet it yet: the row is still measured
    /// and printed against its range, but does not fail the card.
    pub pending: Option<String>,
}

impl Row {
    pub fn new(key: &str, label: &str, estimate: Estimate, python_seeds: usize) -> Row {
        Row { key: key.into(), label: label.into(), estimate, python_seeds, pending: None }
    }

    /// Marks the row as waiting for later work (e.g. "#49 Local Bubble").
    pub fn pending(mut self, waiting_for: &str) -> Row {
        self.pending = Some(waiting_for.into());
        self
    }
}

/// Python's published value and accepted range for a scorecard key (latest version).
pub fn python_row(card: &Value, key: &str) -> Option<(f64, Option<(f64, f64)>)> {
    let row = card["rows"].as_array()?.iter().find(|row| row["key"] == key)?;
    let value = row["cells"].as_array()?.last()?["value"].as_f64()?;
    let accepted = row["accepted"].as_array().map(|a| (a[0].as_f64().unwrap(), a[1].as_f64().unwrap()));
    Some((value, accepted))
}

/// A published value (absent for consistency checks), its accepted range and its citation.
pub struct Target {
    pub value: Option<f64>,
    pub accepted: (f64, f64),
    pub citation: String,
}

/// The committed published target for a scorecard key, if it has one.
pub fn published_target(targets: &Value, key: &str) -> Option<Target> {
    let row = targets["rows"].as_array()?.iter().find(|row| row["key"] == key)?;
    let accepted = row["accepted"].as_array()?;
    Some(Target {
        value: row["value"].as_f64(),
        accepted: (accepted[0].as_f64()?, accepted[1].as_f64()?),
        citation: row["citation"].as_str()?.to_string(),
    })
}

/// Compare rows with their published targets, or else with Python's card; prints a table and
/// returns (JSON rows, all passed). A published-target row passes when it is inside its range.
pub fn compare(rows: &[Row], card: &Value, targets: &Value) -> (Vec<Value>, bool) {
    let mut all = true;
    let mut out = Vec::new();
    println!("{:<42} {:>12} {:>12} {:>10} {:>7}  result", "metric", "python", "rust", "diff/se", "range");
    for row in rows {
        let (value, spread, n) = row.estimate.summary();
        if let Some(target) = published_target(targets, &row.key) {
            let (lo, hi) = target.accepted;
            let inside = lo <= value && value <= hi;
            all &= inside || row.pending.is_some();
            let result = match (&row.pending, inside) {
                (Some(waiting), _) => format!("pending ({waiting})"),
                (None, true) => "pass".to_string(),
                (None, false) => "OUTSIDE".to_string(),
            };
            println!(
                "{:<42} {:>12} {:>12.4} {:>10} {:>7}  {}",
                row.key,
                target.value.map_or("-".to_string(), |v| format!("{v:.4}")),
                value,
                "",
                if inside { "inside" } else { "outside" },
                result
            );
            let mut entry = json!({
                "key": row.key, "label": row.label, "published": target.value, "rust": value, "standard_error": spread / (n as f64).sqrt(),
                "accepted": [lo, hi], "inside": inside, "citation": target.citation, "rust_seeds": n,
            });
            if let Some(waiting) = &row.pending {
                entry["pending"] = json!(waiting);
            }
            out.push(entry);
            continue;
        }
        let Some((python, accepted)) = python_row(card, &row.key) else {
            println!("{:<42} {:>12} {:>12.4} (no published value)", row.key, "-", value);
            continue;
        };
        let se = match row.estimate {
            Estimate::Value(_, se) => se,
            _ => spread * (1.0 / n as f64 + 1.0 / row.python_seeds.max(1) as f64).sqrt(),
        };
        let tolerance = (3.0 * se).max(0.02 * python.abs());
        let difference = value - python;
        let matched = difference.abs() <= tolerance;
        all &= matched;
        let inside = accepted.map(|(lo, hi)| lo <= value && value <= hi);
        println!(
            "{:<42} {:>12.4} {:>12.4} {:>10.2} {:>7}  {}",
            row.key,
            python,
            value,
            if se > 0.0 { difference / se } else { 0.0 },
            match inside {
                Some(true) => "inside",
                Some(false) => "outside",
                None => "-",
            },
            if matched { "match" } else { "DIFFERS" }
        );
        out.push(json!({
            "key": row.key, "label": row.label, "python": python, "rust": value, "standard_error": se,
            "tolerance": tolerance, "matched": matched, "accepted": accepted.map(|(a, b)| [a, b]), "inside": inside,
            "rust_seeds": n,
        }));
    }
    (out, all)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn targets() -> Value {
        json!({"rows": [{"key": "bar_angle", "label": "Bar angle", "value": 27.0, "accepted": [20.0, 33.0], "citation": "Hunt & Vasiliev 2025"}]})
    }

    fn bar_angle(degrees: f64) -> Row {
        Row::new("bar_angle", "Bar angle", Estimate::Value(degrees, 0.0), 1)
    }

    #[test]
    fn a_row_inside_its_published_range_passes() {
        let (out, all) = compare(&[bar_angle(28.0)], &json!({"rows": []}), &targets());
        assert!(all);
        assert_eq!(out[0]["inside"], true);
        assert_eq!(out[0]["published"], 27.0);
        assert_eq!(out[0]["citation"], "Hunt & Vasiliev 2025");
    }

    #[test]
    fn a_row_outside_its_published_range_fails_even_near_the_value() {
        let (out, all) = compare(&[bar_angle(33.5)], &json!({"rows": []}), &targets());
        assert!(!all);
        assert_eq!(out[0]["inside"], false);
    }

    #[test]
    fn a_consistency_check_needs_only_a_range() {
        let targets = json!({"rows": [{"key": "ratio", "label": "Ratio", "value": null, "accepted": [1.0, 2.0], "citation": "Wegg 2015"}]});
        let (out, all) = compare(&[Row::new("ratio", "Ratio", Estimate::Value(1.26, 0.0), 1)], &json!({"rows": []}), &targets);
        assert!(all);
        assert_eq!(out[0]["published"], Value::Null);
    }

    #[test]
    fn a_pending_row_is_measured_and_reported_but_does_not_fail_the_card() {
        let row = bar_angle(40.0).pending("#49 Local Bubble");
        let (out, all) = compare(&[row], &json!({"rows": []}), &targets());
        assert!(all);
        assert_eq!(out[0]["rust"], 40.0);
        assert_eq!(out[0]["inside"], false);
        assert_eq!(out[0]["pending"], "#49 Local Bubble");
    }

    #[test]
    fn rows_without_a_published_target_still_compare_with_python() {
        let card = json!({"rows": [{"key": "tail_decline", "cells": [{"value": 0.5}], "accepted": [0.4, 0.6]}]});
        let (out, all) = compare(&[Row::new("tail_decline", "Tail", Estimate::Value(0.5, 0.0), 1)], &card, &json!({"rows": []}));
        assert!(all);
        assert_eq!(out[0]["python"], 0.5);
    }
}
