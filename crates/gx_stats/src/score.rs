//! Scorecard rows: Rust's value against Python's published Model 27 value.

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
            Estimate::Median(v) => {
                let mut s = v.clone();
                s.sort_by(f64::total_cmp);
                let n = s.len();
                let median = if n % 2 == 1 { s[n / 2] } else { 0.5 * (s[n / 2 - 1] + s[n / 2]) };
                (median, 1.2533 * sd(v), n)
            }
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
}

impl Row {
    pub fn new(key: &str, label: &str, estimate: Estimate, python_seeds: usize) -> Row {
        Row { key: key.into(), label: label.into(), estimate, python_seeds }
    }
}

/// Python's published value and accepted range for a scorecard key (latest version).
pub fn python_row(card: &Value, key: &str) -> Option<(f64, Option<(f64, f64)>)> {
    let row = card["rows"].as_array()?.iter().find(|row| row["key"] == key)?;
    let value = row["cells"].as_array()?.last()?["value"].as_f64()?;
    let accepted = row["accepted"].as_array().map(|a| (a[0].as_f64().unwrap(), a[1].as_f64().unwrap()));
    Some((value, accepted))
}

/// Compare rows with the published card; prints a table and returns (JSON rows, all matched).
pub fn compare(rows: &[Row], card: &Value) -> (Vec<Value>, bool) {
    let mut all = true;
    let mut out = Vec::new();
    println!("{:<42} {:>12} {:>12} {:>10} {:>7}  result", "metric", "python", "rust", "diff/se", "range");
    for row in rows {
        let (value, spread, n) = row.estimate.summary();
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
