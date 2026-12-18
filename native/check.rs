//! Independent numerical check over the tabular projection exported by Python.
use std::io::{self, BufRead};

const WIDTH: usize = 5;
fn parse(line: &str) -> Result<Vec<f64>, String> {
    let values = line
        .split('\t')
        .map(|s| s.parse::<f64>().map_err(|_| format!("invalid number: {s}")))
        .collect::<Result<Vec<_>, _>>()?;
    if values.len() != WIDTH || !values.iter().all(|v| v.is_finite()) {
        return Err(format!("expected {WIDTH} finite numbers per row"));
    }
    Ok(values)
}

fn calculate(rows: &[Vec<f64>]) -> Result<Vec<(&'static str, f64)>, String> {
    if rows.is_empty() {
        return Err("no bounds".into());
    }
    let (mut sum, mut worst) = (0., 0.0_f64);
    for x in rows {
        let lo = if x[3] == 1. { x[1] } else { f64::NEG_INFINITY };
        let hi = if x[4] == 1. { x[2] } else { f64::INFINITY };
        if lo > hi || (lo.is_infinite() && hi.is_infinite()) {
            return Err("invalid interval".into());
        }
        let gap = (x[0] - x[0].clamp(lo, hi)).abs();
        sum += gap;
        worst = worst.max(gap);
    }
    Ok(vec![
        ("interval_mae", sum / rows.len() as f64),
        ("worst_gap", worst),
    ])
}

fn main() -> Result<(), String> {
    let mut rows = Vec::new();
    for (i, line) in io::stdin().lock().lines().enumerate() {
        let line = line.map_err(|e| e.to_string())?;
        rows.push(parse(&line).map_err(|e| format!("line {}: {e}", i + 1))?);
    }
    let metrics = calculate(&rows)?;
    for (key, value) in metrics {
        if !value.is_finite() {
            return Err(format!("non-finite output for {key}"));
        }
        println!("{key}\t{value:.17e}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn invalid_width() {
        assert!(parse("").is_err());
        assert!(parse(&vec!["0"; WIDTH + 1].join("\t")).is_err())
    }
    #[test]
    fn rejects_nonfinite() {
        assert!(parse(&vec!["NaN"; WIDTH].join("\t")).is_err())
    }
    #[test]
    fn analytic_case() {
        assert_eq!(calculate(&[vec![3., 0., 2., 0., 1.]]).unwrap()[0].1, 1.);
    }
}
