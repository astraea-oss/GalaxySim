use gx_galaxy::{model::SUN, neighbourhood};
fn main() {
    let mut rows = vec![];
    for seed in 42..242u64 {
        let b = neighbourhood(seed, 25.0, SUN);
        rows.push([b.len(), b.iter().filter(|x| x.group_id.is_none()).count(), b.iter().filter(|x| x.component == 0).count(),
            b.iter().filter(|x| x.population == 0).count(), b.iter().filter(|x| x.population == 1).count(), b.iter().filter(|x| x.population == 2).count()]);
    }
    for (i, name) in ["objects", "field", "systems", "thin", "thick", "halo"].iter().enumerate() {
        let v: Vec<f64> = rows.iter().map(|r| r[i] as f64).collect();
        let n = v.len() as f64;
        let m = v.iter().sum::<f64>() / n;
        let sd = (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
        println!("{name} {m:.1} {:.1}", sd / n.sqrt());
    }
}
