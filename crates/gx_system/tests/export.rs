//! Generated systems export as orbits v1 records that the flight model loads (I5.6).

use gx_field::{System, SystemRecord};
use gx_system::export::region_pack;

#[test]
fn a_region_loads_in_gx_field() {
    let pack = region_pack(42, 25.0);
    let systems = pack["systems"].as_array().unwrap();
    assert!(systems.len() > 50, "{} systems within 25 ly", systems.len());
    assert_eq!(systems[0]["id"], "sol");
    let mut planets = 0;
    let mut notable = 0;
    for value in systems {
        let record: SystemRecord = serde_json::from_value(value.clone()).unwrap();
        let system = System::load(record).unwrap_or_else(|e| panic!("{}: {e:?}", value["id"]));
        let snapshot = system.snapshot(3.15e7);
        assert!(snapshot.positions.iter().all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite()));
        planets += value["planets"].as_array().unwrap().len();
        let about = &value["about"];
        assert!(about["summary"].is_string());
        if value["id"] != "sol" {
            assert!(about["interest"].is_number(), "interest for {}: {about}", value["id"]);
            notable += usize::from(about["interest"].as_f64().unwrap() >= 2.0);
        }
        for planet in value["planets"].as_array().unwrap() {
            assert!(planet["look"]["class"].is_string());
        }
    }
    assert!(planets > 100);
    eprintln!("{} systems, {planets} planets, {notable} notable", systems.len());
}
