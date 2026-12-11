//! Cross-language golden vectors written by the retired Python prototype (frozen since I5.8).

use gx_core::{CELL_PC, PyValue, SECTOR_PC, Stream, cell_of, sector_of, stream_key};
use serde_json::Value;

fn golden() -> Value {
    serde_json::from_str(include_str!("golden.json")).expect("golden.json parses")
}

fn py_value(value: &Value) -> PyValue {
    if let Some(items) = value.get("tuple") {
        PyValue::Tuple(items.as_array().unwrap().iter().map(py_value).collect())
    } else if let Some(text) = value.get("str") {
        PyValue::Str(text.as_str().unwrap().to_owned())
    } else {
        PyValue::Int(value["int"].as_i64().unwrap())
    }
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

#[test]
fn python_stream_keys_match() {
    let data = golden();
    for case in data["keys"].as_array().unwrap() {
        let seed = case["seed"].as_u64().unwrap();
        let key = stream_key(seed, &py_value(&case["value"]), case["person"].as_str().unwrap().as_bytes());
        assert_eq!(hex(&key), case["hex"].as_str().unwrap(), "{}", case["source"]);
    }
}

#[test]
fn counter_stream_matches() {
    let data = golden();
    let key_hex = data["stream"]["key"].as_str().unwrap();
    let key: Vec<u8> = (0..16).map(|i| u8::from_str_radix(&key_hex[2 * i..2 * i + 2], 16).unwrap()).collect();
    let mut stream = Stream::new(key.try_into().unwrap());
    for expected in data["stream"]["values"].as_array().unwrap() {
        assert_eq!(stream.next_u64().to_string(), expected.as_str().unwrap());
    }
}

#[test]
fn cells_and_sectors_match() {
    let data = golden();
    assert_eq!(data["cell_pc"].as_f64().unwrap(), CELL_PC);
    assert_eq!(data["sector_pc"].as_f64().unwrap(), SECTOR_PC);
    for case in data["cells"].as_array().unwrap() {
        let pc: Vec<f64> = case["pc"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        let point = [pc[0], pc[1], pc[2]];
        let cell: Vec<i64> = case["cell"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
        let sector: Vec<i64> = case["sector"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
        assert_eq!(cell_of(point).to_vec(), cell, "{pc:?}");
        assert_eq!(sector_of(point).to_vec(), sector, "{pc:?}");
    }
}
