/*! The standalone singer and the registry's wind build use this
same typed reader for VocalWind acoustic records. */
fn literal(path: &str, value: &serde_json::Value) -> String {
    let mut literal = value
        .as_number()
        .unwrap_or_else(|| panic!("acoustics/tract.json {path}: its value a number"))
        .to_string();
    if !literal.contains(['.', 'e', 'E']) {
        literal.push_str(".0");
    }
    literal
}
pub fn constants(path: &str, v: &serde_json::Value, out: &mut String) {
    let Some(map) = v.as_object() else { return };
    if let Some(name) = map.get("rust").and_then(|n| n.as_str()) {
        let unit = map.get("unit").and_then(|u| u.as_str()).unwrap_or("");
        let (kind, literal) = match (
            map.get("value"),
            map.get("values"),
            map.get("type").and_then(|t| t.as_str()),
        ) {
            (Some(value), None, Some("usize")) => (
                "usize".to_string(),
                value
                    .as_u64()
                    .unwrap_or_else(|| {
                        panic!("acoustics/tract.json {path}: its value a whole number")
                    })
                    .to_string(),
            ),
            (Some(value), None, Some("i32")) => (
                "i32".to_string(),
                value
                    .as_i64()
                    .unwrap_or_else(|| {
                        panic!("acoustics/tract.json {path}: its value a whole number")
                    })
                    .to_string(),
            ),
            (Some(value), None, None) => ("f64".to_string(), literal(path, value)),
            (None, Some(values), None) => {
                let values = values
                    .as_array()
                    .unwrap_or_else(|| panic!("acoustics/tract.json {path}: its values an array"));
                (
                    format!("[f64; {}]", values.len()),
                    format!(
                        "[{}]",
                        values
                            .iter()
                            .map(|v| literal(path, v))
                            .collect::<Vec<_>>()
                            .join(", ")
                    ),
                )
            }
            _ => panic!(
                "acoustics/tract.json {path}: a value (a usize where its type says so) or values"
            ),
        };
        out.push_str(&format!(
            "/// acoustics/tract.json, {path} ({unit})\npub const {name}: {kind} = {literal};\n"
        ));
        return;
    }
    for (k, child) in map {
        constants(&format!("{path}.{k}"), child, out);
    }
}
