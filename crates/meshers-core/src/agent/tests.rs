use super::*;

fn input() -> Bundle {
    serde_json::from_value(json!({"version":1,"revision":0,"length_unit":"mm",
        "points":[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]],
        "cells":[[0,1,2,3],[1,0,2,4]],"cell_ids":[31,10]}))
    .unwrap()
}

#[test]
fn reference_selection_and_coverage() {
    let mut mesh = input();
    mesh.fields.insert(
        "indicator".into(),
        Field {
            unit: "1".into(),
            values: vec![Some(0.9), None],
        },
    );
    let mut s = Session::new(mesh).unwrap();
    let local = s
        .call(
            0,
            r#"{"op":"evaluate","metric":{"field":"indicator"},"region":{"ids":[31],"rings":1}}"#,
        )
        .unwrap();
    let full = s
        .call(0, r#"{"op":"evaluate","metric":{"field":"indicator"}}"#)
        .unwrap();
    assert_eq!(local, full);
    assert!(full.contains("\"covered\":1"));
    assert!(
        s.call(0, r#"{"op":"inspect","region":{"ids":[0]}}"#)
            .is_err()
    );
    assert!(
        s.call(0, r#"{"op":"inspect","region":{"unknown":true}}"#)
            .is_err()
    );
}

#[test]
fn rejects_broken_connectivity() {
    let mut bad = input();
    bad.cells[0].swap(1, 2);
    assert!(Session::new(bad).is_err());
    let mut bad = input();
    bad.cells[1] = bad.cells[0];
    assert!(Session::new(bad).is_err());
}
