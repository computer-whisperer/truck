//! Closed B-splines written with an unclamped knot vector, as Onshape exports
//! the rim and the wall of a hole through a freeform surface.

use itertools::Itertools;
use ruststep::tables::*;
use truck_meshalgo::prelude::*;
use truck_stepio::r#in::{step_geometry::*, *};

/// Sides of the control polygon: the curve is defined on `[0, N]`.
const N: usize = 8;

/// Control points of a closed cubic, the first three repeated at the end.
/// Off the origin, which is where an unclamped curve goes outside its span.
fn control_points(z: f64) -> Vec<Point3> {
    (0..N + 3)
        .map(|i| {
            let angle = std::f64::consts::TAU * (i % N) as f64 / N as f64;
            let r = 3.0 + (i % 2) as f64;
            Point3::new(100.0 + r * f64::cos(angle), 50.0 + r * f64::sin(angle), z)
        })
        .collect()
}

/// The closed cubic at `t`, from the uniform cubic blending functions.
fn rim(t: f64, z: f64) -> Point3 {
    let t = t.rem_euclid(N as f64);
    let (i, f) = (t.floor() as usize, t.fract());
    let weights = [
        (1.0 - f).powi(3),
        3.0 * f.powi(3) - 6.0 * f * f + 4.0,
        -3.0 * f.powi(3) + 3.0 * f * f + 3.0 * f + 1.0,
        f.powi(3),
    ];
    let points = control_points(z);
    Point3::from_vec((0..4).fold(Vector3::zero(), |sum, k| {
        sum + points[i + k].to_vec() * weights[k] / 6.0
    }))
}

/// The length of the rim from `a` forward to `b`.
fn rim_length(a: f64, b: f64) -> f64 {
    const DIVISION: usize = 4000;
    (0..=DIVISION)
        .map(|i| rim(a + (b - a) * i as f64 / DIVISION as f64, 0.0))
        .tuple_windows()
        .map(|(p, q)| p.distance(q))
        .sum()
}

fn point(id: usize, p: Point3) -> String {
    format!(
        "#{id} = CARTESIAN_POINT('', ({:?}, {:?}, {:?}));\n",
        p.x, p.y, p.z
    )
}

/// `(1, 1, ...), (-3., -2., ...)`: every knot simple, so neither end clamped.
fn unclamped_knots() -> String {
    let knots = (0..N + 7).map(|i| format!("{:?}", i as f64 - 3.0));
    format!(
        "({}), ({})",
        vec!["1"; N + 7].join(", "),
        knots.format(", ")
    )
}

/// The rim at height `z` as entity `#id`, its control points after it.
fn rim_step(id: usize, z: f64) -> String {
    let ids = (0..N + 3).map(|i| format!("#{}", id + 1 + i)).format(", ");
    let knots = unclamped_knots();
    let mut step = format!(
        "#{id} = B_SPLINE_CURVE_WITH_KNOTS('', 3, ({ids}), .UNSPECIFIED., .T., .F., {knots}, .UNSPECIFIED.);\n"
    );
    (0..N + 3)
        .zip(control_points(z))
        .for_each(|(i, p)| step += &point(id + 1 + i, p));
    step
}

/// The edge of the rim from `a` forward to `b`, or the same arc run backward.
fn edge_curve(a: f64, b: f64, same_sense: bool) -> Curve3D {
    let (start, end, sense) = match same_sense {
        true => (a, b, ".T."),
        false => (b, a, ".F."),
    };
    let end_id = if a == b { 10 } else { 12 };
    let step = format!(
        "DATA;\n#1 = EDGE_CURVE('', #10, #{end_id}, #100, {sense});
#10 = VERTEX_POINT('', #11);\n{}#12 = VERTEX_POINT('', #13);\n{}{}ENDSEC;",
        point(11, rim(start, 0.0)),
        point(13, rim(end, 0.0)),
        rim_step(100, 0.0),
    );
    let data: ruststep::ast::DataSection = step.parse().unwrap();
    let table = Table::from_data_section(&data);
    let edge: EdgeCurve = EntityTable::<EdgeCurveHolder>::get_owned(&table, 1).unwrap();
    edge.parse_curve3d().unwrap()
}

#[test]
fn edge_on_an_unclamped_closed_curve() {
    let whole = N as f64;
    // (start, end, forward length in parameter)
    let cases = [
        (0.0, 0.0, whole),         // one vertex, on the seam
        (2.6, 2.6, whole),         // one vertex, off it
        (1.2, 4.7, 3.5),           // an arc
        (6.5, 1.25, whole - 5.25), // an arc over the seam
    ];
    for ((a, b, span), same_sense) in cases.into_iter().cartesian_product([true, false]) {
        let curve = edge_curve(a, b, same_sense);
        let (t0, t1) = curve.range_tuple();
        let (start, end) = if same_sense { (a, b) } else { (b, a) };
        assert_near!(curve.subs(t0), rim(start, 0.0));
        assert_near!(curve.subs(t1), rim(end, 0.0));
        let length: f64 = (0..=4000)
            .map(|i| curve.subs(t0 + (t1 - t0) * i as f64 / 4000.0))
            .tuple_windows()
            .map(|(p, q)| p.distance(q))
            .sum();
        let answer = rim_length(a, a + span);
        assert!(
            (length - answer).abs() < 1.0e-3 * answer,
            "{a} to {b}, same_sense {same_sense}: length {length}, not {answer}"
        );
    }
}

/// The wall between two rims: one face on a surface closed in u and unclamped
/// there, bounded by two one-vertex loops at `a` (below) and `b` (above).
fn tube(a: f64, b: f64, height: f64) -> String {
    let rows = (0..N + 3)
        .map(|i| format!("(#{}, #{})", 101 + i, 201 + i))
        .format(", ");
    let knots = unclamped_knots();
    let (u_multi, u_knots) = knots.split_once("), ").unwrap();
    format!(
        "DATA;
#1 = OPEN_SHELL('', (#2));
#2 = ADVANCED_FACE('', (#3, #4), #5, .T.);
#3 = FACE_OUTER_BOUND('', #6, .T.);
#4 = FACE_BOUND('', #7, .T.);
#5 = B_SPLINE_SURFACE_WITH_KNOTS('', 3, 1, ({rows}), .UNSPECIFIED., .T., .F., .F., \
            {u_multi}), (2, 2), {u_knots}, (0., 1.), .UNSPECIFIED.);
#6 = EDGE_LOOP('', (#8));
#7 = EDGE_LOOP('', (#9));
#8 = ORIENTED_EDGE('', *, *, #20, .T.);
#9 = ORIENTED_EDGE('', *, *, #21, .F.);
#20 = EDGE_CURVE('', #22, #22, #100, .T.);
#21 = EDGE_CURVE('', #24, #24, #200, .T.);
#22 = VERTEX_POINT('', #23);\n{}#24 = VERTEX_POINT('', #25);\n{}{}{}ENDSEC;",
        point(23, rim(a, 0.0)),
        point(25, rim(b, height)),
        rim_step(100, 0.0),
        rim_step(200, height),
    )
}

#[test]
fn face_around_an_unclamped_closed_surface() {
    let height = 2.0;
    let answer = rim_length(0.0, N as f64) * height;
    let starts = [0.0, 0.3, 2.6, 4.0, 7.9];
    for (a, b) in starts.into_iter().cartesian_product(starts) {
        let data: ruststep::ast::DataSection = tube(a, b, height).parse().unwrap();
        let table = Table::from_data_section(&data);
        let shell = table.shell.values().next().unwrap();
        let shell = table.to_compressed_shell(shell).unwrap();
        for (name, meshed) in [
            ("triangulation", shell.triangulation(0.01)),
            ("robust_triangulation", shell.robust_triangulation(0.01)),
        ] {
            let poly = meshed.faces[0]
                .surface
                .as_ref()
                .unwrap_or_else(|| panic!("{name}, from {a} and {b}: the face was not meshed"));
            let points = poly.positions();
            let area: f64 = poly
                .faces()
                .triangle_iter()
                .map(|t| t.map(|v| points[v.pos]))
                .map(|[p, q, r]| (q - p).cross(r - p).magnitude() / 2.0)
                .sum();
            assert!(
                (area - answer).abs() < 0.01 * answer,
                "{name}, from {a} and {b}: area {area}, not {answer}"
            );
        }
    }
}
