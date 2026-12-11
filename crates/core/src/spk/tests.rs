//! Tests against small synthetic kernels built in memory, so they run without
//! downloading a real kernel. Tests against real JPL kernels live in the
//! Python test suite (compared with `jplephem`).

use super::{Segment, Spk, SpkError};

const FTP: &[u8] = b"FTPSTR:\r:\n:\r\n:\r\x00:\x81:\x10\xce:ENDFTP";

#[derive(Clone, Copy)]
enum Order {
    Little,
    Big,
}

struct SegSpec {
    target: i32,
    center: i32,
    data_type: i32,
    start_et: f64,
    end_et: f64,
    init: f64,
    interval: f64,
    /// Each record: MID, RADIUS, then coefficients.
    records: Vec<Vec<f64>>,
}

fn put_f64(buf: &mut [u8], off: usize, x: f64, o: Order) {
    let b = match o {
        Order::Little => x.to_le_bytes(),
        Order::Big => x.to_be_bytes(),
    };
    buf[off..off + 8].copy_from_slice(&b);
}

fn put_i32(buf: &mut [u8], off: usize, x: i32, o: Order) {
    let b = match o {
        Order::Little => x.to_le_bytes(),
        Order::Big => x.to_be_bytes(),
    };
    buf[off..off + 4].copy_from_slice(&b);
}

/// Builds an SPK: file record, then a summary and a name record for each 25
/// segments, then the data.
fn build(segs: &[SegSpec], o: Order) -> Vec<u8> {
    let summary_records = segs.len().div_ceil(25).max(1);
    let mut buf = vec![0u8; (1 + 2 * summary_records) * 1024];
    buf[0..8].copy_from_slice(b"DAF/SPK ");
    put_i32(&mut buf, 8, 2, o);
    put_i32(&mut buf, 12, 6, o);
    buf[16..76].fill(b' ');
    put_i32(&mut buf, 76, 2, o);
    put_i32(&mut buf, 80, i32::try_from(2 * summary_records).unwrap(), o);
    buf[88..96].copy_from_slice(match o {
        Order::Little => b"LTL-IEEE",
        Order::Big => b"BIG-IEEE",
    });
    buf[699..699 + FTP.len()].copy_from_slice(FTP);

    for r in 0..summary_records {
        let summary = (1 + 2 * r) * 1024;
        let next = if r + 1 < summary_records {
            2 * r + 4
        } else {
            0
        };
        let prev = if r == 0 { 0 } else { 2 * r };
        let count = (segs.len() - 25 * r).min(25);
        #[allow(clippy::cast_precision_loss)]
        {
            put_f64(&mut buf, summary, next as f64, o);
            put_f64(&mut buf, summary + 8, prev as f64, o);
            put_f64(&mut buf, summary + 16, count as f64, o);
        }
    }

    for (n, seg) in segs.iter().enumerate() {
        let (r, i) = (n / 25, n % 25);
        let summary = (1 + 2 * r) * 1024;
        let names = summary + 1024;
        let start_addr = buf.len() / 8 + 1;
        for rec in &seg.records {
            for &x in rec {
                let off = buf.len();
                buf.extend_from_slice(&[0u8; 8]);
                put_f64(&mut buf, off, x, o);
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let dir = [
            seg.init,
            seg.interval,
            seg.records[0].len() as f64,
            seg.records.len() as f64,
        ];
        for x in dir {
            let off = buf.len();
            buf.extend_from_slice(&[0u8; 8]);
            put_f64(&mut buf, off, x, o);
        }
        let end_addr = buf.len() / 8;

        let off = summary + 24 + i * 40;
        put_f64(&mut buf, off, seg.start_et, o);
        put_f64(&mut buf, off + 8, seg.end_et, o);
        let ints = [
            seg.target,
            seg.center,
            1,
            seg.data_type,
            i32::try_from(start_addr).unwrap(),
            i32::try_from(end_addr).unwrap(),
        ];
        for (j, v) in ints.into_iter().enumerate() {
            put_i32(&mut buf, off + 16 + 4 * j, v, o);
        }
        let name = format!("SEG{n}");
        buf[names + i * 40..names + (i + 1) * 40].fill(b' ');
        buf[names + i * 40..names + i * 40 + name.len()].copy_from_slice(name.as_bytes());
    }
    // Pad to whole records.
    let padded = buf.len().div_ceil(1024) * 1024;
    buf.resize(padded, 0);
    buf
}

/// One type 2 record over [0, 200] s: x = 1 + 2 T1 + 3 T2, y = -T1, z = 5.
fn type2_record(mid: f64, radius: f64) -> Vec<f64> {
    vec![mid, radius, 1.0, 2.0, 3.0, 0.0, -1.0, 0.0, 5.0, 0.0, 0.0]
}

fn simple(o: Order) -> Spk {
    let seg = SegSpec {
        target: 301,
        center: 3,
        data_type: 2,
        start_et: 0.0,
        end_et: 200.0,
        init: 0.0,
        interval: 200.0,
        records: vec![type2_record(100.0, 100.0)],
    };
    Spk::from_bytes(build(&[seg], o)).unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * (1.0 + b.abs())
}

#[test]
fn reads_segment_metadata() {
    let spk = simple(Order::Little);
    let segs = spk.segments();
    assert_eq!(segs.len(), 1);
    let s = &segs[0];
    assert_eq!(s.name(), "SEG0");
    assert_eq!(
        (s.target(), s.center(), s.frame(), s.data_type()),
        (301, 3, 1, 2)
    );
    assert!(close(s.start_et(), 0.0) && close(s.end_et(), 200.0));
    assert!(s.is_supported());
}

#[test]
fn evaluates_type2_position_and_velocity() {
    for order in [Order::Little, Order::Big] {
        let spk = simple(order);
        let et = 150.0;
        let s: f64 = (et - 100.0) / 100.0;
        let st = spk.state(301, 3, et).unwrap();
        // x = 1 + 2s + 3(2s^2 - 1);  dx/ds = 2 + 12s
        assert!(close(
            st.position[0],
            1.0 + 2.0 * s + 3.0 * (2.0 * s * s - 1.0)
        ));
        assert!(close(st.position[1], -s));
        assert!(close(st.position[2], 5.0));
        assert!(close(st.velocity[0], (2.0 + 12.0 * s) / 100.0));
        assert!(close(st.velocity[1], -1.0 / 100.0));
        assert!(close(st.velocity[2], 0.0));
    }
}

#[test]
fn selects_record_and_handles_segment_end() {
    let mut second = type2_record(300.0, 100.0);
    second[2] = 10.0; // x offset differs in the second record
    let seg = SegSpec {
        target: 10,
        center: 0,
        data_type: 2,
        start_et: 0.0,
        end_et: 400.0,
        init: 0.0,
        interval: 200.0,
        records: vec![type2_record(100.0, 100.0), second],
    };
    let spk = Spk::from_bytes(build(&[seg], Order::Little)).unwrap();
    // Start of the second interval uses the second record (s = -1).
    let at = |et| spk.state(10, 0, et).unwrap().position[0];
    assert!(close(at(200.0), 10.0 - 2.0 + 3.0));
    // Segment end uses the last record (s = +1).
    assert!(close(at(400.0), 10.0 + 2.0 + 3.0));
    // Start of the segment uses the first record (s = -1).
    assert!(close(at(0.0), 1.0 - 2.0 + 3.0));
}

#[test]
fn type3_velocity_comes_from_its_own_coefficients() {
    // Two coefficients per component; six components.
    let rec = vec![
        100.0, 100.0, // mid, radius
        1.0, 2.0, // x
        3.0, 4.0, // y
        5.0, 6.0, // z
        0.5, 0.0, // vx
        0.25, 0.0, // vy
        0.125, 0.0, // vz
    ];
    let seg = SegSpec {
        target: 1,
        center: 0,
        data_type: 3,
        start_et: 0.0,
        end_et: 200.0,
        init: 0.0,
        interval: 200.0,
        records: vec![rec],
    };
    let spk = Spk::from_bytes(build(&[seg], Order::Little)).unwrap();
    let st = spk.state(1, 0, 150.0).unwrap();
    assert!(close(st.position[0], 1.0 + 2.0 * 0.5));
    assert_eq!(st.velocity, [0.5, 0.25, 0.125]);
}

#[test]
fn later_segment_takes_precedence() {
    let mut other = type2_record(100.0, 100.0);
    other[2] = 42.0;
    let mk = |rec: Vec<f64>| SegSpec {
        target: 5,
        center: 0,
        data_type: 2,
        start_et: 0.0,
        end_et: 200.0,
        init: 0.0,
        interval: 200.0,
        records: vec![rec],
    };
    let spk = Spk::from_bytes(build(
        &[mk(type2_record(100.0, 100.0)), mk(other)],
        Order::Little,
    ))
    .unwrap();
    // At s = 0: x = c0 - c2 = 42 - 3.
    assert!(close(spk.state(5, 0, 100.0).unwrap().position[0], 39.0));
}

#[test]
fn reports_missing_pair_and_out_of_range() {
    let spk = simple(Order::Little);
    assert_eq!(
        spk.state(499, 0, 10.0),
        Err(SpkError::NoSegment {
            target: 499,
            center: 0
        })
    );
    assert!(matches!(
        spk.state(301, 3, 200.5),
        Err(SpkError::OutOfRange { .. })
    ));
    assert!(matches!(
        spk.state(301, 3, -1.0),
        Err(SpkError::OutOfRange { .. })
    ));
}

#[test]
fn rejects_invalid_files() {
    let good = build(
        &[SegSpec {
            target: 301,
            center: 3,
            data_type: 2,
            start_et: 0.0,
            end_et: 200.0,
            init: 0.0,
            interval: 200.0,
            records: vec![type2_record(100.0, 100.0)],
        }],
        Order::Little,
    );
    let is_format = |b: Vec<u8>| matches!(Spk::from_bytes(b), Err(SpkError::Format(_)));

    assert!(is_format(vec![0u8; 100]), "too short");

    let mut not_daf = good.clone();
    not_daf[0..4].copy_from_slice(b"XXXX");
    assert!(is_format(not_daf), "bad identification word");

    let mut ftp = good.clone();
    ftp[699 + 8] = b'X';
    assert!(is_format(ftp), "damaged FTP string");

    let mut fmt = good.clone();
    fmt[88..96].copy_from_slice(b"VAX-GFLT");
    assert!(is_format(fmt), "unsupported binary format");

    let truncated = good[..3 * 1024].to_vec();
    assert!(is_format(truncated), "data beyond end of file");
}

#[test]
fn open_reports_io_errors() {
    assert!(matches!(
        Spk::open("/nonexistent/ephetron/kernel.bsp"),
        Err(SpkError::Io(_))
    ));
}

// ---- Subsets ----

/// Three records of 100 s each from `init`, with distinct coefficients.
fn three_records(target: i32, center: i32, init: f64, scale: f64) -> SegSpec {
    let records = (0..3)
        .map(|k| {
            let k = f64::from(k);
            let mid = init + 50.0 + 100.0 * k;
            vec![
                mid,
                50.0,
                scale * (1.0 + k),
                0.5,
                0.25,
                -scale * k,
                1.5,
                0.0,
                scale + k,
                0.0,
                -0.5,
            ]
        })
        .collect();
    SegSpec {
        target,
        center,
        data_type: 2,
        start_et: init,
        end_et: init + 300.0,
        init,
        interval: 100.0,
        records,
    }
}

fn system() -> Vec<SegSpec> {
    vec![
        three_records(10, 0, 0.0, 1.0),
        three_records(3, 0, 0.0, 2.0),
        three_records(301, 3, 0.0, 3.0),
        three_records(399, 3, 0.0, 4.0),
    ]
}

fn same_states(a: &Spk, b: &Spk, target: i32, center: i32, from: f64, to: f64) {
    for i in 0..=400 {
        let et = from + (to - from) * f64::from(i) / 400.0;
        assert_eq!(
            a.state(target, center, et),
            b.state(target, center, et),
            "{target} at {et}"
        );
    }
    // Record boundaries inside the span.
    for et in [100.0, 200.0] {
        if from <= et && et <= to {
            assert_eq!(a.state(target, center, et), b.state(target, center, et));
        }
    }
}

#[test]
fn subset_keeps_the_chain_and_the_span() {
    for order in [Order::Little, Order::Big] {
        let full = Spk::from_bytes(build(&system(), order)).unwrap();
        let bytes = full.subset(Some(&[301]), 120.0, 260.0).unwrap();
        let sub = Spk::from_bytes(bytes).unwrap();
        let pairs: Vec<_> = sub
            .segments()
            .iter()
            .map(|s| (s.target(), s.center(), s.start_et(), s.end_et()))
            .collect();
        assert_eq!(pairs, [(3, 0, 120.0, 260.0), (301, 3, 120.0, 260.0)]);
        for (t, c) in [(3, 0), (301, 3)] {
            same_states(&full, &sub, t, c, 120.0, 260.0);
        }
        assert!(matches!(
            sub.state(301, 3, 119.0),
            Err(SpkError::OutOfRange { .. })
        ));
        assert!(matches!(
            sub.state(10, 0, 150.0),
            Err(SpkError::NoSegment { .. })
        ));
        // Only the two records overlapping 120..260 are kept.
        assert_eq!(sub.segments()[1].layout.unwrap().records, 2);
        assert_eq!(sub.segments()[1].layout.unwrap().init, 100.0);
    }
}

#[test]
fn subset_of_everything_is_equivalent() {
    let full = Spk::from_bytes(build(&system(), Order::Little)).unwrap();
    let sub =
        Spk::from_bytes(full.subset(None, f64::NEG_INFINITY, f64::INFINITY).unwrap()).unwrap();
    assert_eq!(sub.segments().len(), 4);
    for s in full.segments() {
        same_states(&full, &sub, s.target(), s.center(), 0.0, 300.0);
    }
    // Ends of a span that fall on record boundaries.
    let edge = Spk::from_bytes(full.subset(None, 100.0, 200.0).unwrap()).unwrap();
    for s in full.segments() {
        same_states(&full, &edge, s.target(), s.center(), 100.0, 200.0);
    }
}

#[test]
fn subset_comments_name_the_subset_and_keep_the_original() {
    let full = Spk::from_bytes(build(&system(), Order::Little)).unwrap();
    let once = Spk::from_bytes(full.subset(Some(&[399]), 0.0, 150.0).unwrap()).unwrap();
    let text = once.daf.comments();
    assert!(text.starts_with("Subset of "), "{text}");
    assert!(text.contains("Bodies (NAIF IDs): 399"), "{text}");
    let twice = Spk::from_bytes(once.subset(None, 10.0, 20.0).unwrap()).unwrap();
    let text = twice.daf.comments();
    assert!(text.contains("Original comments:"), "{text}");
    assert!(text.contains("Bodies (NAIF IDs): 399"), "{text}");
}

#[test]
fn subset_with_many_segments_uses_several_summary_records() {
    let segs: Vec<_> = (1..=60)
        .map(|t| three_records(1000 + t, 0, 0.0, f64::from(t)))
        .collect();
    let full = Spk::from_bytes(build(&segs, Order::Big)).unwrap();
    assert_eq!(full.segments().len(), 60);
    let sub = Spk::from_bytes(full.subset(None, 50.0, 250.0).unwrap()).unwrap();
    assert_eq!(sub.segments().len(), 60);
    for s in full.segments() {
        same_states(&full, &sub, s.target(), 0, 50.0, 250.0);
    }
    // Every other body: 30 segments, two summary records.
    let odd: Vec<i32> = (1..=60).step_by(2).map(|t| 1000 + t).collect();
    let sub = Spk::from_bytes(full.subset(Some(&odd), 0.0, 300.0).unwrap()).unwrap();
    let targets: Vec<i32> = sub.segments().iter().map(Segment::target).collect();
    assert_eq!(targets, odd);
}

#[test]
fn subset_errors() {
    let full = Spk::from_bytes(build(&system(), Order::Little)).unwrap();
    let is_subset_err = |r: Result<Vec<u8>, SpkError>| matches!(r, Err(SpkError::Subset(_)));
    assert!(is_subset_err(full.subset(None, 10.0, 10.0)), "empty span");
    assert!(is_subset_err(full.subset(None, f64::NAN, 10.0)), "NaN");
    assert!(
        is_subset_err(full.subset(Some(&[499]), 0.0, 10.0)),
        "unknown body"
    );
    assert!(
        is_subset_err(full.subset(None, 400.0, 500.0)),
        "outside coverage"
    );
    let mut odd = three_records(5, 0, 0.0, 1.0);
    odd.data_type = 21;
    let spk = Spk::from_bytes(build(&[odd], Order::Little)).unwrap();
    assert!(is_subset_err(spk.subset(None, 0.0, 10.0)), "type 21");
}
