//! Times the limiter kernel on the calls dumped from a model run, and checks in f64 the
//! property the limiter is for: no volume sends away more than it has.
use limiter_bench::{factors, outflows, same_shape, scale};
use std::time::Instant;

struct Call {
    nv: usize,
    from: Vec<usize>,
    to: Vec<usize>,
    e: Vec<f64>,
    avail: Vec<f64>,
}

fn load(path: &str) -> Vec<Call> {
    let b = std::fs::read(path).expect("read dump");
    let mut p = 0;
    let u32_at = |p: &mut usize| {
        let v = u32::from_le_bytes(b[*p..*p + 4].try_into().unwrap());
        *p += 4;
        v as usize
    };
    let f64_at = |p: &mut usize| {
        let v = f64::from_le_bytes(b[*p..*p + 8].try_into().unwrap());
        *p += 8;
        v
    };
    let mut calls = Vec::new();
    while p < b.len() {
        let nv = u32_at(&mut p);
        let nl = u32_at(&mut p);
        let (mut from, mut to, mut e) = (vec![], vec![], vec![]);
        for _ in 0..nl {
            from.push(u32_at(&mut p));
            to.push(u32_at(&mut p));
            e.push(f64_at(&mut p));
        }
        let avail = (0..nv).map(|_| f64_at(&mut p)).collect();
        calls.push(Call {
            nv,
            from,
            to,
            e,
            avail,
        });
    }
    calls
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let calls = load(&args[1]);
    let reps: usize = args.get(2).map_or(200, |s| s.parse().unwrap());
    let (mut out, mut factor) = (Vec::new(), Vec::new());
    let mut e = Vec::new();

    // The property, once: after scaling, each volume's outflow summed in f64 <= avail.
    let (mut limited_calls, mut over, mut worst) = (0, 0, 0.0f64);
    for c in &calls {
        outflows(c.nv, &c.from, &c.to, &c.e, &mut out);
        factors(&c.avail, &out, &mut factor);
        e.clone_from(&c.e);
        if scale(c.nv, &c.from, &c.to, &factor, &mut e) > 0 {
            limited_calls += 1;
        }
        outflows(c.nv, &c.from, &c.to, &e, &mut out);
        for i in 0..c.nv {
            if out[i] > c.avail[i] {
                over += 1;
                worst = worst.max((out[i] - c.avail[i]) / c.avail[i]);
            }
        }
    }
    println!(
        "calls {}  limited calls {}  volumes over avail after limiting {}  worst rel excess {:.2e}",
        calls.len(),
        limited_calls,
        over,
        worst
    );

    let mut check = 0.0;
    let t = Instant::now();
    for _ in 0..reps {
        for c in &calls {
            outflows(c.nv, &c.from, &c.to, &c.e, &mut out);
            factors(&c.avail, &out, &mut factor);
            e.clone_from(&c.e);
            scale(c.nv, &c.from, &c.to, &factor, &mut e);
            check += e[0] + factor[0];
        }
    }
    let s = t.elapsed().as_secs_f64();
    println!(
        "in place:   reps {}  total {:.3} s  per call {:.1} ns  checksum {:?}",
        reps,
        s,
        s / (reps * calls.len()) as f64 * 1e9,
        check
    );

    let mut check = 0.0;
    let t = Instant::now();
    for _ in 0..reps {
        for c in &calls {
            let out = same_shape::outflows(c.nv, &c.from, &c.to, &c.e);
            let factor = same_shape::factors(&c.avail, &out);
            let e = same_shape::scale(c.nv, &c.from, &c.to, &factor, &c.e);
            check += e[0] + factor[0];
        }
    }
    let s = t.elapsed().as_secs_f64();
    println!(
        "same shape: reps {}  total {:.3} s  per call {:.1} ns  checksum {:?}",
        reps,
        s,
        s / (reps * calls.len()) as f64 * 1e9,
        check
    );
}
