//! Times the Rattle limiter on the calls dumped from a model run (same as ../../rust/src/main.rs).
use std::time::Instant;

struct Call {
    nv: usize,
    from: Vec<usize>,
    to: Vec<usize>,
    e: Vec<f64>,
    avail: Vec<f64>,
}

fn u32_at(b: &[u8], p: usize) -> usize {
    u32::from_le_bytes([b[p], b[p + 1], b[p + 2], b[p + 3]]) as usize
}

fn f64_at(b: &[u8], p: usize) -> f64 {
    f64::from_le_bytes([b[p], b[p + 1], b[p + 2], b[p + 3], b[p + 4], b[p + 5], b[p + 6], b[p + 7]])
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let b = std::fs::read(args[1].as_str()).unwrap();
    let reps: usize = if args.len() > 2 { args[2].parse().unwrap() } else { 200 };
    let mut calls = Vec::new();
    let mut p = 0;
    while p < b.len() {
        let nv = u32_at(&b, p);
        let nl = u32_at(&b, p + 4);
        p += 8;
        let mut from = Vec::new();
        let mut to = Vec::new();
        let mut e = Vec::new();
        for _ in 0..nl {
            from.push(u32_at(&b, p));
            to.push(u32_at(&b, p + 4));
            e.push(f64_at(&b, p + 8));
            p += 16;
        }
        let mut avail = Vec::new();
        for _ in 0..nv {
            avail.push(f64_at(&b, p));
            p += 8;
        }
        calls.push(Call { nv, from, to, e, avail });
    }
    let mut check = 0.0;
    let t = Instant::now();
    for _ in 0..reps {
        for c in calls.iter() {
            let out = limiter::outflows(c.nv, &c.from, &c.to, &c.e);
            let factor = limiter::factors(&c.avail, &out);
            let e = limiter::scale(c.nv, &c.from, &c.to, &factor, &c.e);
            check += e[0] + factor[0];
        }
    }
    let s = t.elapsed().as_secs_f64();
    println!("calls {} reps {} total {} s per call {} ns checksum {}", calls.len(), reps, s,
        s / ((reps * calls.len()) as f64) * 1e9, check);
}
