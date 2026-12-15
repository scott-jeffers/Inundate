//! Worker threads kept for the life of the process (spec 5.3).
//!
//! Starting three scoped threads costs about 90 µs on the machine measured
//! (`docs/results/implicit-threads.md`), as long as a whole conjugate gradient phase on a few
//! thousand rows. [`broadcast`] runs a job on kept workers instead: a worker spins for a while
//! after a job ([`SPIN_US`]), so the next one starts at once, and then parks.

use std::sync::atomic::Ordering::{AcqRel, Acquire, Release};
use std::sync::atomic::{AtomicBool, AtomicUsize};
use std::sync::{Arc, Mutex, OnceLock};
use std::thread::Thread;

/// A job: called once with each worker number `1..t`; the caller runs number 0.
pub type Job = Arc<dyn Fn(usize) + Send + Sync>;

/// How long a worker spins for its next job before it parks, µs. Between the linear solves
/// of a time step there are a few milliseconds of serial work (the Newton iteration's
/// assembly, a multigrid setup); a worker parked there takes tens of microseconds to wake,
/// once for each phase of conjugate gradients. On plane_h5 (`docs/results/implicit-threads.md`)
/// 50 µs to 5 ms of spinning left the threaded Jacobi phases 1.3-1.6 times slower than 20 ms.
const SPIN_US: u128 = 20_000;

/// Spins the caller makes waiting for the workers before it yields.
const SPINS: u32 = 1 << 16;

struct Pool {
    /// The current job and the number of threads it runs on.
    job: Mutex<Option<(Job, usize)>>,
    /// Bumped for each job.
    generation: AtomicUsize,
    /// Workers that have finished the current job (or have no part in it).
    done: AtomicUsize,
    /// Workers started, each with its handle for unparking.
    workers: Mutex<Vec<Thread>>,
    /// A worker's job panicked.
    panicked: AtomicBool,
    /// One job at a time.
    busy: Mutex<()>,
}

fn pool() -> &'static Arc<Pool> {
    static POOL: OnceLock<Arc<Pool>> = OnceLock::new();
    POOL.get_or_init(|| {
        Arc::new(Pool {
            job: Mutex::new(None),
            generation: AtomicUsize::new(0),
            done: AtomicUsize::new(0),
            workers: Mutex::new(Vec::new()),
            panicked: AtomicBool::new(false),
            busy: Mutex::new(()),
        })
    })
}

/// Worker `w`'s loop; `seen` is the job generation when it was started, before its first job.
fn worker_loop(p: &Pool, w: usize, mut seen: usize) {
    loop {
        let t0 = std::time::Instant::now();
        let mut spins = 0u32;
        let mut parking = false;
        while p.generation.load(Acquire) == seen {
            if parking {
                std::thread::park();
            } else {
                spins = spins.wrapping_add(1);
                std::hint::spin_loop();
                if spins.is_multiple_of(64) && t0.elapsed().as_micros() >= SPIN_US {
                    parking = true;
                }
            }
        }
        seen = p.generation.load(Acquire);
        let job = p
            .job
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .clone();
        if let Some((job, t)) = job
            && w < t
        {
            let ok = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| job(w))).is_ok();
            if !ok {
                p.panicked.store(true, Release);
            }
        }
        p.done.fetch_add(1, AcqRel);
    }
}

/// Runs `job(w)` for every `w` in `0..t`, number 0 on the calling thread and the others on
/// kept workers, and returns when all have finished. Only one job runs at a time; a call made
/// while another is running (from another thread) waits for it.
///
/// # Panics
///
/// If any part of the job panicked.
pub fn broadcast(t: usize, job: &Job) {
    if t <= 1 {
        job(0);
        return;
    }
    let p = pool();
    let _one = p
        .busy
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let workers: Vec<Thread> = {
        let mut ws = p
            .workers
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        while ws.len() + 1 < t {
            let w = ws.len() + 1;
            let pc = Arc::clone(p);
            let seen = p.generation.load(Acquire);
            let h = std::thread::Builder::new()
                .name(format!("inundate-cg-{w}"))
                .spawn(move || worker_loop(&pc, w, seen))
                .expect("a solver thread");
            ws.push(h.thread().clone());
        }
        ws.clone()
    };
    *p.job
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner) = Some((Arc::clone(job), t));
    p.done.store(0, Release);
    p.generation.fetch_add(1, AcqRel);
    for w in &workers {
        w.unpark();
    }
    let caller = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| job(0)));
    let mut spins = 0u32;
    while p.done.load(Acquire) < workers.len() {
        if spins < SPINS {
            spins += 1;
            std::hint::spin_loop();
        } else {
            std::thread::yield_now();
        }
    }
    *p.job
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner) = None;
    if let Err(e) = caller {
        std::panic::resume_unwind(e);
    }
    assert!(!p.panicked.swap(false, AcqRel), "a solver thread panicked");
}
