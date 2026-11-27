use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use wods_geom::Vec2;

use crate::{walk, walk_rng, McError, Problem, StreamKey, WalkConfig};

/// Monte Carlo estimate of `u(x)` from independent walks.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Estimate {
    pub mean: f64,
    /// Unbiased sample variance of a single walk.
    pub variance: f64,
    /// `sqrt(variance / samples)`.
    pub std_error: f64,
    pub samples: u64,
    pub mean_steps: f64,
    /// Walks cut off at `max_steps`. Non-zero means extra (reported) bias.
    pub truncated: u64,
}

/// Samples per parallel work unit. Fixed so the reduction order never depends
/// on thread count.
const CHUNK: u64 = 1024;

#[derive(Clone, Copy, Default)]
struct Acc {
    n: u64,
    mean: f64,
    m2: f64,
    steps: u64,
    truncated: u64,
}

impl Acc {
    #[inline]
    fn push(&mut self, v: f64) {
        self.n += 1;
        let d = v - self.mean;
        self.mean += d / self.n as f64;
        self.m2 += d * (v - self.mean);
    }

    /// Chan et al. pairwise combination.
    fn merge(self, o: Acc) -> Acc {
        if self.n == 0 {
            return o;
        }
        let n = self.n + o.n;
        let d = o.mean - self.mean;
        Acc {
            n,
            mean: self.mean + d * o.n as f64 / n as f64,
            m2: self.m2 + o.m2 + d * d * (self.n as f64 * o.n as f64 / n as f64),
            steps: self.steps + o.steps,
            truncated: self.truncated + o.truncated,
        }
    }
}

/// Estimate `u(x)` with `samples` walks (≥ 2), parallel over fixed-size chunks.
pub fn estimate_point(
    problem: &Problem<'_>,
    cfg: &WalkConfig,
    x: Vec2,
    samples: u64,
    key: StreamKey,
) -> Result<Estimate, McError> {
    cfg.validate()?;
    if samples < 2 {
        return Err(McError::InvalidConfig("need at least 2 samples for a variance estimate"));
    }
    let partials: Vec<Acc> = (0..samples.div_ceil(CHUNK))
        .into_par_iter()
        .map(|c| {
            let mut acc = Acc::default();
            for i in c * CHUNK..((c + 1) * CHUNK).min(samples) {
                let s = walk(problem, cfg, x, &mut walk_rng(key, i));
                if !s.value.is_finite() {
                    return Err(McError::NonFinite { x, sample: i });
                }
                acc.push(s.value);
                acc.steps += u64::from(s.steps);
                acc.truncated += u64::from(!s.terminated);
            }
            Ok(acc)
        })
        .collect::<Result<_, _>>()?;
    let acc = partials.into_iter().fold(Acc::default(), Acc::merge);
    let variance = acc.m2 / (acc.n - 1) as f64;
    Ok(Estimate {
        mean: acc.mean,
        variance,
        std_error: (variance / acc.n as f64).sqrt(),
        samples: acc.n,
        mean_steps: acc.steps as f64 / acc.n as f64,
        truncated: acc.truncated,
    })
}

/// Estimate many points; query `i` uses `StreamKey { run_seed, tile_id, query_id: i }`.
pub fn estimate_points(
    problem: &Problem<'_>,
    cfg: &WalkConfig,
    points: &[Vec2],
    samples: u64,
    run_seed: u64,
    tile_id: u64,
) -> Result<Vec<Estimate>, McError> {
    points
        .par_iter()
        .enumerate()
        .map(|(i, &x)| estimate_point(problem, cfg, x, samples, StreamKey { run_seed, tile_id, query_id: i as u64 }))
        .collect()
}
