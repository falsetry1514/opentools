// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::{Chip, ChipType, ResultBox, manifest::ChipManifest};

pub(crate) struct Calibration {
    pub origin: [f64; 2],
    pub scale: [f64; 2],
    pub fit: Option<Fit>,
}

pub(crate) struct Fit {
    pub bounds: [f64; 4],
    pub size_um: (f64, f64),
}

impl Calibration {
    pub(crate) fn micrometers(&self, axis: usize, value: f64) -> f64 {
        (((value - self.origin[axis]) / self.scale[axis]) * 1e5).round_ties_even() / 1e5
    }
}

impl Chip {
    pub(crate) fn calibration(&self, manifest: &ChipManifest) -> ResultBox<Calibration> {
        let valid = |x: f64| x.is_finite() && x > 0.;
        match (self.scale_factor, self.physical_size_um) {
            (Some(s), None) if valid(s) => Ok(Calibration {
                origin: [0., 0.],
                scale: [s, s],
                fit: None,
            }),
            (None, Some((w, h))) if self.platform == ChipType::Custom && valid(w) && valid(h) => {
                let global = manifest.is_local();
                let observed = manifest.bounds(global).ok_or_else(|| {
                    if global {
                        "missing global_bounds, rebuild Custom chip"
                    } else {
                        "missing bounds, rebuild Custom chip"
                    }
                })?;

                Ok(Calibration {
                    origin: [observed[0], observed[1]],
                    scale: self.platform.fit_physical_size_um(observed, w, h)?,
                    fit: Some(Fit {
                        bounds: observed,
                        size_um: (w, h),
                    }),
                })
            }
            _ => Err(
                "choose a finite positive scale factor or two positive Custom dimensions".into(),
            ),
        }
    }
}
