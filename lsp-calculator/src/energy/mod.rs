//! `energy` mode: geomorphic energies scaled by LGE_unit = ρ·g.

pub mod params;

use crate::geometry::surface::Surface;
use crate::pipeline::{Cell, CellCalculator};
use crate::raster::Grid;
use params::{EnergyContext, EnergyParam};

/// Material density ρ [t·m⁻³]: one value or a raster aligned with the DEM.
pub enum Density {
  Constant(f64),
  Raster { grid: Grid<f32>, nodata: Option<f64> },
}

impl Density {
  /// ρ at a cell; `None` for NoData or non-finite values.
  pub fn at(&self, row: usize, col: usize) -> Option<f64> {
    match self {
      Density::Constant(rho) => Some(*rho),
      Density::Raster { grid, nodata } => {
        let v = *grid.get_row(row)?.get(col)? as f64;
        if !v.is_finite() || *nodata == Some(v) {
          None
        } else {
          Some(v)
        }
      }
    }
  }
}

pub struct EnergyCalculator {
  pub params: Vec<EnergyParam>,
  pub density: Density,
  /// g [m·s⁻²]
  pub gravity: f64,
  /// Value written where a parameter is undefined
  pub nodata: f32,
}

impl CellCalculator for EnergyCalculator {
  fn output_count(&self) -> usize {
    self.params.len()
  }

  fn compute(&self, cell: &Cell, out: &mut Vec<f32>) {
    let surface = Surface::new(cell.derivatives);
    let ctx = EnergyContext {
      lge_unit: self.density.at(cell.row, cell.col).map(|rho| rho * self.gravity),
      z_min: cell.z_min,
      z_max: cell.z_max,
    };
    out.extend(
      self.params.iter().map(|p| p.value(&surface, &ctx).map_or(self.nodata, |v| v as f32)),
    );
  }
}
