//! `geometry` mode (default): geometric Land Surface Parameters.

pub mod params;
pub mod surface;

use crate::pipeline::{Cell, CellCalculator};
use params::GeometryParam;
use surface::Surface;

/// Computes the selected geometric parameters.
pub struct GeometryCalculator {
  pub params: Vec<GeometryParam>,
}

impl CellCalculator for GeometryCalculator {
  fn output_count(&self) -> usize {
    self.params.len()
  }

  fn compute(&self, cell: &Cell, out: &mut Vec<f32>) {
    let surface = Surface::new(cell.derivatives);
    let relief = cell.z_max - cell.z_min;
    out.extend(self.params.iter().map(|p| p.value(&surface, relief) as f32));
  }
}

/// Outputs the fitted elevation and partial derivatives (`--partials`).
pub struct PartialsCalculator;

impl PartialsCalculator {
  pub const OUTPUTS: [(&'static str, &'static str); 10] = [
    ("z_fit", "Interpolated elevation z from fitted polynomial"),
    ("zx", "First-order derivative ∂z/∂x"),
    ("zy", "First-order derivative ∂z/∂y"),
    ("zxx", "Second-order derivative ∂²z/∂x²"),
    ("zxy", "Second-order mixed derivative ∂²z/∂x∂y"),
    ("zyy", "Second-order derivative ∂²z/∂y²"),
    ("zxxx", "Third-order derivative ∂³z/∂x³"),
    ("zxxy", "Third-order mixed derivative ∂³z/∂x²∂y"),
    ("zxyy", "Third-order mixed derivative ∂³z/∂x∂y²"),
    ("zyyy", "Third-order derivative ∂³z/∂y³"),
  ];
}

impl CellCalculator for PartialsCalculator {
  fn output_count(&self) -> usize {
    Self::OUTPUTS.len()
  }

  fn compute(&self, cell: &Cell, out: &mut Vec<f32>) {
    let d = cell.derivatives;
    out.extend([d.z, d.zx, d.zy, d.zxx, d.zxy, d.zyy, d.zxxx, d.zxxy, d.zxyy, d.zyyy].map(|v| v as f32));
  }
}
