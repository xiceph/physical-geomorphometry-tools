//! Least-squares fit of a local polynomial surface on a 5×5 window.

extern crate nalgebra as na;
use na::{DMatrix, DVector};
use std::f64::EPSILON;

/// Design matrix of the polynomial basis x^px·y^py (px + py ≤ degree)
/// evaluated at the 25 nodes of a 5×5 window with cell sizes `d_x`, `d_y`.
pub fn precompute_basis_functions(degree: usize, d_x: f64, d_y: f64) -> DMatrix<f64> {
  let grid_coords_x = [-2.0 * d_x, -1.0 * d_x, 0.0, 1.0 * d_x, 2.0 * d_x];
  let grid_coords_y = [-2.0 * d_y, -1.0 * d_y, 0.0, 1.0 * d_y, 2.0 * d_y];
  let num_points = grid_coords_x.len() * grid_coords_y.len();
  let num_basis_functions = (degree + 1) * (degree + 2) / 2;

  let mut basis_functions = DMatrix::zeros(num_points, num_basis_functions);

  for (y_idx, &y) in grid_coords_y.iter().enumerate() {
    for (x_idx, &x) in grid_coords_x.iter().enumerate() {
      let idx = y_idx * 5 + x_idx;
      let mut func_idx = 0;
      for sum in 0..=degree {
        for py in 0..=sum {
          let px = sum - py;
          basis_functions[(idx, func_idx)] = x.powi(px as i32) * y.powi(py as i32);
          func_idx += 1;
        }
      }
    }
  }

  basis_functions
}

/// Normal-equation matrix M = BᵀB of the design matrix B.
pub fn compute_matrix_m(basis_functions: &DMatrix<f64>) -> DMatrix<f64> {
  let num_basis_functions = basis_functions.ncols();
  let mut m = DMatrix::zeros(num_basis_functions, num_basis_functions);

  for i in 0..num_basis_functions {
    let v1 = basis_functions.column(i);
    for j in i..num_basis_functions {
      let v2 = basis_functions.column(j);
      let dot_product = v1.dot(&v2);
      m[(i, j)] = dot_product;
      m[(j, i)] = dot_product;
    }
  }

  m
}

/// Fits the polynomial to the elevations `z` (one per row of the design matrix)
/// and returns z, zx, zy, zxx, zxy, zyy, zxxx, zxxy, zxyy, zyyy at the window centre.
/// `None` if the normal equations cannot be solved.
pub fn poly_lsq_der_with_precomputed(
  z: &[f64],
  precomputed_bf: &DMatrix<f64>,
  precomputed_m: &DMatrix<f64>,
) -> Option<Vec<f64>> {
  let num_derivatives = precomputed_bf.ncols();

  let num_points = z.len();
  if num_points != precomputed_bf.nrows() {
    panic!("Array lengths do not match.");
  }
  if precomputed_bf.ncols() != precomputed_m.nrows() || precomputed_m.ncols() != precomputed_bf.ncols() {
    panic!("Dimension mismatch between precomputed basis functions and matrix M.");
  }

  // Orders (in x and y) of the first ten coefficients, up to the third derivatives
  let deriv_x = vec![0, 1, 0, 2, 1, 0, 3, 2, 1, 0];
  let deriv_y = vec![0, 0, 1, 0, 1, 2, 0, 1, 2, 3];
  let mut derivatives = vec![0.0; 10];

  // Right-hand side v = Bᵀz
  let mut v = DVector::zeros(num_derivatives);
  for i in 0..num_derivatives {
    v[i] = precomputed_bf.column(i).dot(&DVector::from_row_slice(z));
  }

  // Solve M·c = v
  let c = if let Some(cholesky) = precomputed_m.clone().cholesky() {
    cholesky.solve(&v)
  } else if is_matrix_well_conditioned(precomputed_m, EPSILON) {
    match precomputed_m.clone().lu().solve(&v) {
      Some(solution) => solution,
      None => return None,
    }
  } else {
    return None;
  };

  // Derivative = coefficient · px! · py!
  const FACTORIALS: [usize; 4] = [1, 1, 2, 6];
  for k in 0..10 {
    let dx = deriv_x[k];
    let dy = deriv_y[k];
    derivatives[k] = c[k] * FACTORIALS[dx] as f64 * FACTORIALS[dy] as f64;
  }

  Some(derivatives)
}

/// Determinant test used when the Cholesky decomposition fails.
fn is_matrix_well_conditioned(m: &DMatrix<f64>, tolerance: f64) -> bool {
  let det = m.determinant();
  det.abs() >= tolerance
}

