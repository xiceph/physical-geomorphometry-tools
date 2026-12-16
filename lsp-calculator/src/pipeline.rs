//! Mode-independent processing pipeline:
//! read DEM → fit local polynomial per cell (parallel) → per-cell calculator → write GeoTIFFs.

use crate::geometry::surface::Derivatives;
use crate::raster::{Grid, RasterParams};
use crate::{geo, poly, text};
use console::Term;
use gdal::cpl::CslStringList;
use gdal::raster::RasterBand;
use gdal::{Dataset, DriverManager};
use nalgebra::DMatrix;
use std::error::Error;
use std::io::{self, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{mpsc, Arc};
use std::thread;

/// Everything the calculators get for one raster cell.
pub struct Cell<'a> {
  pub row: usize,
  pub col: usize,
  pub derivatives: &'a Derivatives,
  /// Min / max elevation in the 5×5 window (valid cells only)
  pub z_min: f64,
  pub z_max: f64,
}

/// Turns the fitted derivatives of one cell into output values.
pub trait CellCalculator: Send + Sync {
  /// Number of values pushed by [`CellCalculator::compute`].
  fn output_count(&self) -> usize;
  /// Push exactly `output_count()` values into `out`.
  fn compute(&self, cell: &Cell, out: &mut Vec<f32>);
}

/// Input elevation model together with its georeferencing.
pub struct Dem {
  pub grid: Grid<f32>,
  pub params: RasterParams,
  pub geotransform: [f64; 6],
  pub projection: String,
}

impl Dem {
  pub fn open(path: &str) -> Result<Self, Box<dyn Error>> {
    let dataset = Dataset::open(path).map_err(|e| format!("Failed to open input file {}: {}", path, e))?;
    let geotransform = dataset.geo_transform()?;
    let projection = dataset.projection();
    let is_geographic = dataset.spatial_ref().map(|r| r.is_geographic()).unwrap_or(false);
    let band: RasterBand = dataset.rasterband(1)?;
    let (width, height) = dataset.raster_size();

    let params = RasterParams {
      width,
      height,
      origin: [geotransform[0], geotransform[3]],
      resolution: [geotransform[1], geotransform[5]],
      is_geographic,
      nodata: band.no_data_value().unwrap_or(-9999.0),
    };
    let grid = Grid::<f32>::from_raster_band(params, &band)?;
    Ok(Dem { grid, params, geotransform, projection })
  }
}

/// Raster aligned with the DEM: grid, NoData value, GeoTransform equal to the DEM's.
pub type AlignedRaster = (Grid<f32>, Option<f64>, bool);

/// Reads band 1 of a raster that must have the same dimensions as the DEM.
/// Returns the grid, its NoData value and whether the GeoTransform matches.
pub fn open_aligned_raster(path: &str, dem: &Dem) -> Result<AlignedRaster, Box<dyn Error>> {
  let dataset = Dataset::open(path).map_err(|e| format!("Failed to open raster {}: {}", path, e))?;
  let (width, height) = dataset.raster_size();
  if (width, height) != (dem.params.width, dem.params.height) {
    return Err(format!(
      "Raster {} has size {} x {}, but the input DEM has {} x {}",
      path, width, height, dem.params.width, dem.params.height
    ).into());
  }
  let band = dataset.rasterband(1)?;
  let nodata = band.no_data_value();
  let params = RasterParams { nodata: nodata.unwrap_or(f64::NAN), ..dem.params };
  let grid = Grid::<f32>::from_raster_band(params, &band)?;
  let gt = dataset.geo_transform().ok();
  let same_gt = gt.is_some_and(|gt| {
    gt.iter().zip(dem.geotransform.iter()).all(|(a, b)| (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0))
  });
  Ok((grid, nodata, same_gt))
}

/// 5×5 neighborhood around `col`: indices of valid nodes (0..25) and their elevations.
fn neighbors_5x5(rows: [Option<&Vec<f32>>; 5], col: usize, params: &RasterParams) -> (Vec<usize>, Vec<f64>) {
  let mut indices = Vec::with_capacity(25);
  let mut z = Vec::with_capacity(25);
  for (y, row) in rows.iter().enumerate() {
    if let Some(row) = row {
      for x in 0..5 {
        let c = col as isize + x as isize - 2;
        if c >= 0 && (c as usize) < row.len() {
          let value = row[c as usize];
          if !params.is_nodata(value as f64) {
            indices.push(y * 5 + x);
            z.push(value as f64);
          }
        }
      }
    }
  }
  (indices, z)
}

/// Fits the polynomial for every valid cell of one row and runs the calculator.
fn process_row(
  rows: [Option<&Vec<f32>>; 5],
  row: usize,
  params: &RasterParams,
  degree: usize,
  precomputed: Option<(&DMatrix<f64>, &DMatrix<f64>)>,
  calculator: &dyn CellCalculator,
) -> Vec<(usize, Vec<f32>)> {
  let mut out = Vec::new();
  let num_basis = (degree + 1) * (degree + 2) / 2;

  let local;
  let (basis, m) = match precomputed {
    Some(pre) => pre,
    None => {
      // Geographic coordinates: cell size in metres depends on latitude.
      let lat = params.get_row_y(row).unwrap();
      let d_x = geo::get_degree_lon(lat) * params.resolution[0];
      let d_y = geo::get_degree_lat(lat) * params.resolution[1];
      let bf = poly::precompute_basis_functions(degree, d_x, d_y);
      let mm = poly::compute_matrix_m(&bf);
      local = (bf, mm);
      (&local.0, &local.1)
    }
  };

  let current = match rows[2] {
    Some(r) => r,
    None => return out,
  };

  for (col, &elevation) in current.iter().enumerate() {
    if params.is_nodata(elevation as f64) {
      continue;
    }
    let (indices, z) = neighbors_5x5(rows, col, params);
    if indices.len() < num_basis + 6 {
      continue;
    }
    let (z_min, z_max) = z.iter().fold((f64::MAX, f64::MIN), |(lo, hi), &v| (lo.min(v), hi.max(v)));

    let derivatives = if indices.len() == 25 {
      poly::poly_lsq_der_with_precomputed(&z, basis, m)
    } else {
      let mut filtered = DMatrix::zeros(indices.len(), num_basis);
      for (i, &idx) in indices.iter().enumerate() {
        filtered.set_row(i, &basis.row(idx));
      }
      let filtered_m = poly::compute_matrix_m(&filtered);
      poly::poly_lsq_der_with_precomputed(&z, &filtered, &filtered_m)
    };

    if let Some(d) = derivatives.as_deref().and_then(Derivatives::from_slice) {
      let mut values = Vec::with_capacity(calculator.output_count());
      calculator.compute(&Cell { row, col, derivatives: &d, z_min, z_max }, &mut values);
      debug_assert_eq!(values.len(), calculator.output_count());
      out.push((col, values));
    }
  }
  out
}

/// Runs the calculator over the whole DEM using `jobs` threads.
/// Returns one grid per calculator output, initialised with the DEM NoData value.
pub fn compute(
  dem: &Dem,
  degree: usize,
  jobs: usize,
  calculator: Arc<dyn CellCalculator>,
) -> Vec<Grid<f32>> {
  let params = dem.params;
  let height = params.height;
  let jobs = jobs.clamp(1, height.max(1));

  let precomputed = if params.is_geographic {
    None
  } else {
    let bf = poly::precompute_basis_functions(degree, params.resolution[0], params.resolution[1]);
    let m = poly::compute_matrix_m(&bf);
    Some(Arc::new((bf, m)))
  };

  let count = Arc::new(AtomicUsize::new(0));
  let (tx, rx) = mpsc::channel();

  thread::scope(|scope| {
    for tid in 0..jobs {
      let tx = tx.clone();
      let calculator = Arc::clone(&calculator);
      let precomputed = precomputed.clone();
      let count = Arc::clone(&count);
      let grid = &dem.grid;

      scope.spawn(move || {
        for row in (0..height).filter(|r| r % jobs == tid) {
          let get = |r: isize| if r >= 0 { grid.get_row(r as usize) } else { None };
          let r = row as isize;
          let rows = [get(r - 2), get(r - 1), get(r), get(r + 1), get(r + 2)];
          let pre = precomputed.as_deref().map(|(bf, m)| (bf, m));
          let data = process_row(rows, row, &params, degree, pre, calculator.as_ref());
          tx.send((row, data)).unwrap();

          let done = count.fetch_add(1, Ordering::Relaxed) + 1;
          let _ = Term::stdout().clear_line();
          print!("\rCalculating Land Surface Parameters... {:.0}%", done as f32 / height as f32 * 100.0);
          let _ = io::stdout().flush();
        }
      });
    }
  });
  drop(tx);

  let n = calculator.output_count();
  let mut grids: Vec<Grid<f32>> = (0..n).map(|_| Grid::from_params(params, params.nodata as f32)).collect();
  for (row, data) in rx {
    for (col, values) in data {
      for (grid, value) in grids.iter_mut().zip(values) {
        grid.set_item(row, col, value);
      }
    }
  }
  grids
}

/// Writes one GeoTIFF per grid as `<prefix>_<name>.tif` with the DEM's
/// size, GeoTransform, projection and NoData value.
pub fn write_outputs(dem: &Dem, prefix: &str, names: &[&str], grids: &[Grid<f32>]) -> Result<(), Box<dyn Error>> {
  let driver = DriverManager::get_driver_by_name("GTiff")?;
  let (width, height) = (dem.params.width, dem.params.height);

  for (name, grid) in names.iter().zip(grids) {
    let file_name = output_file_name(prefix, name);
    let mut buffer = grid.to_gdal_buffer()?;
    let options = CslStringList::from_iter(["TILED=YES", "BLOCKXSIZE=16", "BLOCKYSIZE=16"]);
    let mut ds = driver
      .create_with_band_type_with_options::<f32, _>(&file_name, width, height, 1, &options)
      .map_err(|e| format!("Failed to create GeoTIFF file {}: {}", file_name, e))?;
    ds.set_projection(&dem.projection)?;
    ds.set_geo_transform(&dem.geotransform)?;
    let mut band = ds.rasterband(1)?;
    band.set_no_data_value(Some(dem.params.nodata))?;
    band.write((0, 0), (width, height), &mut buffer)?;
    band.compute_raster_min_max(true)?;
  }
  Ok(())
}

pub fn output_file_name(prefix: &str, name: &str) -> String {
  format!("{}_{}.tif", prefix, name)
}

/// Prints the list of outputs that will be produced.
pub fn print_plan(prefix: &str, outputs: &[(&str, &str)]) {
  for (name, title) in outputs {
    println!("{}\n  {}", title, text::light(format!("└─{} {}", text::ARROW, output_file_name(prefix, name))));
  }
}

/// Makes GDAL ignore an unusable PROJ database found through `PROJ_DATA` or `PROJ_LIB`.
///
/// Another PROJ installation (e.g. PostGIS or an older QGIS) often sets these variables
/// system-wide. Its `proj.db` does not match the PROJ version linked into this tool, and GDAL
/// would then write the outputs without a proper coordinate system (only a LOCAL_CS name).
/// In that case PROJ is pointed to the directory of the executable instead: a matching
/// `proj.db` placed there is used, otherwise the database embedded in the static Windows
/// build. This happens silently; the user does not need to act.
pub fn ignore_foreign_proj_db() {
  let set = ["PROJ_DATA", "PROJ_LIB"]
    .iter()
    .any(|v| std::env::var(v).map_or(false, |s| !s.trim().is_empty()));
  if !set {
    return;
  }

  gdal::config::set_error_handler(|_, _, _| {});
  let usable = gdal::spatial_ref::SpatialRef::from_epsg(4326).is_ok();
  gdal::config::remove_error_handler();
  if usable {
    return;
  }

  let exe_dir = std::env::current_exe()
    .ok()
    .and_then(|p| p.parent().map(|d| d.to_string_lossy().into_owned()))
    .unwrap_or_else(|| ".".to_string());
  let Ok(dir) = std::ffi::CString::new(exe_dir) else { return };
  let paths = [dir.as_ptr(), std::ptr::null()];
  // SAFETY: `paths` is a NULL-terminated array of valid C strings; GDAL copies it.
  unsafe { gdal_sys::OSRSetPROJSearchPaths(paths.as_ptr()) };
}
