use std::error::Error;
use std::sync::Arc;
use std::time::Instant;

mod catalog;
mod cli;
mod energy;
mod geo;
mod geometry;
mod helpers;
mod pipeline;
mod poly;
mod raster;
mod text;

use catalog::describe;
use cli::{CommonArgs, DensityArg, Mode};
use energy::{Density, EnergyCalculator};
use geometry::{GeometryCalculator, PartialsCalculator};
use pipeline::{CellCalculator, Dem};

const LINE_WIDTH: usize = 72;

fn fail(message: impl std::fmt::Display) -> ! {
  eprintln!("{}\n", text::bold(format!("{}: {}", text::error("Error"), message)));
  std::process::exit(1);
}

fn warn(message: impl std::fmt::Display) {
  println!("{}: {}\n", text::warning("Warning"), message);
}

/// Number of threads from `--jobs`, limited by `max_cores` in app.config.
fn resolve_jobs(requested: Option<usize>) -> usize {
  let max_cores = helpers::load_config_value("max_cores").and_then(|s| s.parse::<usize>().ok());
  let jobs = match (requested, max_cores) {
    (Some(j), Some(max)) if j > max => {
      warn(format!(
        "Number of jobs ({}) set by command line exceeds the maximum\nallowed in config file ({}). Using {} jobs instead.",
        j, max, max
      ));
      max
    }
    (Some(j), _) => j,
    (None, Some(max)) => max,
    (None, None) => num_cpus::get(),
  };
  jobs.max(1)
}

fn print_banner(app: &clap::Command) {
  println!(
    "\n{} {}\n{}\nTool for calculating Land Surface Parameters from an elevation raster.\nPart of a {} project.\n\nAuthors:\n{}\n{}\n",
    text::highlight("Land Surface Parameters Calculator"),
    app.get_version().unwrap_or(""),
    "-".repeat(LINE_WIDTH),
    text::highlight("physical-geomorphometry"),
    cli::AUTHORS,
    "=".repeat(LINE_WIDTH),
  );
}

/// Shared run: read DEM → compute → write.
fn run(
  common: &CommonArgs,
  dem: &Dem,
  outputs: &[(&str, &str)],
  calculator: Arc<dyn CellCalculator>,
) -> Result<(), Box<dyn Error>> {
  let part_time = Instant::now();
  let grids = pipeline::compute(dem, common.degree, resolve_jobs(common.jobs), calculator);
  println!(
    "\r\x1B[K{} Land Surface Parameters calculated in {:.2} seconds.",
    text::check_icon(),
    part_time.elapsed().as_secs_f64()
  );

  let part_time = Instant::now();
  let names: Vec<&str> = outputs.iter().map(|(name, _)| *name).collect();
  pipeline::write_outputs(dem, &common.output_prefix, &names, &grids)?;
  println!("{} Output files written in {:.2} seconds.", text::check_icon(), part_time.elapsed().as_secs_f64());
  Ok(())
}

fn open_dem(path: &str) -> Dem {
  let part_time = Instant::now();
  let dem = Dem::open(path).unwrap_or_else(|e| fail(e));
  println!(
    "{} Input raster ({} x {}) read in {:.2} seconds.",
    text::check_icon(),
    dem.params.width,
    dem.params.height,
    part_time.elapsed().as_secs_f64()
  );
  dem
}

fn main() -> Result<(), Box<dyn Error>> {
  let start_time = Instant::now();
  let app = cli::build_cli();
  print_banner(&app);

  let matches = app.get_matches();
  let mode = cli::parse(&matches).unwrap_or_else(|e| fail(e));
  pipeline::ignore_foreign_proj_db();
  let dline = "=".repeat(LINE_WIDTH);
  let line = "-".repeat(LINE_WIDTH);

  match mode {
    Mode::Geometry { common, params, partials } => {
      println!("Mode: {}", text::bold("geometry"));
      println!("Starting calculation using a degree {} polynomial approximation.\n", common.degree);

      let (outputs, calculator): (Vec<(&str, &str)>, Arc<dyn CellCalculator>) = if partials {
        println!("The following partial derivatives will be calculated [{}]:", PartialsCalculator::OUTPUTS.len());
        (PartialsCalculator::OUTPUTS.to_vec(), Arc::new(PartialsCalculator))
      } else {
        println!("The following parameters will be calculated [{}]:", params.len());
        (describe(&params), Arc::new(GeometryCalculator { params }))
      };
      println!("{}", line);
      pipeline::print_plan(&common.output_prefix, &outputs);
      println!("{}\n", dline);

      let dem = open_dem(&common.input_file);
      run(&common, &dem, &outputs, calculator)?;
    }

    Mode::Energy { common, params, density, gravity } => {
      println!("Mode: {}", text::bold("energy"));
      let density_text = match &density {
        DensityArg::Value(rho) => format!("{} t·m⁻³", rho),
        DensityArg::Raster(path) => format!("raster {}", path),
      };
      println!("Density ρ: {}, gravity g: {} m·s⁻²", density_text, gravity);
      println!("Starting calculation using a degree {} polynomial approximation.\n", common.degree);
      println!("The following parameters will be calculated [{}]:", params.len());
      println!("{}", line);
      let outputs = describe(&params);
      pipeline::print_plan(&common.output_prefix, &outputs);
      println!("{}\n", dline);

      let dem = open_dem(&common.input_file);
      let density = match density {
        DensityArg::Value(rho) => Density::Constant(rho),
        DensityArg::Raster(path) => {
          let (grid, nodata, same_geotransform) =
            pipeline::open_aligned_raster(&path, &dem).unwrap_or_else(|e| fail(e));
          if !same_geotransform {
            warn(format!("Density raster {} has a different GeoTransform than the input DEM; cells are matched by row and column.", path));
          }
          Density::Raster { grid, nodata }
        }
      };
      let calculator = EnergyCalculator { params, density, gravity, nodata: dem.params.nodata as f32 };
      run(&common, &dem, &outputs, Arc::new(calculator))?;
    }
  }

  println!("{}", line);
  println!("{}", text::success("Calculations completed successfully."));
  println!("Total elapsed time: {:.2} seconds.\n", start_time.elapsed().as_secs_f64());
  Ok(())
}
