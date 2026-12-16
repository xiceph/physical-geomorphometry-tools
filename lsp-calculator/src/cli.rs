//! Command line interface.
//!
//! ```text
//! lsp_calculator [GEOMETRY OPTIONS]            # default mode, same as `geometry`
//! lsp_calculator geometry [GEOMETRY OPTIONS]
//! lsp_calculator energy   [ENERGY OPTIONS]
//! ```

use crate::catalog::{Group, Parameter};
use crate::energy::{self, params::EnergyParam};
use crate::geometry::params::{self as geometry_params, GeometryParam};
use crate::text;
use clap::{Arg, ArgAction, ArgMatches, Command};
use std::path::Path;

pub const AUTHORS: &str =
  "Richard Feciskanin <richard.feciskanin@uniba.sk>\nVeronika Hajdúchová <veronika.hajduchova@uniba.sk>";

/// Arguments shared by all modes.
#[derive(Debug, Clone, PartialEq)]
pub struct CommonArgs {
  pub input_file: String,
  pub output_prefix: String,
  pub degree: usize,
  pub jobs: Option<usize>,
}

/// `--density` is either a number or a path to a raster.
#[derive(Debug, Clone, PartialEq)]
pub enum DensityArg {
  Value(f64),
  Raster(String),
}

#[derive(Debug, Clone, PartialEq)]
pub enum Mode {
  Geometry {
    common: CommonArgs,
    params: Vec<GeometryParam>,
    partials: bool,
  },
  Energy {
    common: CommonArgs,
    params: Vec<EnergyParam>,
    density: DensityArg,
    gravity: f64,
  },
}

// ---------------------------------------------------------------------------
// Command definition
// ---------------------------------------------------------------------------

const FLAG_COLUMN: usize = 28;
/// Default material density: water [t·m⁻³].
const DEFAULT_DENSITY_STR: &str = "1.0";
/// Default acceleration due to gravity: standard gravity on Earth g₀ [m·s⁻²].
const DEFAULT_GRAVITY_STR: &str = "9.80665";

fn help_line(flag: &str, title: &str) -> String {
  let flag = format!("--{}", flag);
  let spaces = " ".repeat(FLAG_COLUMN.saturating_sub(flag.len()).max(1));
  format!("  {}{}{}\n", text::bold(&flag), spaces, title)
}

fn selection_help<P: Parameter>(groups: &[Group<P>], all_title: &str) -> String {
  let mut s = format!("{}\n", text::bold(format!("{} of calculated parameters:", text::underline("Batch selection"))));
  s += &help_line("all", all_title);
  s += "  Or select a subset of parameters to compute (one or more options):\n";
  for g in groups {
    s += &help_line(g.flag, g.title);
  }
  s += &format!(
    "\n{}\n",
    text::bold(format!(
      "{} of calculated parameters (choose one or more specific parameters):",
      text::underline("Individual selection")
    ))
  );
  for p in P::ALL {
    s += &help_line(p.name(), p.title());
  }
  s
}

fn common_args() -> Vec<Arg> {
  vec![
    Arg::new("input_file")
      .short('i')
      .long("input-file")
      .value_name("file")
      .required(true)
      .help("Input elevation raster (DEM)"),
    Arg::new("output_prefix")
      .short('o')
      .long("output-prefix")
      .value_name("prefix")
      .required(true)
      .help("Prefix of the output GeoTIFF files (<prefix>_<parameter>.tif)"),
    Arg::new("degree")
      .short('d')
      .long("degree")
      .default_value("3")
      .value_parser(["3", "4"])
      .help("Specify the polynomial degree (3 or 4)"),
    Arg::new("jobs")
      .short('j')
      .long("jobs")
      .value_parser(clap::value_parser!(usize))
      .help("Specify the number of threads to use (if omitted, all available processors are used)"),
  ]
}

fn selection_args<P: Parameter>(groups: &[Group<P>]) -> Vec<Arg> {
  let mut args = vec![Arg::new("all")
    .short('a')
    .long("all")
    .help("Compute every parameter offered by this mode")
    .action(ArgAction::SetTrue)
    .hide(true)];
  for g in groups {
    args.push(Arg::new(g.flag).long(g.flag).help(g.title).action(ArgAction::SetTrue).hide(true));
  }
  for p in P::ALL {
    args.push(
      Arg::new(p.name())
        .long(p.name())
        .help(format!("Calculate parameter {}", p.title()))
        .action(ArgAction::SetTrue)
        .hide(true),
    );
  }
  args
}

fn geometry_args() -> Vec<Arg> {
  let mut args = common_args();
  args.push(
    Arg::new("partials")
      .short('p')
      .long("partials")
      .help("Output only partial derivatives and fitted elevation; disables all LSP outputs")
      .action(ArgAction::SetTrue),
  );
  args.extend(selection_args(geometry_params::GROUPS));
  args
}

fn energy_args() -> Vec<Arg> {
  let mut args = common_args();
  args.push(
    Arg::new("density")
      .short('r')
      .long("density")
      .visible_alias("rho")
      .value_name("value|raster")
      .allow_negative_numbers(true)
      .default_value(DEFAULT_DENSITY_STR)
      .hide_default_value(true)
      .help("Material density ρ in t·m⁻³ (e.g. 2.65 for siliceous rocks), or a path to a density raster with the same size as the DEM [default: 1.0 = water]"),
  );
  args.push(
    Arg::new("gravity")
      .short('g')
      .long("gravity")
      .value_name("value")
      .allow_negative_numbers(true)
      .value_parser(clap::value_parser!(f64))
      .default_value(DEFAULT_GRAVITY_STR)
      .hide_default_value(true)
      .help("Acceleration due to gravity g in m·s⁻² [default: 9.80665 = standard gravity on Earth]"),
  );
  args.extend(selection_args(energy::params::GROUPS));
  args
}

/// Examples of a mode followed by a pointer to the other mode.
/// Examples of a mode, a pointer to the other mode (indented under the examples)
/// and the title of the parameter list that follows.
fn examples(lines: &[String], other_mode: String, list_title: &str) -> String {
  let mut s = format!("{}\n", heading("Examples:"));
  for l in lines {
    s += &format!("  {}\n", l);
  }
  s += "\n";
  for l in other_mode.lines() {
    s += &format!("  {}\n", l);
  }
  format!("{}\n{}\n\n", s, text::bold(list_title))
}

const GEOMETRY_ABOUT: &str = "Geometric Land Surface Parameters in degrees, m⁻¹, m⁻², m⁻³ (default mode)";
const ENERGY_ABOUT: &str = "Geomorphic energies scaled by ρ·g, and disequilibrium indices";

fn geometry_help() -> String {
  let bin = bin_name();
  format!(
    "{}{}",
    examples(
      &[
        format!("{} -i dem.tif -o out --slope --kns --knc", bin),
        format!("{} -i dem.tif -o out --all", bin),
      ],
      format!(
        "Geomorphic energies and disequilibrium indices are calculated\nin the {} mode: {} energy --help",
        text::bold("energy"),
        bin
      ),
      "The following parameters can be calculated in the geometry mode:",
    ),
    selection_help(geometry_params::GROUPS, "Compute all geometric Land Surface Parameters (listed below)")
  )
}

fn energy_help() -> String {
  let bin = bin_name();
  format!(
    "{}{}\nEnergies are LGE_unit = ρ·g times a geometric quantity; with ρ in t·m⁻³ they are in kJ\nfor a unit volume of 1 m³ and a unit distance of 1 m (ISED and IGDED do not use ρ, g).\n",
    examples(
      &[
        format!("{} energy -i dem.tif -o out --PES --AE --CE1", bin),
        format!("{} energy -i dem.tif -o out --rho 2.65 --second --third", bin),
      ],
      format!(
        "Geometric parameters (slope, aspect, local relief, curvatures and their changes) are calculated\nin the {} mode: {} geometry --help",
        text::bold("geometry"),
        bin
      ),
      "The following energies and indices can be calculated in the energy mode:",
    ),
    selection_help(energy::params::GROUPS, "Compute all energies and indices (listed below)")
  )
}

/// File name of the running executable, as clap would print it.
fn bin_name() -> String {
  std::env::args_os()
    .next()
    .and_then(|a| Path::new(&a).file_name().map(|f| f.to_string_lossy().into_owned()))
    .unwrap_or_else(|| "lsp_calculator".to_string())
}

fn heading(title: &str) -> String {
  text::bold(text::underline(title))
}

/// Help layout of a mode: current mode, usage, options, then examples and parameters (after-help).
fn mode_template(mode: &str) -> String {
  format!(
    "{}\n\n{{about-with-newline}}\n{{usage-heading}} {{usage}}\n\n{}\n{{options}}{{after-help}}",
    text::badge(format!("CURRENT MODE: {}", mode)),
    heading("Options:")
  )
}

pub fn build_cli() -> Command {
  let bin = bin_name();
  let top_template = format!(
    "{}\n\n{{about-with-newline}}\n{{usage-heading}} {{usage}}\n\n{}\n{{subcommands}}\n\n\
     Without a command the tool runs in the {geometry} mode; its options and parameters are listed below.\n\
     For the {energy} mode run: {bin} energy --help\n\n{}\n{{options}}{{after-help}}",
    text::badge("CURRENT MODE: GEOMETRY (default)"),
    heading("Commands:"),
    heading("Options:"),
    geometry = text::bold("geometry"),
    energy = text::bold("energy"),
    bin = bin,
  );

  Command::new("Land Surface Parameters Calculator")
    .version(env!("CARGO_PKG_VERSION"))
    .author(AUTHORS)
    .about(GEOMETRY_ABOUT)
    .args_conflicts_with_subcommands(true)
    .args_override_self(true)
    .subcommand_negates_reqs(true)
    .disable_help_subcommand(true)
    .override_usage(format!("{} [COMMAND] -i <file> -o <prefix> <PARAMETERS>...", bin))
    .help_template(top_template)
    .args(geometry_args())
    .after_help(geometry_help())
    .subcommand(
      Command::new("geometry")
        .args_override_self(true)
        .about(GEOMETRY_ABOUT)
        .override_usage(format!("{} geometry -i <file> -o <prefix> <PARAMETERS>...", bin))
        .help_template(mode_template("GEOMETRY"))
        .args(geometry_args())
        .after_help(geometry_help()),
    )
    .subcommand(
      Command::new("energy")
        .args_override_self(true)
        .about(ENERGY_ABOUT)
        .override_usage(format!("{} energy -i <file> -o <prefix> <PARAMETERS>...", bin))
        .help_template(mode_template("ENERGY"))
        .args(energy_args())
        .after_help(energy_help()),
    )
}

// ---------------------------------------------------------------------------
// Parsing
// ---------------------------------------------------------------------------

fn parse_common(m: &ArgMatches) -> CommonArgs {
  CommonArgs {
    input_file: m.get_one::<String>("input_file").cloned().unwrap_or_default(),
    output_prefix: m.get_one::<String>("output_prefix").cloned().unwrap_or_default(),
    degree: m.get_one::<String>("degree").map_or(3, |d| d.parse().unwrap_or(3)),
    jobs: m.get_one::<usize>("jobs").copied(),
  }
}

/// Selected parameters in catalog order (deterministic output order).
fn parse_selection<P: Parameter>(m: &ArgMatches, groups: &[Group<P>]) -> Vec<P> {
  let all = m.get_flag("all");
  let from_groups: Vec<P> = groups
    .iter()
    .filter(|g| m.get_flag(g.flag))
    .flat_map(|g| g.members.iter().copied())
    .collect();
  P::ALL
    .iter()
    .copied()
    .filter(|p| all || m.get_flag(p.name()) || from_groups.contains(p))
    .collect()
}

pub fn parse_density(value: &str) -> Result<DensityArg, String> {
  match value.trim().parse::<f64>() {
    Ok(rho) if rho.is_finite() && rho > 0.0 => Ok(DensityArg::Value(rho)),
    Ok(rho) => Err(format!("Density must be a positive number (t·m⁻³), got {}", rho)),
    Err(_) if Path::new(value).is_file() => Ok(DensityArg::Raster(value.to_string())),
    Err(_) => Err(format!("Density '{}' is neither a number nor an existing raster file", value)),
  }
}

pub fn parse(matches: &ArgMatches) -> Result<Mode, String> {
  let no_selection = |example: &str, help: &str| {
    format!("No output selected. Select at least one parameter (e.g. {} or --all); see {}.", example, help)
  };

  match matches.subcommand() {
    Some(("energy", m)) => {
      let params = parse_selection(m, energy::params::GROUPS);
      if params.is_empty() {
        return Err(no_selection("--PES", "energy --help"));
      }
      let gravity = *m.get_one::<f64>("gravity").unwrap();
      if !(gravity.is_finite() && gravity > 0.0) {
        return Err(format!("Gravity must be a positive number (m·s⁻²), got {}", gravity));
      }
      let density = parse_density(m.get_one::<String>("density").unwrap())?;
      Ok(Mode::Energy { common: parse_common(m), params, density, gravity })
    }
    Some(("geometry", m)) => parse_geometry(m),
    Some((other, _)) => Err(format!("Unknown mode {}", other)),
    None => parse_geometry(matches),
  }
  .and_then(|mode| {
    if let Mode::Geometry { params, partials: false, .. } = &mode {
      if params.is_empty() {
        return Err(no_selection("--slope", "--help"));
      }
    }
    Ok(mode)
  })
}

fn parse_geometry(m: &ArgMatches) -> Result<Mode, String> {
  Ok(Mode::Geometry {
    common: parse_common(m),
    params: parse_selection(m, geometry_params::GROUPS),
    partials: m.get_flag("partials"),
  })
}
