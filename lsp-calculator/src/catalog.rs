//! Parameter catalogs shared by the CLI, the calculators and the docs.

/// A selectable output raster (one GeoTIFF per parameter).
pub trait Parameter: Copy + PartialEq + std::fmt::Debug + Send + Sync + 'static {
  /// All parameters in the order they are listed in help and written to disk.
  const ALL: &'static [Self];
  /// CLI flag name (without `--`) and output file suffix.
  fn name(self) -> &'static str;
  /// Human readable title.
  fn title(self) -> &'static str;
}

/// (name, title) pairs of the selected parameters, for printing and writing.
pub fn describe<P: Parameter>(params: &[P]) -> Vec<(&'static str, &'static str)> {
  params.iter().map(|p| (p.name(), p.title())).collect()
}

/// Batch selection flag (e.g. `--first`) selecting several parameters.
pub struct Group<P: 'static> {
  pub flag: &'static str,
  pub title: &'static str,
  pub members: &'static [P],
}

/// Defines a parameter enum together with its CLI names and titles.
macro_rules! parameters {
  (
    $(#[$meta:meta])*
    pub enum $enum:ident {
      $( $variant:ident => $name:literal, $title:literal; )*
    }
  ) => {
    $(#[$meta])*
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
    pub enum $enum { $( $variant ),* }

    impl $crate::catalog::Parameter for $enum {
      const ALL: &'static [Self] = &[ $( Self::$variant ),* ];
      fn name(self) -> &'static str { match self { $( Self::$variant => $name ),* } }
      fn title(self) -> &'static str { match self { $( Self::$variant => $title ),* } }
    }
  };
}
pub(crate) use parameters;
