//! Geometric Land Surface Parameters (units m⁻¹, m⁻², m⁻³, degrees).

use super::surface::Surface;
use crate::catalog::{parameters, Group};
use std::f64::consts::PI;

const DEG: f64 = 180.0 / PI;

parameters! {
  pub enum GeometryParam {
    // First order parameters
    Slope     => "slope",      "Slope";
    Aspect    => "aspect",     "Aspect";
    SinSlope  => "sin_slope",  "Sine of Slope";
    TanSlope  => "tan_slope",  "Tangent of Slope (gradient magnitude)";
    SinAspect => "sin_aspect", "Sine of Aspect";
    CosAspect => "cos_aspect", "Cosine of Aspect";
    Deltaz    => "deltaz",     "Local relief in a 5×5 window (geometric component of LGE)";
    // Basic trio of curvatures
    Kns => "kns", "Normal slope line (profile) curvature";
    Knc => "knc", "Normal contour (tangential) curvature";
    Tc  => "tc",  "Contour torsion";
    // Fully 3-D forms (normal sections along the surface)
    ZssDs     => "zss_ds",      "Second derivative of elevation along the surface slope line d²z/ds²";
    SinsCAbs  => "sins_c_abs",  "Absolute contour change of sine of slope |τc|·cos S";
    ZccDs     => "zcc_ds",      "Second derivative of elevation along the normal section in the contour direction (kn)c·cos S";
    KaCotsCos => "ka_cots_cos", "Second-order convergence term along the surface Ka·cot S·cos S";
    // Subforms of Basic trio
    Zss   => "zss",    "Second slope line derivative";
    Ts    => "ts",     "Slope line change of slope Ss";
    Zcc   => "zcc",    "Second contour derivative";
    Kpc   => "kpc",    "Projected contour curvature";
    Kgc   => "kgc",    "Geodesic contour curvature";
    Kps   => "kps",    "Projected slope line curvature";
    Kgs   => "kgs",    "Geodesic slope line curvature";
    SinsC => "sins_c", "Contour change of sine of slope";
    // Other gravity specific curvatures
    Kd     => "kd",      "Difference curvature";
    Ka     => "ka",      "Total accumulation curvature";
    KaCots => "ka_cots", "Second-order convergence term Ka·cot S";
    Kr     => "kr",      "Total ring curvature";
    Khe    => "khe",     "Horizontal excess curvature";
    Kve    => "kve",     "Vertical excess curvature";
    // Principal curvatures
    Kmax => "kmax", "Maximal curvature";
    Kmin => "kmin", "Minimal curvature";
    // Other gravity-invariant curvatures
    K     => "k",     "Gaussian curvature";
    El    => "el",    "Elevation laplacian";
    Ku    => "ku",    "Unsphericity curvature";
    Kmean => "kmean", "Mean curvature";
    Kc    => "kc",    "Casorati curvature";
    // Changes of curvatures
    Knss     => "knss",       "Slope line change of normal slope line curvature";
    ZsssDs   => "zsss_ds",    "Third derivative of elevation along the surface slope line d³z/ds³";
    Kncc     => "kncc",       "Contour change of normal contour curvature";
    Kncs     => "kncs",       "Slope line change of normal contour curvature";
    KncsDs   => "kncs_ds",    "Change of normal contour curvature along the surface slope line d(kn)c/ds";
    KaCotsDs => "ka_cots_ds", "Change of Ka·cot S along the surface slope line d(Ka cot S)/ds";
    KncCosDs    => "knc_cos_ds",     "Change of (kn)c·cos S along the surface slope line d((kn)c cos S)/ds";
    KncCosDc    => "knc_cos_dc",     "Change of (kn)c·cos S along the contour d((kn)c cos S)/dc";
    KaCotsCosDs => "ka_cots_cos_ds", "Change of Ka·cot S·cos S along the surface slope line d(Ka cot S cos S)/ds";
  }
}

use GeometryParam::*;

pub const GROUPS: &[Group<GeometryParam>] = &[
  Group {
    flag: "first",
    title: "First-order Land Surface Parameters",
    members: &[Slope, Aspect, SinSlope, TanSlope, SinAspect, CosAspect, Deltaz],
  },
  Group {
    flag: "second",
    title: "Second-order Land Surface Parameters",
    members: &[
      Kns, Knc, Tc, ZssDs, SinsCAbs, ZccDs, KaCotsCos, Zss, Ts, Zcc, Kpc, Kgc, Kps, Kgs, SinsC, Kd,
      Ka, KaCots, Kr, Khe, Kve, Kmax, Kmin, K, El, Ku, Kmean, Kc,
    ],
  },
  Group {
    flag: "third",
    title: "Third-order Land Surface Parameters",
    members: &[Knss, ZsssDs, Kncc, Kncs, KncsDs, KaCotsDs, KncCosDs, KncCosDc, KaCotsCosDs],
  },
  Group {
    flag: "for_segmentation",
    title: "Land Surface Parameters for Land Surface Segmentation",
    members: &[SinSlope, SinAspect, CosAspect, Kns, Knc, Tc, Knss, Kncc, Kncs],
  },
];

impl GeometryParam {
  /// Value of the parameter at a point.
  ///
  /// Gravity-specific parameters are 0.0 on a horizontal surface
  /// (see [`super::surface::FLAT_EPS`]).
  /// `relief` is the local relief z_max − z_min in the 5×5 window.
  pub fn value(self, s: &Surface, relief: f64) -> f64 {
    // Parameters dividing by sin S would give 0/0 on a horizontal surface.
    let flat_zero = |v: f64| if s.is_flat { 0.0 } else { v };

    match self {
      Slope => s.slope * DEG,
      Aspect => {
        let angle_deg = s.aspect * DEG;
        if angle_deg < 0.0 { angle_deg + 360.0 } else { angle_deg }
      }
      SinSlope => s.sin_slope,
      TanSlope => s.tan_slope,
      SinAspect => s.aspect.sin(),
      CosAspect => s.aspect.cos(),
      Deltaz => relief,

      Kns => s.kns,
      Knc => s.knc,
      Tc => s.tc,

      ZssDs => s.zss_ds,
      SinsCAbs => s.tc.abs() * s.cos_slope,
      ZccDs => s.zcc_ds,
      KaCotsCos => s.ka_cots_cos,

      Zss => s.kns / s.cos_slope.powi(3),
      Ts => s.kns / s.cos_slope,
      Zcc => s.knc / s.cos_slope,
      Kpc => flat_zero(s.knc / s.sin_slope),
      Kgc => s.kgc,
      Kps => flat_zero(s.tc / (s.sin_slope * s.cos_slope)),
      Kgs => flat_zero(s.tc * s.cos_slope / s.sin_slope),
      SinsC => s.tc * s.cos_slope,

      Kd => (s.kns - s.knc) / 2.0,
      Ka => s.kns * s.knc,
      KaCots => s.ka_cots,
      Kr => flat_zero(s.knc * s.kns - s.kmin * (s.knc + s.kns) + s.kmin * s.kmin),
      Khe => flat_zero(s.knc - s.kmin),
      Kve => flat_zero(s.kns - s.kmin),

      Kmax => s.kmax,
      Kmin => s.kmin,

      K => s.kmax * s.kmin,
      El => s.el,
      Ku => (s.kmax - s.kmin) / 2.0,
      Kmean => s.kmean,
      Kc => ((s.kmax.powi(2) + s.kmin.powi(2)) / 2.0).sqrt(),

      Knss => s.knss,
      ZsssDs => s.zsss_ds,
      Kncc => s.kncc,
      Kncs => s.kncs,
      KncsDs => s.kncs * s.cos_slope,
      KaCotsDs => s.ka_cots_ds,
      KncCosDs => s.knc_cos_ds,
      KncCosDc => s.knc_cos_dc,
      KaCotsCosDs => s.ka_cots_cos_ds,
    }
  }
}
