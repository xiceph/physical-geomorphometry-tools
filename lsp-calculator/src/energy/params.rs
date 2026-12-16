//! Geomorphic energies [kJ for a unit volume of 1 m³ and unit distance of 1 m,
//! with ρ in t·m⁻³] and disequilibrium indices [%].
//!
//! All energies are LGE_unit = ρ·g times a geometric quantity from
//! [`Surface`]; see PARAMETERS.md. Derivatives prefixed `dl` are taken with
//! respect to the map (2-D) distance, `ds` with respect to the surface (3-D)
//! arc length (d/ds = cos S · d/dl).

use crate::catalog::{parameters, Group};
use crate::geometry::surface::Surface;

parameters! {
  pub enum EnergyParam {
    // Basic energies
    Gge     => "GGE",    "Global Geomorphic Energy";
    Lge     => "LGE",    "Local Geomorphic Energy (ρ·g·Δz in a 5×5 window)";
    // First order
    Pes     => "PES",      "Basic flow energy (Potential Energy of Surface)";
    PesProj => "PES_proj", "Projected basic flow energy";
    // Second order
    Ae       => "AE",        "Acceleration energy";
    AePp     => "AE_pp",     "Partially projected acceleration energy";
    AeProj   => "AE_proj",   "Fully projected acceleration energy";
    Ce1      => "CE1",       "Concentration energy, first-order term";
    Ce1Pp    => "CE1_pp",    "Partially projected concentration energy, first-order term";
    Ce1Proj  => "CE1_proj",  "Fully projected concentration energy, first-order term";
    Ce2      => "CE2",       "Concentration energy, second-order term";
    Ce2Pp    => "CE2_pp",    "Partially projected concentration energy, second-order term";
    Ce2Proj  => "CE2_proj",  "Fully projected concentration energy, second-order term";
    Te       => "TE",        "Torsion energy";
    TePp     => "TE_pp",     "Partially projected torsion energy";
    TeProj   => "TE_proj",   "Fully projected torsion energy";
    Pese     => "PESe",      "PES excess (partially projected)";
    Pese3    => "PESe3",     "Fully 3-D PES excess";
    Pesd     => "PESD",      "Diffusion energy";
    Pesd3    => "PESD3",     "Fully 3-D diffusion energy";
    PesdProj => "PESD_proj", "Fully projected diffusion energy";
    Ipesc    => "IPESC",     "Integral curvature energy";
    // Third order (variation energies)
    Ave       => "AVE",          "Acceleration variation energy (jerk energy)";
    Cve1S     => "CVE1_s",       "First term of concentration variation energy along the surface slope line";
    Cve1SPp   => "CVE1_s_pp",    "Partially projected first term of concentration variation energy along the slope line";
    Cve1C     => "CVE1_c",       "First term of concentration variation energy along the contour";
    Cve1CPp   => "CVE1_c_pp",    "Partially projected first term of concentration variation energy along the contour";
    Cve2S     => "CVE2_s",       "Second term of concentration variation energy along the surface slope line";
    Cve2SPp   => "CVE2_s_pp",    "Partially projected second term of concentration variation energy along the slope line";
    // Disequilibrium indices
    Ised  => "ISED",  "Index of Slope Energy Disequilibrium";
    Igded => "IGDED", "Index of Gravity Discordant Energy Disequilibrium";
  }
}

use EnergyParam::*;

pub const GROUPS: &[Group<EnergyParam>] = &[
  Group { flag: "first", title: "First-order energy (PES)", members: &[Pes] },
  Group {
    flag: "second",
    title: "Fully 3-D second-order energies (AE, CE1, CE2, TE, PESe3)",
    members: &[Ae, Ce1, Ce2, Te, Pese3],
  },
  Group {
    flag: "third",
    title: "Fully 3-D third-order variation energies (AVE, CVE1_s, CVE1_c, CVE2_s)",
    members: &[Ave, Cve1S, Cve1C, Cve2S],
  },
  Group {
    flag: "energies",
    title: "Local energies (GGE, LGE, PES, PESe, PESD, PESD3, IPESC) and the partially and fully projected forms",
    members: &[
      Gge, Lge, Pes, PesProj, AePp, AeProj, Ce1Pp, Ce1Proj, Ce2Pp, Ce2Proj, TePp, TeProj, Pese, Pesd, Pesd3,
      PesdProj, Ipesc, Cve1SPp, Cve1CPp, Cve2SPp,
    ],
  },
  Group { flag: "indices", title: "Disequilibrium Indices", members: &[Ised, Igded] },
];

/// sin S below which the disequilibrium indices are not defined (NoData).
pub const INDEX_MIN_SIN_SLOPE: f64 = 1e-5;

/// Per-cell inputs other than the surface geometry.
#[derive(Debug, Clone, Copy)]
pub struct EnergyContext {
  /// ρ·g [kN·m⁻³]; `None` where the density raster is NoData.
  pub lge_unit: Option<f64>,
  pub z_min: f64,
  pub z_max: f64,
}

impl EnergyParam {
  /// Geometric factor that is multiplied by LGE_unit = ρ·g.
  /// `None` for parameters that are not of that form.
  pub fn geometric_factor(self, s: &Surface, z_min: f64, z_max: f64) -> Option<f64> {
    let cos = s.cos_slope;

    Some(match self {
      Gge => s.z,
      Lge => z_max - z_min,

      Pes => s.sin_slope,
      PesProj => s.tan_slope,

      // ds z_ss = (k_n)_s·cos S, (k_n)_s, dl z_ss = (k_n)_s / cos³S
      Ae => s.zss_ds,
      AePp => s.kns,
      AeProj => s.kns / cos.powi(3),
      // −ds z_cc = −(k_n)_c·cos S = −sin S·(k_g)_c, −(k_n)_c, −dl z_cc = −(k_n)_c / cos S
      Ce1 => -s.zcc_ds,
      Ce1Pp => -s.knc,
      Ce1Proj => -s.knc / cos,
      // −(k_g)_c·ds z_ss = −K_a cot S·cos S, −(k_p)_c·ds z_ss = −K_a cot S,
      // −(k_p)_c·dl z_ss = −K_a cot S / cos⁴S
      Ce2 => -s.ka_cots_cos,
      Ce2Pp => -s.ka_cots,
      Ce2Proj => -s.ka_cots / cos.powi(4),
      // |ds z_sc| = |τc|·cos S, |τc|, |dl z_sc| = |τc| / cos²S
      Te => s.tc.abs() * cos,
      TePp => s.tc.abs(),
      TeProj => s.tc.abs() / cos.powi(2),
      // 2k_d = (k_n)_s − (k_n)_c; AE + CE1 = ds z_ss − ds z_cc = 2k_d·cos S
      Pese => s.kns - s.knc,
      Pese3 => s.zss_ds - s.zcc_ds,
      // 2k_mean, Laplace–Beltrami ds z_ss + ds z_cc = 2k_mean·cos S, elevation laplacian
      Pesd => 2.0 * s.kmean,
      Pesd3 => 2.0 * s.kmean * cos,
      PesdProj => s.el,
      Ipesc => 2.0 * ((s.kmax.powi(2) + s.kmin.powi(2)) / 2.0).sqrt(),

      // Changes of the 3-D energies along the surface slope line (downslope) or the contour
      // (absolute value: the contour direction is arbitrary); _pp: changes of the partially
      // projected concentration terms
      Ave => s.zsss_ds,
      Cve1S => -s.knc_cos_ds,
      Cve1SPp => -s.kncs,
      Cve1C => s.knc_cos_dc.abs(),
      Cve1CPp => s.kncc.abs(),
      Cve2S => -s.ka_cots_cos_ds,
      Cve2SPp => -s.ka_cots_ds / cos,

      Ised | Igded => return None,
    })
  }

  /// Value of the parameter; `None` means NoData.
  pub fn value(self, s: &Surface, ctx: &EnergyContext) -> Option<f64> {
    match self {
      Ised => (s.sin_slope > INDEX_MIN_SIN_SLOPE)
        .then(|| 50.0 * ((s.kns - s.knc) / 2.0) / s.sin_slope),
      Igded => (s.sin_slope > INDEX_MIN_SIN_SLOPE)
        .then(|| 100.0 * s.tc.abs() * (s.cos_slope / s.sin_slope)),
      _ => {
        let factor = self.geometric_factor(s, ctx.z_min, ctx.z_max)?;
        Some(ctx.lge_unit? * factor)
      }
    }
  }
}
