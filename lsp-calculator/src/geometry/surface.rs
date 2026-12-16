//! Local geometry of the land surface at a point, computed once from the
//! ten partial derivatives and shared by the `geometry` and `energy` modes.
//! Sign convention after Minár et al. (2020): convex forms are positive.

/// Threshold on tan²S below which the surface is treated as horizontal.
///
/// On a horizontal surface the slope-line and contour directions are
/// undefined, so all gravity-specific curvatures (and their changes) are
/// set to exactly 0.0 instead of returning NaN from 0/0.
pub const FLAT_EPS: f64 = 1e-20;

/// Partial derivatives of elevation, in the order returned by
/// `poly::poly_lsq_der_with_precomputed`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Derivatives {
  pub z: f64,
  pub zx: f64,
  pub zy: f64,
  pub zxx: f64,
  pub zxy: f64,
  pub zyy: f64,
  pub zxxx: f64,
  pub zxxy: f64,
  pub zxyy: f64,
  pub zyyy: f64,
}

impl Derivatives {
  pub fn from_slice(d: &[f64]) -> Option<Self> {
    match d {
      [z, zx, zy, zxx, zxy, zyy, zxxx, zxxy, zxyy, zyyy] => Some(Derivatives {
        z: *z, zx: *zx, zy: *zy,
        zxx: *zxx, zxy: *zxy, zyy: *zyy,
        zxxx: *zxxx, zxxy: *zxxy, zxyy: *zxyy, zyyy: *zyyy,
      }),
      _ => None,
    }
  }
}

/// Intermediate land surface quantities shared by all parameters.
#[derive(Debug, Clone, Copy)]
pub struct Surface {
  /// Fitted elevation z [m]
  pub z: f64,
  /// tan²S < FLAT_EPS
  pub is_flat: bool,
  /// Slope S [rad]
  pub slope: f64,
  pub sin_slope: f64,
  pub cos_slope: f64,
  /// tan S = |∇z|
  pub tan_slope: f64,
  /// Aspect as returned by atan2(−zx, −zy) [rad, −π..π]
  pub aspect: f64,

  /// Normal slope line (profile) curvature (k_n)_s [m⁻¹]
  pub kns: f64,
  /// Normal contour (tangential) curvature (k_n)_c [m⁻¹]
  pub knc: f64,
  /// Contour geodesic torsion (τ_g)_c [m⁻¹]
  pub tc: f64,

  /// Maximal / minimal principal curvature [m⁻¹]
  pub kmax: f64,
  pub kmin: f64,
  /// Mean curvature (k_max + k_min)/2 = ((k_n)_s + (k_n)_c)/2 [m⁻¹]
  pub kmean: f64,
  /// Elevation Laplacian as defined in PARAMETERS.md: −(zxx + zyy) [m⁻¹]
  pub el: f64,

  /// Geodesic contour curvature (k_g)_c = (k_p)_c · cos S = (k_n)_c / tan S [m⁻¹]:
  /// bending of the contour within the surface, i.e. the widening of the flow
  /// per unit surface length of the slope line.
  pub kgc: f64,
  /// Second-order convergence term K_a·cot S = (k_n)_s (k_n)_c / tan S [m⁻²]
  pub ka_cots: f64,

  /// Changes of curvatures (map distance) [m⁻²]
  pub knss: f64,
  pub kncc: f64,
  pub kncs: f64,

  /// ds z_ss = d(sin S)/ds = (k_n)_s · cos S [m⁻¹]
  pub zss_ds: f64,
  /// ds z_cc = (k_n)_c · cos S = sin S · (k_g)_c [m⁻¹]: second derivative along the
  /// normal section in the contour direction
  pub zcc_ds: f64,
  /// K_a·cot S·cos S = (k_g)_c · ds z_ss [m⁻²]
  pub ka_cots_cos: f64,
  /// ds z_sss = d(ds z_ss)/ds = (k_n)_ss · cos²S − (k_n)_s² · sin S [m⁻²]
  pub zsss_ds: f64,
  /// d(K_a cot S)/ds [m⁻³]
  pub ka_cots_ds: f64,
  /// d((k_n)_c cos S)/ds = cos²S · (k_n)_cs − K_a · sin S [m⁻²]
  pub knc_cos_ds: f64,
  /// d((k_n)_c cos S)/dc = cos S · (k_n)_cc − (k_n)_c · sin S · τ_c [m⁻²]
  /// (contour orientation as for (k_n)_cc)
  pub knc_cos_dc: f64,
  /// d(K_a cot S cos S)/ds = cos S · (d(K_a cot S)/ds − K_a · (k_n)_s) [m⁻³]
  pub ka_cots_cos_ds: f64,
}

impl Surface {
  pub fn new(d: &Derivatives) -> Self {
    let Derivatives { z, zx, zy, zxx, zxy, zyy, zxxx, zxxy, zxyy, zyyy } = *d;

    let zx2 = zx * zx;
    let zy2 = zy * zy;
    let zxy2 = zxy * zxy;
    let zx_zy = zx * zy;

    let m = zx2 + zy2;
    let p = 1.0 + m;

    let tan_slope = m.sqrt();
    let slope = tan_slope.atan();
    let sin_slope = slope.sin();
    let cos_slope = slope.cos();
    let aspect = (-zx).atan2(-zy);

    // Principal curvatures do not depend on the slope line direction
    // and are therefore well defined on a horizontal surface, too.
    let numerator1 = (1.0 + zy2) * zxx - 2.0 * zxy * zx_zy + (1.0 + zx2) * zyy;
    let term1 = numerator1 / (2.0 * p.powf(1.5));
    let term2 = (zxx * zyy - zxy2) / p.powi(2);
    let sqrt = (term1.powi(2) - term2).max(0.0).sqrt();
    let kmax = -term1 + sqrt;
    let kmin = -term1 - sqrt;
    let kmean = -term1;
    let el = -(zxx + zyy);

    let is_flat = m.is_nan() || m < FLAT_EPS;

    if is_flat {
      return Surface {
        z, is_flat, slope, sin_slope, cos_slope, tan_slope, aspect,
        kns: 0.0, knc: 0.0, tc: 0.0,
        kmax, kmin, kmean, el,
        kgc: 0.0, ka_cots: 0.0,
        knss: 0.0, kncc: 0.0, kncs: 0.0,
        zss_ds: 0.0, zcc_ds: 0.0, ka_cots_cos: 0.0, zsss_ds: 0.0, ka_cots_ds: 0.0,
        knc_cos_ds: 0.0, knc_cos_dc: 0.0, ka_cots_cos_ds: 0.0,
      };
    }

    // Substitutions A..P, see PARAMETERS.md (Third-Order Parameters)
    let a = zxy2 - zxx * zyy;
    let b = 2.0 * zx * (zxxy * zy + a) - zxxx * zy2 - zxyy * zx2;
    let c = 2.0 * zy * (zxyy * zx + a) - zxxy * zy2 - zyyy * zx2;
    let dd = zxy * (zxx + zyy);
    let e = -2.0 * (zx * (zxxy * zy + zxy2 + zxx.powi(2)) + dd * zy) - zxxx * zx2 - zxyy * zy2;
    let f = -2.0 * (zy * (zxyy * zx + zxy2 + zyy.powi(2)) + dd * zx) - zyyy * zy2 - zxxy * zx2;
    let k = 2.0 * zxy * zx_zy - zxx * zy2 - zyy * zx2; // numerator of knc
    let l = -zx2 * zxx - 2.0 * zxy * zx_zy - zy2 * zyy; // numerator of kns
    let n = zxx * zx + zxy * zy;
    let o = zyy * zy + zxy * zx;

    // Basic trio
    let kns = l / (m * p.powf(1.5));
    let knc = k / (m * p.sqrt());
    let tc = (zx_zy * (zxx - zyy) - zxy * (zx2 - zy2)) / (m * p);

    // Geodesic contour curvature (k_g)_c = (k_n)_c cos S / sin S
    let kgc = knc / tan_slope;

    // K_a·cot S = L·K / (M^(5/2) P²)
    let ka_cots = (k * l) / (p.powi(2) * m.powi(2) * tan_slope);

    // Changes of curvatures
    let bmp = b * m * p;
    let npmn = 2.0 * n * p + m * n;
    let cmpk = c * m * p - k * (2.0 * o * p + m * o);
    let p3 = p.powi(3);
    let m5_sqrt = m.powi(5).sqrt();

    let kncc_denominator = p3.sqrt() * m5_sqrt;
    let kncc = (zy * (bmp - k * npmn) - zx * cmpk) / kncc_denominator;
    let kncs = (zx * (k * npmn - bmp) - zy * cmpk) / kncc_denominator;

    let knss = (p * (zx * (2.0 * l * n - e * m) - zy * (f * m - 2.0 * l * o))
      + 3.0 * l * m * (zy * o + zx * n))
      / ((p3 * p * p).sqrt() * m5_sqrt);

    // 3-D forms (normal sections along the surface)
    let zss_ds = kns * cos_slope;
    let zcc_ds = knc * cos_slope;
    let ka_cots_cos = ka_cots * cos_slope;

    // ds z_sss = −(MP(E zx + F zy) + 2L²(1 + 3M)) / (√M⁵ √P⁷), written here with
    // N zx + O zy = −L; equal to knss·cos²S − kns²·sin S
    let zsss_ds = (-m * p * (e * zx + f * zy) + 2.0 * l * (1.0 + 3.0 * m) * (n * zx + o * zy))
      / (m5_sqrt * p3 * p.sqrt());

    // d(K_a cot S)/ds = −(MP(L(B zx + C zy) + K(E zx + F zy)) + K L²(5 + 9M)) / (M⁴ √P⁷)
    // in the downslope direction (same convention as knss, kncs, d³z/ds³).
    let ka_cots_ds = -(m * p * (l * (b * zx + c * zy) + k * (e * zx + f * zy))
      + k * l.powi(2) * (5.0 + 9.0 * m))
      / (m.powi(4) * p.powi(7).sqrt());

    // Changes of the 3-D concentration terms (d/ds = cos S · d/dl downslope,
    // dS/ds = (k_n)_s, dS/dc = τ_c)
    let knc_cos_ds = cos_slope * cos_slope * kncs - kns * knc * sin_slope;
    let knc_cos_dc = cos_slope * kncc - knc * sin_slope * tc;
    let ka_cots_cos_ds = cos_slope * (ka_cots_ds - kns * knc * kns);

    Surface {
      z, is_flat, slope, sin_slope, cos_slope, tan_slope, aspect,
      kns, knc, tc,
      kmax, kmin, kmean, el,
      kgc, ka_cots,
      knss, kncc, kncs,
      zss_ds, zcc_ds, ka_cots_cos, zsss_ds, ka_cots_ds,
      knc_cos_ds, knc_cos_dc, ka_cots_cos_ds,
    }
  }
}
