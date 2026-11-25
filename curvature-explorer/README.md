# Land-surface curvature explorer

An interactive, browser-based tool for understanding land-surface curvatures at a single point of a sloping surface: what they mean geometrically and how they are related.

**Open the tool: [https://xiceph.github.io/physical-geomorphometry-tools/curvature-explorer/](https://xiceph.github.io/physical-geomorphometry-tools/curvature-explorer/)**

It is a single self-contained HTML file (`index.html`). There is nothing to install and no data to upload.

## What it shows

Four linked views of the same point. A single direction can be followed through all of them.

- **Surface patch** with a normal section at angle _α_, the principal directions (_k<sub>max</sub>_, _k<sub>min</sub>_), the slope line _s_, the contour _c_ and the normal _n_. The slope _S_ and the angle _θ_ are marked by arcs.
- **Mohr circle** of normal curvature and geodesic torsion, with optional layers: projections of _S_ and _C_, _k<sub>d</sub>_, _k<sub>u</sub>_ and 2*θ*, _k<sub>he</sub>_ and _k<sub>ve</sub>_, the share of convex directions, _K_, _K<sub>a</sub>_ and _K<sub>r</sub>_ as areas, the Pythagorean readings _K_ = _K<sub>a</sub>_ − _K<sub>r</sub>_ and _k<sub>u</sub>_<sup>2</sup> = _k<sub>d</sub>_<sup>2</sup> + _𝜏<sub>c</sub>_<sup>2</sup>, the Casorati curvature _k<sub>C</sub>_ with the shape index, and the pole.
- **Dupin indicatrix** (tangent plane seen from above, slope line pointing down) with the asymptotic directions.
- **Graph of normal curvature _k_(_α_)** with _k<sub>max</sub>_, _k<sub>min</sub>_, _k<sub>u</sub>_, the convex directions and the tangent of slope 2*𝜏<sub>c</sub>*.

The values of the curvatures are shown alongside, grouped and named as in the [LSP Calculator parameter list](../lsp-calculator/PARAMETERS.md). Each panel has an *Interpretation* section that explains what the current picture says.

## How to use

Set _k<sub>max</sub>_ and _k<sub>min</sub>_ (principal curvatures), the slope _S_, the slope line angle _θ_ and the section angle _α_ (both measured from the direction of _k<sub>max</sub>_) with the sliders. Switch the layers of the Mohr circle on and off with the check boxes. Drag the surface patch to rotate it. The *About* section at the bottom explains the geometry, the notation and the sources.

## Conventions

Positive curvature is convex. Angles _θ_ and _α_ are measured from the direction of _k<sub>max</sub>_. The contour torsion is _𝜏<sub>c</sub>_ = −_k<sub>u</sub>_ · sin 2*θ*, in agreement with the [LSP Calculator](../lsp-calculator/). The _𝜏_ axis of the Mohr circle points downward, so that the pole construction has the same orientation as the tangent plane seen from above and the Dupin indicatrix. Details are in the *About* section of the tool.

## Relation to the LSP Calculator

The [LSP Calculator](../lsp-calculator/) computes the curvatures and other land surface parameters for a real DEM. The explorer does not read DEMs. It uses the same notation and grouping and shows what the computed quantities mean and how they are linked.

## Run locally

Download `index.html` and open it in a web browser.

## How to cite

Feciskanin, R. (2026): Land-surface curvature explorer (interactive tool). Zenodo. DOI: [10.5281/zenodo.24526774](https://doi.org/10.5281/zenodo.24526774)

## Sources

Notation and definitions of the curvatures follow Minár et al. (2020)[^1]. The circle diagram for normal curvature and geodesic torsion is described by Nutbourne (1986)[^2] and Nutbourne & Martin (1988)[^3], and, including the classification of points, |K| as the square of a segment and the pole, by Lisle & Robinson (1995)[^4]. The Dupin indicatrix goes back to Dupin (1813)[^5], the shape index to Koenderink & van Doorn (1992)[^6] and the types of the point by the signs of the slope line and contour curvatures to Troeh (1965)[^7].

## License

MIT, see the [LICENSE](../LICENSE) of the repository.

[^1]: Minár, J., Evans, I. S., & Jenčo, M. (2020). A comprehensive system of definitions of land surface (topographic) curvatures, with implications for their application in geoscience modelling and prediction. Earth-Science Reviews, 211, 103414. https://doi.org/10.1016/j.earscirev.2020.103414
[^2]: Nutbourne, A. W. (1986). A circle diagram for differential geometry. In J. A. Gregory (Ed.), The Mathematics of Surfaces (pp. 59–72). Clarendon Press, Oxford.
[^3]: Nutbourne, A. W., & Martin, R. R. (1988). Differential Geometry Applied to Curve and Surface Design, Vol. 1: Foundations. Ellis Horwood, Chichester.
[^4]: Lisle, R. J., & Robinson, J. M. (1995). The Mohr circle for curvature and its application to fold description. Journal of Structural Geology, 17(5), 739–750. https://doi.org/10.1016/0191-8141(94)00089-I
[^5]: Dupin, C. (1813). Développements de géométrie. Courcier, Paris.
[^6]: Koenderink, J. J., & van Doorn, A. J. (1992). Surface shape and curvature scales. Image and Vision Computing, 10(8), 557–564. https://doi.org/10.1016/0262-8856(92)90076-F
[^7]: Troeh, F. R. (1965). Landform equations fitted to contour maps. American Journal of Science, 263(7), 616–627. https://doi.org/10.2475/ajs.263.7.616
