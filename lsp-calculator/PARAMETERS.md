# Land Surface Parameters

This page provides a list of Land Surface Parameters (LSPs) calculated by the `Land Surface Parameters Calculator` tool, along with detailed descriptions of each parameter's characteristics and equations.

All presented LSPs are local characteristics that can be defined (using differential geometry) in an infinitely small neighborhood of a given point. Most of them are functions of directional derivatives (changes) of elevation (zero-order characteristics) along the slope line and the contour line. LSPs are categorised into subsets based on the maximum order of derivatives used for their calculation. We denote the partial derivatives of the elevation z as follows: $z_x = \frac{\partial z}{\partial x}$, $z_y = \frac{\partial z}{\partial y}$, $z_{xx} =\frac{\partial^2 z}{\partial x^2}$, $z_{xy} =\frac{\partial^2 z}{\partial x \partial y}$, $z_{yy} =\frac{\partial^2 z}{\partial y^2}$, $z_{xxx} =\frac{\partial^3 z}{\partial x^3}$, $z_{xxy} =\frac{\partial^3 z}{\partial x^2 \partial y}$, $z_{xyy} =\frac{\partial^3 z}{\partial x \partial y^2}$, $z_{yyy} =\frac{\partial^3 z}{\partial y^3}$.

The tool has two modes. The default **`geometry`** mode (also `lsp_calculator geometry`) computes the geometric parameters described in the sections _First-Order_, _Second-Order_ and _Third-Order Parameters_. The **`energy`** mode (`lsp_calculator energy`) computes the _Geomorphic Energies_ and _Disequilibrium Indices_.

Derivatives along the slope line are taken downslope. The prefix $dl$ denotes a derivative with respect to the unit **map (2-D)** distance $l$, and the prefix $ds$ a derivative with respect to the unit **surface (3-D) arc length** $s$ measured along the slope line; the two are related by $\frac{d}{ds} = \cos S \, \frac{d}{dl}$. Along the (horizontal) contour line $ds = dl$ for first derivatives.

**Sign convention.** Following Minár et al. (2020)[^1], curvatures and the derivatives built from them are positive on convex forms. Elevation is therefore differentiated as a descent: ${}_{ds}z_s = \sin S$ and ${}_{dl}z_s = \tan S$ are non-negative, and the higher derivatives have the opposite sign to the ordinary derivatives of $z$, e.g. $\nabla^2 z = -(z_{xx} + z_{yy})$. The symbols $d^2z/ds^2$ and $d^3z/ds^3$ in the parameter titles denote ${}_{ds}z_{ss}$ and ${}_{ds}z_{sss}$ in this sense.

**Horizontal surface.** Where the fitted surface is exactly horizontal ($\tan^2 S < 10^{-20}$), the slope line and contour directions are undefined. All gravity-specific parameters (curvatures, their changes and the energies built from them) are then set to 0 instead of being undefined; gravity-invariant curvatures ($k_{max}$, $k_{min}$, $K$, $k_{mean}$, $k_u$, $k_C$, $\nabla^2 z$) are computed as usual. $ISED$ and $IGDED$ are written as NoData where $\sin S \le 10^{-5}$.

## First-Order Parameters

Local first-order geomorphometric characteristics are those that can be defined using directional derivatives at a point, and their definition relies solely on the first partial derivatives of the elevation field $z_x$, $z_y$.

### Slope, Slope gradient – _S_

The slope gradient at a given point on a surface is defined as the angle between the tangent to the surface at that point (in the direction of the slope line) and the horizontal plane.

```math
S = \text{atan} \left( \sqrt{z_x^2 + z_y^2} \right)
```

#### Sine of Slope – sin _S_

The sine of the slope _S_ quantifies the potential gravitational energy per unit mass that can be converted into kinetic energy driving surface flows; ${}_{ds}z_s = \sin S$. Geometric part of $PES$.

#### Tangent of Slope – tan _S_

Magnitude of the elevation gradient, i.e. the descent per unit map distance. Geometric part of $PES_{proj}$.

```math
\tan S = \sqrt{z_x^2 + z_y^2} = {}_{dl}z_s
```

### Aspect – _A_

Aspect is the orientation of a slope (in the direction of descent), which indicates the direction of gravitational flows. It is the horizontal angle that depends on the orientation of the axes, traditionally measured clockwise from north. When using the easting-northing axes, the equation is (using the `atan2` function to determine the correct quadrant of the angle):

```math
A = \text{atan2}(-z_x, -z_y)
```

Due to the circular nature of aspect data, sine and cosine of the aspect are sometimes used for analysis (e.g., segmentation).

#### Sine of Aspect – sin _A_

The sine of the aspect _A_ is the _x_ (east) component of the unit vector pointing in the direction of steepest descent, $\sin A = -z_x / \sqrt{z_x^2 + z_y^2}$ (eastness).

#### Cosine of Aspect – cos _A_

The cosine of the aspect _A_ is the _y_ (north) component of the unit vector pointing in the direction of steepest descent, $\cos A = -z_y / \sqrt{z_x^2 + z_y^2}$ (northness).

### Local relief in a 5×5 window – _Δz_

Elevation range in the 5×5 moving window, in $m$ (computed from the elevations, not from derivatives). Geometric part of $LGE$.

```math
\Delta z = z_{max} - z_{min}
```

## Second-Order Parameters

Local second-order geomorphometric characteristics are defined by both the first ($z_x$, $z_y$) and second ($z_{xx}$, $z_{xy}$, $z_{yy}$) partial derivatives of the elevation field. Most second-order characteristics describe the spatial changes in first-order characteristics. The vast majority of them describe various forms of surface curvature.

**Land surface curvatures** (LSC) represent a somewhat heterogeneous set of second-order geomorphometric characteristics, expressing curvature in different ways. A thorough analysis of this set of characteristics, in terms of their definition, calculation, and interpretation, was conducted in the work of Minár et al. (2020)[^1]. Here, we build on the latest version of this system.

![LSC](./LSC_github.png)

**Interactive explanation.** The geometric meaning of the curvatures and the relations between them (normal section, Mohr circle, Dupin indicatrix, gravity-specific curvatures) can be explored in the [Land-surface curvature explorer](https://xiceph.github.io/physical-geomorphometry-tools/curvature-explorer/), which uses the notation and grouping of this list ([description](../curvature-explorer/)).

### Normal slope line (profile) curvature – (_k<sub>n</sub>_)_<sub>s</sub>_

Change of sine of slope (flow energy) in direction of slope line. Expression of energy of flow acceleration (change of flow energy per unit map distance). 

```math
(k_n)_s = -\frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{(z_x^2 + z_y^2) \sqrt{(1 + z_x^2 + z_y^2)^3}}
```

### Second derivative of elevation along the surface slope line – _d²z/ds²_

Change of sine of slope (flow energy) per unit surface (3-D) arc length of the slope line. Geometric part of the fully 3-D acceleration energy $AE$. Unit $m^{-1}$.

```math
{}_{ds}z_{ss} = \frac{d \sin S}{ds} = (k_n)_s \cdot \cos S = -\frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{(z_x^2 + z_y^2) (1 + z_x^2 + z_y^2)^2}
```

### Normal contour (tangential) curvature – (_k<sub>n</sub>_)_<sub>c</sub>_

Divergence of slope lines multiplied by sine of slope, $(k_n)_c = (k_p)_c \cdot \sin S$. Expression of the energy of flow concentration per unit map distance (geometric part of $CE1_{pp}$).

```math
(k_n)_c = -\frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{(z_x^2 + z_y^2) \sqrt{1 + z_x^2 + z_y^2}}
```

### Contour torsion – _𝜏<sub>c</sub>_

Change of slope in direction of contour line. Total measure of gravity discordant curvature contained in principal curvatures (_k<sub>max</sub>_ and _k<sub>min</sub>_) but not in gravity principal curvatures (_k<sub>n</sub>_)_<sub>s</sub>_ and (_k<sub>n</sub>_)_<sub>c</sub>_. 

```math
𝜏_c = \frac{z_x z_y (z_{xx} - z_{yy}) - z_{xy} (z_x^2 - z_y^2)}{(z_x^2 + z_y^2) \ (1 + z_x^2 + z_y^2)}
```

### Absolute contour change of sine of slope – |_𝜏<sub>c</sub>_| cos _S_

Magnitude of the change of sine of slope in the contour direction, $|{}_{ds}z_{sc}|$. Geometric part of the torsion energy $TE$.

```math
|𝜏_c| \cdot \cos S = \left| \frac{z_x z_y (z_{xx} - z_{yy}) - z_{xy} (z_x^2 - z_y^2)}{(z_x^2 + z_y^2) \ (1 + z_x^2 + z_y^2)^{\frac{3}{2}}} \right|
```

### Second derivative of elevation along the normal section in the contour direction – _<sub>ds</sub>z<sub>cc</sub>_

Second derivative of elevation (descent) with respect to the surface arc length along the normal section in the contour direction. Geometric part of the concentration energy $CE1$. Unit $m^{-1}$.

```math
{}_{ds}z_{cc} = (k_n)_c \cdot \cos S = \sin S \cdot (k_g)_c = -\frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{(z_x^2 + z_y^2)(1 + z_x^2 + z_y^2)}
```

### Second-order convergence term along the surface – _K<sub>a</sub>_ cot _S_ cos _S_

Change of acceleration energy due to convergence per unit surface length of the slope line. Geometric part of the second-order term of concentration energy $CE2$. Unit $m^{-2}$.

```math
K_a \cot S \cdot \cos S = (k_g)_c \cdot {}_{ds}z_{ss} = \frac{(z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2)(z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2)}{\sqrt{(1 + z_x^2 + z_y^2)^5} \sqrt{(z_x^2 + z_y^2)^5}}
```

### Second slope line derivative – _z<sub>ss</sub>_

Change of tangent of slope in direction of slope line, expressing projected energy of flow acceleration (geometric part of $AE_{proj}$).

```math
z_{ss} = {}_{dl}z_{ss} = \frac{(k_n)_s}{\cos^3 S} = -\frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{z_x^2 + z_y^2}
```

### Slope line change of slope – _S<sub>s</sub>_

Change of slope along the slope line per unit map distance; listed as slope line torsion in Minár et al. (2020). Unit $rad \cdot m^{-1}$.

```math
S_s = \frac{(k_n)_s}{\cos S}
```

### Second contour derivative – _z<sub>cc</sub>_

Projection of the energy of flow concentration to the map (geometric part of $CE1_{proj}$).

```math
z_{cc} = {}_{dl}z_{cc} = \frac{(k_n)_c}{\cos S} = -\frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{z_x^2 + z_y^2}
```

### Projected contour (plan) curvature – (_k<sub>p</sub>_)_<sub>c</sub>_

Divergence of slope lines → divergence of gravity flow: the relative widening of the flow per unit map length. The curvature of the contour line in the horizontal plane.

```math
(k_p)_c = \frac{(k_n)_c}{\sin S}
```

### Geodesic contour curvature – (_k<sub>g</sub>_)_<sub>c</sub>_

Divergence of slope lines per unit surface length (3-D form of $(k_p)_c$).

```math
(k_g)_c = (k_p)_c \cdot \cos S = \frac{(k_n)_c}{\tan S} = -\frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{\sqrt{(z_x^2 + z_y^2)^3} \sqrt{1 + z_x^2 + z_y^2}}
```

### Projected slope line curvature (rotor) – (_k<sub>p</sub>_)_<sub>s</sub>_

Curvature of slope lines in the map. Change of aspect in the direction of the slope line. A measure of flow line twisting. 

```math
(k_p)_s = \frac{\tau_c}{(\sin S \cdot \cos S)}
```

### Geodesic slope line curvature – (_k<sub>g</sub>_)_<sub>s</sub>_

Turning of slope lines within the surface (3-D form of $(k_p)_s$). Not identical to $(k_g)_s$ in Minár et al. (2020).

```math
(k_g)_s = (k_p)_s \cdot \cos^2 S = \frac{\tau_c \cdot \cos S}{\sin S} = \frac{z_x z_y (z_{xx} - z_{yy}) - z_{xy} (z_x^2 - z_y^2)}{\sqrt{(z_x^2 + z_y^2)^3} \, (1 + z_x^2 + z_y^2)}
```

### Contour change of sine of slope – (sin _S_)_<sub>c</sub>_

General expression of gravity discordant (twisting) energy of flow (change of flow energy in contour direction).

```math
(\sin S)_c = \tau_c \cdot \cos S
```

### Difference curvature – _k<sub>d</sub>_

Expression of summary energetic effect of profile and tangential curvature on energy of gravity flow (local excess of flow energy).

```math
k_d = \frac{(k_n)_s - (k_n)_c}{2}
```

### Total accumulation curvature – _K<sub>a</sub>_

Product of gravity principal curvatures (_k<sub>n</sub>_)_<sub>s</sub>_ and (_k<sub>n</sub>_)_<sub>c</sub>_, expression of simplicity (linearity) in at least one of the gravity-principal directions.

```math
K_a = (k_n)_s \cdot (k_n)_c
```

### Second-order convergence term – _K<sub>a</sub>_ cot _S_

Change of acceleration energy due to convergence per unit map length. Geometric part of $CE2_{pp}$. Unit $m^{-2}$.

```math
K_a \cot S = \frac{(k_n)_s \cdot (k_n)_c}{\tan S} = \frac{(z_{xx} z_y^2 - 2 z_{xy} z_x z_y + z_{yy} z_x^2)(z_{xx} z_x^2 + 2 z_{xy} z_x z_y + z_{yy} z_y^2)}{(1 + z_x^2 + z_y^2)^2 \sqrt{(z_x^2 + z_y^2)^5}}
```

### Total ring curvature – _K<sub>r</sub>_

Square of the contour torsion _𝜏<sub>c</sub>_, product of vertical and horizontal excess curvature _k<sub>ve</sub>_ and _k<sub>he</sub>_. Measure of flow line twisting.

```math
K_r = (k_n)_c \cdot (k_n)_s - k_{\text{min}} \cdot ((k_n)_c + (k_n)_s) + {k_\text{min}}^2
```

### Horizontal excess curvature – _k<sub>he</sub>_

Partial measure of gravity discordant curvature expressing difference between basic plan curvature (_k<sub>n</sub>_)_<sub>c</sub>_ (also known as tangential curvature) and minimal curvature _k<sub>min</sub>_.

```math
k_{he} = (k_n)_c - k_{\text{min}}
```

### Vertical excess curvature – _k<sub>ve</sub>_

Partial measure of gravity discordant curvature expressing difference between basic profile curvature (_k<sub>n</sub>_)_<sub>s</sub>_ and minimal curvature _k<sub>min</sub>_.

```math
k_{ve} = (k_n)_s - k_{\text{min}}
```

### Maximal curvature – _k<sub>max</sub>_

Maximal curvature of a normal section at a given point, determining the first of the principal directions of surface deformation.

```math
k_{\text{max}} = - \frac{(1 + z_y^2) z_{xx} - 2 z_{xy} z_x z_y + (1 + z_x^2) z_{yy}}{2\sqrt{(1 + z_x^2 + z_y^2)^{3}}} + \sqrt{\left(\frac{(1 + z_y^2) z_{xx} - 2 z_{xy} z_x z_y + (1 + z_x^2) z_{yy}}{2\sqrt{(1 + z_x^2 + z_y^2)^{3}}}\right)^2 - \frac{z_{xx} z_{yy} - z_{xy}^2}{(1 + z_x^2 + z_y^2)^2}}
```

### Minimal curvature – _k<sub>min</sub>_

Minimal curvature of a normal section at a given point, determining the second of the principal directions of surface deformation.

```math
k_{\text{min}} = - \frac{(1 + z_y^2) z_{xx} - 2 z_{xy} z_x z_y + (1 + z_x^2) z_{yy}}{2 \sqrt{(1 + z_x^2 + z_y^2)^{3}}} - \sqrt{\left(\frac{(1 + z_y^2) z_{xx} - 2 z_{xy} z_x z_y + (1 + z_x^2) z_{yy}}{2\sqrt{(1 + z_x^2 + z_y^2)^{3}}}\right)^2 - \frac{z_{xx} z_{yy} - z_{xy}^2}{(1 + z_x^2 + z_y^2)^2}}
```

### Gaussian curvature – _K_

Product of principal curvatures _k<sub>max</sub>_ and _k<sub>min</sub>_, expression of simplicity (linearity) in at least one of the principal directions. The only intrinsic curvature (detectable by a 2D observer) of the land surface.

```math
K = k_{\text{max}} \cdot k_{\text{min}}
```

### Elevation laplacian – _∇²z_

Twice the mean of the second derivatives of elevation with respect to the map distance over all directions (the sum of two orthogonal ones). Map projection of diffusion energy of surface adequately describing the change of elevation with time (geometric part of $PESD_{proj}$).

```math
∇²z = {}_{dl}z_{ss} + {}_{dl}z_{cc} = \frac{(k_n)_s}{\cos^3 S} + \frac{(k_n)_c}{\cos S} = -(z_{xx} + z_{yy})
```

### Unsphericity curvature – _k<sub>u</sub>_

Difference of _k<sub>max</sub>_ and _k<sub>min</sub>_ expressing how far a surface is from a sphere (surface with minimal surface energy). Measure of general curvature anisotropy.

```math
k_u = \frac{k_{\text{max}} - k_{\text{min}}}{2}
```

### Mean curvature – _k<sub>mean</sub>_

Mean of all normal curvatures. Measure of diffusion energy (potential local energy on the land surface applicable to diffusion).

```math
k_{\text{mean}} = \frac{(k_n)_s + (k_n)_c}{2} = \frac{k_{\text{max}} + k_{\text{min}}}{2}
```

### Casorati curvature – _k<sub>C</sub>_

Measure of general curvedness of a surface, regardless of the sign of curvature (general nonlinearity) and integral expression of energies of all curvatures.

```math
k_C = \sqrt{\frac{k_{\text{max}}^2 + k_{\text{min}}^2}{2}}
```

## Third-Order Parameters

Local geomorphometric characteristics of the third order are defined by the first, second, and third partial derivatives of the elevation field. Since most second-order characteristics are referred to as curvatures, third-order characteristics, which describe their spatial variations, are termed changes of curvatures.

Due to the increased complexity of mathematical relationships in third-order parameters, we use the following substitutions for recurring elements (Minár et al., 2013)[^3]:
```math
A = z_{xy}^2 - z_{xx} z_{yy}
```

```math
B = 2 z_x (z_{xxy} z_y + A) - z_{xxx} z_y^2 - z_{xyy} z_x^2 
```

```math
C = 2 z_y (z_{xyy} z_x + A) - z_{xxy} z_y^2  - z_{yyy} z_x^2 
```

```math
D = z_{xy} (z_{xx} + z_{yy})
```

```math
E = -2 (z_x (z_{xxy} z_y + z_{xy}^2 + z_{xx}^2)+ D z_y) - z_{xxx} z_x^2 - z_{xyy} z_y^2 
```

```math
F = -2 (z_y (z_{xyy} z_x + z_{xy}^2 + z_{yy}^2)+ D z_x) - z_{yyy} z_y^2 - z_{xxy} z_x^2 
```

```math
G = z_y^2 - z_x^2
```

```math
H = z_{xx} - z_{yy}
```

```math
I = z_{xxy} G+2 z_{xy} (z_{xy} z_y-z_{xx} z_x) + (z_{xx} z_y+z_{xy} z_x) H +z_x z_y (z_{xxx}-z_{xyy})
```

```math
J = z_{xyy} G+2 z_{xy} (z_{yy} z_y-z_{xy} z_x) + (z_{xy} z_y+z_{yy} z_x) H +z_x z_y (z_{xxy}-z_{yyy})
```

```math
K = 2 z_{xy} z_x z_y-z_{xx} z_y^2-z_{yy} z_x^2
```

```math
L = -  2 z_{xy} z_x z_y-z_{yy} z_y^2-z_{xx} z_x^2
```

```math
M = z_x^2+z_y^2
```

```math
N = z_{xx} z_x+z_{xy} z_y
```

```math
O = z_{yy} z_y+z_{xy} z_x
```

```math
P = 1+M
```

```math
R = z_x z_y H+z_{xy} G
```

```math
T = z_x z_y (z_{xx} - z_{yy}) - z_{xy} (z_x^2 - z_y^2)
```

With these substitutions $\tau_c = T / (MP)$. The changes of the 3-D concentration terms below use $\frac{dS}{ds} = (k_n)_s$ along the slope line and $\frac{dS}{dc} = \tau_c$ along the contour.

### Contour change of normal contour curvature – (_k<sub>n</sub>_)_<sub>cc</sub>_

Expression of change of energy of flow concentration in contour direction; its magnitude is the geometric part of $CVE1_{c,pp}$.

```math
(k_n)_{cc} = \frac {z_y \left( BMP - K(2NP + MN)\right) - z_x \left( CMP - K(2OP + MO) \right)}{\sqrt{P^3} \sqrt{M^5}}
```

### Slope line change of normal contour curvature – (_k<sub>n</sub>_)_<sub>cs</sub>_

Expression of downstream change of energy of flow concentration per unit map distance (geometric part of $CVE1_{s,pp}$).

```math
(k_n)_{cs} = \frac {z_x \left( K(2NP + MN) - BMP \right) - z_y \left( CMP - K(2OP + MO) \right)}{\sqrt{P^3} \sqrt{M^5}}
```

### Slope line change of normal slope line curvature – (_k<sub>n</sub>_)_<sub>ss</sub>_

Expression of downstream change of energy of flow acceleration (jerk or jolt).

```math
(k_n)_{ss} = \frac {P (z_x \left(2LN - EM \right) - z_y \left( FM - 2 LO \right)) + 3LM(z_y O + z_x N)}{\sqrt{P^5} \sqrt{M^5}}
```

### Third derivative of elevation along the surface slope line – _d³z/ds³_

Change of ${}_{ds}z_{ss}$ along the surface slope line; geometric part of $AVE$. Unit $m^{-2}$.

```math
{}_{ds}z_{sss} = \frac{d \, {}_{ds}z_{ss}}{ds} = - \frac{MP(E z_x + F z_y) + 2L^2 (1 + 3M)}{\sqrt{M^5} \sqrt{P^7}}
```

### Change of normal contour curvature along the surface slope line – _d(k<sub>n</sub>)<sub>c</sub>/ds_

Change of the normal contour curvature along the surface slope line. Unit $m^{-2}$.

```math
\frac{d(k_n)_c}{ds} = (k_n)_{cs} \cdot \cos S = \frac {z_x \left( K(2NP + MN) - BMP \right) - z_y \left( CMP - K(2OP + MO) \right)}{\sqrt{M^5} \, P^2}
```

### Change of convergence-acceleration energy along the surface slope line – _d(K<sub>a</sub> cot S)/ds_

Change of $K_a \cot S$ along the surface slope line; divided by $\cos S$ it is the geometric part of $CVE2_{s,pp}$. Unit $m^{-3}$.

```math
\frac{d(K_a \cot S)}{ds} = -\frac{MP\left(L(B z_x + C z_y) + K(E z_x + F z_y)\right) + K L^2 (5 + 9M)}{M^4 \sqrt{P^7}}
```

### Change of (_k<sub>n</sub>_)<sub>c</sub> cos _S_ along the surface slope line – _d((k<sub>n</sub>)<sub>c</sub> cos S)/ds_

Change of ${}_{ds}z_{cc}$ along the surface slope line; geometric part of $CVE1_s$. Unit $m^{-2}$.

```math
\frac{d\left((k_n)_c \cos S\right)}{ds} = \cos^2 S \cdot (k_n)_{cs} - K_a \sin S = \frac{z_x \left( K(2NP + MN) - BMP \right) - z_y \left( CMP - K(2OP + MO) \right) - KLM}{\sqrt{M^5} \sqrt{P^5}}
```

### Change of (_k<sub>n</sub>_)<sub>c</sub> cos _S_ along the contour – _d((k<sub>n</sub>)<sub>c</sub> cos S)/dc_

Change of ${}_{ds}z_{cc}$ along the contour (oriented as for $(k_n)_{cc}$); its magnitude is the geometric part of $CVE1_c$. Unit $m^{-2}$.

```math
\frac{d\left((k_n)_c \cos S\right)}{dc} = \cos S \cdot (k_n)_{cc} - (k_n)_c \sin S \cdot \tau_c = \frac{z_y \left( BMP - K(2NP + MN)\right) - z_x \left( CMP - K(2OP + MO) \right) - KTM}{\sqrt{M^5} \, P^2}
```

### Change of _K<sub>a</sub>_ cot _S_ cos _S_ along the surface slope line – _d(K<sub>a</sub> cot S cos S)/ds_

Change of $K_a \cot S \cos S$ along the surface slope line; geometric part of $CVE2_s$. Unit $m^{-3}$.

```math
\frac{d\left(K_a \cot S \cos S\right)}{ds} = \cos S \left( \frac{d(K_a \cot S)}{ds} - K_a (k_n)_s \right) = -\frac{MP\left(L(B z_x + C z_y) + K(E z_x + F z_y)\right) + K L^2 (5 + 10M)}{M^4 P^4}
```

[^1]: Minár, J., Evans, I. S., & Jenčo, M. (2020). A comprehensive system of definitions of land surface (topographic) curvatures, with implications for their application in geoscience modelling and prediction. Earth-Science Reviews, 211, 103414. https://doi.org/10.1016/j.earscirev.2020.103414

## Geomorphic Energies

Computed in the `energy` mode. Geomorphic energies express the physical interpretation of geomorphometric variables in terms of potential geomorphic work (Minár et al., 2024)[^2]. Each of them is the unit local geomorphic energy $LGE_{unit}$ multiplied by one of the geometric parameters above (its geomorphometric component):

```math
LGE_{unit} = \rho \cdot g
```

where $\rho$ is the material density in $t \cdot m^{-3}$ (1.0 for water by default, e.g. 2.65 for siliceous rocks; a number or a raster) and $g$ the acceleration due to gravity in $m \cdot s^{-2}$ (9.80665 by default). Following Minár et al. (2024), the energies refer to the unit volume $V = 1\ m^3$ and the unit distance $ds = 1\ m$ raised to the order of the defining derivative ($ds^{ord}$), so they are in $kJ$. Energies containing a product of two curvatures ($CE2$, $CVE2_s$ and their other forms) are in $kJ \cdot m^{-1}$.

### Three forms of the same quantity

Most energies are given in three forms. The **fully projected** form (suffix $_{proj}$) uses the derivatives with respect to the map distance $dl$. The **partially projected** form (suffix $_{pp}$) uses the curvatures, with their change referred to the map distance, as in Minár et al. (2020, 2024). The **fully 3-D** form (no suffix) uses the derivatives with respect to the surface arc length $ds$. On gentle slopes the forms are nearly identical; the differences grow with the slope.

![Three groups of geomorphic energies](./three-groups-of-energies.png)

### Basic Energies

Potential energy of the material with respect to a reference level, computed from the elevation itself.

#### Global Geomorphic Energy – _GGE_

Potential energy of the material at a point with respect to the zero level of the elevation system.

```math
GGE = LGE_{unit} \cdot z
```

#### Local Geomorphic Energy – _LGE_

Potential energy available within the local neighbourhood, given by the local relief $\Delta z$ in the 5×5 window (see _First-Order Parameters_).

```math
LGE = LGE_{unit} \cdot \Delta z = LGE_{unit} \cdot (z_{max} - z_{min})
```

### First-Order Energies

Energy that drives and maintains the gravity-driven flow, given by the slope.

#### Basic flow energy (Potential Energy of Surface) – _PES_

Energy that maintains the gravity-driven flow; the work of the downslope gravity force over the unit surface distance of the slope line.

```math
PES = LGE_{unit} \cdot {}_{ds}z_s = LGE_{unit} \cdot \sin S = LGE_{unit} \cdot \frac{\sqrt{z_x^2 + z_y^2}}{\sqrt{1 + z_x^2 + z_y^2}}
```

#### Projected basic flow energy – $`PES_{proj}`$

The same energy per unit map distance.

```math
PES_{proj} = LGE_{unit} \cdot {}_{dl}z_s = LGE_{unit} \cdot \tan S = LGE_{unit} \cdot \sqrt{z_x^2 + z_y^2}
```

### Second-Order Energies

Changes of the flow energy over the unit distance, given by the curvatures: acceleration (along the slope line), concentration (along the contour), torsion and diffusion.

#### Acceleration energy – _AE_

Change of the basic flow energy along the surface slope line (acceleration or deceleration of the flow).

```math
AE = LGE_{unit} \cdot {}_{ds}z_{ss} = LGE_{unit} \cdot (k_n)_s \cos S = - LGE_{unit} \cdot \frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{(z_x^2 + z_y^2) (1 + z_x^2 + z_y^2)^2}
```

#### Partially projected acceleration energy – $`AE_{pp}`$

Change of the basic flow energy per unit map distance.

```math
AE_{pp} = LGE_{unit} \cdot (k_n)_s = - LGE_{unit} \cdot \frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{(z_x^2 + z_y^2) \sqrt{(1 + z_x^2 + z_y^2)^3}}
```

#### Fully projected acceleration energy – $`AE_{proj}`$

Acceleration energy by the second derivative of elevation with respect to the map distance.

```math
AE_{proj} = LGE_{unit} \cdot {}_{dl}z_{ss} = LGE_{unit} \cdot \frac{(k_n)_s}{\cos^3 S} = - LGE_{unit} \cdot \frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{z_x^2 + z_y^2}
```

#### Concentration energy, first-order term – _CE1_

Change of the basic flow energy caused by the convergence or divergence of the flow, per unit surface length of the slope line.

```math
CE1 = - LGE_{unit} \cdot {}_{ds}z_{cc} = - LGE_{unit} \cdot \sin S \cdot (k_g)_c = - LGE_{unit} \cdot (k_n)_c \cos S
```

```math
CE1 = LGE_{unit} \cdot \frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{(z_x^2 + z_y^2)(1 + z_x^2 + z_y^2)}
```
#### Partially projected concentration energy, first-order term – $`CE1_{pp}`$

The same per unit map length (Minár et al., 2020, 2024).

```math
CE1_{pp} = - LGE_{unit} \cdot \sin S \cdot (k_p)_c = - LGE_{unit} \cdot (k_n)_c = LGE_{unit} \cdot \frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{(z_x^2 + z_y^2) \sqrt{1 + z_x^2 + z_y^2}}
```

#### Fully projected concentration energy, first-order term – $`CE1_{proj}`$

Concentration energy by the second contour derivative of elevation with respect to the map distance.

```math
CE1_{proj} = - LGE_{unit} \cdot {}_{dl}z_{cc} = - LGE_{unit} \cdot \frac{(k_n)_c}{\cos S} = LGE_{unit} \cdot \frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{z_x^2 + z_y^2}
```

#### Concentration energy, second-order term – _CE2_

Impact of the flow concentration on its acceleration energy, per unit surface length of the slope line. Unit $kJ \cdot m^{-1}$.

```math
CE2 = - LGE_{unit} \cdot (k_g)_c \cdot {}_{ds}z_{ss} = - LGE_{unit} \cdot K_a \cot S \cos S
```

```math
CE2 = - LGE_{unit} \cdot \frac{(z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2)(z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2)}{\sqrt{(1 + z_x^2 + z_y^2)^5} \sqrt{(z_x^2 + z_y^2)^5}}
```

#### Partially projected concentration energy, second-order term – $`CE2_{pp}`$

The same per unit map length.

```math
CE2_{pp} = - LGE_{unit} \cdot (k_p)_c \cdot {}_{ds}z_{ss} = - LGE_{unit} \cdot K_a \cot S = - LGE_{unit} \cdot \frac{(z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2)(z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2)}{(1 + z_x^2 + z_y^2)^2 \sqrt{(z_x^2 + z_y^2)^5}}
```

#### Fully projected concentration energy, second-order term – $`CE2_{proj}`$

The projected contour curvature multiplied by the fully projected acceleration term ${}_{dl}z_{ss}$.

```math
CE2_{proj} = - LGE_{unit} \cdot (k_p)_c \cdot {}_{dl}z_{ss} = - LGE_{unit} \cdot \frac{K_a \cot S}{\cos^4 S} = - LGE_{unit} \cdot \frac{(z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2)(z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2)}{\sqrt{(z_x^2 + z_y^2)^5}}
```

#### Torsion energy – _TE_

Change of the basic flow energy in the contour direction (gravity-discordant deflection of the flow). Non-negative, because the contour direction is arbitrary.

```math
TE = LGE_{unit} \cdot |{}_{ds}z_{sc}| = LGE_{unit} \cdot |\tau_c| \cdot \cos S = LGE_{unit} \cdot \left| \frac{z_x z_y (z_{xx} - z_{yy}) - z_{xy} (z_x^2 - z_y^2)}{(z_x^2 + z_y^2) \sqrt{(1 + z_x^2 + z_y^2)^3}} \right|
```

#### Partially projected torsion energy – $`TE_{pp}`$

Torsion energy by the contour torsion itself.

```math
TE_{pp} = LGE_{unit} \cdot |\tau_c| = LGE_{unit} \cdot \left| \frac{z_x z_y (z_{xx} - z_{yy}) - z_{xy} (z_x^2 - z_y^2)}{(z_x^2 + z_y^2) (1 + z_x^2 + z_y^2)} \right|
```

#### Fully projected torsion energy – $`TE_{proj}`$

Change of the projected flow energy ($\tan S$) in the contour direction.

```math
TE_{proj} = LGE_{unit} \cdot |{}_{dl}z_{sc}| = LGE_{unit} \cdot \frac{|\tau_c|}{\cos^2 S} = LGE_{unit} \cdot \left| \frac{z_x z_y (z_{xx} - z_{yy}) - z_{xy} (z_x^2 - z_y^2)}{(z_x^2 + z_y^2)} \right|
```

#### PES excess – $`PES_e`$

Net change of the flow energy from the partially projected acceleration and first-order concentration energies (Minár et al., 2020, 2024).

```math
PES_e = AE_{pp} + CE1_{pp} = LGE_{unit} \left( (k_n)_s - (k_n)_c \right) = LGE_{unit} \cdot 2 k_d
```

```math
PES_e = LGE_{unit} \left( \frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{(z_x^2 + z_y^2) \sqrt{1 + z_x^2 + z_y^2}} - \frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{(z_x^2 + z_y^2) \sqrt{(1 + z_x^2 + z_y^2)^3}} \right)
```

#### Fully 3-D PES excess – $`PES_{e3}`$

Net change of the flow energy from the fully 3-D acceleration and first-order concentration energies.

```math
PES_{e3} = AE + CE1 = LGE_{unit} \left( {}_{ds}z_{ss} - {}_{ds}z_{cc} \right) = LGE_{unit} \cdot 2 k_d \cos S
```

```math
PES_{e3} = LGE_{unit} \left( \frac{z_{xx} z_y^2 - 2z_{xy} z_x z_y + z_{yy} z_x^2}{(z_x^2 + z_y^2)(1 + z_x^2 + z_y^2)} - \frac{z_{xx} z_x^2 + 2z_{xy} z_x z_y + z_{yy} z_y^2}{(z_x^2 + z_y^2)(1 + z_x^2 + z_y^2)^2} \right)
```

#### Diffusion energy – _PESD_

Potential Energy of Surface for Diffusion, by the mean curvature (Minár et al., 2024).

```math
PESD = LGE_{unit} \cdot 2 k_{mean} = - LGE_{unit} \cdot \frac{(1 + z_y^2) z_{xx} - 2 z_{xy} z_x z_y + (1 + z_x^2) z_{yy}}{\sqrt{(1 + z_x^2 + z_y^2)^3}}
```

#### Fully 3-D diffusion energy – $`PESD_3`$

Diffusion energy by the Laplace–Beltrami operator of elevation on the surface $\Sigma$ (the 3-D counterpart of $\nabla^2 z$).

```math
PESD_3 = LGE_{unit} \cdot \nabla_{\Sigma} z = LGE_{unit} \left( {}_{ds}z_{ss} + {}_{ds}z_{cc} \right) = LGE_{unit} \cdot 2 k_{mean} \cos S
```

```math
PESD_3 = - LGE_{unit} \cdot \frac{(1 + z_y^2) z_{xx} - 2 z_{xy} z_x z_y + (1 + z_x^2) z_{yy}}{(1 + z_x^2 + z_y^2)^2}
```

#### Fully projected diffusion energy – $`PESD_{proj}`$

Diffusion energy by the elevation laplacian.

```math
PESD_{proj} = LGE_{unit} \cdot \nabla^2 z = LGE_{unit} \cdot ({}_{dl}z_{ss} + {}_{dl}z_{cc}) = - LGE_{unit} \cdot (z_{xx} + z_{yy})
```
#### Integral curvature energy – _IPESC_

Integral Potential Energy of Surface Curvature: an estimate of the absolute value of the cumulative energy impact of all curvatures, expressed by the Casorati curvature.

```math
IPESC = LGE_{unit} \cdot 2 k_C = LGE_{unit} \cdot 2 \sqrt{\frac{k_{max}^2 + k_{min}^2}{2}}
```

### Third-Order Energies

Variation energies: changes of the fully 3-D second-order energies along the surface slope line (subscript $s$) or along the contour (subscript $c$, as an absolute value). They express process gradation: values close to zero indicate steady energy transitions, whereas large values mark rapid acceleration or concentration shifts that bound elementary landforms. The partially projected forms (suffix $_{pp}$) are the changes of the partially projected concentration terms (Minár et al., 2013)[^3]. The substitutions $A$–$T$ are those of the _Third-Order Parameters_.

#### Acceleration variation energy (jerk energy) – _AVE_

Change of the acceleration energy along the surface slope line.

```math
AVE = LGE_{unit} \cdot {}_{ds}z_{sss} = - LGE_{unit} \cdot \frac{MP(E z_x + F z_y) + 2L^2 (1 + 3M)}{\sqrt{M^5} \sqrt{P^7}}
```

#### First term of concentration variation energy along the surface slope line – $`CVE1_s`$

Change of the concentration energy $CE1$ along the surface slope line.

```math
CVE1_s = - LGE_{unit} \cdot \frac{d\left((k_n)_c \cos S\right)}{ds} = - LGE_{unit} \left( \cos^2 S \cdot (k_n)_{cs} - K_a \sin S \right)
```

```math
CVE1_s = - LGE_{unit} \cdot \frac{z_x \left( K(2NP + MN) - BMP \right) - z_y \left( CMP - K(2OP + MO) \right) - KLM}{\sqrt{M^5} \sqrt{P^5}}
```

#### Partially projected first term of concentration variation energy along the slope line – $`CVE1_{s,pp}`$

Change of the normal contour curvature along the slope line per unit map distance.

```math
CVE1_{s,pp} = - LGE_{unit} \cdot (k_n)_{cs} = - LGE_{unit} \cdot \frac{z_x \left( K(2NP + MN) - BMP \right) - z_y \left( CMP - K(2OP + MO) \right)}{\sqrt{P^3} \sqrt{M^5}}
```

#### First term of concentration variation energy along the contour – $`CVE1_c`$

Magnitude of the change of the concentration energy $CE1$ along the contour.

```math
CVE1_c = LGE_{unit} \cdot \left| \frac{d\left((k_n)_c \cos S\right)}{dc} \right| = LGE_{unit} \cdot \left| \cos S \cdot (k_n)_{cc} - (k_n)_c \sin S \cdot \tau_c \right|
```

```math
CVE1_c = LGE_{unit} \cdot \left| \frac{z_y \left( BMP - K(2NP + MN)\right) - z_x \left( CMP - K(2OP + MO) \right) - KTM}{\sqrt{M^5} \, P^2} \right|
```

#### Partially projected first term of concentration variation energy along the contour – $`CVE1_{c,pp}`$

Magnitude of the change of normal contour curvature $(k_n)_{cc}$ along the contour (Minár et al., 2013)[^3].

```math
CVE1_{c,pp} = LGE_{unit} \cdot |(k_n)_{cc}| = LGE_{unit} \cdot \left| \frac{z_y \left( BMP - K(2NP + MN)\right) - z_x \left( CMP - K(2OP + MO) \right)}{\sqrt{P^3} \sqrt{M^5}} \right|
```

#### Second term of concentration variation energy along the surface slope line – $`CVE2_s`$

Change of the second-order concentration energy $CE2$ along the surface slope line. Unit $kJ \cdot m^{-1}$.

```math
CVE2_s = - LGE_{unit} \cdot \frac{d\left(K_a \cot S \cos S\right)}{ds} = LGE_{unit} \cdot \frac{MP\left(L(B z_x + C z_y) + K(E z_x + F z_y)\right) + K L^2 (5 + 10M)}{M^4 P^4}
```

#### Partially projected second term of concentration variation energy along the slope line – $`CVE2_{s,pp}`$

Change of $K_a \cot S$ along the slope line per unit map distance. Unit $kJ \cdot m^{-1}$.

```math
CVE2_{s,pp} = - LGE_{unit} \cdot \frac{d(K_a \cot S)}{dl} = LGE_{unit} \cdot \frac{MP\left(L(B z_x + C z_y) + K(E z_x + F z_y)\right) + K L^2 (5 + 9M)}{M^4 P^3}
```

## Disequilibrium Indices

Computed in the `energy` mode; they do not depend on $\rho$ and $g$. Both express an energy as a percentage of the basic flow energy $PES$ (Minár et al., 2024).

### Index of Slope Energy Disequilibrium – $`ISED`$

Local percentage increase or decrease of $PES$ due to land surface curvature, after Minár et al. (2024).

```math
ISED = 50 \cdot \frac{k_d}{\sin S}
```

### Index of Gravity Discordant Energy Disequilibrium – $`IGDED`$

Gravity-discordant (torsional) change of $PES$ relative to $PES$, i.e. $100 \cdot TE / PES$; equal to the absolute geodesic slope line curvature in %.

```math
IGDED = 100 \cdot |\tau_c| \cdot \cot S = 100 \cdot |(k_g)_s|
```

[^2]: Minár, J., Drăguţ, L., Evans, I. S., Feciskanin, R., Gallay, M., Jenčo, M., & Popov, A. (2024). Physical geomorphometry for elementary land surface segmentation and digital geomorphological mapping. Earth-Science Reviews, 248, 104631. https://doi.org/10.1016/j.earscirev.2023.104631

[^3]: Minár, J., Jenčo, M., Evans, I. S., Minár Jr., J., Kadlec, M., Krcho, J., Pacina, J., Burian, L., & Benová, A. (2013). Third-order geomorphometric variables (derivatives): definition, computation and utilization of changes of curvatures. International Journal of Geographical Information Science, 27(7), 1381–1402. https://doi.org/10.1080/13658816.2013.792113
