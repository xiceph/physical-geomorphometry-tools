# Land Surface Parameters Calculator

## Overview

`Land Surface Parameters Calculator` is a tool for calculating **Land Surface Parameters (LSPs)** from an elevation raster (DEM - Digital Elevation Model). These parameters are essential in geospatial analysis, particularly in terrain modeling, hydrology, and geomorphology.

This tool is part of the larger **physical-geomorphometry** project, which focuses on physically based methods for analyzing landforms and land surface dynamics. It integrates seamlessly with other modules in the project, contributing to the comprehensive calculation of geomorphometric characteristics.

The tool leverages polynomial approximations to derive various local LSPs, such as slope, aspect, curvatures, and changes of curvatures from raster data. Users can select specific parameters to compute or opt to calculate all supported parameters at once.

The tool works in two modes:

- **`geometry`** (default) – geometric Land Surface Parameters (angles in degrees, dimensionless ratios, local relief $\Delta z$ in $m$, curvatures and their changes in $m^{-1}$, $m^{-2}$, $m^{-3}$).
- **`energy`** – geomorphic energies, i.e. the geometric quantities multiplied by $LGE_{unit} = \rho \cdot g$ (in $kJ$, or $kJ \cdot m^{-1}$ for $CE2$ and $CVE2_s$ and their other forms), and disequilibrium indices in % of PES.

## Features

- **Land Surface Parameter Calculations**:

  - **First-Order Parameters**:
    - Slope
    - Aspect
    - Sine of Slope
    - Tangent of Slope
    - Sine of Aspect
    - Cosine of Aspect
    - Local relief in a 5×5 window (geometric component of LGE)

  - **Basic Trio of Curvatures**:
    - Normal slope line (profile) curvature
    - Normal contour (tangential) curvature
    - Contour torsion

  - **Fully 3-D Forms**:
    - Second derivative of elevation along the surface slope line
    - Absolute contour change of sine of slope
    - Second derivative of elevation along the normal section in the contour direction
    - Second-order convergence term along the surface

  - **Subforms of Basic Trio**:
    - Second slope line derivative
    - Slope line change of slope
    - Second contour derivative
    - Projected contour curvature
    - Geodesic contour curvature
    - Projected slope line curvature
    - Geodesic slope line curvature
    - Contour change of sine of slope

  - **Other Gravity-Specific Curvatures**:
    - Difference curvature
    - Total accumulation curvature
    - Second-order convergence term
    - Total ring curvature
    - Horizontal excess curvature
    - Vertical excess curvature

  - **Principal Curvatures**:
    - Maximal curvature
    - Minimal curvature

  - **Other Gravity-Invariant Curvatures**:
    - Gaussian curvature
    - Elevation laplacian
    - Unsphericity curvature
    - Mean curvature
    - Casorati curvature

  - **Changes of Curvatures**:
    - Contour change of normal contour curvature
    - Slope line change of normal contour curvature
    - Slope line change of normal slope line curvature
    - Third derivative of elevation along the surface slope line
    - Change of normal contour curvature along the surface slope line
    - Change of Ka·cot S along the surface slope line
    - Change of (kn)c·cos S along the surface slope line and along the contour
    - Change of Ka·cot S·cos S along the surface slope line

  _For more detailed information on each parameter, please refer to the [LSPs description page](./PARAMETERS.md)._

- **Partial Derivatives Calculations**:
  - Can output partial derivatives (and interpolated elevation) instead of LSPs.

- **Geomorphic Energy Calculations**:

  - **Basic Energies**:
    - Global Geomorphic Energy
    - Local Geomorphic Energy (ρ·g·Δz in a 5×5 window)

  - **First-Order Energies**:
    - Basic flow energy (Potential Energy of Surface)
    - Projected basic flow energy

  - **Second-Order Energies**:
    - Acceleration energy
    - Partially projected acceleration energy
    - Fully projected acceleration energy
    - Concentration energy, first-order term
    - Partially projected concentration energy, first-order term
    - Fully projected concentration energy, first-order term
    - Concentration energy, second-order term
    - Partially projected concentration energy, second-order term
    - Fully projected concentration energy, second-order term
    - Torsion energy
    - Partially projected torsion energy
    - Fully projected torsion energy
    - PES excess (partially projected)
    - Fully 3-D PES excess
    - Diffusion energy
    - Fully 3-D diffusion energy
    - Fully projected diffusion energy
    - Integral curvature energy

  - **Third-Order Energies**:
    - Acceleration variation energy (jerk energy)
    - First term of concentration variation energy along the surface slope line and along the contour
    - Second term of concentration variation energy along the surface slope line
    - Partially projected forms of the concentration variation energies

  - **Disequilibrium Indices**:
    - Index of Slope Energy Disequilibrium
    - Index of Gravity Discordant Energy Disequilibrium

  - Material density can be given as a single value or as a raster.

- **Input and Output**:
  - Supports input from a GeoTIFF raster file.
  - Outputs parameter-specific GeoTIFF files based on selected computations.

- **Polynomial Approximation**:
  - Employs a least squares regression approach using third- or fourth-degree polynomial surfaces for LSP estimation.

- **Parallel Processing**:
  - Utilizes multiple CPU cores to speed up computations.

## Usage

### Command-Line Arguments

```bash
lsp_calculator -i <FILE> -o <PREFIX> <PARAMETERS>...            # geometry mode (default)
lsp_calculator geometry -i <FILE> -o <PREFIX> <PARAMETERS>...   # geometry mode (explicit)
lsp_calculator energy -i <FILE> -o <PREFIX> <PARAMETERS>...     # energy mode
```

`lsp_calculator --help` (or `lsp_calculator geometry --help`) lists the options and parameters of the geometry mode; `lsp_calculator energy --help` lists those of the energy mode.

### Required Arguments

- `-i, --input-file <FILE>`: Path to the input raster file (DEM).
- `-o, --output-prefix <PREFIX>`: Prefix for the output GeoTIFF files; each parameter is written to `<PREFIX>_<parameter>.tif` (e.g. `out_slope.tif`, `out_PES.tif`).

### Optional Arguments

- `-d, --degree <degree>`: Specify the polynomial degree (3 or 4). Default is `3`.
- `-j, --jobs <jobs>`: Specify the number of threads to use. If omitted, the value from `app.config` or all available processors is used.
- `-h, --help`: Print help.
- `-V, --version`: Print version.

The arguments above are common to both modes; the sections below list the parameters of each mode.

## Geometry Mode

### Batch Selection of Parameters

- `--all`: Compute all Land Surface Parameters offered by the tool.

Or select a subset of parameters to compute (one or more options):

- `--first`: First-order Land Surface Parameters
- `--second`: Second-order Land Surface Parameters
- `--third`: Third-order Land Surface Parameters
- `--for_segmentation`: Land Surface Parameters for Land Surface Segmentation (Sine of Slope, Sine of Aspect, Cosine of Aspect, Normal slope line curvature, Normal contour curvature, Contour torsion, Contour change of normal contour curvature, Slope line change of normal contour curvature, Slope line change of normal slope line curvature)

### Individual Selection of Calculated Parameters

You can choose one or more specific parameters to calculate using the following options:

- `--slope`: Slope
- `--aspect`: Aspect
- `--sin_slope`: Sine of Slope
- `--tan_slope`: Tangent of Slope (gradient magnitude)
- `--sin_aspect`: Sine of Aspect
- `--cos_aspect`: Cosine of Aspect
- `--deltaz`: Local relief in a 5×5 window (geometric component of LGE)
- `--kns`: Normal slope line (profile) curvature
- `--knc`: Normal contour (tangential) curvature
- `--tc`: Contour torsion
- `--zss_ds`: Second derivative of elevation along the surface slope line d²z/ds²
- `--sins_c_abs`: Absolute contour change of sine of slope |τc|·cos S
- `--zcc_ds`: Second derivative of elevation along the normal section in the contour direction (kn)c·cos S
- `--ka_cots_cos`: Second-order convergence term along the surface Ka·cot S·cos S
- `--zss`: Second slope line derivative
- `--ts`: Slope line change of slope Ss
- `--zcc`: Second contour derivative
- `--kpc`: Projected contour curvature
- `--kgc`: Geodesic contour curvature
- `--kps`: Projected slope line curvature
- `--kgs`: Geodesic slope line curvature
- `--sins_c`: Contour change of sine of slope (named `--sin_sc` before version 1.2.0)
- `--kd`: Difference curvature
- `--ka`: Total accumulation curvature
- `--ka_cots`: Second-order convergence term Ka·cot S
- `--kr`: Total ring curvature
- `--khe`: Horizontal excess curvature
- `--kve`: Vertical excess curvature
- `--kmax`: Maximal curvature
- `--kmin`: Minimal curvature
- `--k`: Gaussian curvature
- `--el`: Elevation laplacian
- `--ku`: Unsphericity curvature
- `--kmean`: Mean curvature
- `--kc`: Casorati curvature
- `--knss`: Slope line change of normal slope line curvature
- `--zsss_ds`: Third derivative of elevation along the surface slope line d³z/ds³
- `--kncc`: Contour change of normal contour curvature
- `--kncs`: Slope line change of normal contour curvature
- `--kncs_ds`: Change of normal contour curvature along the surface slope line d(kn)c/ds
- `--ka_cots_ds`: Change of Ka·cot S along the surface slope line d(Ka cot S)/ds
- `--knc_cos_ds`: Change of (kn)c·cos S along the surface slope line d((kn)c cos S)/ds
- `--knc_cos_dc`: Change of (kn)c·cos S along the contour d((kn)c cos S)/dc
- `--ka_cots_cos_ds`: Change of Ka·cot S·cos S along the surface slope line d(Ka cot S cos S)/ds

### Output of Partial Derivatives Only

- `-p, --partials`

When this flag is provided, the tool does **not** compute or output any Land Surface Parameters (LSPs), regardless of other parameter selection options.

Instead, it calculates and outputs the following partial derivatives derived from the local polynomial surface fitted to each raster cell (up to the third order), along with the interpolated elevation value _z_ from the fitted polynomial. These outputs are useful for custom calculations of land surface characteristics.

**Outputs include:**

- `z_fit` – Interpolated elevation _z_ from fitted polynomial
- `zx` – First-order derivative $\frac{\partial z}{\partial x}$
- `zy` – First-order derivative $\frac{\partial z}{\partial y}$
- `zxx` – Second-order derivative $\frac{\partial^2 z}{\partial x^2}$
- `zxy` – Second-order mixed derivative $\frac{\partial^2 z}{\partial x \partial y}$
- `zyy` – Second-order derivative $\frac{\partial^2 z}{\partial y^2}$
- `zxxx` – Third-order derivative $\frac{\partial^3 z}{\partial x^3}$
- `zxxy` – Third-order mixed derivative $\frac{\partial^3 z}{\partial x^2 \partial y}$
- `zxyy` – Third-order mixed derivative $\frac{\partial^3 z}{\partial x \partial y^2}$
- `zyyy` – Third-order derivative $\frac{\partial^3 z}{\partial y^3}$

> **Note:** This mode overrides any other parameter selection flags (`--all`, `--slope`, etc.). Only the partial derivatives and interpolated elevation will be computed and saved.

## Energy Mode

All energies are the unit local geomorphic energy $LGE_{unit} = \rho \cdot g$ multiplied by a geometric quantity; see the _[LSPs description page](./PARAMETERS.md)_.

### Physical Constants

- `-r, --density, --rho <value|raster>`: Material density $\rho$ in $t \cdot m^{-3}$ (numerically equal to the density relative to water). Either a number (e.g. `2.65` for siliceous rocks) or a path to a density raster with the same number of rows and columns as the DEM. Default is `1.0` (water). Cells where the density raster is NoData are written as NoData.
- `-g, --gravity <value>`: Acceleration due to gravity $g$ in $m \cdot s^{-2}$. Default is `9.80665` (standard gravity on Earth).

### Batch Selection of Parameters

- `--all`: Compute all geomorphic energies and disequilibrium indices offered by the tool.

Or select a subset of parameters to compute (one or more options):

- `--first`: First-order energy
- `--second`: Fully 3-D second-order energies (AE, CE1, CE2, TE, PESe3)
- `--third`: Fully 3-D third-order variation energies (AVE, CVE1_s, CVE1_c, CVE2_s)
- `--energies`: Local energies (GGE, LGE, PES, PESe, PESD, PESD3, IPESC) and the partially and fully projected forms (PES_proj, AE_pp, AE_proj, CE1_pp, CE1_proj, CE2_pp, CE2_proj, TE_pp, TE_proj, PESD_proj, CVE1_s_pp, CVE1_c_pp, CVE2_s_pp)
- `--indices`: Disequilibrium indices

### Individual Selection of Calculated Parameters

You can choose one or more specific parameters to calculate using the following options:

- `--GGE`: Global Geomorphic Energy
- `--LGE`: Local Geomorphic Energy (ρ·g·Δz in a 5×5 window)
- `--PES`: Basic flow energy (Potential Energy of Surface)
- `--PES_proj`: Projected basic flow energy
- `--AE`: Acceleration energy
- `--AE_pp`: Partially projected acceleration energy
- `--AE_proj`: Fully projected acceleration energy
- `--CE1`: Concentration energy, first-order term
- `--CE1_pp`: Partially projected concentration energy, first-order term
- `--CE1_proj`: Fully projected concentration energy, first-order term
- `--CE2`: Concentration energy, second-order term
- `--CE2_pp`: Partially projected concentration energy, second-order term
- `--CE2_proj`: Fully projected concentration energy, second-order term
- `--TE`: Torsion energy
- `--TE_pp`: Partially projected torsion energy
- `--TE_proj`: Fully projected torsion energy
- `--PESe`: PES excess (partially projected)
- `--PESe3`: Fully 3-D PES excess
- `--PESD`: Diffusion energy
- `--PESD3`: Fully 3-D diffusion energy
- `--PESD_proj`: Fully projected diffusion energy
- `--IPESC`: Integral curvature energy
- `--AVE`: Acceleration variation energy (jerk energy)
- `--CVE1_s`: First term of concentration variation energy along the surface slope line
- `--CVE1_s_pp`: Partially projected first term of concentration variation energy along the slope line
- `--CVE1_c`: First term of concentration variation energy along the contour
- `--CVE1_c_pp`: Partially projected first term of concentration variation energy along the contour
- `--CVE2_s`: Second term of concentration variation energy along the surface slope line
- `--CVE2_s_pp`: Partially projected second term of concentration variation energy along the slope line
- `--ISED`: Index of Slope Energy Disequilibrium
- `--IGDED`: Index of Gravity Discordant Energy Disequilibrium

## Example Usage

#### Calculate all available parameters

```bash
lsp_calculator -i dem.tif -o output -a
```

#### Calculate specific parameters (e.g., slope and aspect)

```bash
lsp_calculator -i dem.tif -o output --slope --aspect
```

#### Calculate partial derivatives instead of LSPs

```bash
lsp_calculator -i dem.tif -o output --partials
```

#### Calculate energies for rock (ρ = 2.65 t·m⁻³)

```bash
lsp_calculator energy -i dem.tif -o output --rho 2.65 --second --third
```

#### Calculate energies with a density raster

```bash
lsp_calculator energy -i dem.tif -o output --density density.tif --AE --CE1 --CE2
```

#### Example with full paths (Windows)

```bash
C:\tools\lsp_calculator.exe -i C:\data\dems\sample_dem.tif -o C:\results\sample_output --all
```

#### Example with full paths (Linux)

```bash
/home/user/tools/lsp_calculator -i /home/user/data/sample_dem.tif -o /home/user/results/sample_output --all
```

## Output

The output consists of separate GeoTIFF files for each calculated parameter. Each file is named using the full output path followed by a suffix indicating the parameter. The `.tif` extension is automatically added. The format is:

```
<output-path>_<parameter>.tif
```

For example, using:

```bash
lsp_calculator -i dem.tif -o output --slope --aspect
```

Produces:
- `output_slope.tif`
- `output_aspect.tif`

Or using:

```bash
-o C:\results\sample_output
```

Produces:
- `C:\results\sample_output_slope.tif`
- `C:\results\sample_output_aspect.tif`

Or on Linux:

```bash
-o /home/user/results/sample_output
```

Produces:
- `/home/user/results/sample_output_slope.tif`
- `/home/user/results/sample_output_aspect.tif`


## Configuration

The tool can be configured using an `app.config` file located in the working directory from which the tool is run. This file allows you to set parameters that control the tool's behavior.

### Available Parameters

- `max_cores`: Specifies the maximum number of CPU cores the tool is allowed to use. If the `--jobs` argument is provided and its value exceeds `max_cores`, the value from the configuration file will be used instead.

### Example `app.config`

To limit the tool to using a maximum of 4 cores, create an `app.config` file with the following content:
```ini
max_cores = 4
```

## How it Works

1. **Raster Input**:
   - The tool reads the input raster (DEM) file and its metadata, including geotransform and projection.

2. **Polynomial Approximation**:
   - A 5×5 neighborhood of elevation points is used for each raster cell.
   - The least squares method is employed to fit a polynomial surface to these points.
   - The degree of the polynomial can be configured to either 3 or 4.

3. **Land Surface Parameter Calculation**:
   - Based on the polynomial surface, partial derivatives are calculated, and from these, various land surface parameters (LSPs) are determined.
   - Calculations are performed in parallel using multiple CPU cores to improve performance.
   - In the `energy` mode, the geometric quantities are multiplied by $\rho \cdot g$ (a constant or a per-cell value from the density raster).

4. **Output**:
   - The results for each calculated parameter are written to separate GeoTIFF files.

## Installation

You can either build the tool from source or download a precompiled binary for Windows.

### Option 1: Download Standalone Executable (Windows)

A standalone Windows executable is available for download on the [Releases page](https://github.com/xiceph/physical-geomorphometry-tools/releases). No installation is needed — simply download the `lsp_calculator.exe` file and run it from the command line.

### Option 2: Build from Source

To build the tool from source, follow these steps:

#### Prerequisites

- **Rust**: The tool is written in Rust, so you'll need a Rust development environment. [Install Rust](https://www.rust-lang.org/tools/install).
- **GDAL**: A geospatial data abstraction library required for handling raster files.

#### Building on Linux

Ensure you have GDAL development headers installed (e.g., `libgdal-dev` on Ubuntu or `gdal-devel` on Fedora), then clone the repository, navigate to the tool, and compile it:

```bash
git clone https://github.com/xiceph/physical-geomorphometry-tools.git
cd physical-geomorphometry-tools/lsp-calculator/
cargo build --release
```

The compiled binary will be located in the `target/release` directory.

#### Building on Windows

Building on Windows requires the MSVC toolchain and a static GDAL build from vcpkg.

1. **Prerequisites:**
   - **Rust**: [Install Rust](https://www.rust-lang.org/tools/install) (MSVC toolchain).
   - **Visual Studio 2022**: Install the "Desktop development with C++" workload.
   - **vcpkg**: [Install and bootstrap](https://learn.microsoft.com/vcpkg/get_started/get-started) vcpkg.

2. **Install GDAL:**
   ```powershell
   .\vcpkg\vcpkg install gdal:x64-windows-static
   ```

3. **Set up the environment:** Open a **Developer PowerShell for VS 2022** and set the required variables:
   ```powershell
   $env:VCPKG_ROOT = "C:\path\to\vcpkg"
   $env:VCPKGRS_TRIPLET = "x64-windows-static"
   ```

4. **Build:**
   ```powershell
   cd physical-geomorphometry-tools\lsp-calculator
   cargo build --release
   ```

The resulting `target\release\lsp_calculator.exe` is a standalone executable with GDAL and the C runtime linked statically (set in `.cargo/config.toml`). Common errors: `VcpkgNotFound` – `VCPKG_ROOT` is not set; `LibNotFound(package gdal)` – GDAL is not installed for the selected triplet.

### Running the Tool

After building, you can run the tool using the command as shown in the usage section.

## Future Plans

We intend to add more local LSPs as we identify further parameters of interest.

We plan to develop a **QGIS plugin** for easier integration of the tool into common geospatial workflows. This will allow users to calculate land surface parameters directly within the QGIS environment, enhancing accessibility and usability across platforms.

## License

This project is licensed under the MIT License.
