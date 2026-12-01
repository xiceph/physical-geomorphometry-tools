# Segmentation

## Physically-based elementary land surface segmentation

### Overview

`Segmentation` is a tool for performing physically-based elementary land surface segmentation. It provides a two-step command-line workflow to produce meaningful elementary land surface objects from an elevation raster (DEM - Digital Elevation Model). The process involves calculating Land Surface Parameters (LSPs) from a DEM and then perform elementary land surface segmentation based on these parameters using Trimble eCognition server. Alternatively, user can perform segmentation in eCognition Developer software on his own desktop machine.

This tools are part of the larger **physical-geomorphometry** project, which focuses on physically based methods for analyzing landforms and land surface dynamics. It builds on the other parts of the project by allowing the creation of meaningful land surface segments based on a generalized DEM raster.

For further details, please refer to the article _Physical geomorphometry for elementary land surface segmentation and digital geomorphological mapping_ by Minár et al. (2024)[^1].

The procedure consists of three steps:
1. **Calculating the land surface parameters for segmentation**:
   A python script `process_dem.py` takes a DEM raster and generates LSPs optimized for elementary land surface segmentation.
2. **Selection of optimal Scale Parameters (SP) for segmentation**:
   A python script `analyse_SP.py` takes the LSPs, uses an eCognition Server running in a Docker container to run step-20 and step-5 multiresolution segmentations, and runs `LV_analysis.py` to perform Local Variance (LV) analysis and select optimal SP values.
3. **Performing the elementary land surface segmentation**:
   A python script `segment_dem.py` takes the LSPs and uses an eCognition Server running in a Docker container to perform elementary land surface segmentation and export the results as a shapefile.


### Prerequisites

Before using this workflow, ensure you have the following software installed and configured:

*   **Python 3**: For running the scripts.
*   **`lsp_calculator`**: A command-line tool for calculating land surface parameters. This tool must be installed and accessible in your system's PATH.
*   **`raster_tools`**: A command-line tool for raster manipulation. This tool must be installed and accessible in your system's PATH.
*   **Docker**: For running the eCognition command-line engine.
*   **Trimble eCognition Server**: You must have a valid eCognition Server license and an instance of the eCognition Command Line Engine (`ecognition-cle`) running in a Docker container.

### Workflow steps

#### Step 1: Calculate LSPs for segmentation

**Script:** `process_dem.py`

This script performs the following actions:
-   Calculates a suite of LSPs for elementary land surface segmentation (Sine of Slope, Sine of Aspect, Cosine of Aspect, Normal slope line curvature, Normal contour curvature, Contour torsion, Contour change of normal contour curvature, Slope line change of normal contour curvature,  Slope line change of normal slope line curvature) using `lsp_calculator`.
-   Processes the generated rasters using `raster_tools` to crop boundaries, normalize curvature values using arctan transformation, and rescale values to a standard range (0-255).
-   The processed LSP rasters are saved into a `LSP\for_seg` subdirectory at the same location as input DEM.

#### Usage

```
python process_dem.py /path/to/your/input_dem.tif
```

#### Step 2: Optimize SP for segmentation

**Script:** `analyse_SP.py`

This script orchestrates the 6-step Scale Parameter optimization workflow inside `analyse_sp()`:
-   Run SP step-20 multiresolution segmentation in Cognition Docker (SP 5 to 505, step 20).
-   Process step-20 CSVs into Excel file, calculate additional metrics and detect the **knee SP** (where the steep LV rise begins to level off).
-   Plot step-20 LV/ROC curve with  the `Knee SP` threshold line.
-   Run SP step-5 multiresolution segmentation in Cognition Docker (SP `Knee SP` to 505, step 5).
-   Process step-5 CSVs into Excel file.
-   Run `LV_analysis.py` to analyze Excel file, selects optimal SP candidates, selects 3 optimal SPs, and plots step-5 LV/ROC curve with the optimal SPs.

#### Usage

```bash
python analyse_SP.py --LSP-dir /path/to/LSP/for_seg
```

##### Key Arguments (`analyse_SP.py`)

| Argument | Description |
| :--- | :--- |
| `-i`, `--LSP-dir` | **(Required)** Directory containing input LSP rasters (an `SP` subfolder is created inside). |
| `--results-dir` | Server directory for eCognition Docker outputs (default: `/mnt/Data/eCognition/results/SP_test/SP`). |
| `--ecognition-root` | Server path mapped to `/mnt` in the eCognition container (default: `/mnt/Data/eCognition`). |
| `--container-name` | Name of the eCognition Docker container (default: `ecognition-cle`). |
| `-o`, `--output` | Output Excel path for final `LV_analysis` results (default: `<LSP_dir>/SP/LV_test_step5_analysis.xlsx`). |
| `--output-graph` | Output PNG path for final `LV_analysis` plot (default: `<LSP_dir>/SP/LV_test_step5_analysis.png`). |
| `--skip-ecognition` | Skip eCognition Docker commands and process existing `step20`/`step5` CSV files. |
| `--keep-csv` | Keep temporary CSV files in `<LSP_dir>/SP/` after merging into Excel. |
| `--min-stable-len` | Minimum consecutive levels for stable plateau/dip in step-5 analysis (default: `3`). |
| `--min-distance`, `-d` | Minimum SP distance between selected optimums (default: `50.0`). |

---

#### Standalone SP Analysis (`LV_analysis.py`)

**Script:** `LV_analysis.py`

`LV_analysis.py` performs Scale Parameter analysis, optimum selection, Excel export, and plotting. It is called automatically in `analyse_SP.py`, or can be run standalone:

-   Identify plateaus and dips in LV curve, select and classify candidate SP levels (primary optimum, secondary optimum, low dip, noise/plateau, noise/dip).
-   Selects up to 3 optimums (1 Primary + up to 2 Secondary) separated by `--min-distance` (default `50.0`), supplementing from provisional/noise candidates if needed.
-   Prints candidate and selected-optimum summaries to the console, optionally writes an Excel workbook (`-o`), and optionally generates a plot (`--plot`) showing `LV`, `ROC` and optimum SP candidates.

##### Key Arguments (`LV_analysis.py`)

| Argument | Description |
| :--- | :--- |
| `-f`, `--file` | Input Excel file (default: `LV_test_step5.xlsx`). |
| `-s`, `--sheet` | Sheet name to analyze (default: `LV`). |
| `-o`, `--output` | Output Excel file path (saves analyzed sheet and `Selected_Optima` sheet). |
| `--flat-dlv` | Threshold for flat `dLV` (default: `1.0`). |
| `--flat-roc` | Threshold for flat `ROC` (default: `0.2`). |
| `--dip-low-m` | Threshold for provisional low dips (default: `-1.0`). |
| `--min-stable-len` | Minimum consecutive levels for stable plateau/dip (default: `2`; `3` recommended for step 5). |
| `--fallback-plateau-end` / `--no-fallback-plateau-end` | Fallback to last feature level if no negative `M` (default: `True`). |
| `--min-distance`, `-d` | Minimum SP distance between selected optimums (default: `50.0`). |
| `--max-optima` | Maximum number of optimums to select (default: `3`). |
| `--plot` | Generate and save the LV + ROC analysis plot. |
| `--plot-output` | Custom output PNG path (implies `--plot`). |


#### Step 3: Perform elementary land surface segmentation

**Script:** `segment_dem.py`

This script executes a Docker command that calls the eCognition command-line engine to:
-   Import the LSP rasters using a predefined import template.
-   Run a multiresolution segmentation algorithm based on a predefined ruleset.
-   Export the final segmentation results as a shapefile.

Alternatively, user can perform segmentation in eCognition Developer software on his own desktop machine using a predefined import template `import_dem_seg.xml` and a predefined ruleset `dem_seg.dcp`.

**Important**: This script communicates with a Docker container. All file paths provided as arguments (`--img_dir`, `--results_dir`, `--import_tmpl_file`, `--ruleset`) must be absolute paths *inside the Docker container's filesystem*. You must have your data directories mounted into the container for this to work.

#### Usage

```
python segment_dem.py \
    --img_dir /mnt/img_data/your_project/LSP/for_seg \
    --results_dir /mnt/results/your_project \
    --sp 100 \
    --import_tmpl_file /mnt/import_dem_seg.xml \
    --ruleset /mnt/dem_seg.dcp
```
### Command-Line Arguments (Required)

| Argument                | Description                                                                                                     |
| :---------------------- | :-------------------------------------------------------------------------------------------------------------- |
| `--img_dir`             | The directory *inside the container* where your LSP rasters are located.                                        |
| `--results_dir`         | The directory *inside the container* where the output shapefile will be saved.                                  |
| `--sp`                  | The Scale Parameter for multiresolution segmentation. A larger value results in larger segments. (Default: 100).|
| `--import_tmpl_file`    | Path *inside the container* to the eCognition import template XML file.                                         | 
| `--ruleset`             | Path *inside the container* to the eCognition ruleset (`.dcp`) file.                                            |

### Platform Compatibility

-   **Linux**: The scripts are developed and tested for a Linux environment.
-   **Windows**: The scripts can be adapted for Windows, provided that:
    -  You have Windows-compatible versions of `lsp_calculator` and `raster_tool` installed and available in your PATH.
    -  You use Windows-style paths when running `process_dem.py`.
    -  Trimble eCognition docker for Windows is installed and configured correctly. Note that the paths passed to `segment_dem.py` must be in the Windows-style format that the container expects.

### Examples

#### 1. Calculate LSPs for segmentation.

This command calculates LSPs for elementary land surface segmentation using DEM, processes the LSPs using raster_tool and saves the output to `LSP\for_seg` subdirectory at the same location as input DEM.

```bash
python3 process_dem.py dem.tif
```
#### 2. Optimize Scale Parameter (SP) for segmentation.

Run the full SP optimization workflow (step 20 + knee detection + step 5 + `LV_analysis.py`) using LSP rasters in `/path/to/sample_project/LSP/for_seg`:

```bash
python3 analyse_SP.py --LSP-dir /path/to/sample_project/LSP/for_seg
```

If eCognition step-20 and step-5 CSV files have already been generated (stored in `step20/` and `step5/` subdirectories), run with `--skip-ecognition`:

```bash
python3 analyse_SP.py --LSP-dir /path/to/sample_project/LSP/for_seg --skip-ecognition
```

To run `LV_analysis.py` standalone on an existing step-5 Excel file and generate the LV/ROC plot:

```bash
python3 LV_analysis.py -f LV_test_step5.xlsx --min-stable-len 3 -o LV_test_step5_analysis.xlsx --plot
```

#### 3. Perform elementary land surface segmentation.

This command executes elementary land surface segmentation based on predefined import template and predefined ruleset, with scale parameter 150. It uses Trimble eCognition server via command-line engine in docker container. The final shapefile is saved in directory `/mnt/results/sample_project`.

```bash
python3 segment_dem.py --img_dir /mnt/img_data/sample_project/LSP/for_seg \
--results_dir /mnt/results/sample_project --sp 150 \
--import_tmpl_file /mnt/import_dem_seg.xml --ruleset /mnt/dem_seg.dcp
```
### License

This project is licensed under the MIT License.

[^1]: Minár, J., Drăguţ, L., Evans, I. S., Feciskanin, R., Gallay, M., Jenčo, M., & Popov, A. (2024). Physical geomorphometry for elementary land surface segmentation and digital geomorphological mapping. Earth-Science Reviews, 248, 104631. https://doi.org/10.1016/J.EARSCIREV.2023.104631
