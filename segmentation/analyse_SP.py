#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyse_SP.py

Scale Parameter (SP) Analysis for Physically-Based Land Surface Segmentation.

Workflow (executed inside ``analyse_sp``):
  Step 1: Copy LSP rasters from ``LSP_dir`` into ``/mnt/data/eCognition/img_data/SP_test/``
          (mapped to ``/mnt/img_data/SP_test/`` in the eCognition Docker container)
          and execute eCognition Server with step 20 ruleset (``/mnt/LV_test_step20.dcp``).
          Copy generated CSVs into ``<LSP_dir>/SP/step20/``.
  Step 2: Merge step 20 CSV files into ``LV_test_step20.xlsx`` and detect the knee SP.
          Delete temporary step 20 CSV files after merging (unless ``--keep-csv``).
  Step 3: Create step 20 LV/ROC graph (``LV_step20.png``) with knee SP threshold line.
  Step 4: Execute eCognition Server with step 5 ruleset (``/mnt/LV_test_slice.dcp``)
          using ``Start_SP = knee_sp`` and ``Stop_SP = 505``.
          Copy generated CSVs into ``<LSP_dir>/SP/step5/``.
  Step 5: Merge step 5 CSV files into ``LV_test_step5.xlsx``.
          Delete temporary step 5 CSV files after merging (unless ``--keep-csv``).
  Step 6: Run ``LV_analysis.py`` on ``LV_test_step5.xlsx`` (SP analysis, optimum selection,
          console summary, twin-axis LV/ROC plot, and final Excel output).
"""

import argparse
import ast
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
import pandas as pd

from LV_analysis import (
    DEFAULT_DIP_LOW_M,
    DEFAULT_FALLBACK_TO_PLATEAU_END,
    DEFAULT_FLAT_DLV,
    DEFAULT_FLAT_ROC,
    DEFAULT_MAX_OPTIMA,
    DEFAULT_MIN_DISTANCE,
    DEFAULT_MIN_STABLE_LEN,
    run_lv_analysis,
)

# eCognition server <-> Docker container path mapping
SERVER_ECOGNITION_ROOT = Path("/mnt/data/eCognition")
CONTAINER_MOUNT_ROOT = Path("/mnt")
ECOGNITION_PROJECT_REL = Path("img_data/SP_test")
ECOGNITION_RESULTS_REL = Path("results/SP_test/SP")

DEFAULT_CONTAINER_NAME = "ecognition-cle"
DEFAULT_IMPORT_TMPL = "/mnt/import_dem_seg.xml"
DEFAULT_RULESET_STEP20 = "/mnt/LV_test_step20.dcp"
DEFAULT_RULESET_STEP5 = "/mnt/LV_test_slice.dcp"

RASTER_EXTENSIONS = {
    ".tif", ".tiff", ".img", ".rst", ".asc", ".vrt",
    ".dat", ".bil", ".bip", ".bsq", ".sdat",
}
SIDECAR_EXTENSIONS = {".tfw", ".jgw", ".pgw", ".wld", ".hdr", ".ovr", ".aux.xml", ".prj"}

CSV_COLUMN_MAP = {
    "SP_list.csv": "SP",
    "NO_list.csv": "NO",
    "LV_list.csv": "LV",
    "SD_list.csv": "SD",
    "Diff_list.csv": "Diff",
}


def map_server_to_container(
    server_path: Path,
    server_root: Path = SERVER_ECOGNITION_ROOT,
    container_root: Path = CONTAINER_MOUNT_ROOT,
) -> str:
    """Map a server path under ``server_root`` to its ``container_root`` POSIX path."""
    rel = server_path.relative_to(server_root)
    return (container_root / rel).as_posix()


def run_command(command: List[str]) -> None:
    """Run a subprocess command and print its output."""
    print(f"Executing: {' '.join(command)}")
    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        if result.stdout:
            print("Stdout:", result.stdout)
        if result.stderr:
            print("Stderr:", result.stderr)
    except subprocess.CalledProcessError as exc:
        print(f"Error executing command: {' '.join(command)}", file=sys.stderr)
        if exc.stdout:
            print("Stdout:", exc.stdout, file=sys.stderr)
        if exc.stderr:
            print("Stderr:", exc.stderr, file=sys.stderr)
        raise


def copy_lsp_rasters_to_ecognition(
    LSP_dir: Path,
    ecognition_project_dir: Path,
) -> List[Path]:
    """Copy LSP raster files (and sidecars) from ``LSP_dir`` to ``ecognition_project_dir``."""
    if not LSP_dir.is_dir():
        raise FileNotFoundError(f"LSP_dir '{LSP_dir}' does not exist or is not a directory.")

    ecognition_project_dir.mkdir(parents=True, exist_ok=True)
    copied: List[Path] = []

    for item in sorted(LSP_dir.iterdir()):
        if not item.is_file():
            continue
        name_lower = item.name.lower()
        is_raster = item.suffix.lower() in RASTER_EXTENSIONS
        is_sidecar = any(name_lower.endswith(ext) for ext in SIDECAR_EXTENSIONS)
        if is_raster or is_sidecar:
            dest = ecognition_project_dir / item.name
            shutil.copy2(item, dest)
            copied.append(dest)

    if not copied:
        print(f"Warning: No LSP raster files found to copy in '{LSP_dir}'.")
    else:
        print(f"Copied {len(copied)} LSP raster/sidecar file(s) to '{ecognition_project_dir}'.")
    return copied


def run_ecognition(
    start_sp: Optional[Union[int, float]],
    stop_sp: Optional[Union[int, float]],
    img_dir: str,
    results_dir: str,
    import_tmpl_file: str = DEFAULT_IMPORT_TMPL,
    ruleset: str = DEFAULT_RULESET_STEP20,
    container_name: str = DEFAULT_CONTAINER_NAME,
) -> None:
    """Execute eCognition server via Docker for scale parameter analysis."""
    out_dir_param = results_dir.rstrip("/") + "/"

    docker_command = [
        "docker", "exec", container_name,
        "./DIACmdEngine",
    ]
    if start_sp is not None and stop_sp is not None:
        docker_command.extend([
            f"param:Start_SP={int(round(float(start_sp)))}",
            f"param:Stop_SP={int(round(float(stop_sp)))}",
        ])

    docker_command.extend([
        f"image-dir={img_dir}",
        "import-connector=import_dem_seg",
        f"import-connector-file={import_tmpl_file}",
        f"ruleset={ruleset}",
        f"output-dir={out_dir_param}",
    ])

    run_command(docker_command)


def find_csv_dir(base_dir: Path) -> Optional[Path]:
    """Locate directory containing ``SP_list.csv`` (checking ``results`` subfolder first)."""
    sub_results = base_dir / "results"
    if (sub_results / "SP_list.csv").is_file():
        return sub_results
    if (base_dir / "SP_list.csv").is_file():
        return base_dir
    return None


def copy_csvs_to_sp_folder(source_dir: Path, dest_sp_dir: Path) -> List[Path]:
    """Copy generated CSV files from ``source_dir`` into ``dest_sp_dir``."""
    if not source_dir.is_dir():
        raise FileNotFoundError(f"CSV source directory '{source_dir}' does not exist.")

    dest_sp_dir.mkdir(parents=True, exist_ok=True)
    copied: List[Path] = []
    for csv_file in sorted(source_dir.glob("*.csv")):
        dest = dest_sp_dir / csv_file.name
        if csv_file.resolve() != dest.resolve():
            shutil.copy2(csv_file, dest)
        copied.append(dest)

    if not copied:
        raise FileNotFoundError(f"No CSV files found in '{source_dir}'.")

    print(f"Copied {len(copied)} CSV file(s) into '{dest_sp_dir}'.")
    return copied


def delete_csv_files(csv_dir: Path, csv_files: Optional[List[Path]] = None) -> None:
    """Delete temporary CSV files in ``csv_dir`` after merging into Excel."""
    deleted = 0
    if csv_files:
        for path in csv_files:
            if path.is_file():
                path.unlink()
                deleted += 1
    for leftover in csv_dir.glob("*_list.csv"):
        if leftover.is_file():
            leftover.unlink()
            deleted += 1
    lv_csv = csv_dir / "LV.csv"
    if lv_csv.is_file():
        lv_csv.unlink()
        deleted += 1
    print(f"Deleted {deleted} temporary CSV file(s) from '{csv_dir}'.")


def read_ecognition_csv(csv_path: Path, expected_name: str) -> Tuple[pd.Series, Optional[str]]:
    """Read an eCognition semicolon-delimited array CSV or standard single-column CSV."""
    try:
        raw_lines = [
            line.strip()
            for line in csv_path.read_text(encoding="utf-8-sig").splitlines()
            if line.strip()
        ]
    except Exception as exc:
        raise RuntimeError(f"Unable to read '{csv_path}': {exc}") from exc

    if not raw_lines:
        raise RuntimeError(f"CSV file '{csv_path}' is empty.")

    if len(raw_lines) >= 2 and ";" in raw_lines[1] and "[" in raw_lines[1]:
        parts = raw_lines[1].split(";", 3)
        scene_name = parts[0].strip() if parts[0].strip() else None
        array_str = parts[-1].strip()
        try:
            values = ast.literal_eval(array_str)
        except (SyntaxError, ValueError) as exc:
            raise RuntimeError(f"Failed to parse array values in '{csv_path}': {exc}") from exc
        if not isinstance(values, list) or not values:
            raise RuntimeError(f"Parsed array in '{csv_path}' is empty or invalid.")
        series = pd.Series(pd.to_numeric(values, errors="raise"), name=expected_name)
        return series, scene_name

    df = pd.read_csv(csv_path)
    if df.empty:
        raise RuntimeError(f"CSV file '{csv_path}' is empty.")
    series = pd.to_numeric(df.iloc[:, 0], errors="raise")
    series.name = expected_name
    return series, None


def detect_knee(sp: np.ndarray, lv: np.ndarray) -> Tuple[int, np.ndarray]:
    """Detect the knee/elbow of the LV-vs-SP curve by max distance from the chord."""
    sp_arr = np.asarray(sp, dtype=float)
    lv_arr = np.asarray(lv, dtype=float)
    x = (sp_arr - sp_arr.min()) / (np.ptp(sp_arr) or 1.0)
    y = (lv_arr - lv_arr.min()) / (np.ptp(lv_arr) or 1.0)
    x0, y0, x1, y1 = x[0], y[0], x[-1], y[-1]
    denom = np.hypot(x1 - x0, y1 - y0) or 1.0
    dist = ((y1 - y0) * x - (x1 - x0) * y + x1 * y0 - y1 * x0) / denom
    knee_idx = int(np.argmax(-dist))
    return knee_idx, -dist


def merge_csv(
    csv_dir: Path,
    out_xlsx: Path,
    detect_knee_sp: bool = False,
) -> Tuple[Optional[int], Optional[str]]:
    """Combine eCognition CSVs, compute LV/dLV/FR/ROC, optionally detect knee SP, and save XLSX."""
    if not csv_dir.is_dir():
        raise FileNotFoundError(f"CSV directory '{csv_dir}' does not exist.")

    columns: Dict[str, pd.Series] = {}
    detected_scene: Optional[str] = None

    for file_name, col_name in CSV_COLUMN_MAP.items():
        candidate = csv_dir / file_name
        if candidate.is_file():
            series, scene_name = read_ecognition_csv(candidate, col_name)
            columns[col_name] = series
            if detected_scene is None and scene_name:
                detected_scene = scene_name

    for req in ("SP", "NO"):
        if req not in columns:
            raise RuntimeError(f"Required CSV '{req}_list.csv' not found in '{csv_dir}'.")

    if "LV" not in columns:
        if "SD" not in columns:
            raise RuntimeError(f"Neither 'LV_list.csv' nor 'SD_list.csv' found in '{csv_dir}'.")
        if (columns["NO"] == 0).any():
            raise RuntimeError("Cannot compute LV = SD / NO because NO contains zero.")
        lv_series = columns["SD"] / columns["NO"]
        lv_series.name = "LV"
        columns["LV"] = lv_series

    lengths = {len(s) for s in columns.values()}
    if len(lengths) != 1:
        raise RuntimeError(
            f"CSV files have mismatching row counts: { {k: len(v) for k, v in columns.items()} }"
        )

    ordered_cols = [columns[c] for c in ("SP", "NO", "SD", "Diff", "LV") if c in columns]
    df = pd.concat(ordered_cols, axis=1)

    df["dLV"] = df["LV"].diff()
    lv_grad = df["LV"].diff() / df["SP"].diff()
    abs_grad = lv_grad.abs()
    median_abs_grad = abs_grad.median()
    if pd.notna(median_abs_grad) and median_abs_grad != 0:
        df["FR"] = abs_grad / median_abs_grad
    else:
        df["FR"] = pd.NA
    df["ROC"] = (df["dLV"] / df["LV"].shift(1)) * 100.0

    knee_sp: Optional[int] = None
    if detect_knee_sp and len(df) >= 3:
        knee_idx, _ = detect_knee(df["SP"].to_numpy(), df["LV"].to_numpy())
        knee_sp = int(df["SP"].iloc[knee_idx])

    out_xlsx.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="LV", index=False)
        if knee_sp is not None:
            pd.DataFrame({"Knee_SP": [knee_sp]}).to_excel(writer, sheet_name="Knee", index=False)

    print(f"Merged CSVs saved to '{out_xlsx}'" + (f" (Knee SP = {knee_sp})" if knee_sp is not None else ""))
    return knee_sp, detected_scene


def create_graph(
    input_step_xls: Path,
    knee_sp: Optional[int],
    output_png_file: Path,
) -> None:
    """Create step 20 LV + ROC plot with a vertical threshold line at ``knee_sp``."""
    try:
        import matplotlib
        if "MPLBACKEND" not in os.environ:
            try:
                import matplotlib.pyplot as plt
            except Exception:
                matplotlib.use("Agg")
                import matplotlib.pyplot as plt
        else:
            import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not available for plotting.")
        return

    step_sheets = pd.read_excel(input_step_xls, sheet_name=None, header=0)
    sheet_name = "LV" if "LV" in step_sheets else list(step_sheets.keys())[0]
    df = step_sheets[sheet_name]

    if "SP" not in df.columns or "LV" not in df.columns:
        print(f"Skipping {sheet_name}: Required columns 'SP' and 'LV' not found.")
        return

    fig, ax1 = plt.subplots(figsize=(10, 6))
    x_step = df["SP"].values
    ax1.plot(x_step, df["LV"].values, label="LV", color="tab:blue")
    ax1.set_title(f"{sheet_name} (Step 20)")
    ax1.set_xlabel("SP")
    ax1.set_ylabel("LV")

    ax2 = ax1.twinx()
    if "ROC" in df.columns:
        ax2.plot(x_step, df["ROC"].values, color="grey", linestyle=":", alpha=0.7, label="ROC")
        ax2.set_ylabel("ROC (%)", color="grey")
        ax2.tick_params(axis="y", labelcolor="grey")
        ymin = df["ROC"].min() - 1
        ymax = 20
        if pd.notna(ymin) and ymin < ymax:
            ax2.set_ylim([ymin, ymax])

    sp_thr = knee_sp
    if sp_thr is None and "Knee" in step_sheets and "Knee_SP" in step_sheets["Knee"].columns:
        sp_thr = int(step_sheets["Knee"]["Knee_SP"].iloc[0])

    if sp_thr is not None:
        ax1.axvline(x=sp_thr, color="g", linestyle="--", label=f"Knee SP ({sp_thr})")

    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="center right")
    ax1.grid(True)

    output_png_file.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    plt.savefig(output_png_file, dpi=300)
    plt.close(fig)
    print(f"Step 20 graph saved to '{output_png_file}'")


def _resolve_step_csv_dir(
    step_name: str,
    LSP_dir: Path,
    sp_root: Path,
    docker_results_dir: Optional[Path],
    skip_ecognition: bool,
) -> Tuple[Path, List[Path]]:
    """Locate step CSVs and copy them into ``<LSP_dir>/SP/<step_name>``."""
    target_step_dir = sp_root / step_name
    if not skip_ecognition and docker_results_dir is not None:
        src = find_csv_dir(docker_results_dir / step_name)
        if src is None:
            raise FileNotFoundError(
                f"eCognition CSV results not found under '{docker_results_dir / step_name}'."
            )
        copied = copy_csvs_to_sp_folder(src, target_step_dir)
        return target_step_dir, copied

    # skip_ecognition: check <LSP_dir>/SP/<step_name> first, then <LSP_dir>/<step_name>
    for candidate_base in (target_step_dir, LSP_dir / step_name):
        found = find_csv_dir(candidate_base)
        if found is not None:
            copied = copy_csvs_to_sp_folder(found, target_step_dir)
            return target_step_dir, copied

    raise FileNotFoundError(
        f"No '{step_name}' CSV files found in '{target_step_dir}' or '{LSP_dir / step_name}'."
    )


def analyse_sp(
    LSP_dir: Union[str, Path],
    results_dir: Optional[Union[str, Path]] = None,
    output_xls_step20: Optional[Union[str, Path]] = None,
    output_graph_step20: Optional[Union[str, Path]] = None,
    output_xls_step5: Optional[Union[str, Path]] = None,
    output_xls_analysis: Optional[Union[str, Path]] = None,
    output_graph_step5: Optional[Union[str, Path]] = None,
    ecognition_root: Union[str, Path] = SERVER_ECOGNITION_ROOT,
    container_name: str = DEFAULT_CONTAINER_NAME,
    skip_ecognition: bool = False,
    keep_csv: bool = False,
    flat_dlv: float = DEFAULT_FLAT_DLV,
    flat_roc: float = DEFAULT_FLAT_ROC,
    dip_low_m: float = DEFAULT_DIP_LOW_M,
    min_stable_len: int = 3,
    fallback_to_plateau_end: bool = DEFAULT_FALLBACK_TO_PLATEAU_END,
    min_distance: float = DEFAULT_MIN_DISTANCE,
    max_optima: int = DEFAULT_MAX_OPTIMA,
    strict_distance: bool = False,
) -> Dict[str, Any]:
    """Execute the full 6-step Scale Parameter analysis workflow."""
    lsp_path = Path(LSP_dir)
    if not lsp_path.is_dir():
        raise FileNotFoundError(f"LSP_dir '{lsp_path}' does not exist or is not a directory.")

    ecog_root = Path(ecognition_root)
    sp_root = lsp_path / "SP"
    sp_root.mkdir(parents=True, exist_ok=True)

    docker_results_dir: Optional[Path] = None
    container_img_dir: Optional[str] = None

    if not skip_ecognition:
        ecog_project_dir = ecog_root / ECOGNITION_PROJECT_REL
        docker_results_dir = Path(results_dir) if results_dir else (ecog_root / ECOGNITION_RESULTS_REL)
        container_img_dir = map_server_to_container(ecog_project_dir, server_root=ecog_root)
        container_step20_dir = map_server_to_container(docker_results_dir / "step20", server_root=ecog_root)
        container_step5_dir = map_server_to_container(docker_results_dir / "step5", server_root=ecog_root)

        print("Step 1: Copying LSP rasters and executing eCognition step 20...")
        copy_lsp_rasters_to_ecognition(lsp_path, ecog_project_dir)
        run_ecognition(
            start_sp=None,
            stop_sp=None,
            img_dir=container_img_dir,
            results_dir=container_step20_dir,
            import_tmpl_file=DEFAULT_IMPORT_TMPL,
            ruleset=DEFAULT_RULESET_STEP20,
            container_name=container_name,
        )
    else:
        print("Step 1: Skipping eCognition server command for step 20.")

    # Step 2: Process step 20 CSV files -> LV_test_step20.xlsx & detect knee SP
    print("Step 2: Processing step 20 CSV files...")
    step20_sp_dir, step20_csvs = _resolve_step_csv_dir(
        "step20", lsp_path, sp_root, docker_results_dir, skip_ecognition
    )
    xls_step20 = Path(output_xls_step20) if output_xls_step20 else (sp_root / "LV_test_step20.xlsx")
    knee_sp, _ = merge_csv(step20_sp_dir, out_xlsx=xls_step20, detect_knee_sp=True)
    if not keep_csv:
        delete_csv_files(step20_sp_dir, step20_csvs)

    # Step 3: Create step 20 graph
    print("Step 3: Creating step 20 LV graph...")
    png_step20 = Path(output_graph_step20) if output_graph_step20 else (sp_root / "LV_step20.png")
    create_graph(xls_step20, knee_sp, png_step20)

    # Step 4: Segmentations with SP step 5 (eCognition Server)
    if not skip_ecognition:
        print(f"Step 4: Executing eCognition step 5 (Start_SP={knee_sp}, Stop_SP=505)...")
        run_ecognition(
            start_sp=knee_sp,
            stop_sp=505,
            img_dir=container_img_dir,
            results_dir=container_step5_dir,
            import_tmpl_file=DEFAULT_IMPORT_TMPL,
            ruleset=DEFAULT_RULESET_STEP5,
            container_name=container_name,
        )
    else:
        print("Step 4: Skipping eCognition server command for step 5.")

    # Step 5: Process step 5 CSV files -> LV_test_step5.xlsx
    print("Step 5: Processing step 5 CSV files...")
    step5_sp_dir, step5_csvs = _resolve_step_csv_dir(
        "step5", lsp_path, sp_root, docker_results_dir, skip_ecognition
    )
    xls_step5 = Path(output_xls_step5) if output_xls_step5 else (sp_root / "LV_test_step5.xlsx")
    merge_csv(step5_sp_dir, out_xlsx=xls_step5, detect_knee_sp=False)
    if not keep_csv:
        delete_csv_files(step5_sp_dir, step5_csvs)

    # Step 6: Analyze SP metrics from LV_test_step5.xlsx using LV_analysis.py
    print("Step 6: Analyzing SP with LV_analysis.py...")
    xls_analysis = Path(output_xls_analysis) if output_xls_analysis else (sp_root / "LV_test_step5_analysis.xlsx")
    png_step5 = Path(output_graph_step5) if output_graph_step5 else (sp_root / "LV_test_step5_analysis.png")

    lv_result = run_lv_analysis(
        input_file=xls_step5,
        sheet_name="LV",
        output_file=xls_analysis,
        flat_dlv=flat_dlv,
        flat_roc=flat_roc,
        dip_low_m=dip_low_m,
        min_stable_len=min_stable_len,
        fallback_to_plateau_end=fallback_to_plateau_end,
        min_distance=min_distance,
        max_optima=max_optima,
        strict_distance=strict_distance,
        force_reanalyze=True,
        plot=True,
        plot_output=png_step5,
    )

    return {
        "knee_sp": knee_sp,
        "xls_step20": xls_step20,
        "graph_step20": png_step20,
        "xls_step5": xls_step5,
        "xls_analysis": xls_analysis,
        "graph_step5": png_step5,
        "lv_result": lv_result,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Scale Parameter analysis (step 20 + step 5 + LV_analysis) for land surface segmentation."
    )
    parser.add_argument(
        "-i", "--LSP-dir", "--lsp-dir",
        dest="LSP_dir",
        required=True,
        help="Directory where input LSP rasters are stored (SP subfolder will be created inside).",
    )
    parser.add_argument(
        "--results-dir",
        default=None,
        help="Server directory for eCognition Docker outputs (default: /mnt/data/eCognition/results/SP_test/SP).",
    )
    parser.add_argument(
        "--ecognition-root",
        default=str(SERVER_ECOGNITION_ROOT),
        help=f"Server path mapped to /mnt in eCognition container (default: {SERVER_ECOGNITION_ROOT}).",
    )
    parser.add_argument(
        "--container-name",
        default=DEFAULT_CONTAINER_NAME,
        help=f"eCognition Docker container name (default: {DEFAULT_CONTAINER_NAME}).",
    )
    parser.add_argument(
        "--output-xls-step20",
        default=None,
        help="Path for step 20 Excel file (default: <LSP_dir>/SP/LV_test_step20.xlsx).",
    )
    parser.add_argument(
        "--output-graph-step20",
        default=None,
        help="Path for step 20 PNG graph (default: <LSP_dir>/SP/LV_step20.png).",
    )
    parser.add_argument(
        "--output-xls-step5",
        default=None,
        help="Path for step 5 Excel file (default: <LSP_dir>/SP/LV_test_step5.xlsx).",
    )
    parser.add_argument(
        "-o", "--output",
        default=None,
        help="Path for final LV_analysis Excel file (default: <LSP_dir>/SP/LV_test_step5_analysis.xlsx).",
    )
    parser.add_argument(
        "--output-graph",
        default=None,
        help="Path for final LV_analysis PNG graph (default: <LSP_dir>/SP/LV_test_step5_analysis.png).",
    )
    parser.add_argument(
        "--skip-ecognition",
        action="store_true",
        help="Skip eCognition Docker commands and process existing step20/step5 CSV files.",
    )
    parser.add_argument(
        "--keep-csv",
        action="store_true",
        help="Keep CSV files in <LSP_dir>/SP after merging into Excel (default: delete them).",
    )
    # Forwardable LV_analysis parameters
    parser.add_argument("--flat-dlv", type=float, default=DEFAULT_FLAT_DLV)
    parser.add_argument("--flat-roc", type=float, default=DEFAULT_FLAT_ROC)
    parser.add_argument("--dip-low-m", type=float, default=DEFAULT_DIP_LOW_M)
    parser.add_argument("--min-stable-len", type=int, default=3)
    parser.add_argument(
        "--fallback-plateau-end",
        action=argparse.BooleanOptionalAction,
        default=DEFAULT_FALLBACK_TO_PLATEAU_END,
    )
    parser.add_argument("--min-distance", "-d", type=float, default=DEFAULT_MIN_DISTANCE)
    parser.add_argument("--max-optima", type=int, default=DEFAULT_MAX_OPTIMA)
    parser.add_argument("--strict-distance", action="store_true")

    args = parser.parse_args()

    try:
        analyse_sp(
            LSP_dir=args.LSP_dir,
            results_dir=args.results_dir,
            output_xls_step20=args.output_xls_step20,
            output_graph_step20=args.output_graph_step20,
            output_xls_step5=args.output_xls_step5,
            output_xls_analysis=args.output,
            output_graph_step5=args.output_graph,
            ecognition_root=args.ecognition_root,
            container_name=args.container_name,
            skip_ecognition=args.skip_ecognition,
            keep_csv=args.keep_csv,
            flat_dlv=args.flat_dlv,
            flat_roc=args.flat_roc,
            dip_low_m=args.dip_low_m,
            min_stable_len=args.min_stable_len,
            fallback_to_plateau_end=args.fallback_plateau_end,
            min_distance=args.min_distance,
            max_optima=args.max_optima,
            strict_distance=args.strict_distance,
        )
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)

    print("Processing complete.")


if __name__ == "__main__":
    main()
