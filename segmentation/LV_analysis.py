#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LV_analysis.py
==============
Single-sheet Scale Parameter (SP) analysis, optimum selection,and plotting.


Default input file: LV_test_step5.xlsx
"""

import os
import sys
import argparse
from pathlib import Path
from typing import Optional, Dict, Union, List, Any
import pandas as pd
import numpy as np


# Default SP analysis parameters
DEFAULT_INPUT_FILE = "LV_test_step5.xlsx"
DEFAULT_FLAT_DLV = 1.0
DEFAULT_FLAT_ROC = 0.2
DEFAULT_DIP_LOW_M = -1.0
DEFAULT_MIN_STABLE_LEN = 3
DEFAULT_FALLBACK_TO_PLATEAU_END = True

# Default optimum selection parameters
DEFAULT_MIN_DISTANCE = 50.0
DEFAULT_MAX_OPTIMA = 3

# Columns allowed to import per AGENTS.md
REQUIRED_BASE_COLS = ['SP', 'NO', 'LV']
OPTIONAL_IMPORTED_COLS = ['dLV', 'ROC']
IGNORED_COLS = {'SD', 'Diff', 'FR'}


def get_level_sign(
    dlv: float,
    roc: float,
    flat_dlv: float = DEFAULT_FLAT_DLV,
    flat_roc: float = DEFAULT_FLAT_ROC,
) -> Optional[str]:
    """
    Classify a single level as flat ('F'), plus ('P'), or minus ('M').
    flat: abs(dLV) < flat_dlv AND abs(ROC) < flat_roc
    plus: positive dLV (and not flat)
    minus: negative dLV (and not flat)
    """
    if pd.isna(dlv) or pd.isna(roc):
        return None
    if abs(dlv) < flat_dlv and abs(roc) < flat_roc:
        return 'F'
    elif dlv > 0:
        return 'P'
    elif dlv < 0:
        return 'M'
    return 'F'


def analyze_sp(
    df: pd.DataFrame,
    flat_dlv: float = DEFAULT_FLAT_DLV,
    flat_roc: float = DEFAULT_FLAT_ROC,
    dip_low_m: float = DEFAULT_DIP_LOW_M,
    fallback_to_plateau_end: bool = DEFAULT_FALLBACK_TO_PLATEAU_END,
    min_stable_len: int = DEFAULT_MIN_STABLE_LEN,
    **kwargs,
) -> pd.DataFrame:
    """
    Perform Scale Parameter (SP) analysis on a single-sheet DataFrame.

    Parameters
    ----------
    df : pd.DataFrame
        Input DataFrame containing SP, NO, LV (and optionally dLV, ROC).
    flat_dlv : float
        Threshold for flat dLV (default: 1.0).
    flat_roc : float
        Threshold for flat ROC (default: 0.2; step 20 often uses 0.5).
    dip_low_m : float
        Threshold for provisional low dips (default: -1.0).
    fallback_to_plateau_end : bool
        If True (default), a stable plateau or long dip without negative M will
        select the last level of that feature instead of yielding no optimum.
    min_stable_len : int
        Minimum number of consecutive levels for stable plateau/dip
        (default: 2 for general/step 20, 3 for step 5).

    Returns
    -------
    pd.DataFrame
        DataFrame with imported columns plus M, Node_type, Dip_Plateau, Candidate.
    """
    if 'min_stable_levels' in kwargs:
        min_stable_len = kwargs['min_stable_levels']
    elif 'stable_len' in kwargs:
        min_stable_len = kwargs['stable_len']

    cols_to_use = [
        col for col in ['SP', 'NO', 'LV', 'dLV', 'ROC']
        if col in df.columns and col not in IGNORED_COLS
    ]

    for col in REQUIRED_BASE_COLS:
        if col not in cols_to_use:
            raise ValueError(f"Required column '{col}' is missing from input data.")

    df_result = df[cols_to_use].copy().reset_index(drop=True)

    if 'dLV' not in df_result.columns:
        df_result['dLV'] = df_result['LV'].diff()
    if 'ROC' not in df_result.columns:
        df_result['ROC'] = (df_result['dLV'] / df_result['LV'].shift(1)) * 100.0

    n_rows = len(df_result)

    # Step 1: Metric M = dLV / |NO.diff|, 0 where |NO.diff| == 0 or undefined
    no_diff = df_result['NO'].diff().abs()
    df_result['M'] = np.where(
        (no_diff == 0) | no_diff.isna(),
        0.0,
        df_result['dLV'] / no_diff,
    )

    # Step 2: Node Type Classification
    signs = [
        get_level_sign(dlv, roc, flat_dlv=flat_dlv, flat_roc=flat_roc)
        for dlv, roc in zip(df_result['dLV'], df_result['ROC'])
    ]
    node_types: List[Optional[str]] = [None] * n_rows
    for i in range(n_rows):
        if signs[i] is not None and i + 1 < n_rows and signs[i + 1] is not None:
            node_types[i] = signs[i] + signs[i + 1]
    df_result['Node_type'] = node_types

    # Step 3: Dips and Plateau Classification
    dip_plateau: List[Optional[str]] = [None] * n_rows
    valid_back = {'MM', 'MF', 'FM', 'FF'}

    # 3.1 Identify Dips (MP)
    d_seeds: List[int] = []
    for i in range(n_rows):
        if df_result.loc[i, 'Node_type'] == 'MP':
            dip_plateau[i] = 'D'
            d_seeds.append(i)

    # 3.2 Backward Extension of Dips
    for seed in d_seeds:
        curr = seed - 1
        while curr >= 0 and df_result.loc[curr, 'Node_type'] in valid_back:
            dip_plateau[curr] = 'D'
            curr -= 1

    # 3.3 Identify Plateau Seeds (FP, or SP=500 with FF/MF/FM)
    p_seeds: List[int] = []
    for i in range(n_rows):
        nt = df_result.loc[i, 'Node_type']
        sp_val = df_result.loc[i, 'SP']
        if nt == 'FP':
            dip_plateau[i] = 'P'
            p_seeds.append(i)
        elif sp_val == 500 and nt in ('FF', 'MF', 'FM'):
            dip_plateau[i] = 'P'
            p_seeds.append(i)

    # 3.4 Backward Extension of Plateaus
    for seed in p_seeds:
        curr = seed - 1
        while curr >= 0 and df_result.loc[curr, 'Node_type'] in valid_back:
            dip_plateau[curr] = 'P'
            curr -= 1

    df_result['Dip_Plateau'] = dip_plateau

    # Step 4: Candidate SP Levels
    candidate: List[Optional[str]] = [None] * n_rows

    dips = _group_contiguous_indices(df_result['Dip_Plateau'], 'D')
    plateaus = _group_contiguous_indices(df_result['Dip_Plateau'], 'P')

    # 4.3 Provisional & 4.4 Noise candidates
    target_nonstable_len = min_stable_len - 1
    for d in dips:
        if len(d) == target_nonstable_len:
            low_m_nodes = [idx for idx in d if df_result.loc[idx, 'M'] < dip_low_m]
            if low_m_nodes:
                candidate[low_m_nodes[-1]] = 'low dip'
            else:
                candidate[d[-1]] = 'noise/dip'

    for p in plateaus:
        if len(p) == target_nonstable_len:
            candidate[p[-1]] = 'noise/plateau'

    # Collect stable features (length >= min_stable_len) ordered by lowest SP
    stable_features: List[Dict[str, Any]] = []
    for p in plateaus:
        if len(p) >= min_stable_len:
            stable_features.append({
                'type': 'plateau',
                'indices': p,
                'min_sp': df_result.loc[p[0], 'SP'],
            })
    for d in dips:
        if len(d) >= min_stable_len:
            stable_features.append({
                'type': 'dip',
                'indices': d,
                'min_sp': df_result.loc[d[0], 'SP'],
            })

    stable_features.sort(key=lambda x: x['min_sp'])

    # 4.1 Primary & 4.2 Secondary candidates
    primary_assigned = False
    for feat in stable_features:
        indices = feat['indices']
        neg_m_indices = [idx for idx in indices if df_result.loc[idx, 'M'] < 0]
        if neg_m_indices:
            target_idx = neg_m_indices[-1]
        elif fallback_to_plateau_end:
            target_idx = indices[-1]
        else:
            continue

        if not primary_assigned:
            candidate[target_idx] = 'primary optimum'
            primary_assigned = True
        else:
            candidate[target_idx] = 'secondary optimum'

    df_result['Candidate'] = candidate
    return df_result


def _group_contiguous_indices(series: pd.Series, target_value: str) -> List[List[int]]:
    """Group contiguous row indices where series equals target_value."""
    groups: List[List[int]] = []
    current: List[int] = []
    for idx, val in enumerate(series):
        if val == target_value:
            current.append(idx)
        else:
            if current:
                groups.append(current)
                current = []
    if current:
        groups.append(current)
    return groups


def select_area_optimums(
    df: pd.DataFrame,
    area_name: str = "",
    min_distance: float = DEFAULT_MIN_DISTANCE,
    max_optima: int = DEFAULT_MAX_OPTIMA,
    strict_distance: bool = False,
) -> List[Dict[str, Any]]:
    """
    Select up to `max_optima` (default 3: 1 primary and up to 2 secondary) optimums for a sheet.
    """
    if 'Candidate' not in df.columns:
        raise ValueError("DataFrame must contain 'Candidate' column. Run SP analysis first.")

    cands = df[df['Candidate'].notna()].copy()
    if cands.empty:
        return []

    prim = cands[cands['Candidate'] == 'primary optimum']
    sec = cands[cands['Candidate'] == 'secondary optimum'].sort_values('SP')
    prov = cands[cands['Candidate'] == 'low dip'].sort_values('SP')
    noise = cands[cands['Candidate'].str.startswith('noise')].sort_values('SP')

    selected: List[Dict[str, Any]] = []

    # 1. Primary Optimum
    if not prim.empty:
        p_row = prim.iloc[0].to_dict()
        p_row['Area'] = area_name
        p_row['Optimum_Role'] = 'Primary Optimum'
        p_row['Candidate_Source'] = p_row.get('Candidate', 'primary optimum')
        selected.append(p_row)
    else:
        promoted = False
        for pool, label in [
            (sec, 'Primary Optimum (from secondary)'),
            (prov, 'Primary Optimum (from provisional)'),
            (noise, 'Primary Optimum (from noise)'),
        ]:
            if not pool.empty:
                p_row = pool.iloc[0].to_dict()
                p_row['Area'] = area_name
                p_row['Optimum_Role'] = label
                p_row['Candidate_Source'] = p_row.get('Candidate', '')
                selected.append(p_row)
                p_sp = p_row['SP']
                sec = sec[sec['SP'] != p_sp]
                prov = prov[prov['SP'] != p_sp]
                noise = noise[noise['SP'] != p_sp]
                promoted = True
                break
        if not promoted:
            return []

    p_sp = selected[0]['SP']
    max_secondaries = max_optima - 1

    # 2. Secondary Optimums
    if len(sec) > max_secondaries:
        s_pool = sec[sec['SP'] - p_sp >= min_distance]
        if len(s_pool) >= max_secondaries:
            s1_row = s_pool.iloc[0].to_dict()
            s1_row['Area'] = area_name
            s1_row['Optimum_Role'] = 'Secondary Optimum 1'
            s1_row['Candidate_Source'] = s1_row.get('Candidate', 'secondary optimum')
            selected.append(s1_row)
            s1_sp = s1_row['SP']

            s2_cands = s_pool[(s_pool['SP'] - s1_sp >= min_distance) & (s_pool['SP'] != s1_sp)]
            if not s2_cands.empty:
                s2_row = s2_cands.iloc[0].to_dict()
                s2_row['Area'] = area_name
                s2_row['Optimum_Role'] = 'Secondary Optimum 2'
                s2_row['Candidate_Source'] = s2_row.get('Candidate', 'secondary optimum')
                selected.append(s2_row)
            else:
                rem_pool = s_pool[s_pool['SP'] != s1_sp]
                if not rem_pool.empty:
                    furthest_idx = (rem_pool['SP'] - s1_sp).abs().argmax()
                    furthest = rem_pool.iloc[furthest_idx].to_dict()
                    furthest['Area'] = area_name
                    furthest['Optimum_Role'] = 'Secondary Optimum 2'
                    furthest['Candidate_Source'] = furthest.get('Candidate', 'secondary optimum')
                    selected.append(furthest)
        elif len(s_pool) == 1:
            s1_row = s_pool.iloc[0].to_dict()
            s1_row['Area'] = area_name
            s1_row['Optimum_Role'] = 'Secondary Optimum 1'
            s1_row['Candidate_Source'] = s1_row.get('Candidate', 'secondary optimum')
            selected.append(s1_row)
        else:
            furthest_idx = (sec['SP'] - p_sp).abs().argmax()
            furthest = sec.iloc[furthest_idx].to_dict()
            furthest['Area'] = area_name
            furthest['Optimum_Role'] = 'Secondary Optimum 1'
            furthest['Candidate_Source'] = furthest.get('Candidate', 'secondary optimum')
            selected.append(furthest)
    else:
        for _, r in sec.iterrows():
            r_dict = r.to_dict()
            r_dict['Area'] = area_name
            sec_num = len(selected)
            r_dict['Optimum_Role'] = f'Secondary Optimum {sec_num}'
            r_dict['Candidate_Source'] = r_dict.get('Candidate', 'secondary optimum')
            selected.append(r_dict)

    # 3. Supplement from provisional or noise if fewer than max_optima
    sel_sps = [x['SP'] for x in selected]

    for pool, p_name in [(prov, 'provisional'), (noise, 'noise')]:
        if len(selected) >= max_optima:
            break
        valid_candidates = [
            r for _, r in pool.iterrows()
            if all(abs(r['SP'] - s) >= min_distance for s in sel_sps)
        ]
        for r in valid_candidates:
            if len(selected) >= max_optima:
                break
            r_dict = r.to_dict()
            r_dict['Area'] = area_name
            sec_num = len(selected)
            r_dict['Optimum_Role'] = f'Secondary Optimum {sec_num} (from {p_name})'
            r_dict['Candidate_Source'] = r_dict.get('Candidate', p_name)
            selected.append(r_dict)
            sel_sps.append(r['SP'])

    if not strict_distance and len(selected) < max_optima:
        all_remaining = [
            (r, p_name)
            for pool, p_name in [(prov, 'provisional'), (noise, 'noise')]
            for _, r in pool.iterrows()
            if r['SP'] not in sel_sps
        ]

        while len(selected) < max_optima and all_remaining:
            best_cand, best_p_name, best_dist = None, None, -1
            for r, p_name in all_remaining:
                min_d = min(abs(r['SP'] - s) for s in sel_sps)
                if min_d > best_dist:
                    best_dist = min_d
                    best_cand = r
                    best_p_name = p_name
            if best_cand is not None and best_dist > 0:
                r_dict = best_cand.to_dict()
                r_dict['Area'] = area_name
                sec_num = len(selected)
                r_dict['Optimum_Role'] = f'Secondary Optimum {sec_num} (from {best_p_name})'
                r_dict['Candidate_Source'] = r_dict.get('Candidate', best_p_name)
                selected.append(r_dict)
                sel_sps.append(best_cand['SP'])
                all_remaining = [(r, p) for r, p in all_remaining if r['SP'] != best_cand['SP']]
            else:
                break

    prim_sp_val = selected[0]['SP']
    for i, item in enumerate(selected):
        item['Delta_SP_to_Primary'] = item['SP'] - prim_sp_val
        item['Delta_SP_to_Prev'] = 0.0 if i == 0 else item['SP'] - selected[i - 1]['SP']

    return selected


def build_overview_record(area_name: str, selected: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Build a single overview record summarizing selected optimums."""
    n_opt = len(selected)
    rec: Dict[str, Any] = {
        'Area': area_name,
        'Optima_Count': n_opt,
        'Optimum_Status': 'Complete (3 optima)' if n_opt >= 3 else f'Partial ({n_opt} optima)' if n_opt > 0 else 'No optima',
        'All_Selected_SPs': ", ".join(str(int(x['SP'])) for x in selected) if selected else "-",
        'Primary_SP': None,
        'Primary_LV': None,
        'Primary_Source': None,
        'Secondary_1_SP': None,
        'Secondary_1_LV': None,
        'Secondary_1_Source': None,
        'Secondary_2_SP': None,
        'Secondary_2_LV': None,
        'Secondary_2_Source': None,
    }

    if n_opt > 0:
        rec['Primary_SP'] = selected[0]['SP']
        rec['Primary_LV'] = selected[0].get('LV')
        rec['Primary_Source'] = selected[0].get('Candidate_Source')

    if n_opt > 1:
        rec['Secondary_1_SP'] = selected[1]['SP']
        rec['Secondary_1_LV'] = selected[1].get('LV')
        rec['Secondary_1_Source'] = selected[1].get('Candidate_Source')

    if n_opt > 2:
        rec['Secondary_2_SP'] = selected[2]['SP']
        rec['Secondary_2_LV'] = selected[2].get('LV')
        rec['Secondary_2_Source'] = selected[2].get('Candidate_Source')

    return rec


def print_summary(sheet_name: str, df: pd.DataFrame) -> None:
    """Print a formatted summary of all candidate SP levels identified in the sheet."""
    candidates = df[df['Candidate'].notna()][['SP', 'Node_type', 'Dip_Plateau', 'LV', 'dLV', 'ROC', 'M', 'Candidate']]
    print(f"\n{'='*80}")
    print(f"SP Analysis | Sheet: {sheet_name} | Total SP levels: {len(df)} | Candidates: {len(candidates)}")
    print(f"{'='*80}")
    if candidates.empty:
        print("  No candidate levels identified.")
    else:
        for _, row in candidates.iterrows():
            cand_type = row['Candidate']
            sp_val = int(row['SP'])
            node_type = row['Node_type']
            dip_plat = row['Dip_Plateau']
            m_val = row['M']
            lv_val = row['LV']
            print(f"  SP = {sp_val:3d} | {cand_type:<18} | Type: {node_type} ({dip_plat}) | LV: {lv_val:8.3f} | M: {m_val:7.4f}")
    print(f"{'='*80}\n")


def print_optimums_summary(overview_df: pd.DataFrame, selected_opts: List[Dict[str, Any]]) -> None:
    """Print formatted summary of the final selected optimums to console."""
    print(f"{'='*105}")
    print(f"{'Area':<22} | {'Optima':<7} | {'Primary SP':<11} | {'Secondary 1 SP':<15} | {'Secondary 2 SP':<15} | {'Status':<18}")
    print(f"{'-'*105}")
    for _, row in overview_df.iterrows():
        area = str(row['Area'])
        count = int(row['Optima_Count'])
        p_sp = f"{int(row['Primary_SP'])}" if pd.notna(row['Primary_SP']) else "-"
        s1_sp = f"{int(row['Secondary_1_SP'])}" if pd.notna(row['Secondary_1_SP']) else "-"
        s2_sp = f"{int(row['Secondary_2_SP'])}" if pd.notna(row['Secondary_2_SP']) else "-"
        status = str(row['Optimum_Status'])
        print(f"{area:<22} | {count:^7d} | {p_sp:^11} | {s1_sp:^15} | {s2_sp:^15} | {status:<18}")
    print(f"{'-'*105}")

    if selected_opts:
        print("Selected Optimums Details:")
        for opt in selected_opts:
            sp_val = int(opt['SP'])
            role = opt['Optimum_Role']
            src = opt.get('Candidate_Source', '')
            lv_val = opt.get('LV', float('nan'))
            m_val = opt.get('M', float('nan'))
            d_prim = int(opt.get('Delta_SP_to_Primary', 0))
            print(f"  SP = {sp_val:3d} | {role:<35} | Source: {src:<17} | LV: {lv_val:8.3f} | M: {m_val:7.4f} | dSP(prim): {d_prim:+4d}")
    else:
        print("  No optimums selected.")
    print(f"{'='*105}\n")


def plot_sp_analysis(
    df: pd.DataFrame,
    sheet_name: str,
    output_image_path: Optional[Union[str, Path]] = None,
    min_stable_len: int = DEFAULT_MIN_STABLE_LEN,
    selected_opts: Optional[List[Dict[str, Any]]] = None,
) -> None:
    """Plot LV curve, Plateau/Dip levels, candidate markers, and selected optimum annotations."""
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

    fig, ax1 = plt.subplots(figsize=(12, 6))
    ax1.plot(df['SP'], df['LV'], label='Local Variance (LV)', color='#2b5c8f', linewidth=2)

    p_df = df[df['Dip_Plateau'] == 'P']
    if not p_df.empty:
        ax1.scatter(p_df['SP'], p_df['LV'], color='orange', alpha=0.4, s=60, label='Plateau (P) levels')
    d_df = df[df['Dip_Plateau'] == 'D']
    if not d_df.empty:
        ax1.scatter(d_df['SP'], d_df['LV'], color='#4682b4', alpha=0.4, s=60, label='Dip (D) levels')

    color_map = {
        'primary optimum': ('#d9534f', '*', 180, 'Primary Optimum'),
        'secondary optimum': ('#e08a1e', 'D', 120, 'Secondary Optimum'),
        'low dip': ('#0275d8', '^', 90, 'Low Dip (Provisional)'),
        'noise/plateau': ('#f0ad4e', 'x', 50, 'Noise (Plateau)'),
        'noise/dip': ('#8e8e8e', 'o', 50, 'Noise (Dip)'),
    }

    selected_sp_roles: Dict[float, str] = {}
    if selected_opts:
        for opt in selected_opts:
            selected_sp_roles[opt['SP']] = opt['Optimum_Role']

    lv_span = df['LV'].max() - df['LV'].min()
    if pd.isna(lv_span) or lv_span == 0:
        lv_span = 1.0

    plotted_labels = set()
    for _, row in df[df['Candidate'].notna()].iterrows():
        cand = row['Candidate']
        if cand in color_map:
            color, marker, size, label = color_map[cand]
            lbl = label if label not in plotted_labels else None
            plotted_labels.add(label)
            ax1.scatter(row['SP'], row['LV'], color=color, marker=marker, s=size, label=lbl, zorder=5)

            if 'optimum' in cand or row['SP'] in selected_sp_roles:
                role_tag = cand.split()[0] if 'optimum' in cand else 'selected'
                ax1.annotate(
                    f"SP={int(row['SP'])}\n({role_tag})",
                    xy=(row['SP'], row['LV']),
                    xytext=(row['SP'], row['LV'] + lv_span * 0.04),
                    arrowprops=dict(facecolor=color, shrink=0.05, width=1, headwidth=6),
                    fontsize=9,
                    ha='center',
                    fontweight='bold',
                )

    ax1.set_title("SP Analysis", fontsize=14, fontweight='bold')
    ax1.set_xlabel("Scale Parameter (SP)", fontsize=11)
    ax1.set_ylabel("Local Variance (LV)", fontsize=11)
    ax1.grid(True, linestyle='--', alpha=0.5)

    # Twin Y axis for ROC
    if 'ROC' in df.columns:
        ax2 = ax1.twinx()
        ax2.plot(df['SP'], df['ROC'], color='grey', linestyle=':', alpha=0.7, label='ROC (%)')
        ax2.set_ylabel("ROC (%)", color='grey', fontsize=11)
        ax2.tick_params(axis='y', labelcolor='grey')
        lines1, labels1 = ax1.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax1.legend(lines1 + lines2, labels1 + labels2, loc='best', framealpha=0.9)
    else:
        ax1.legend(loc='best', framealpha=0.9)

    fig.tight_layout()

    if output_image_path:
        plt.savefig(output_image_path, dpi=300)
        print(f"Plot saved to: {output_image_path}")
    else:
        plt.show()
    plt.close(fig)


def save_analysis_workbook(
    output_path: Union[str, Path],
    sheet_name: str,
    analyzed_df: pd.DataFrame,
    selected_opts: List[Dict[str, Any]],
) -> None:
    """
    Save single-sheet analysis and selected optimums to an Excel workbook.
    """
    output_path = Path(output_path)
    cols_opt_order = [
        'Area', 'Optimum_Role', 'SP', 'NO', 'LV', 'dLV', 'ROC', 'M',
        'Node_type', 'Dip_Plateau', 'Candidate_Source',
        'Delta_SP_to_Primary', 'Delta_SP_to_Prev',
    ]

    if selected_opts:
        df_sel = pd.DataFrame(selected_opts)
        cols_present = [c for c in cols_opt_order if c in df_sel.columns]
        df_sel = df_sel[cols_present]
    else:
        df_sel = pd.DataFrame({'Note': ['No optimum candidates found for this sheet.']})

    analysis_sheet_title = sheet_name[:31] if sheet_name else "Analysis"
    if analysis_sheet_title == "Selected_Optima":
        analysis_sheet_title = f"{analysis_sheet_title[:22]}_Analysis"

    with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
        analyzed_df.to_excel(writer, sheet_name=analysis_sheet_title, index=False)
        df_sel.to_excel(writer, sheet_name="Selected_Optima", index=False)

    print(f"Results successfully saved to: {output_path}")


def run_lv_analysis(
    input_file: Union[str, Path] = DEFAULT_INPUT_FILE,
    sheet_name: Optional[str] = None,
    output_file: Optional[Union[str, Path]] = None,
    flat_dlv: float = DEFAULT_FLAT_DLV,
    flat_roc: float = DEFAULT_FLAT_ROC,
    dip_low_m: float = DEFAULT_DIP_LOW_M,
    min_stable_len: int = DEFAULT_MIN_STABLE_LEN,
    fallback_to_plateau_end: bool = DEFAULT_FALLBACK_TO_PLATEAU_END,
    min_distance: float = DEFAULT_MIN_DISTANCE,
    max_optima: int = DEFAULT_MAX_OPTIMA,
    strict_distance: bool = False,
    force_reanalyze: bool = True,
    plot: bool = False,
    plot_output: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """
    Run full single-sheet LV / SP analysis, optimum selection, summary printing,
    optional plotting, and Excel output.
    """
    input_path = Path(input_file)
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    xl = pd.ExcelFile(input_path)
    if not xl.sheet_names:
        raise ValueError(f"No sheets found in {input_path}")

    if sheet_name is None:
        target_sheet = xl.sheet_names[0]
        if len(xl.sheet_names) > 1:
            print(f"No sheet specified. Processing first sheet: '{target_sheet}' (available: {xl.sheet_names})")
    else:
        if sheet_name not in xl.sheet_names:
            raise ValueError(f"Sheet '{sheet_name}' not found in {input_path}. Available sheets: {xl.sheet_names}")
        target_sheet = sheet_name

    df_raw = pd.read_excel(input_path, sheet_name=target_sheet)

    if 'Candidate' not in df_raw.columns or force_reanalyze:
        analyzed_df = analyze_sp(
            df_raw,
            flat_dlv=flat_dlv,
            flat_roc=flat_roc,
            dip_low_m=dip_low_m,
            fallback_to_plateau_end=fallback_to_plateau_end,
            min_stable_len=min_stable_len,
        )
    else:
        analyzed_df = df_raw.copy()

    selected_opts = select_area_optimums(
        df=analyzed_df,
        area_name=target_sheet,
        min_distance=min_distance,
        max_optima=max_optima,
        strict_distance=strict_distance,
    )
    overview_df = pd.DataFrame([build_overview_record(target_sheet, selected_opts)])

    print_summary(target_sheet, analyzed_df)
    print_optimums_summary(overview_df, selected_opts)

    if plot:
        img_path = Path(plot_output) if plot_output else Path("LV_analysis.png")
        plot_sp_analysis(
            analyzed_df,
            target_sheet,
            output_image_path=img_path,
            min_stable_len=min_stable_len,
            selected_opts=selected_opts,
        )

    if output_file is not None:
        save_analysis_workbook(
            output_path=output_file,
            sheet_name=target_sheet,
            analyzed_df=analyzed_df,
            selected_opts=selected_opts,
        )

    return {
        'sheet_name': target_sheet,
        'analyzed_df': analyzed_df,
        'overview_df': overview_df,
        'selected_optimums': selected_opts,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Single-sheet Scale Parameter (SP) analysis, optimum selection, summary, and plotting."
    )
    parser.add_argument(
        "-f", "--file",
        default=DEFAULT_INPUT_FILE,
        help=f"Path to input Excel file (default: {DEFAULT_INPUT_FILE})",
    )
    parser.add_argument(
        "-s", "--sheet",
        default="LV",
        help="Sheet name to analyze (default: LV)",
    )
    parser.add_argument(
        "-o", "--output",
        default=None,
        help="Output Excel file path to save analysis and Selected_Optima sheets",
    )
    parser.add_argument(
        "--flat-dlv",
        type=float,
        default=DEFAULT_FLAT_DLV,
        help=f"Parameter flat_dLV (default: {DEFAULT_FLAT_DLV})",
    )
    parser.add_argument(
        "--flat-roc",
        type=float,
        default=DEFAULT_FLAT_ROC,
        help=f"Parameter flat_ROC (default: {DEFAULT_FLAT_ROC})",
    )
    parser.add_argument(
        "--dip-low-m",
        type=float,
        default=DEFAULT_DIP_LOW_M,
        help=f"Threshold for low dips (default: {DEFAULT_DIP_LOW_M})",
    )
    parser.add_argument(
        "--min-stable-len", "--stable-len", "--min-stable-levels",
        type=int,
        default=DEFAULT_MIN_STABLE_LEN,
        dest="min_stable_len",
        help=f"Minimum consecutive levels for stable plateau/dip (default: {DEFAULT_MIN_STABLE_LEN}; 3 recommended for step 5)",
    )
    parser.add_argument(
        "--fallback-plateau-end",
        action=argparse.BooleanOptionalAction,
        default=DEFAULT_FALLBACK_TO_PLATEAU_END,
        help=f"Fallback to selecting last feature level if no negative M (default: {DEFAULT_FALLBACK_TO_PLATEAU_END})",
    )
    parser.add_argument(
        "--min-distance", "-d",
        type=float,
        default=DEFAULT_MIN_DISTANCE,
        help=f"Minimum SP distance between selected optimums (default: {DEFAULT_MIN_DISTANCE})",
    )
    parser.add_argument(
        "--max-optima",
        type=int,
        default=DEFAULT_MAX_OPTIMA,
        help=f"Maximum number of optimums to select (default: {DEFAULT_MAX_OPTIMA})",
    )
    parser.add_argument(
        "--strict-distance",
        action="store_true",
        help="Only select secondary optimums strictly meeting min_distance",
    )
    parser.add_argument(
        "--use-existing-candidates",
        action="store_true",
        help="Reuse existing Candidate column if present instead of re-running SP analysis",
    )
    parser.add_argument(
        "--plot",
        action="store_true",
        help="Generate and save the SP analysis plot",
    )
    parser.add_argument(
        "--plot-output",
        default=None,
        help="Custom output path for the plot PNG (implies --plot when set)",
    )

    args = parser.parse_args()

    try:
        run_lv_analysis(
            input_file=args.file,
            sheet_name=args.sheet,
            output_file=args.output,
            flat_dlv=args.flat_dlv,
            flat_roc=args.flat_roc,
            dip_low_m=args.dip_low_m,
            min_stable_len=args.min_stable_len,
            fallback_to_plateau_end=args.fallback_plateau_end,
            min_distance=args.min_distance,
            max_optima=args.max_optima,
            strict_distance=args.strict_distance,
            force_reanalyze=not args.use_existing_candidates,
            plot=args.plot or bool(args.plot_output),
            plot_output=args.plot_output,
        )
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
