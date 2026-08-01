#!/usr/bin/env python3
"""
Script to add 2023 monthly syphilis diagnosis data for MSM to Syp_Calibration_diag.xlsx

This script:
1. Reads Sy_2023_nolbp_IHolloway.xlsx ASOF041925 sheet
2. Extracts monthly data: Primary + Secondary + Early Latent = Early Syphilis
3. Extracts monthly data: Late Latent = Late Syphilis
4. Reads Syp_Calibration_diag.xlsx Sheet1
5. Adds the 2023 monthly data (12 months) to the target file
6. Saves the updated file with verification output

Structure understanding:
- First column is time
- Rows 2-15 are January 2023 primary stage data
- Primary + Secondary + Early Latent = Early Syphilis
- Late Latent = Late Syphilis
"""

import openpyxl
from datetime import datetime
from pathlib import Path
import sys
import re

# File paths
PROJECT_ROOT = Path(__file__).resolve().parents[2]
source_file = PROJECT_ROOT / "data" / "raw" / "Sy_2023_nolbp_IHolloway.xlsx"
target_file = PROJECT_ROOT / "data" / "raw" / "Syp_Calibration_diag.xlsx"

def safe_float(value):
    """Safely convert value to float"""
    if value is None:
        return 0.0
    if isinstance(value, (int, float)):
        return float(value)
    try:
        return float(str(value))
    except (ValueError, TypeError):
        return 0.0

def find_stage_sections(ws):
    """Find row ranges for different syphilis stages"""
    # Search for stage labels in the sheet
    stage_sections = {
        'Primary': [],
        'Secondary': [],
        'Early Latent': [],
        'Late Latent': []
    }
    
    # Check first column and nearby columns for stage labels
    for row_idx in range(1, min(200, ws.max_row + 1)):
        # Check first few columns for stage names
        for col_idx in range(1, min(5, ws.max_column + 1)):
            cell_val = ws.cell(row_idx, col_idx).value
            if cell_val is None:
                continue
            
            cell_str = str(cell_val).strip().lower()
            
            # Match stage names
            if 'primary' in cell_str and 'secondary' not in cell_str and 'latent' not in cell_str:
                stage_sections['Primary'].append(row_idx)
            elif 'secondary' in cell_str and 'latent' not in cell_str:
                stage_sections['Secondary'].append(row_idx)
            elif 'early' in cell_str and 'latent' in cell_str:
                stage_sections['Early Latent'].append(row_idx)
            elif 'late' in cell_str and 'latent' in cell_str and 'early' not in cell_str:
                stage_sections['Late Latent'].append(row_idx)
    
    return stage_sections

def find_month_columns(ws, header_row=1):
    """Find columns that represent months"""
    month_columns = {}
    month_names = ['jan', 'feb', 'mar', 'apr', 'may', 'jun', 
                   'jul', 'aug', 'sep', 'oct', 'nov', 'dec']
    
    # Check header row for month indicators
    for col_idx in range(1, min(50, ws.max_column + 1)):
        header_val = ws.cell(header_row, col_idx).value
        if header_val is None:
            continue
        
        header_str = str(header_val).strip().lower()
        
        # Check for month names or numbers
        for month_num, month_name in enumerate(month_names, 1):
            if month_name in header_str or (str(month_num) in header_str and len(header_str) <= 3):
                if month_num not in month_columns:
                    month_columns[month_num] = col_idx
                    break
    
    # Also check for "2023" with month indicators
    for col_idx in range(1, min(50, ws.max_column + 1)):
        header_val = ws.cell(header_row, col_idx).value
        if header_val is None:
            continue
        
        header_str = str(header_val).strip().lower()
        if '2023' in header_str:
            # Try to extract month from adjacent cells or from the value itself
            for month_num, month_name in enumerate(month_names, 1):
                if month_name in header_str:
                    if month_num not in month_columns:
                        month_columns[month_num] = col_idx
    
    return month_columns

def extract_plwh_data(ws):
    """Extract PLWH data from SYPLWH sheet
    
    Structure similar to ASOF041925:
    - Column A: mdate (dates)
    - Column I: PLWH count data
    - Filter: month → early/late → sum column I
    """
    print("  Analyzing SYPLWH sheet structure...")
    print("  Sheet dimensions: {} rows x {} columns".format(ws.max_row, ws.max_column))
    
    # Column indices (1-based)
    date_col = 1      # Column A: mdate
    plwh_col = 9     # Column I: PLWH count
    
    print(f"\n  Using columns: Date=A({date_col}), PLWH=I({plwh_col})")
    
    # Build a map of row -> month by parsing dates from column A
    print("\n  Parsing dates to identify month blocks...")
    row_to_month = {}
    
    for row_idx in range(2, ws.max_row + 1):  # Start from row 2 (skip header)
        date_val = ws.cell(row_idx, date_col).value
        if date_val is None:
            continue
        
        # Extract month from date
        month_num = None
        if hasattr(date_val, 'month'):
            month_num = date_val.month
        else:
            # Try to parse as string
            date_str = str(date_val).strip()
            match = re.search(r'2023[-/](\d{1,2})[-/]\d{1,2}', date_str)
            if match:
                month_num = int(match.group(1))
        
        if month_num is not None and 1 <= month_num <= 12:
            row_to_month[row_idx] = month_num
    
    # Find row ranges for each month
    month_ranges = {}
    for month_num in range(1, 13):
        month_rows = [r for r, m in row_to_month.items() if m == month_num]
        if month_rows:
            month_ranges[month_num] = (min(month_rows), max(month_rows))
    
    print(f"  Found {len(month_ranges)} months with data")
    
    # Extract PLWH data for each month
    monthly_plwh_data = {}
    
    for month_num in range(1, 13):
        if month_num not in month_ranges:
            monthly_plwh_data[month_num] = {'early_plwh': 0.0, 'late_plwh': 0.0}
            continue
        
        start_row, end_row = month_ranges[month_num]
        
        # Find the boundary between early and late
        late_start_row = None
        for row_idx in range(start_row, end_row + 1):
            for col_idx in range(1, 6):
                cell_val = ws.cell(row_idx, col_idx).value
                if cell_val is None:
                    continue
                cell_str = str(cell_val).strip().lower()
                if 'late' in cell_str and 'latent' in cell_str and 'early' not in cell_str:
                    late_start_row = row_idx
                    break
            if late_start_row:
                break
        
        # Split early and late rows
        if late_start_row:
            early_rows = range(start_row, late_start_row)
            late_rows = range(late_start_row, end_row + 1)
        else:
            early_rows = range(start_row, end_row + 1)
            late_rows = []
        
        # Sum column I for early and late
        early_plwh = sum(safe_float(ws.cell(r, plwh_col).value) for r in early_rows)
        late_plwh = sum(safe_float(ws.cell(r, plwh_col).value) for r in late_rows)
        
        monthly_plwh_data[month_num] = {
            'early_plwh': early_plwh,
            'late_plwh': late_plwh
        }
        
        print(f"    Month {month_num:2d}: Early PLWH={early_plwh:7.1f}, Late PLWH={late_plwh:7.1f}")
    
    return monthly_plwh_data

def extract_monthly_data(ws):
    """Extract monthly 2023 data from ASOF041925 sheet
    
    Structure (much simpler than initially thought):
    - Column A (1): mdate (dates)
    - Column C (3): Race
    - Column D (4): Age group
    - Column E (5): HOMELESS_ALL (PEH)
    - Column F (6): Meth use
    - Column I (9): COUNT (main totals)
    
    For each month, data is in contiguous row blocks:
    - Early syphilis: rows for Primary + Secondary + Early Latent
    - Late syphilis: rows for Late Latent
    
    Example for January 2023:
    - Rows 2-68: Early syphilis
    - Rows 69-107: Late syphilis
    """
    print("  Analyzing sheet structure...")
    print("  Sheet dimensions: {} rows x {} columns".format(ws.max_row, ws.max_column))
    
    # Column indices (1-based)
    date_col = 1      # Column A: mdate
    race_col = 3      # Column C: Race
    age_col = 4       # Column D: Age
    peh_col = 5       # Column E: HOMELESS_ALL
    meth_col = 6      # Column F: Meth
    count_col = 9     # Column I: COUNT
    
    print(f"\n  Using columns: Date=A({date_col}), Race=C({race_col}), Age=D({age_col}), PEH=E({peh_col}), Meth=F({meth_col}), Count=I({count_col})")
    
    # Build a map of row -> month by parsing dates from column A
    print("\n  Parsing dates to identify month blocks...")
    row_to_month = {}
    
    for row_idx in range(2, ws.max_row + 1):  # Start from row 2 (skip header)
        date_val = ws.cell(row_idx, date_col).value
        if date_val is None:
            continue
        
        # Extract month from date
        month_num = None
        if hasattr(date_val, 'month'):
            month_num = date_val.month
        else:
            # Try to parse as string
            date_str = str(date_val).strip()
            match = re.search(r'2023[-/](\d{1,2})[-/]\d{1,2}', date_str)
            if match:
                month_num = int(match.group(1))
        
        if month_num is not None and 1 <= month_num <= 12:
            row_to_month[row_idx] = month_num
    
    # Find row ranges for each month
    month_ranges = {}  # month_num -> (first_row, last_row)
    
    for month_num in range(1, 13):
        month_rows = [r for r, m in row_to_month.items() if m == month_num]
        if month_rows:
            month_ranges[month_num] = (min(month_rows), max(month_rows))
    
    print(f"  Found {len(month_ranges)} months with data")
    for month_num, (start, end) in sorted(month_ranges.items()):
        print(f"    Month {month_num:2d}: rows {start:4d}-{end:4d} ({end-start+1} rows)")
    
    # Now identify early vs late rows within each month
    # Strategy: Look for stage labels in column B or nearby columns
    print("\n  Identifying early vs late row boundaries...")
    
    monthly_data = {}
    
    for month_num in range(1, 13):
        if month_num not in month_ranges:
            print(f"    Month {month_num:2d}: No data found")
            monthly_data[month_num] = {
                'early': 0.0, 'late': 0.0,
                'early_peh': 0.0, 'late_peh': 0.0,
                'early_meth': 0.0, 'late_meth': 0.0,
                'early_B': 0.0, 'early_H': 0.0, 'early_W': 0.0,
                'late_B': 0.0, 'late_H': 0.0, 'late_W': 0.0,
                'early_age_15_24': 0.0, 'early_age_25_29': 0.0, 'early_age_30_34': 0.0,
                'early_age_35_44': 0.0, 'early_age_45plus': 0.0,
                'late_age_15_24': 0.0, 'late_age_25_29': 0.0, 'late_age_30_34': 0.0,
                'late_age_35_44': 0.0, 'late_age_45plus': 0.0,
                'early_plwh': 0.0, 'late_plwh': 0.0
            }
            continue
        
        start_row, end_row = month_ranges[month_num]
        
        # Find the boundary between early and late
        # Look for "Late Latent" label in the rows
        late_start_row = None
        
        for row_idx in range(start_row, end_row + 1):
            # Check first few columns for "Late Latent"
            for col_idx in range(1, 6):
                cell_val = ws.cell(row_idx, col_idx).value
                if cell_val is None:
                    continue
                cell_str = str(cell_val).strip().lower()
                if 'late' in cell_str and 'latent' in cell_str and 'early' not in cell_str:
                    late_start_row = row_idx
                    break
            if late_start_row:
                break
        
        # If we found late boundary, split early and late
        if late_start_row:
            early_rows = range(start_row, late_start_row)
            late_rows = range(late_start_row, end_row + 1)
        else:
            # Assume all rows are early if no late marker found
            early_rows = range(start_row, end_row + 1)
            late_rows = []
        
        # Sum count column (I) for early and late
        early_total = sum(safe_float(ws.cell(r, count_col).value) for r in early_rows)
        late_total = sum(safe_float(ws.cell(r, count_col).value) for r in late_rows)
        
        # Sum PEH column (E) for early and late
        early_peh = sum(safe_float(ws.cell(r, peh_col).value) for r in early_rows)
        late_peh = sum(safe_float(ws.cell(r, peh_col).value) for r in late_rows)
        
        # Sum Meth column (F) for early and late
        early_meth = sum(safe_float(ws.cell(r, meth_col).value) for r in early_rows)
        late_meth = sum(safe_float(ws.cell(r, meth_col).value) for r in late_rows)
        
        # Sum by race groups (column C) - filter and sum count column
        # Race values: "A:Black/African American", "B:Hispanic/Latinx", "C:White", "D:Other/Multiple"
        def sum_by_race(rows, race_keywords):
            """Sum rows where race column contains any of the keywords"""
            total = 0.0
            for r in rows:
                race_val = ws.cell(r, race_col).value
                if race_val:
                    race_str = str(race_val).strip().upper()
                    # Check if any keyword matches
                    if any(keyword.upper() in race_str for keyword in race_keywords):
                        total += safe_float(ws.cell(r, count_col).value)
            return total
        
        # First pass: Get counts for known races (B=Black, H=Hispanic, W=White)
        early_B_base = sum_by_race(early_rows, ['A:', 'Black', 'African American'])
        early_H_base = sum_by_race(early_rows, ['B:', 'Hispanic', 'Latinx'])
        early_W_base = sum_by_race(early_rows, ['C:', 'White'])
        early_Others = sum_by_race(early_rows, ['D:', 'Other', 'Multiple'])
        
        late_B_base = sum_by_race(late_rows, ['A:', 'Black', 'African American'])
        late_H_base = sum_by_race(late_rows, ['B:', 'Hispanic', 'Latinx'])
        late_W_base = sum_by_race(late_rows, ['C:', 'White'])
        late_Others = sum_by_race(late_rows, ['D:', 'Other', 'Multiple'])
        
        # Distribute "Others" proportionally to B, H, W
        def distribute_others(b_base, h_base, w_base, others):
            """Distribute 'Others' count proportionally to B, H, W based on their distribution"""
            total_base = b_base + h_base + w_base
            if total_base > 0 and others > 0:
                # Calculate proportions
                b_prop = b_base / total_base
                h_prop = h_base / total_base
                w_prop = w_base / total_base
                
                # Distribute others
                b_final = b_base + (others * b_prop)
                h_final = h_base + (others * h_prop)
                w_final = w_base + (others * w_prop)
                return b_final, h_final, w_final
            else:
                return b_base, h_base, w_base
        
        early_B, early_H, early_W = distribute_others(early_B_base, early_H_base, early_W_base, early_Others)
        late_B, late_H, late_W = distribute_others(late_B_base, late_H_base, late_W_base, late_Others)
        
        # Round redistributed race values to integers
        early_B = round(early_B)
        early_H = round(early_H)
        early_W = round(early_W)
        late_B = round(late_B)
        late_H = round(late_H)
        late_W = round(late_W)
        
        # Sum by age groups (column D)
        # Logic: For each month, we already have early_rows and late_rows filtered
        # Now filter by age group within those rows, then sum column I
        def sum_by_age(rows, age_keywords, debug=False):
            """
            Filter rows by age group (column D), then sum column I
            rows: already filtered by month and early/late
            age_keywords: list of patterns to match in column D
            """
            total = 0.0
            matched_count = 0
            sample_matches = []
            
            for r in rows:
                age_val = ws.cell(r, age_col).value
                if age_val:
                    age_str = str(age_val).strip()
                    age_str_upper = age_str.upper()
                    
                    # Check if any keyword matches (case-insensitive)
                    matched = False
                    for keyword in age_keywords:
                        if keyword.upper() in age_str_upper:
                            count_val = safe_float(ws.cell(r, count_col).value)
                            total += count_val
                            matched_count += 1
                            matched = True
                            if debug and len(sample_matches) < 3:
                                sample_matches.append((r, age_str, count_val))
                            break
            
            if debug:
                print(f"          Matched {matched_count} rows, sample: {sample_matches}")
            
            return total
        
        # First, inspect age values for debugging (only for first month)
        if month_num == 1:
            print(f"        Inspecting age values in column D for month {month_num} early rows:")
            unique_ages = {}
            for r in list(early_rows)[:30]:  # Check first 30 early rows
                age_val = ws.cell(r, age_col).value
                if age_val:
                    age_str = str(age_val).strip()
                    if age_str not in unique_ages:
                        unique_ages[age_str] = []
                    unique_ages[age_str].append(r)
            print(f"          Found {len(unique_ages)} unique age values:")
            for age_val, rows in sorted(unique_ages.items())[:15]:
                print(f"            '{age_val}': {len(rows)} rows (e.g., row {rows[0]})")
        
        # Define age groups - filter early_rows and late_rows by age, then sum column I
        # Target age groups: 15-24, 25-29, 30-34, 35-44, 45+
        debug_age = (month_num == 1)
        
        # Early age groups: filter early_rows by age, sum column I
        early_age_15_24 = sum_by_age(early_rows, ['15-24', '15_24', '15 - 24', '15 TO 24', '15TO24', '15 TO 24 YEARS', '15-24 YEARS'], debug=debug_age)
        early_age_25_29 = sum_by_age(early_rows, ['25-29', '25_29', '25 - 29', '25 TO 29', '25TO29', '25 TO 29 YEARS', '25-29 YEARS'], debug=debug_age)
        early_age_30_34 = sum_by_age(early_rows, ['30-34', '30_34', '30 - 34', '30 TO 34', '30TO34', '30 TO 34 YEARS', '30-34 YEARS'], debug=debug_age)
        early_age_35_44 = sum_by_age(early_rows, ['35-44', '35_44', '35 - 44', '35 TO 44', '35TO44', '35 TO 44 YEARS', '35-44 YEARS'], debug=debug_age)
        early_age_45plus = sum_by_age(early_rows, ['45+', '45_PLUS', '45 +', '45-', '45 TO', '45 AND', '45AND', '45TO', '45 AND OLDER', '45+ YEARS', '45 AND OLDER YEARS', '45-54', '45-64', '55+', '55 AND OLDER'], debug=debug_age)
        
        # Late age groups: filter late_rows by age, sum column I
        late_age_15_24 = sum_by_age(late_rows, ['15-24', '15_24', '15 - 24', '15 TO 24', '15TO24', '15 TO 24 YEARS', '15-24 YEARS'])
        late_age_25_29 = sum_by_age(late_rows, ['25-29', '25_29', '25 - 29', '25 TO 29', '25TO29', '25 TO 29 YEARS', '25-29 YEARS'])
        late_age_30_34 = sum_by_age(late_rows, ['30-34', '30_34', '30 - 34', '30 TO 34', '30TO34', '30 TO 34 YEARS', '30-34 YEARS'])
        late_age_35_44 = sum_by_age(late_rows, ['35-44', '35_44', '35 - 44', '35 TO 44', '35TO44', '35 TO 44 YEARS', '35-44 YEARS'])
        late_age_45plus = sum_by_age(late_rows, ['45+', '45_PLUS', '45 +', '45-', '45 TO', '45 AND', '45AND', '45TO', '45 AND OLDER', '45+ YEARS', '45 AND OLDER YEARS', '45-54', '45-64', '55+', '55 AND OLDER'])
        
        monthly_data[month_num] = {
            'early': early_total,
            'late': late_total,
            'early_peh': early_peh,
            'late_peh': late_peh,
            'early_meth': early_meth,
            'late_meth': late_meth,
            'early_B': early_B,
            'early_H': early_H,
            'early_W': early_W,
            'late_B': late_B,
            'late_H': late_H,
            'late_W': late_W,
            'early_age_15_24': early_age_15_24,
            'early_age_25_29': early_age_25_29,
            'early_age_30_34': early_age_30_34,
            'early_age_35_44': early_age_35_44,
            'early_age_45plus': early_age_45plus,
            'late_age_15_24': late_age_15_24,
            'late_age_25_29': late_age_25_29,
            'late_age_30_34': late_age_30_34,
            'late_age_35_44': late_age_35_44,
            'late_age_45plus': late_age_45plus
        }
        
        print(f"    Month {month_num:2d}: Early rows {start_row}-{late_start_row-1 if late_start_row else end_row} ({len(list(early_rows))}), Late rows {late_start_row if late_start_row else 'N/A'}-{end_row} ({len(list(late_rows))})")
        print(f"      Early={early_total:7.1f} (PEH={early_peh:5.1f}, Meth={early_meth:5.1f})")
        print(f"        Race (before dist): B={early_B_base:5.1f}, H={early_H_base:5.1f}, W={early_W_base:5.1f}, Others={early_Others:5.1f}")
        print(f"        Race (after dist, rounded):  B={early_B}, H={early_H}, W={early_W}")
        print(f"        Age groups: 15-24={early_age_15_24:5.1f}, 25-29={early_age_25_29:5.1f}, 30-34={early_age_30_34:5.1f}, 35-44={early_age_35_44:5.1f}, 45+={early_age_45plus:5.1f}")
        print(f"      Late={late_total:7.1f} (PEH={late_peh:5.1f}, Meth={late_meth:5.1f})")
        print(f"        Race (before dist): B={late_B_base:5.1f}, H={late_H_base:5.1f}, W={late_W_base:5.1f}, Others={late_Others:5.1f}")
        print(f"        Race (after dist, rounded):  B={late_B}, H={late_H}, W={late_W}")
        print(f"        Age groups: 15-24={late_age_15_24:5.1f}, 25-29={late_age_25_29:5.1f}, 30-34={late_age_30_34:5.1f}, 35-44={late_age_35_44:5.1f}, 45+={late_age_45plus:5.1f}")
    
    return monthly_data

def main():
    print("=" * 80)
    print("ADDING 2023 MONTHLY SYPHILIS DIAGNOSIS DATA")
    print("=" * 80)
    
    try:
        # Step 1: Read source file ASOF041925 sheet
        print("\n[Step 1] Reading source file ASOF041925 sheet...")
        wb_source = openpyxl.load_workbook(source_file, data_only=True)
        print(f"  Available sheets: {wb_source.sheetnames}")
        
        if 'ASOF041925' not in wb_source.sheetnames:
            raise ValueError(f"ASOF041925 sheet not found! Available sheets: {wb_source.sheetnames}")
        
        source_sheet = wb_source['ASOF041925']
        print(f"  Using sheet: ASOF041925")
        
        # Step 2: Extract monthly 2023 data from ASOF041925 sheet
        print("\n[Step 2] Extracting 2023 monthly data from ASOF041925 sheet...")
        monthly_data = extract_monthly_data(source_sheet)
        
        # Step 2b: Extract PLWH data from SYPLWH sheet
        print("\n[Step 2b] Extracting 2023 PLWH data from SYPLWH sheet...")
        if 'SYPLWH' in wb_source.sheetnames:
            plwh_sheet = wb_source['SYPLWH']
            monthly_plwh_data = extract_plwh_data(plwh_sheet)
            
            # Merge PLWH data into monthly_data
            for month_num in range(1, 13):
                if month_num in monthly_data:
                    monthly_data[month_num]['early_plwh'] = monthly_plwh_data.get(month_num, {}).get('early_plwh', 0)
                    monthly_data[month_num]['late_plwh'] = monthly_plwh_data.get(month_num, {}).get('late_plwh', 0)
                else:
                    monthly_data[month_num] = {'early_plwh': 0, 'late_plwh': 0}
        else:
            print("  WARNING: SYPLWH sheet not found! PLWH data will be set to 0.")
            for month_num in range(1, 13):
                if month_num in monthly_data:
                    monthly_data[month_num]['early_plwh'] = 0
                    monthly_data[month_num]['late_plwh'] = 0
                else:
                    monthly_data[month_num] = {'early_plwh': 0, 'late_plwh': 0}
        
        if not monthly_data:
            print("\n  ERROR: Could not extract monthly data!")
            print("  Please review the diagnostic output above to understand the sheet structure.")
            print("  The script will attempt to continue with zero values...")
            zero_data = {
                'early': 0, 'late': 0,
                'early_peh': 0, 'late_peh': 0,
                'early_meth': 0, 'late_meth': 0,
                'early_B': 0, 'early_H': 0, 'early_W': 0,
                'late_B': 0, 'late_H': 0, 'late_W': 0,
                'early_age_15_24': 0, 'early_age_25_29': 0, 'early_age_30_34': 0,
                'early_age_35_44': 0, 'early_age_45plus': 0,
                'late_age_15_24': 0, 'late_age_25_29': 0, 'late_age_30_34': 0,
                'late_age_35_44': 0, 'late_age_45plus': 0
            }
            monthly_data = {i: zero_data.copy() for i in range(1, 13)}
        elif len(monthly_data) < 12:
            print(f"\n  WARNING: Only extracted {len(monthly_data)} months of data!")
            # Fill missing months with zeros
            zero_data = {
                'early': 0, 'late': 0,
                'early_peh': 0, 'late_peh': 0,
                'early_meth': 0, 'late_meth': 0,
                'early_B': 0, 'early_H': 0, 'early_W': 0,
                'late_B': 0, 'late_H': 0, 'late_W': 0,
                'early_age_15_24': 0, 'early_age_25_29': 0, 'early_age_30_34': 0,
                'early_age_35_44': 0, 'early_age_45plus': 0,
                'late_age_15_24': 0, 'late_age_25_29': 0, 'late_age_30_34': 0,
                'late_age_35_44': 0, 'late_age_45plus': 0
            }
            for month_num in range(1, 13):
                if month_num not in monthly_data:
                    monthly_data[month_num] = zero_data.copy()
        
        # Step 3: Read target file
        print("\n[Step 3] Reading target file...")
        wb_target = openpyxl.load_workbook(target_file, data_only=True)
        
        if 'Sheet1' not in wb_target.sheetnames:
            raise ValueError(f"Sheet1 not found. Available: {wb_target.sheetnames}")
        
        target_sheet = wb_target['Sheet1']
        
        # Read target headers
        target_headers = []
        for cell in target_sheet[1]:
            target_headers.append(cell.value if cell.value is not None else '')
        print(f"  Target has {len(target_headers)} columns")
        print(f"  Target column names (first 30):")
        for i, header in enumerate(target_headers[:30], 1):
            print(f"    Col {i}: '{header}'")
        
        # Find last row with data
        last_row = target_sheet.max_row
        while last_row > 1:
            row_has_data = False
            for col in range(1, len(target_headers) + 1):
                if target_sheet.cell(last_row, col).value is not None:
                    row_has_data = True
                    break
            if row_has_data:
                break
            last_row -= 1
        
        print(f"  Last row with data: {last_row}")
        
        # Create header to column index mapping
        header_to_col = {}
        for col_idx, header in enumerate(target_headers, 1):
            header_to_col[header] = col_idx
        
        # Step 4: Create mapping from our data keys to target sheet column names
        print("\n[Step 4] Creating column name mapping...")
        
        def find_target_column(pattern, description):
            """Find target column that matches pattern (case-insensitive, partial match)"""
            pattern_lower = pattern.lower()
            for i, header in enumerate(target_headers, 1):
                if header:
                    header_lower = str(header).lower()
                    if pattern_lower in header_lower or header_lower in pattern_lower:
                        print(f"    {description}: '{pattern}' -> Column {i} '{header}'")
                        return header
            print(f"    WARNING: {description} '{pattern}' not found in target columns")
            return None
        
        # Create mapping dictionary: our_key -> target_column_name
        column_mapping = {}
        column_mapping['year'] = find_target_column('year', 'Year')
        column_mapping['month'] = find_target_column('month', 'Month')
        column_mapping['total_early'] = find_target_column('total_early', 'Total Early')
        column_mapping['total_late'] = find_target_column('total_late', 'Total Late')
        column_mapping['early_peh'] = find_target_column('early_peh', 'Early PEH')
        column_mapping['late_peh'] = find_target_column('late_peh', 'Late PEH')
        column_mapping['early_meth'] = find_target_column('early_meth', 'Early Meth')
        column_mapping['late_meth'] = find_target_column('late_meth', 'Late Meth')
        column_mapping['early_B'] = find_target_column('early_B', 'Early Black')
        column_mapping['early_H'] = find_target_column('early_H', 'Early Hispanic')
        column_mapping['early_W'] = find_target_column('early_W', 'Early White')
        column_mapping['late_B'] = find_target_column('late_B', 'Late Black')
        column_mapping['late_H'] = find_target_column('late_H', 'Late Hispanic')
        column_mapping['late_W'] = find_target_column('late_W', 'Late White')
        
        # PLWH columns: E for early, Q for late
        # Try to find by name first
        column_mapping['early_plwh'] = find_target_column('early_plwh', 'Early PLWH')
        if not column_mapping['early_plwh']:
            column_mapping['early_plwh'] = find_target_column('plwh', 'Early PLWH')
        # Also try to find column E directly (column 5)
        if not column_mapping['early_plwh'] and len(target_headers) >= 5:
            col_e_header = target_headers[4]  # Column E is index 4 (0-based)
            if col_e_header:
                column_mapping['early_plwh'] = col_e_header
                print(f"    Early PLWH: Using column E (5) '{col_e_header}'")
        
        column_mapping['late_plwh'] = find_target_column('late_plwh', 'Late PLWH')
        if not column_mapping['late_plwh']:
            column_mapping['late_plwh'] = find_target_column('plwh', 'Late PLWH')
        # Also try to find column Q directly (column 17)
        if not column_mapping['late_plwh'] and len(target_headers) >= 17:
            col_q_header = target_headers[16]  # Column Q is index 16 (0-based)
            if col_q_header:
                column_mapping['late_plwh'] = col_q_header
                print(f"    Late PLWH: Using column Q (17) '{col_q_header}'")
        
        # Age groups - early (columns K-O, which are columns 11-15)
        # Look for columns that have both "early" and the age range, or just age range in columns K-O
        print("\n    Mapping early age groups:")
        early_age_mappings = [('early_age_15_24', '15-24'), ('early_age_25_29', '25-29'), 
                              ('early_age_30_34', '30-34'), ('early_age_35_44', '35-44'), 
                              ('early_age_45plus', '45+')]
        
        for age_key, age_pattern in early_age_mappings:
            found = None
            # Try multiple patterns
            patterns_to_try = [age_pattern, age_pattern.replace('-', ' '), age_pattern.replace('-', '_')]
            if age_pattern == '45+':
                # Special handling for 45+: try many variations including "age45_plus"
                patterns_to_try.extend(['45plus', '45 plus', '45 and older', '45 and', 
                                       'age45_plus', 'age45plus', 'age_45_plus', 'age_45plus',
                                       '45_plus', '45plus', '45+'])
            
            # First try: look for exact match for 45+ columns
            if age_pattern == '45+':
                # Try exact match first: "early_age45_plus" or "early_age_45_plus"
                exact_patterns = ['early_age45_plus', 'early_age_45_plus', 'earlyage45plus']
                for col_idx, header in enumerate(target_headers, 1):
                    if header:
                        header_lower = str(header).lower().replace(' ', '_').replace('-', '_')
                        for exact_pattern in exact_patterns:
                            if exact_pattern.lower() == header_lower:
                                found = header
                                print(f"      {age_key} -> Column {col_idx} '{header}' (exact match)")
                                break
                        if found:
                            break
            
            # Second try: look for columns with "early" and age pattern
            if not found:
                for col_idx, header in enumerate(target_headers, 1):
                    if header:
                        header_lower = str(header).lower()
                        if 'early' in header_lower:
                            for pattern in patterns_to_try:
                                pattern_lower = pattern.lower()
                                # For 45+, also check if header contains "age" and "45" and "plus"
                                if age_pattern == '45+':
                                    if (pattern_lower in header_lower or 
                                        ('age' in header_lower and '45' in header_lower and ('plus' in header_lower or '+' in header_lower))):
                                        found = header
                                        print(f"      {age_key} -> Column {col_idx} '{header}' (matched pattern '{pattern}')")
                                        break
                                else:
                                    if pattern_lower in header_lower:
                                        found = header
                                        print(f"      {age_key} -> Column {col_idx} '{header}' (matched pattern '{pattern}')")
                                        break
                            if found:
                                break
            
            # Third try: if not found, look in columns K-O (11-15) for just the age pattern
            if not found and len(target_headers) >= 15:
                for col_idx in range(11, min(16, len(target_headers) + 1)):
                    header = target_headers[col_idx - 1]
                    if header:
                        header_lower = str(header).lower()
                        for pattern in patterns_to_try:
                            pattern_lower = pattern.lower()
                            # For 45+, also check if header contains "age" and "45" and "plus"
                            if age_pattern == '45+':
                                if (pattern_lower in header_lower or 
                                    ('age' in header_lower and '45' in header_lower and ('plus' in header_lower or '+' in header_lower))):
                                    found = header
                                    print(f"      {age_key} -> Column {col_idx} '{header}' (position K-O, matched pattern '{pattern}')")
                                    break
                            else:
                                if pattern_lower in header_lower:
                                    found = header
                                    print(f"      {age_key} -> Column {col_idx} '{header}' (position K-O, matched pattern '{pattern}')")
                                    break
                        if found:
                            break
            
            if not found:
                print(f"      WARNING: {age_key} (pattern '{age_pattern}') NOT FOUND in target columns")
            column_mapping[age_key] = found
        
        # Age groups - late (columns W-AA, which are columns 23-27)
        # Look for columns that have both "late" and the age range, or just age range in columns W-AA
        print("\n    Mapping late age groups:")
        late_age_mappings = [('late_age_15_24', '15-24'), ('late_age_25_29', '25-29'), 
                             ('late_age_30_34', '30-34'), ('late_age_35_44', '35-44'), 
                             ('late_age_45plus', '45+')]
        
        for age_key, age_pattern in late_age_mappings:
            found = None
            # Try multiple patterns
            patterns_to_try = [age_pattern, age_pattern.replace('-', ' '), age_pattern.replace('-', '_')]
            if age_pattern == '45+':
                # Special handling for 45+: try many variations including "age45_plus"
                patterns_to_try.extend(['45plus', '45 plus', '45 and older', '45 and', 
                                       'age45_plus', 'age45plus', 'age_45_plus', 'age_45plus',
                                       '45_plus', '45plus', '45+'])
            
            # First try: look for exact match for 45+ columns
            if age_pattern == '45+':
                # Try exact match first: "late_age45_plus" or "late_age_45_plus"
                exact_patterns = ['late_age45_plus', 'late_age_45_plus', 'lateage45plus']
                for col_idx, header in enumerate(target_headers, 1):
                    if header:
                        header_lower = str(header).lower().replace(' ', '_').replace('-', '_')
                        for exact_pattern in exact_patterns:
                            if exact_pattern.lower() == header_lower:
                                found = header
                                print(f"      {age_key} -> Column {col_idx} '{header}' (exact match)")
                                break
                        if found:
                            break
            
            # Second try: look for columns with "late" and age pattern
            if not found:
                for col_idx, header in enumerate(target_headers, 1):
                    if header:
                        header_lower = str(header).lower()
                        if 'late' in header_lower:
                            for pattern in patterns_to_try:
                                pattern_lower = pattern.lower()
                                # For 45+, also check if header contains "age" and "45" and "plus"
                                if age_pattern == '45+':
                                    if (pattern_lower in header_lower or 
                                        ('age' in header_lower and '45' in header_lower and ('plus' in header_lower or '+' in header_lower))):
                                        found = header
                                        print(f"      {age_key} -> Column {col_idx} '{header}' (matched pattern '{pattern}')")
                                        break
                                else:
                                    if pattern_lower in header_lower:
                                        found = header
                                        print(f"      {age_key} -> Column {col_idx} '{header}' (matched pattern '{pattern}')")
                                        break
                            if found:
                                break
            
            # Third try: if not found, look in columns W-AA (23-27) for just the age pattern
            if not found and len(target_headers) >= 27:
                for col_idx in range(23, min(28, len(target_headers) + 1)):
                    header = target_headers[col_idx - 1]
                    if header:
                        header_lower = str(header).lower()
                        for pattern in patterns_to_try:
                            pattern_lower = pattern.lower()
                            # For 45+, also check if header contains "age" and "45" and "plus"
                            if age_pattern == '45+':
                                if (pattern_lower in header_lower or 
                                    ('age' in header_lower and '45' in header_lower and ('plus' in header_lower or '+' in header_lower))):
                                    found = header
                                    print(f"      {age_key} -> Column {col_idx} '{header}' (position W-AA, matched pattern '{pattern}')")
                                    break
                            else:
                                if pattern_lower in header_lower:
                                    found = header
                                    print(f"      {age_key} -> Column {col_idx} '{header}' (position W-AA, matched pattern '{pattern}')")
                                    break
                        if found:
                            break
            
            if not found:
                print(f"      WARNING: {age_key} (pattern '{age_pattern}') NOT FOUND in target columns")
            column_mapping[age_key] = found
        
        # Prepare data for target format
        print("\n[Step 5] Preparing data for target format...")
        
        monthly_rows = []
        for month_num in range(1, 13):
            month_data = monthly_data.get(month_num, {})
            
            target_row = {}
            target_row['year'] = 2023
            target_row['month'] = month_num
            target_row['total_early'] = month_data.get('early', 0)
            target_row['total_late'] = month_data.get('late', 0)
            
            # Map PEH data (HOMELESS_ALL from source)
            target_row['early_peh'] = month_data.get('early_peh', 0)
            target_row['late_peh'] = month_data.get('late_peh', 0)
            
            # Map Meth data
            target_row['early_meth'] = month_data.get('early_meth', 0)
            target_row['late_meth'] = month_data.get('late_meth', 0)
            
            # Map PLWH data (from SYPLWH sheet, column I)
            target_row['early_plwh'] = month_data.get('early_plwh', 0)
            target_row['late_plwh'] = month_data.get('late_plwh', 0)
            
            # Map race data (B=Black, H=Hispanic, W=White)
            target_row['early_B'] = month_data.get('early_B', 0)
            target_row['early_H'] = month_data.get('early_H', 0)
            target_row['early_W'] = month_data.get('early_W', 0)
            target_row['late_B'] = month_data.get('late_B', 0)
            target_row['late_H'] = month_data.get('late_H', 0)
            target_row['late_W'] = month_data.get('late_W', 0)
            
            # Map age group data
            target_row['early_age_15_24'] = month_data.get('early_age_15_24', 0)
            target_row['early_age_25_29'] = month_data.get('early_age_25_29', 0)
            target_row['early_age_30_34'] = month_data.get('early_age_30_34', 0)
            target_row['early_age_35_44'] = month_data.get('early_age_35_44', 0)
            target_row['early_age_45plus'] = month_data.get('early_age_45plus', 0)
            target_row['late_age_15_24'] = month_data.get('late_age_15_24', 0)
            target_row['late_age_25_29'] = month_data.get('late_age_25_29', 0)
            target_row['late_age_30_34'] = month_data.get('late_age_30_34', 0)
            target_row['late_age_35_44'] = month_data.get('late_age_35_44', 0)
            target_row['late_age_45plus'] = month_data.get('late_age_45plus', 0)
            
            monthly_rows.append(target_row)
        
        print(f"  Prepared {len(monthly_rows)} monthly rows")
        print("  Sample data (first 3 months):")
        for i in range(min(3, len(monthly_rows))):
            row = monthly_rows[i]
            print(f"    Month {row['month']}: Early={row['total_early']:.1f} (PEH={row.get('early_peh', 0):.1f}, Meth={row.get('early_meth', 0):.1f}, PLWH={row.get('early_plwh', 0):.1f}, B={row.get('early_B', 0):.1f}, H={row.get('early_H', 0):.1f}, W={row.get('early_W', 0):.1f})")
            print(f"             Late={row['total_late']:.1f} (PEH={row.get('late_peh', 0):.1f}, Meth={row.get('late_meth', 0):.1f}, PLWH={row.get('late_plwh', 0):.1f}, B={row.get('late_B', 0):.1f}, H={row.get('late_H', 0):.1f}, W={row.get('late_W', 0):.1f})")
        
        # Step 6: Add data to target file
        print("\n[Step 6] Adding data to target file...")
        
        current_row = last_row + 1
        
        for month_row in monthly_rows:
            # Write year
            year_col_name = column_mapping.get('year')
            if year_col_name and year_col_name in header_to_col:
                target_sheet.cell(current_row, header_to_col[year_col_name]).value = 2023
            
            # Write month
            month_col_name = column_mapping.get('month')
            if month_col_name and month_col_name in header_to_col:
                target_sheet.cell(current_row, header_to_col[month_col_name]).value = month_row['month']
            
            # Write Date
            if 'Date' in header_to_col:
                try:
                    date_obj = datetime(2023, month_row['month'], 1)
                    target_sheet.cell(current_row, header_to_col['Date']).value = date_obj
                except:
                    pass
            
            # Write all data columns using the mapping
            for our_key, value in month_row.items():
                if our_key in ['year', 'month']:
                    continue
                
                # Get the target column name from mapping
                target_col_name = column_mapping.get(our_key)
                if target_col_name and target_col_name in header_to_col:
                    cell_value = safe_float(value)
                    col_idx = header_to_col[target_col_name]
                    target_sheet.cell(current_row, col_idx).value = cell_value
                    # Debug: print first row's age group writes
                    if current_row == last_row + 1 and 'age' in our_key:
                        print(f"      Writing {our_key}={cell_value} to column {col_idx} ('{target_col_name}')")
                elif target_col_name is None:
                    # Column mapping not found
                    if 'age' in our_key:
                        print(f"      WARNING: No mapping found for '{our_key}', value={value} not written")
                elif target_col_name not in header_to_col:
                    # Column name found but not in header_to_col (shouldn't happen)
                    print(f"      WARNING: Column '{target_col_name}' for '{our_key}' not in header_to_col")
            
            current_row += 1
        
        print(f"  Added data to rows {last_row + 1} to {current_row - 1}")
        
        # Step 7: Save file
        print("\n[Step 7] Saving file...")
        wb_target.save(target_file)
        print(f"  Saved to: {target_file}")
        
        # Step 8: Verification
        print("\n" + "=" * 80)
        print("VERIFICATION SUMMARY")
        print("=" * 80)
        print(f"Added {len(monthly_rows)} rows of 2023 monthly data")
        print(f"Data added to rows {last_row + 1} to {current_row - 1}")
        print("\n2023 Monthly Data Added:")
        for row in monthly_rows:
            month = row['month']
            early = row['total_early']
            late = row['total_late']
            print(f"  2023-{month:02d}: Early={early:6.1f}, Late={late:6.1f}")
            print(f"           Early subgroups: PEH={row.get('early_peh', 0):5.1f}, Meth={row.get('early_meth', 0):5.1f}, PLWH={row.get('early_plwh', 0):5.1f}, B={row.get('early_B', 0):5.1f}, H={row.get('early_H', 0):5.1f}, W={row.get('early_W', 0):5.1f}")
            print(f"           Late subgroups:  PEH={row.get('late_peh', 0):5.1f}, Meth={row.get('late_meth', 0):5.1f}, PLWH={row.get('late_plwh', 0):5.1f}, B={row.get('late_B', 0):5.1f}, H={row.get('late_H', 0):5.1f}, W={row.get('late_W', 0):5.1f}")
        
        print("\n" + "=" * 80)
        print("PLEASE VERIFY IN EXCEL:")
        print("  1. Open Syp_Calibration_diag.xlsx")
        print("  2. Check that 2023 data (12 months) was added correctly")
        print("  3. Verify all numbers match the source file")
        print("  4. Check that data is properly sorted")
        print("=" * 80)
        
        return 0
        
    except Exception as e:
        print(f"\nERROR: {e}")
        import traceback
        traceback.print_exc()
        return 1

if __name__ == '__main__':
    sys.exit(main())
