#!/usr/bin/env python3
"""
Script to assign values to the 'new' column based on probability of being in-care-system.

LOGIC:
- For HIV+ people: new=0 if (hiv_aware=1 AND hiv_trt=1) OR (sy_12mo=1), otherwise new=1
- For HIV- people: assign based on race-specific probabilities using odds-corrected formula

ODDS CORRECTION APPROACH:
- NHBS 2014 (venue-based): 72% tested in past 12 months (biased high)
- AMIS 2014 (internet-based): 56% tested in past 12 months (general MSM population)
- Odds ratio: NHBS_odds / AMIS_odds ≈ 2.0
- Correction: p_corr = σ(logit(p_NHBS) - ln(2))

Final formula for HIV- people: p_neg(r) = (p_corr - π_r * α_r) / (1 - π_r)
Where:
- π_r = P(HIV+ | race) from main dataset
- p_corr = odds-corrected P(tested in past 12 mo | any HIV status, race)
- α_r = P(tested in past 12 mo | HIV+, race) = a_r * c_r + (1 - a_r) * d_r
  where a_r = P(aware | HIV+, r), c_r = P(HIV-related visit | diagnosed HIV, r) from VLS data, 
  d_r = P(diagnosed in next 12m | undiagnosed HIV+, r) from Excel calibration parameters

Where:
- new=0: person is in-care-system
- new=1: person is not in-care-system

This approach corrects for venue-based sampling bias in NHBS data to better represent
the general MSM population in LA County.

Expected care system entry rates:
- Black HIV-: 56% care system entry 
- Hispanic HIV-: 53% care system entry 
- White HIV-: 64% care system entry 
"""

import pandas as pd
import numpy as np
import random
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
MODEL_INPUTS = PROJECT_ROOT / "data" / "inputs" / "model"
INITIAL_POPULATIONS = PROJECT_ROOT / "data" / "inputs" / "initial_population"

def load_data():
    """Load the base initial population dataset."""
    df = pd.read_csv(INITIAL_POPULATIONS / "init_pop_April.csv")
    return df

def calculate_probabilities(df):
    """
    Calculate all required probabilities by race using odds ratio correction.
    
    Uses odds ratio correction to adjust NHBS venue-based sampling bias:
    - NHBS 2014 (venue-based): 72% tested in past 12 months
    - AMIS 2014 (internet-based): 56% tested in past 12 months
    - Odds ratio: NHBS_odds / AMIS_odds ≈ 2.0
    
    Correction formula: p_corr = σ(logit(p_NHBS) - ln(2))
    Where σ is the logistic function and ln(2) ≈ 0.693
    
    Final formula: p_neg(r) = (p_corr - π_r * α_r) / (1 - π_r)
    Where π_r is HIV prevalence by race, α_r = a_r * c_r + (1 - a_r) * d_r
    """
    
    # Race mapping: 0=Black, 1=Hispanic, 2=White
    race_names = {0: 'Black', 1: 'Hispanic', 2: 'White'}
    
    print("=== CALCULATING PROBABILITIES WITH ODDS CORRECTION ===")
    
    # 1. π_r = P(HIV+ | race = r) - from main dataset
    hiv_positive = df[df['hiv_status'] != 0]  # HIV+ (status 1,2,3)
    hiv_prev_by_race = hiv_positive.groupby('race').size() / df.groupby('race').size()
    print("HIV prevalence by race:")
    for race_idx, prev in hiv_prev_by_race.items():
        race_name = race_names[race_idx]
        print(f"  {race_name}: {prev:.3f}")
    
    # 2. p_NHBS = Original NHBS survey testing rates (venue-based, biased high)
    nhbs_testing_rates = {
        0: 0.69,  # Black: 69%
        1: 0.70,  # Hispanic: 70%
        2: 0.77   # White: 77%
    }
    print("\nOriginal NHBS testing rates (venue-based, biased):")
    for race_idx, rate in nhbs_testing_rates.items():
        race_name = race_names[race_idx]
        print(f"  {race_name}: {rate:.1%}")
    
    # 3. Apply odds ratio correction (divide odds by 2.0)
    # p_corr = σ(logit(p_NHBS) - ln(2))
    odds_ratio = 2.0  # NHBS odds / AMIS odds
    ln_odds_ratio = np.log(odds_ratio)  # ≈ 0.693
    
    corrected_testing_rates = {}
    print(f"\nApplying odds correction (divide odds by {odds_ratio:.1f}):")
    for race_idx, p_nhbs in nhbs_testing_rates.items():
        race_name = race_names[race_idx]
        
        # Convert to logit, subtract ln(2), convert back
        logit_p = np.log(p_nhbs / (1 - p_nhbs))
        logit_corrected = logit_p - ln_odds_ratio
        p_corrected = 1 / (1 + np.exp(-logit_corrected))
        
        corrected_testing_rates[race_idx] = p_corrected
        print(f"  {race_name}: {p_nhbs:.1%} → {p_corrected:.1%}")
    
    # 4. alpha_r = P(tested in past 12 mo | HIV+, race = r) - using proper formula
    # alpha_r = a_r * c_r + (1 - a_r) * d_r
    excel_params = pd.read_excel(
        MODEL_INPUTS / "Inputs_all_v63_Base_Case.xlsx",
        sheet_name="Calibration Values Used",
    )
    
    # Load VLS data for c_r calculation
    vls_df = pd.read_csv(INITIAL_POPULATIONS / "vls_byrace.csv")
    
    hiv_pos_testing_rates = {}
    print("\nHIV+ testing rates (alpha_r calculation):")
    for race_idx, race_name in enumerate(['Black', 'Hispanic', 'White']):
        # a_r = P(aware | HIV+, r) - derived from status parameters
        hiv_pos_by_race = hiv_positive.groupby('race').size()
        hiv_aware_by_race = hiv_positive[hiv_positive['hiv_aware'] == 1].groupby('race').size()
        a_r = hiv_aware_by_race[race_idx] / hiv_pos_by_race[race_idx] if race_idx in hiv_aware_by_race else 0.0
        
        # c_r = P(HIV-related visit | diagnosed HIV, r) - from VLS data
        # Use 2013 data (closest to our time period) and calculate proportion reaching VLS
        vls_2013 = vls_df[vls_df['year'] == 2013]
        vls_count = vls_2013[f'mean_{race_idx + 1}'].iloc[0]  # mean_1, mean_2, mean_3 for races 0,1,2
        total_diagnosed = hiv_aware_by_race[race_idx] if race_idx in hiv_aware_by_race else 1
        c_r = vls_count / total_diagnosed if total_diagnosed > 0 else 0.0
        
        # d_r = P(diagnose HIV in next 12m | undiagnosed HIV+, r) - from Excel
        race_params = excel_params[excel_params['Variable Name'].str.contains(f'Stage 1, {race_name}', na=False)]
        age_values = []
        for age in [1, 2, 3, 4]:
            age_param = race_params[race_params['Variable Name'].str.contains(f'Age {age}', na=False)]
            if not age_param.empty:
                age_values.append(age_param['Simulation Value'].iloc[0])
        d_r = sum(age_values) / len(age_values) if age_values else 0.0
        
        # Calculate alpha_r = a_r * c_r + (1 - a_r) * d_r
        alpha_r = a_r * c_r + (1 - a_r) * d_r
        hiv_pos_testing_rates[race_idx] = alpha_r
        print(f"  {race_name}: a_r={a_r:.3f}, c_r={c_r:.3f} (VLS), d_r={d_r:.3f}, alpha_r={alpha_r:.3f}")
    
    # 5. Apply corrected deconvolution formula
    # p_neg(r) = (p_corr - π_r * α_r) / (1 - π_r)
    p_new_0_by_race = {}
    print("\nCorrected deconvolution results:")
    for race in [0, 1, 2]:
        race_name = race_names[race]
        pi_r = hiv_prev_by_race[race]  # HIV prevalence
        p_corr = corrected_testing_rates[race]  # Corrected overall testing rate
        alpha_r = hiv_pos_testing_rates[race]  # HIV+ testing rate
        
        # Formula: p_neg(r) = (p_corr - π_r * α_r) / (1 - π_r)
        p_new_0 = (p_corr - pi_r * alpha_r) / (1 - pi_r)
        
        # Ensure probability is between 0 and 1
        p_new_0 = max(0, min(1, p_new_0))
        p_new_0_by_race[race] = p_new_0
        
        print(f"  {race_name}: ({p_corr:.3f} - {pi_r:.3f}*{alpha_r:.3f}) / (1-{pi_r:.3f}) = {p_new_0:.3f}")
    
    return p_new_0_by_race

def assign_new_column(df, p_new_0_by_race, seed=42):
    """Assign new column values based on calculated probabilities.
    
    For HIV+ people: new=0 if hiv_aware=1 AND hiv_trt=1, otherwise new=1
    For HIV- people: assign based on race-specific probabilities
    """
    
    # Set random seed for reproducibility
    np.random.seed(seed)
    
    # Create a copy of the dataframe
    df_updated = df.copy()
    
    # First, set all new values to 1
    df_updated['new'] = 1
    
    # Then handle HIV+ people: 
    # new=0 if (HIV aware AND in treatment) OR (sy_12mo == 1), otherwise new=1
    hiv_pos_mask = df_updated['hiv_status'] != 0
    hiv_pos_people = df_updated[hiv_pos_mask]
    
    # For HIV+ people: new=0 if (HIV aware AND in treatment) OR (sy_12mo == 1)
    # Note: True means in-care-system (new=0), False means not in-care-system (new=1)
    in_care_condition = (
        ((df_updated.loc[hiv_pos_mask, 'hiv_aware'] == 1) & 
         (df_updated.loc[hiv_pos_mask, 'hiv_trt'] == 1)) |
        (df_updated.loc[hiv_pos_mask, 'sy_12mo'] == 1)
    )
    # Convert: True (in care) -> 0, False (not in care) -> 1
    df_updated.loc[hiv_pos_mask, 'new'] = (~in_care_condition).astype(int)
    
    # Then handle HIV- people: assign based on race-specific probabilities (vectorized)
    hiv_neg_mask = (df_updated['hiv_status'] == 0)
    p_by_race = df_updated.loc[hiv_neg_mask, 'race'].map(p_new_0_by_race).values
    u = np.random.random(p_by_race.size)
    df_updated.loc[hiv_neg_mask, 'new'] = (u >= p_by_race).astype(int)
    
    return df_updated

def validate_results(df_updated, p_new_0_by_race):
    """Validate the results by checking the actual proportions."""
    
    print("=== VALIDATION RESULTS ===")
    print()
    
    # Overall results
    print("OVERALL RESULTS:")
    print(f"Total people: {len(df_updated)}")
    print(f"HIV+ people: {len(df_updated[df_updated['hiv_status'] != 0])}")
    print(f"HIV- people: {len(df_updated[df_updated['hiv_status'] == 0])}")
    print(f"Total new=0: {(df_updated['new'] == 0).sum()}")
    print(f"Total new=1: {(df_updated['new'] == 1).sum()}")
    print()
    
    # HIV+ results
    print("HIV+ PEOPLE (new=0 if HIV care OR recent syphilis diagnosis):")
    hiv_pos = df_updated[df_updated['hiv_status'] != 0]
    
    # HIV+ in HIV care (aware AND treated)
    hiv_pos_in_hiv_care = hiv_pos[(hiv_pos['hiv_aware'] == 1) & (hiv_pos['hiv_trt'] == 1)]
    
    # HIV+ with recent syphilis diagnosis (sy_12mo == 1)
    hiv_pos_recent_sy = hiv_pos[hiv_pos['sy_12mo'] == 1]
    
    # HIV+ in any care (new=0)
    hiv_pos_in_any_care = hiv_pos[hiv_pos['new'] == 0]
    
    # Check for overlap
    overlap = hiv_pos[
        ((hiv_pos['hiv_aware'] == 1) & (hiv_pos['hiv_trt'] == 1)) &
        (hiv_pos['sy_12mo'] == 1)
    ]
    
    print(f"HIV+ total: {len(hiv_pos)}")
    print(f"HIV+ in HIV care (aware AND treated): {len(hiv_pos_in_hiv_care)}")
    print(f"HIV+ with recent syphilis diagnosis (sy_12mo == 1): {len(hiv_pos_recent_sy)}")
    print(f"HIV+ in both HIV care and recent syphilis: {len(overlap)}")
    print(f"HIV+ in any care (new=0): {len(hiv_pos_in_any_care)}")
    print(f"HIV+ in care rate: {len(hiv_pos_in_any_care)/len(hiv_pos):.4f}")
    print()
    
    # HIV- results by race
    print("HIV- PEOPLE (assigned by race-specific probabilities):")
    for race in [0, 1, 2]:
        race_hiv_neg_mask = (df_updated['race'] == race) & (df_updated['hiv_status'] == 0)
        race_hiv_neg_data = df_updated[race_hiv_neg_mask]
        
        if len(race_hiv_neg_data) > 0:
            actual_p_new_0 = (race_hiv_neg_data['new'] == 0).mean()
            expected_p_new_0 = p_new_0_by_race[race]
            
            print(f"Race {race} (HIV- only):")
            print(f"  Expected P(new=0): {expected_p_new_0:.4f}")
            print(f"  Actual P(new=0):   {actual_p_new_0:.4f}")
            print(f"  Difference:        {abs(actual_p_new_0 - expected_p_new_0):.4f}")
            print(f"  Sample size:       {len(race_hiv_neg_data)}")
            print(f"  Expected count:    {expected_p_new_0 * len(race_hiv_neg_data):.0f}")
            print(f"  Actual count:      {(race_hiv_neg_data['new'] == 0).sum()}")
            print()

def main():
    """Main function to execute the script."""
    
    print("Loading data...")
    df = load_data()
    
    print("Calculating probabilities...")
    p_new_0_by_race = calculate_probabilities(df)
    
    print("Assigning new column values...")
    df_updated = assign_new_column(df, p_new_0_by_race)
    
    print("Validating results...")
    validate_results(df_updated, p_new_0_by_race)
    
    # Save the updated dataset
    output_file = INITIAL_POPULATIONS / "init_pop_April_updated.csv"
    df_updated.to_csv(output_file, index=False)
    print(f"Updated dataset saved to: {output_file}")
    
    return df_updated

if __name__ == "__main__":
    df_updated = main()
