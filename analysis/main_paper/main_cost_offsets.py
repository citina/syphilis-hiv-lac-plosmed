#!/usr/bin/env python3
"""
main_cost_offsets.py - averted infections expressed in money, without a net-savings result
(revision runs only: MAIN_RUNSET=rev2026). Secondary analysis; the main cost result stays the change in cost vs the
status quo, 2027-2035 (main_cost.py).

Design (2026-11-12; three independent designs and a judge, session notes in pipeline/calibration/calibration_log.md):
  A. Accounts: the change in cost regrouped exactly into program spending (outreach screening program; DoxyPEP
     initiation, follow-up and outreach), routine screening, syphilis care (symptom-driven visits, early and late
     treatment), HIV treatment and diagnosis, and PrEP.
  B. Syphilis in money: early syphilis infections averted x the published lifetime direct medical cost of one
     syphilis infection, as a share of the change in cost; the change in cost that is left (the model's own change in
     syphilis care is taken out first, so an averted infection is valued once); and the same on the syphilis side
     only (program spending + routine screening, with no HIV cost and no HIV benefit).
  C. HIV as a threshold, not a credit: the lifetime medical cost that each averted HIV infection would have to save
     for the strategy to be cost-neutral (break-even), to set beside published lifetime costs. Like with like:
     discounted at 3% on both sides against the published 3% value, and undiscounted against the undiscounted value.
     The HIV treatment an averted infection would have had inside 2027-2035 is already out of the model's cost, so
     its largest possible amount (treated every year from the year of infection through 2035) is added back
     ("in-window bound"); the break-even without it is reported too. Also in years of HIV treatment at the model's
     price, and the two exact model outputs for men diagnosed earlier: treated person-years added and extra men on
     treatment in December 2035.
  D. Time: by year, the accounts, the infections averted, and the cumulative cost per early syphilis infection
     averted and the break-even of C if the evaluation stopped in that year (the in-window bound then runs to that
     year; empty where the 95% UI of cumulative HIV infections averted includes zero).
  Check with the CDC cost-averted method (STIC Figure / SPACE tools): the syphilis-side cost minus, per syphilis
  infection averted, the published syphilis cost plus the tool's HIV infections per syphilis infection x the
  published HIV cost. The model's own HIV costs and HIV infections averted are left out, so HIV enters once.
Not reported on purpose: a net cost with an HIV credit, a count of cost-saving strategies, credits booked by year.

Published values (2019 US dollars; health care sector; discounted at 3% unless noted):
  syphilis  $1,190 per infection (2.5th-97.5th percentile $729-$1,884); Chesson and Peterman, Sex Transm Dis 2021.
  HIV       $420,285 per infection (range $326,411-$490,045); $1,079,999 undiscounted; Bingham et al., Sex Transm
            Dis 2021.
  HIV infections per syphilis infection 0.00462 (0.000462-0.008778); Chesson, Song, Bingham, Farnham, Sex Transm
            Dis 2021.
  HIV, saving from averting an infection (2012 US dollars, 3%): $229,800 per infection permanently averted at age
            35 (lifetime cost with HIV $326,500 minus that of a similar person without HIV $96,700); $338,400 with
            early presentation and uninterrupted care; $49,500 if the infection is delayed 5 years instead of
            averted; Schackman et al., Med Care 2015;53(4):293-301. Shown beside the Bingham value because the
            break-even is what an averted infection must save, and Bingham is the gross cost of an infection.
            CPI-U annual averages for 2012: all items 229.594, medical care 414.924.
Converted to 2024 dollars with INDEX: "all_items" = CPI-U all items, annual averages 255.657 (2019) and 313.689
(2024), the index used for the HIV treatment drug cost (py_cost.REV2026_ART) and cited by the manuscript, so one
index is used throughout (set 2026-11-12 after the HIV treatment price was put in 2024 dollars); "medical" = CPI-U
medical care, 498.413 and 563.841, the convention of the CDC SPACE tool sheet (input_data/raw/STI Costs
Literature.xlsx). OPEN (Citina): which index. It moves the break-even by under 1% but the published values it is
compared with by 8.5% ($515,686 against $475,457 for HIV), so which strategies sit below the published central
value depends on it: report the break-even beside the published range, not a count of strategies.

Writes paper_main/data/ (full, 100% costs):
  main_cost_offsets_rev2026.csv            one row per intervention and transmission intensity, 2027-2035
  main_cost_offsets_by_year_rev2026.csv    one row per intervention, intensity and year
  main_cost_offsets_reference_rev2026.csv  the published values in 2019 and 2024 dollars under both indexes

Run from the repo root:  MAIN_RUNSET=rev2026 python analysis/main_paper/main_cost_offsets.py
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import main_config as mc  # noqa: E402
import main_cost as mcost  # noqa: E402
import py_bootstrap as pb  # noqa: E402
import py_cost as pc  # noqa: E402

INDEX = "all_items"
CPI = {"medical": 563.841 / 498.413, "all_items": 313.689 / 255.657}
PUBLISHED_2019 = {            # value, low, high
    "syphilis": (1190.0, 729.0, 1884.0),
    "hiv_3pct": (420285.0, 326411.0, 490045.0),
    "hiv_undiscounted": (1079999.0, np.nan, np.nan),
}
PUBLISHED_2012 = {            # Schackman et al. 2015: saving from averting one HIV infection, 3%
    "hiv_saving_averted_3pct": 229800.0,
    "hiv_saving_averted_early_care_3pct": 338400.0,
    "hiv_saving_delayed_5_years_3pct": 49500.0,
}
CPI_2012 = {"medical": 563.841 / 414.924, "all_items": 313.689 / 229.594}
HIV_PER_SYPHILIS = (0.00462, 0.000462, 0.008778)
DISCOUNT = 0.03
ART = pc.REV2026_ART                              # model HIV treatment cost per man on treatment per year

ACCOUNTS = {
    "program_spending": ["sy_program_cost", "dp_init_cost", "dp_ongoing_cost", "dp_outreach_cost"],
    "routine_screening": ["sy_screen_cost"],
    "syphilis_care": ["sy_symptom_visit_cost", "trt_early_cost", "trt_late_cost"],
    "hiv_treatment_diagnosis": ["hiv_trt_cost", "hiv_diag_cost"],
    "prep": ["prep_cost"],
}


def published(index: str = INDEX) -> Dict[str, float]:
    f = CPI[index]
    return {"syphilis": PUBLISHED_2019["syphilis"][0] * f, "hiv_3pct": PUBLISHED_2019["hiv_3pct"][0] * f,
            "hiv_undiscounted": PUBLISHED_2019["hiv_undiscounted"][0] * f}


def _put(row: dict, key: str, stat, j: int = 0, ui: bool = True) -> None:
    m, lo, hi = stat
    row[key] = m[j]
    if ui:
        row[f"{key}_lower_95ui"], row[f"{key}_upper_95ui"] = lo[j], hi[j]


def main() -> None:
    if mc.RUNSET != "rev2026":
        raise SystemExit("main_cost_offsets.py is for the revision runs: set MAIN_RUNSET=rev2026")
    assert sum(len(v) for v in ACCOUNTS.values()) == len(mcost.COMPONENTS), "accounts must cover every component once"
    pub = published()
    c_s, c_h = pub["syphilis"], pub["hiv_3pct"]
    idx = pb.boot_indices(len(mc.ITERATIONS))
    years = np.array(mc.YEARS)
    disc = (1.0 + DISCOUNT) ** -(years - mc.START_YEAR)          # to the first program year
    left = (mc.END_YEAR + 1 - years).astype(float)               # years from the year of infection through 2035
    tot = lambda a: a.sum(axis=1, keepdims=True)                 # (n, years) -> (n, 1)
    rows: List[dict] = []
    by_year: List[dict] = []
    for intensity, suffix in mc.INTENSITIES.items():
        have = mc.available([0] + [s.num for s in mc.INTERVENTIONS], suffix)
        if 0 not in have or len(have) < 2:
            continue
        costs = mcost.scenario_costs(suffix, [n for n in have if n != 0])
        sq = costs[0]
        for num, c in costs.items():
            if num == 0:
                continue
            d = {k: c.comps[k] - sq.comps[k] for k, _ in mcost.COMPONENTS}
            acc = {name: sum(d[k] for k in keys) for name, keys in ACCOUNTS.items()}
            dC = sum(acc.values())
            assert np.allclose(dC, c.total - sq.total)
            S = sq.cases - c.cases                               # early syphilis infections averted
            H = sq.hiv_cases - c.hiv_cases                       # new HIV infections averted
            K = acc["syphilis_care"]
            W = ART * H * left                                   # in-window bound
            after_syph = dC - K - c_s * S                        # change in cost after the syphilis offset
            syph_side = acc["program_spending"] + acc["routine_screening"] - c_s * S
            art_py = d["hiv_trt_cost"] / ART                     # treated person-years added (December stocks)

            row = {**mcost._meta(intensity, num)}
            _put(row, "incremental_cost", mcost._stat(tot(dC), idx))
            for name, a in acc.items():
                _put(row, name, mcost._stat(tot(a), idx), ui=False)
            _put(row, "cases_averted", mcost._stat(tot(S), idx))
            _put(row, "hiv_cases_averted", mcost._stat(tot(H), idx))
            _put(row, "cost_per_case_averted", mcost._ratio(tot(dC), tot(S), idx))
            row["cost_per_case_vs_published"] = row["cost_per_case_averted"] / c_s
            _put(row, "syphilis_lifetime_cost_averted", mcost._stat(tot(c_s * S), idx))
            _put(row, "pct_cost_offset_by_syphilis", mcost._ratio(tot(c_s * S), tot(dC), idx, 100.0))
            _put(row, "cost_after_syphilis_offset", mcost._stat(tot(after_syph), idx))
            _put(row, "syphilis_side_after_offset", mcost._stat(tot(syph_side), idx))
            # HIV break-even: lifetime medical cost each averted HIV infection would have to save
            _put(row, "break_even_hiv_3pct", mcost._ratio(tot(disc * (after_syph + W)), tot(disc * H), idx))
            _put(row, "break_even_hiv_undiscounted", mcost._ratio(tot(after_syph + W), tot(H), idx))
            _put(row, "break_even_hiv_3pct_no_bound", mcost._ratio(tot(disc * after_syph), tot(disc * H), idx), ui=False)
            _put(row, "break_even_hiv_undiscounted_no_bound", mcost._ratio(tot(after_syph), tot(H), idx), ui=False)
            row["break_even_years_of_hiv_treatment"] = row["break_even_hiv_3pct"] / ART
            row["in_window_bound"] = tot(W).mean()
            _put(row, "hiv_treatment_person_years_added", mcost._stat(tot(art_py), idx))
            _put(row, "hiv_treatment_person_years_per_hiv_case_averted", mcost._ratio(tot(art_py), tot(H), idx), ui=False)
            _put(row, "extra_on_hiv_treatment_dec2035", mcost._stat(art_py[:, -1:], idx))
            # Ratios per HIV infection averted are left blank when the 95% UI of HIV infections averted includes zero
            # (discounted for the 3% values, undiscounted for the others): the resampled ratio then straddles a zero
            # denominator. The same rule as the by-year file (be_ok below); added 2026-11-19 for the new runs (2x DP;
            # 4k Screening, EIC and 12x DoxyPEP, EIC at 0.088); no earlier row is affected.
            if not mcost._stat(tot(disc * H), idx)[1][0] > 0:
                for k in ("break_even_hiv_3pct", "break_even_hiv_3pct_lower_95ui", "break_even_hiv_3pct_upper_95ui",
                          "break_even_hiv_3pct_no_bound", "break_even_years_of_hiv_treatment"):
                    row[k] = np.nan
            if not mcost._stat(tot(H), idx)[1][0] > 0:
                for k in ("break_even_hiv_undiscounted", "break_even_hiv_undiscounted_lower_95ui",
                          "break_even_hiv_undiscounted_upper_95ui", "break_even_hiv_undiscounted_no_bound",
                          "hiv_treatment_person_years_per_hiv_case_averted"):
                    row[k] = np.nan
            # CDC cost-averted check: HIV only through the tool's probability per syphilis infection
            for tag, p_hiv in zip(("", "_low", "_high"), HIV_PER_SYPHILIS):
                chk = acc["program_spending"] + acc["routine_screening"] - (c_s + p_hiv * c_h) * S
                _put(row, f"cdc_check_net_cost{tag}", mcost._stat(tot(chk), idx), ui=(tag == ""))
            rows.append(row)

            # by year: accounts, infections averted, cumulative cost per infection averted
            cum_c, cum_s = np.cumsum(dC, axis=1), np.cumsum(S, axis=1)
            # break-even if the evaluation stopped in each year T: the in-window bound runs to T
            be_num = np.column_stack([(disc[:j + 1] * (after_syph[:, :j + 1] + ART * H[:, :j + 1]
                                                         * (years[j] + 1 - years[:j + 1]))).sum(axis=1)
                                      for j in range(len(years))])
            be_den = np.cumsum(disc * H, axis=1)
            be_ok = mcost._stat(be_den, idx)[1] > 0
            st = {"incremental_cost": mcost._stat(dC, idx), "cases_averted": mcost._stat(S, idx),
                  "hiv_cases_averted": mcost._stat(H, idx),
                  "cumulative_cost_per_case_averted": mcost._ratio(cum_c, cum_s, idx),
                  "cumulative_break_even_hiv_3pct": tuple(np.where(be_ok, v, np.nan)
                                                          for v in mcost._ratio(be_num, be_den, idx)),
                  "cumulative_pct_cost_offset_by_syphilis": mcost._ratio(c_s * cum_s, cum_c, idx, 100.0)}
            acc_mean = {name: a.mean(axis=0) for name, a in acc.items()}
            for j, y in enumerate(mc.YEARS):
                r = {**mcost._meta(intensity, num), "year": y}
                _put(r, "incremental_cost", st["incremental_cost"], j)
                for name in ACCOUNTS:
                    r[name] = acc_mean[name][j]
                _put(r, "cases_averted", st["cases_averted"], j)
                _put(r, "hiv_cases_averted", st["hiv_cases_averted"], j)
                _put(r, "cumulative_cost_per_case_averted", st["cumulative_cost_per_case_averted"], j)
                _put(r, "cumulative_break_even_hiv_3pct", st["cumulative_break_even_hiv_3pct"], j)
                _put(r, "cumulative_pct_cost_offset_by_syphilis", st["cumulative_pct_cost_offset_by_syphilis"], j, ui=False)
                by_year.append(r)
    mc.write_csv(pd.DataFrame(rows), "main_cost_offsets")
    mc.write_csv(pd.DataFrame(by_year), "main_cost_offsets_by_year")
    ref = [{"item": k, "value_2019": v[0], "low_2019": v[1], "high_2019": v[2],
            **{f"{w}_2024_{i}": v[n] * f for i, f in CPI.items() for n, w in enumerate(("value", "low", "high"))}}
           for k, v in PUBLISHED_2019.items()]
    ref += [{"item": k, "value_2012": v, **{f"value_2024_{i}": v * f for i, f in CPI_2012.items()}}
            for k, v in PUBLISHED_2012.items()]
    ref.append({"item": "hiv_infections_per_syphilis_infection", "value_2019": HIV_PER_SYPHILIS[0],
                "low_2019": HIV_PER_SYPHILIS[1], "high_2019": HIV_PER_SYPHILIS[2]})
    ref.append({"item": "model_hiv_treatment_cost_per_year", "value_2019": np.nan, "value_2024_medical": ART,
                "value_2024_all_items": ART})
    mc.write_csv(pd.DataFrame(ref), "main_cost_offsets_reference")
    print(f"  index {INDEX}: syphilis ${c_s:,.0f}; HIV ${c_h:,.0f} at 3% (${pub['hiv_undiscounted']:,.0f} undiscounted); "
          f"published HIV value = {c_h / ART:.1f} years of HIV treatment at the model's price")


if __name__ == "__main__":
    main()
