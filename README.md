# IEOR 4004 | Milestone 5: Microhub siting in the LES and East Village

**This project is reproducible from the three CSV files and one Gurobi notebook supplied by the project author.** No downloads, API keys, private credentials, or hard-coded user paths are necessary for the default analyses.

## Quick start

From the project directory:

```bash
python -m pip install -r requirements.txt
python prepare_data.py
python run_analysis.py
```

Optional, course-preferred Gurobi cross-check (requires a functioning licensed `gurobipy`):

```bash
python solve_gurobi.py --p 2 --radius 1500 --truck 500
```

The notebook `code/original_microhub_notebook.ipynb` is the user's original baseline Gurobi notebook; the portable scripts above supersede its relative `data/` naming and expand it to Milestone 5 analyses.

The report's source is `report/Milestone5.tex`, compiled **from within `report/`**, since figure paths are relative. Example:

```bash
cd report
pdflatex -interaction=nonstopmode -halt-on-error Milestone5.tex
pdflatex -interaction=nonstopmode -halt-on-error Milestone5.tex
```

## Input provenance and limitations

Files in `data/raw/` are **exact copies of the three user-uploaded processed CSV snapshots**; filenames were only standardized by removing the upload suffix `(1)`:

1. `microhub_Tracts_With_2020_Population_Demand.csv` — 310 Manhattan tracts; already contains joined 2020 Population, neighborhood labels, representative coordinates.
2. `microhub_COLP_202_Sites_Truck_Route_Proximity.csv` — 202 previously screened property records with unique SITE_ID and BBL, existing-use tiers, previously calculated truck-route distances, and explicit unverified-site warnings.
3. `microhub_310x202_Hub_Zone_Distances_m.csv` — 310 by 202 hub-zone rectilinear distances in meters, previously calculated by the team.

**Screening we independently reproduce and audit:** 202 unique screened site IDs and unique BBLs, 192 with nearest truck route <= 500 m, 24 populated tracts (10 LES + 14 EV), 19 sites within 1,500 m of at least one study tract, 456 potential distances and 204 allowable assignment arcs. `data/processed/` contains the exact processed results; `results/candidate_site_audit.csv` lists all 19 sites.

**Upstream screening not verifiable from the uploads:** the exact raw NYC COLP snapshot and property-use filtering code that yielded the *initial* 202 screened records were not provided. The distribution of categories A=74, B=54, C=74 and BBL uniqueness is verifiable from the given 202-site CSV, but a claimed independent recreation of raw COLP -> 202 would be incorrect. All site availability and legal access remain unverified.

## Core model

`I`: 24 populated tract demand zones. `J`: 19 truck-accessible and locally reachable candidate sites. `A`: 204 feasible tract–site arcs with distance <= 1,500 m. Open exactly `p=2` hubs and minimize the 2020-population-weighted sum of assigned rectilinear distances, with each tract assigned to one open hub and **no capacity constraints**.

Baseline: H021 (321 Delancey Street) + H029 (113 East 4 Street); objective **83,559,976.56 person-m**, mean **692.954982 m**, maximum assignment **1,309.28 m**. Model has 171 candidate two-hub pairs, 12 of which cover every tract within 1,500m. Exact exhaustive enumeration and an *independently formed* SciPy/HiGHS binary MILP agree; the uploaded original notebook records an optimal baseline Gurobi 13.0.3 run. This environment did not have Gurobi installed for the new sensitivity and simulation runs.

## Experiments and outputs

| Output | Experiment |
|---|---|
| `results/baseline_assignments.csv` and `baseline_hubs.csv` | exact baseline, capacity-free, with independent sanity checks |
| `results/hub_count_sensitivity.csv` | `p=1,2,3,4,5`, fixed R=1,500 m / T=500m |
| `results/radius_sensitivity.csv` | R=1,000, 1,200, 1,250, 1,300, 1,400, 1,500, 1,750, 2,000, 2,500m; **re-screen candidate sites for each R** |
| `results/cost_tradeoff_all_feasible_pairs.csv` | cost/distance for every one of the 12 service-feasible pairs, under *two fictional assumptions* |
| `results/site_hypothetical_opening_costs.csv` | cost tier and hypothetical dollar amount of **each** eligible site under both assumptions |
| `results/cost_pareto_frontier.csv` and `cost_budget_sensitivity.csv` | efficient pairs and best feasible options under *hypothetical budgets* |
| `results/monte_carlo_trials.csv` | 500 random demand variations at each of CV 10%, 20%, 30%, independent lognormal tract weights, RNG seed 4004 |
| `results/monte_carlo_summary.csv` | baseline pair frequency, average/95th-percentile **regret as a distance percentage**, not dollars |
| `results/monte_carlo_site_frequency.csv` | frequency by site within each simulated uncertainty level |
| `results/summary.json` | primary parameters, baseline output, independent solver verification |
| `figures/` | 6 charts including candidate selection, geographic assignments, hub count, radius, cost frontier, and Monte Carlo regret distribution |

The scripts also show a limited truck-access threshold what-if and a neighborhood-specific demand increase, but there is **NO site-availability simulation**.

### Facility cost assumptions (not actual NYC prices)

Candidate property use tiers shown in the source CSV are assigned *purely illustrative* one-time opening costs:

| Tier | Reuse-friendly scenario | Displacement-risk scenario |
|---|---:|---:|
| A (vacant / unused) | $50,000 | $25,000 |
| B (parking, storage, maintenance) | $25,000 | $75,000 |
| C (unspecified no-use) | $75,000 | $50,000 |

**These dollar amounts are not market estimates, bids, rental rates, or site-specific engineering quotations.** They are two opposing assumptions that deliberately test how the preferred pair might change. They must not be interpreted as validated capital expenditure. Costs are *separately compared with* distance rather than added directly to population-meters in one objective. A uniform fixed opening charge under exactly two hubs is constant and would not affect the best distance solution.

### Monte Carlo assumptions

For simulated run `b`, tract weight `w_i(b) = Population_i * exp(-sigma²/2 + sigma*Normal(0,1))`, `sigma=sqrt(log(1+CV²))`. Independent shocks across tracts, 500 draws per CV, fixed 19-site set and geometry, `numpy.random.default_rng(4004)`. At each draw all 12 service-feasible hub pairs are rescored exactly. **Regret** is the percentage excess *weighted separation* of holding the original baseline pair versus re-optimizing with that draw's weights. Site availability is held fixed throughout; no facility failure or closure is simulated. These draws are not actual parcel counts or empirical probabilities.

## Course-staff link: must be supplied by the team

The PDF intentionally displays `[INSERT ACCESSIBLE GITHUB OR DRIVE URL]` because no user-owned repository URL was supplied. **Before submitting**, upload this directory or ZIP to a shared repository/folder with course staff access and replace that placeholder in `report/Milestone5.tex`. Compile the PDF again, and test the shared link from a separate account. Do not use a hypothetical or inaccessible URL.

## Credibility boundaries

The model is a *screening aid for candidate microhub locations*, not a permitting, operating-cost, true cargo-bike route, site availability, or cargo-bike-range study. The 1.5 km radius and 500 m truck route screen are assumptions. Current data do not establish road-network travel times, site sizes, legally usable loading areas, current leases, or package demand. For the raw COLP -> 202 filter step, recover the team's original source archive and filtering notebook if complete provenance is required.
