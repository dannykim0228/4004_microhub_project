# IEOR 4004 — Milestone 6: Microhub Location in the Lower East Side and East Village

## 1. Project overview

This project investigates the location of last-mile parcel microhubs in the Lower East Side (LES) and East Village (EV) of Manhattan. The pilot uses an uncapacitated p-median model to minimize population-weighted hub-to-tract distance subject to facility-count, service-radius, and truck-accessibility restrictions.

The repository covers the LES/EV pilot optimization, sensitivity analysis, hypothetical facility opening costs, Monte Carlo demand uncertainty, and a Manhattan-wide structural model-size and coverage audit. 

The downstream analyses are designed to be reproducible from the three supplied processed CSV snapshots and included Python scripts, without downloading NYC source datasets or using API keys or hard-coded user paths.

## 2. Input data and provenance

The files under `data/raw/` are supplied processed snapshots, not original NYC source archives. Do not rename the CSV files.

| Input file | Contents |
|---|---|
| `microhub_Tracts_With_2020_Population_Demand.csv` | 310 Manhattan census tracts, joined 2020 population, neighborhood labels, and representative coordinates. |
| `microhub_COLP_202_Sites_Truck_Route_Proximity.csv` | 202 previously screened property records, SITE_ID and BBL identifiers, existing-use tiers, previously calculated truck-route distances, and unverified-site warnings. |
| `microhub_310x202_Hub_Zone_Distances_m.csv` | 310 × 202 previously calculated rectilinear hub-to-tract distances in meters. |

The underlying data sources are NYC City Owned and Leased Property (COLP), NYC Truck Routes, NYC 2020 Census Tract geography, and the 2020 Decennial Census population table P1. The supplied distance and proximity measures are inherited inputs; the current downstream workflow does not independently reconstruct them from original geographic archives.

## 3. Candidate site screening

### 3.1. Original Manhattan candidate set

Milestone 3 documented the following upstream screening pipeline:

| Stage | Records | Verification status |
|---|---:|---|
| Original NYC COLP records | 17,298 | Previously documented |
| Manhattan records | 2,252 | Previously documented |
| Screened property records | 219 | Exact filtering predicates unavailable |
| Distinct parcels after BBL deduplication | 202 | Final count and BBL uniqueness auditable from supplied snapshot |

BBL stands for Borough, Block, and Lot, a parcel identifier. The original archive and exact property-use filtering code used to reduce 2,252 Manhattan records to 219 screened records are not included in the supplied inputs. The historical counts do not constitute an independent recreation of this upstream process.

The supplied 202-site dataset was described in Milestone 5 as containing the following existing-use categories:

| Tier | Existing property use | Sites |
|---|---|---:|
| A | Vacant / unused | 74 |
| B | Parking, storage, maintenance | 54 |
| C | Unspecified no-use | 74 |
| Total | | 202 |

These categories describe the composition of the supplied candidate set, not independently verified upstream filtering predicates. They identify provisional reuse opportunities rather than confirmed available or legally suitable facilities. Actual property availability, lot size, zoning, loading access, and physical suitability remain unverified.

### 3.2. Reproducible downstream screening

The pilot applies the following rules to the supplied candidate and distance snapshots:

1. Start with 202 unique candidate sites.
2. Retain sites within 500 m of a designated truck route: 192 sites.
3. Select the 24 positive-population LES/EV census tracts (10 LES and 14 EV).
4. Retain truck-eligible sites within 1,500 m of at least one study tract: 19 sites.
5. Construct the 24 × 19 distance matrix (456 potential assignments) and retain the 204 assignment arcs within 1,500 m.

For service radius R and truck-access threshold T, the candidate screening rule is:

$$J(R,T)=\{j\in J_{202}:t_j\leq T,\ \min_{i\in I}c_{ij}\leq R\}.$$

Here, `t_j` is the supplied nearest-truck-route distance and `c_ij` is the supplied rectilinear tract-to-site distance. The baseline uses R = 1,500 m and T = 500 m.

Processed inputs are written to `data/processed/`. The final candidate list is recorded in `results/candidate_site_audit.csv`.

## 4. Core optimization model

- `I`: 24 positive-population demand tracts, representing 120,585 residents.
- `J`: 19 eligible candidate sites.
- `A`: 204 feasible tract–site assignment arcs.
- `P_i`: 2020 population of tract i, used as a relative demand proxy.
- `c_ij`: rectilinear distance in meters.
- `p`: number of hubs to open, fixed at 2 in the baseline.
- `y_j`: binary hub-opening decision.
- `x_ij`: binary tract-assignment decision, defined only on feasible arcs.

The objective is

$$\min_{x,y}\sum_{(i,j)\in A}P_i c_{ij}x_{ij}.$$

Subject to

$$\sum_{j:(i,j)\in A}x_{ij}=1\quad\forall i\in I,$$

$$x_{ij}\leq y_j\quad\forall(i,j)\in A,$$

$$\sum_{j\in J}y_j=p,$$

with binary variable domains. Truck accessibility is enforced through candidate screening, and service distance through the feasible arc set. The baseline has no hub-capacity constraints or monetary opening-cost term.

### Baseline results

| Metric | Expected result |
|---|---|
| Selected hubs | H021 (321 Delancey Street), H029 (113 East 4 Street) |
| Objective | 83,559,976.56 person-meters |
| Population-weighted mean distance | 692.954982 m |
| Maximum assigned distance | 1,309.28 m |
| Possible two-hub pairs | 171 |
| Service-feasible pairs | 12 |
| Binary variables | 223 |
| Algebraic constraints | 229 |

The Milestone 6 workflow uses exact subset enumeration for repeated pilot scenarios and independently formulated Gurobi binary MILP verification for the baseline. The original `code/microhub.ipynb` is retained as historical evidence, not required for reproduction.

## 5. Environment setup

Clone or download the team's repository and change into the directory containing `prepare_data.py`. The repository URL must be supplied by the team before submission.


```bash
python -m venv .venv
```

Activate on macOS/Linux:

```bash
source .venv/bin/activate
```

Activate on Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

## 6. Reproduce the analyses

Prepare the pilot inputs:

```bash
python prepare_data.py
```

Expected: 310 original distance rows, 202 original sites, 192 truck-eligible sites, 24 positive-population LES/EV tracts, 19 pilot candidates, 204 eligible assignments, and total population 120,585. IDs are preserved as strings.

Run the full pilot analysis:

```bash
python run_analysis.py
```

For enumeration-only analysis without the Gurobi verification:

```bash
python run_analysis.py --skip-gurobi-check
```

Run the standalone Gurobi baseline check:

```bash
python solve_gurobi.py --p 2 --radius 1500 --truck 500
```

The Gurobi baseline check uses one thread and zero relative MIP gap tolerance. Expected status: OPTIMAL, with zero reported gap. The standalone solver accepts pilot parameters only and checks assignment feasibility and objective arithmetic. Results overwrite corresponding files in `results/` and `figures/`.

## 7. Sensitivity analysis

### Hub count

At the baseline service radius and truck-access threshold, Milestone 6 reports:

| Hubs | Population-weighted mean distance |
|---:|---:|
| 1 | Infeasible |
| 2 | 692.95 m |
| 3 | 579.58 m |
| 4 | 542.43 m |
| 5 | 515.95 m |

Additional hubs reduce weighted separation, with diminishing marginal improvements over the reported range. These distance improvements do not establish economic benefits without validated cost information.

### Service radius and truck accessibility

Milestone 5 documented service-radius experiments at 1,000, 1,200, 1,250, 1,300, 1,400, 1,500, 1,750, 2,000, and 2,500 m, re-screening the candidate set for each radius rather than fixing the baseline 19 sites. Milestone 6 retains radius and truck-access sensitivity outputs. The exact current scenario grid and re-screening implementation should be checked against `run_analysis.py` before treating the Milestone 5 specification as the current implementation.

The workflow also includes neighborhood-specific demand stress analysis.

## 8. Hypothetical facility opening costs

Facility opening costs are scenario assumptions, not validated NYC market prices. Milestone 5 documented two illustrative one-time cost schedules:

| Tier | Reuse-friendly scenario | Displacement-risk scenario |
|---|---:|---:|
| A (vacant / unused) | $50,000 | $25,000 |
| B (parking, storage, maintenance) | $25,000 | $75,000 |
| C (unspecified no-use) | $75,000 | $50,000 |

The scenarios test how different relative costs across property types may change preferred hub combinations. These are category-based costs assigned to individual candidates, not site-specific engineering quotations, rents, bids, or market estimates. They do not estimate actual cost differences between LES and EV.

Milestone 6 retains the cost trade-off, Pareto frontier, and budget sensitivity outputs. The authoritative current cost inputs are in `run_analysis.py`; confirm that they match the historical table above before submission.

Opening costs are compared separately with population-weighted distance rather than directly adding dollars to person-meters. Under a fixed hub count, a uniform opening cost F would yield

$$\sum_{j\in J}Fy_j=Fp,$$

which is constant across feasible solutions and would not change the distance-minimizing hub locations.

## 9. Monte Carlo demand uncertainty

Milestone 6 reports 500 mean-one lognormal demand scenarios per coefficient of variation (CV), using CV values of 10%, 20%, and 30%, for 1,500 total scenarios and random seed 4004.

Milestone 5 documented the following generation method:

$$w_i^{(b)}=P_i\exp(-\sigma^2/2+\sigma Z_i^{(b)}),\qquad Z_i^{(b)}\sim N(0,1),$$

$$\sigma=\sqrt{\log(1+CV^2)}.$$

The multiplicative shock has mean one, preserving each tract's expected baseline weight. The documented design uses independent shocks across tracts, fixed candidate availability and geometry, and exact rescoring of all 12 baseline service-feasible pairs. Milestone 5 specifies `numpy.random.default_rng(4004)`; verify the exact current implementation in `run_analysis.py`.

Regret measures the percentage excess weighted separation from retaining the original baseline pair rather than re-optimizing for the simulated demand:

$$\mathrm{Regret}^{(b)}=100\frac{Z_{\mathrm{baseline}}^{(b)}-Z_{\mathrm{optimal}}^{(b)}}{Z_{\mathrm{optimal}}^{(b)}}.$$

Here, both objectives are evaluated under the same simulated weights. Milestone 6 reports the following approximate expected results:

| Demand CV | Trials | Mean regret |
|---:|---:|---:|
| 10% | 500 | 0.0203% |
| 20% | 500 | 0.2250% |
| 30% | 500 | 0.6583% |

Regret is a distance-based percentage, not a monetary loss. The documented demand experiment does not simulate facility failure or closure. These scenarios are not observed parcel counts or empirically calibrated probabilities; conclusions about robustness are conditional on the specified demand assumptions.

## 10. Manhattan structural model-size and coverage audit

```bash
python compare_model_size.py
```

This script reads the same three snapshots and counts model dimensions and possible hub subsets using `math.comb`. It detects zero-coverage tracts but calls no optimization solver.

| Metric | LES/EV pilot | Manhattan audit |
|---|---:|---:|
| Positive-population tracts | 24 | 308 |
| Candidate sites | 19 | 192 |
| Potential tract–site pairs | 456 | 59,136 |
| Allowed assignment arcs | 204 | 3,308 |
| Binary variables | 223 | 3,500 |
| Algebraic constraints | 229 | 3,617 |
| Uncovered tracts | 0 | 19 |

The counts follow `|J| + |A|` binary variables and `|I| + |A| + 1` algebraic constraints, excluding variable domains and before solver presolve.

The Manhattan audit reports 19 uncovered tracts representing 118,351 residents and a maximum nearest-eligible-site distance of 2,507.04 m. Under the baseline 1,500 m service radius and mandatory assignment of every positive-population tract, these zero-coverage tracts imply structural infeasibility regardless of the number of opened hubs. This is a coverage-based conclusion, not a solver-reported infeasibility status.

The number of possible p-hub subsets is `math.comb(n, p)`. For example, selecting two hubs gives 171 possible pairs in the pilot and 18,336 in the Manhattan candidate set, before checking coverage. This illustrates the combinatorial growth of exhaustive enumeration; it does not measure Gurobi runtime, search nodes, or MIP gap. No full-area optimization or runtime benchmark was performed.

## 11. Output file mapping

All paths below are relative to the repository root and follow the Milestone 6 README.

| Analysis | Output files under `results/` |
|---|---|
| Baseline | `baseline_hubs.csv`, `baseline_assignments.csv`, `summary.json` |
| Sensitivity | `hub_count_sensitivity.csv`, `radius_sensitivity.csv`, `truck_access_sensitivity.csv` |
| Facility costs | `site_hypothetical_opening_costs.csv`, `cost_tradeoff_all_feasible_pairs.csv`, `cost_pareto_frontier.csv`, `cost_budget_sensitivity.csv` |
| Demand uncertainty | `monte_carlo_trials.csv`, `monte_carlo_summary.csv`, `monte_carlo_site_frequency.csv`, `neighborhood_demand_stress.csv` |
| Candidate screening | `candidate_site_audit.csv` |
| Manhattan audit | `model_size_comparison.csv`, `hub_combination_counts.csv`, `uncovered_tracts.csv` |

| Figure under `figures/` | Content |
|---|---|
| `01_baseline_geography.png` | Baseline locations and assignments |
| `02_hub_count.png` | Hub-count sensitivity |
| `03_radius_sensitivity.png` | Service-radius sensitivity |
| `04_cost_frontiers.png` | Hypothetical cost–distance trade-offs |
| `05_monte_carlo.png` | Demand uncertainty and regret |
| `06_candidate_funnel.png` | Candidate screening |


## 12. Limitations and credibility boundaries

- Census population is a relative residential demand proxy, not observed parcel demand. Commercial deliveries are excluded.
- Rectilinear distance is not actual cargo-bike network distance or travel time.
- The 1,500 m service radius and 500 m truck-route threshold are planning assumptions, not validated operating limits or legal loading permissions.
- Candidate sites are provisional. Current leases, legal availability, lot sizes, zoning, loading areas, and physical suitability remain unverified.
- The baseline excludes hub capacity, actual installation costs, rents, and operating costs.
- Facility-cost scenarios are hypothetical and must not be interpreted as validated capital expenditure.
- Monte Carlo results describe assumed demand uncertainty, not all operational risks or site-availability uncertainty.
- Manhattan analysis is a structural audit, not a full-area optimization or computational benchmark.
- The original COLP archive and filtering predicates must be recovered to establish complete upstream screening provenance.
- Solver and platform differences may affect timings, floating-point rounding, and tie selection.

The model is a planning and screening aid for provisional microhub locations, not a permitting, engineering, operating-cost, or cargo-bike routing study.