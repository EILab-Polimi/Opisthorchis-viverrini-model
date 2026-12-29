# Dams and the spread of *Opisthorchis viverrini* across river networks

Code and simulation outputs of the article

> Invernizzi B, Rinaldo A and Castelletti A. *Dam-induced river fragmentation alters the spread of
> fish-borne parasites*. Earth's Future (submitted).

We extend the spatially explicit transmission model of *O. viverrini* of Trevisin et al. (2025,
*Ecohydrology* 18 e2754) to represent dams as barriers to fish movement and as sources of snail habitat,
and apply it to ten synthetic river networks (Optimal Channel Networks). The repository contains
everything needed to reproduce the results, figures and tables of the article and of its Supporting
Information (SI).

## Contents

```
MainScript.ipynb        the whole study: setup, model, experiments, analyses, figures and tables
common_parameters.py    epidemiological parameters (Table S1)
build_OCN.py            river networks, dams and snail-habitat maps
build_setup.py          human, fish and snail populations, egg exposure, seed nodes
zipf.py                 Zipf rank-size distribution of the human population
plotting.py             map drawing on the river networks
requirements.txt        Python packages
dataOCN/                the ten Optimal Channel Networks (OCN_1.mat ... OCN_10.mat)
Results/                simulation outputs (.npz) and tables (.csv)
Figures/                figures (svg, pdf and png); setup maps in Figures/setup/
```

The notebook follows the order of the article. Only the construction of the networks and hosts, the
parameters and the map-drawing functions are imported from the `.py` files; the model, the experiments and
the analyses are defined in the notebook itself. 

## How to run


```bash
python -m venv venv
source venv/bin/activate
pip install -r requirements.txt
jupyter notebook MainScript.ipynb
```

Three flags in the first code cell decide what is recomputed. With all of them set to `False` (the
default) the notebook loads the outputs stored in `Results/`, computes only what is missing, and redraws
figures and tables.

| Flag | What it recomputes | Time |
|---|---|---|
| `RUN_SIMULATIONS` | main experiments (Section 5 of the notebook) | about 40 minutes on 2 cores |
| `RUN_ROBUSTNESS` | one-at-a-time robustness tests (Section 11; not in the article) | about 1 hour |
| `RUN_SENSITIVITY` | global sensitivity analysis (Section 12; Methods 2.6) | about 22 hours with 9 workers |

The sensitivity analysis is saved one configuration at a time in `Results/sensitivity/`, and within each
configuration in blocks of parameter sets, so an interrupted run resumes from where it stopped. If memory
is short, lower `SENS_JOBS` or `SENS_BLOCK` in the first cell of Section 12.


## Figures and tables of the article


**Main text**

| Article | File |
|---|---|
| Figure 2a | `Figures/Figure1a_trajectories` |
| Figure 2b | `Figures/Figure1c_distributions` (left panel) |
| Figure 2c | `Figures/Figure1b_maps` |
| Figure 3a, 3b, 3c | `Figures/Figure2a_relative_change_by_number_of_dams`, `Figure2b_reachable_share`, `Figure2c_main_stem` |
| Figure 4a, 4b, 4c | `Figures/Figure3a_undetected_spread`, `Figure3b_timing`, `Figure3c_spatial_cases` |
| Figure 5a | `Figures/SuppFig07_passability` |
| Figure 5b | `Figures/Figure4_spreading_potential` |
| Figure 6 | `Figures/SuppFig08a_sobol_burden`, `SuppFig08b_sobol_change` |
| Figure 7 | `Figures/SuppFig09_robustness` |
| Table 1 | `Results/table1.csv` |
| Table 2 | `Results/table2.csv` |

**Supporting Information**

| Article | File |
|---|---|
| Table S1 | parameters in `common_parameters.py` and in the first cells of the notebook |
| Table S2 | `Results/SI_table2_fish_displacement.csv` |
| Table S3 | `Results/SI_table3_thresholds.csv` |
| Table S4 | `Results/SI_table7_passability.csv` |
| Table S5 | number of dams: `Results/SI_table5_explained_variance.csv` (row *Number of dams*, linear regression); reachable share: printed by the Figure 3b cell |
| Table S6 | `Results/SI_table8_robustness.csv` |
| Figure S1 | `Figures/setup/SuppFig02_network*` (one network per run of the cell: change `NETWORK`) |
| Figure S2 | `Figures/setup/SuppFig01_fish_movement_network1_node19*` |
| Figure S3 | `Figures/setup/SuppFig03_design_network*` (change `NETWORK`, `PORTFOLIO`, `SEEDING`) |
| Figure S4 | `Figures/SuppFig04a_homogeneous_trajectories`, `SuppFig04b_homogeneous_distributions` |


## Simulation outputs in `Results/`

| File | Content |
|---|---|
| `ensemble_seeded.npz` | 100 dam-free and 1,000 dammed runs of 200 years; parasite present at `t = 0` in the nodes of one seeding |
| `ensemble_homogeneous.npz` | 10 dam-free and 100 dammed runs with 0.1 worms per person in every node at `t = 0` (control experiment, Figure S4) |
| `progressive.npz` | 3,000 runs of 100 years with dams built one at a time during the spread |
| `passability_sweep.npz` | the 1,000 dammed runs for eight passability settings |
| `spreading_impassable.npz`, `spreading_partial.npz` | runs with the parasite introduced in each node in turn, for the median run of each number of dams (Figure 5b) |
| `nodes_nodam.npz` | burden of every node every year in the dam-free runs (detection lag) |
| `mobility/`, `reservoir/` | one-at-a-time robustness tests |
| `sensitivity/` | global sensitivity analysis: one file per configuration (network, portfolio, seeding), 1,537 parameter sets each |

## License

Code, data and figures in this repository are released under the
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
licence (see `LICENSE`).

## Archived release:

This codeis is also archived in:

> Invernizzi, B., Rinaldo, A., & Castelletti, A. (2026). *EILab-Polimi/Opisthorchis-viverrini-model: v4.0.0*
> (v4.0.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.20392405

The DOI above is the *concept DOI*: it always resolves to the latest version. The exact version used
in the article is v4.0.0, https://doi.org/10.5281/zenodo.25759820.
