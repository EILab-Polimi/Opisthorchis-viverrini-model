# Dams and the spread of *Opisthorchis viverrini* across river networks

Code of the article *Dam-induced river fragmentation alters the spread of fish-borne parasites* (Invernizzi, Rinaldo and Castelletti, Environmental Research Letters).

The transmission model is a modified python version of the original spatially explicit model of Trevisin et al. (2025), 
applied to tensynthetic river networks (Optimal Channel Networks). Dams are barriers to fish movement and create
reservoir habitat for the snail host.

## How to run

```bash
pip install -r requirements.txt
jupyter notebook MainScript.ipynb
```

`MainScript.ipynb` contains the whole study, in the order of the article:

- the setup;
- fish movement;
- the transmission model;
- the experiments;
- the analyses;
- one cell for each figure and table of the main text and of the Supplementary Information.

Figures are saved in `Figures/` (svg, pdf and png at 150 dpi) and setup maps in `Figures/setup/`.
Tables are saved as csv files in `Results/`.

The flags in the first cell control what is recomputed:

| Flag | Default | Effect |
|---|---|---|
| `RUN_SIMULATIONS` | `False` | `False` loads the outputs stored in `Results/` and computes only the missing ones. `True` recomputes the main experiments (about 40 minutes on 2 cores). |
| `RUN_ROBUSTNESS` | `False` | `True` recomputes the one-at-a-time robustness experiments: fish movement and reservoir habitat, SI Text 8 (about 1 hour). |
| `RUN_SENSITIVITY` | `False` | `True` runs the global sensitivity analysis (SI Text 7): 100 configurations × 1,536 parameter sets × 3 runs of 200 years. On 2 cores this takes about 7-8 minutes per configuration. Each configuration is saved in `Results/sensitivity/`, so an interrupted run continues where it stopped. |

## Files

```
MainScript.ipynb        the study, from the setup to the figures
common_parameters.py    epidemiological parameters
build_OCN.py            river networks, dams and snail-habitat maps
build_setup.py          human, fish and snail populations, egg exposure, seed nodes
zipf.py                 Zipf distribution of the human population
plotting.py             drawing of maps on the river networks
dataOCN/                the ten Optimal Channel Networks (OCN_1.mat ... OCN_10.mat)
Results/                simulation outputs (.npz) and tables (.csv)
Figures/                figures
```

## Simulation outputs in `Results/`

| File | Content |
|---|---|
| `ensemble_seeded.npz` | 100 dam-free and 1,000 dammed runs. The parasite is introduced in 1-2 seed nodes. 200 years. |
| `ensemble_homogeneous.npz` | 10 + 100 runs with 0.1 worms/person in every node at t = 0. |
| `progressive.npz` | 3,000 runs in which dams are built one at a time during the spread (years 5-90). 100 years. |
| `passability_sweep.npz` | The 1,000 dammed runs for eight dam passabilities. |
| `spreading_impassable.npz`, `spreading_partial.npz` | The parasite introduced in each node in turn, for the median run of each number of dams. |
| `nodes_nodam.npz` | Dam-free runs with the burden of every node every year (detection lag). |
| `mobility/`, `reservoir/` | The three experiments for other fish-movement settings and reservoir-habitat representations. |
| `sensitivity/` | Global sensitivity analysis, one file per configuration. |
