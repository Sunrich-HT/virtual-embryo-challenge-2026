# Architecture

## The model

```math
\hat{P}_{t^*} \;=\; H_{\phi}\left( S_{\lambda, M}\left( \sum_{s,c} w_{s,c}\, \hat{E}_{s,c} \right) \right)
```

| step | symbol | what it does | code |
|---|---|---|---|
| carrier | $`\hat{E}_{s,c}`$ | Real measured cells of the released stages next to the target, kept with their counts, cell types and positions. No cell is generated. | `carrier(ctx)` |
| composition | $`w_{s,c}`$ | Which cells, and how many: a seeded draw over stages and cell classes. | `composition(ctx)` |
| shift | $`S_{\lambda,M}`$ | Moves the drawn cells' expression along a per-gene direction $`M`$ by a single dose $`\lambda`$; $`\lambda = 0`$ is the identity. | `shift(ctx)` |
| head | $`H_{\phi}`$ | Puts the result in board form: sequencing depth, normalisation, gene panel, cell types, 3D positions. | `head(ctx)` |

![VE-CarrierShift architecture](../assets/architecture.png)

Where the target lies decides the dose:

- **Between two released stages** (whole embryo, E7.75; the β-catenin knockout, which is read as a delay between
  wild-type E8.5 and E8.75): the cells the target needs already exist, so λ = 0.
- **Beyond the last released stage** (T1 and the heart, E12.5, after E10.5): the cells must be moved toward a later
  public reference, so λ > 0.

## How the code runs

```mermaid
flowchart LR
    R["rebuild.py --board B"] --> L["boards.load(B)<br/>Board: CONFIG + four steps + output options"]
    L --> P["pipeline.run"]
    subgraph P1["pipeline.run: the same four steps for every board"]
        direction LR
        C["carrier"] --> W["composition"] --> S["shift"] --> H["head"]
    end
    P --> P1 --> O["ops.write_board<br/>h5ad in board format"]
    O --> V["SHA-256 == submitted file?"]
```

- `ve_carriershift/pipeline.py` defines `Context`, which carries state from step to step, and `Board`, which holds a
  board's `CONFIG`, its four step functions and its output options. `run()` calls the four steps in order and writes
  the file.
- `ve_carriershift/ops.py` holds what every board shares: reading a panel, a dense view of a matrix, log1p(CP10K), and
  writing the board file.
- `ve_carriershift/boards/<board>.py` holds one board. It has a docstring stating its four steps with every number,
  a `CONFIG` with every constant, the four step functions and a few named helpers.
- [Parameter provenance](../params/README.md) lists the snapshots needed for three boards and their release status.
  `DATA.tsv` lists the input files.

| field of `Context` | set by | content |
|---|---|---|
| `pool` | carrier | the real cells available to the board, plus anything fitted on them |
| `rows` | composition | the drawn rows: indices, labels and seeds |
| `X` | shift | expression or counts of the drawn rows after the shift |
| `out` | head | `X`, `obs_names`, `var_names` and, if the board has them, `coords` and `celltype` |

## The four boards, step by step

| | T1, E12.5 heart, 32,285 genes | T2 heart, E12.5, 500 genes + 3D | T2 whole embryo, E7.75, 497 genes + 3D | T3 β-catenin KO, E8.75, 500 genes + 3D |
|---|---|---|---|---|
| **carrier** | Released E10.5 heart, plus two public E14.5 references: WT610 (610 nuclei, GEO GSM8394736) and HeartMat (8,889 cells). Helpers `_wt610`, `_heartmat`. | Released E10.5 heart specimen: integer molecule counts (`row_units`), 8 lineage classes (`CLASSES`), positions. | Released E7.5 and E8.0 embryos (`load_specimen`), a 30-component PCA, the stored placement design. | Wild-type E8.5 and E8.75 (`_round_counts`); E8.5 cell types by kNN on E8.75 (`_classify`); carrier pool of 7,449 E8.75 rows. |
| **composition** | 4,096 rows: 2,560 E10.5 + 819 WT610 + 717 HeartMat. The HeartMat fraction follows the rule f = 0.07 + 0.17 × ratio = 0.175. | 24,996 cells, heart-lineage share 0.884, with the heart split taken from the heart territory (`heart_territory`) and drawn spread over 40 µm voxels (`stratified_pick`). | 2,500 E7.5 + 2,500 E8.0 cells, shuffled (seed 261). | 3,725 E8.5 + 3,724 E8.75 rows (keep fraction 0.5). |
| **shift** | λ = 0.30. External rows go onto the board platform first (`_decouple`, params `t1/offsets.npz`). E10.5 rows are spread ×2 about their lineage centroid in 50-PC space (`_spread`), then scaled per gene so the file pseudobulk = 0.7 carrier + 0.3 WT610 mean. | λ = 0.2316, computed in `shift` by the cap rule (median injected mass 0.0306). Molecules move along the MOSTA rate M (params `heart/mosta_rate_M.tsv`): binomial thinning where a gene goes down, Poisson injection where it goes up. | λ = 0 (identity). | λ = 0 (identity). |
| **head** | 32,285-gene panel, log1p(CP10K) as computed, gzip. | Depth thinned to 75 %, log1p(CP10K), carrier positions + 15 µm jitter, scaled ×1.050. | Assignment of cells to the designed positions: `cell_and_position_frames` → `assign_by_distance` → `assign_with_expression_and_type` → `swap_to_match_subset_mean` (moment, then variogram features). RMS 255.65 µm; cell types written. | log1p(CP10K) at native depth. E8.75 rows keep their own position; each E8.5 row takes the position of an unused E8.75 cell of its class. |
| **file** | `R21_T1_K1_E1_dWT.2+dHM14_frule.h5ad` | `HX_R288_f75J_PMIs_CSH25.h5ad` | `EI_OVF_EC_E0_um255.h5ad` | `T3_bcat_R218_A_DKR.h5ad` |
| **score** | 77.42 | 64.14 | 72.07 | 67.69 |

On T1 the platform offsets work as an input head. They are applied inside the shift step because the shift's
per-gene target is computed over all 4,096 rows, external rows included, on the board's platform.

## How the parameters were set

The values in each `CONFIG` were chosen on internal folds made from released stages that mirror each board's time
geometry (for example E9.5 → E10.5), and scored with the official scorer. The heart's dose cap was set on fold
E8.75 → E9.5. On T3, the mix was the best worst case over simulated knockout truths. Where returned test scores
also informed a choice, the method report declares it, board by board, in section 9.2. This repository contains
the final build code and its fixed configuration. The fitted snapshots are listed in the parameter notes.

## Reproducibility

- Every random draw uses a named seed held in `CONFIG`. Where a seed was derived (for example from a hash of a design
  description), the derivation is written next to it.
- `Board.threads` fixes the BLAS threads before numpy is imported: T1 and heart 1, embryo 8, T3 unrestricted.
  T3's classifier runs under 8 threads. Thread counts can change floating-point results.
- `requirements.txt` pins the library versions used for the byte-for-byte rebuilds with the original inputs and snapshots.
