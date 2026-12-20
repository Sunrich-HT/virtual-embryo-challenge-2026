<h1 align="center">
    <picture><img src="./assets/logo.png" width="400" alt="VE-CarrierShift" /></picture><br/>
    <sub><sub>VE-CarrierShift：Real Cells from Neighbouring Stages, Recomposed and Shifted</sub></sub>
</h1>

<p align="center">
  <a href="https://virtualembryo.ai"><img src="https://img.shields.io/badge/Virtual%20Embryo%20Challenge-2026-5B3FA0.svg?style=for-the-badge"></a>
  <a href="https://virtualembryo.ai/challenge/leaderboard"><img src="https://img.shields.io/badge/Human%20Team%203rd%20Prize-213.22-2F6DB5.svg?style=for-the-badge" alt="Human Team 3rd Prize, 213.22"></a>
  <picture><img src="https://img.shields.io/badge/rebuild-byte--identical-2E8B57.svg?style=for-the-badge" alt="Rebuild byte-identical"></picture>
  <picture><img src="https://img.shields.io/badge/python-3.12-3776AB.svg?style=for-the-badge&amp;logo=python&amp;logoColor=white" alt="Python 3.12"></picture>
</p>

Repository for **VE-CarrierShift**, the method of Team Eternal Existence in the Virtual Embryo Challenge 2026. Every
predicted cell starts from a real measured cell of a released stage near the target. The model decides which cells to
take and how many, and shifts their expression along a measured developmental direction only when the target lies
beyond the last released stage. It then writes them in the board's format. The same four steps answer all four
boards, and no neural network is trained.

<p align="center">
  <img src="./assets/overview.gif" width="100%" height="auto" />
</p>

## Setup
```bash
python3.12 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

## Data
Obtain the competition inputs through the [official data page](https://virtualembryo.ai/challenge/data) under the
[data-use terms](https://virtualembryo.ai/challenge/terms). Follow [docs/DATA.md](docs/DATA.md) for the input layout.
`DATA.tsv` lists the required files, sizes, SHA-256 hashes and sources.

## Rebuilding the submissions
T2 embryo also requires the original placement snapshot. See [params/README.md](params/README.md) for the input paths and provenance.

```bash
python -B rebuild.py --board t3     --data-root DATA --out out/t3 --check-data
python -B rebuild.py --board heart  --data-root DATA --out out/heart
python -B rebuild.py --board embryo --data-root DATA --out out/embryo
python -B rebuild.py --board t1     --data-root DATA --out out/t1
```
Each run writes the board file and `REBUILD.json`, the log of the four steps. It prints `IDENTICAL <board>: <sha256>`
when the file is byte-identical to the submitted one. `--check-data` first verifies the complete input manifest.

## File Structure
- `rebuild.py` entry point: rebuild one board and compare it with the submitted file
- `ve_carriershift/pipeline.py` the four steps shared by every board (`carrier → composition → shift → head`)
- `ve_carriershift/ops.py` shared operations: gene panel, log1p(CP10K), writing a board file
- `ve_carriershift/boards/` one module per board: `t1.py`, `heart.py`, `embryo.py`, `t3.py`. Each opens with its
  four steps in plain words and holds every constant in `CONFIG`.
- `params/` the stored T1 and T2 heart parameter files and the provenance of all three parameter snapshots
- `docs/` [ARCHITECTURE.md](docs/ARCHITECTURE.md) gives the model and each board step by step;
  [DATA.md](docs/DATA.md) gives the data layout and sources
- `assets/` figures

## Method
```math
\hat{P}_{t^*} \;=\; H_{\phi}\left( S_{\lambda, M}\left( \sum_{s,c} w_{s,c}\, \hat{E}_{s,c} \right) \right)
```

| step | what it does |
|---|---|
| **carrier** $`\hat{E}_{s,c}`$ | Real measured cells of the released stages next to the target, with their counts, types and positions. |
| **composition** $`w_{s,c}`$ | Which cells, and how many: a seeded draw over stages and cell classes. |
| **shift** $`S_{\lambda,M}`$ | Moves expression along a per-gene direction $`M`$ by one dose $`\lambda`$; $`\lambda = 0`$ is the identity. |
| **head** $`H_{\phi}`$ | The board's observation model: sequencing depth, normalisation, gene panel, 3D positions. |

The dose depends on where the target lies. It is $`\lambda = 0`$ when released stages bracket the target, and
$`\lambda > 0`$ when the target lies beyond the last one. The figure below and [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) give each board's
values and techniques.

<p align="center">
  <img src="./assets/architecture.png" width="100%" height="auto" />
</p>

## Results

| board | target | $`\lambda`$ | score |
|---|---|:---:|:---:|
| T1 | E12.5 heart, whole transcriptome | 0.30 | 77.42 |
| T2 heart | E12.5 heart, 500 genes + 3D | 0.23 | 64.14 |
| T2 embryo | E7.75 whole embryo, 497 genes + 3D | 0 | 72.07 |
| T3 | β-catenin knockout, E8.75 | 0 | 67.69 |

Team Eternal Existence received **Human Team 3rd Prize** with an [official total of 213.22](https://virtualembryo.ai/challenge/leaderboard),
computed as T1 + mean(T2 heart, T2 embryo) + T3. All four files were rebuilt byte for byte on 10 December 2026
with the original inputs and parameter snapshots.

## Acknowledgement
- Competition data and board panels: [Virtual Embryo Challenge 2026](https://virtualembryo.ai/challenge). We thank
  Dr. Qingquan Zhang, Dr. Neil Chi and the UC San Diego data-generating team.
- Wild-type E14.5 heart (WT610): [GSM8394736](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8394736),
  series [GSE272154](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272154)
- HeartMat atlas: [CELLxGENE dataset](https://datasets.cellxgene.cziscience.com/287a43aa-a1bd-41bd-925e-0ac43fdb1228.h5ad),
  series [GSE150817](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150817)
- MOSTA Stereo-seq atlas (heart rate vector): [Chen et al., *Cell* 2022](https://doi.org/10.1016/j.cell.2022.04.003),
  [MOSTA database](https://db.cngb.org/stomics/mosta/)

## References

The organizers provide [citation guidance](https://virtualembryo.ai/challenge/publish) for the challenge, its scientific motivation, and its dataset.

1. Ding J, Lu Y, Zhang Q, et al. [The Virtual Embryo Challenge: Generative Modeling of Embryogenesis Across Space, Scale and Time](https://virtualembryo.ai/challenge). NeurIPS 2026 Competition Track (2026).
2. Cao N, Lu Y, Qiu X. [Towards predictive virtual embryos with genomics and AI](https://doi.org/10.1038/s41592-026-03055-4). *Nature Methods* 23, 1666–1670 (2026).
3. Zhang Q, Lu Y, Zhou H, et al. [4D Spatiotemporal Multiomic Analyses Reveal Morphogenetic Mechanisms Forming the Early Mammalian Heart](https://doi.org/10.64898/2026.12.10.773117). *bioRxiv* (2026).
