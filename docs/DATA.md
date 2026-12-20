# Data

No data are stored in this repository. `rebuild.py --data-root DIR` expects `DIR` to be laid out as below.
`DATA.tsv` lists every file with its size and SHA-256; `rebuild.py --check-data` verifies them before a build.

```
DIR/
  released/                      data released by the Virtual Embryo Challenge 2026
    T1/E10.5_RNA.h5ad            T1 heart, E10.5 (validation stage)          -> carrier of T1
    T2/E7.5.h5ad                 whole embryo, E7.5 (validation)             -> carrier of the embryo board
    T2/E8.0.h5ad                 whole embryo, E8.0 (training)               -> carrier of the embryo board
    T2/E8.5.h5ad                 wild-type E8.5 (validation)                 -> carrier of T3
    T2/E8.75.h5ad                wild-type E8.75 (training)                  -> carrier of T3
    T2/E10.5.h5ad                heart specimen, E10.5 (validation)          -> carrier of the heart board
  panels/                        board gene panels published by the Challenge
    T1__test.genes.txt           32,285 genes
    T2__heart__test_extrap.genes.txt   500 genes
    T2__embryo__val_interp.genes.txt   498 genes (497 written)
  public/                        public references measured later than the T1 target (E14.5)
    GSM8394736_Wildtype_raw_feature_bc_matrix.h5      GEO GSM8394736 (GSE272154), wild-type E14.5 heart, 10x Multiome
    GSM8394736_Wildtype_per_barcode_metrics.csv.gz    the same sample's cell calls
    heartmat_287a43aa_a1bd_41bd_925e_0ac43fdb1228.h5ad   HeartMat atlas, CELLxGENE dataset 287a43aa-a1bd-41bd-925e-0ac43fdb1228
```

Where each part comes from:

- `released/` and `panels/` are files from the Challenge's own data release, renamed only by folder. The T2 board
  panel for T3 is the gene list of `E8.75.h5ad` itself.
- The two GEO files are downloaded unchanged:
  `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8394nnn/GSM8394736/suppl/<file name>`.
- The HeartMat object is the CELLxGENE download of dataset `287a43aa-a1bd-41bd-925e-0ac43fdb1228`; only its E14.5
  cells are used.

Final test targets are withheld and are not used as inputs. The validation files listed above were made available
for final-round development after the official P3 opt-in. Obtain the competition data through the
[official data page](https://virtualembryo.ai/challenge/data). Any input directory works if the relative paths
and checksums match.
