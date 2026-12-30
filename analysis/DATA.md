# Data provenance and access

The code repository contains simulations, study-level summaries and figures. It excludes raw tissue images, patient-linked tables, original cell coordinates, molecular matrices and row-level window records. Figures use aggregate displays, unlabeled dots and study-labeled illustrative maps. Obtain research data from their original repositories and follow each provider's terms.

## Visium and single-cell references

| Role | Source |
|---|---|
| Initial Visium series | [GSE210616](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210616), [GSE213688](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213688), [GSE352711](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352711), [Wu et al., Nature Genetics 2021](https://doi.org/10.1038/s41588-021-00911-1) |
| Later Visium series | [GSE351843](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE351843), [GSE218951](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218951), [GSE243022](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243022), [GSE283412](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283412) |
| Example in Figure 2A | [GSM10144998](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10144998) from GSE351843. The three maps use the registered spot coordinates without the tissue image |
| Original stromal score | [GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078). The C10 score uses PTGDS, C3, CXCL9, CYP1B1 and ABI3BP. It is a continuous score in mixed Visium spots |
| Additional imaging checks | [GSE350571](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE350571), Xenium, and [GSE281488](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281488), CosMx |

The eight Visium series cover 120 sections. Six Xenium patients also appear in GSE351843 and three Wu spatial cases overlap with the discovery cohort. Do not sum platform counts to infer independent patient numbers. The later-series estimates depend substantially on GSE351843. The rows starting with `without_351843` in [the interval table](reference/median_intervals.csv) show this sensitivity.

## Protein imaging

### MIBI

Keren et al., [Cell 2018](https://doi.org/10.1016/j.cell.2018.08.039), provided the triple-negative breast cancer series. El Marrahi et al., [Nature Communications 2023](https://doi.org/10.1038/s41467-023-42878-z), curated the coordinates in NIPMAP. Use the [pinned coordinate directory](https://github.com/jhausserlab/NIPMAP/tree/e25345145dfb48c980bb295e7a5e65b3e04071a2/TMENS_analysis/data/cell_positions_data) at commit `e25345145dfb48c980bb295e7a5e65b3e04071a2`. Supply the directory containing 40 files named `patient<number>_cell_positions.csv`. The IDs range from 1 to 41, excluding 30. Do not include the similarly named non-breast examples. The illustrated image was chosen by proximity to the median filter contrast.

### IMC

Danenberg et al., [Nature Genetics 2022](https://doi.org/10.1038/s41588-022-01041-y), deposited the METABRIC imaging data in [Zenodo record 5850952](https://doi.org/10.5281/zenodo.5850952), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Use `SingleCells.csv` from `METABRICBreastCancerIMCTME.zip`. The study copy of the uncompressed table was 849,239,430 bytes. The input was filtered to 1,066,966 cells in 749 tumor images from 693 patients and converted to paired windows. This repository distributes the derived figures and aggregate summaries. See [rights and attribution](../NOTICE.md).

### Local replay

Set `MIBI_DIR` and `IMC_CSV` to the paths of the inputs above and follow the [Figure 3 commands](README.md#figure-3). A fresh extraction recreates both protein panels without the local Visium archive. No clinical follow-up data are required.

## Local inputs for the full study

The two full-study modes expect a matched `analysis/data/` directory. The accession numbers identify upstream data. Raw downloads by themselves do not supply the historical transformations, annotations or earlier eligibility flags. Exact reproduction of Figure 2 and the additional imaging checks depends on these separate derived records. The repository does not claim to regenerate those records from primary sequencing or segmentation files.

| Input within data/ | Meaning |
|---|---|
| `sections.csv`, `overlap.csv` | Section, study-specific patient key, cohort and analysis stage, with a separate overlap mapping |
| `panels.csv` | Long-form score definition, also supplied as [reference/panels.csv](reference/panels.csv) |
| `expr/<section>.rds` | A list with a reduced gene-by-spot count matrix `x` and matched location table `w`. Columns V1, V3, V4 and umi encode barcode, array row, array column and total library size |
| `visium.csv.gz` | Structural windows with compartment library sizes, structural markers, paired target counts and scores. Rebuilt with `--rebuild` |
| `prior_diagnostic.csv` | Earlier section-level eligibility and original estimates used for the matched comparison |
| `P12_position.csv`, `P12_factors.json` | Registered spot coordinates, array positions and scale factors used to draw Figure 2A |
| `imaging.csv`, `prior_imaging.csv`, `sources.csv` | Data for additional Xenium and CosMx checks. Includes 9,653 nonoverlapping 150 µm windows and their source counts |
| `mibi.csv.gz`, `imc.csv.gz`, `imc_images.csv`, `keren_example_*` | Recomputed with the protein workflow |
| `archive/` | Earlier analysis summaries used by the historical consistency tests. See [audit.R](tests/audit.R) for the fields |

The scripts write individual-level intermediate results locally. These working directories are excluded by the repository's ignore rules. Avoid attaching them to issues or releases.
