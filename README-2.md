# Null models and false spatial enrichment: a simulation study

A small simulation showing how the choice of null model can create false "enrichment" in spatial neighborhood tests, and how an imperfect adjustment can fail.

**Status:** an educational demonstration with simulated tissue. It is not peer reviewed, it does not analyze real tissue, and it has not been compared systematically with earlier work, so it is not claimed as a new method.

This repository also holds a second, preliminary project that applies the same idea to a public human skin dataset (see Project 2 below).

## The question

Neighborhood enrichment tests ask whether one cell type sits next to another more often than chance predicts. The answer depends on the null model. If two cell types both prefer the same structure (for example, the area near a blood vessel) but never interact, a global shuffle of cell labels can still report enrichment.

## What the simulation does

- 3,000 cells are placed at random in a unit square, with five random "vessels".
- Cell types A and B each depend only on distance to the nearest vessel. They do not interact.
- The statistic is the fraction of the six nearest neighbors of A cells that are B.
- Two nulls are compared: a global label shuffle, and a shuffle within 10 bands of vessel distance (covariate-aware).
- A separate condition adds a true attraction, to check that the fair test can still detect it.
- Noise is added to the vessel distance to mimic an imperfect stand-in for the hidden structure.
- 100 tissues per condition, 99 permutations per test, seeds 0 to 99.

## Results

| Test | No true interaction | True attraction built in |
| --- | --- | --- |
| Global shuffle | enrichment called in 100 of 100 tissues | enrichment called in 100 of 100 tissues |
| Covariate-aware shuffle, exact covariate | 7 of 100 | 93 of 100 |

False positives of the covariate-aware shuffle (no interaction), by strength of the shared preference and error in the stand-in:

| Shared preference | Noise 0 | Noise 0.02 | Noise 0.05 |
| --- | --- | --- | --- |
| 0.05 | 0% | 2% | 3% |
| 0.10 | 5% | 7% | 20% |
| 0.20 | 7% | 21% | 57% |
| 0.30 | 7% | 27% | 94% |

The more strongly two cell types share a preference, the less error the adjustment can tolerate.

## Use the function on your own data

`null_check.py` contains one function, `null_check`, that compares a global shuffle with a covariate-aware shuffle.

```python
from null_check import null_check
result = null_check(xy, labels, a="mast", b="fibroblast", covariate=vessel_distance)
print(result)
```

It needs numpy and scipy. It reports the observed neighbor fraction, the mean expected fraction under each null, the ratio, and a permutation p-value. It does not test interaction, and the covariate must be a good stand-in for the hidden structure.

## Limitations

- Artificial tissue: uniform density, one hidden structure, one exponential preference.
- One neighbor definition (six nearest cells) and one statistic.
- Noise values are in simulation units and do not transfer to real data.
- Only a covariate-aware shuffle was tested as a remedy.

## Project 2: do mast cells sit near vessel cells in healthy human skin? (preliminary)

**Status:** a first analysis, not peer reviewed, one public dataset, healthy skin only. It says nothing about any condition or treatment and is not medical advice.

**Data.** Restrepo et al., *Nature Genetics* 2026 (https://doi.org/10.1038/s41588-026-02552-8). Processed data from Zenodo (https://doi.org/10.5281/zenodo.16795569), file `merfish.integrated_annotated.h5ad`: 1,201,886 cells, 562 genes, 22 donors, 15 body sites. This project is not affiliated with the authors. Cells labeled `Doublet` or `Unknown` are excluded everywhere.

**Question.** Do mast cells sit closer to cells labeled `VEC` (read here as vascular endothelial cells; not yet checked against the paper's supplementary annotation) than random cells from the same tissue layer do? This was chosen as a first test of the method. The original nerve question (cells labeled `Schwann`) is still to do.

**Why the dermis only.** In the pilot sample (donor D084), 270 of 302 mast cells were in the dermis, 31 in the subcutis and 1 in the epidermis, while the dermis held only about 63% of the cells. Comparing mast cells with random cells from the whole sample would partly measure "dermis versus epidermis". This is the same trap as Project 1, so every random comparison is drawn from the dermis.

**Method.**
1. For each tissue sample with at least 30 dermal mast cells, at least 30 `VEC` cells, and a background at least three times the number of mast cells, find each mast cell's distance to the nearest `VEC` cell and take the median.
2. Draw the same number of random dermal cells (not mast, not `VEC`) 1,000 times and take each median.
3. The ratio is the observed median divided by the median of the random medians. Below 1 means closer than random. A two-sided permutation p-value is computed per sample (the smallest possible is about 0.002).
4. Because samples from one donor are not independent, each donor gets the median of its samples' ratios, and a sign test counts donors on each side of 1.
5. Control: the same procedure for macrophages (`Mac`), with 300 random draws per sample.

**Results (as run).**

| Measure | Result |
| --- | --- |
| Samples eligible | 78 |
| Samples with mast cells closer than random | 59 of 78 |
| Samples with p below 0.05 | 34 of 78 (about 4 expected by chance) |
| Donors with median ratio below 1 | 19 of 22 (sign test p = 0.00086) |
| Typical donor ratio | about 0.7 to 0.9, so roughly 10 to 30% closer |
| Donors that do not follow the pattern | D048 (1.03), D151 (1.03), D134 (1.15) |
| Macrophages, donors with ratio below 1 | 16 of 22 |
| Donors where mast cells are closer than macrophages | 17 of 22 (sign test p about 0.017) |

The pilot sample alone (D084 abdomen, 270 dermal mast cells): median distance 94.5 against a random median of 107.0, one-sided p = 0.028. It is a lead and is not counted as a result on its own.

**What this shows, and what it does not.**
- Shows, preliminarily: in this dataset, mast cells are modestly closer to `VEC` cells than random dermal cells are in most donors, and by more than macrophages are.
- Does not show: that mast cells and vessels interact, or anything about disease. It is an association in healthy skin.

**Limitations.**
- The random comparison is limited to the dermis, but the dermis has layers, and mast cells and vessels may both prefer the upper dermis. The null does not remove that effect.
- Cell segmentation can blur neighboring cells, which could make cells look closer than they are.
- Only one control cell type so far. Donors differ, sample counts per donor are unequal (1 to 12), and the sign test ignores effect size.
- Coordinates are assumed to be in microns and `VEC` is assumed to mean vascular endothelial cells. Both need checking against the paper.

**Next.** A depth-matched null, more control cell types, a mixed-effects model with donor as a random effect, and the `Schwann` (nerve-associated) question.

**To reproduce.** Open `mast_cell_vessel_distance.ipynb` in Google Colab and choose Runtime, then Run all. The download is 3.28 GB and takes 10 to 20 minutes. The notebook reads the file with `h5py`; installing `anndata` upgraded pandas and crashed the free Colab session for us, so it is not used.

## Files

- `null_check.py`: the reusable function that compares a global label shuffle with a shuffle within covariate bands
- `test_null_check.py`: a short test that runs the function on a simulated tissue
- `mast_cell_vessel_distance.ipynb`: the Project 2 analysis, runnable top to bottom in Colab
- `MERFISH_DATA_COLLECTION.ipynb`: an earlier data collection notebook for Project 2

## Related work

- Andersson and Nystrom, An Analytical Neighborhood Enrichment Score for Spatial Omics, arXiv:2506.18692
- A robust, scalable K-statistic for quantifying immune cell clustering in spatial proteomics data, arXiv:2412.08498
- Coordinates Alone: A Geometry-Only Null Model for Spatial Transcriptomics Benchmarks (NeurIPS 2026 listing)
