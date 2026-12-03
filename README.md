# Null models and false spatial enrichment: a simulation study

A small simulation showing how the choice of null model can create false "enrichment" in spatial neighborhood tests, and how an imperfect adjustment can fail.

**Status:** an educational demonstration with simulated tissue. It is not peer reviewed, it does not analyze real tissue, and it has not been compared systematically with earlier work, so it is not claimed as a new method.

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

## Files

- `null_check.py`: the reusable function that compares a global label shuffle with a shuffle within covariate bands
- `test_null_check.py`: a short test that runs the function on a simulated tissue
- `MERFISH_DATA_COLLECTION.ipynb`: notebook for the separate mast cell skin project (in progress, no results yet)

## Related work

- Andersson and Nystrom, An Analytical Neighborhood Enrichment Score for Spatial Omics, arXiv:2506.18692
- A robust, scalable K-statistic for quantifying immune cell clustering in spatial proteomics data, arXiv:2412.08498
- Coordinates Alone: A Geometry-Only Null Model for Spatial Transcriptomics Benchmarks (NeurIPS 2026 listing)
