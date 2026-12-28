# Reproduction audit — 28 December 2026

## Original input and output

The author-supplied `PESG_Validacao_1M.py` and `PESG_Validacao_1M.csv` are archived unchanged. In a separate working directory with the original `PESG4_Comparacao.csv`, the script ran successfully in 18.58 s (Python 3.12.16; NumPy 2.3.5; pandas 2.2.3; SciPy 1.17.0). All 15 output rows and 12 columns reproduced byte-for-byte, with output SHA-256 `33d83be7872dd0314efc8f79d13dbe13d8b641dbbf2ffbfabd88f294b12216ad`.

## Numerical agreement with manuscripts

| Model | Datum | Requested N | Valid N | Area RMS | Shape RMS | Angular P95 |
|---|---|---:|---:|---:|---:|---:|
| V3-6 | Unit sphere | 1048576 | 1048568 | 7.133308664e-08 | 0.5268500005 | 50.97452917° |
| V4-6 | Unit sphere | 1048576 | 1048571 | 5.655696818e-08 | 0.5393224749 | 52.59325289° |
| V4-4 | Unit sphere | 1048576 | 1048571 | 4.002509737e-08 | 0.5969001877 | 59.90730743° |
| V3-6 | WGS84 | 131072 | 131049 | 2.101491257e-08 | 0.5259435176 | 50.94928665° |
| V4-6 | WGS84 | 131072 | 131048 | 1.691881329e-08 | 0.5383801852 | 52.5821992° |
| V4-4 | WGS84 | 131072 | 131049 | 1.418611911e-08 | 0.5961403097 | 59.89393452° |

The manuscript primary PESG values agree to their stated precision. The 1M sample is generated prior to exclusions near seams/poles/equator. Jacobian numerically approximated via finite differences, not itself a proof of exact equality.

## Scope and remaining gaps

- The script confirms the forward mapping and numerical differential metrics. Its opening docstring mentions a round-trip inverse test, but no inverse function or such test is implemented in this file. The manuscript's 100,000-point inverse verification requires the separate implementation/test referenced as `src/pesg.py`, which is not included here.
- The script does not independently recompute Antarctic-only metrics, seam/land intersection lengths, Gringorten, Berghaus, Winkel Tripel or Robinson. Earlier frozen comparisons are distinct experiments. The Portuguese manuscript explicitly identifies some benchmark values as coming from the earlier CSVs rather than the 1M run.
- Some benchmark figures for Equal Earth, Mollweide and Lambert South are based on earlier frozen tables, not the 1M run (for example Mollweide area RMS is 3.909304619e-07 in the 1M run vs 2.60e-08 in the manuscript table). For a strict standardized 1M comparison, label sample size and use the corresponding regenerated values throughout. In particular Berghaus has not been retested at 1M in this script. No broad claim that PESG has the lowest shape RMS is supported: Goode's shape RMS is 0.4934331053, below V3-6's 0.5268500005.
- WGS84 tests use 131072 samples and geodetic latitude generated from uniform sphere-sampling before authalic conversion; this is not a 1M ellipsoidal uniform-area test.
- From frozen cut lengths, cut reduction is 22.7554% (22.76% rounded); the 1M shape RMS increase is 2.3674% (2.37% rounded). These agree substantively with the manuscript's approximate 22.75% and 2.36%.
- Original manuscripts preserved unchanged. This audit is a computational reproduction of the supplied script, not a peer review or independent verification of novelty, proof, all benchmarks, land cuts, inverse test or GIS interoperability.

## Follow-up validation (28 December 2026)

The gaps above describe the original script, not the later supplement. See [corrigendum](revision_2026_12_28/CORRECOES_MANUSCRITOS.md) and [reproducibility protocol](revision_2026_12_28/README.md). The inverse, uniform-area WGS84 1M test, common-mask historical comparisons and separate south-of-60° geographic-band analyses were executed. Land-cut lengths and Antarctic-land metrics have not been independently recomputed; formal mathematical proof and independent scientific review remain pending. The original audit is retained as a historical record.
