# PESG — Supplemental validation and manuscript corrections (28 December 2026)

This supplement supersedes numerical claims where the original preprints cite the older heterogeneous tables. The two original PDFs, original code and frozen CSVs remain unchanged as an archival record. This document is a corrective technical supplement, not a new peer-reviewed paper.

## Reproduction

From repository root, using Python 3.12 and the shared PROJ C library 9.6.0 (tested Linux; install PROJ using your OS package manager; e.g. Debian/Ubuntu package libproj25 if supported by your distro):

```sh
python -m pip install -r revision_2026_12_28/requirements.txt
python revision_2026_12_28/test_inverse.py
python revision_2026_12_28/PESG_Validacao_Revisada.py --out /tmp/pesg-reproduction
```

The full run is CPU-intensive (about two minutes in the test environment); the six configurations are loaded directly from the exact frozen V4 CSV, including the alternative continuity-max 4-lobed model. It does not use the original script's conditional fallback V4-4 model. A smoke test uses `--power 13`. The default produces 2^20 Sobol samples per datum, six round-trip tests per datum (100,000 each), `PESG_Comparacao_Revisada.csv`, `PESG_Inversa.csv` and environment metadata. Reproduction to floating-point tolerance, not byte equality, is appropriate across operating systems/PROJ versions. The original checksum manifest is extended, not replaced. See [CORRECOES_MANUSCRITOS.md](CORRECOES_MANUSCRITOS.md) for replacement tables and wording, in Portuguese and English.

## Protocol

- Scrambled Sobol sequence in longitude and sine of latitude, seed 831, equal area on the unit sphere. For WGS84, the same points are interpreted as authalic latitude, transformed to geodetic latitude; evaluate the two derivatives against the meridian radius M and prime-vertical radius N cos(phi), using Rq = 6371007.180918476 m for the mapped coordinates.
- Finite differences at h=1e-5 degrees, with h/2 comparison for unresolved discontinuities; discard relative derivative difference >= 0.001, nonfinite or singular results and known cuts, poles and equatorial junctions using the explicit masks in code. Goode additionally excludes a 0.05-degree band around the sinusoidal/Mollweide joins. The common mask is the intersection across all tested projections on each datum. Own-mask rows support comparison with earlier per-projection samples. The mask rejects 1,448 of 1,048,576 sphere samples jointly; WGS84 common mask rejects 57. These conditional estimates exclude seams and singularities and must not be interpreted as universal pointwise bounds.
- A and B are the projected derivatives in orthonormal east/north directions, J = det[A B], singular values a >= b > 0. Shape RMS = sqrt(mean(log(a/b)^2)); local maximal angular distortion = 2 asin(tanh(log(a/b)/2)). Area RMS raw = sqrt(mean(log(abs(J))^2)); normalized = sqrt(mean(log(abs(J)/mean(abs(J))_global)^2)). The latter removes global scalar area rescaling, and is essential for non-equal-area projections. Report signed Jacobian extrema, negative counts, sample size and angular quantiles. No selected point had negative J. Numeric residuals are not proof of exact preservation. The legacy Airy-Kavraisky column equals half the chosen log-axis-ratio RMS by construction and should not be described as an independently computed criterion without defining convention.
- Regional rows refer to the geographic band latitude <= -60 degrees, not the Antarctic continent or its land polygon. Normalization still uses the global common-mask mean. Do not substitute these values for older Antarctic-land-only statistics.
- Collignon octahedral means the exact four-lobe implementation from the original validation, not a generic claim about every Collignon configuration. PROJ IGH, eqearth, moll, laea (South Pole), collg, wintri and robin are evaluated with +R=1, other parameters at defaults. Gringorten uses the two-square D3 layout, scaled by sqrt(pi/2) to normalize native area; not the quincuncial or a custom orientation. Berghaus uses the five-lobed D3 star rotated to a south-polar centre, not an equal-area mapping. These implementations are identified explicitly; no claim that this exactly replicates earlier undocumented historical benchmark variants.
- Gringorten and Berghaus use the open source D3 equations (see THIRD_PARTY_LICENSE.txt), with vectorized bisection and polar rotation respectively. PROJ C API is called directly to eliminate dependency on unverified custom implementations.

## Inverse

Given (x,y), set s'=(x^2+y^2)/2 and alpha'=atan2(x,y). Select the lobe from its equatorial boundary angles (the warp fixes lobe boundaries). Solve alpha' = alpha + beta g'(s') sin(k(alpha-L0))/k via Newton; recover s = s' + beta g(s') cos(k(alpha-L0)). The derivative with respect to alpha is 1+beta g'(s') cos(k(alpha-L0)); for the actual beta=-0.04 and bump half-width 0.65 it stays positive. In the south, sin(phi)=s-1, longitude=alpha. In the north, solve the strictly increasing cumulative width integral I(q)=D0(1-p)(s-1) by interval search and bisection; recover 1-sin(phi)=(1-q)^(1/(1-p)) and undo the longitude contraction. Exact poles have nonunique geographic longitude; the implementation returns a convention at the apex. It rejects tested points outside the map and validates points on either side of the seams; it is not certified for all boundary representations or arbitrary ill-conditioned inputs. WGS84 inversion solves the authalic latitude equation by bisection.

Uniform random area round-trip (seed 20261228) is independent of Sobol benchmark sampling. Errors: latitude, wrapped longitude times cos(latitude) and their Euclidean angular norm (local approximation, not exact geodesic distance). Tolerance 10^-7 degrees. All twelve 100K tests passed; exact poles, seam-adjacent points and far-outside coordinates passed the regression tests. No full proof of global injectivity or GIS interoperability is implied.

## Remaining scientific limitations

The cut-length reductions still come from the earlier Natural Earth-based optimization and were not independently recomputed here; do not confuse land-cut length with total cut length. The geometrical derivation and proof require human scrutiny, especially across the equator and seam boundaries. Formal novelty, prior-art completeness, optimization bias, data provenance/pinning, GIS integration, and peer review remain open. The code tests do not establish that the model is globally best. The same sample was used for the V3/V4 comparisons, not independent tuning/validation folds; independent seeds and external replication are recommended.

## AI assistance and publication integrity

ChatGPT (OpenAI, model GPT-6.2, 28 December 2026) assisted in the computational audit, implementation of the inverse and comparison pipeline, data interpretation and drafting of this supplement. Numerical outputs were generated by execution of the supplied/frozen inputs and newly archived code, not by inventing results. The tool is not an author. The human author must independently inspect the mathematical derivation, source code, output, citation metadata and manuscript corrections before approving a public archival deposit or journal submission. This is a transparent description of assistance, not a claim that the author has already completed this verification.

Policy references (checked 2026-12-28):
- Zenodo: https://support.zenodo.org/help/en-gb/13-policies/227-what-is-your-usage-policy-for-generative-ai-for-depositors
- CNPq: https://www.gov.br/cnpq/pt-br/composicao/comissao-de-integridade/diretrizes
- CNPq Portaria 3.004, 16 November 2026: https://www.gov.br/cnpq/pt-br/acesso-a-informacao/institucional/atos-normativos/copy_of_2025/copy_of_portarias
- D3 reference: https://github.com/d3/d3-geo-projection
- PROJ reference: https://proj.org/en/stable/operations/projections/index.html

Original code MIT; adapted portions retain upstream notice; original manuscript text, figures and this supplement CC BY 4.0, subject to third-party rights.
