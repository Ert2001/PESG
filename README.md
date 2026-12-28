# PESG — Generalized South Polar Star Projection

Research code and frozen comparison data for the PESG family, with emphasis on the asymmetric six-lobed PESG V3-6 and PESG V4-6 projections.

## Manuscripts (preprints)

- [English manuscript](PESG_Manuscript_EN.pdf)
- [Portuguese manuscript](PESG_Artigo_Cientifico.pdf)

Author: Ernesto León. These are the original manuscript files supplied by the author, dated December 2026. Preprints have not been peer reviewed; reported analytical and numerical claims remain subject to independent validation.

## Frozen comparison data

- `PESG2_Comparacao_Metricas.csv` — V2 comparison metrics.
- `PESG3_Comparacao.csv` — V3 comparison metrics.
- `PESG4_Comparacao.csv` — V4 comparison metrics.

Verify the original data and manuscripts using:

```sh
sha256sum -c SHA256SUMS.txt
```

## Reproduction of PESG V3 and V4

Use Python 3 and retain the original CSVs. Run in a separate working copy to preserve frozen CSVs.

```sh
python -m pip install -r requirements.txt
python PESG3_Experimento.py
python PESG4_Experimento.py
```

The scripts download Natural Earth 1:50m GeoJSON if absent. Package versions and upstream data revision are not pinned. Full optimization may take substantial time. V4 requires the V3 comparison CSV. The --render-only option requires cached intermediate CSVs. Reproduction has not been independently validated. The V2 experiment source is not currently included; its frozen comparison table is preserved.


**Reproducibility scope:** the frozen V3/V4 comparison tables contain six-lobed experiment rows with 131,072 sampled points. The manuscripts report a separate 1,048,576-point validation and slightly different numerical estimates. These tables are the original frozen comparison outputs, not the complete raw evidence of that later validation. The latter's exact configuration, scripts and results should be archived separately when available.

## Licensing and citation

Original Python code: MIT. Original text and figures: CC BY 4.0. Third-party data retain their original terms. See CITATION.cff for citation metadata. No DOI is claimed until a deposit is published and verified.
