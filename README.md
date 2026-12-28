# PESG

## Reproduction of PESG V3 and V4

Use Python 3 and place the original PESG2_Comparacao_Metricas.csv in the repository root. Run in a separate working copy to preserve frozen CSVs.

```sh
python -m pip install -r requirements.txt
python PESG3_Experimento.py
python PESG4_Experimento.py
```

The scripts download Natural Earth 1:50m GeoJSON if absent. Package versions and upstream data revision are not pinned. Full optimization may take substantial time. V4 requires the V3 comparison CSV. The --render-only option requires cached intermediate CSVs. Reproduction has not been independently validated.

Original Python code: MIT. Original text and figures: CC BY 4.0. Third-party data retain their original terms. Preliminary research; no DOI or peer review claimed.
