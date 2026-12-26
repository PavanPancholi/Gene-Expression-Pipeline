# Gene Expression Pipeline

A Python script that analyses how a high-fat diet changes gene expression in the brown fat of
mice. It covers data cleaning, normalisation, PCA, differential expression and visualisation.

## Data

[GDS6000](https://www.ncbi.nlm.nih.gov/sites/GDSbrowser?acc=GDS6000) from NCBI GEO (series
GSE64718), included in this repository as `GDS6000_full.soft`.

- 33 samples of interscapular brown adipose tissue: 18 normal diet, 15 high-fat diet
- Time points at 0, 2, 4, 8, 20 and 24 weeks
- 45,281 microarray probes

## Run it

```bash
pip install -r requirements.txt
python pipeline.py
```

It takes a few seconds and writes three figures to `figures/`.

## Steps

1. **Load and clean:** read the SOFT file and drop probes with missing values.
2. **Metadata:** read the diet and week of each sample from the file header.
3. **Normalise:** apply log2 if the values are not on a log scale already (these are), then
   calculate a z-score per probe.
4. **PCA** on the z-scores.
5. **Differential expression:** log2 fold change and Welch's t-test, high-fat against normal.
6. **Volcano plot** and **heatmap** of the top 50 probes.

## Results

### Time shapes expression more than diet

![PCA plot](figures/pca_plot.png)

The first component (15.6% of the variance) separates the six week-24 samples from all others,
whichever diet the mice had. Diet does not separate the samples clearly on the first two components.

### Some genes respond to diet

![Volcano plot](figures/volcano_plot.png)

126 probes pass p < 0.05 with an absolute log2 fold change above 0.5: 84 higher and 42 lower on
the high-fat diet. The probe with the smallest p-value is *Epdr1*, which is about twice as high on
the high-fat diet.

![Heatmap of the top 50 probes](figures/heatmap_top50.png)

## Limits

- The p-values are not corrected for testing 45,281 probes, so some of the 126 are likely to be
  false positives.
- The test compares diets across all weeks together and does not adjust for time.
- Several probes can measure the same gene, so a gene can appear more than once.

My follow-up project, [BioInsight](https://github.com/PavanPancholi/bioinsight), corrects for
multiple testing and adds machine learning, an API and a dashboard.

## Author

Pavan Pancholi, Bioinformatics & Computational Biology, UMBC
