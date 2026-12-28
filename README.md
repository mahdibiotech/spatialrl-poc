[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# SpatialRL-POC

Reproducible proof of concept for spatial mapping of fetal rhombic-lip cell states, projection onto Group 3 medulloblastoma, perivascular-niche analysis and integration of a metabolomics imaging (MSI) layer.

Designed as a technical response to a spatial transcriptomics / cancer genomics engineer role in the Genomics and Development of Childhood Cancers team at Institut Curie.

## Scope and caveats

- **100% simulated data with known ground truth.** Expression profiles are synthetic (gene symbols are readability labels). This POC evaluates a method: can a known structure be recovered, with what error, and where does the workflow fail? It demonstrates no biological finding.
- The three deconvolution methods are custom implementations (NNLS; Poisson mixture by EM; Poisson-EM with a platform effect, inspired by RCTD) chosen to run without heavy dependencies. They are not substitutes for cell2location / RCTD / Tangram on real data (see docs/real_data_adapters.md).
- The Snakefile was not executed in the development environment because Snakemake was unavailable; the logic is tested through the CLI (make all, make test).

## Run

    conda env create -f environment.yml
    conda activate spatialrl
    make all
    make test

The workflow takes approximately 30 seconds for simulation, deconvolution, robustness, niche analysis, MSI integration and report generation. The repository also documents Snakemake and Docker launch options.

Outputs are written to results/, including SpatialRL-POC_onepager.pdf, figure_synthese.png, report.md and results.json.

All runs are deterministic (seed in config.yaml): two executions produce identical results.

## Documented results

Configuration: seed 42, 2 × 2,500 spots, 400 genes and 8 cell states.

| Method | Mean r | RMSE | Jensen–Shannon distance |
|---|---:|---:|---:|
| NNLS | 0.923 | 0.053 | **0.168** |
| Poisson-EM | 0.973 | 0.049 | 0.219 |
| Poisson-EM + platform effect | **0.975** | **0.038** | 0.200 |

Metrics do not identify a single universal winner: NNLS has the best Jensen–Shannon distance, partly because it produces exact zeros and the metric penalizes small spurious masses. Metric choice is therefore a real trade-off.

Additional documented observations:
- **Small reference sample size:** r = 0.95 with 3 reference cells per state and 0.99 with 200. This moderate degradation reflects well-separated simulated states; real data may be more difficult.
- **Perivascular niche:** recovered in both simulated sections (fetal RL_stem z = 5.4; G3 tumour z = 5.9), with estimated contrasts close to the simulated values.
- **MSI registration:** registration error decreased from 4.2 to 0.16 spots; ion-to-state correlation approximately doubled after registration in the documented example.

## Identified limitations

1. **Weak ligand–receptor detection:** only 1 of 4 positive pairs was detected at q < 0.05 (fetal VEGFA→KDR). The toroidal-shift null is conservative when a ligand is expressed broadly in the tumour.
2. **Inflated false positives in fetal controls:** 15% (6/40) at q < 0.05 rather than 5%. A likely cause is that neutral genes still carry cell-state structure. Potential improvements include expression-matched controls, stratified nulls, more permutations and a larger control set.
3. **Compositional niche contrasts:** enrichment of one state mechanically depresses others. Significant negative contrasts should be interpreted with compositional models on real data.
4. **MSI registration assumptions:** the ion-to-state anchor is assumed known and the transformation rigid. Tissue applications may require H&E, an adjacent section, post-MSI staining and non-rigid registration.
5. **Alternative splicing (OTX2, NCB 2024):** not addressed. Short-read spatial data limit isoform analysis; long reads are a potential direction.

## Repository structure

    src/spatialrl/  simulate · deconv · niche · coregister · geometry · report · cli
    tests/          end-to-end test (reduced configuration)
    docs/           real_data_adapters.md · plan_90_jours.md · email_candidature.md
    Snakefile · Makefile · Dockerfile · environment.yml · config.yaml

## Author

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)