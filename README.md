# Canine behavior and fecal multi-omics

Analysis of gut microbial composition, fecal metabolic profiles and behavioral scores in young German Shepherds. A second analysis uses a published feeding study to examine changes within dogs. The behavioral models hold out entire litters.

| Analysis | Scripts |
|---|---|
| Read import, denoising, classification and genus counts | preprocessing_records/ |
| Technical QC and annotation screening | core/01_inputs.R, recheck.py |
| Behavioral associations and metabolic sets | core/02_models.R, sensitivity/robust.R |
| RV, PERMANOVA, dispersion and rank correlations | core/03_joint.R |
| Dietary study and within-dog changes | core/04_external.R, models/external.py |
| Rank models, sulfur-related sets and prediction | models/association.py, models/prediction.py |
| Cross-litter analyses, chemical classes and feeding periods | core/ecology.R, core/prepare_ecology.R |
| Interrater agreement | agreement.R |
| Figures and supplementary tables | figures.R, workbook.R, collect.py |

After preparing the inputs below, run from the repository root.

    python -m pip install -r models/requirements.txt
    python verify_inputs.py
    python run.py
    python collect.py


## Reproduction

The statistical pipeline starts from the genus count table and the original laboratory exports. The source matrices are provided separately.

1. Start with a clean checkout. Use R 4.5.2 with readxl 1.5.0, vegan 2.7-8, permute 0.10-1, writexl 2.0.1 and ggplot2. Use the UTF-8 locale, Python 3.12 and packages in models/requirements.txt. The reference run was on Windows. Randomization, numerical tolerances and ties can vary across installations.
2. Place ALL_sample_data.xlsx, A_vs_B_info.xlsx, dogs20.tsv, behavior_metadata.tsv and genus_counts.tsv under core/input. Place msystems.00452-24-s0004.xlsx and msystems.00452-24-s0006.xlsx under core/external. For the latter two only, python core/external/fetch.py can retrieve the public source files from PMC and verify checksums. These are Tables S3 and S5 of Bhosle et al. (https://doi.org/10.1128/msystems.00452-24). The text files in preprocessing_records document earlier 16S workflow settings. They do not run during reanalysis.
3. Run python verify_inputs.py to compare the source files with inputs.sha256. Run python run.py then python collect.py. Set the RSCRIPT environment variable if Rscript is outside PATH. Use a new working directory for each rerun. The output is in result/tables and result/Figures. The code produces individual tab-separated worksheets, PDFs and PNGs. The workbook exporter uses writexl and produces the same analytical worksheets with a simpler layout.
4. To reproduce the plots alone, place Supplementary_tables.xlsx in an empty folder, then run Rscript --vanilla figures.R path_to_folder. The data directory argument may instead point to exported TSVs if the workbook is absent.
5. To include the two agreement worksheets, provide a private ratings.csv before running collect.py. The header is dog,object_r1,object_r2,sound_r1,sound_r2. Use integer scores from 0 to 5. Use the same rater for both r1 columns. Run Rscript --vanilla agreement.R ratings.csv Supplementary_tables.xlsx. The script tests the averages against S02_dogs and stops on disagreement. It reports quadratic-weighted Cohen's kappa for each test among all 20 puppies and in the 19 paired dogs separately. Without ratings.csv the pipeline exports 54 data worksheets. With ratings it exports 56. Both versions include an index and definitions.

## Upstream 16S processing

For optional upstream processing, set PROJECT to a fresh project directory with the QIIME 2 2026.10 environment under conda_envs/qiime2-2026.10, logs and work directories, and a paired Phred33 manifest under manifests. Classifier training requires the SILVA 138.2 DNA and taxonomy artifacts specified in script 25. Use import_reads.sh, task 1 only of script 05, script 25, task 1 only of script 27, and export_genera.sh. For both Slurm arrays override the range using --array=1. Other tasks in the historical records concern public cohorts outside this analysis. The feeding study uses published tables directly. File hashes refer to the original exports.

## Scope

QC_screen contains exclusion indicators for all 600 source rows. A shared vector across 20 dogs and three pooled controls excludes the entire group. The remaining rules concern detection, pooled variation, label ambiguity, repeated identifiers, precursor masses and formulas. The screening decision was made post hoc. It does not resolve chemical identity.

core/checks.tsv freezes name and formula checks for the 178 records eligible for database lookup. This is the input for the offline reanalysis. To recheck it independently after generating the cache, provide KEGG COMPOUND flat records for the cid column to python recheck.py file1.txt file2.txt, etc. The script tokenizes formulas, compares normalized names with the list of synonyms, and treats missing records as failures. The reference check returned 177 records and accepted 120 before detection, QC and duplicate-vector exclusions. A False value in QC_screen.matched also covers unqueried rows. No KEGG database dump is included.

Association models use 107 profiles. In prediction the same annotation and QC criteria apply, while duplicate checks, detection, scaling and imputation use training data. A fold may thus differ from the full-cohort profile list. External_screen.column is one-based within the 818 metabolic columns of Table S5, sheet 2, after its three identifier columns. The external analysis uses only profile-level statistics.

In the main tables, q is the BH-adjusted probability within a specified family. The exhaustive test, a Monte Carlo test, the rank test and the maximum-statistic procedure have different columns. Strict denotes the retained metabolic matrix. Positive CV_litters.change indicates larger RMSE with both assays than with age and sex alone. Additional intermediate diagnostics in result/exact are separate from the published worksheets.


## Cross-litter comparisons and repeated observations

For the ecological analyses alone, from the root run the following commands using R with readxl and a UTF-8 locale.

    python verify_inputs.py
    cd core
    Rscript --vanilla ecology.R ../new_results

Use a fresh output path. The last line should be ECOLOGY_COMPLETE. The script checks both published source-table structures, the 71-genus and 107-feature puppy matrix, both reference RV estimates, panel sizes and the number of class tests. The six Ecology tables and the R session log are generated in the output directory. The code resets the seed for the initial within-litter permutations in prepare_ecology.R. Do not reorder the analysis blocks. The full workflow in collect.py includes the new analyses.

All figures can be regenerated separately by placing the final Supplementary_tables.xlsx in an empty directory and using figures.R as above. Figure 4 shows profile concordance. The association plot is Figure 5 and prediction is Figure S3. Intervals in Figure 4 are central permutation ranges. Only the unrestricted residual matrices use standard RV. The cross-litter and restricted period comparisons use masked cosine similarity. Subsets overlap, and tests were designed after viewing earlier results. The class tests use the original sample centering, while omission tests recompute preprocessing without the omitted class.
