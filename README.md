## Pipeline scripts

### Parent and supporting scripts

- **`z_00_parent_pipe_runner.sh`** - Controls the execution pipeline by looping through each filtering stage.
    1. From `z_00_pipeline_config.sh`, read selected thresholds to determine whether to skip the stage, evaluate candidate thresholds or apply selected thresholds. An empty selected threshold confers that the analysis should go up to, and not beyond, that step.
    2. Create a list of jobs representing every combination of incoming BCFs and thresholds.
    3. Identify existing BCFs for reuse and, where necessary, prepares shared statistics.
    4. Run missing jobs in parallel using the corresponding child filtering script. Each child uses `z_00_pipeline_functions.sh` for shared operations such as writing, indexing and validating BCFs.
    5. Once all jobs finish successfully, run the corresponding summary script if a new summary is required. Report any errors to parent log.
    6. If evaluating candidates, stops for manual threshold selection. Otherwise, passes the resulting BCFs into the next stage and repeats the loop. In this way, any holes in desired BCF file filtering thresholds are filled and are brought up to the correc stage.
    7. Once all filtering stages are completed or skipped, runs final validation.

- **`z_00_pipeline_config.sh`**
    -  Stores user-defined settings, including file paths, selected thresholds, candidate ranges, parallel job limits, and statistical parameters.

- **`z_00_pipeline_functions.sh`**
    -  Contains reusable functions for BCF generation, indexing, validation, statistical calculations, threshold recommendations, and summary formatting.

### Filtering scripts

- **`z_01_biallelic.sh`**
    -  Retains only biallelic SNPs.
- **`z_02_gq.sh`**
    -  Masks genotypes below a minimum genotype quality.
- **`z_03_minimum_depth.sh`**
    -  Masks genotypes below a minimum sequencing depth.
- **`z_04_individual_missingness.sh`**
    -  Removes individuals exceeding a maximum missingness threshold.
- **`z_05_site_missingness.sh`**
    -  Removes SNPs exceeding a maximum missingness threshold.
- **`z_06_maf.sh`** (WIP)
    -  Removes SNPs below a minimum minor allele frequency.
- **`z_07_maximum_mean_depth.sh`** (WIP)
    -  Removes SNPs exceeding a maximum mean sequencing depth.

### Summary scripts

- **`z_01_biallelic_summary.sh`**
    -  Establishes baseline dataset statistics before and after biallelic filtering.
- **`z_02_gq_summary.sh`**
    -  Summarizes genotype quality, genotype loss, and elbow-based threshold recommendations.
- **`z_03_minimum_depth_summary.sh`**
    -  Summarizes genotype depth, genotype loss, and threshold recommendations based on elbow detection and theoretical allelic dropout.
- **`z_04_individual_missingness_summary.sh`**
    -  Summarizes individual missingness and retention, with threshold recommendations based on MAD and largest-gap detection.
- **`z_05_site_missingness_summary.sh`**
    -  Summarizes SNP retention, genotype retention, matrix completeness, and individual missingness changes, with an elbow-based threshold recommendation.
- **`z_06_maf_summary.sh`** (WIP)
    -  Summarizes allele frequency distributions and genetic information lost across MAF thresholds.
- **`z_07_maximum_mean_depth_summary.sh`** (WIP)
    -  Summarizes mean site-depth distributions and recommends thresholds using percentiles, raw MAD, and log-transformed MAD.

### Final validation

- **`z_08_final_validation.sh`** (WIP)
    -  Validates and compares final datasets, reporting their overall genetic composition, completeness, and retention statistics.

## Output directories

| Directory | Contents |
|---|---|
| `bcf/` | Filtered BCFs and CSI indexes from each stage. |
| `statistics/` | Detailed per-site, per-individual, and per-genotype statistics. |
| `summaries/` | Human-readable summaries and candidate comparison tables. |
| `validation/` | Final dataset validation and comparison results. |
| `tmp/` | Temporary files, intermediate calculations, and failed-job logs. |

