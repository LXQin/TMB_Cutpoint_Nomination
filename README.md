# TMB_Cutpoint_Nomination

Nominate a outpoint for tumor mutational burden based on study replicability


## File Structure

Processing scripts:

  -`run-all-results.R` - Runs all the following source scripts (in `source-scripts`) to produce necessary results including:
      - `create-main-study-df.R`
      - `total-n-per-cohort.R`
    	- `generate-results-dfs.R` - creates dataframes of results for individual study estimates, overall effect estimates, REMA, and replicability metrics

Then you can run figure scripts:
    
	- `fig-1_tmb-boxplot.R` - boxplots of TMB among all studies (including those later excluded)
	- `fig-2_6-panel-plot.R` - 
	- `fig-3_meta-analysis.R`
	- `fig-4_replicability-plot.R`
	- `fig-S2-single-study-pancan.R`


# Study Inclusion Criteria 

**Inclusion criteria (who gets into `study.dat.all`):**

- **Tumor types**: Only patients with `primary` in `c('Melanoma', 'Lung', 'Kidney', 'Ureteral', 'Bladder')` — the `selected.tumors` filter applied when subsetting each study's phenoData

- **At least one outcome**: Studies/patients where `OS`, `PFS`, and `RR` are all length 0 are skipped (`if(...) next`) — patients must have at least one outcome recorded

- **All studies in the dataset**: Every study in `names(snv)` is iterated — no study-level exclusion beyond having 0 patients in a selected tumor type

**Censoring (who gets event status changed, but stays in):**

- OS events after **36 months** are censored (`time_censor_os <- 36`)
- PFS events after **24 months** are censored (`time_censor_pfs <- 24`)

**Notable non-filters (defined but not applied):**

- `sample.size.lim <- 20` is set but **never used** to exclude small studies in this script

**Response variable coding (affects classification, not inclusion):**

- `RR`: `NR→0`, `R→1`
- `RECIST` (used as final `rr`): `NR/SD/PD→0`, `CR/PR→1` — patients with no RECIST data could have `NA` here but are not excluded


# Sensitivity Anlayses:


## How to Run

- `run-all-results.R`

## Updates

### 2026-02-09

- downloaded data from: https://www.orcestra.ca/clinical_icb to update ORR endpoint

	
### 2026-02-12: 

Major Updates Due to:

	- ORR endpoint used instead of CBR, which changed inclusion criteria and number of events
	- New defined metric 

To Run:
- `run-all-results.R`
- `create-main-study-df-EDIT.R` 
- `update-orr-endpoint.R`