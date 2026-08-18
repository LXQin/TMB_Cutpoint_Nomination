# TMB_Cutpoint_Nomination

Nominate a outpoint for tumor mutational burden based on study replicability


## File Structure

Processing scripts:

  -`run-all-results.R` - Runs all the following source scripts (in `source-scripts`) to produce necessary results including:
      - `create-main-study-df.R`
      - `total-n-per-cohort.R`
      - `generate-results-dfs.R` - creates dataframes of results for individual study estimates, overall effect estimates, REMA, and replicability metrics
	  - `setup-data-for-figures.R`
	  
Then you can run figure scripts:
    
	- `fig-1_tmb-boxplot.R` - boxplots of TMB among all studies (including those later excluded)
	- `fig-2_6-panel-plot.R` - 
	- `fig-3_meta-analysis.R`
	- `fig-4_replicability-plot.R`
	- `fig-S2-single-study-pancan.R`


# Study Inclusion Criteria

**Inclusion criteria (who gets into `study.dat.all`):**

- **Tumor types**: `primary` must be in `c('Melanoma', 'Lung', 'Kidney', 'Ureteral', 'Bladder')`
- **At least one outcome**: patients where `OS`, `PFS`, and `RR` are all missing are excluded
- **Minimum sample size**: studies with fewer than 20 patients are excluded (`sample.size.lim <- 20`)
- NOTE: formerly required at least 5 events to include a study, but no studies with < 5 events met the other criteria anyways. 

**Cutpoint analysis:**

Analyses focused on cancer types represented in at least two studies for a given outcome.

At each candidate cutoff `c`, patients are categorized as TMB-high (TMB ≥ c) or TMB-low (TMB < c). A cohort is included in the analysis at a given cutoff only if at least 5 patients are present in each group.

**Censoring:**

- OS events after **36 months** are censored
- PFS events after **24 months** are censored

**Response variable coding:**

- `RR`: `NR→0`, `R→1`
- `RECIST` (used as final `rr`): `NR/SD/PD→0`, `CR/PR→1`; patients with no RECIST data may have `NA` but are not excluded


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

	
### 2026-05-12: 

- Major updates for paper 
- Update and reorganize pipeline