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

Sensitivity Anlayses:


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