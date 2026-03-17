cutoff.data.pfs <- CHRs.pfs %>%
  left_join(replica_analysis.pfs) %>%
  filter(Tumor != 'All cancer types') %>%

  # pfs_n is generated in paper-stats.R script and is total number of included studies for each tumor (n > 19)
  left_join(pfs_n, by = "Tumor") %>%

  # >= 20 n to be eligible
  rename("n_eligible_studies" = n_studies_total,
         "n_included_studies_at_cutpoint" = number.studies) %>%
  mutate(u = u_max_L,
         J = n_included_studies_at_cutpoint,
         J0 = n_eligible_studies) %>%

  # `number.studies` (now called `n_included_studies_at_cutpoint`) is generated in the `generate-results-dfs.R` script and is non-NA HRs/ORs (meta$k)
  mutate(m_old= ( u/J + log(J/J0))) %>%

  # `number.studies` (now called `n_included_studies_at_cutpoint`) is generated in the `generate-results-dfs.R` script and is non-NA HRs/ORs (meta$k)
  mutate(m = ( u_max_L/n_included_studies_at_cutpoint + log(n_included_studies_at_cutpoint/n_eligible_studies))) %>%

  mutate(m_new = ( u_max_L/n_included_studies_at_cutpoint + log(n_included_studies_at_cutpoint/n_eligible_studies)))
  # new ------
  mutate(penalty_b = (u0/j) / (  j0/j + log(j0/j) )) %>%

  mutate(m = replace(m, u_max_L < 2 , 0)) %>%
  pivot_longer(cols = c('m','u_max_L','n_included_studies_at_cutpoint'), names_to = 'Metric', values_to = 'value')


# Old ---------------------------------------------------------------------


old = function(J0 ) {
  B = 1
  (umaxL/J) +  B* log(J/J0)))
}


u_c <- function(u, J, J0, u0=1){
  B <- penalty_B(J0, u0=u0)

  u/J - B* (log(J0/J) + (J0/J))
}


# New ---------------------------------------------------------------------


fj <- function(j=NUL, j0=NULL, u0=1){

  # same piece as old
  (u0/j) / (  j0/j + log(j0/j) )

}


max( fj(j = 2:J0, j0 = J0, u0 = 1) ) * 0.5 +
  min(fj(j = 2:(J0), j0 = J0, u0 = 2) ) * 0.5

for j in 2:J0 {

  max( (1/j) / (  J0/j + log(J0/j) )* 0.5  +
         min( (2/j) / (  j0/j + log(j0/j) )) * 0.5

}






