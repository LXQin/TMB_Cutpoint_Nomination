library(simsurv)
library(tidyverse)
library(survival)
library(meta)
library(multcomp)
library(foreach)
library(doParallel)
library(gtsummary)
library(broom)
library(flexsurv)
library(ehahelper)
library(xtable)
options(xtable.floating = FALSE)
options(xtable.timestamp = "")
library(coxme)
library(Biobase)
library(ggplot2)
library(metarep)
library(pec)


multilab.dataset.analysis <- function(dat.all.studies = NULL, TEs = NULL, seTE = NULL, avg.cindex = NULL, truncationT = 0.5){
  if( is.null(dat.all.studies)) base::simpleError("Provide  multi-lab data")
  # Data structure: id, trt (0/1), eventtime, status (0/1),  study (charachter), tmb (0/1). 
  if(sum(!is.na(seTE))<2){
    return(data.frame(number.studies = sum(!is.na(seTE)), 
                      number.studies.total = length(seTE),
                      meanFisherVar = NA, 
                      V_int1= NA,
                      Vinteraction = NA,
                      Vinteraction_rest = NA,
                      Vinteraction_cox = NA,
                      Vinteraction_meta = NA,
                      V_meta = NA,
                      u_max_less = NA,
                      u_max_greater = NA,
                      C_index = NA,
                      AIC.integrated = NA,
                      coxme.effectsize = NA,
                      coxme.pv = NA,
                      AIC.integrated = NA,
                      nested.model.beta = NA,
                      nested.model.se = NA,
                      nested.model.z = NA,
                      nested.model.p = NA,
                      W2 = NA,
                      W4 = NA,
                      W3 = NA,
                      W1 = NA))    
  }
  
  # Fit mixed-effects cox regression and estimate interaction variance
  cox.mixed <- tryCatch(coxme(Surv(eventtime, status) ~ tmb +  (1| study/tmb), data = dat.all.studies %>% mutate(tmb = factor(tmb, levels=c('0','1'))) ),
                        error = function(e) NULL)

  mod.nested.results <- extract_coxme_table(mod=cox.mixed)
  Vinteraction_cox <- NA
  if(!is.null(cox.mixed)){
    Vinteraction_cox <- unname(VarCorr(cox.mixed)[[1]])
  }
  AIC.coxme <- extractAIC.coxme(cox.mixed)[1]
  if(is.null(AIC.coxme)) AIC.coxme <- NA
  
  
  # Fit RE meta-analysis and estimate interaction variance
  meta <- metagen( TE = TEs,
                   seTE = seTE,
                   fixed = FALSE,
                   random = TRUE,
                   control = list( maxiter = 10000 , stepadj=0.5 ) ) 
  
  # Perform replicability analysis
  if(is.na(truncationT)){
    meta.rep.L <- NULL
    meta.rep.R <- NULL
  }else{
    meta.rep.L <- # metarep::find_umax(x = meta, alternative = 'less',t = truncationT, common.effect = F)$u_max 
      tryCatch(metarep::find_umax(x = meta, alternative = 'less',t = truncationT, common.effect = F)$u_max,
               error = function(e) NA)
    meta.rep.R <- # metarep::find_umax(x = meta, alternative = 'greater',t = truncationT, common.effect = F)$u_max
      tryCatch(metarep::find_umax(x = meta, alternative = 'greater',t = truncationT, common.effect = F)$u_max,
               error = function(e) NA)
  }
  
  # Calculate Longato's C-index, ignoring study clustring
  # C_index <- my.c.index(binary.pred = dat.all.studies$tmb, time = dat.all.studies$eventtime, censoring = dat.all.studies$status)$Cindex.longato
    C_index <- mean(avg.cindex, na.rm=T)
  if(is.null(cox.mixed)){
    coxme.effectsize <- NA
    coxme.pv <- NA
  }else{
    coxme.effectsize <- summary(glht(model = cox.mixed, linfct = mcp("tmb" = "Tukey")))$test$coefficients
    coxme.pv <- summary(glht(model = cox.mixed, linfct = mcp("tmb" = "Tukey")))$test$pvalues
  }
    results <- data.frame(number.studies = sum(!is.na(seTE)), 
                          number.studies.total = length(seTE),
                          meanFisherVar = mean( seTE^2 , na.rm = T), 
                          V_int1= var(TEs, na.rm = T)/2, # My first intuition for interaction variance estimation
                          Vinteraction = (var(TEs, na.rm = T) - mean( seTE^2 , na.rm = T))/2, # Second option following Fullman's logic
                          Vinteraction_rest = max( c((var(TEs, na.rm = T) - mean( seTE^2 , na.rm = T))/2, 0) ), # Second option following Fullman's logic
                          Vinteraction_cox = Vinteraction_cox,
                          # Vestimate_cox = ifelse( is.null(cox.mixed), NA , (jstable:::coxmeTable(cox.mixed)[[2]])^2),
                          Vinteraction_meta = meta$tau2,
                          V_meta = mean(meta$seTE^2, na.rm = T) + meta$tau2,
                          u_max_less = unname(meta.rep.L),
                          u_max_greater = unname(meta.rep.R),
                          C_index = C_index, 
                          AIC.integrated = AIC.coxme,
                          coxme.effectsize = coxme.effectsize,
                          coxme.pv = coxme.pv,
                          AIC.integrated = AIC.coxme[1],
                          nested.model.beta = ifelse(is.null(mod.nested.results$beta), NA, mod.nested.results$beta),
                          nested.model.se = ifelse(is.null(mod.nested.results$se), NA, mod.nested.results$se),
                          nested.model.z = ifelse(is.null(mod.nested.results$z), NA, mod.nested.results$z),
                          nested.model.p = ifelse(is.null(mod.nested.results$p), NA, mod.nested.results$p)) %>%
      mutate(u_max_less = replace(u_max_less, is.na(u_max_less), 0),
             u_max_greater = replace(u_max_greater, is.na(u_max_greater), 0)) %>%
      mutate( W2 = meanFisherVar / V_int1) %>% 
      mutate(W2 = (replace(W2, W2>1, 1) + number.studies/number.studies.total)/2 , 
             W4 = u_max_less/number.studies + log(number.studies/number.studies.total),
             W3 = ( 1-(Vinteraction_meta/V_meta) + number.studies/number.studies.total)/2,
             W1 = ( meanFisherVar / (meanFisherVar + V_int1)  + number.studies/number.studies.total)/2)
    
  return(results)
}

cut.ana <- function(data = NULL, cutpoints = NULL, p.cut=1, misslabeled = NULL){ # The main function
  # The column 'cutoff'can be either actuall cutoff (integer or NA=oracle), or the percentage of mislabelled patients. 
  
  null.cutpoints <- is.null(cutpoints)
  integer.cutpoints <- !null.cutpoints
  mislabels.percent <- !is.null(misslabeled)
  
  if( integer.cutpoints &  mislabels.percent ){
    stop('Provide either cut-offs or % of mislabelled patients')
  }
  
  if( null.cutpoints &  !mislabels.percent ){
    message("Performing cut-off analysis using integer cut-offs")
    results <- cut.ana.integer(data, cutpoints, p.cut)
    return(results)
  }
  
  if(integer.cutpoints){
    results <- cut.ana.integer(data, cutpoints, p.cut)
    return(results)
  }
  
  if(mislabels.percent){
    results <- cut.ana.mislabels(data, misslabeled, p.cut)
    return(results)
  }
  
  
}

cut.ana.integer <-  function(data=NULL, cutpoints=NULL, p.cut=1){
  if( is.null(data)) base::simpleError("Provide  multi-lab data")
  # Data structure: id, trt (0/1), eventtime, status (0/1),  study (charachter), tmb.cont (continustatus). 
  
  if(is.null(cutpoints)){
    # cutpoints <- round(range(data$tmb.cont))
    # cutpoints <- seq(from = cutpoints[1]+1, to = cutpoints[2]-1, by = 1)
    cutpoints <- 1:30
  }
  
  cutpoints.results <-  NULL
  
  for (c1 in cutpoints){
    study.dat <- data %>% 
      mutate(tmb = 1*(tmb.cont > c1)) 
    
    results <- cut.ana.subfun(study.dat,  p.cut )
    if(is.null(results)){
      # results  <- data.frame(number.studies = NA, number.studies.total = NA, meanFisherVar = NA, V_int1 = NA, Vinteraction = NA, Vinteraction_rest = NA, Vinteraction_cox = NA, Vinteraction_meta = NA, 
      #            V_meta = NA, u_max_less = NA, u_max_greater = NA, C_index = NA, AIC.integrated = NA, coxme.effectsize = NA, coxme.pv = NA, AIC.integrated.1 = NA, nested.model.beta = NA,
      #            nested.model.se = NA, nested.model.z = NA, nested.model.p = NA, W2 = NA, W4 = NA, W3 = NA, W1 = NA, cutoff = NA, `rep.met.REMA (pvalue.threshold=1)` = NA, 
      #            `rep.met.REMA (pvalue.threshold=0.5)` = NA, `rep.met.cox (pvalue.threshold=1)` = NA, `rep.met.cox (pvalue.threshold=0.5)` = NA, `rep.metCali.REMA (pvalue.threshold=1)` = NA, 
      #            `rep.metCali.REMA (pvalue.threshold=0.5)` = NA, `rep.metCali.cox (pvalue.threshold=1)` = NA, `rep.metCali.cox (pvalue.threshold=0.5)`= NA)
      results <- as.data.frame(matrix(NA, ncol = 33, nrow = 1 ))
      colnames(results) <- c('number.studies', 'number.studies.total', 'meanFisherVar', 'V_int1', 'Vinteraction', 'Vinteraction_rest', 'Vinteraction_cox', 'Vinteraction_meta', 'V_meta',
                             'u_max_less', 'u_max_greater', 'C_index', 'AIC.integrated', 'coxme.effectsize', 'coxme.pv', 'AIC.integrated.1', 'nested.model.beta', 'nested.model.se',
                             'nested.model.z', 'nested.model.p', 'W2', 'W4', 'W3', 'W1', 'cutoff', 'rep.met.REMA (pvalue.threshold=1)', 'rep.met.REMA (pvalue.threshold=0.5)', 
                             'rep.met.cox (pvalue.threshold=1)', 'rep.met.cox (pvalue.threshold=0.5)', 'rep.metCali.REMA (pvalue.threshold=1)', 'rep.metCali.REMA (pvalue.threshold=0.5)',
                             'rep.metCali.cox (pvalue.threshold=1)', 'rep.metCali.cox (pvalue.threshold=0.5)')
      # results[,c('AIC.integrated','rep.met.REMA (pvalue.threshold=1)', 'rep.met.REMA (pvalue.threshold=0.5)', 
      #            'rep.met.cox (pvalue.threshold=1)', 'rep.met.cox (pvalue.threshold=0.5)', 'rep.metCali.REMA (pvalue.threshold=1)', 'rep.metCali.REMA (pvalue.threshold=0.5)',
      #            'rep.metCali.cox (pvalue.threshold=1)', 'rep.metCali.cox (pvalue.threshold=0.5)')] <- Inf
      # results[,c('C_index', 'W4')] <- -Inf
      
      }
    
      results$cutoff <- c1
      cutpoints.results <- rbind( results %>%
                                    dplyr::select(number.studies:W1, cutoff, nested.model.beta:W1,
                                                  contains('rep.met') ) , cutpoints.results)
   
  }
  if(length(cutpoints.results$cutoff)<20){
    print('got ya')
  }
  return(cutpoints.results)
  
}


cut.ana.mislabels <-  function(data = NULL, misslabeled = seq(from = 0, to = 0.5, by = 0.1) , p.cut=1){
  
  if( is.null(data)) base::simpleError("Provide  multi-lab data")
  # Data structure: id, trt (0/1), eventtime, status (0/1),  study (charachter), tmb.cont (continustatus). 
  if(all(is.na(misslabeled))) misslabeled <- 0
  if(any( (misslabeled>1) | (misslabeled<0) )) base::simpleError("Inappropriate misslabelling percentages")
  
  cutpoints.results <-  NULL
  N_patients <- nrow(data)
  
  for ( pm in misslabeled ){
    
    # pm is the % of all patients combined that get the opposite label. trt is the true lable, tmb may be the correct label or the opposite one.
    
    mislabels <- sample(x = 1:N_patients, size = floor(pm*N_patients), replace = F)
    study.dat <- data %>% mutate(tmb = trt)
    study.dat$tmb[mislabels] <- 1 - study.dat$tmb[mislabels]
    
    results <- cut.ana.subfun(study.dat,  p.cut )
    results$cutoff <- pm
    
    if(!is.null(results)){
      cutpoints.results <- rbind( results %>%
                                    dplyr::select(number.studies:W1, cutoff, nested.model.beta:W1,
                                                  contains('rep.met') ) , cutpoints.results)
    }
    
  }
  
  return(cutpoints.results)
  
}

cut.ana.subfun <- function(study.dat,  p.cut ){
  
  skip.C <- F
  
  if(nrow(study.dat)==0) skip.C <- T
  if (all(study.dat$tmb==1, na.rm = T)) skip.C <- T
  if(all(study.dat$tmb==0, na.rm = T)) skip.C <- T
  if(length(unique(study.dat$study))<2) skip.C <- T
  if( sum(study.dat$status[study.dat$tmb==0])<5 ) skip.C <- T
  if( sum(study.dat$status[study.dat$tmb==1])<5 ) skip.C <- T

  
  if(skip.C ){
    results <- NULL
      # data.frame(umber.studies= NA,number.studies.total= NA,meanFisherVar= NA,V_int1= NA,Vinteraction= NA,Vinteraction_rest= NA,Vinteraction_cox= NA,
      #                     Vinteraction_meta= NA,V_meta= NA,u_max_less= NA,u_max_greater= NA,C_index= NA,AIC.integrated= NA,coxme.effectsize= NA,coxme.pv= NA,
      #                     AIC.integrated.1= NA,nested.model.beta= NA,nested.model.se= NA,nested.model.z= NA,nested.model.p= NA,W2= NA,W4= NA,W3= NA,W1= NA,cutoff= NA,
      #                     `rep.met.REMA (pvalue.threshold=1)` = NA, `rep.met.REMA (pvalue.threshold=0.5)` = NA, `rep.met.cox (pvalue.threshold=1)` = NA, 
      #                     `rep.met.cox (pvalue.threshold=0.5)` = NA, `rep.metCali.REMA (pvalue.threshold=1)` = NA, `rep.metCali.REMA (pvalue.threshold=0.5)` = NA, 
      #                     `rep.metCali.cox (pvalue.threshold=1)` = NA, `rep.metCali.cox (pvalue.threshold=0.5)`=NA)
    return( results )
    } 
  
  # Removing studies for comparability
  studies <- unique(study.dat$study) 
  est <- ses <- avg.cindex <- NULL
  for ( site in studies ){
    tt <- subset( study.dat, study == site)
    skip.Cs <- F
    if( sum(tt$status[tt$tmb==0])<5 ) skip.Cs <- T
    if( sum(tt$status[tt$tmb==1])<5 ) skip.Cs <- T
    if(skip.Cs){
      est <- c( NA, est )
      ses <- c( NA, ses ) 
      avg.cindex <- c(NA, avg.cindex)
      next
    }
    mod <- tryCatch( withCallingHandlers( coxph(Surv(eventtime, status) ~ tmb, data = tt, x=T, y=T) ,
                                          warning = function(w){
                                            if(grepl("Loglik converged before variable  1 ; coefficient may be infinite", w$message)){
                                              stop("I have you now")
                                            } else {
                                              message(w$message)
                                            }
                                          }),
                     error = function(e) e)
    if  (inherits(mod, 'error') ) {
      est <- c( NA, est )
      ses <- c( NA, ses )
      avg.cindex <- c(NA, avg.cindex)
    }else{
      skip.Cs <- (((summary(mod))$coefficients)[,3] > 10)
      if(skip.Cs){
        est <- c( NA, est )
        ses <- c( NA, ses ) 
        avg.cindex <- c(NA, avg.cindex)
      }else{
        est <- c( mod$coef, est )
        ses <- c( ((summary(mod))$coefficients)[,3], ses )
        ctmp <- cindex(list("Cox X1"=mod),
                       formula=Surv(eventtime, status) ~ tmb,
                       data=tt,
                       eval.times=3)
        avg.cindex <- c(unlist(ctmp$AppCindex), avg.cindex)
      }
    }
  }
  if( all(is.na(est)) | all(is.na(ses)) )  skip.C <- T
  
  if(skip.C ){
    results <- NULL
    # data.frame(umber.studies= NA,number.studies.total= NA,meanFisherVar= NA,V_int1= NA,Vinteraction= NA,Vinteraction_rest= NA,Vinteraction_cox= NA,
    #                       Vinteraction_meta= NA,V_meta= NA,u_max_less= NA,u_max_greater= NA,C_index= NA,AIC.integrated= NA,coxme.effectsize= NA,coxme.pv= NA,
    #                       AIC.integrated.1= NA,nested.model.beta= NA,nested.model.se= NA,nested.model.z= NA,nested.model.p= NA,W2= NA,W4= NA,W3= NA,W1= NA,cutoff= NA,
    #                       `rep.met.REMA (pvalue.threshold=1)` = NA, `rep.met.REMA (pvalue.threshold=0.5)` = NA, `rep.met.cox (pvalue.threshold=1)` = NA, 
    #                       `rep.met.cox (pvalue.threshold=0.5)` = NA, `rep.metCali.REMA (pvalue.threshold=1)` = NA, `rep.metCali.REMA (pvalue.threshold=0.5)` = NA, 
    #                       `rep.metCali.cox (pvalue.threshold=1)` = NA, `rep.metCali.cox (pvalue.threshold=0.5)`=NA)
    return( results )
  }else{
    results <- multilab.dataset.analysis(dat.all.studies = study.dat, TEs = est, seTE = ses, avg.cindex = avg.cindex) %>% # 'come back here
      mutate(cutoff = NA) %>%
      dplyr::select(number.studies:W1, cutoff, nested.model.beta:nested.model.p)
    
    # Tryout my new metric
    rep.met.both <- NULL
    rep.met.cox <- unname(rep.met.both$cox_analysis)[,1]
    rep.met.REMA <- unname(unname(rep.met.both$REMA_analysis)[,1])
    rep.metCali.cox <- unname(rep.met.both$cox_analysis)[,2]
    rep.metCali.REMA <- unname(unname(rep.met.both$REMA_analysis)[,2])
    temp <- matrix(c(rep.met.REMA, rep.met.cox, rep.metCali.REMA, rep.metCali.cox),ncol = 1 )
    rownames(temp) <- paste0(paste(rep(c('rep.met.REMA', 'rep.met.cox', 'rep.metCali.REMA', 'rep.metCali.cox'), rep(nrow(rep.met.both$cox_analysis),4)),
                                   rep(rownames(rep.met.both$cox_analysis), 4), sep=' (' ), ')')
    results <- cbind(results, t(temp))
  }
  return(results)
}


generate.tted.Imans <- function(N_studies = 3, sigma2_tau = NA, binom_p = 0.5, lambda1 = 1, gamma1 = 1.5, cutoffs = rep(10, N_studies)){
  ci <- cutoffs
  bi <- rnorm(n = N_studies, sd = sqrt(sigma2_tau))
  est <- ses <- avg.cindex <- NULL
  for ( si in 1:N_studies){
    mod <- base::simpleError("Nothing is wrong!")
    while( inherits(mod, 'error') ){
      
      if( distr == 'null'){
        cov <- data.frame(id = 1:N_patients[si],
                          trt = rbinom(N_patients[si], 1, binom_p))
        dat <- simsurv(lambdas = lambda1, 
                       gammas = gamma1, 
                       betas = c(trt = treatment.effect + bi[si]), 
                       x = cov, 
                       maxt = 3)
        dat <- merge(cov, dat) %>%
          mutate(study = paste0('Study', si), 
                 tmb.cont= NA )
      }
      if( distr == 'EXP0'){
        cov <- data.frame(id = 1:N_patients[si],
                          trt = rbinom(N_patients[si], 1, binom_p))
        dat <- simsurv(lambdas = lambda1, 
                       gammas = gamma1, 
                       betas = c(trt = treatment.effect + bi[si]), 
                       x = cov, 
                       maxt = 3)
        dat <- merge(cov, dat) %>%  mutate(study = paste0('Study', si), tmb.cont = NA)
        a <- (rexp(n = sum(dat$trt==0), rate = 2/3))
        a[a>qexp(p = .95, rate = 2/3)] <- qexp(p = .95, rate = 2/3)
        a <- (ci[si]-1) * a/qexp(p = .95, rate = 2/3)
        b <- (rexp(n = sum(dat$trt), rate = 1/4))
        b[b > qexp(p = .95, rate = 1/4)] <- qexp(p = .95, rate = 1/4)
        b <- b + ci[si]
        dat$tmb.cont[dat$trt==0] <- a
        dat$tmb.cont[dat$trt==1] <- b
      }
      if( distr == 'EXP1'){
        cov <- data.frame(id = 1:N_patients[si],
                          trt = rbinom(N_patients[si], 1, binom_p))
        dat <- simsurv(lambdas = lambda1, 
                       gammas = gamma1, 
                       betas = c(trt = treatment.effect + bi[si]), 
                       x = cov, 
                       maxt = 3)
        dat <- merge(cov, dat) %>%  mutate(study = paste0('Study', si), tmb.cont = NA)
        a <- (rexp(n = sum(dat$trt==0), rate = 1/2))
        a <- (ci[si]-1) * a/qexp(p = .88, rate = 1/2)
        b <- (rexp(n = sum(dat$trt), rate = 1/4)) - qexp(p = .1, rate = 1/4)
        b <- b + ci[si]
        dat$tmb.cont[dat$trt==0] <- a
        dat$tmb.cont[dat$trt==1] <- b
      }
      if( distr == 'NORM0'){
        cov <- data.frame(id = 1:N_patients[si],
                          trt = rbinom(N_patients[si], 1, binom_p))
        dat <- simsurv(lambdas = lambda1, 
                       gammas = gamma1, 
                       betas = c(trt = treatment.effect + bi[si]), 
                       x = cov, 
                       maxt = 3)
        dat <- merge(cov, dat) %>%  mutate(study = paste0('Study', si), tmb.cont = NA)
        a <- rnorm(n = sum(dat$trt==0), sd = sqrt(5), mean = qnorm(p = .99,sd = sqrt(5)))
        a[a >= ci[si] ] <- ci[si] - 1 ; a[a<0] <- 0 
        
        b <- rnorm(n = sum(dat$trt), sd = sqrt(5), mean = qnorm(p = .99,sd = sqrt(5))+ ci[si]) 
        b[b < ci[si] ] <- ci[si] 
        
        dat$tmb.cont[dat$trt==0] <- a
        dat$tmb.cont[dat$trt==1] <- b
      }
      if( distr == 'NORM1'){
        cov <- data.frame(id = 1:N_patients[si],
                          trt = rbinom(N_patients[si], 1, binom_p))
        dat <- simsurv(lambdas = lambda1, 
                       gammas = gamma1, 
                       betas = c(trt = treatment.effect + bi[si]), 
                       x = cov, 
                       maxt = 3)
        dat <- merge(cov, dat) %>%  mutate(study = paste0('Study', si), tmb.cont = NA)
        a <- rnorm(n = sum(dat$trt==0), sd = sqrt(8), mean = qnorm(p = .99,sd = sqrt(8)))
        a[a<0] <- 0 
        
        b <- rnorm(n = sum(dat$trt), sd = sqrt(5), mean = qnorm(p = .91,sd = sqrt(5))+ ci[si]) 
        
        dat$tmb.cont[dat$trt==0] <- a
        dat$tmb.cont[dat$trt==1] <- b
      }
      if( distr == 'NORMSIMPLE'){
        TMBs <- rnorm(n = N_patients[si], sd = 2 ,mean = ci[si]-qnorm(p = 0.7,sd = 2))
        
        cov <- data.frame(id = 1:N_patients[si],
                          trt = 1*(TMBs >=  ci[si]) )
        dat <- simsurv(lambdas = lambda1, 
                       gammas = gamma1, 
                       betas = c(trt = treatment.effect + bi[si]), 
                       x = cov, 
                       maxt = 3)
        dat <- merge(cov, dat) %>%  mutate(study = paste0('Study', si), tmb.cont = NA)
        dat$tmb.cont <- TMBs
      }
      if( distr == 'UNIF0'){
        mu0 <- 5
        mu1 <- 15
        cov <- data.frame(id = 1:N_patients[si],
                          trt = rbinom(N_patients[si], 1, binom_p))
        dat <- simsurv(lambdas = lambda1, 
                       gammas = gamma1, 
                       betas = c(trt = treatment.effect + bi[si]), 
                       x = cov, 
                       maxt = 3)
        dat <- merge(cov, dat) %>%
          mutate(study = paste0('Study', si), 
                 tmb.cont= runif( min =  (mu0)*trt, 
                                  max = (mu0) + (mu1-mu0)*trt, 
                                  n=rep(1,N_patients[si]) )) %>%
          mutate(tmb.cont = floor(tmb.cont))
      }
      if( distr == 'UNIF1'){
        mu0 <- 5
        mu1 <- 15
        dat <- merge(cov, dat) %>%
          mutate(study = paste0('Study', si), 
                 tmb.cont= runif( min =  (3*(si-1)+mu0)*trt, 
                                  max = (3*(si-1)+mu0) + (3*(si-1)+mu1-mu0)*trt, 
                                  n=rep(1,N_patients[si]) )) %>%
          mutate(tmb.cont = floor(tmb.cont))
      }
      
      
      # Merge the simulated event times onto covariate data frame
      
      # Fit a Weibull proportional hazards model
      mod <- tryCatch( withCallingHandlers( coxph(Surv(eventtime, status) ~ trt, data = dat, x=T, y=T) ,
                                            warning = function(w){
                                              if(grepl("Loglik converged before variable  1 ; coefficient may be infinite", w$message)){
                                                stop("I have you now")
                                              } else {
                                                message(w$message)
                                              }
                                            }),
                       error = function(e) e)
      if  (!inherits(mod, 'error') ) {
        if( is.na(mod$coef) | is.na( ((summary(mod))$coefficients)[,3] ) ){
          mod <- base::simpleError("Nothing is wrong!")
        }
      }
    }
    dat.all.studies <- rbind( dat %>% mutate(tmb = trt), dat.all.studies )
    # Obtain estimates, standard errors and SEs
    est <- c( mod$coef, est )
    ses <- c( ((summary(mod))$coefficients)[,3], ses )
    ctmp <- cindex(list("Cox X1"=mod),
                   formula=Surv(eventtime, status) ~ trt,
                   data=dat,
                   eval.times=3)
    avg.cindex <- c(unlist(ctmp$AppCindex), avg.cindex)
  }
  return(list(dat.all.studies = dat.all.studies, 
              TEs = est,
              SEs = ses,
              average.c.index = avg.cindex ))
  
}

oracle.cutoff <- function(data){
  cutoffs <- seq(from = floor(min((data$tmb.cont)))+1 , to = floor(max((data$tmb.cont)))-1, by = 1)
  selected.cutoff <- NA
  TP.TN.prev <- 0
  for (c1 in cutoffs ) {
    new.class <- (data$tmb.cont >= c1)
    TP.TN <- mean(new.class == data$trt, na.rm = T)
    if( TP.TN > TP.TN.prev ){
      TP.TN.prev <- TP.TN
      selected.cutoff <- c1
    }
  }
  return(selected.cutoff)
}

generate.tted.Tengs <- function(N_studies = 3, N_patients =  floor(runif(3,100,600)),  cutoffs = NULL, treatment.effect = 1){ # Teng's data generation function
  
  # 0. Storing study-specific summary statistics
  est <- ses <- avg.cindex <- NULL
  
  
  # 1. Generate sample size for `N_studies` studies
  n <- N_patients
  
  # 2. For each study, generate a continuous covariate from Exponential distribution, 
  #    where the true cutoff is randomly assigned and is also the mean of the Exponential distribution
  
  if(is.null(cutoffs)){
    cutoffs <- floor(runif(N_studies,5,15))
  }
  
  df <- NULL # output data frame
  beta <- rep(treatment.effect, N_studies); beta[1] <- -1 # effect size (0.5 is relatively small, can try larger ones like 1 or 2)
  # beta <- rnorm(n = N_studies, mean = -1, sd = 1); beta[1] <- -2
  # beta <- sort(rnorm(n = N_studies, mean = 0, sd = 1),decreasing = T)
  
  for (i in 1:length(n)){
    
    x <- rexp(n[i],rate=1/cutoffs[i]) # Generate continuous variable (TMB)
    
    z <- (x >= cutoffs[i]) # True binary label
    
    t <- rep(NA,length=n[i]) # Observed event time
    d <- rep(NA,length=n[i]) # Cencoring indicator
    
    lambda <- exp(z*beta[i]) # exponentiated linear predictor
    
    for(j in 1:n[i]){
      U <- runif(1,min=0,max=1)
      t0 <- log(1-(log(1-U))/(0.1*lambda[j])) # Event time ~ F(t) = 1-exp{0.1(1-e^t)exp(Z\beta)} => h(t) = 0.1e^t exp(Z\beta)
      c0 <- min(rexp(1,rate=0.1),runif(1,min=5,max=6)) # Censoring time ~ min(Exp(0.1),Unif(5,6))
      t[j] <- min(t0,c0)
      d[j] <- as.numeric(I(t0 <= c0))
    }
    
    dat <- data.frame(tmb.cont=x,
                      tmb=z*1,
                      trt=z*1,
                      eventtime=t,
                      status=d,
                      study= paste0('Study', i),
                      N_patients=n[i],
                      true_cutoff=cutoffs[i],
                      treatment.effect=beta[1])
    
    df <- rbind(df,dat)
    
    # Extract study-specific summary statistics
    mod <- tryCatch( coxph(Surv(eventtime, status) ~ trt, data = dat, x=T, y=T),
                     error = function(e) e)
    if( inherits(mod, 'error') ){
      mod <- NULL
      est <- c( NA, est )
      ses <- c( NA, ses )
      avg.cindex <- c(NA, avg.cindex)
    }else{
      est <- c( mod$coef, est )
      ses <- c( ((summary(mod))$coefficients)[,3], ses )
      ctmp <- cindex(list("Cox X1"=mod),
                     formula=Surv(eventtime, status) ~ trt,
                     data=dat,
                     eval.times=3)
      avg.cindex <- c(unlist(ctmp$AppCindex), avg.cindex)
    }
    
  }
  
  return(list(dat.all.studies = df, 
              TEs = est,
              SEs = ses,
              average.c.index = avg.cindex ))
  
}


generate.tted <- function( N_studies = 3, N_patients =  floor(runif(3,100,600)),  cutoffs = NULL, treatment.effect = 1,
                           sigma2_tau = NA, binom_p = 0.5, lambda1 = 1, gamma1 = 1.5, generation.function = 'Teng'){
  if( generation.function == 'Teng' ){
    temp <- generate.tted.Tengs(N_studies, N_patients,  cutoffs, treatment.effect)
  }
  if( generation.function == 'Iman' ){
    temp <- generate.tted.Imans(N_studies, sigma2_tau, binom_p, lambda1, gamma1, cutoffs )
  }
  return(temp )
}

# Generate times from a Weibull model including a binary
# treatment variable, with log(hazard ratio) = -0.5, and censoring
# after 3 years:

sim_run <- function(lambda1=1, gamma1=1.5, treatment.effect = 0, N_patients = 200, 
                    N_studies = 3, sigma2_tau = 0, binom_p = 0.5, multilab.analysis = T, 
                    truncationT = 0.1,
                    mu0=5, mu1 = 10, cutoffs.analysis = F, cutpoints = NULL, distr = 'EXP0', 
                    p.cut = 1, misslabeled = NULL, report.selected.cutoff = T,
                    data.generation.function = 'Iman') {
  
  if(!is.null(cutpoints) | !is.null(misslabeled) ) cutoffs.analysis <- T
  ## Variables set up
  
  if( distr != 'null'){ 
  dts <- unlist(strsplit(distr, split = ','))
  distr <- dts[1]
  threshold_dispersion <- as.numeric(dts[2])
  case <- dts[3]
  }else{
    threshold_dispersion <- 0
    case <- ''
  }
  
  if( distr == 'null'){ 
    cutpoints <- NULL 
    if( is.null(misslabeled) & cutoffs.analysis ){
      message('Performing cut-off analysis by % of misslabelled patients')
      misslabeled <- seq(from = 0.1, to = 0.5, by = 0.1)
    }
  }

  dat.all.studies <- est <- ses <- avg.cindex <- NULL
  
  if(N_patients == 1){
    N_patients <- c(500,30,80,70,60,30,50,45,40,55,25,100)[1:N_studies]
  }else{
    N_patients <- rep(N_patients, N_studies)
  }
  results <- NULL
  while(is.null(results)){
  # Simulate event times
    if (case=='case1'){
      ci <- 10 + threshold_dispersion * ( (1:N_studies) - ceiling(N_studies/2) ) # scenario 1: all studies have different cutoffs in constant jumps (threshold_dispersion), centered around 10
    }
    if(case=='case2'){
      ci <- 10 + threshold_dispersion * c( rep(-1, floor(N_studies/3)), rep(0, N_studies - 2* floor(N_studies/3)), rep(1, floor(N_studies/3)) ) # scenario 2: 1/3 of the studies have the ideal cutoff 10, 1/3 have -1 unit less and 1/3 have +1 units more
    }
    if(case=='case3'){
      ci <- NULL # Tengs approach, where cut-offs are sampled from unif[5,15] 
    }
    if(case=='case4'){
      ci <- c(20, rep(10, N_studies-1))
    }
    
    # Data generation:
    dat.n.summary <- generate.tted(N_studies = N_studies, N_patients =  N_patients,  cutoffs = ci, treatment.effect = treatment.effect,
                                   sigma2_tau = sigma2_tau, binom_p = binom_p, lambda1 = lambda1, gamma1 = gamma1, generation.function = data.generation.function )
    dat.all.studies <- dat.n.summary$dat.all.studies
    dat.n.summary$TEs -> est
    dat.n.summary$SEs -> ses
    dat.n.summary$average.c.index -> avg.cindex
    
   # Note that the column cutoff can have integers (which mean actual cut-offs) or percentages (the % of misslabelled patients).
    results <- multilab.dataset.analysis(dat.all.studies = dat.all.studies, TEs = est, seTE = ses, avg.cindex = avg.cindex) %>% 
      mutate(cutoff = NA) %>%
      dplyr::select(number.studies:AIC.integrated.1, W2:W1, cutoff, nested.model.beta:nested.model.p)
    if(distr == 'null'){  # using the true label is indicated in cutoff==NA in integer cut-off-analysis, and in mislabelling % style it is indicated as cutoff== 0.  in 
      results$cutoff <- 0
    }
    # Tryout my new metric
    rep.met.both <- NULL
    rep.met.cox <- unname(rep.met.both$cox_analysis)[,1]
    rep.met.REMA <- unname(unname(rep.met.both$REMA_analysis)[,1])
    rep.metCali.cox <- unname(rep.met.both$cox_analysis)[,2]
    rep.metCali.REMA <- unname(unname(rep.met.both$REMA_analysis)[,2])
    temp <- matrix(c(rep.met.REMA, rep.met.cox, rep.metCali.REMA, rep.metCali.cox),ncol = 1 )
    rownames(temp) <- paste0(paste(rep(c('rep.met.REMA', 'rep.met.cox', 'rep.metCali.REMA', 'rep.metCali.cox'), rep(nrow(rep.met.both$cox_analysis),4)),
                                   rep(rownames(rep.met.both$cox_analysis), 4), sep=' (' ), ')')
    results <- cbind(results, t(temp))
    
    cutoff.analysis.results <- NULL
    if(cutoffs.analysis) cutoff.analysis.results <- tryCatch(cut.ana(data = dat.all.studies, cutpoints, p.cut, misslabeled), error = function(e) e)
    if( inherits(cutoff.analysis.results, 'error')){
      print('come here')
      cutoff.analysis.results <- NULL
      results <- NULL
    }
    results <- results %>% mutate(C_index_selected  = NA,
                                  AIC.integrated_selected = NA,
                                  W4_selected = NA,
                                  `rep.met.REMA (pvalue.threshold=1)_selected`  = NA,
                                  `rep.metCali.REMA (pvalue.threshold=0.5)_selected`  = NA,
                                  `rep.met.cox (pvalue.threshold=1)_selected`  =  NA,
                                  `rep.metCali.cox (pvalue.threshold=0.5)_selected`  =  NA,
                                  `rep.metCali.REMA (pvalue.threshold=1)_selected`  = NA,
                                  `rep.metCali.cox (pvalue.threshold=1)_selected`  = NA)
    
    if(report.selected.cutoff & cutoffs.analysis & (!is.null(cutoff.analysis.results))){
      ideal.cutoff <- oracle.cutoff(dat.all.studies)
      
      cutoff.analysis.results <- cut.off.selected(cutoff.analysis.results, true.cutoff = ideal.cutoff)
      results <- t(cutoff.analysis.results[,colnames(results)])
      colnames(results) <- NULL
    }else{
      if((!report.selected.cutoff) & cutoffs.analysis  ){
        results <- results[,1:33]
        results <- t(rbind( results, cutoff.analysis.results[,colnames(results)])) 
        colnames(results) <- NULL
      }else{
        results <- t(results)
        colnames(results) <- NULL
      }
    }

  }
  return(results)
}

cut.off.selected <- function(cutoff.analysis.results, report.correct.selection = F, true.cutoff = -100){
  d <- cutoff.analysis.results
  cuts <- d$cutoff
  
  C1  <- d %>% filter(coxme.pv < 0.05)
  C1 <- C1$cutoff[which.max(C1$C_index)]
  if( length(C1)==0) C1=-1
  # cuts[which.max(d$C_index)]
  if(length(C1)>1){
    stop('its C_index')
  }
  A  <- d %>% filter(coxme.pv < 0.05)
  A <- A$cutoff[which.min(A$AIC.integrated)]
  if( length(A)==0) A=-1
  if(length(A)>1){
    stop('its AIC')
    # if( d$coxme.pv[which.min(d$AIC.integrated)] > 0.05 ){ A = -1 } 
  }
  W = cuts[which.max(d$W4)]
  if( length(W)==0) W=-1
  if(length(W)>1){
    stop('its W4')
  }
  B  = cuts[which.min(d[,'rep.met.REMA (pvalue.threshold=1)'])]
  if( length(B)==0) B=-1
  if(length(B)>1){
    stop('its B')
  }
  H  = cuts[which.min(d[,'rep.metCali.REMA (pvalue.threshold=0.5)'])]
  if( length(H)==0) H=-1
  if(length(H)>1){
    stop('its H')
  }
  D = cuts[which.min(d[,'rep.met.cox (pvalue.threshold=1)'])]
  if( length(D)==0) D=-1
  if(length(D)>1){
    stop('its D')
  }
  G = cuts[which.min(d[,'rep.metCali.cox (pvalue.threshold=0.5)'])]
  if( length(G)==0) G=-1
  if(length(G)>1){
    stop('its G')
  }
  E = cuts[which.min(d[,'rep.metCali.REMA (pvalue.threshold=1)'])]
  if( length(E)==0) E=-1
  if(length(E)>1){
    stop('its E')
  }
  F1 = cuts[which.min(d[,'rep.metCali.cox (pvalue.threshold=1)'])]
  if( length(F1)==0) F1=-1
  if(length(F1)>1){
    stop('its F')
  }
  
  results.selection <- d %>% mutate(C_index_selected  = (cutoff==C1),
                                    AIC.integrated_selected = (cutoff==A),
                                    W4_selected = (cutoff==W),
                                    `rep.met.REMA (pvalue.threshold=1)_selected`  = (cutoff==B),
                                    `rep.metCali.REMA (pvalue.threshold=0.5)_selected`  = (cutoff==H),
                                    `rep.met.cox (pvalue.threshold=1)_selected`  =  (cutoff==D),
                                    `rep.metCali.cox (pvalue.threshold=0.5)_selected`  =  (cutoff==G),
                                    `rep.metCali.REMA (pvalue.threshold=1)_selected`  = (cutoff==E),
                                    `rep.metCali.cox (pvalue.threshold=1)_selected`  = (cutoff==F1))
  temp <- results.selection %>% filter(cutoff == true.cutoff ) %>% mutate(cutoff = -1 )
  if(nrow(temp)==0) temp <- NULL
  results.selection <- rbind(results.selection, temp)
  return(results.selection)
}


sim_results <- function(lambda1 = 1, gamma1=1.5, treatment.effect = 0, N_patients = 200, 
                        N_studies = 3, sigma2_tau = 0, binom_p = 0.5, truncationT = 0.1, 
                        mu0=0.5, mu1 = 5, cutoffs.analysis = F, cutpoints = NULL,
                        iterN = 10^3, distr = 'EXP0',multilab.analysis = T, p.cut = 1, 
                        misslabeled = NULL, report.selected.cutoff = F, data.generation.function = 'Iman'){
  
  cores.num <- 7
  core.iterN <- ceiling(iterN/cores.num)
  myCluster <- makeCluster(cores.num)

  registerDoParallel(myCluster )
  sim_runs <- foreach(i=1:cores.num, .combine=cbind, .export = ls(globalenv())) %dopar% {
    library('simsurv')
    library(tidyverse)
    library(survival)
    library(coxme)
    library(meta)
    library(multcomp)
    library(pec)

    
    sim_runs1 <- replicate(core.iterN,
                           sim_run(lambda1, gamma1, treatment.effect, N_patients,
                                    N_studies, sigma2_tau, binom_p, multilab.analysis, truncationT,
                                    mu0, mu1, cutoffs.analysis, cutpoints, distr, p.cut, misslabeled=misslabeled, 
                                   report.selected.cutoff=report.selected.cutoff,data.generation.function)
                           )
    sim_runs_dims <- dim(sim_runs1)
    if( length(sim_runs_dims) < 3 ){
      sim_runs1 <- as.data.frame(sim_runs1)
    }else{
      if( sim_runs_dims[2] == 1 ){
        sim_runs1 <- sim_runs1[,1,]
        if(sim_runs_dims[3] == 1){
          sim_runs1 <- as.data.frame(sim_runs1)      }
      }else{
        rna <- rownames(sim_runs1[,,1])
        sim_runs1 <- matrix( sim_runs1 , sim_runs_dims[1], sim_runs_dims[2]*sim_runs_dims[3], dimnames = list(rna, NULL))
      }

    }
    sim_runs1
  }
  stopCluster(myCluster)
  ####### variance estimation bias
  a <- NULL
  if(multilab.analysis){
    a <- var_n_metrics(sim_runs,sigma2_tau = sigma2_tau, report_selected =report.selected.cutoff)
  }
   return(a)
  }

var_n_metrics <- function(sim_runs, sigma2_tau, report_selected=T){
  if(report_selected){
    selection_perc <- as.data.frame(t(sim_runs)) %>% 
      select(cutoff,C_index_selected:`rep.metCali.cox (pvalue.threshold=1)_selected`) %>%
      group_by(cutoff) %>% summarise( across(everything(), ~ mean(.x, na.rm = TRUE)))
  }else{
    selection_perc <- NULL
  }
  
  Bias <-  as.data.frame(t(sim_runs)) %>% 
    group_by(cutoff) %>% summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) %>%
    dplyr::select('cutoff', 'V_int1', 'Vinteraction','Vinteraction_rest', 'Vinteraction_cox','Vinteraction_meta',
                  contains('rep.met'))
  bias.fun <- function(x) x-sigma2_tau
  Bias <- Bias %>% mutate_at(vars(V_int1:Vinteraction_meta), bias.fun )
  pow2 <- function(x) x^2
  Bias2 <- Bias %>% mutate_at(vars(V_int1:Vinteraction_meta), pow2 )
  # variance estimation mse
  Variance <- as.data.frame(t(sim_runs)) %>% 
    group_by(cutoff) %>% summarise(across(everything(), ~ var(.x, na.rm = TRUE))) %>%
    dplyr::select('cutoff','V_int1', 'Vinteraction','Vinteraction_rest', 'Vinteraction_cox','Vinteraction_meta',
                  contains('rep.met'))
  
  MSE <- Bias2 + Variance
  MSE$cutoff <- Variance$cutoff
  
  temp <- as.data.frame(t(sim_runs)) %>% 
    mutate(u_max_less = (u_max_less>1), u_max_greater = (u_max_greater>1) ) %>%
    group_by(cutoff) %>% summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) %>%
    dplyr::select(cutoff, u_max_less:W1 )
  
  var.estimates <- as.data.frame(t(sim_runs)) %>% 
    group_by(cutoff) %>% summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) %>%
    dplyr::select('cutoff',"meanFisherVar", "V_meta" , 'V_int1', 'Vinteraction','Vinteraction_rest', 'Vinteraction_cox','Vinteraction_meta',
                  contains('rep.met'))
  
  return(list(Verrorestimates = var.estimates,
              estimation_bias = Bias,
              estimation_MSE = MSE,
              replicability_analysis = temp %>%  
                dplyr::select("cutoff","u_max_less", "u_max_greater" ),
              metrics = temp %>% dplyr::select(cutoff,C_index:W1 ),
              cutoff.nominations = selection_perc ) )
}

effect_inference <- function(sim_runs, true.beta){
  
  sim_runs <- sim_runs[c('nested.model.beta','nested.model.se','nested.model.z',
                         'nested.model.p','cross.model.beta','cross.model.se','cross.model.z','cross.model.p','cutoff'),]
  
  sim_runs <-  as.data.frame(t(sim_runs)) %>% 
    mutate(nested.model.sig = nested.model.p/2,
           cross.model.sig = cross.model.p/2)
  sim_runs$cross.model.p[sim_runs$cross.model.z>0] <- 1-sim_runs$cross.model.p[sim_runs$cross.model.z>0]
  sim_runs$neste.model.p[sim_runs$nested.model.z>0] <- 1-sim_runs$nested.model.p[sim_runs$nestd.model.z>0]
  
  Bias <- sim_runs %>%
    dplyr::select('cutoff', 'nested.model.beta', 'cross.model.beta') %>%
    group_by(cutoff) %>% summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) 
  bias.fun <- function(x) x-true.beta
  Bias <- Bias %>% mutate_at(vars(nested.model.beta:cross.model.beta), bias.fun )
  pow2 <- function(x) x^2
  Bias2 <- Bias %>% mutate_at(vars(nested.model.beta:cross.model.beta), pow2 )
  # variance estimation mse
  Variance <- sim_runs %>% 
    dplyr::select('cutoff', 'nested.model.beta', 'cross.model.beta') %>%
    group_by(cutoff) %>% summarise(across(everything(), ~ var(.x, na.rm = TRUE))) 
  
  MSE <- Bias2 + Variance
  MSE$cutoff <- Variance$cutoff
  rejection <- sim_runs %>%
    dplyr::select('cutoff', 'nested.model.p', 'cross.model.p') %>%
    group_by(cutoff) %>% summarise(across(everything(), ~ mean(.x<0.05, na.rm = TRUE))) 

  return(list(beta_estimation_bias = Bias,
              beta_estimation_MSE = MSE,
              beta_rejection_rate = rejection ) )
}


# This function needs correction: do not include pairs where the treatment is in the wron wirection. 
# Pending: what to do with equal times? for now it's considered incomparable
my.c.index <- function(binary.pred = NA, time = NA, censoring = NA){ # for data at time T
  if(is.null(binary.pred)) stop()
  dat <- data.frame(id = 1:length(binary.pred), binary.pred, time, censoring)
  dat <- dat %>% 
    tidyr::expand( nesting(id1=id, binary.pred1 = binary.pred, time1=time, censoring1=censoring),
            nesting(id2=id, binary.pred2 = binary.pred, time2=time, censoring2=censoring) ) %>%
    filter(id2 != id1, time2 >= time1 ) %>% 
    # uncomparable pairs are ones where (1) both are censored and (2) the one with smaller T is censored and the second is not.
    # Assume all pairs are ordered in rows such that T1 < T2, then  if we combine (1) and (2) we
    # have one rule: the first patient can't be censored
    filter( censoring1 == 1 )
  
  
  dat.tied.times <-  dat %>% 
    filter(time2 == time1) 
  
  if ( nrow(dat.tied.times) > 0 ){
    dat <- dat %>% filter(time2>time1)
    # patients with equal survival times are only comparable when one of them is censored.
    dat.tied.times <- dat.tied.times %>% filter( censoring2==0 )
    
    # dat.tied.times <-  dat %>% 
    #   rowwise() %>%
    #   mutate(id.min = min(id1, id2)) %>%
    #   mutate(id.max = max(id1, id2)) %>%
    #   mutate(id.comb = paste(id.min, id.max))%>% 
    #   group_by(id.comb) %>%
    # summarise( id1 = first(id1), id2 = first(id2),
    #            binary.pred1 = first(binary.pred1), binary.pred2 = first(binary.pred2),
    #            time1 = first(time1), time2 = first(time2),
    #            censoring1 = first(censoring1), censoring2 = first(censoring2))
    dat <- rbind(dat, dat.tied.times[colnames(dat)])
  }
  
  n <- length(binary.pred) # sample size
  nT <- nrow(dat) # comparable pairs
  cnT <- dat %>% group_by() %>% 
    summarise( sum( (binary.pred1 == 0)&(binary.pred2 == 1) ) )  %>%
    as.numeric() # pairs where high TMB accompanied higher survival
  ties <- dat %>% group_by() %>% 
    summarise( sum( binary.pred1 == binary.pred2 ) ) %>%
    as.numeric()
  
  tibshirani.cind <- cnT/nT + (ties - n)/(2*n*(n-1)) 
  
  longato.cind <- (sum( (dat$binary.pred1==0)&(dat$binary.pred2==1) ) + 
                     0.5*sum( dat$binary.pred1 == dat$binary.pred2 )) / nrow(dat)
  return(list( Cindex.longato = longato.cind, 
              Cindex.tib=tibshirani.cind, Pairs = nT, sampleSize = n, concord = cnT) )
  
}




my.c.index.coxme <- function(cox.mod.fit = NULL, my.data = NULL ){ # for data at time T
  if(is.null(cox.mod.fit)) stop()
  if(inherits(cox.mod.fit, 'error')) stop()
  dat <- data.frame( id = 1:nrow(my.data), status = my.data$os, eventtime = my.data$time.os , linear.predictor = cox.mod.fit$linear.predictor, study = my.data$study )
  dat <- dat %>% 
    tidyr::expand( nesting(id1=id, linear.pred1 = linear.predictor, time1=eventtime, censoring1=status, study1 = study),
                   nesting(id2=id, linear.pred2 = linear.predictor, time2=eventtime, censoring2=status, study2 = study) ) %>%
    filter(id2 != id1, time2 >= time1, study2 == study1 ) %>% 
    # uncomparable pairs are ones where (1) both are censored and (2) the one with smaller T is censored and the second is not.
    # Assume all pairs are ordered in rows such that T1 < T2, then  if we combine (1) and (2) we
    # have one rule: the first patient can't be censored
    filter( censoring1 == 1 )
  
  
  dat.tied.times <-  dat %>% 
    filter(time2 == time1) 
  
  if ( nrow(dat.tied.times) > 0 ){
    dat <- dat %>% filter(time2>time1)
    # patients with equal survival times are only comparable when one of them is censored.
    dat.tied.times <- dat.tied.times %>% filter( censoring2==0 )
    
    # dat.tied.times <-  dat %>% 
    #   rowwise() %>%
    #   mutate(id.min = min(id1, id2)) %>%
    #   mutate(id.max = max(id1, id2)) %>%
    #   mutate(id.comb = paste(id.min, id.max))%>% 
    #   group_by(id.comb) %>%
    # summarise( id1 = first(id1), id2 = first(id2),
    #            binary.pred1 = first(binary.pred1), binary.pred2 = first(binary.pred2),
    #            time1 = first(time1), time2 = first(time2),
    #            censoring1 = first(censoring1), censoring2 = first(censoring2))
    dat <- rbind(dat, dat.tied.times[colnames(dat)])
  }
  
  n1 <- my.data %>% group_by(study) %>% summarise(n1=n()) # sample size
  nT <- dat %>% group_by(study1) %>% summarise(nT=n()) %>%
    rename('study'='study1') # comparable pairs
  cnT <- dat %>% group_by(study1) %>% 
    summarise( cnT = sum( linear.pred2 < linear.pred1 )  ) %>%
    rename('study'='study1')# pairs where high TMB accompanied higher survival
  ties <- dat %>% group_by(study1) %>% 
    summarise( ties = sum( linear.pred2 == linear.pred1 ) )%>%
    rename('study'='study1')
  
  cnT_ties <- cnT %>% left_join(ties) %>% left_join(n1) %>% left_join(nT)
  tibshirani.cind <- cnT_ties %>% mutate( study.c.ind = cnT/nT + (ties - n1)/(2*n1*(n1-1)) )
  tibshirani.cind <- mean(tibshirani.cind$study.c.ind)
  
  longato.cind <- NULL # (sum( (dat$binary.pred1==0)&(dat$binary.pred2==1) ) + 
                     # 0.5*sum( dat$binary.pred1 == dat$binary.pred2 )) / nrow(dat)
  return(list( Cindex.longato = longato.cind, 
               Cindex.tib=tibshirani.cind, Pairs = nT, sampleSize = n1, concord = cnT) )
  
}




extractAIC.coxme <- function(x){
  if(is.null(x)) return(NULL)
  loglik <- x$loglik + c(0, 0, x$penalty)
  chi1 <- 2*diff(loglik[1:2]) 
  chi2 <- 2*diff(loglik[c(1,3)])
  -c(chi1 - 2*x$df[1], chi2 - 2*x$df[2])
}


extract_coxme_table <- function (mod, left_sided=T){
  if(is.null(mod)) return(NULL)
  beta <- mod$coefficients #$fixed is not needed
  nvar <- length(beta)
  nfrail <- nrow(mod$var) - nvar
  se <- sqrt(diag(mod$var)[nfrail + 1:nvar])
  z<- round(beta/se, 2)
  p<- signif(1 - pchisq((beta/se)^2, 1), 2)
  if(left_sided){
    p <- ifelse(beta>0, 1, p)
  }
  table=data.frame(cbind(beta,se,z,p))
  return(table)
}

# Functions for testing my new metric: alternative heterogeneity estimation. 
## Under the null that all studies share an overall effect with slight lab-specific noise, we estimate the "population" average effect,
## and then use it to estimate the studies mean square error. if this mean square error is low, then we have perfect replicability. 
data.generation <- function(lambda1=1, gamma1=1.5, treatment.effect = 0, N_patients = 200, 
                           N_studies = 3, sigma2_tau = 0, binom_p = 0.5, 
                           # cutpoints = NULL, distr = 'EXP0',
                           non.null.bi=NULL){
  if(is.null(non.null.bi)){
    bi <- rnorm(n = N_studies,sd = sigma2_tau^.5)# c(rep(.5,non.null), rep(0,N_studies-non.null))
  }else{
    bi<- c( rep(treatment.effect, N_studies-non.null.bi), rep(0,non.null.bi) )
  }
  
  dat.all <- NULL
  est <- ses <- pvals <- c()
  if (N_patients==1){
    N_patients <- c(500,50,40,80,70,60,45,200,55,25,100)[1:N_studies]
  }else{
    N_patients <- rep(N_patients, N_studies)
  }
  for ( si in 1:N_studies){
    
    mod <- errorCondition(message = 'error')
    
    while(inherits(mod, 'error')){
      tt <- singl.study.dat(N_patients[si], binom_p, lambda1, gamma1, treatment.effect.i= treatment.effect + bi[si]) %>%
        mutate(study = paste0('Study', si))
      # mod <- tryCatch(coxph(Surv(eventtime, status) ~ trt, data = tt) ,
      #                 error = function(e) e)
      mod <- tryCatch( withCallingHandlers( coxph(Surv(eventtime, status) ~ trt, data = tt) ,
                                            warning = function(w){
                                              if(grepl("Loglik converged before variable  1 ; coefficient may be infinite", w$message)){
                                                stop("I have you now")
                                              } else {
                                                message(w$message)
                                              }
                                            }),
                       error = function(e) e)
      if( !inherits(mod, 'error') ){
        mod <- tryCatch(coxph(Surv(eventtime, status) ~ trt, data = tt),
                        error = function(e) e)
      }
    }
    
      est <- c( mod$coef, est )
      ses <- c( ((summary(mod))$coefficients)[,3], ses )
      pvals <- c( ((summary(mod))$coefficients)[,5], pvals)
    dat.all <- rbind(tt, dat.all)
  }
  return(list(dat.all=dat.all, HR = est, SE = ses,  PV = pvals))
}


replace_dups <- function(data, column){
  txt <- paste(c( 'data %>% filter(!(base::duplicated(',column, ')))') , collapse = '')
  temp0 <-  eval( expr = parse( text = txt))
  txt <- paste(c('temp0 %>% mutate(Orig.', column, '=',column,')' ), collapse = '')
  temp0 <-  eval( expr = parse( text = txt))
  
  txt <- paste(c( 'data %>% filter((base::duplicated(',column, ')))') , collapse = '')
  temp <-  eval( expr = parse( text = txt))
  txt <- paste(c(  'temp %>% mutate( Orig.', column, '=', column, ',', column, '= NA' , ')'), collapse = '')     
  temp <- eval( expr = parse( text = txt))
  temp <- rbind(temp0, temp)
  txt <- paste(c('temp %>% arrange(Orig.' ,column,   ') %>% select( -Orig.', column,')'), collapse = '')
  # txt <- paste(c('temp %>% arrange(Orig.' ,column,   ')'), collapse = '')
  eval( expr = parse( text = txt))
}

replace.na <- function(x) replace_na(x, '')

rep_metric_sim_results <- function(lambda1=1, gamma1=1.5, treatment.effect = 0, N_patients = 200, 
                                   N_studies = 3, sigma2_tau = NA, binom_p = 0.5, 
                                   leave.K = 1, non.null.bi = NULL, p.cut = 1,
                                   multi_lab_model = 'cox', #'REMA', 
                                   iterN = 10^3){
  # This function (I) generates data for a given effect of binary predictor for a given interaction+effect.
  # and (II) runs coxme for multi-lab analyses and (III) computes three versions of the metric.
  
  cores.num <- 7
  core.iterN <- ceiling(iterN/cores.num)
  myCluster <- makeCluster(cores.num)
  
  sim_runs <- foreach(i=1:cores.num, .combine=rbind, .export = ls(globalenv())) %dopar% {
    library('simsurv')
    library(tidyverse)
    library(survival)
    library(coxme)
    library(meta)
    rep.met <- replicate(core.iterN, run_met_sim(lambda1,
                                                 gamma1,
                                                 treatment.effect,
                                                 N_patients,
                                                 N_studies, 
                                                 sigma2_tau,
                                                 binom_p,
                                                 leave.K,
                                                 non.null.bi,
                                                 p.cut,
                                                 multi_lab_model)%>% as.matrix())
    
    rep.met.rownames <- colnames(rep.met[,,1])
    dim3 <- dim(rep.met)[3]
    rep.met <- apply(rep.met, 1, rbind) %>% as.data.frame(.) %>% mutate(new_metric=NA)
    rep.met$new_metric <- rep(rep.met.rownames , dim3)
    
    rep.met
  }
  stopCluster(myCluster)
  ####### variance estimation bias
  sim_runs <- sim_runs %>% group_by(new_metric) %>% summarise_all(~mean(.x,na.rm = TRUE)) %>%
    mutate(lambda1, gamma1,
           treatment.effect,
           N_patients, 
           N_studies, 
           sigma2_tau, 
           binom_p,
           leave.K)
  
  return(sim_runs)
}


get.summary.statistics <- function(dat){
  ## Data structure: 
  #### Surv(eventtime, status) ~ tmb +  (1| study/tmb)
  skip.study <- FALSE
  studies <- unique(dat$study) 
  HR <- SE <- PV <- Z <- cin <- NULL
  for ( site in studies ){
    tt <- subset( dat, study == site)
    # skip.study <-  any(table(tt$tmb, tt$status)==0)
    # skip.study <- (skip.study | (min(dim(table(tt$tmb, tt$status)))<2))
    # skip.study <- (skip.study | sum(tt$status[tmb==0] == 1 ) == 0 )
    # skip.study <- (skip.study | sum(tt$status[tmb==1] == 1 ) == 0 )
    # skip.study <- (skip.study | sum(tt$tmb==1) == 0 )
    # skip.study <- (skip.study | sum(tt$tmb==0) == 0 )
    if( skip.study ){
      HR <- c( NA, HR)
      SE <- c( NA , SE)
      PV <- c( NA , PV)
      Z <- c( NA , Z)
    }else{
      surv.fit <- coxph(Surv(eventtime, status) ~ tmb , data = tt)
      if( !is.na(((summary(surv.fit))$coefficients)[,3] )){
        if( ((summary(surv.fit))$coefficients)[,3] > 10){
          HR <- c(NA, HR)
          SE <- c(NA, SE)
          PV <- c(NA, PV)
          Z <- c( NA , Z)
        }else{
          HR <- c(surv.fit$coef, HR)
          SE <- c(((summary(surv.fit))$coefficients)[,3] , SE)
          PV <- c(((summary(surv.fit))$coefficients)[,5] , PV)
          Z <- c( ((summary(surv.fit))$coefficients)[,4] , Z)
        }
      }else{
        HR <- c(NA, HR)
        SE <- c(NA, SE)
        PV <- c(NA, PV)
        Z <- c( NA , Z)
      }
    }
  }
  
  onesided.pval <- meta.tau2 <- TE.combined <- Z.combined <- NA
  
  if ( sum(!is.na(HR)) >= 2 ){ 
  
  rem.studies <- (is.na(HR) | is.na(SE))
  meta <- metagen( TE = HR[!rem.studies],
                   seTE = SE[!rem.studies] ,
                   studlab = rev(studies)[!rem.studies] ,
                   fixed = FALSE ,
                   random = TRUE ,
                   control = list( maxiter = 10000 , stepadj=0.5 ) )
  meta.tau2 <- meta$tau2
  TE.combined <- meta$TE.random
  Z.combined <- meta$statistic.random
  onesided.pval <- meta$pval.random/2
  if( TE.combined > 0 ){ onesided.pval <- 1 - onesided.pval }
  }
  
  CHRs <- data.frame(TE = HR, seTE = SE , Z = Z, PV, studlab = rev(studies),
                     REMA_tau2_DL = c(meta.tau2, rep(NA, length(studies)-1)),
                     REMA_pval = c(onesided.pval, rep(NA, length(studies)-1)),
                     TE.combined = c(TE.combined, rep(NA, length(studies)-1)),
                     Z.combined = c(Z.combined, rep(NA, length(studies)-1)))
  
  return(CHRs)
  
}





singl.study.dat <- function(N_patients, binom_p, lambda1, gamma1, treatment.effect.i){
  cov <- data.frame(id = 1:N_patients,
                    trt = rbinom(N_patients, 1, binom_p))
  dat <- simsurv(lambdas = lambda1, 
                 gammas = gamma1, 
                 betas = c(trt = treatment.effect.i), 
                 x = cov, 
                 maxt = 3)
  return(merge(cov, dat) )# %>% mutate(study=paste0('Study',si))
}