library(tidyverse)
pdf('testing_adjustment.pdf')

sdmp_all <- NULL

for( set_J0 in 3:100){

  fj <- function(j=NUL, j0=NULL, u0=1){
    (u0/j) / (  j0/j + log(j0/j) )
  }

  penalty_B <- function(J0, u0=1){

    # min(fj(j=2:(J0), j0=J0, u0=u0)  )

    max( fj(j=2:J0, j0=J0, u0=1)  )*0.5+ min( fj(j=2:(J0), j0=J0, u0=2)  )*0.5

  }

  u_c <- function(u, J, J0, u0=1){
    B <- penalty_B(J0, u0=u0)
    u/J - B*(log(J0/J) + (J0/J))
  }


  sdmp <- expand.grid(u=0:set_J0, J = 2:set_J0, J0 = set_J0) %>%
    filter(u<=J) %>% rowwise %>%
    mutate(Uc = u_c(u = u,J = J,J0 = J0, u0=2)) %>% # %>% bind_rows(sdmp)
    mutate(Uc = round(Uc, digits = 10))


  print(ggplot(sdmp, aes(y=Uc, x = u, color = J, group= J)) +
          geom_hline(yintercept = 0) +
          geom_vline(xintercept = 2) +
          # geom_smooth(method = 'loess', alpha = 0.5)+
          geom_point()+
          ggtitle(str_c('J0= ', set_J0, ' studies. \n Colored curves indicate J, # of remaining studies out of J0.', collapse = ''))+
          xlab('Replicability lower bound u')+
          ylab('Metric')+
          xlim(c(0,set_J0)) +ylim(c(-1,1))

  )

  sdmp_all <- sdmp_all %>% bind_rows(sdmp)
}

# sdmp_all %>% filter(u==2, J0<5) %>%
# ggplot(., aes(y=Uc, x = J, color = J0)) +
#   geom_point() +
#   geom_abline(slope = 0, intercept = 0)

dev.off()



sdmp_all %>% group_by(J0,Uc) %>%
  summarise(n=n()) %>% filter(n>1)


sdmp_all %>% mutate(replicable = (Uc>=0)) %>% group_by(u, replicable) %>% summarise(n())

sdmp_all %>% filter(u==2, J0==3) %>%  group_by(u, J, J0, Uc) %>% summarise(n())


table(sdmp_all$u>1, sdmp_all$Uc<=0)






