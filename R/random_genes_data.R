#############################################################################
# Learn BN network
#############################################################################
rm(list = ls())
library(bnlearn)
library(igraph)
library(mvtnorm)
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
# load(file = "results/dataEcv4B6.ext.rda" )
# scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
# HC.ECOLI <- hc(scaledEcv4B6, max.iter =700, score ="bic-g")
#str(scaledEcv4B6.ext)
#data <- rmvnorm(nrow(scaledEcv4B6.ext),mean = rep(0,ncol(scaledEcv4B6.ext)), sigma = diag(ncol(dataEcv4B6.ext)))
#data <- as.data.frame(data)
#assign(paste0("random_n",nrow(data),"_d",ncol(data)),data)
#save(list = paste0("random_n",nrow(data),"_d",ncol(data)), file = paste0("results/random_n",nrow(data),"_d",ncol(data),".rda"))
load(file = paste0("results/random_n466_d1683.rda"))
load("~/data/Untitled/Trabajo/R_practice/exp_genes/data/random_hciterations/perm1/random_n466_d1683_hc1_1800_1850i.rda")

for(k in c(1)){
  data <- random_n466_d1683
  start <- random_n466_d1683_hc1_1800_1850i
  steps <- 50
  last <- 9950
 
  for (m in 36:(last/steps)) {
    i <- m*steps
    j <- i+steps
    HC.ECOLI <- hc(data, max.iter = steps, score = "bic-g",start = start)
    assign(paste0("random_n",nrow(data),"_d",ncol(data),"_hc",k,"_",i,"_",j,"i"), HC.ECOLI)
    
    save(list =paste0("random_n",nrow(data),"_d",ncol(data),"_hc",k,"_",i,"_",j,"i"), 
         file = paste0("data/random_hciterations/perm",k,"/random_n",nrow(data),"_d",ncol(data),"_hc",k,"_",i,"_",j,"i.rda"))
    
    if(m==0){
      start <- HC.ECOLI
    } else if(narcs(HC.ECOLI) == narcs(start)){
      break
    } else {start <- HC.ECOLI}
    
  }
}



