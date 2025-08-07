#########################################################################
# Evidence propagation genes
#########################################################################
rm(list = ls())
library(magrittr)
library(bnlearn)
library(condMVNorm)

source("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/R/Functions/BasicNetworkFunctions.R")
source("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/R/Functions/propagationFunctions.R")

load(file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda" )
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
###############################################################################
# Load HC Gene data. 
###############################################################################
permused <- 1
nrs1 <- seq(0,9950,150)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("Ecv4B6.ext_hc",permused,"_")
  hc_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm",permused), full.names = T, pattern = pattern)
  hc_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm",permused), pattern = pattern)
  hc_genes_names <- gsub(".rda", "", hc_genes_names)
  
  hc_genes_networks <- list()
  
  sub_hc_genes_indexes <- unlist(sapply(SizestoGrep,function(x)grep(pattern =x ,hc_genes_list)))
  for (i in 1:length(sub_hc_genes_indexes)){
    j <- sub_hc_genes_indexes[i]
    object <- get(load(hc_genes_list[j]))
    hc_genes_networks[[i]] <- object
  }
}

names(hc_genes_networks) <- hc_genes_names[sub_hc_genes_indexes]
genesizes <- sapply(hc_genes_networks,narcs)
hc_genes <- hc_genes_networks[order(genesizes)]
rm(hc_genes_networks)
####################################################################################
# hc genes iteration analyse
####################################################################################3
hc_genes_fits <- lapply(hc_genes, bn.fit, data = scaledEcv4B6.ext)

logliks_genes_hc <- sapply(X = hc_genes_fits, logLik,  data = scaledEcv4B6.ext)
nedges_genes_hc <- sapply(hc_genes, narcs)

plot(nedges_genes_hc, logliks_genes_hc,col = "blue", xlim = c(0,10000),ylim = c(-2000000,-400000))
####################################################################################
# Moral networks
####################################################################################
morals <- lapply(hc_genes, moral)
nedgesmorals <- sapply(morals, narcs)
points(nedgesmorals,logliks_genes_hc)

assign(paste0("Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)]), 
       data.frame(networksize = genesizes, pnsize = nedgesmorals, logliks = logliks_genes_hc))
save(list = paste0("Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))



####################################################################################
# Propagation V81
####################################################################################
#################################################################################
# Single evidence. V81 postive (+ +)
#################################################################################
# sizes <- c(18,length(hc_interims)-1,10,26) perm1
sizes <- c(17,18,length(hc_interims)-1,10,26)
for (i in sizes){
  
  assign(paste0("prop_int_hc_",x[i],"_",y[i],"i_V81_equal2"),
         PropagationExactGeneralPerm(baysnet = hc_interim_fits[[i]],
                                     nodesEvents = 1:648,
                                     valueEvent = ">= 1",
                                     nodesEvidence = c(81),
                                     valueEvidence = c(2),
                                     perm = permutations[[whichperm]]))
  save(list = paste0("prop_int_hc_",x[i],"_",y[i],"i_V81_equal2"),
       file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/interim_propagation/hc",whichperm,"_iteration/posV81pos/prop_int_hc_",x[i],"_",y[i],"i_V81_equal2.rda"))
  
}


################################################################################
# test
################################################################################
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_500_550i.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_3200_3250i.rda")
hc_gene <- Ecv4B6.ext_hc1_3200_3250i
hc_gene_fit <- bn.fit(hc_gene, data = scaledEcv4B6.ext)
# prop_gene_hc <- PropagationExactGenesPerm(baysnet = hc_gene_fit,
                            # nodesEvents = nodes(hc_gene_fit),
                            # valueEvent = ">=1",
                            # nodesEvidence = "fadR",
                            # valueEvidence = c(2),
                            # perm = NULL)
prop_gene_hc1_3200_3250 <- PropagationExactGenesPerm(baysnet = hc_gene_fit,
                                                     nodesEvents = nodes(hc_gene_fit),
                                                     valueEvent = ">=1",
                                                     nodesEvidence = "fadR",
                                                     valueEvidence = c(2),
                                                     perm = NULL)

save(prop_gene_hc1_3200_3250, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/prop_gene_hc1_3200_3250.rda") 

propneg_gene_hc1_3200_3250 <- PropagationExactGenesPerm(baysnet = hc_gene_fit,
                                                     nodesEvents = nodes(hc_gene_fit),
                                                     valueEvent = "<=1",
                                                     nodesEvidence = "fadR",
                                                     valueEvidence = c(2),
                                                     perm = NULL)

save(propneg_gene_hc1_3200_3250, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/propneg_gene_hc1_3200_3250.rda") 

#############################################################################
# glasso propagation
#############################################################################
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson/ECV4B6.ext_glasso_615_rho_0.92.rda")
gl_gene <-ECV4B6.ext_glasso_615_rho_0.92 
data <- scale(dataEcv4B6.ext)
M <- colMeans(data)


covariation <-gl_gene$w
colnames(covariation) <- rownames(covariation) <- colnames(data)

posGLs <- lapply(numbersGL, function(x) {y <- propagationCorr(covariations[[x]],nodesEvents = 1:648, valueEvent = 1, nodesEvidence = c(nodenumber), valueEvidence = c(2))
attr(y, "sign") <- "pos" 
return(y)})