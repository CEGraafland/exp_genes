######################################################################################
# Loglikelihood
######################################################################################
rm(list = ls())
library(bnlearn)
library(igraph)
library(sparsebnUtils)
library(sparsebn)
library(mvtnorm)
load(file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda" )
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
###############################################################################
# Load HC Gene data. 
###############################################################################
permused <- 1
nrs1 <- seq(5450,9950,150)
nrs2 <- nrs1 + 50
nrs1 <- seq(0,5500,150)
nrs2 <- nrs1 + 50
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
       data.frame(networksize = nedgesmorals, dir.networksize = genesizes, logliks = logliks_genes_hc))
save(list = paste0("Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

#################################################################################
# Bayesian iteration Networks converted to Coviariance/precision matrix networks
# TEST done X 
# nedgesprecsIT = nedgesmorals,
# logliksHCtoPN = logliks_genes_hc
#################################################################################
# NELShc3 <- lapply(hc_genes_fits,as.graphNEL)
# edgelistssparsehc3 <- lapply(NELShc3,as.edgeList)
# sparsedata <- sparsebnData(scaledEcv4B6.ext, type = "continuous")
# COVShc3 <- lapply(edgelistssparsehc3, get.covariance, data = sparsedata)
# mats <- lapply(COVShc3, as.matrix)
# 
# inv_cov_mat <- function(coefs, vars){
#   # Checks: nrow = ncol
#   
#   pp <- nrow(coefs)
#   identity_mat <- Matrix::Diagonal(pp, rep(1, pp))
#   (identity_mat - coefs) %*% Matrix::solve(vars) %*% Matrix::t(identity_mat - coefs)
# }
# 
# # Precisions
# fitteddags <- lapply( X = edgelistssparsehc3, estimate.parameters, data = sparsedata)
# PRECShc3 <- lapply(X = fitteddags,FUN = function(x) inv_cov_mat(Matrix::Matrix(x$coefs), Matrix::Matrix(x$vars)))
# # PRECStoCOVShc1train1 <- lapply(X = PRECShctrain1, function(x)solve(x,diag(nrow(x))))
# precmats <- lapply(PRECShc3 , as.matrix)
# f <- function(r,c,m){-m[r,c]/sqrt(m[r,r]*m[c,c])}
# Vecf <- Vectorize(f,vectorize.args = c('r','c'))
# PartVarsHCtoPN <- lapply(precmats, function(m) outer(1:nrow(m),1:ncol(m),Vecf,m))
# edgesprecsIT<- lapply(precmats, function(x){ diag(x) <- 0; x[abs(x) != 0] <- 1; return(x)})
# precsITgraphs <- lapply(edgesprecsIT , graph_from_adjacency_matrix, mode = "undirected")
# nedgesprecsIT<- sapply(precsITgraphs, function(x) length(E(x)))
# names(precsITgraphs) <- mapply(function(x,y)paste0(x,"_PN",y),x = names(precsITgraphs),y = nedgesprecsIT)
# 
# M <- colMeans(scaledEcv4B6.ext)
# littles <- lapply(mats, dmvnorm, x = scaledEcv4B6.ext,mean = M, log = TRUE)
# logliksHCtoPN <- sapply(littles, sum)
# points(nedgesprecsIT,logliksHCtoPN,col = "pink")

#############################################################################
# glasso standaard
#############################################################################
Treshds_GL <- rev(seq(0.6,0.99,0.01))
TreshdstoGrep_GL <- paste0("rho_",Treshds_GL,".")

pattern <- paste0("ECV4B6.ext_glasso_")
glasso_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson"), full.names = T, pattern = pattern)
glasso_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson"), pattern = pattern)
glasso_genes_names <- gsub(".rda", "",glasso_genes_names)

glasso_genes_networks <- list()

sub_glasso_genes_indexes <- unlist(sapply(TreshdstoGrep_GL,function(x)grep(pattern =x ,glasso_genes_list, fixed = TRUE)))

for (i in 1:length(sub_glasso_genes_indexes)){
  j <- sub_glasso_genes_indexes[i]
  object <- get(load(glasso_genes_list[j]))
  glasso_genes_networks[[i]] <- object
}

names(glasso_genes_networks) <- glasso_genes_names[sub_glasso_genes_indexes]

M <- colMeans(scaledEcv4B6.ext)
# corEcv4B6.ext <- cor(scaledEcv4B6.ext)
glasso_genes_pmats <- lapply(glasso_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)})
glasso_genes <- lapply(glasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
glassogenesizes <- sapply(glasso_genes,function(x)length(E(x)))


covariations <- lapply(glasso_genes_networks, function(x) x$w)
littles <- lapply(covariations, dmvnorm, x = scaledEcv4B6.ext,mean = M, log = TRUE)
logliksGL <- sapply(littles, sum)

points(glassogenesizes,logliksGL)
assign(paste0("Ecv4B6.ext_Glasso.ECOLI.logliks_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), 
       data.frame(networksize = glassogenesizes, logliks = logliksGL))
save(list = paste0("Ecv4B6.ext_Glasso.ECOLI.logliks_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_Glasso.ECOLI.logliks_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))

###############################################################################
# Load Glasso hub Gene data varying l1
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_hglasso
###############################################################################
library(bnlearn)
library(igraph)
l2 <- 0.95
l3 <- 7
Treshds_HGL <- round(rev(seq(0.6,0.98,0.02)),2)
# Treshds_HGL <- round(rev(seq(0.6,0.7,0.02)),2)
TreshdstoGrep_HGL <- paste0("l1_",Treshds_HGL,"_")
pattern <- paste0("_hglasso_")
hglasso_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_",l2,"_l3_",l3), full.names = T)
hglasso_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_",l2,"_l3_",l3), pattern = pattern)
hglasso_genes_names <- gsub(".rda", "", hglasso_genes_names)

hglasso_genes_networks <- list()

sub_hglasso_genes_indexes <- unlist(sapply(TreshdstoGrep_HGL,function(x)grep(pattern =x ,hglasso_genes_names)))
# for (i in 1:length(hc_interim_list)){
# for (i in 1:howmany){
for (i in 1:length(sub_hglasso_genes_indexes)){
  j <- sub_hglasso_genes_indexes[i]
  object <- get(load(hglasso_genes_list[j]))
  hglasso_genes_networks[[i]] <- object
}
rm(list = names(hglasso_genes_networks))
rm(object)

names(hglasso_genes_networks) <- hglasso_genes_names[sub_hglasso_genes_indexes]
hglasso_genes_pmats <- lapply(hglasso_genes_networks, function(x) {y <-x$Theta;colnames(y)<-colnames(corEcv4B6.ext);return(y)})

hglasso_genes <- lapply(hglasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
hglassogenesizes <- sapply(hglasso_genes,function(x)length(E(x)))

M <- colMeans(scaledEcv4B6.ext)

glassolist_hub_cors <- lapply(hglasso_genes_networks, function(x) solve(x$Theta))
littles_hub <- lapply(glassolist_hub_cors, dmvnorm, x = scaledEcv4B6.ext,mean = M, log = TRUE)
logliks_hub_GL <- sapply(littles_hub, sum)
points(hglassogenesizes,logliks_hub_GL, col = "grey")

assign(paste0("Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), 
       data.frame(networksize = hglassogenesizes, logliks = logliks_hub_GL))
save(list = paste0("Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

###############################################################################
# Load Glasso hub Gene data varying l2
# varying l2
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso
###############################################################################
library(bnlearn)
library(igraph)
# Varying l2
l1 <- 0.9
l3 <- 14
Treshds_HGL <- round(rev(seq(0.55,0.61,0.01)),2)
TreshdstoGrep_HGL <- paste0("l2_",Treshds_HGL,"_")
pattern <- paste0("_hglasso_")
hglasso_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l1_",l1,"_l3_",l3), full.names = T)
hglasso_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l1_",l1,"_l3_",l3), pattern = pattern)
hglasso_genes_names <- gsub(".rda", "", hglasso_genes_names)

hglasso_genes_networks <- list()

sub_hglasso_genes_indexes <- unlist(sapply(TreshdstoGrep_HGL,function(x)grep(pattern =x ,hglasso_genes_names)))
# for (i in 1:length(hc_interim_list)){
# for (i in 1:howmany){
for (i in 1:length(sub_hglasso_genes_indexes)){
  j <- sub_hglasso_genes_indexes[i]
  object <- get(load(hglasso_genes_list[j]))
  hglasso_genes_networks[[i]] <- object
}
rm(list = names(hglasso_genes_networks))
rm(object)


names(hglasso_genes_networks) <- hglasso_genes_names[sub_hglasso_genes_indexes]
hglasso_genes_pmats <- lapply(hglasso_genes_networks, function(x) {y <-x$Theta;colnames(y)<-colnames(corEcv4B6.ext);return(y)})

hglasso_genes <- lapply(hglasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
hglassogenesizes <- sapply(hglasso_genes,function(x)length(E(x)))

M <- colMeans(scaledEcv4B6.ext)

glassolist_hub_cors <- lapply(hglasso_genes_networks, function(x) solve(x$Theta))
littles_hub <- lapply(glassolist_hub_cors, dmvnorm, x = scaledEcv4B6.ext,mean = M, log = TRUE)
logliks_hub_GL <- sapply(littles_hub, sum)
plot(hglassogenesizes,logliks_hub_GL, col = "grey")

assign(paste0("Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_",l1,"_l2_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l3_",l3), 
       data.frame(networksize = hglassogenesizes, logliks = logliks_hub_GL))
save(list = paste0("Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_",l1,"_l2_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l3_",l3), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_",l1,"_l2_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l3_",l3,".rda"))

#############################################################################
# Scalefree
#############################################################################
###############################################################################
# Load SFGlasso hub Gene data. 
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_hglasso
###############################################################################
# Treshds <- rev(seq(0.35,0.43,0.01))
Treshds1 <- rev(seq(0.36,0.43,0.01))
Treshds2 <- rev(seq(0.3,0.35,0.005))
Treshds <- c(Treshds1,Treshds2)
TreshdstoGrep <- paste0("alpha_",Treshds,"_")

pattern <- paste0("ECV4B6.ext_glasso_sf")
glasso_sf_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree"), full.names = T, pattern = pattern)
glasso_sf_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree"), pattern = pattern)
glasso_sf_genes_names <- gsub(".rda", "", glasso_sf_genes_names)

glasso_sf_genes_networks <- list()

sub_glasso_sf_genes_indexes <- unlist(sapply(TreshdstoGrep,function(x)grep(pattern =x ,glasso_sf_genes_list)))
# for (i in 1:length(hc_interim_list)){
# for (i in 1:howmany){
for (i in 1:length(sub_glasso_sf_genes_indexes)){
  j <- sub_glasso_sf_genes_indexes[i]
  object <- get(load(glasso_sf_genes_list[j]))
  glasso_sf_genes_networks[[i]] <- object
}
length(glasso_sf_genes_networks)
names(glasso_sf_genes_networks) <- glasso_sf_genes_names[sub_glasso_sf_genes_indexes]
glasso_sf_genes_pmats <- lapply(glasso_sf_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)})
glasso_sf_genes <- lapply(glasso_sf_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
glasso_sf_genesizes <- sapply(glasso_sf_genes,function(x)length(E(x)))



covariations_sf <- lapply(glasso_sf_genes_networks, function(x) x$w)
littles_sf <- lapply(covariations_sf, dmvnorm, x = scaledEcv4B6.ext,mean = M, log = TRUE)
logliksGL_sf <- sapply(littles_sf, sum)
points(glasso_sf_genesizes,logliksGL_sf, col = "blue")

assign(paste0("ECV4B6.ext_Glasso_sf.ECOLI.logliks_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), 
       data.frame(networksize = glasso_sf_genesizes, logliks = logliksGL_sf))
save(list = paste0("ECV4B6.ext_Glasso_sf.ECOLI.logliks_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/ECV4B6.ext_Glasso_sf.ECOLI.logliks_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1.rda"))
#########################################################################################
# 
#########################################################################################
############################################################################
# cifras
############################################################################
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.results_0_5450.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.results_5450_10000.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_Glasso.ECOLI.results_0.99_0.6.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.7_0.6_l2_l1_l3_10.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1min002_l3_7.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.7_0.6_l2_0.95_l3_7.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.9_l2_0.61_0.55_l3_14.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/ECV4B6.ext_Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1.rda"))

load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.logliks_0_5450.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.logliks_5450_10000.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_Glasso.ECOLI.logliks_0.99_0.6.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.98_0.6_l2_l1_l3_10.rda")) # CHANGE to 0.6
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.98_0.6_l2_l1min002_l3_7.rda")) # CHANGE CONFUSING NAME
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.98_0.6_l2_0.95_l3_7.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.9_l2_0.61_0.55_l3_14.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/ECV4B6.ext_Glasso_sf.ECOLI.logliks_alpha_0.43_0.3_it_1.rda"))

load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.lambda1s_l1_0.98_0.6_l2_l1_l3_10.rda"))
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.lambda1s_l1_0.98_0.6_l2_0.95_l3_7.rda"))


library(RColorBrewer)
display.brewer.all(type = "qual")
set1 <- brewer.pal(9,"Set1")

HC1results <- rbind(Ecv4B6.ext_HC.ECOLI.results_0_5450,Ecv4B6.ext_HC.ECOLI.results_5450_10000)
HC1logliks <- rbind(Ecv4B6.ext_HC.ECOLI.logliks_0_5450,Ecv4B6.ext_HC.ECOLI.logliks_5450_10000)
HC1 <- HC1results
HC1$logliks <- HC1logliks$logliks
Glasso1 <-Ecv4B6.ext_Glasso.ECOLI.results_0.99_0.6
Glasso1 <- cbind(Glasso1, Ecv4B6.ext_Glasso.ECOLI.logliks_0.99_0.6)
HGlasso1 <- rbind(Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10,Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.7_0.6_l2_l1_l3_10)
HGlasso1 <- cbind(HGlasso1,Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.98_0.6_l2_l1_l3_10 )
HGlasso1$lambda1 <- Ecv4B6.ext_HGlasso.ECOLI.lambda1s_l1_0.98_0.6_l2_l1_l3_10
HGlasso3 <- rbind(Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7,Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.7_0.6_l2_0.95_l3_7)
HGlasso3 <- cbind(HGlasso3, Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.98_0.6_l2_0.95_l3_7)
HGlasso3$lambda1 <- Ecv4B6.ext_HGlasso.ECOLI.lambda1s_l1_0.98_0.6_l2_0.95_l3_7
HGlasso2 <- Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1min002_l3_7
HGlasso2 <- cbind(HGlasso2, Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.98_0.6_l2_l1min002_l3_7)
HGlasso4 <- Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.9_l2_0.61_0.55_l3_14
HGlasso4 <- cbind(HGlasso4,Ecv4B6.ext_HGlasso.ECOLI.logliks_l1_0.9_l2_0.61_0.55_l3_14)
SFGlasso1 <- ECV4B6.ext_Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1
SFGlasso1 <- cbind(SFGlasso1,ECV4B6.ext_Glasso_sf.ECOLI.logliks_alpha_0.43_0.3_it_1 )

###############################################################################################
# Version with only varying l1
###############################################################################################
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/Logliks_TFs_vs_size.pdf"
pdf(plotname, height = 7, width = 10)
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/Logliks_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width =8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$networksize,HC1$logliks, 
     xlim = c(0,7000), 
     ylim = c(-1300000,-500000),
     xlab = "size |E|", ylab = "Loglikelihood", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$networksize,Glasso1$logliks,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$logliks, col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$logliks, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$logliks, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$logliks, col = set1[2], pch = 19)

text(HC1logliks$networksize,HC1$logliks, labels = HC1$sum.TFs, col = set1[4],pos = 3)
text(Glasso1$networksize,Glasso1$logliks,labels = Glasso1$sum.TFs, col = set1[1], pos = 3)
# text(HGlasso1$networksize,HGlasso1$logliks, labels = paste0(HGlasso1$sum.TFs," ",HGlasso1$lambda1) , pos = 1,col = set1[3])
text(HGlasso1$networksize,HGlasso1$logliks, labels = HGlasso1$sum.TFs, pos = 1,col = set1[3])
text(HGlasso2$networksize,HGlasso2$logliks, labels = HGlasso2$sum.TFs, pos = 3, col = set1[5])
text(HGlasso3$networksize,HGlasso3$logliks, labels = HGlasso3$sum.TFs, pos = 3,col = set1[9])
text(SFGlasso1$networksize,SFGlasso1$logliks, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
dev.off()

###############################################################################################
# Version with varying l2 (in submit)
###############################################################################################
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/Logliks_TFs_vs_size_v_HGlasso4.pdf"
pdf(plotname, height = 10, width =8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$networksize,HC1$logliks, 
     xlim = c(0,7000), 
     ylim = c(-1300000,-500000),
     xlab = "size |E|", ylab = "Loglikelihood", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$networksize,Glasso1$logliks,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$logliks, col = set1[3],pch = 19)
points(HGlasso4$networksize,HGlasso4$logliks, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$logliks, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$logliks, col = set1[2], pch = 19)

text(HC1logliks$networksize,HC1$logliks, labels = HC1$sum.TFs, col = set1[4],pos = 3)
text(Glasso1$networksize,Glasso1$logliks,labels = Glasso1$sum.TFs, col = set1[1], pos = 3)
# text(HGlasso1$networksize,HGlasso1$logliks, labels = paste0(HGlasso1$sum.TFs," ",HGlasso1$lambda1) , pos = 1,col = set1[3])
text(HGlasso1$networksize,HGlasso1$logliks, labels = HGlasso1$sum.TFs, pos = 1,col = set1[3])
text(HGlasso4$networksize,HGlasso4$logliks, labels = HGlasso4$sum.TFs, pos = 3, col = set1[5])
text(HGlasso3$networksize,HGlasso3$logliks, labels = HGlasso3$sum.TFs, pos = 3,col = set1[9])
text(SFGlasso1$networksize,SFGlasso1$logliks, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)


legend("right", bty = "o", col = set1[c(4,1,3,5,9,2)],pch = 19,legend = c("HC",
                                                                 expression(paste("Glasso ",lambda, " in {", .98,",",.6,"}")),
                                                                 expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.6,"} ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                 expression(paste("HGlasso ",lambda,1, " in {",.98,",",.6,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                 expression(paste("SFGlasso ",alpha, " in {",.43,",",.3,"}"))))

dev.off()




################################################################################
# Loglik big edges sizes
################################################################################
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/Logliks_TFs_vs_bigsizes.pdf"
pdf(plotname, height = 7, width = 10)
plot(HC1$networksize,HC1$logliks, 
     xlim = c(0,15000), 
     ylim = c(-1300000,-500000),
     xlab = "networksize |E|", ylab = "Loglikelihood", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$networksize,Glasso1$logliks,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$logliks, col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$logliks, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$logliks, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$logliks, col = set1[2], pch = 19)

text(HC1logliks$networksize,HC1$logliks, labels = HC1$sum.TFs, col = set1[4],pos = 3)
text(Glasso1$networksize,Glasso1$logliks,labels = paste0(Glasso1$sum.TFs,"",Glasso1$rho), col = set1[1], pos = 3)
text(HGlasso1$networksize,HGlasso1$logliks, labels = paste0(HGlasso1$sum.TFs," ",HGlasso1$lambda1) , pos = 1,col = set1[3])
text(HGlasso2$networksize,HGlasso2$logliks, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
text(HGlasso3$networksize,HGlasso3$logliks, labels = paste0(HGlasso1$sum.TFs," ",HGlasso1$lambda1), pos = 4,col = set1[9])
text(SFGlasso1$networksize,SFGlasso1$logliks, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
dev.off()


