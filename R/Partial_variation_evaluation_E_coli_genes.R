######################################################################################
# Partial variation evaluation. 
######################################################################################
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
setwd("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/")
######################################################################################
rm(list = ls())
library(bnlearn)
library(igraph)
library(sparsebnUtils)
library(sparsebn)
library(mvtnorm)

load(file = "results/dataEcv4B6.ext.rda" )
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
###############################################################################
# Load HC Gene data. 
###############################################################################
permused <- 1
# nrs1 <- seq(5450,9950,150)
# nrs2 <- nrs1 + 50
# nrs1 <- seq(0,5500,150)
# nrs2 <- nrs1 + 50
nrs1 <- seq(0,9950,150)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("Ecv4B6.ext_hc",permused,"_")
  hc_genes_list <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused), full.names = T, pattern = pattern)
  hc_genes_names <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused), pattern = pattern)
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
rm(list = names(hc_genes_networks))
genesizes <- sapply(hc_genes_networks,narcs)
hc_genes <- hc_genes_networks[order(genesizes)]
nedges_genes_hc <- sapply(hc_genes, narcs)

rm(hc_genes_networks)
####################################################################################
# hc genes iteration analyse
####################################################################################3
hc_genes_fits <- lapply(hc_genes, bn.fit, data = scaledEcv4B6.ext)
####################################################################################
# Moral networks
####################################################################################
morals <- lapply(hc_genes, moral)
nedgesmorals <- sapply(morals, narcs)
igraphs.morals<- lapply(morals, function(x)as.undirected(igraph.from.graphNEL(as.graphNEL(x))))
adj_igraphs.morals <- lapply(igraphs.morals, as_adjacency_matrix)
#################################################################################
# Bayesian iteration Networks converted to Coviariance/precision matrix networks
#################################################################################
NELS_hc1_genes <- lapply(hc_genes_fits,as.graphNEL)
rm(hc_genes_fits)
edgelistssparse_hc1_genes <- lapply(NELS_hc1_genes,as.edgeList)
rm(NELS_hc1_genes)
sparsedata_Ecv4B6.ext <- sparsebnData(scaledEcv4B6.ext, type = "continuous")



inv_cov_mat <- function(coefs, vars){
  # Checks: nrow = ncol
  pp <- nrow(coefs)
  identity_mat <- Matrix::Diagonal(pp, rep(1, pp))
  (identity_mat - coefs) %*% Matrix::solve(vars) %*% Matrix::t(identity_mat - coefs)
}

# Precisions
fitteddags_hc1_genes <- lapply( X = edgelistssparse_hc1_genes, 
                                function(x) {y <- estimate.parameters(x, data = sparsedata_Ecv4B6.ext)
                                colnames(y$coefs) <- rownames(y$coefs)<- rownames(y$vars) <- colnames(y$vars) <- names(sparsedata_Ecv4B6.ext$data)
                                return(y)}
                                )
PRECS_hc1_genes <- lapply(X = fitteddags_hc1_genes, FUN = function(x) inv_cov_mat(Matrix::Matrix(x$coefs), Matrix::Matrix(x$vars)))
rm(fitteddags_hc1_genes)
PRECS_hc1_genes$Ecv4B6.ext_hc1_0_50i
precmats_hc1_genes <- lapply(PRECS_hc1_genes, as.matrix)
precmats_hc1_genes$Ecv4B6.ext_hc1_0_50i
rm(PRECS_hc1_genes)
# Partvars
f <- function(r,c,m){-m[r,c]/sqrt(m[r,r]*m[c,c])}
Vecf <- Vectorize(f,vectorize.args = c('r','c'),USE.NAMES = TRUE)
colnames(precmats_hc1_genes$Ecv4B6.ext_hc1_0_50i)
PartVarsHCtoPN_genes <- lapply(precmats_hc1_genes, function(m) {y <- outer(1:nrow(m),1:ncol(m),Vecf,m)
                                                                rownames(y)<-colnames(y) <- rownames(m)
                                                                return(y)})
rm(precmats_hc1_genes)
save(PartVarsHCtoPN_genes, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/partvars/PartVarsHCtoPN_genes.rda")
#edgesprecsIT<- lapply(precmats_hc1_genes, function(x){ diag(x) <- 0; x[abs(x) != 0] <- 1; return(x)})
load(file = "results/partvars/PartVarsHCtoPN_genes.rda")
adjacency_partvar_hc_graphs<- lapply(PartVarsHCtoPN_genes, function(x){ diag(x) <- 0; x[abs(x) != 0] <- 1; return(x)})
partvar_hc_graphs_unweighted <- lapply(adjacency_partvar_hc_graphs, graph_from_adjacency_matrix, mode = "undirected", diag = FALSE, weighted = NULL)
adj_partvar_hc_graphs <- lapply(partvar_hc_graphs_unweighted,as_adjacency_matrix)

all.equal(adj_partvar_hc_graphs,adj_igraphs.morals)
all.equal(partvar_hc_graphs_unweighted[[1]],igraphs.morals[[1]])


all.equal(as_adjacency_matrix(igraphs.morals[[1]]), as_adjacency_matrix(partvar_hc_graphs$Ecv4B6.ext_hc1_0_50i_PN50))
all.equal(as_adjacency_matrix(igraphs.morals[[1]]), adjacency_partvar_hc_graphs[[1]])


partvar_hc_graphs <- lapply(PartVarsHCtoPN_genes, graph_from_adjacency_matrix, mode = "undirected", diag = FALSE, weighted = TRUE)
# rm(PartVarsHCtoPN_genes)
nedgespartvar_hc_graphs<- sapply(partvar_hc_graphs, function(x) length(E(x)))
names(partvar_hc_graphs) <- mapply(function(x,y)paste0(x,"_PN",y),x = names(partvar_hc_graphs),y = nedgespartvar_hc_graphs)
all.equal(nedgesmorals,nedgespartvar_hc_graphs)
#############################################################################
# glasso standaard
#############################################################################
Treshds_GL <- rev(seq(0.6,0.99,0.01))
TreshdstoGrep_GL <- paste0("rho_",Treshds_GL,".")

pattern <- paste0("ECV4B6.ext_glasso_")
glasso_genes_list <- list.files(paste0("../Data/Ecoli_glasso/corECV4B6.ext.pearson"), full.names = T, pattern = pattern)
glasso_genes_names <- list.files(paste0("../Data/Ecoli_glasso/corECV4B6.ext.pearson"), pattern = pattern)
glasso_genes_names <- gsub(".rda", "",glasso_genes_names)

glasso_genes_networks <- list()

sub_glasso_genes_indexes <- unlist(sapply(TreshdstoGrep_GL,function(x)grep(pattern =x ,glasso_genes_list, fixed = TRUE)))

for (i in 1:length(sub_glasso_genes_indexes)){
  j <- sub_glasso_genes_indexes[i]
  object <- get(load(glasso_genes_list[j]))
  glasso_genes_networks[[i]] <- object
}

names(glasso_genes_networks) <- glasso_genes_names[sub_glasso_genes_indexes]
rm(list = names(glasso_genes_networks))
# M <- colMeans(scaledEcv4B6.ext)
corEcv4B6.ext <- cor(scaledEcv4B6.ext)
glasso_genes_pmats <- lapply(glasso_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)})
gl_setnames  <-function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)}
rm(glasso_genes_networks)
glasso_genes_partvarmats <- lapply(glasso_genes_pmats, function(m) {y <- outer(1:nrow(m),1:ncol(m),Vecf,m)
rownames(y)<-colnames(y) <- colnames(m)
return(y)})
save(glasso_genes_partvarmats, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/partvars/glasso_genes_partvarmats.rda")
rm(glasso_genes_pmats)
load(file = "results/partvars/glasso_genes_partvarmats.rda")
partvar_glasso_graphs <- lapply(glasso_genes_partvarmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",diag = FALSE, weighted = TRUE))
round(E(partvar_glasso_graphs$ECV4B6.ext_glasso_2377.5_rho_0.81)$weight,4)
nedgespartvar_glasso_graphs <- sapply(partvar_glasso_graphs,function(x)length(E(x)))

###############################################################################
# Load Glasso hub Gene data. 
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso
###############################################################################
l2 <- 0.95
l3 <- 7

l2 <- "l1"
l3 <- 10

Treshds_HGL <- round(rev(seq(0.6,0.98,0.02)),2)
# Treshds_HGL <- round(rev(seq(0.6,0.7,0.02)),2)
TreshdstoGrep_HGL <- paste0("l1_",Treshds_HGL,"_")
pattern <- paste0("_hglasso_")
hglasso_genes_list <- list.files(paste0("../Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_",l2,"_l3_",l3), full.names = T)
hglasso_genes_names <- list.files(paste0("../Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_",l2,"_l3_",l3), pattern = pattern)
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
rm(hglasso_genes_networks)

hglasso_genes_partvarmats <- lapply(hglasso_genes_pmats, function(m) {y <- outer(1:nrow(m),1:ncol(m),Vecf,m)
rownames(y)<-colnames(y) <- colnames(m)
return(y)})

assign(paste0("hglasso_genes_partvarmats_l2_",l2,"_l3_",l3),hglasso_genes_partvarmats)
save(list = paste0("hglasso_genes_partvarmats_l2_",l2,"_l3_",l3), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/partvars/hglasso_genes_partvarmats_l2_",l2,"_l3_",l3,".rda"))

rm(hglasso_genes_pmats)
partvar_hglasso_graphs <- lapply(hglasso_genes_partvarmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",diag = FALSE,add.colnames = NULL, weighted = TRUE))
nedgespartvar_hglasso_graphs <- sapply(partvar_hglasso_graphs,function(x)length(E(x)))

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
glasso_sf_genes_list <- list.files(paste0("../Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree"), full.names = T, pattern = pattern)
glasso_sf_genes_names <- list.files(paste0("../Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree"), pattern = pattern)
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
rm(list = names(glasso_sf_genes_networks))
glasso_sf_genes_pmats <- lapply(glasso_sf_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)})
rm(glasso_sf_genes_networks)
glasso_sf_genes_partvarmats <- lapply(glasso_sf_genes_pmats, function(m) {y <- outer(1:nrow(m),1:ncol(m),Vecf,m)
rownames(y)<-colnames(y) <- colnames(m)
return(y)})

save(glasso_sf_genes_partvarmats, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/partvars/glasso_sf_genes_partvarmats.rda")
load(file = "results/partvars/glasso_sf_genes_partvarmats.rda")

rm(glasso_sf_genes_pmats)
partvar_glasso_sf_graphs <- lapply(glasso_sf_genes_partvarmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",diag = FALSE,add.colnames = NULL, weighted = TRUE))
nedgespartvar_glasso_sf_graphs <- sapply(partvar_glasso_sf_graphs,function(x)length(E(x)))
##################################################################################################
# Plot
##################################################################################################
library("RColorBrewer")
colr <- brewer.pal(12,"Paired")[c(12,11)]
colo <- brewer.pal(12,"Paired")[c(10,9)]
colp <- brewer.pal(12,"Paired")[c(8,7)]
colg1 <-brewer.pal(12,"Paired")[c(6,5)]
colg2 <-brewer.pal(12,"Paired")[c(4,3)]
colb <- brewer.pal(12,"Paired")[c(2,1)]

PartVarsZeroD <- lapply(glasso_genes_partvarmats, function(x){ diag(x) <- 0 ;return(x)})
PartVarsPlus <- lapply(PartVarsZeroD, function(x)x[x>0])
MaxPartVarsPlus <- sapply(PartVarsPlus, function(x)x[which(x==max(x))][[1]] )
PartVarsMin <- lapply(PartVarsZeroD, function(x)x[x<0])
MinPartVarsMin <- sapply(PartVarsMin, function(x)x[which(x==min(x))])
warnings()
yeGLmin <- lapply(X = PartVarsMin, function(pmat) sum(pmat)/length(pmat))
yeGLplus <- lapply(X = PartVarsPlus, function(pmat) sum(pmat)/length(pmat))

PartVarsZeroD_hub <- lapply(hglasso_genes_partvarmats, function(x){ diag(x) <- 0 ;return(x)})
PartVarsPlus_hub <- lapply(PartVarsZeroD_hub, function(x)x[x>0])
MaxPartVarsPlus_hub <- sapply(PartVarsPlus_hub, function(x)x[which(x==max(x))][[1]] )
PartVarsMin_hub <- lapply(PartVarsZeroD_hub, function(x)x[x<0])
MinPartVarsMin_hub <- sapply(PartVarsMin_hub, function(x)x[which(x==min(x))][1])
warnings()
yeGLmin_hub <- lapply(X = PartVarsMin_hub, function(pmat) sum(pmat)/length(pmat))
yeGLplus_hub <- lapply(X = PartVarsPlus_hub, function(pmat) sum(pmat)/length(pmat))

# glassolist.sf$
# PartVars_sf$glasso_sf_3192_alpha_0.23_it_2
# PartVars_sf[[10]]
# PartVarsZeroD_sf[[10]]
PartVarsZeroD_sf <- lapply(glasso_sf_genes_partvarmats, function(x){ diag(x) <- 0 ;return(x)})
PartVarsPlus_sf <- lapply(PartVarsZeroD_sf, function(x)x[x>0])
MaxPartVarsPlus_sf <- sapply(PartVarsPlus_sf, function(x)x[which(x==max(x))] )
PartVarsMin_sf <- lapply(PartVarsZeroD_sf, function(x)x[x<0])
MinPartVarsMin_sf <- sapply(PartVarsMin_sf, function(x)x[which(x==min(x))][1])
warnings()
yeGLmin_sf <- lapply(X = PartVarsMin_sf, function(pmat) sum(pmat)/length(pmat))
yeGLplus_sf <- lapply(X = PartVarsPlus_sf, function(pmat) sum(pmat)/length(pmat))

PartVarsHCtoPNZeroD <- lapply(PartVarsHCtoPN_genes, function(x){ diag(x) <- 0 ;return(x)})
PartVarsHCtoPNPlus <- lapply(PartVarsHCtoPNZeroD, function(x)x[x>0])
MaxPartVarsHCtoPNPlus <- sapply(PartVarsHCtoPNPlus, function(x)x[which(x==max(x))][[1]], simplify = TRUE)
PartVarsHCtoPNMin <- lapply(PartVarsHCtoPNZeroD, function(x)x[x<0])
MinPartVarsHCtoPNPlus <- sapply(PartVarsHCtoPNMin, function(x)x[which(x==min(x))][[1]],simplify = TRUE)
yeHCtoPNmin <- lapply(X = PartVarsHCtoPNMin, function(pmat) sum(pmat)/length(pmat))
yeHCtoPNplus <- lapply(X = PartVarsHCtoPNPlus, function(pmat) sum(pmat)/length(pmat))


PartVarsHC_eBIC_PNtoPN
nedgesprecs_hc_eBIC_PN

xeGL <- nedgespartvar_glasso_graphs
xeGLhub <- nedgespartvar_hglasso_graphs
xeGLsf <- nedgespartvar_glasso_sf_graphs
xeHCtoPN <- nedgespartvar_hc_graphs


par(mar = c(5,4.8,4,2)+0.1)
cexsize = 1.5
cexsizeaxis = 1.5
cexsizelab = 2
cexsizemain = 2
linewidth = 2

plot(xeHCtoPN,yeHCtoPNplus, 
     xlab = "number of edges |E|", 
     ylab = expression(paste("partial variation (",rho,"+) and (",rho,"-)")),
     main = expression(paste("Mean and max partial variation ",(Rho))),
     xlim = c(0,10000),
     # ylim = c(-0.4,0.6), 
     ylim = c(-1,1),
     col = colo[1],pch = 18, cex = cexsize, cex.lab = cexsizelab, cex.main = cexsizemain, cex.axis = cexsizeaxis)
points(xeHCtoPN,yeHCtoPNmin,col = colo[1],pch = 18,cex = cexsize)
points(xeGL,yeGLmin,col = colg1[1],pch = 18, cex =cexsize)
points(xeGL,yeGLplus, col = colg1[1], pch = 18, cex = cexsize)
points(xeGLhub, yeGLplus_hub, col = "black", pch = 18, cex = cexsize)
points(xeGLhub, yeGLmin_hub, col = "black", pch = 18, cex = cexsize)
points(xeGLsf, yeGLplus_sf, col = "blue", pch = 18, cex = cexsize)
points(xeGLsf, yeGLmin_sf, col = "blue", pch = 18, cex = cexsize)
# points(xeHC_eBIC_PNtoPN,yeHC_eBIC_PNtoPNplus,col = "pink",pch = 4, cex = cexsize)
# points(xeHC_eBIC_PNtoPN,yeHC_eBIC_PNtoPNmin,col = "pink",pch = 4)
lines(xeHCtoPN,MaxPartVarsHCtoPNPlus,col = colo[1],lty = 2, lwd = 3)
lines(xeHCtoPN,MinPartVarsHCtoPNPlus,col = colo[1],lty = 2, lwd = 3)
lines(xeGL[order(xeGL)],MaxPartVarsPlus[order(xeGL)],col =colg1[1],lty = 2, lwd = 3)
lines(xeGL[order(xeGL)],MinPartVarsMin[order(xeGL)],col =colg1[1],lty = 2, lwd = 3)
lines(xeGLhub[order(xeGLhub)],MaxPartVarsPlus_hub[order(xeGLhub)],col ="black",lty = 2, lwd = 3)
lines(xeGLhub[order(xeGLhub)],MinPartVarsMin_hub[order(xeGLhub)],col = "black",lty = 2, lwd = 3)
lines(xeGLsf[order(xeGLsf)],MaxPartVarsPlus_sf[order(xeGLsf)],col ="blue",lty = 2, lwd = 3)
lines(xeGLsf[order(xeGLsf)],MinPartVarsMin_sf[order(xeGLsf)],col = "blue",lty =2, lwd = 3)
# points(xeGLsf,MaxPartVarsPlus_sf,col ="blue",lty = 3, lwd = 3)
# points(xeGLsf,MinPartVarsMin_sf,col = "blue",lty = 3, lwd = 3)
# lines(xeHC_eBIC_PNtoPN,MaxPartVarsHC_eBIC_PNtoPNPlus,col = "pink",lty = 2)
# lines(xeHC_eBIC_PNtoPN,MinPartVarsHC_eBIC_PNtoPNPlus,col = "pink",lty = 2)

legend("bottomright", c("Hillclimb", "Glasso"),bty = "n", lty = c(2,2),lwd = c(3,3), pch = c(18,18), cex =cexsize,col =c(colo[1],colg1[1]), merge = FALSE, horiz = TRUE)
legend("bottomright", c("Hillclimb", "Glasso","HGlasso"),bty = "n", lty = c(2,2,2),lwd = c(3,3,3), pch = c(18,18,18), cex =1.5,col =c(colo[1],colg1[1],"black"), merge = FALSE,horiz = TRUE)
legend("bottomright", c("Hillclimb", "Glasso","SFGlasso"),bty = "n", lty = c(2,2,2),lwd = c(3,3,3), pch = c(18,18,18), cex =1.5,col =c(colo[1],colg1[1],"blue"), merge = TRUE,horiz = TRUE)
dev.off()
