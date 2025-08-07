######################################################################################
# Loglikelihood
######################################################################################
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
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
nrs1 <- seq(5450,9950,150)
nrs2 <- nrs1 + 50
nrs1 <- seq(0,5500,150)
nrs2 <- nrs1 + 50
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
# morals <- lapply(hc_genes, moral)
# nedgesmorals <- sapply(morals, narcs)
# points(nedgesmorals,logliks_genes_hc)
# 
# assign(paste0("Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)]), 
#        data.frame(networksize = nedgesmorals, dir.networksize = genesizes, logliks = logliks_genes_hc))
# save(list = paste0("Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.logliks_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

load(file = paste0("results/random_n466_d1683.rda"))
scaledrandom_n466_d1683<- data.frame(scale(random_n466_d1683))

hc_random_list <- list.files(paste0("data/random_hciterations/perm",permused), full.names = T)
hc_random_names <- list.files(paste0("data/random_hciterations/perm",permused))
hc_random_names <- gsub(".rda", "", hc_random_names)

hc_random_networks <- lapply(hc_random_list, function(x)get(load(x)))
names(hc_random_networks) <- hc_random_names

randomsizes <- sapply(hc_random_networks,narcs)
hc_randoms <- hc_random_networks[order(randomsizes)]
rm(hc_random_networks)

# HC.random.bn.igraphs <- lapply(hc_random_networks, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))


hc_random_fits <- lapply(hc_randoms, bn.fit, data = scaledrandom_n466_d1683)

logliks_random_hc <- sapply(X =hc_random_fits, logLik,  data = scaledrandom_n466_d1683)
logliks_random_hc_Ecoli <- sapply(X =hc_random_fits, logLik,  data = scaledEcv4B6.ext)
nedges_randoms_hc <- sapply(hc_randoms, narcs)

points(nedges_randoms_hc, logliks_random_hc,col = "red", xlim = c(0,10000),ylim = c(-2000000,-400000))


plot(nedges_genes_hc, logliks_genes_hc,col = "blue", xlim = c(0,10000),ylim = c(-2000000,-400000),
xlab = "size |E|", ylab = "Loglikelihood", 
main = paste0("dimension = ",ncol(random_n466_d1683), " nodes, samplesize = ",nrow(random_n466_d1683)), 
 pch = 19, cex.lab = 2)
points(nedges_randoms_hc, logliks_random_hc,col = "red", xlim = c(0,10000),ylim = c(-2000000,-400000),pch = 19)


legend("bottomright", bty = "o", col = c("blue","red"),pch = 19,legend = c("BN: HC ECOLI data","RBN: HC Random multinormal i.i.d. variables")
                      )

###############################################################################
# Load HC Train Gene data. 
###############################################################################
permused <- 1
# nrs1 <- seq(5450,9950,150)
# nrs2 <- nrs1 + 50
# nrs1 <- seq(0,5500,150)
# nrs2 <- nrs1 + 50
# nrs1 <- seq(0,9950,150)
# nrs2 <- nrs1 + 50
nrs1 <- seq(0,6250,150)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("Ecv4B6.ext_hc",permused,"_")
  hc_genes_train_list <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused,"train"), full.names = T, pattern = pattern)
  hc_genes_train_names <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused,"train"), pattern = pattern)
  hc_genes_train_names <- gsub(".rda", "", hc_genes_train_names)
  
  hc_genes_train_networks <- list()
  
  sub_hc_genes_train_indexes <- unlist(sapply(SizestoGrep,function(x)grep(pattern =x ,hc_genes_train_list)))
  for (i in 1:length(sub_hc_genes_train_indexes)){
    j <- sub_hc_genes_train_indexes[i]
    object <- get(load(hc_genes_train_list[j]))
    hc_genes_train_networks[[i]] <- object
  }
}

names(hc_genes_train_networks) <- hc_genes_train_names[sub_hc_genes_train_indexes]
train_genesizes <- sapply(hc_genes_train_networks,narcs)
hc_train_genes <- hc_genes_train_networks[order(train_genesizes)]
rm(hc_genes_train_networks)
###############################################################################
# Load HC Test Gene data. 
###############################################################################
permused <- 1
# nrs1 <- seq(5450,9950,150)
# nrs2 <- nrs1 + 50
# nrs1 <- seq(0,5500,150)
# nrs2 <- nrs1 + 50
# nrs1 <- seq(0,9950,150)
# nrs2 <- nrs1 + 50
nrs1 <- seq(0,6250,150)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("Ecv4B6.ext_hc",permused,"_")
  hc_genes_test_list <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused,"test"), full.names = T, pattern = pattern)
  hc_genes_test_names <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused,"test"), pattern = pattern)
  hc_genes_test_names <- gsub(".rda", "", hc_genes_test_names)
  
  hc_genes_test_networks <- list()
  
  sub_hc_genes_test_indexes <- unlist(sapply(SizestoGrep,function(x)grep(pattern =x ,hc_genes_test_list)))
  for (i in 1:length(sub_hc_genes_test_indexes)){
    j <- sub_hc_genes_test_indexes[i]
    object <- get(load(hc_genes_test_list[j]))
    hc_genes_test_networks[[i]] <- object
  }
}

names(hc_genes_test_networks) <- hc_genes_test_names[sub_hc_genes_test_indexes]
test_genesizes <- sapply(hc_genes_test_networks,narcs)
hc_test_genes <- hc_genes_test_networks[order(test_genesizes)]
rm(hc_genes_test_networks)
####################################################################################
# hc genes iteration analyse
####################################################################################3
samplesize <- nrow(scaledEcv4B6.ext)
load(file = "../Data/Ecoli_struct/hciterations.ext/indTRAIN1.Ecv4B6.ext.rda")
traindata <-scaledEcv4B6.ext[indTRAIN1.Ecv4B6.ext,]
indTEST1.Ecv4B6.ext <- (1:samplesize)[-indTRAIN1.Ecv4B6.ext]
testdata <-scaledEcv4B6.ext[indTEST1.Ecv4B6.ext,]

hc_train_genes_fits <- lapply(hc_train_genes, bn.fit, data = traindata)
hc_test_genes_fits <- lapply(hc_test_genes, bn.fit, data = testdata)

logliks_train_genes_hc <- sapply(X = hc_train_genes_fits, logLik,  data = traindata)
nedges_train_genes_hc <- sapply(hc_train_genes, narcs)
logliks_test_genes_hc <- sapply(X = hc_test_genes_fits, logLik,  data = traindata)
nedges_test_genes_hc <- sapply(hc_test_genes, narcs)


plotname <- "figs/entropy/loglikelihood_BN_ECOLI_train1_test1.pdf"
pdf(plotname,height =5, width = 10)
plot(nedges_train_genes_hc, logliks_train_genes_hc,col = "blue", xlim = c(0,7000),
     xlab = "size |E|", ylab = "Loglikelihood", 
     main = paste0("dimension = ",ncol(dataEcv4B6.ext), " nodes, samplesize = ",nrow(dataEcv4B6.ext)), 
     pch = 19, cex.lab = 2)
points(nedges_test_genes_hc, logliks_test_genes_hc,col = "red",pch = 19)


legend("bottomright", bty = "o", col = c("blue","red"),pch = 19,legend = c("BN train: eval. on traindata","BN train: eval. on testdata")
)
dev.off()
