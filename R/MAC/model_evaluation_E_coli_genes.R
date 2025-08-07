###############################################################################
# Load HC Gene data. 
###############################################################################
library(bnlearn)
library(igraph)
permused <- 1
howmany <- 40
nrs1 <- seq(0,1950,50)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("Ecv4B6_hc",permused,"_")
  hc_genes_list <- list.files(paste0("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations/perm",permused), full.names = T, pattern = pattern)
  hc_genes_names <- list.files(paste0("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations/perm",permused), pattern = pattern)
  hc_genes_names <- gsub(".rda", "", hc_genes_names)

  hc_genes_networks <- list()
  
  sub_hc_genes_indexes <- unlist(sapply(SizestoGrep,function(x)grep(pattern =x ,hc_genes_list)))
  # for (i in 1:length(hc_interim_list)){
  # for (i in 1:howmany){
  for (i in 1:length(sub_hc_genes_indexes)){
    j <- sub_hc_genes_indexes[i]
    object <- get(load(hc_genes_list[j]))
    hc_genes_networks[[i]] <- object
  }
}
# names(hc_genes_networks) <- hc_genes_names[1:howmany]
names(hc_genes_networks) <- hc_genes_names[sub_hc_genes_indexes]
genesizes <- sapply(hc_genes_networks,narcs)
hc_genes <- hc_genes_networks[order(genesizes)]
rm(hc_genes_networks)

names(hc_genes)

HC.ECOLI.morals <- lapply(hc_genes,moral)
HC.ECOLI.igraphs <- lapply(HC.ECOLI.morals, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))
HC.ECOLI.nodes <- lapply(HC.ECOLI.morals,nodes)
HC.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)bnlearn::degree(y,nodes)), x = HC.ECOLI.nodes, y = HC.ECOLI.morals,SIMPLIFY  = FALSE)
HC.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HC.ECOLI.nodes,y = HC.ECOLI.degrees)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFnames.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfconnections.rda")

# TFs
lapply(HC.ECOLI.connected.nodes, function(x) sum(x%in%TFgenenames))
# General
lapply(HC.ECOLI.connected.nodes, function(x) sum(x %in% apply(dfconnections[2,], MARGIN = 1,as.character)))
dfconnections[,2]
dfconnections[,1]

load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.rda")
HC.ECOLI.edgelists <- lapply(HC.ECOLI.igraphs, function(x) as_edgelist(x))
HC.ECOLI.edgecomparisons <-lapply(HC.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
save(HC.ECOLI.edgecomparisons, file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HC.ECOLI.edgecomparisons.rda")
HC.ECOLI.amount.edges <- lapply(HC.ECOLI.edgecomparisons,sum)
