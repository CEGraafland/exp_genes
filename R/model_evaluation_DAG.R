rm(list = ls())
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
amount.interactions.game <-(173-1)*(1683-1)
###############################################################################
# Load HC Gene data. 
###############################################################################
library(bnlearn)
library(igraph)
permused <- 1
# howmany <- 40
# nrs1 <- seq(0,9950,150)
# nrs2 <- nrs1 + 50
#nrs1 <- seq(5450,9950,150)
#nrs2 <- nrs1 + 50
nrs1 <- seq(0,5500,150)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("Ecv4B6.ext_hc",permused,"_")
  hc_genes_list <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused), full.names = T, pattern = pattern)
  hc_genes_names <- list.files(paste0("../Data/Ecoli_struct/hciterations.ext/perm",permused), pattern = pattern)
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


#HC.ECOLI.morals <- lapply(hc_genes,moral)
#nedgesmorals <- sapply(HC.ECOLI.morals, narcs)
nedgesdags <- sapply(hc_genes,narcs)
HC.ECOLI.dag.igraphs <- lapply(hc_genes, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))
#H

#HC.ECOLI.igraphs <- lapply(HC.ECOLI.morals, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))
HC.ECOLI.hubscore <- sapply(HC.ECOLI.dag.igraphs,function(x) hub_score(x)$value)
HC.ECOLI.nodes <- lapply(hc_genes,nodes)
HC.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)bnlearn::degree(y,nodes)), x = HC.ECOLI.nodes, y = hc_genes,SIMPLIFY  = FALSE)
HC.ECOLI.sum.degrees <- sapply(HC.ECOLI.degrees,sum)
HC.ECOLI.max.degrees <- sapply(HC.ECOLI.degrees,max)
HC.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HC.ECOLI.nodes,y = HC.ECOLI.degrees, SIMPLIFY = FALSE)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("results/TFnames.rda")
load("results/TFgenenames.rda")
load("results/dfconnections.rda")
load("results/edgelistRegulon.m3dnodes.rda")

# TFs
HC.ECOLI.sum.TFs <- sapply(HC.ECOLI.connected.nodes, function(x) sum(x%in%TFgenenames))
# General # DEZE CHECKENN!!!
HC.ECOLI.sum.connected.nodes <- sapply(HC.ECOLI.connected.nodes, function(x) length(x))
dfconnections[2,1]
dfconnections[,1]

HC.ECOLI.mean.degrees<- HC.ECOLI.sum.degrees/HC.ECOLI.sum.connected.nodes

load("results/edgelistRegulon.min.rda")
HC.ECOLI.edgelists <- lapply(HC.ECOLI.dag.igraphs, function(x) as_edgelist(x))
# HERE ARE EDGECOMPARISONS GENERATED
 HC.ECOLI.edgecomparisons <-lapply(HC.ECOLI.edgelists, function(z)apply(edgelistRegulon.min,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
 assign(paste0("Ecv4B6.ext_HC.ECOLI.dag.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), HC.ECOLI.edgecomparisons)
 save(list = paste0("Ecv4B6.ext_HC.ECOLI.dag.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("results/Ecv4B6.ext_HC.ECOLI.dag.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

 
 # HC.ECOLI.edgecomparisons <- Ecv4B6.ext_HC.ECOLI.edgecomparisons_5450_10000
HC.ECOLI.edgecomparisons <- get(load(file = paste0("results/Ecv4B6.ext_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda")))
HC.ECOLI.amount.edges <- sapply(HC.ECOLI.edgecomparisons,sum)


# Check how many Transcription Factor - Transcription Factor or Transcription FActor - target genes are in edgelist.
TFgenenames.vec <- TFgenenames
dim(TFgenenames.vec) <- c(length(TFgenenames.vec),1)
# Check for al start and end nodes of the edgelists if it is a transcription factor
HC.ECOLI.edgeswithTF <-lapply(HC.ECOLI.edgelists, function(z)apply(TFgenenames.vec, MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) x[1] == y||x[2] == y)))
# SUM: 0 = no tf in edge, 1 = 1 tf in edge, 2 = two tfs in edge
HC.ECOLI.amount.TFinedge <- sapply(HC.ECOLI.edgeswithTF, rowSums)
# All edges with 1 or 2 are ok: select them:
HC.ECOLI.whichedgeTF <- sapply(HC.ECOLI.amount.TFinedge, function(x) x>0)
# Make te new edgelists using the selected edges with TFs. 
HC.ECOLI.edgelistswithTF <- mapply(function(x,y) x[y,], x = HC.ECOLI.edgelists, y = HC.ECOLI.whichedgeTF)

# Make the edgelists of TPs 
HC.ECOLI.edgelistsTPs <- mapply(x = HC.ECOLI.edgelists, y = HC.ECOLI.edgecomparisons, FUN = function(x,y) x[as.logical(rowSums(y)),])


# CHECK if indeed edgelists of TPs is in edgelists Retrieved
mapply(x = HC.ECOLI.edgelistsTPs, y =HC.ECOLI.edgelistswithTF, function(x,y) all(x %in% y))



HC.ECOLI.amount.edges.retrieved <-sapply(HC.ECOLI.amount.TFinedge, function(x)sum(x>0))
HC.ECOLI.FPs.2 <- HC.ECOLI.amount.edges.retrieved - HC.ECOLI.amount.edges

HC.ECOLI.FPs <- nedgesmorals - HC.ECOLI.amount.edges
HC.ECOLI.FNs <- nrow(edgelistRegulon.m3dnodes)-HC.ECOLI.amount.edges

#HC.ECOLI.TNs <- amount.interactions.game - nrow(edgelist_tocompare)

amount.interactions.game <-(173-1)*(1683-1)



HC.ECOLI.TNs <-amount.interactions.game - nrow(edgelistRegulon.m3dnodes) - HC.ECOLI.amount.edges

HC.ECOLI.recall.2 <- HC.ECOLI.amount.edges / nrow(edgelistRegulon.m3dnodes)
HC.ECOLI.precision.2 <- HC.ECOLI.amount.edges/(HC.ECOLI.amount.edges+HC.ECOLI.FPs.2)
HC.ECOLI.FPr.2 <- HC.ECOLI.FPs.2/(amount.interactions.game - nrow(edgelistRegulon.m3dnodes))
HC.ECOLI.TPr.2 <- HC.ECOLI.recall.2

HC.ECOLI.recall <- HC.ECOLI.amount.edges / nrow(edgelistRegulon.m3dnodes)
HC.ECOLI.precision <- HC.ECOLI.amount.edges/(HC.ECOLI.amount.edges+HC.ECOLI.FPs)
HC.ECOLI.FPr <- HC.ECOLI.FPs/(amount.interactions.game - nrow(edgelistRegulon.m3dnodes))
HC.ECOLI.TPr <- HC.ECOLI.recall


# HERE ARE RESULTS GENERATED 
assign(paste0("Ecv4B6.ext_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)]), 
       data.frame(networksize = nedgesmorals, 
                  networksize.2 = HC.ECOLI.amount.edges.retrieved,
                  dir.networksize = genesizes ,
                  sum.degrees = HC.ECOLI.sum.degrees, 
                  max.degrees = HC.ECOLI.max.degrees, 
                  sum.TFs = HC.ECOLI.sum.TFs, 
                  sum.connected.nodes = HC.ECOLI.sum.connected.nodes, 
                  amount.true.edges = HC.ECOLI.amount.edges,
                  false.pos.rate = HC.ECOLI.FPr,
                  true.pos.rate = HC.ECOLI.TPr,
                  recall = HC.ECOLI.recall,
                  precision = HC.ECOLI.precision, 
                  false.pos.rate.2 = HC.ECOLI.FPr.2,
                  true.pos.rate.2 = HC.ECOLI.TPr.2,
                  recall.2 = HC.ECOLI.recall.2,
                  precision.2 = HC.ECOLI.precision.2
                  
       ))
save(list = paste0("Ecv4B6.ext_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("results/Ecv4B6.ext_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

# HERE ARE old RESTULTS GENERATED
# assign(paste0("Ecv4B6.ext_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)]), 
#        data.frame(networksize = genesizes, sum.degrees = HC.ECOLI.sum.degrees, max.degrees = HC.ECOLI.max.degrees, sum.TFs = HC.ECOLI.sum.TFs, sum.connected.nodes = HC.ECOLI.sum.connected.nodes, amount.true.edges = HC.ECOLI.amount.edges))
# save(list = paste0("Ecv4B6.ext_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

