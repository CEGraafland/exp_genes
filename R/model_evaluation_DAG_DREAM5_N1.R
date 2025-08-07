# DAG results
rm(list = ls())
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
###############################################################################
load("data/initial_data/DREAM5.N1.goldstandard.A.rda")
load("data/initial_data/DREAM5.N1.data.A.rda")
load("data/initial_data/TFset.N1.A.rda")
#edgelist_DREAM5.N1_gold <-DREAM5.N1.goldstandard.A[which(DREAM5.N1.goldstandard.A$V3 == 1),]
#save(edgelist_DREAM5.N1_gold, file = "data/initial_data/edgelist_DREAM5.N1_gold.rda")
table(DREAM5.N1.goldstandard.A[,3])

load(file = "data/initial_data/edgelist_DREAM5.N1_gold.rda")
str(edgelist_DREAM5.N1_gold)

edgelist_tocompare <- as.matrix(edgelist_DREAM5.N1_gold[,1:2])
nrow(edgelist_tocompare)

names.tfset.given <- as.character(TFset.N1.A[,1])
amount.tfset.given <-length(names.tfset.given)
names.TFs.game <-levels(factor(DREAM5.N1.goldstandard.A$V1))
names.tfset.notingame <-setdiff(names.tfset.given,names.TFs.game)
amount.tfset.notingame <-length(names.tfset.notingame)

names.genes.game<-levels(factor(DREAM5.N1.goldstandard.A$V2))
amount.genes.game <- length(names.genes.game)
names.genes.data <-names(DREAM5.N1.data.A)
amount.genes.data <-ncol(DREAM5.N1.data.A)

samplesize <- nrow(DREAM5.N1.data.A)


# all TFs have a data row:
setdiff(names.tfset.given,names.genes.data)

names.genes.notingame <-setdiff(names.genes.data,names.genes.game)
amount.genes.notingame <-(length(names.genes.notingame))
# all TFs not in game are not target genes:
setdiff(names.tfset.notingame,names.genes.notingame)

amount.interactions.game<- nrow(DREAM5.N1.goldstandard.A)
amount.interaction.possible<-length(names.tfset.given)*(amount.genes.data-1)
amount.interactions.game2 <-(amount.tfset.given-amount.tfset.notingame)*(amount.genes.data-amount.genes.notingame-1)
(195-17)*(1643-78-1)
1643 - 78 - 17
all.equal(amount.interactions.game, amount.interactions.game2)
###############################################################################
# Load DREAM5 N1. HC Gene data. 
###############################################################################
library(bnlearn)
library(igraph)
permused <- 1
# howmany <- 40
# nrs1 <- seq(0,9950,150)
# nrs2 <- nrs1 + 50
nrs1 <- seq(5450,9950,150)
nrs2 <- nrs1 + 50
nrs1 <- seq(0,5500,150)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("DREAM5.N1_hc_",permused,"_")
  hc_genes_list <- list.files(paste0("data/hciterations/perm",permused), full.names = T, pattern = pattern)
  hc_genes_names <- list.files(paste0("data/hciterations/perm",permused), pattern = pattern)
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
#HC.ECOLI.igraphs <- lapply(HC.ECOLI.morals, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))

HC.ECOLI.hubscore <- sapply(HC.ECOLI.dag.igraphs,function(x) hub_score(x)$value)
HC.ECOLI.nodes <- lapply(hc_genes,nodes)
HC.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)bnlearn::degree(y,nodes)), x = HC.ECOLI.nodes, y = hc_genes,SIMPLIFY  = FALSE)
HC.ECOLI.sum.degrees <- sapply(HC.ECOLI.degrees,sum)
HC.ECOLI.max.degrees <- sapply(HC.ECOLI.degrees,max)
HC.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HC.ECOLI.nodes,y = HC.ECOLI.degrees, SIMPLIFY = FALSE)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("data/initial_data/TFset.N1.A.rda")

sum(HC.ECOLI.connected.nodes[[2]]%in%TFset.N1.A[,1])
# TFs
HC.ECOLI.sum.TFs <- sapply(HC.ECOLI.connected.nodes, function(x) sum(x%in%TFset.N1.A[,1]))
# General # DEZE CHECKENN!!!
HC.ECOLI.sum.connected.nodes <- sapply(HC.ECOLI.connected.nodes, function(x) length(x))


HC.ECOLI.mean.degrees<- HC.ECOLI.sum.degrees/HC.ECOLI.sum.connected.nodes

load("data/initial_data/DREAM5.N1.goldstandard.A.rda")
#edgelist_DREAM5.N1_gold <-DREAM5.N1.goldstandard.A[which(DREAM5.N1.goldstandard.A$V3 == 1),]
#save(edgelist_DREAM5.N1_gold, file = "data/initial_data/edgelist_DREAM5.N1_gold.rda")

HC.ECOLI.edgelists <- lapply(HC.ECOLI.dag.igraphs, function(x) as_edgelist(x))
# HERE ARE EDGECOMPARISONS GENERATED
#HC.ECOLI.edgecomparisons <-lapply(HC.ECOLI.edgelists, function(z)apply(edgelist_tocompare,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
#assign(paste0("DREAM5.N1_HC.ECOLI.dag.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), HC.ECOLI.edgecomparisons)
#save(list = paste0("DREAM5.N1_HC.ECOLI.dag.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.dag.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

# Hier verder gaan. 
# HC.ECOLI.edgecomparisons <- DREAM5.N1_HC.ECOLI.edgecomparisons_5450_10000
HC.ECOLI.edgecomparisons <- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.dag.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda")))
HC.ECOLI.amount.edges <- sapply(HC.ECOLI.edgecomparisons,sum)

# Check how many Transcription Factor - Transcription Factor or Transcription FActor - target genes are in edgelist.
TFgenenames.vec <- names.tfset.given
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



HC.ECOLI.FPs <- nedgesdags - HC.ECOLI.amount.edges
HC.ECOLI.FNs <- nrow(edgelist_tocompare)-HC.ECOLI.amount.edges


#HC.ECOLI.TNs <- amount.interactions.game - nrow(edgelist_tocompare)

HC.ECOLI.TNs <-amount.interactions.game - nrow(edgelist_tocompare) - HC.ECOLI.amount.edges

HC.ECOLI.recall.2 <- HC.ECOLI.amount.edges / nrow(edgelist_tocompare)
HC.ECOLI.precision.2 <- HC.ECOLI.amount.edges/(HC.ECOLI.amount.edges+HC.ECOLI.FPs.2)
HC.ECOLI.FPr.2 <- HC.ECOLI.FPs.2/(amount.interactions.game - nrow(edgelist_tocompare))
HC.ECOLI.TPr.2 <- HC.ECOLI.recall.2


HC.ECOLI.recall <- HC.ECOLI.amount.edges / nrow(edgelist_tocompare)
HC.ECOLI.precision <- HC.ECOLI.amount.edges/(HC.ECOLI.amount.edges+HC.ECOLI.FPs)
HC.ECOLI.FPr <- HC.ECOLI.FPs/(amount.interactions.game - nrow(edgelist_tocompare))
HC.ECOLI.TPr <- HC.ECOLI.recall


# HERE ARE RESULTS GENERATED 
assign(paste0("DREAM5.N1_HC.ECOLI.dag.results_",nrs1[1],"_",nrs2[length(nrs2)]), 
       data.frame(networksize = nedgesdags, 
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
save(list = paste0("DREAM5.N1_HC.ECOLI.dag.results_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.dag.results_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

##########################################################################
#
##########################################################################
library(RColorBrewer)
display.brewer.all(type = "qual")
set1 <- brewer.pal(9,"Set1")

HC1a<- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.dag.results_0_5450.rda")))
HC1b<- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.dag.results_5450_10000.rda")))
HC1 <- HC1a
HC1 <- rbind(HC1a,HC1b)

Glasso1 <-get(load("results_DREAM5N1/DREAM5.N1_Glasso.ECOLI.results_0.99_0.4.rda"))
HGlasso1 <- get(load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.results_l1_0.98_0.4_l2_l1_l3_10.rda"))
#HGlasso1 <- rbind(Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10,Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.7_0.6_l2_l1_l3_10)
HGlasso1$lambda1 <- get(load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_0.98_0.4_l2_l1_l3_10.rda"))
#HGlasso3 <- rbind(Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7,Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.7_0.6_l2_0.95_l3_7)
HGlasso3<- get(load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.results_l1_0.87_0.41_l2_0.95_l3_7.rda"))
HGlasso3$lambda1 <- get(load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_0.87_0.41_l2_0.95_l3_7.rda"))
#HGlasso2 <- Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1min002_l3_7
#HGlasso4 <- Ecv4B6.ext_HGlasso.ECOLI.results_l1_0.9_l2_0.61_0.55_l3_14
SFGlasso1 <- get(load("results_DREAM5N1/DREAM5.N1_Glasso_sf.ECOLI.results_alpha_0.44_0.22_it_1.rda"))

plot(HGlasso1$lambda1, HGlasso1$amount.true.edges)
points(HGlasso3$lambda1, HGlasso3$amount.true.edges,col = "orange")

##############################################################################################
# Plot network size versus amount of true edges in EdgerulonDB, text = sum.TFs only varying l1
##############################################################################################
plotname <- "figs_DREAM5N1/DREAM5N1_TP_TFs_vs_size_dag.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$networksize,HC1$amount.true.edges, 
     xlim = c(0,5500),
     ylim = c(0,750),
     xlab = "size |E|", ylab = "True positive edges (TPs)", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$networksize,Glasso1$amount.true.edges,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$amount.true.edges, col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$amount.true.edges, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$amount.true.edges, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$amount.true.edges, col = set1[2], pch = 19)

text(HC1$networksize,HC1$amount.true.edges, labels = HC1$sum.TFs, col = set1[4],pos = 3)
text(Glasso1$networksize,Glasso1$amount.true.edges,labels = Glasso1$sum.TFs, col = set1[1], pos = 3)
text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$sum.TFs , pos = 2,col = set1[3])
#text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$lambda1 , pos = 3,col = set1[3])
text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$sum.TFs, pos = 4,col = set1[9])
#text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$lambda1, pos = 2,col = set1[9])
text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
legend("topleft", bty = "o", col = set1[c(4,1,3,9,2)],pch = 19,legend = c("HC",
                                                                          expression(paste("Glasso ",lambda, " in {", .99,",",.4,"}")),
                                                                          expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.4,"} ; ",lambda,3," = ",10)),
                                                                          #expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                          expression(paste("HGlasso ",lambda,1, " in {",.88,",",.4,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                          expression(paste("SFGlasso ",alpha, " in {",.44,",",.22,"}"))))
dev.off()

##############################################################################################
# Plot network size versus amount of true edges in EdgerulonDB, text = sum.TFs only varying l1
##############################################################################################
plotname <- "figs_DREAM5N1/DREAM5N1_TP2_TFs_vs_size2_dag.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$networksize.2,HC1$amount.true.edges, 
     xlim = c(0,1400),
     #ylim = c(0,4012),
     xlab = "size |E|", ylab = "True positive edges (TPs)", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$networksize.2,Glasso1$amount.true.edges,col = set1[1],pch = 19)
points(HGlasso1$networksize.2,HGlasso1$amount.true.edges, col = set1[3],pch = 19)
#points(HGlasso2$networksize.2,HGlasso2$amount.true.edges, col = set1[5],pch= 19)
points(HGlasso3$networksize.2,HGlasso3$amount.true.edges, col = set1[9], pch = 19)
#points(SFGlasso1$networksize.2,SFGlasso1$amount.true.edges, col = set1[2], pch = 19)

text(HC1$networksize.2,HC1$amount.true.edges, labels = HC1$sum.TFs, col = set1[4],pos = 3)
text(Glasso1$networksize.2,Glasso1$amount.true.edges,labels = Glasso1$sum.TFs, col = set1[1], pos = 3)
text(HGlasso1$networksize.2,HGlasso1$amount.true.edges, labels = HGlasso1$sum.TFs , pos = 2,col = set1[3])
#text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$lambda1 , pos = 3,col = set1[3])
#text(HGlasso2$networksize.2,HGlasso2$amount.true.edges, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
text(HGlasso3$networksize.2,HGlasso3$amount.true.edges, labels = HGlasso3$sum.TFs, pos = 4,col = set1[9])
#text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$lambda1, pos = 2,col = set1[9])
#text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
legend("bottomright", bty = "o", col = set1[c(4,1,3,9,2)],pch = 19,legend = c("HC",
                                                                          expression(paste("Glasso ",lambda, " in {", .99,",",.4,"}")),
                                                                          expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.4,"} ; ",lambda,3," = ",10)),
                                                                          #expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                          expression(paste("HGlasso ",lambda,1, " in {",.88,",",.4,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                          expression(paste("SFGlasso ",alpha, " in {",.44,",",.22,"}"))))
dev.off()


#
##############################################################################################
# Plot precision, recall.  in DREAM5N1, text = sum.TFs only varying l1
##############################################################################################
plotname <- "figs_DREAM5N1/DREAM5N1_Precision_Recall_vs_size_dag.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$recall,HC1$precision, 
     xlim = c(0,0.165),
     ylim = c(0,0.30),
     xlab = "recall", ylab = "precision", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$recall,Glasso1$precision,col = set1[1],pch = 19)
points(HGlasso1$recall,HGlasso1$precision, col = set1[3],pch = 19)
#points(HGlasso2$false.pos.rate,HGlasso2$true.pos.rate, col = set1[5],pch= 19)
points(HGlasso3$recall,HGlasso3$precision, col = set1[9], pch = 19)
points(SFGlasso1$recall,SFGlasso1$precision, col = set1[2], pch = 19)

text(HC1$recall,HC1$precision, labels = HC1$networksize, col = set1[4],pos = 3)
text(Glasso1$recall,Glasso1$precision,labels = Glasso1$networksize, col = set1[1], pos = 3)
#text(HGlasso1$false.pos.rate,HGlasso1$true.pos.rate, labels = HGlasso1$networksize , pos = 1,col = set1[3])
#text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$lambda1 , pos = 3,col = set1[3])
#text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
#text(HGlasso3$false.pos.rate,HGlasso3$true.pos.rate, labels = HGlasso3$networksize, pos = 4,col = set1[9])
#text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$lambda1, pos = 2,col = set1[9])
#text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
legend("bottomright", bty = "o", col = set1[c(4,1,3,9,2)],pch = 19,legend = c("HC",
                                                                              expression(paste("Glasso ",lambda, " in {", .99,",",.4,"}")),
                                                                              expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.4,"} ; ",lambda,3," = ",10)),
                                                                              #expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                              expression(paste("HGlasso ",lambda,1, " in {",.88,",",.4,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                              expression(paste("SFGlasso ",alpha, " in {",.44,",",.22,"}"))))
dev.off()
##############################################################################################
# Plot precision.2, recall.2  in DREAM5N1, text = sum.TFs only varying l1
##############################################################################################
plotname <- "figs_DREAM5N1/DREAM5N1_Precision2_Recall2_vs_size_dag.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$recall.2,HC1$precision.2, 
     #xlim = c(0,0.165),
     #ylim = c(0,0.30),
     xlab = "recall", ylab = "precision", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$recall.2,Glasso1$precision.2,col = set1[1],pch = 19)
points(HGlasso1$recall.2,HGlasso1$precision.2, col = set1[3],pch = 19)
#points(HGlasso2$false.pos.rate,HGlasso2$true.pos.rate, col = set1[5],pch= 19)
points(HGlasso3$recall.2,HGlasso3$precision.2, col = set1[9], pch = 19)
#points(SFGlasso1$recall,SFGlasso1$precision, col = set1[2], pch = 19)

text(HC1$recall.2,HC1$precision.2, labels = HC1$networksize.2, col = set1[4],pos = 3)
text(Glasso1$recall.2,Glasso1$precision.2,labels = Glasso1$networksize.2, col = set1[1], pos = 3)
text(HGlasso1$recall.2,HGlasso1$precision.2, labels = HGlasso1$networksize.2 , pos = 1,col = set1[3])
#text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$lambda1 , pos = 3,col = set1[3])
#text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
text(HGlasso3$recall.2,HGlasso3$precision.2, labels = HGlasso3$networksize.2, pos = 4,col = set1[9])
#text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$lambda1, pos = 2,col = set1[9])
#text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
legend("bottomright", bty = "o", col = set1[c(4,1,3,9,2)],pch = 19,legend = c("HC",
                                                                              expression(paste("Glasso ",lambda, " in {", .99,",",.4,"}")),
                                                                              expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.4,"} ; ",lambda,3," = ",10)),
                                                                              #expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                              expression(paste("HGlasso ",lambda,1, " in {",.88,",",.4,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                              expression(paste("SFGlasso ",alpha, " in {",.44,",",.22,"}"))))
dev.off()

##############################################################################################
# Plot true positive rate false positive rate.  in DREAM5N1, text = sum.TFs only varying l1
##############################################################################################
plotname <- "figs_DREAM5N1/DREAM5N1_TPr_FPr_vs_size_dag.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$false.pos.rate,HC1$true.pos.rate, 
     xlim = c(0,0.017),
     ylim = c(0,0.18),
     xlab = "false positive rate", ylab = "true positive rate", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$false.pos.rate,Glasso1$true.pos.rate,col = set1[1],pch = 19)
points(HGlasso1$false.pos.rate,HGlasso1$true.pos.rate, col = set1[3],pch = 19)
#points(HGlasso2$false.pos.rate,HGlasso2$true.pos.rate, col = set1[5],pch= 19)
points(HGlasso3$false.pos.rate,HGlasso3$true.pos.rate, col = set1[9], pch = 19)
points(SFGlasso1$false.pos.rate,SFGlasso1$true.pos.rate, col = set1[2], pch = 19)

text(HC1$false.pos.rate,HC1$true.pos.rate, labels = HC1$networksize, col = set1[4],pos = 3)
text(Glasso1$false.pos.rate,Glasso1$true.pos.rate,labels = Glasso1$networksize, col = set1[1], pos = 3)
#text(HGlasso1$false.pos.rate,HGlasso1$true.pos.rate, labels = HGlasso1$networksize , pos = 1,col = set1[3])
#text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$lambda1 , pos = 3,col = set1[3])
#text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
#text(HGlasso3$false.pos.rate,HGlasso3$true.pos.rate, labels = HGlasso3$networksize, pos = 4,col = set1[9])
#text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$lambda1, pos = 2,col = set1[9])
#text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
legend("bottomright", bty = "o", col = set1[c(4,1,3,9,2)],pch = 19,legend = c("HC",
                                                                              expression(paste("Glasso ",lambda, " in {", .99,",",.4,"}")),
                                                                              expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.4,"} ; ",lambda,3," = ",10)),
                                                                              #expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                              expression(paste("HGlasso ",lambda,1, " in {",.88,",",.4,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                              expression(paste("SFGlasso ",alpha, " in {",.44,",",.22,"}"))))

dev.off()
##############################################################################################
# Plot true positive rate 2 false positive rate 2.  in DREAM5N1, text = sum.TFs only varying l1
##############################################################################################
plotname <- "figs_DREAM5N1/DREAM5N1_TPr2_FPr2_vs_size2_dag.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$false.pos.rate.2,HC1$true.pos.rate.2, 
     xlim = c(0,0.0030),
     #ylim = c(0,0.18),
     xlab = "false positive rate", ylab = "true positive rate", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19, cex.lab = 2)
points(Glasso1$false.pos.rate.2,Glasso1$true.pos.rate.2,col = set1[1],pch = 19)
points(HGlasso1$false.pos.rate.2,HGlasso1$true.pos.rate.2, col = set1[3],pch = 19)
#points(HGlasso2$false.pos.rate,HGlasso2$true.pos.rate, col = set1[5],pch= 19)
points(HGlasso3$false.pos.rate.2,HGlasso3$true.pos.rate.2, col = set1[9], pch = 19)
#points(SFGlasso1$false.pos.rate,SFGlasso1$true.pos.rate, col = set1[2], pch = 19)

text(HC1$false.pos.rate.2,HC1$true.pos.rate.2, labels = HC1$networksize.2, col = set1[4],pos = 3)
text(Glasso1$false.pos.rate.2,Glasso1$true.pos.rate.2,labels = Glasso1$networksize.2, col = set1[1], pos = 3)
text(HGlasso1$false.pos.rate.2,HGlasso1$true.pos.rate.2, labels = HGlasso1$networksize.2 , pos = 1,col = set1[3])
#text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$lambda1 , pos = 3,col = set1[3])
#text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
text(HGlasso3$false.pos.rate.2,HGlasso3$true.pos.rate.2, labels = HGlasso3$networksize.2, pos = 4,col = set1[9])
#text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$lambda1, pos = 2,col = set1[9])
#text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
legend("bottomright", bty = "o", col = set1[c(4,1,3,9,2)],pch = 19,legend = c("HC",
                                                                              expression(paste("Glasso ",lambda, " in {", .99,",",.4,"}")),
                                                                              expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.4,"} ; ",lambda,3," = ",10)),
                                                                              #expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                              expression(paste("HGlasso ",lambda,1, " in {",.88,",",.4,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                              expression(paste("SFGlasso ",alpha, " in {",.44,",",.22,"}"))))

dev.off()


