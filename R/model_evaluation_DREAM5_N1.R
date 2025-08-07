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


HC.ECOLI.morals <- lapply(hc_genes,moral)
nedgesmorals <- sapply(HC.ECOLI.morals, narcs)
nedgesdags <- sapply(hc_genes,narcs)
HC.ECOLI.dag.igraphs <- lapply(hc_genes, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))
HC.ECOLI.igraphs <- lapply(HC.ECOLI.morals, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))
HC.ECOLI.hubscore <- sapply(HC.ECOLI.igraphs,function(x) hub_score(x)$value)
HC.ECOLI.nodes <- lapply(HC.ECOLI.morals,nodes)
HC.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)bnlearn::degree(y,nodes)), x = HC.ECOLI.nodes, y = HC.ECOLI.morals,SIMPLIFY  = FALSE)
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

HC.ECOLI.edgelists <- lapply(HC.ECOLI.igraphs, function(x) as_edgelist(x))
# HERE ARE EDGECOMPARISONS GENERATED
#HC.ECOLI.edgecomparisons <-lapply(HC.ECOLI.edgelists, function(z)apply(edgelist_tocompare,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
#assign(paste0("DREAM5.N1_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), HC.ECOLI.edgecomparisons)
#save(list = paste0("DREAM5.N1_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

# Hier verder gaan. 
# HC.ECOLI.edgecomparisons <- DREAM5.N1_HC.ECOLI.edgecomparisons_5450_10000
HC.ECOLI.edgecomparisons <- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda")))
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



HC.ECOLI.FPs <- nedgesmorals - HC.ECOLI.amount.edges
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
 assign(paste0("DREAM5.N1_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)]), 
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
 save(list = paste0("DREAM5.N1_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.results_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))

 
 
 plot(HC1$networksize,HC1$amount.true.edges, 
      xlim = c(0,7000),
      #ylim = c(0,150),
      xlab = "size |E|", ylab = "True positive edges (TPs)", 
      # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
      col = set1[4], pch = 19, cex.lab = 2)
 
 plot(genesizes,HC.ECOLI.TNs)
 plot(genesizes, HC.ECOLI.FPs)
 plot(genesizes,HC.ECOLI.amount.edges/(HC.ECOLI.amount.edges+HC.ECOLI.FNs))
 points(genesizes, HC.ECOLI.FPs)
 points(genesizes,HC.ECOLI.amount.edges)
 
 plot(HC.ECOLI.recall,HC.ECOLI.precision)
 plot(HC.ECOLI.FPr,HC.ECOLI.TPr)
###############################################################################
# Load Glasso Normal Gene data. 
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson
###############################################################################
rm(list = ls())
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
library(bnlearn)
library(igraph)

Treshds_GL <- rev(seq(0.4,0.99,0.01))
TreshdstoGrep_GL <- paste0("rho_",Treshds_GL,".")
# TreshdstoGrep_GL <- paste0("rho_",c(0.7,0.8,0.9))
pattern <- paste0("DREAM5.N1_glasso_")
glasso_genes_list <- list.files(paste0("data/DREAM5.N1_glasso_pearson"), full.names = T, pattern = pattern)
glasso_genes_names <- list.files(paste0("data/DREAM5.N1_glasso_pearson"), pattern = pattern)
glasso_genes_names <- gsub(".rda", "",glasso_genes_names)

glasso_genes_networks <- list()

sub_glasso_genes_indexes <- unlist(sapply(TreshdstoGrep_GL,function(x)grep(pattern =x ,glasso_genes_list, fixed = TRUE)))
# for (i in 1:length(hc_interim_list)){
# for (i in 1:howmany){
for (i in 1:length(sub_glasso_genes_indexes)){
  j <- sub_glasso_genes_indexes[i]
  object <- get(load(glasso_genes_list[j]))
  glasso_genes_networks[[i]] <- object
}

names(glasso_genes_networks) <- glasso_genes_names[sub_glasso_genes_indexes]
load("data/initial_data/DREAM5.N1.data.A.rda")
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)

glasso_genes_pmats <- lapply(glasso_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corDREAM5.N1);return(y)})
glasso_genes_rhos <- sapply(glasso_genes_networks, function(x) attr(x, "rho"))

glasso_genes <- lapply(glasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
glassogenesizes <- sapply(glasso_genes,function(x)length(E(x)))
Glasso.ECOLI.hubscore <- sapply(glasso_genes,function(x) hub_score(x)$value)

Glasso.ECOLI.nodes <- lapply(glasso_genes,function(x)names(V(x)))
Glasso.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)igraph::degree(y,nodes),USE.NAMES = FALSE), x = Glasso.ECOLI.nodes, y = glasso_genes,SIMPLIFY  = FALSE)
Glasso.ECOLI.sum.degrees <- sapply(Glasso.ECOLI.degrees,sum)
Glasso.ECOLI.max.degrees <- sapply(Glasso.ECOLI.degrees,max)
Glasso.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = Glasso.ECOLI.nodes,y = Glasso.ECOLI.degrees)
# Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 

load("data/initial_data/TFset.N1.A.rda")



# TFs
Glasso.ECOLI.sum.TFs<-sapply(Glasso.ECOLI.connected.nodes, function(x) sum(x%in%TFset.N1.A[,1]))
# General
Glasso.ECOLI.sum.connected.nodes<- sapply(Glasso.ECOLI.connected.nodes, function(x) length(x))

Glasso.ECOLI.mean.degrees<- Glasso.ECOLI.sum.degrees/Glasso.ECOLI.sum.connected.nodes

load("data/initial_data/edgelist_DREAM5.N1_gold.rda")

Glasso.ECOLI.edgelists <- lapply(glasso_genes, function(x) as_edgelist(x))
# HERE ARE EDGECOMPARISONS GENERATED
# Glasso.ECOLI.edgecomparisons <-lapply(Glasso.ECOLI.edgelists, function(z)apply(edgelist_DREAM5.N1_gold,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
# save(Glasso.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso.ECOLI.edgecomparisons.rda")


edgelist_tocompare <- as.matrix(edgelist_DREAM5.N1_gold[,1:2])

#Glasso.ECOLI.edgecomparisons <- lapply(Glasso.ECOLI.edgelists, function(z)apply(edgelist_tocompare,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
#assign(paste0("DREAM5.N1_Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), Glasso.ECOLI.edgecomparisons)
#save(list = paste0("DREAM5.N1_Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), file = paste0("results_DREAM5N1/DREAM5.N1_Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))


load(file = paste0("results_DREAM5N1/DREAM5.N1_Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))
Glasso.ECOLI.edgecomparisons <- eval(parse(text = paste0("DREAM5.N1_Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)])))
Glasso.ECOLI.amount.edges <- sapply(Glasso.ECOLI.edgecomparisons,sum)

# Check how many Transcription Factor - Transcription Factor or Transcription FActor - target genes are in edgelist.
TFgenenames.vec <- names.tfset.given
dim(TFgenenames.vec) <- c(length(TFgenenames.vec),1)

if(!is.na(x[1])){x[as.logical(rowSums(y)),]} else {NA}

z<- Glasso.ECOLI.edgelists$DREAM5.N1_glasso_0_rho_0.99
y <- TFgenesnames.vec

f <-function(y,z) 
  z
  apply(z, MARGIN = 1, function(x) if(!is.na(x[1])) {x[1] == y||x[2] == y} else {return(array(rep(FALSE,length(y)), dim = c(1,length(y))) )})
f(y,z)

Glasso.ECOLI.edgeswithTF <-lapply(Glasso.ECOLI.edgelists, 
                                  function(z) if(!is.na(z[1])) {w <-apply(TFgenenames.vec, MARGIN = 1, 
                                                    function(y) 
                                                      apply(z, MARGIN = 1, function(x) {x[1] == y||x[2] == y})
                                                             
                                                    );if(is.null(dim(w))){dim(w)<- c(1,nrow(TFgenenames.vec))};return(w) } else {array(rep(FALSE,nrow(TFgenenames.vec)), dim = c(1,nrow(TFgenenames.vec)))})
                                 
Glasso.ECOLI.edgelists$DREAM5.N1_glasso_1_rho_0.98                                       
Glasso.ECOLI.edgeswithTF$DREAM5.N1_glasso_1_rho_0.98

Glasso.ECOLI.amount.TFinedge <- sapply(Glasso.ECOLI.edgeswithTF, rowSums)

Glasso.ECOLI.whichedgeTF <- sapply(Glasso.ECOLI.amount.TFinedge, function(x) x>0)

Glasso.ECOLI.whichedgeTF$DREAM5.N1_glasso_0_rho_0.99
Glasso.ECOLI.edgelists$DREAM5.N1_glasso_0_rho_0.99
# Duurt lang
Glasso.ECOLI.edgelistswithTF <- mapply(function(x,y) if(!is.na(x[1]))x[y,], x = Glasso.ECOLI.edgelists, y = Glasso.ECOLI.whichedgeTF)
#assign(paste0("Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), Glasso.ECOLI.edgelistswithTF)
#save(list = paste0("Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), file = paste0("results/Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))
#Glasso.ECOLI.edgelistswithTF <- get(load(file = paste0("results/Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda")))
# Beter zo

dim(Glasso.ECOLI.edgecomparisons$DREAM5.N1_glasso_0_rho_0.99) <- c(1,length(Glasso.ECOLI.edgecomparisons$DREAM5.N1_glasso_0_rho_0.99))
dim(Glasso.ECOLI.edgecomparisons$DREAM5.N1_glasso_1_rho_0.98) <- c(1,length(Glasso.ECOLI.edgecomparisons$DREAM5.N1_glasso_1_rho_0.98))
Glasso.ECOLI.edgelistsTPs <- mapply(x = Glasso.ECOLI.edgelists, y = Glasso.ECOLI.edgecomparisons, FUN = function(x,y) if(!is.na(x[1])){x[as.logical(rowSums(y)),]} else {NA})

x<-Glasso.ECOLI.edgelists$DREAM5.N1_glasso_0_rho_0.99
  y<-Glasso.ECOLI.edgecomparisons$DREAM5.N1_glasso_0_rho_0.99
x[as.logical(rowSums(y)),]


is.na(x[1])

# CHECK
mapply(x = Glasso.ECOLI.edgelistsTPs, y =Glasso.ECOLI.edgelistswithTF, function(x,y) all(x %in% y))

Glasso.ECOLI.amount.edges.retrieved <-sapply(Glasso.ECOLI.amount.TFinedge, function(x)sum(x>0))

Glasso.ECOLI.FPs.2 <- Glasso.ECOLI.amount.edges.retrieved - Glasso.ECOLI.amount.edges




Glasso.ECOLI.FPs <- glassogenesizes - Glasso.ECOLI.amount.edges
Glasso.ECOLI.FNs <- nrow(edgelist_tocompare) - Glasso.ECOLI.amount.edges

Glasso.ECOLI.TNs <-amount.interactions.game - nrow(edgelist_tocompare) - Glasso.ECOLI.amount.edges

Glasso.ECOLI.recall <- Glasso.ECOLI.amount.edges / nrow(edgelist_tocompare)
Glasso.ECOLI.precision <- Glasso.ECOLI.amount.edges/(Glasso.ECOLI.amount.edges + Glasso.ECOLI.FPs)
Glasso.ECOLI.FPr <- Glasso.ECOLI.FPs/(amount.interactions.game - nrow(edgelist_tocompare))
Glasso.ECOLI.TPr <- Glasso.ECOLI.recall


Glasso.ECOLI.recall.2 <- Glasso.ECOLI.amount.edges / nrow(edgelist_tocompare)
Glasso.ECOLI.precision.2 <- Glasso.ECOLI.amount.edges/(Glasso.ECOLI.amount.edges+Glasso.ECOLI.FPs.2)
Glasso.ECOLI.FPr.2 <- Glasso.ECOLI.FPs.2/(amount.interactions.game - nrow(edgelist_tocompare))
Glasso.ECOLI.TPr.2 <- Glasso.ECOLI.recall.2


assign(paste0("DREAM5.N1_Glasso.ECOLI.results_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), 
       data.frame(networksize = glassogenesizes, 
                  networksize.2 = Glasso.ECOLI.amount.edges.retrieved,
                  sum.degrees = Glasso.ECOLI.sum.degrees, 
                  max.degrees = Glasso.ECOLI.max.degrees, 
                  sum.TFs = Glasso.ECOLI.sum.TFs, 
                  sum.connected.nodes = Glasso.ECOLI.sum.connected.nodes, 
                  amount.true.edges = Glasso.ECOLI.amount.edges, 
                  rho = glasso_genes_rhos,
                  false.pos.rate = Glasso.ECOLI.FPr,
                  true.pos.rate = Glasso.ECOLI.TPr,
                  recall =Glasso.ECOLI.recall,
                  precision = Glasso.ECOLI.precision,
                  false.pos.rate.2 = Glasso.ECOLI.FPr.2,
                  true.pos.rate.2 = Glasso.ECOLI.TPr.2,
                  recall.2 = Glasso.ECOLI.recall.2,
                  precision.2 = Glasso.ECOLI.precision.2
                  
                  ))
save(list = paste0("DREAM5.N1_Glasso.ECOLI.results_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), file = paste0("results_DREAM5N1/DREAM5.N1_Glasso.ECOLI.results_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))

###############################################################################
# Load Glasso hub Gene data 
# varying l1
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso
###############################################################################
rm(list = ls())
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
library(bnlearn)
library(igraph)
# Varying l1
l2 <- 0.95
l3 <- 7
Treshds_HGL <- round(rev(seq(0.41,0.88,0.02)),2)
# Treshds_HGL <- round(rev(seq(0.6,0.7,0.02)),2)
# Treshds_HGL <- round(rev(seq(0.6,0.98,0.02)),2)
TreshdstoGrep_HGL <- paste0("l1_",Treshds_HGL,"_")
# Treshds_HGL <- round(rev(seq(0.6,0.7,0.02)),2)
# Treshds_HGL <- round(rev(seq(0.6,0.98,0.02)),2)
#TreshdstoGrep_HGL <- paste0("l2_",Treshds_HGL,"_")
pattern <- paste0("_hglasso_")
hglasso_genes_list <- list.files(paste0("data/DREAM5.N1_hglasso_pearson/l2_",l2,"_l3_",l3), full.names = T)
hglasso_genes_names <- list.files(paste0("data/DREAM5.N1_hglasso_pearson/l2_",l2,"_l3_",l3), pattern = pattern)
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
order(sapply(hglasso_genes_networks,function(x)x$objective))
assign(paste0("DREAM5.N1_HGlasso.ECOLI.objective_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), sapply(hglasso_genes_networks,function(x)x$objective))

# Quick BIC analysis
# save(list = c("Ecv4B6.ext_HGlasso.ECOLI.objective_l1_0.98_0.7_l2_0.95_l3_7",
# "Ecv4B6.ext_HGlasso.ECOLI.objective_l1_0.98_0.7_l2_l1_l3_10",
# "Ecv4B6.ext_HGlasso.ECOLI.objective_l1_0.98_0.7_l2_l1min002_l3_7"),file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.objectives.rda")

load("data/initial_data/DREAM5.N1.data.A.rda")

load("data/initial_data/DREAM5.N1.data.A.rda")
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
rm(DREAM5.N1.data.A)
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)
rm(scaledDREAM5.N1.data.A)

hglasso_genes_pmats <- lapply(hglasso_genes_networks, function(x) {y <-x$Theta;colnames(y)<-colnames(corDREAM5.N1);return(y)})
rm(corDREAM5.N1)

hglasso_hubnodes <- lapply(hglasso_genes_networks, function(x){x$hubind})
hglasso_lambda1 <- sapply(hglasso_genes_networks, function(x){x$lambda1})
assign(paste0("DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), sapply(hglasso_genes_networks,function(x)x$lambda1))
save(list =paste0("DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

rm(hglasso_genes_networks)

hglasso_genes <- lapply(hglasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
rm(hglasso_genes_pmats)
hglassogenesizes <- sapply(hglasso_genes,function(x)length(E(x)))
HGlasso.ECOLI.hubscore <- sapply(hglasso_genes,function(x) hub_score(x)$value)

HGlasso.ECOLI.nodes <- lapply(hglasso_genes,function(x)names(V(x)))
HGlasso.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)igraph::degree(y,nodes),USE.NAMES = FALSE), x = HGlasso.ECOLI.nodes, y = hglasso_genes,SIMPLIFY  = FALSE)
HGlasso.ECOLI.sum.degrees <- sapply(HGlasso.ECOLI.degrees,sum)
HGlasso.ECOLI.max.degrees <- sapply(HGlasso.ECOLI.degrees,max)
HGlasso.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HGlasso.ECOLI.nodes,y = HGlasso.ECOLI.degrees)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 

load("data/initial_data/TFset.N1.A.rda")



# TFs
HGlasso.ECOLI.sum.TFs<- sapply(HGlasso.ECOLI.connected.nodes, function(x) sum(x%in%TFset.N1.A[,1]))
# General
HGlasso.ECOLI.sum.connected.nodes<- sapply(HGlasso.ECOLI.connected.nodes, function(x) length(x))

HGlasso.ECOLI.mean.degrees<- HGlasso.ECOLI.sum.degrees/HGlasso.ECOLI.sum.connected.nodes

load(file = "data/initial_data/edgelist_DREAM5.N1_gold.rda")
edgelist_tocompare <- as.matrix(edgelist_DREAM5.N1_gold[,1:2])

HGlasso.ECOLI.edgelists <- lapply(hglasso_genes, function(x) as_edgelist(x))
rm(hglasso_genes)
# HGlasso.ECOLI.edgecomparisons <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
# save(HGlasso.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.edgecomparisons.rda")

# HERE ARE EDGECOMPARISONS GENERATED

#apply(edgelist_tocompare,MARGIN = 1, function(y) apply(HGlasso.ECOLI.edgelists[[10]], MARGIN = 1, function(x) all(rev(x) == y)||all(x == y)))

#HGlasso.ECOLI.edgecomparisons <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(edgelist_tocompare,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
#assign(paste0("DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), HGlasso.ECOLI.edgecomparisons)
#save(list = paste0("DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

HGlasso.ECOLI.edgecomparisons<- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda")))
#HGlasso.ECOLI.amount.edges <-sapply(HGlasso.ECOLI.edgecomparisons_l1_0.98_0.7_l2_l1_l3_10,sum)
#HGlasso.ECOLI.amount.edges <-sapply(HGlasso.ECOLI.edgecomparisons_l1_0.88_0.4_l2_0.95_l3_7,sum)
HGlasso.ECOLI.amount.edges <- sapply(HGlasso.ECOLI.edgecomparisons,sum)


# Check how many Transcription Factor - Transcription Factor or Transcription FActor - target genes are in edgelist.
TFgenenames.vec <- names.tfset.given
dim(TFgenenames.vec) <- c(length(TFgenenames.vec),1)

HGlasso.ECOLI.edgeswithTF <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(TFgenenames.vec, MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) x[1] == y||x[2] == y)))
#HGlasso.ECOLI.edgeswithTF <-lapply(HGlasso.ECOLI.edgelists, 
 #                                 function(z) if(!is.na(z[1])) {w <-apply(TFgenenames.vec, MARGIN = 1, 
  #                                                                        function(y) 
   #                                                                         apply(z, MARGIN = 1, function(x) {x[1] == y||x[2] == y})
    #                                                                      
     #                             );if(is.null(dim(w))){dim(w)<- c(1,nrow(TFgenenames.vec))};return(w) } else {array(rep(FALSE,nrow(TFgenenames.vec)), dim = c(1,nrow(TFgenenames.vec)))})


HGlasso.ECOLI.amount.TFinedge <- sapply(HGlasso.ECOLI.edgeswithTF, rowSums)

HGlasso.ECOLI.whichedgeTF <- sapply(HGlasso.ECOLI.amount.TFinedge, function(x) x>0)

# Duurt lang
HGlasso.ECOLI.edgelistswithTF <- mapply(function(x,y) if(!is.na(x[1]))x[y,], x = HGlasso.ECOLI.edgelists, y = HGlasso.ECOLI.whichedgeTF)
#assign(paste0("Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), Glasso.ECOLI.edgelistswithTF)
#save(list = paste0("Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), file = paste0("results/Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))
#Glasso.ECOLI.edgelistswithTF <- get(load(file = paste0("results/Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda")))
# Beter zo


HGlasso.ECOLI.edgelistsTPs <- mapply(x = HGlasso.ECOLI.edgelists, y = HGlasso.ECOLI.edgecomparisons, FUN = function(x,y) if(!is.na(x[1])){x[as.logical(rowSums(y)),]} else {NA})


# CHECK
mapply(x = HGlasso.ECOLI.edgelistsTPs, y =HGlasso.ECOLI.edgelistswithTF, function(x,y) all(x %in% y))

HGlasso.ECOLI.amount.edges.retrieved <-sapply(HGlasso.ECOLI.amount.TFinedge, function(x)sum(x>0))

HGlasso.ECOLI.FPs.2 <- HGlasso.ECOLI.amount.edges.retrieved - HGlasso.ECOLI.amount.edges





HGlasso.ECOLI.FPs <- hglassogenesizes - HGlasso.ECOLI.amount.edges
HGlasso.ECOLI.FNs <- nrow(edgelist_tocompare) - HGlasso.ECOLI.amount.edges

HGlasso.ECOLI.TNs <-amount.interactions.game - nrow(edgelist_tocompare) - HGlasso.ECOLI.amount.edges

HGlasso.ECOLI.recall.2 <- HGlasso.ECOLI.amount.edges / nrow(edgelist_tocompare)
HGlasso.ECOLI.precision.2 <- HGlasso.ECOLI.amount.edges/(HGlasso.ECOLI.amount.edges+HGlasso.ECOLI.FPs.2)
HGlasso.ECOLI.FPr.2 <- HGlasso.ECOLI.FPs.2/(amount.interactions.game - nrow(edgelist_tocompare))
HGlasso.ECOLI.TPr.2 <- HGlasso.ECOLI.recall.2


HGlasso.ECOLI.recall <- HGlasso.ECOLI.amount.edges / nrow(edgelist_tocompare)
HGlasso.ECOLI.precision <- HGlasso.ECOLI.amount.edges/(HGlasso.ECOLI.amount.edges + HGlasso.ECOLI.FPs)
HGlasso.ECOLI.FPr <- HGlasso.ECOLI.FPs/(amount.interactions.game - nrow(edgelist_tocompare))
HGlasso.ECOLI.TPr <- HGlasso.ECOLI.recall


assign(paste0("DREAM5.N1_HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), 
       data.frame(networksize = hglassogenesizes, 
                  networksize.2 = HGlasso.ECOLI.amount.edges.retrieved,
                  sum.degrees = HGlasso.ECOLI.sum.degrees, 
                  max.degrees = HGlasso.ECOLI.max.degrees, 
                  sum.TFs = HGlasso.ECOLI.sum.TFs, 
                  sum.connected.nodes = HGlasso.ECOLI.sum.connected.nodes, 
                  amount.true.edges = HGlasso.ECOLI.amount.edges,
                  false.pos.rate = HGlasso.ECOLI.FPr,
                  true.pos.rate = HGlasso.ECOLI.TPr,
                  recall = HGlasso.ECOLI.recall,
                  precision = HGlasso.ECOLI.precision,
                  false.pos.rate.2 = HGlasso.ECOLI.FPr.2,
                  true.pos.rate.2 = HGlasso.ECOLI.TPr.2,
                  recall.2 = HGlasso.ECOLI.recall.2,
                  precision.2 = HGlasso.ECOLI.precision.2))
                  
save(list = paste0("DREAM5.N1_HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

###############################################################################
# Load Glasso hub Gene data varying l2
# varying l2
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso
###############################################################################
rm(list = ls())
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")

library(bnlearn)
library(igraph)
# Varying l2
l1 <- 'l2'
l2 <- 'l1'
l3 <- 10
Treshds_HGL <- round(rev(seq(0.4,0.98,0.02)),2)
TreshdstoGrep_HGL <- paste0("l2_",Treshds_HGL,"_")
pattern <- paste0("_hglasso_")
hglasso_genes_list <- list.files(paste0("data/DREAM5.N1_hglasso_pearson/l1_",l1,"_l3_",l3), full.names = T)
hglasso_genes_names <- list.files(paste0("data/DREAM5.N1_hglasso_pearson/l1_",l1,"_l3_",l3), pattern = pattern)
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
order(sapply(hglasso_genes_networks,function(x)x$objective))
assign(paste0("DREAM5.N1_HGlasso.ECOLI.objective_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), sapply(hglasso_genes_networks,function(x)x$objective))

# Quick BIC analysis
# save(list = c("Ecv4B6.ext_HGlasso.ECOLI.objective_l1_0.98_0.7_l2_0.95_l3_7",
# "Ecv4B6.ext_HGlasso.ECOLI.objective_l1_0.98_0.7_l2_l1_l3_10",
# "Ecv4B6.ext_HGlasso.ECOLI.objective_l1_0.98_0.7_l2_l1min002_l3_7"),file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HGlasso.ECOLI.objectives.rda")

load("data/initial_data/DREAM5.N1.data.A.rda")
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
rm(DREAM5.N1.data.A)
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)
rm(scaledDREAM5.N1.data.A)

hglasso_genes_pmats <- lapply(hglasso_genes_networks, function(x) {y <-x$Theta;colnames(y)<-colnames(corDREAM5.N1);return(y)})
rm(corDREAM5.N1)



hglasso_hubnodes <- lapply(hglasso_genes_networks, function(x){x$hubind})
hglasso_lambda1 <- sapply(hglasso_genes_networks, function(x){x$lambda1})
assign(paste0("DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), sapply(hglasso_genes_networks,function(x)x$lambda1))
 save(list = paste0("DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3),file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

rm(hglasso_genes_networks)

hglasso_genes <- lapply(hglasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
rm(hglasso_genes_pmats)
hglassogenesizes <- sapply(hglasso_genes,function(x)length(E(x)))
HGlasso.ECOLI.hubscore <- sapply(hglasso_genes,function(x) hub_score(x)$value)

HGlasso.ECOLI.nodes <- lapply(hglasso_genes,function(x)names(V(x)))
HGlasso.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)igraph::degree(y,nodes),USE.NAMES = FALSE), x = HGlasso.ECOLI.nodes, y = hglasso_genes,SIMPLIFY  = FALSE)
HGlasso.ECOLI.sum.degrees <- sapply(HGlasso.ECOLI.degrees,sum)
HGlasso.ECOLI.max.degrees <- sapply(HGlasso.ECOLI.degrees,max)
HGlasso.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HGlasso.ECOLI.nodes,y = HGlasso.ECOLI.degrees)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 

load("data/initial_data/TFset.N1.A.rda")



# TFs
HGlasso.ECOLI.sum.TFs<- sapply(HGlasso.ECOLI.connected.nodes, function(x) sum(x%in%TFset.N1.A[,1]))
# General
HGlasso.ECOLI.sum.connected.nodes<- sapply(HGlasso.ECOLI.connected.nodes, function(x) length(x))

HGlasso.ECOLI.mean.degrees<- HGlasso.ECOLI.sum.degrees/HGlasso.ECOLI.sum.connected.nodes

load(file = "data/initial_data/edgelist_DREAM5.N1_gold.rda")
edgelist_tocompare <- as.matrix(edgelist_DREAM5.N1_gold[,1:2])

HGlasso.ECOLI.edgelists <- lapply(hglasso_genes, function(x) as_edgelist(x))
rm(hglasso_genes)
# HGlasso.ECOLI.edgecomparisons <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
# save(HGlasso.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.edgecomparisons.rda")

# HERE ARE EDGECOMPARISONS GENERATED

#apply(edgelist_tocompare,MARGIN = 1, function(y) apply(HGlasso.ECOLI.edgelists[[10]], MARGIN = 1, function(x) all(rev(x) == y)||all(x == y)))

#HGlasso.ECOLI.edgecomparisons <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(edgelist_tocompare,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
#assign(paste0("DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), HGlasso.ECOLI.edgecomparisons)
#save(list = paste0("DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

HGlasso.ECOLI.edgecomparisons <- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda")))
#HGlasso.ECOLI.amount.edges <-sapply(HGlasso.ECOLI.edgecomparisons_l1_0.98_0.7_l2_l1_l3_10,sum)
#HGlasso.ECOLI.amount.edges <-sapply(HGlasso.ECOLI.edgecomparisons_l1_0.88_0.4_l2_0.95_l3_7,sum)
HGlasso.ECOLI.amount.edges <- sapply(HGlasso.ECOLI.edgecomparisons,sum)

# Check how many Transcription Factor - Transcription Factor or Transcription FActor - target genes are in edgelist.
TFgenenames.vec <- names.tfset.given
dim(TFgenenames.vec) <- c(length(TFgenenames.vec),1)

#HGlasso.ECOLI.edgeswithTF <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(TFgenenames.vec, MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) x[1] == y||x[2] == y)))
HGlasso.ECOLI.edgeswithTF <-lapply(HGlasso.ECOLI.edgelists, 
                                 function(z) if(!is.na(z[1])) {w <-apply(TFgenenames.vec, MARGIN = 1, 
                                                                        function(y) 
                                                                         apply(z, MARGIN = 1, function(x) {x[1] == y||x[2] == y})
                                                                      
                             );if(is.null(dim(w))){dim(w)<- c(1,nrow(TFgenenames.vec))};return(w) } else {array(rep(FALSE,nrow(TFgenenames.vec)), dim = c(1,nrow(TFgenenames.vec)))})


HGlasso.ECOLI.amount.TFinedge <- sapply(HGlasso.ECOLI.edgeswithTF, rowSums)

HGlasso.ECOLI.whichedgeTF <- sapply(HGlasso.ECOLI.amount.TFinedge, function(x) x>0)

# Duurt lang
HGlasso.ECOLI.edgelistswithTF <- mapply(function(x,y) if(!is.na(x[1]))x[y,], x = HGlasso.ECOLI.edgelists, y = HGlasso.ECOLI.whichedgeTF)
#assign(paste0("Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), Glasso.ECOLI.edgelistswithTF)
#save(list = paste0("Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), file = paste0("results/Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))
#Glasso.ECOLI.edgelistswithTF <- get(load(file = paste0("results/Ecv4B6.ext_Glasso.ECOLI.edgelistswithTF_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda")))
# Beter zo
HGlasso.ECOLI.edgelistswithTF$DREAM5.N1_hglasso_l1_0.98_l2_0.98_l3_10_1[1]

dim(HGlasso.ECOLI.edgecomparisons$DREAM5.N1_hglasso_l1_0.98_l2_0.98_l3_10_1) <- c(1,length(HGlasso.ECOLI.edgecomparisons$DREAM5.N1_hglasso_l1_0.98_l2_0.98_l3_10_1))

  HGlasso.ECOLI.edgelistsTPs <- mapply(x = HGlasso.ECOLI.edgelists, y = HGlasso.ECOLI.edgecomparisons, FUN = function(x,y) if(!is.na(x[1]) && !is.na(y[1])){x[as.logical(rowSums(y)),]} else {NA})


# CHECK
mapply(x = HGlasso.ECOLI.edgelistsTPs, y =HGlasso.ECOLI.edgelistswithTF, function(x,y) all(x %in% y))

HGlasso.ECOLI.amount.edges.retrieved <-sapply(HGlasso.ECOLI.amount.TFinedge, function(x)sum(x>0))

HGlasso.ECOLI.FPs.2 <- HGlasso.ECOLI.amount.edges.retrieved - HGlasso.ECOLI.amount.edges





HGlasso.ECOLI.FPs <- hglassogenesizes - HGlasso.ECOLI.amount.edges
HGlasso.ECOLI.FNs <- nrow(edgelist_tocompare) - HGlasso.ECOLI.amount.edges

HGlasso.ECOLI.TNs <-amount.interactions.game - nrow(edgelist_tocompare) - HGlasso.ECOLI.amount.edges

HGlasso.ECOLI.recall.2 <- HGlasso.ECOLI.amount.edges / nrow(edgelist_tocompare)
HGlasso.ECOLI.precision.2 <- HGlasso.ECOLI.amount.edges/(HGlasso.ECOLI.amount.edges+HGlasso.ECOLI.FPs.2)
HGlasso.ECOLI.FPr.2 <- HGlasso.ECOLI.FPs.2/(amount.interactions.game - nrow(edgelist_tocompare))
HGlasso.ECOLI.TPr.2 <- HGlasso.ECOLI.recall.2


HGlasso.ECOLI.recall <- HGlasso.ECOLI.amount.edges / nrow(edgelist_tocompare)
HGlasso.ECOLI.precision <- HGlasso.ECOLI.amount.edges/(HGlasso.ECOLI.amount.edges + HGlasso.ECOLI.FPs)
HGlasso.ECOLI.FPr <- HGlasso.ECOLI.FPs/(amount.interactions.game - nrow(edgelist_tocompare))
HGlasso.ECOLI.TPr <- HGlasso.ECOLI.recall



assign(paste0("DREAM5.N1_HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), 
       data.frame(networksize = hglassogenesizes, 
                  networksize.2 = HGlasso.ECOLI.amount.edges.retrieved,
                  sum.degrees = HGlasso.ECOLI.sum.degrees, 
                  max.degrees = HGlasso.ECOLI.max.degrees, 
                  sum.TFs = HGlasso.ECOLI.sum.TFs, 
                  sum.connected.nodes = HGlasso.ECOLI.sum.connected.nodes, 
                  amount.true.edges = HGlasso.ECOLI.amount.edges,
                  false.pos.rate = HGlasso.ECOLI.FPr,
                  true.pos.rate = HGlasso.ECOLI.TPr,
                  recall = HGlasso.ECOLI.recall,
                  precision = HGlasso.ECOLI.precision,
                  false.pos.rate.2 = HGlasso.ECOLI.FPr.2,
                  true.pos.rate.2 = HGlasso.ECOLI.TPr.2,
                  recall.2 = HGlasso.ECOLI.recall.2,
                  precision.2 = HGlasso.ECOLI.precision.2))

save(list = paste0("DREAM5.N1_HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

###############################################################################
# Load SFGlasso hub Gene data. 
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_hglasso
###############################################################################
rm(list = ls())
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")

library(bnlearn)
library(igraph)

Treshds <- rev(seq(0.22,0.44,0.01))
#Treshds1 <- rev(seq(0.36,0.43,0.01))
#Treshds2 <- rev(seq(0.3,0.35,0.005))
#Treshds <- c(Treshds1,Treshds2)
TreshdstoGrep <- paste0("alpha_",Treshds,"_")

pattern <- paste0("DREAM5.N1_glasso_sf")
glasso_sf_genes_list <- list.files(paste0("data/DREAM5.N1_glasso_sf_pearson"), full.names = T, pattern = pattern)
glasso_sf_genes_names <- list.files(paste0("data/DREAM5.N1_glasso_sf_pearson"), pattern = pattern)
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

load("data/initial_data/DREAM5.N1.data.A.rda")
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
rm(DREAM5.N1.data.A)
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)
rm(scaledDREAM5.N1.data.A)


glasso_sf_genes_pmats <- lapply(glasso_sf_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corDREAM5.N1);return(y)})
rm(corDREAM5.N1)

glasso_sf_genes <- lapply(glasso_sf_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
rm(glasso_sf_genes_pmats)
glasso_sf_genesizes <- sapply(glasso_sf_genes,function(x)length(E(x)))

Glasso_sf.ECOLI.nodes <- lapply(glasso_sf_genes,function(x)names(V(x)))
Glasso_sf.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)igraph::degree(y,nodes),USE.NAMES = FALSE), x = Glasso_sf.ECOLI.nodes, y = glasso_sf_genes,SIMPLIFY  = FALSE)
Glasso_sf.ECOLI.sum.degrees <- sapply(Glasso_sf.ECOLI.degrees,sum)
Glasso_sf.ECOLI.max.degrees <- sapply(Glasso_sf.ECOLI.degrees,max)
Glasso_sf.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = Glasso_sf.ECOLI.nodes,y = Glasso_sf.ECOLI.degrees)

#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 

load("data/initial_data/TFset.N1.A.rda")



# TFs
Glasso_sf.ECOLI.sum.TFs <- sapply(Glasso_sf.ECOLI.connected.nodes, function(x) sum(x%in%TFset.N1.A[,1]))
# General
Glasso_sf.ECOLI.sum.connected.nodes<- sapply(Glasso_sf.ECOLI.connected.nodes, function(x) length(x))

Glasso_sf.ECOLI.mean.degree <- Glasso_sf.ECOLI.sum.degrees/Glasso_sf.ECOLI.sum.connected.nodes

# HERE ARE EDGECOMPARISONS GENERATED
load(file = "data/initial_data/edgelist_DREAM5.N1_gold.rda")
edgelist_tocompare <- as.matrix(edgelist_DREAM5.N1_gold[,1:2])

Glasso_sf.ECOLI.edgelists <- lapply(glasso_sf_genes, function(x) as_edgelist(x))
#Glasso_sf.ECOLI.edgecomparisons <-lapply(Glasso_sf.ECOLI.edgelists, function(z)apply(edgelist_tocompare,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))

# save(Glasso_sf.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso_sf.ECOLI.edgecomparisons.rda")
# SAVE WITH ALPHA METIONING

#assign(paste0("DREAM5.N1_Glasso_sf.ECOLI.edgecomparisons_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), Glasso_sf.ECOLI.edgecomparisons)
#save(list = paste0("DREAM5.N1_Glasso_sf.ECOLI.edgecomparisons_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), file = paste0("results_DREAM5N1/DREAM5.N1_Glasso_sf.ECOLI.edgecomparisons_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1.rda"))

#load(file = paste0("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))
# HGlasso.ECOLI.amount.edges <-sapply(HGlasso.ECOLI.edgecomparisons_l1_0.98_0.7_l2_0.95_l3_7,sum)

Glasso_sf.ECOLI.edgecomparisons <- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_Glasso_sf.ECOLI.edgecomparisons_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1.rda")))
Glasso_sf.ECOLI.amount.edges <- sapply(Glasso_sf.ECOLI.edgecomparisons,sum)

# Check how many Transcription Factor - Transcription Factor or Transcription FActor - target genes are in edgelist.
TFgenenames.vec <- amount.tfset.given
dim(TFgenenames.vec) <- c(length(TFgenenames.vec),1)

Glasso_sf.ECOLI.edgeswithTF <-lapply(Glasso_sf.ECOLI.edgelists, 
                                  function(z) if(!is.na(z[1])) {w <-apply(TFgenenames.vec, MARGIN = 1, 
                                                                          function(y) 
                                                                            apply(z, MARGIN = 1, function(x) {x[1] == y||x[2] == y})
                                                                          
                                  );if(is.null(dim(w))){dim(w)<- c(1,nrow(TFgenenames.vec))};return(w) } else {array(rep(FALSE,nrow(TFgenenames.vec)), dim = c(1,nrow(TFgenenames.vec)))})

Glasso_sf.ECOLI.edgeswithTF <-lapply(Glasso_sf.ECOLI.edgelists, function(z)apply(TFgenenames.vec, MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) x[1] == y||x[2] == y)))
Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.44_it_1

dim(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.44_it_1) <- c(1,length(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.44_it_1))
dim(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.43_it_1) <- c(1,length(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.43_it_1))
dim(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.42_it_1) <- c(1,length(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.42_it_1))
dim(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.41_it_1) <- c(1,length(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_0_alpha_0.41_it_1))
dim(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_1_alpha_0.4_it_1) <- c(1,length(Glasso_sf.ECOLI.edgeswithTF$DREAM5.N1_glasso_sf_1_alpha_0.4_it_1))

Glasso_sf.ECOLI.amount.TFinedge <- sapply(Glasso_sf.ECOLI.edgeswithTF, rowSums)
Glasso_sf.ECOLI.whichedgeTF <- sapply(Glasso_sf.ECOLI.amount.TFinedge, function(x) x>0)

Glasso_sf.ECOLI.edgelistswithTF <- mapply(function(x,y) if(!is.na(x[1]))x[y,], x = Glasso_sf.ECOLI.edgelists, y = Glasso_sf.ECOLI.whichedgeTF)

dim(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.44_it_1) <- c(1,length(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.44_it_1))
dim(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.43_it_1) <- c(1,length(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.43_it_1))
dim(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.42_it_1) <- c(1,length(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.42_it_1))
dim(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.41_it_1) <- c(1,length(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_0_alpha_0.41_it_1))
dim(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_1_alpha_0.4_it_1) <- c(1,length(Glasso_sf.ECOLI.edgecomparisons$DREAM5.N1_glasso_sf_1_alpha_0.4_it_1))

Glasso_sf.ECOLI.edgelists$DREAM5.N1_glasso_sf_0_alpha_0.44_it_1
Glasso_sf.ECOLI.edgelistsTPs <- mapply(x = Glasso_sf.ECOLI.edgelists, y = Glasso_sf.ECOLI.edgecomparisons, FUN = function(x,y) if(!is.na(x[1]))x[as.logical(rowSums(y)),])
Glasso_sf.ECOLI.edgelistswithTF

# CHECK
mapply(x = Glasso_sf.ECOLI.edgelistsTPs, y =Glasso_sf.ECOLI.edgelistswithTF, function(x,y) all(x %in% y))



Glasso_sf.ECOLI.amount.edges.retrieved <-sapply(Glasso_sf.ECOLI.amount.TFinedge, function(x)sum(x>0))
Glasso_sf.ECOLI.FPs.2 <- Glasso_sf.ECOLI.amount.edges.retrieved - Glasso_sf.ECOLI.amount.edges


Glasso_sf.ECOLI.FPs <- glasso_sf_genesizes - Glasso_sf.ECOLI.amount.edges
Glasso_sf.ECOLI.FNs <- nrow(edgelist_tocompare) - Glasso_sf.ECOLI.amount.edges

Glasso_sf.ECOLI.TNs <-amount.interactions.game - nrow(edgelist_tocompare) - Glasso_sf.ECOLI.amount.edges

Glasso_sf.ECOLI.recall <- Glasso_sf.ECOLI.amount.edges / nrow(edgelist_tocompare)
Glasso_sf.ECOLI.precision <- Glasso_sf.ECOLI.amount.edges/(Glasso_sf.ECOLI.amount.edges + Glasso_sf.ECOLI.FPs)
Glasso_sf.ECOLI.FPr <- Glasso_sf.ECOLI.FPs/(amount.interactions.game - nrow(edgelist_tocompare))
Glasso_sf.ECOLI.TPr <- Glasso_sf.ECOLI.recall


assign(paste0("DREAM5.N1_Glasso_sf.ECOLI.results_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), 
       data.frame(networksize = glasso_sf_genesizes, 
                  networksize.2 = Glasso_sf.ECOLI.amount.edges.retrieved,
                  sum.degrees = Glasso_sf.ECOLI.sum.degrees, 
                  max.degrees = Glasso_sf.ECOLI.max.degrees, 
                  sum.TFs = Glasso_sf.ECOLI.sum.TFs, 
                  sum.connected.nodes = Glasso_sf.ECOLI.sum.connected.nodes, 
                  amount.true.edges = Glasso_sf.ECOLI.amount.edges,
                  false.pos.rate = Glasso_sf.ECOLI.FPr,
                  true.pos.rate = Glasso_sf.ECOLI.TPr,
                  recall = Glasso_sf.ECOLI.recall,
                  precision = Glasso_sf.ECOLI.precision))
                  
                  
                  
                  
                  
save(list = paste0("DREAM5.N1_Glasso_sf.ECOLI.results_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), file = paste0("results_DREAM5N1/DREAM5.N1_Glasso_sf.ECOLI.results_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1.rda"))



############################################################################
# cifras
############################################################################
load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.results_0_5450.rda"))
load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.results_5450_10000.rda"))

load("results_DREAM5N1/DREAM5.N1_Glasso.ECOLI.results_0.99_0.4.rda")

load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.results_l1_0.98_0.4_l2_l1_l3_10.rda")
load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.results_l1_0.87_0.41_l2_0.95_l3_7.rda")

load("results_DREAM5N1/DREAM5.N1_Glasso_sf.ECOLI.results_alpha_0.44_0.22_it_1.rda")

load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_0.98_0.4_l2_l1_l3_10.rda")
load("results_DREAM5N1/DREAM5.N1_HGlasso.ECOLI.lambda1s_l1_0.87_0.41_l2_0.95_l3_7.rda")


library(RColorBrewer)
display.brewer.all(type = "qual")
set1 <- brewer.pal(9,"Set1")

HC1a<- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.results_0_5450.rda")))
HC1b<- get(load(file = paste0("results_DREAM5N1/DREAM5.N1_HC.ECOLI.results_5450_10000.rda")))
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
plotname <- "figs_DREAM5N1/DREAM5N1_TP_TFs_vs_size.pdf"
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
plotname <- "figs_DREAM5N1/DREAM5N1_TP2_TFs_vs_size2.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$networksize.2,HC1$amount.true.edges, 
     xlim = c(0,2000),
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
legend("topleft", bty = "o", col = set1[c(4,1,3,9,2)],pch = 19,legend = c("HC",
                                                                          expression(paste("Glasso ",lambda, " in {", .99,",",.4,"}")),
                                                                          expression(paste("HGlasso ",lambda,1, " = ",lambda,2," in {",.98,",",.4,"} ; ",lambda,3," = ",10)),
                                                                          #expression(paste("HGlasso ",lambda,1, " = ",0.9," ; ",lambda,2, " in {",.61,",",.55,"} ; ",lambda,3," = ",14)),
                                                                          expression(paste("HGlasso ",lambda,1, " in {",.88,",",.4,"} ; ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                          expression(paste("SFGlasso ",alpha, " in {",.44,",",.22,"}"))))
dev.off()


###############################################################################################
# Plot network size versus amount of true edges in EdgerulonDB, text = lambda1s
###############################################################################################
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_lambda1s_vs_size.pdf"
pdf(plotname, height = 7, width = 10)
plot(HC1$networksize,HC1$amount.true.edges, 
     xlim = c(0,7000), 
     #ylim = c(0,150),
     xlab = "size |E|", ylab = "TP edges in RegulonDB", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19)
points(Glasso1$networksize,Glasso1$amount.true.edges,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$amount.true.edges, col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$amount.true.edges, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$amount.true.edges, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$amount.true.edges, col = set1[2], pch = 19)

# text(HC1$networksize,HC1$amount.true.edges, labels = HC1$sum.TFs, col = set1[4],pos = 3)
text(Glasso1$networksize,Glasso1$amount.true.edges,labels = Glasso1$rho, col = set1[1], pos = 3)
# text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$sum.TFs , pos = 1,col = set1[3])
text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = HGlasso1$lambda1 , pos = 3,col = set1[3])
# text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = HGlasso2$sum.TFs, pos = 2, col = set1[5])
# text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$sum.TFs, pos = 4,col = set1[9])
text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = HGlasso3$lambda1, pos = 2,col = set1[9])
# text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = SFGlasso1$sum.TFs, col = set1[2], pos = 1)
legend("topleft", col = set1[c(4,1,3,5,9,2)],pch = 19,legend = c("HC it 0 - 5500",
                                                                 expression(paste("Glasso ",lambda,1, " = ", .98,"-",.68)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1-0.02," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                 expression(paste("SFGlasso ",alpha, " = ",0.43,"-",0.3))))
dev.off()


# Plot network size versus amount of true edges in EdgerulonDB, text = sum.TFs/sum.connected.nodes
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFperCN_vs_size.pdf"
pdf(plotname, height = 8, width = 11)
plot(HC1$networksize,HC1$amount.true.edges, 
     xlim = c(0,11000),
     #ylim = c(0,220),
     xlab = "size |E|", ylab = "TP edges in RegulonDB", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize",
     col = set1[4], pch = 19)
points(Glasso1$networksize,Glasso1$amount.true.edges, col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$amount.true.edges, col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$amount.true.edges, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$amount.true.edges, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$amount.true.edges, col = set1[2], pch = 19)

iHC1 <- c(seq(2,14,2),seq(18,nrow(HC1),5))
text(HC1$networksize[iHC1],HC1$amount.true.edges[iHC1], labels = paste0(HC1$sum.TFs,"/",HC1$sum.connected.nodes)[iHC1],col = set1[4],pos = 2)
iGl1 <- c(seq(5,14,2),seq(16,nrow(Glasso1),2))
text(Glasso1$networksize[iGl1],Glasso1$amount.true.edges[iGl1],labels = paste0(Glasso1$sum.TFs,"/",Glasso1$sum.connected.nodes)[iGl1], col = set1[1], pos = 1)
iHGl1 <- c(seq(3,9,2),seq(11,nrow(HGlasso1),1))
text(HGlasso1$networksize[iHGl1],HGlasso1$amount.true.edges[iHGl1], labels = paste0(HGlasso1$sum.TFs,"/",HGlasso1$sum.connected.nodes)[iHGl1] ,col = set1[3], pos = 3)
iHGl3 <- c(seq(1,15,3),seq(16,nrow(HGlasso3),1))
text(HGlasso3$networksize[iHGl3],HGlasso3$amount.true.edges[iHGl3], labels = paste0(HGlasso3$sum.TFs,"/",HGlasso3$sum.connected.nodes)[iHGl3], pos = 1,col = set1[9])
text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = paste0(HGlasso2$sum.TFs,"/",HGlasso2$sum.connected.nodes), pos =3, col = set1[5])
iSFGl1 <- seq(12,nrow(SFGlasso1),1)
text(SFGlasso1$networksize[iSFGl1],SFGlasso1$amount.true.edges[iSFGl1], labels = paste0(SFGlasso1$sum.TFs,"/",SFGlasso1$sum.connected.nodes)[iSFGl1], col = set1[2], pos = 1)


legend("topleft", col = set1[c(4,1,3,5,9,2)],pch = 19,legend = c("HC it 0 - 5500", 
                                                                 expression(paste("Glasso ",lambda,1, " = ", .98,"-",.68)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1-0.02," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                 expression(paste("SFGlasso ",alpha, " = ",0.43,"-",0.3))))
dev.off()

# Plot networksize versus True Positives, text = TFs/ConnectedNodes
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFfracCN_vs_size.pdf"
pdf(plotname, height = 7, width = 11)
plot(HC1$networksize,HC1$amount.true.edges, 
     xlim = c(0,15000), 
     #ylim = c(0,220),
     xlab = "size |E|", ylab = "TP edges in RegulonDB", main = "Amount of True Positives and amount of Transcription Factors vs networksize",
     col = set1[4], pch = 19)
points(Glasso1$networksize,Glasso1$amount.true.edges,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$amount.true.edges, col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$amount.true.edges, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$amount.true.edges, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$amount.true.edges, col = set1[2], pch = 19)

iHC1 <- seq(1,nrow(HC1),2)
text(HC1$networksize[iHC1],HC1$amount.true.edges[iHC1], labels = round(HC1$sum.TFs/HC1$sum.connected.nodes*100,0)[iHC1], col = set1[4],pos = 3)
text(Glasso1$networksize,Glasso1$amount.true.edges,labels = round(Glasso1$sum.TFs/Glasso1$sum.connected.nodes*100,0), col = set1[1], pos = 3)
text(HGlasso1$networksize,HGlasso1$amount.true.edges, labels = round(HGlasso1$sum.TFs/HGlasso1$sum.connected.nodes*100,0), col = set1[3],pos = 3)
text(HGlasso2$networksize,HGlasso2$amount.true.edges, labels = round(HGlasso2$sum.TFs/HGlasso2$sum.connected.nodes*100,0), col = set1[5], pos = 2)
text(HGlasso3$networksize,HGlasso3$amount.true.edges, labels = round(HGlasso3$sum.TFs/HGlasso3$sum.connected.nodes*100,0), col = set1[9],pos = 4)
text(SFGlasso1$networksize,SFGlasso1$amount.true.edges, labels = round(SFGlasso1$sum.TFs/SFGlasso1$sum.connected.nodes*100,0), col = set1[2], pos = 1)


legend("topleft", col = set1[c(4,1,3,5,9,2)],pch = 19,legend = c("HC it 0 - 5500", 
                                                                 expression(paste("Glasso ",lambda,1, " = ", .98,"-",.68)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1-0.02," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                 expression(paste("SFGlasso ",alpha, " = ",0.43,"-",0.3))))

dev.off()

# Plot amount of TFs (Hubs), versus True edges. 

plot(HGlasso3$sum.TFs,HGlasso3$amount.true.edges, col = "pink",xlim = c(0,55),
     #ylim = c(0,110)
     )
points(HC1$sum.TFs,HC1$amount.true.edges)
points(SFGlasso1$sum.TFs,SFGlasso1$amount.true.edges, col = "orange")
points(HGlasso1$sum.TFs,HGlasso1$amount.true.edges, col = "purple")
points(HGlasso3$sum.TFs,HGlasso3$amount.true.edges, col = "green")
text(HGlasso2$sum.TFs,HGlasso2$amount.true.edges,labels = HGlasso2$networksize, pos = 1, col = "pink")
text(HGlasso3$sum.TFs,HGlasso3$amount.true.edges,labels = HGlasso3$networksize, pos = 1, col = "green")
text(SFGlasso1$sum.TFs,SFGlasso1$amount.true.edges, labels = SFGlasso1$networksize, pos = 3, col = "orange")



# Network size, relative amount of true edges
plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TPrelative_vs_size.pdf"
pdf(plotname, height = 7, width = 10)
plot(HC1$networksize,HC1$amount.true.edges/HC1$networksize*100, 
     xlim = c(0,6500), 
     #ylim = c(0,5),
     xlab = "size |E|", ylab = "TP edges in RegulonDB/networksize",col = set1[4], pch = 19)
points(Glasso1$networksize,Glasso1$amount.true.edges/Glasso1$networksize*100,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$amount.true.edges/HGlasso1$networksize*100,col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$amount.true.edges/HGlasso2$networksize*100, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$amount.true.edges/HGlasso3$networksize*100, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$amount.true.edges/SFGlasso1$networksize*100, col = set1[2], pch = 19)

maxHC1 <- which.max(HC1$amount.true.edges/HC1$networksize*100)
text(HC1$networksize[maxHC1],(HC1$amount.true.edges/HC1$networksize*100)[maxHC1], labels = paste0(round((HC1$amount.true.edges[maxHC1]/HC1$networksize[maxHC1]*100),2),",",HC1$networksize[maxHC1]),col = set1[4], pos = 3)
maxGlasso1 <- which.max(Glasso1$amount.true.edges/Glasso1$networksize*100)
text(Glasso1$networksize[maxGlasso1],(Glasso1$amount.true.edges/Glasso1$networksize*100)[maxGlasso1],labels = paste0(round((Glasso1$amount.true.edges[maxGlasso1]/Glasso1$networksize[maxGlasso1]*100),2),",",Glasso1$networksize[maxGlasso1]), pos = 3,col = set1[1])
maxHGlasso1 <- which.max(HGlasso1$amount.true.edges/HGlasso1$networksize*100)
text(HGlasso1$networksize[maxHGlasso1],(HGlasso1$amount.true.edges/HGlasso1$networksize*100)[maxHGlasso1],labels = paste0(round((HGlasso1$amount.true.edges[maxHGlasso1]/HGlasso1$networksize[maxHGlasso1]*100),2),",",HGlasso1$networksize[maxHGlasso1]), pos = 3,col = set1[3])
maxHGlasso2 <- which.max(HGlasso2$amount.true.edges/HGlasso2$networksize*100)
text(HGlasso2$networksize[maxHGlasso2],(HGlasso2$amount.true.edges/HGlasso2$networksize*100)[maxHGlasso2],labels = paste0(round((HGlasso2$amount.true.edges[maxHGlasso2]/HGlasso2$networksize[maxHGlasso2]*100),2),",",HGlasso2$networksize[maxHGlasso2]), pos = 3, col = set1[5])
maxHGlasso3 <- which.max(HGlasso3$amount.true.edges/HGlasso3$networksize*100)
text(HGlasso3$networksize[maxHGlasso3],(HGlasso3$amount.true.edges/HGlasso3$networksize*100)[maxHGlasso3],labels = paste0(round((HGlasso3$amount.true.edges[maxHGlasso3]/HGlasso3$networksize[maxHGlasso3]*100),2),",",HGlasso3$networksize[maxHGlasso3]), pos = 3,col = set1[9])
maxSFGlasso1 <- which.max(SFGlasso1$amount.true.edges/SFGlasso1$networksize*100)
text(SFGlasso1$networksize[maxSFGlasso1],(SFGlasso1$amount.true.edges/SFGlasso1$networksize*100)[maxSFGlasso1],labels = paste0(round((SFGlasso1$amount.true.edges[maxSFGlasso1]/SFGlasso1$networksize[maxSFGlasso1]*100),2),",",SFGlasso1$networksize[maxSFGlasso1]), pos = 3, col = set1[2])
legend("topright", col = set1[c(4,1,3,5,9,2)],pch = 19,legend = c("HC it 0 - 5500",
                                                                  expression(paste("Glasso ",lambda,1, " = ", .98,"-",.68)),
                                                                  expression(paste("HGlasso ",lambda,2, " = ",lambda,1," ; ",lambda,3," = ",10)),
                                                                  expression(paste("HGlasso ",lambda,2, " = ",lambda,1-0.02," ; ",lambda,3," = ",10)),
                                                                  expression(paste("HGlasso ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                  expression(paste("SFGlasso ",alpha, " = ",0.43,"-",0.3))))
dev.off()


# Network size, connected nodes. 
plot(HC1$networksize,HC1$sum.connected.nodes, xlim = c(0,11000), ylim = c(0,2000))
points(glassogenesizes,Glasso.ECOLI.sum.connected.nodes,col = "blue")
points(HGlasso1$networksize,HGlasso1$sum.connected.nodes, col = "red")
points(HGlasso2$networksize,HGlasso2$sum.connected.nodes, col = "pink")
points(SFGlasso1$networksize,SFGlasso1$sum.connected.nodes, col = "orange")
points(HGlasso3$networksize,HGlasso3$sum.connected.nodes, col = "purple")



# Networksize vs Amount of TFs (hubs)
plot(genesizes,HC.ECOLI.sum.TFs, xlim = c(0,11000), ylim = c(0,220))
points(glassogenesizes,Glasso.ECOLI.sum.TFs,col = "blue")
# points(hglassogenesizes,HGlasso.ECOLI.sum.TFs, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.TFs, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs, col = "pink")
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs, col = "orange")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.TFs, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.TFs, col = "green")



plot(HC1$networksize,HC1$sum.TFs/HC1$sum.connected.nodes, 
     xlim = c(0,7000), 
     # ylim = c(0,150),
     xlab = "size |E|", ylab = "TFs / sum connected nodes", 
     # main = "Amount of True Positives and amount of Transcription Factors vs networksize", 
     col = set1[4], pch = 19)
points(Glasso1$networksize,Glasso1$sum.TFs/Glasso1$sum.connected.nodes,col = set1[1],pch = 19)
points(HGlasso1$networksize,HGlasso1$sum.TFs/HGlasso1$sum.connected.nodes, col = set1[3],pch = 19)
points(HGlasso2$networksize,HGlasso2$sum.TFs/HGlasso2$sum.connected.nodes, col = set1[5],pch= 19)
points(HGlasso3$networksize,HGlasso3$sum.TFs/HGlasso3$sum.connected.nodes, col = set1[9], pch = 19)
points(SFGlasso1$networksize,SFGlasso1$sum.TFs/SFGlasso1$sum.connected.nodes, col = set1[2], pch = 19)


legend("topleft", col = set1[c(4,1,3,5,9,2)],pch = 19,legend = c("HC it 0 - 5500",
                                                                 expression(paste("Glasso ",lambda,1, " = ", .98,"-",.68)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",lambda,1-0.02," ; ",lambda,3," = ",10)),
                                                                 expression(paste("HGlasso ",lambda,2, " = ",0.95," ; ",lambda,3," = ",7)),
                                                                 expression(paste("SFGlasso ",alpha, " = ",0.43,"-",0.3))))




plot(genesizes,unlist(HC.ECOLI.sum.TFs)/unlist(HC.ECOLI.sum.connected.nodes), xlim = c(0,11000), ylim = c(0,0.1))
points(glassogenesizes,unlist(Glasso.ECOLI.sum.TFs)/unlist(Glasso.ECOLI.sum.connected.nodes),col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, col = "pink")
# points(hglassogenesizes,unlist(HGlasso.ECOLI.sum.TFs)/unlist(HGlasso.ECOLI.sum.connected.nodes), col = "red")
points(glasso_sf_genesizes,unlist(Glasso_sf.ECOLI.sum.TFs)/unlist(Glasso_sf.ECOLI.sum.connected.nodes), col = "orange")

plot(HC.ECOLI.sum.connected.nodes,unlist(HC.ECOLI.sum.TFs)/unlist(HC.ECOLI.sum.connected.nodes), xlim = c(0,2000), ylim = c(0,0.1))
points(Glasso.ECOLI.sum.connected.nodes,unlist(Glasso.ECOLI.sum.TFs)/unlist(Glasso.ECOLI.sum.connected.nodes),col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, col = "pink")
points(HGlasso.ECOLI.sum.connected.nodes,unlist(HGlasso.ECOLI.sum.TFs)/unlist(HGlasso.ECOLI.sum.connected.nodes), col = "red")
points(Glasso_sf.ECOLI.sum.connected.nodes,unlist(Glasso_sf.ECOLI.sum.TFs)/unlist(Glasso_sf.ECOLI.sum.connected.nodes), col = "orange")

plot(HC.ECOLI.sum.connected.nodes,HC.ECOLI.sum.TFs, xlim = c(0,1700), ylim = c(0,150))
text(HC.ECOLI.sum.connected.nodes,HC.ECOLI.sum.TFs, labels = HC.ECOLI.amount.edges, pos = 3)
points(Glasso.ECOLI.sum.connected.nodes,unlist(Glasso.ECOLI.sum.TFs),col = "blue")
text(Glasso.ECOLI.sum.connected.nodes,Glasso.ECOLI.sum.TFs,labels = Glasso.ECOLI.amount.edges,
     pos=3,col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.TFs, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs, col = "pink")
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs, labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges ,pos = 3,col = "pink")
# points(HGlasso.ECOLI.sum.connected.nodes,unlist(HGlasso.ECOLI.sum.TFs), col = "red")
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.connected.nodes,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs, col = "orange")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.TFs, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.TFs, col = "green")


plot(glassogenesizes,Glasso.ECOLI.mean.degrees,col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.degrees/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.degrees/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, col = "pink")
#points(hglassogenesizes,HGlasso.ECOLI.mean.degrees, col = "red")
points(glasso_sf_genesizes,Glasso_sf.ECOLI.mean.degree, col = "orange")
points(genesizes,HC.ECOLI.mean.degrees)

plot(genesizes,HC.ECOLI.max.degrees, ylim = c(0,450))
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$max.degrees, col = "orange")
points(glassogenesizes,Glasso.ECOLI.max.degrees,col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$max.degrees, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$max.degrees, col = "pink")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$max.degrees, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$max.degrees, col = "green")

plot(Glasso_sf.ECOLI.sum.connected.nodes,Glasso_sf.ECOLI.mean.degree, col = "orange", xlim = c(0,2000))
points(Glasso.ECOLI.sum.connected.nodes,Glasso.ECOLI.mean.degrees,col = "blue")
# points(HGlasso.ECOLI.sum.connected.nodes,HGlasso.ECOLI.mean.degrees, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.degrees/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.degrees/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, col = "pink")
points(HC.ECOLI.sum.connected.nodes,HC.ECOLI.mean.degrees)

plot(genesizes,HC.ECOLI.hubscore)
points(glassogenesizes,Glasso.ECOLI.hubscore, col = "blue")
points(hglassogenesizes,HGlasso.ECOLI.hubscore, col = "green")


##############################################################################################
# Plot precision, recall.  in DREAM5N1, text = sum.TFs only varying l1
##############################################################################################
plotname <- "figs_DREAM5N1/DREAM5N1_Precision_Recall_vs_size.pdf"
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
plotname <- "figs_DREAM5N1/DREAM5N1_Precision2_Recall2_vs_size.pdf"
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
plotname <- "figs_DREAM5N1/DREAM5N1_TPr_FPr_vs_size.pdf"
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
plotname <- "figs_DREAM5N1/DREAM5N1_TPr2_FPr2_vs_size2.pdf"
#pdf(plotname, height = 7, width = 10)
#plotname <- "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/TP_TFs_vs_size_v.pdf"
pdf(plotname, height = 10, width = 8)
par(mar = c(5,5,4,2)+0.1)
plot(HC1$false.pos.rate.2,HC1$true.pos.rate.2, 
     xlim = c(0,0.0035),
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


