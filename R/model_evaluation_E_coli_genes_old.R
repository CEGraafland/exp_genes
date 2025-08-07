###############################################################################
# Load HC Gene data. 
###############################################################################
library(bnlearn)
library(igraph)
permused <- 1
# howmany <- 40
nrs1 <- seq(0,6000,150)
nrs2 <- nrs1 + 50
SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")

for(j in c(permused)){
  pattern <- paste0("Ecv4B6_hc",permused,"_")
  hc_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations/perm",permused), full.names = T, pattern = pattern)
  hc_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations/perm",permused), pattern = pattern)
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
HC.ECOLI.hubscore <- sapply(HC.ECOLI.igraphs,function(x) hub_score(x)$value)
HC.ECOLI.nodes <- lapply(HC.ECOLI.morals,nodes)
length(HC.ECOLI.nodes[[1]])
HC.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)bnlearn::degree(y,nodes)), x = HC.ECOLI.nodes, y = HC.ECOLI.morals,SIMPLIFY  = FALSE)
HC.ECOLI.sum.degrees <- sapply(HC.ECOLI.degrees,sum)
HC.ECOLI.max.degrees <- sapply(HC.ECOLI.degrees,max)
HC.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HC.ECOLI.nodes,y = HC.ECOLI.degrees)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFnames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfconnections.rda")

# TFs
HC.ECOLI.sum.TFs <- sapply(HC.ECOLI.connected.nodes, function(x) sum(x%in%TFgenenames))
# General
HC.ECOLI.sum.connected.nodes <- sapply(HC.ECOLI.connected.nodes, function(x) sum(x %in% apply(dfconnections[2,], MARGIN = 1,as.character)))
dfconnections[,2]
dfconnections[,1]

HC.ECOLI.mean.degrees<- HC.ECOLI.sum.degrees/HC.ECOLI.sum.connected.nodes

load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.rda")
HC.ECOLI.edgelists <- lapply(HC.ECOLI.igraphs, function(x) as_edgelist(x))
HC.ECOLI.edgecomparisons <-lapply(HC.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
save(HC.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HC.ECOLI.edgecomparisons.rda")
load(file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HC.ECOLI.edgecomparisons.rda")
HC.ECOLI.amount.edges <- sapply(HC.ECOLI.edgecomparisons,sum)
rm(HC.ECOLI.edgecomparisons)
###############################################################################
# Load Glasso Normal Gene data. 
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson
###############################################################################
library(bnlearn)
library(igraph)
# Treshds <- rev(seq(0.8,0.99,0.01))
# Treshds <- rev(seq(0.7,0.79,0.01))
Treshds_GL <- rev(seq(0.7,0.99,0.01))
# Treshds <- rev(seq(0.6,0.69,0.01))
# Treshds <- rev(seq(0.5,0.59,0.01))
TreshdstoGrep_GL <- paste0("rho_",Treshds_GL,".")
# TreshdstoGrep_GL <- paste0("rho_",c(0.7,0.8,0.9))
pattern <- paste0("glasso_")
glasso_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson"), full.names = T, pattern = pattern)
glasso_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson"), pattern = pattern)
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
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.rda")
scaledEcv4B6<- data.frame(scale(dataEcv4B6))
corEcv4B6 <- cor(scaledEcv4B6)
glasso_genes_pmats <- lapply(glasso_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6);return(y)})

glasso_genes <- lapply(glasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
glassogenesizes <- sapply(glasso_genes,function(x)length(E(x)))
Glasso.ECOLI.hubscore <- sapply(glasso_genes,function(x) hub_score(x)$value)

Glasso.ECOLI.nodes <- lapply(glasso_genes,function(x)names(V(x)))
Glasso.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)igraph::degree(y,nodes),USE.NAMES = FALSE), x = Glasso.ECOLI.nodes, y = glasso_genes,SIMPLIFY  = FALSE)
Glasso.ECOLI.sum.degrees <- sapply(Glasso.ECOLI.degrees,sum)
Glasso.ECOLI.max.degrees <- sapply(Glasso.ECOLI.degrees,max)
Glasso.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = Glasso.ECOLI.nodes,y = Glasso.ECOLI.degrees)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFnames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfconnections.rda")


# TFs
Glasso.ECOLI.sum.TFs<-sapply(Glasso.ECOLI.connected.nodes, function(x) sum(x%in%TFgenenames))
# General
Glasso.ECOLI.sum.connected.nodes<- sapply(Glasso.ECOLI.connected.nodes, function(x) sum(x %in% apply(dfconnections[2,], MARGIN = 1,as.character)))
dfconnections[,2]
dfconnections[,1]
Glasso.ECOLI.mean.degrees<- Glasso.ECOLI.sum.degrees/Glasso.ECOLI.sum.connected.nodes


load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.rda")
Glasso.ECOLI.edgelists <- lapply(glasso_genes, function(x) as_edgelist(x))
# Glasso.ECOLI.edgecomparisons <-lapply(Glasso.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
# save(Glasso.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso.ECOLI.edgecomparisons.rda")

assign(paste0("Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), lapply(Glasso.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y)))))
save(list = paste0("Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)]), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso.ECOLI.edgecomparisons_",Treshds_GL[1],"_",Treshds_GL[length(Treshds_GL)],".rda"))

###############################################################################
# Load Glasso hub Gene data. 
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_hglasso
###############################################################################
library(bnlearn)
library(igraph)
l2 <- 0.97
l3 <- 7
Treshds_HGL <- round(rev(seq(0.7,0.98,0.02)),2)
TreshdstoGrep_HGL <- paste0("l1_",Treshds_HGL,"_")
pattern <- paste0("hglasso_")
hglasso_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_hglasso/l2_",l2,"_l3_",l3), full.names = T, pattern = pattern)
hglasso_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_hglasso/l2_",l2,"_l3_",l3), pattern = pattern)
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
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.rda")
scaledEcv4B6<- data.frame(scale(dataEcv4B6))
corEcv4B6 <- cor(scaledEcv4B6)
hglasso_genes_pmats <- lapply(hglasso_genes_networks, function(x) {y <-x$Theta;colnames(y)<-colnames(corEcv4B6);return(y)})
hglasso_hubnodes <- lapply(hglasso_genes_networks, function(x){x$hubind})

rm(hglasso_genes_networks)

hglasso_genes <- lapply(hglasso_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
hglassogenesizes <- sapply(hglasso_genes,function(x)length(E(x)))
HGlasso.ECOLI.hubscore <- sapply(hglasso_genes,function(x) hub_score(x)$value)

HGlasso.ECOLI.nodes <- lapply(hglasso_genes,function(x)names(V(x)))
HGlasso.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)igraph::degree(y,nodes),USE.NAMES = FALSE), x = HGlasso.ECOLI.nodes, y = hglasso_genes,SIMPLIFY  = FALSE)
HGlasso.ECOLI.sum.degrees <- sapply(HGlasso.ECOLI.degrees,sum)
HGlasso.ECOLI.max.degrees <- sapply(HGlasso.ECOLI.degrees,max)
HGlasso.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HGlasso.ECOLI.nodes,y = HGlasso.ECOLI.degrees)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFnames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfconnections.rda")


# TFs
HGlasso.ECOLI.sum.TFs<- sapply(HGlasso.ECOLI.connected.nodes, function(x) sum(x%in%TFgenenames))
# General
HGlasso.ECOLI.sum.connected.nodes<- sapply(HGlasso.ECOLI.connected.nodes, function(x) sum(x %in% apply(dfconnections[2,], MARGIN = 1,as.character)))

HGlasso.ECOLI.mean.degrees<- HGlasso.ECOLI.sum.degrees/HGlasso.ECOLI.sum.connected.nodes
dfconnections[,2]
dfconnections[,1]

load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.rda")
HGlasso.ECOLI.edgelists <- lapply(hglasso_genes, function(x) as_edgelist(x))
# HGlasso.ECOLI.edgecomparisons <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
# save(HGlasso.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.edgecomparisons.rda")

HGlasso.ECOLI.edgecomparisons <-lapply(HGlasso.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
assign(paste0("HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), HGlasso.ECOLI.edgecomparisons)
save(list = paste0("HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))

# load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))
# HGlasso.ECOLI.amount.edges <-sapply(HGlasso.ECOLI.edgecomparisons_l1_0.98_0.7_l2_0.95_l3_7,sum)
HGlasso.ECOLI.amount.edges <- sapply(HGlasso.ECOLI.edgecomparisons,sum)

assign(paste0("HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), 
       data.frame(networksize = hglassogenesizes, sum.degrees = HGlasso.ECOLI.sum.degrees, max.degrees = HGlasso.ECOLI.max.degrees, sum.TFs = HGlasso.ECOLI.sum.TFs, sum.connected.nodes = HGlasso.ECOLI.sum.connected.nodes, amount.true.edges = HGlasso.ECOLI.amount.edges))
save(list = paste0("HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.results_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))



###############################################################################
# Load SFGlasso hub Gene data. 
# /oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_hglasso
###############################################################################
library(bnlearn)
library(igraph)
# Treshds <- rev(seq(0.35,0.43,0.01))
 Treshds1 <- rev(seq(0.36,0.43,0.01))
 Treshds2 <- rev(seq(0.3,0.35,0.005))
Treshds <- c(Treshds1,Treshds2)
TreshdstoGrep <- paste0("alpha_",Treshds,"_")

pattern <- paste0("glasso_sf")
glasso_sf_genes_list <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_scalefree"), full.names = T, pattern = pattern)
glasso_sf_genes_names <- list.files(paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_scalefree"), pattern = pattern)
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
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.rda")
scaledEcv4B6<- data.frame(scale(dataEcv4B6))
corEcv4B6 <- cor(scaledEcv4B6)
glasso_sf_genes_pmats <- lapply(glasso_sf_genes_networks, function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6);return(y)})


glasso_sf_genes <- lapply(glasso_sf_genes_pmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL))
glasso_sf_genesizes <- sapply(glasso_sf_genes,function(x)length(E(x)))

Glasso_sf.ECOLI.nodes <- lapply(glasso_sf_genes,function(x)names(V(x)))
Glasso_sf.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)igraph::degree(y,nodes),USE.NAMES = FALSE), x = Glasso_sf.ECOLI.nodes, y = glasso_sf_genes,SIMPLIFY  = FALSE)
Glasso_sf.ECOLI.sum.degrees <- sapply(Glasso_sf.ECOLI.degrees,sum)
Glasso_sf.ECOLI.max.degrees <- sapply(Glasso_sf.ECOLI.degrees,max)
Glasso_sf.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = Glasso_sf.ECOLI.nodes,y = Glasso_sf.ECOLI.degrees)

#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFnames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfconnections.rda")


# TFs
Glasso_sf.ECOLI.sum.TFs <- sapply(Glasso_sf.ECOLI.connected.nodes, function(x) sum(x%in%TFgenenames))
# General
Glasso_sf.ECOLI.sum.connected.nodes<- sapply(Glasso_sf.ECOLI.connected.nodes, function(x) sum(x %in% apply(dfconnections[2,], MARGIN = 1,as.character)))
dfconnections[,2]
dfconnections[,1]

Glasso_sf.ECOLI.mean.degree <- Glasso_sf.ECOLI.sum.degrees/Glasso_sf.ECOLI.sum.connected.nodes


load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.rda")
Glasso_sf.ECOLI.edgelists <- lapply(glasso_sf_genes, function(x) as_edgelist(x))
Glasso_sf.ECOLI.edgecomparisons <-lapply(Glasso_sf.ECOLI.edgelists, function(z)apply(edgelistRegulon,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
# save(Glasso_sf.ECOLI.edgecomparisons, file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso_sf.ECOLI.edgecomparisons.rda")



assign(paste0("Glasso_sf.ECOLI.edgecomparisons_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), Glasso_sf.ECOLI.edgecomparisons)
save(list = paste0("Glasso_sf.ECOLI.edgecomparisons_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/resultsGlasso_sf.ECOLI.edgecomparisons_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1.rda"))

# load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.edgecomparisons_l1_",Treshds_HGL[1],"_",Treshds_HGL[length(Treshds_HGL)],"_l2_",l2,"_l3_",l3,".rda"))
# HGlasso.ECOLI.amount.edges <-sapply(HGlasso.ECOLI.edgecomparisons_l1_0.98_0.7_l2_0.95_l3_7,sum)
Glasso_sf.ECOLI.amount.edges <- sapply(Glasso_sf.ECOLI.edgecomparisons,sum)

assign(paste0("Glasso_sf.ECOLI.results_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), 
       data.frame(networksize = glasso_sf_genesizes, sum.degrees = Glasso_sf.ECOLI.sum.degrees, max.degrees = Glasso_sf.ECOLI.max.degrees, sum.TFs = Glasso_sf.ECOLI.sum.TFs, sum.connected.nodes = Glasso_sf.ECOLI.sum.connected.nodes, amount.true.edges = Glasso_sf.ECOLI.amount.edges))
save(list = paste0("Glasso_sf.ECOLI.results_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1"), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso_sf.ECOLI.results_alpha_",Treshds[1],"_",Treshds[length(Treshds)],"_it_1.rda"))



############################################################################
# cifras
############################################################################
# Hglasso
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.9_l3_7.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0_l3_100.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10.rda")
# SF Glasso
load(file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1.rda"))
# Glasso
load(file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Glasso.ECOLI.edgecomparisons_0.99_0.7.rda")
Glasso.ECOLI.amount.edges <- sapply(Glasso.ECOLI.edgecomparisons_0.99_0.7,sum)
# HC 
load(file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/HC.ECOLI.edgecomparisons.rda")
HC.ECOLI.amount.edges <- sapply(HC.ECOLI.edgecomparisons,sum)

HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7
HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7
HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10


# Plot network size versus amount of true edges in EdgerulonDB
plot(genesizes,HC.ECOLI.amount.edges, xlim = c(0,7000), ylim = c(0,200))
text(genesizes,HC.ECOLI.amount.edges, labels = HC.ECOLI.sum.TFs, pos = 1)
points(glassogenesizes,Glasso.ECOLI.amount.edges,col = "blue")
text(glassogenesizes,Glasso.ECOLI.amount.edges,labels = Glasso.ECOLI.sum.TFs, col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$amount.true.edges, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges, col = "pink",xlim = c(0,4500),ylim = c(0,100))
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$amount.true.edges, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$amount.true.edges, col = "green")
# text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges, labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$max.degrees , pos = 1,col = "pink")
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges, labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs , pos = 2,col = "pink")
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$amount.true.edges, labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.TFs, pos = 4, col = "purple")
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$amount.true.edges, col = "orange")
text(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$amount.true.edges, labels = Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs, col = "orange", pos = 1)
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$amount.true.edges, labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.TFs, pos = 1,col = "green")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0_l3_100$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0_l3_100$amount.true.edges, col = "dark green")

# Plot amount of TFs (Hubs), versus True edges. 
points(HC.ECOLI.sum.TFs,HC.ECOLI.amount.edges)
text(HC.ECOLI.sum.TFs, HC.ECOLI.amount.edges, labels = genesizes)
plot(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges, col = "pink",xlim = c(0,55),ylim = c(0,110))
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$amount.true.edges, col = "orange")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.TFs,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$amount.true.edges, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.TFs,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$amount.true.edges, col = "green")
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges,labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize, pos = 1, col = "pink")
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.TFs,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$amount.true.edges,labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$networksize, pos = 1, col = "green")
text(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$amount.true.edges, labels = Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize, pos = 3, col = "orange")



# Network size, relative amount of true edges
plot(genesizes,HC.ECOLI.amount.edges/genesizes, xlim = c(0,11000), ylim = c(0,0.05))
points(glassogenesizes,Glasso.ECOLI.amount.edges/glassogenesizes,col = "blue")
# points(hglassogenesizes,HGlasso.ECOLI.amount.edges/hglassogenesizes, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$amount.true.edges/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize, col = "pink")
points(glasso_sf_genesizes,Glasso_sf.ECOLI.amount.edges/glasso_sf_genesizes, col = "orange")

# Network size, connected nodes. 
plot(genesizes,HC.ECOLI.sum.connected.nodes, xlim = c(0,11000), ylim = c(0,2000))
points(glassogenesizes,Glasso.ECOLI.sum.connected.nodes,col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, col = "pink")
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.connected.nodes, col = "orange")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.connected.nodes, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.connected.nodes, col = "green")

plot(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, col = "pink")
# points(glasso_sf_genesizes,Glasso_sf.ECOLI.sum.connected.nodes, col = "orange")
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.connected.nodes, col = "orange")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.connected.nodes, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.connected.nodes, col = "green")
length(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7)

# Networksize vs Amount of TFs (hubs)
plot(genesizes,HC.ECOLI.sum.TFs, xlim = c(0,11000), ylim = c(0,220))
points(glassogenesizes,Glasso.ECOLI.sum.TFs,col = "blue")
# points(hglassogenesizes,HGlasso.ECOLI.sum.TFs, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.TFs, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs, col = "pink")
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs, col = "orange")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_l1_l3_10$sum.TFs, col = "purple")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.97_l3_7$sum.TFs, col = "green")

plot(genesizes,unlist(HC.ECOLI.sum.TFs)/unlist(HC.ECOLI.sum.connected.nodes), xlim = c(0,11000), ylim = c(0,0.1))
points(glassogenesizes,unlist(Glasso.ECOLI.sum.TFs)/unlist(Glasso.ECOLI.sum.connected.nodes),col = "blue")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes, col = "red")
points(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, col = "pink")
points(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs/Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.connected.nodes, col = "orange")
# points(hglassogenesizes,unlist(HGlasso.ECOLI.sum.TFs)/unlist(HGlasso.ECOLI.sum.connected.nodes), col = "red")
text(genesizes,unlist(HC.ECOLI.sum.TFs)/unlist(HC.ECOLI.sum.connected.nodes),labels = HC.ECOLI.amount.edges)
text(Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$networksize,Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.TFs/Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$sum.connected.nodes, labels = Glasso_sf.ECOLI.results_alpha_0.43_0.3_it_1$amount.true.edges,col = "orange")
text(glassogenesizes,unlist(Glasso.ECOLI.sum.TFs)/unlist(Glasso.ECOLI.sum.connected.nodes), labels = Glasso.ECOLI.amount.edges ,col = "blue")
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$sum.connected.nodes, labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_20$amount.true.edges ,col = "red")
text(HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$networksize,HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.TFs/HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$sum.connected.nodes, labels = HGlasso.ECOLI.results_l1_0.98_0.7_l2_0.95_l3_7$amount.true.edges, col = "pink")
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
