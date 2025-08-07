#####################################################################################
# Reconstruction E_coli_genes dataset as used in 
# - Enhanced construction of gene regulatory networks using hub gene information - 
# https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-017-1576-1#Tab7
# The dataset is constructed out of 2 datasets.
# Part 1: Many Microbe Microarrays Database (M3D database) 
# * Artikel: https://academic.oup.com/nar/article/36/suppl_1/D866/2506753
# * Main site: http://m3d.mssm.edu/norm/
# * Downloaded item: E_coli_v4_Build_6.tar.gz    
# Part 2: RegulonDB Database 
# * Artikel: http://regulondb.ccg.unam.mx/menu/download/datasets/index.jsp
# * Downloaded item: TF - gene interactions
#####################################################################################
# Part 1: M3D
#####################################################################################
rm(list = ls())
M3D <- readLines("../Data/genes/Gene_sequence.txt")
commentlinesM3D <- grep("#",M3D)
genelinesM3D <-M3D[-commentlinesM3D]

variablesM3D <- seq(1,length(genelinesM3D),1)
dim(variablesM3D) <- c(length(variablesM3D),1)

getlineM3D <- function(x){
  linesplit <- unlist(strsplit(genelinesM3D[x],"\t"))
  dflinesplit <- data.frame(linesplit[1:length(linesplit)])
  names(dflinesplit) <- unlist(strsplit(linesplit[2] ,"[(]"))[1]
  return(dflinesplit)
}

lineslistM3D <- apply(variablesM3D,FUN =getlineM3D,MARGIN =1)
lengthslinesM3D <- unlist(lapply(lineslistM3D, nrow))
losersM3D <- which(lengthslinesM3D!=12)
dfdataM3D <- data.frame(lineslistM3D)
#####################################################################################
# Part 2: Regulon
# We check which M3D E_coli_genes are in the Ecv4B6 gene list:
# All/to much
#####################################################################################
Ecv4B6 <- read.csv("../Data/genes/E_coli_v4_Build_6/avg_E_coli_v4_Build_6_exps466probes4297.tab", sep = "\t", head = TRUE)
E_coli_genes <- unlist(lapply(strsplit(as.character(Ecv4B6[1][,1]),"[_]"), function(x)x[1]))
# int1 <- names(dfdataM3D) %in%  E_coli_genes
###################################################################################
# We chech which M3D E_coli_genes are in the interaction network list:
# from these genes we have information 
###################################################################################
tinteractions <- readLines("../Data/genes/network_tf_gene.txt")
# Filter comments
tint_lines <- tinteractions[-grep("#",tinteractions)]

connections <- seq(1,length(tint_lines),1)
dim(connections) <- c(length(connections),1)

getlineGeneCon <- function(x){
  linesplit <- unlist(strsplit(tint_lines[x],"\t"))
  dflinesplit <- data.frame(as.character(linesplit[1:length(linesplit)]))
  names(dflinesplit) <- paste0("con",x)
  return(dflinesplit)
}

lineslistGeneCon <- apply(connections,FUN =getlineGeneCon,MARGIN =1)
lengthslinesGeneCon <- unlist(lapply(lineslistGeneCon, nrow))
losersGeneCon <- which(lengthslinesGeneCon!=5)
dfconnections <- data.frame(lineslistGeneCon)
dfconnections[1]

# We check the unique different sites from the connections
conTO <- unique(apply(dfconnections[2,],MARGIN = 2,FUN= as.character))
conFROM <- unique(apply(dfconnections[1,],MARGIN = 2,FUN= as.character))
conFROM %in% conTO
conTO %in%conFROM

# i.e. they are complementary
int2 <- E_coli_genes %in% conTO
int3 <- E_coli_genes %in% conFROM # no one because of Mayuscula!

###################################################################################
# Names of TFs and their belonging genes in TFSet.txt of regulonDB
###################################################################################
TFSet <- readLines("../Data/genes/TFSet.txt")
# Filter comments
TFSet_lines <- TFSet[-grep("#",TFSet)]

TFs <- seq(1,length(TFSet_lines),1)
dim(TFs) <- c(length(TFs),1)

getlineTFs <- function(x){
  linesplit <- unlist(strsplit(TFSet_lines[x],"\t"))
  dflinesplit <- data.frame(as.character(linesplit[1:length(linesplit)]))
  names(dflinesplit) <- as.character(linesplit[3])
  return(dflinesplit)
} 

lineslistTFs <- apply(TFs,FUN =getlineTFs,MARGIN =1)
lengthslinesTFs <- unlist(lapply(lineslistTFs, nrow))
# losersTFs <- which(lengthslinesTFs!=8)
# dfTFs <- data.frame(lineslistTFs)
# in de derde rij van de eerste colum ( heet er maar één staat de gene name)
TFgenenames <- sapply(lineslistTFs, FUN = names)
# in de tweede rij van de eerste colum (heeft er maar één) staat de TF name
TFnames <- sapply(lineslistTFs, function(x)x[2,1])


eqgenes <- apply(dfconnections[1,],MARGIN = 2, FUN = function(x)which(x==TFnames))
startedge <- TFgenenames[eqgenes]
endedge <- apply(dfconnections[2,],MARGIN = 2,FUN = function(x)x)

u.end<- unique(endedge) #1847
u.start<-unique(startedge) #211


# We combine the two datasets
indR <- E_coli_genes%in%union(u.start,u.end)
targetgenes <- E_coli_genes[indR]


# Make dataframe of Ecv4B6: Eerste column zijn namen. Geselecteerde rijen zijn int2.
Ecv4B6subset <- Ecv4B6[indR,]
Ecv4B6subset2 <- Ecv4B6subset[,2:ncol(Ecv4B6subset)]
rownames(Ecv4B6subset2) <- targetgenes
dataEcv4B6.ext <- data.frame(t(Ecv4B6subset2))
length(dataEcv4B6.ext)
save(dataEcv4B6.ext,file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda" )

scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
corEcv4B6.ext <- cor(scaledEcv4B6.ext)



edgelistRegulon <- matrix(c(startedge,endedge),nrow = length(startedge),ncol=2)
# i1 <- apply(edgelistRegulon,MARGIN=1,function(x)apply(edgelistRegulon,MARGIN = 1, function(y) all(rev(y)==x)))
# which(i1==TRUE,arr.ind=TRUE)

# edgelistRegulon analyse:
# alleen unieke elementen, één kant op. 
u1 <- unique(edgelistRegulon)
sames <- which(u1[,1]==u1[,2])
u1[sames,]
u2 <- u1[-sames,]
u3 <-apply(u2,MARGIN=1,function(x)apply(u2,MARGIN = 1, function(y) all(rev(y)==x)))
u4 <- which(u3==TRUE,arr.ind=TRUE)
u2[1279,]
u2[127,]

u4 <- u2[-u4[,1],]
nrow(u4)
edgelistRegulon.min <- u4
save(edgelistRegulon.min, file = "results/edgelistRegulon.min.rda" )

# Total amount of TFs that are connected in the edgelist RegulonDB. 
unique(startedge)
unique(TFgenenames[eqgenes]) # 211
unique(endedge[endedge%in%TFgenenames]) #155
sum(unique(endedge[endedge%in%TFgenenames])%in%unique(startedge)) #153
sum(TFgenenames%in%(union(startedge,endedge))) #213
# TFs in E_coli
sum(TFgenenames %in% E_coli_genes) #179
# Amount of E_coli in 
sum(E_coli_genes %in% startedge) #172
sum(E_coli_genes[E_coli_genes%in%TFgenenames] %in% endedge)#138
sum((E_coli_genes[E_coli_genes %in% TFgenenames])%in%endedge) #138
sum((E_coli_genes[E_coli_genes %in% TFgenenames])%in%startedge)#172

E_coli_genes[E_coli_genes%in%TFgenenames & E_coli_genes%in%startedge]
E_coli_genes[E_coli_genes%in%TFgenenames & E_coli_genes%in%endedge]
E_coli_genes[E_coli_genes%in%TFgenenames & E_coli_genes%in%startedge &(E_coli_genes%in%endedge)] # Er zitten er 137 zowel in end als in start
E_coli_genes[E_coli_genes%in%TFgenenames& (!(E_coli_genes%in%startedge))&E_coli_genes%in%endedge] # Er zit er 1 wel in end maar niet in start
E_coli_genes[E_coli_genes%in%TFgenenames& ((E_coli_genes%in%startedge))& !E_coli_genes%in%endedge] # Er zit er 35 wel in start maar niet in end
E_coli_genes[E_coli_genes%in%TFgenenames& (E_coli_genes%in%startedge|E_coli_genes%in%endedge)] # Er zit er 173 of in start of in end
u.end<- unique(endedge) #1847
u.start<-unique(startedge) #211
sum(u.end%in%u.start)# overlap = 153
sum(u.start%in%u.end)# overlap = 153

# total amount of unique nodes in edges of the RegulonDB.
1847+211-153 = 1905
length(unique(union(u.start,u.end))) #1905
# Total amount of nodes in as well M3D as in RegulonDB
sum(E_coli_genes%in%union(u.start,u.end)) #1683
# Old edges that are as well in M3D as in endedges RegulonDB
E_coli_genes[E_coli_genes%in%endedge]#1648

# edges in edgelists that are usefull for M3d_ecoli nodes.
m3d_ecoli_nodes <- E_coli_genes[E_coli_genes%in%union(u.start,u.end)]
sum(startedge%in%m3d_ecoli_nodes&endedge%in%m3d_ecoli_nodes) # 3712
sum(u4[,1]%in%m3d_ecoli_nodes&u4[,2]%in%m3d_ecoli_nodes) # 3381
edgelistRegulon.m3dnodes <-u4[u4[,1]%in%m3d_ecoli_nodes&u4[,2]%in%m3d_ecoli_nodes,]
save(edgelistRegulon.m3dnodes, file = "results/edgelistRegulon.m3dnodes.rda" )

#############################################################################
# Learn BN network
#############################################################################
library(bnlearn)
library(igraph)


load(file = "/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda" )
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
# HC.ECOLI <- hc(scaledEcv4B6, max.iter =700, score ="bic-g")


for(k in c(1)){
  data <- scaledEcv4B6.ext
  start <- NULL
  steps <- 50
  last <- 9950
  for (m in 0:(last/steps)) {
    i <- m*steps
    j <- i+steps
    HC.ECOLI <- hc(data, max.iter = steps, score = "bic-g",start = start)
    assign(paste0("Ecv4B6.ext_hc",k,"_",i,"_",j,"i"), HC.ECOLI)
    
    save(list = paste0("Ecv4B6.ext_hc",k,"_",i,"_",j,"i"), 
         file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm",k,"/Ecv4B6.ext_hc",k,"_",i,"_",j,"i.rda"))
    
    if(m==0){
      start <- HC.ECOLI
    } else if(narcs(HC.ECOLI) == narcs(start)){
      break
    } else {start <- HC.ECOLI}
    
  }
}




HC.ECOLI.moral <- moral(HC.ECOLI)
HC.ECOLI.igraph <- as.undirected(igraph.from.graphNEL(as.graphNEL(HC.ECOLI.moral)))

degreesHC <- sapply(nodes(HC.ECOLI.moral),function(x)bnlearn::degree(HC.ECOLI.moral,x))
sort(degreesHC,decreasing = TRUE)
connodes <- nodes(HC.ECOLI.moral)[which(degreesHC!=0)]
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 

connodes %in% apply(dfconnections[2,], MARGIN = 1,as.character)
connodes %in% TFnames
sum(connodes %in% TFnames)

edgelistHC <- as_edgelist(HC.ECOLI.igraph)
class(edgelistHC)
#############################################################################
# Learn HC TRAIN Y TEST
#############################################################################
# TRAIN
#############################################################################
rm(list = ls())
library(bnlearn)
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
load(file = "results/dataEcv4B6.ext.rda" )
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
# make indTRAIN random half os samplesize.
samplesize <- nrow(scaledEcv4B6.ext)
# set.seed(45); ind.a <- sample(samplesize,samplesize/2,replace = FALSE)
# set.seed(45); ind.b <- sample(samplesize,samplesize/2,replace = FALSE)
# indTRAIN1.Ecv4B6.ext <- sort(ind.a)
# save(indTRAIN1.Ecv4B6.ext,file = "../Data/Ecoli_struct/hciterations.ext/indTRAIN1.Ecv4B6.ext.rda")
load(file = "../Data/Ecoli_struct/hciterations.ext/indTRAIN1.Ecv4B6.ext.rda")
# indTEST1.Ecv4B6.ext <- (1:samplesize)[-indTRAIN1.Ecv4B6.ext]


k <- 1
for(k in c(1)){
  learndata <-scaledEcv4B6.ext[indTRAIN1.Ecv4B6.ext,]
  start <- NULL
  steps <- 50
  last <- 9950

  for (m in 0:(last/steps)) {
    i <- m*steps
    j <- i+steps
    HC.ECOLI <- hc(learndata, max.iter = steps, score = "bic-g",start = start)
    assign(paste0("train1_Ecv4B6.ext_hc",k,"_",i,"_",j,"i"), HC.ECOLI)
    
    save(list = paste0("train1_Ecv4B6.ext_hc",k,"_",i,"_",j,"i"), 
         file = paste0("../Data/Ecoli_struct/hciterations.ext/perm",k,"train/train1_Ecv4B6.ext_hc",k,"_",i,"_",j,"i.rda"))
    
    if(m==0){
      start <- HC.ECOLI
    } else if(narcs(HC.ECOLI) == narcs(start)){
      break
    } else {start <- HC.ECOLI}
    
  }
}

#######################################################################
# TEST
#######################################################################
rm(list = ls())
library(bnlearn)
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
load(file = "results/dataEcv4B6.ext.rda" )
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
samplesize <- nrow(scaledEcv4B6.ext)
load(file = "../Data/Ecoli_struct/hciterations.ext/indTRAIN1.Ecv4B6.ext.rda")
indTEST1.Ecv4B6.ext <- (1:samplesize)[-indTRAIN1.Ecv4B6.ext]
rm(indTRAIN1.Ecv4B6.ext)

k <- 1
for(k in c(1)){
  testdata <-scaledEcv4B6.ext[indTEST1.Ecv4B6.ext,]
  start <- NULL
  steps <- 50
  last <- 9950

  for (m in 0:(last/steps)) {
    i <- m*steps
    j <- i+steps
    HC.ECOLI <- hc(testdata, max.iter = steps, score = "bic-g",start = start)
    assign(paste0("test1_Ecv4B6.ext_hc",k,"_",i,"_",j,"i"), HC.ECOLI)
    
    save(list = paste0("test1_Ecv4B6.ext_hc",k,"_",i,"_",j,"i"), 
         file = paste0("../Data/Ecoli_struct/hciterations.ext/perm",k,"test/test1_Ecv4B6.ext_hc",k,"_",i,"_",j,"i.rda"))
    
    if(m==0){
      start <- HC.ECOLI
    } else if(narcs(HC.ECOLI) == narcs(start)){
      break
    } else {start <- HC.ECOLI}
    
  }
}


#############################################################################
# Learn GLASSO network
#############################################################################
library(glasso)
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda")
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
corEcv4B6.ext <- cor(scaledEcv4B6.ext)

tresholds <- seq(0.8,0.99,0.01)
tresholds <- seq(0.7,0.79,0.01)
tresholds <- seq(0.6,0.69,0.01)

for(i in 1:length(tresholds)){
GL.ECOLI <- glasso(corEcv4B6.ext, rho = tresholds[i])
attr(GL.ECOLI, "rho") <- tresholds[i]
nedgesprecGL <- (length(which(GL.ECOLI$wi != 0))-length(diag(GL.ECOLI$wi)))/2
filename <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson/ECV4B6.ext_glasso_",nedgesprecGL,"_rho_",tresholds[i],".rda")
assign(paste0("ECV4B6.ext_glasso_",nedgesprecGL,"_rho_",tresholds[i]), GL.ECOLI )
save(list = paste0("ECV4B6.ext_glasso_",nedgesprecGL,"_rho_",tresholds[i]), file = filename)
}


pmat <- GL.ECOLI$wi
colnames(pmat)<- colnames(corEcv4B6)
graphGL <- graph_from_adjacency_matrix(pmat, mode = "undirected",diag = FALSE,weighted = "precision",add.colnames = NULL)
numberofedgesGL <- length(E(graphGL))
edgelistGL <- as_edgelist(graphGL)

################################################################################
# Learn Hub Glasso network
################################################################################
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda")
load("results/dataEcv4B6.ext.rda")
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
corEcv4B6.ext <- cor(scaledEcv4B6.ext)
# lambda1values <- rev(seq(0.72,0.98,0.02))
lambda1values <- rev(seq(0.6,0.7,0.02))
# l1 = seq, l2 = 0, l3 = 100
# l1 = seq, l2 = 0.5, l3 = 0.5
# l1 = seq, l2 = 0.9, l3 = 0.9
# l1 = seq, l2 = 0.9, l3 = 7
# l1 = seq; l2 = 0.95; l3 = 7
# l1 = seq, l2 = 0.97; l3 = 7
# l1 = seq, l2 = 0.95, l3 = 20
# l1 = seq, 
l2 = 0.95;l3 = 7
# max it 1000. 
# tolerance 1e-3
library("hglasso")

lambda2values <-  rep(l2, length(lambda1values))
# lambda2values <- lambda1values
lambda3values <- rep(l3, length(lambda1values))

for(i in 1:length(lambda1values)){
  lambda1value <- lambda1values[i]
  lambda2value <- lambda2values[i]
  lambda3value <- lambda3values[i]
HGL.ECOLI <- hglasso(S = corEcv4B6.ext, lambda1 = lambda1value, lambda2=lambda2value, lambda3=lambda3value, convergence = 1e-10
                     , maxiter = 1000, start = "cold", var.init = NULL, trace=TRUE)
thetamat <- HGL.ECOLI$Theta
attr(HGL.ECOLI, "l1l2l3") <- c(lambda1value,lambda2value,lambda3value)
nedgesprecHGL <- (length(which(thetamat != 0))-length(diag(thetamat)))/2
filename <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_",l2,"_l3_",l3,"/Ecv4B6.ext_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL,".rda")
assign(paste0("Ecv4B6.ext_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), HGL.ECOLI)
save(list = paste0("Ecv4B6.ext_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), file = filename)
}



colnames(thetamat)<- colnames(corEcv4B6)
graphHGL <- graph_from_adjacency_matrix(thetamat, mode = "undirected",diag = FALSE,weighted = "precision",add.colnames = NULL)
edgelistHGL <- as_edgelist(graphHGL)


hglasso_l1_0.98_l2_0.5_l3_0.5_46174$hubind

hglasso_l1_0.84_l2_0.8_l3_15_1$hubind
hglasso_l1_0.82_l2_0.8_l3_15_1$hubind

hglasso_l1_0.98_l2_0.95_l3_7_3009$hubind
hglasso_l1_0.96_l2_0.95_l3_7_3104$hubind

hglasso_l1_0.98_l2_0.95_l3_20_38$hubind
hglasso_l1_0.96_l2_0.95_l3_20_142$hubind


hglasso_l1_0.94_l2_0.9_l3_7_7930$hubind
hglasso_l1_0.96_l2_0.9_l3_7_8101$hubind
hglasso_l1_0.98_l2_0.9_l3_7_8015$hubind

hglasso_l1_0.96_l2_0.95_l3_7_3104$hubind


################################################################################
# Learn Hub Glasso network with varying lambda 2 
################################################################################
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda")
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
corEcv4B6.ext <- cor(scaledEcv4B6.ext)
# lambda1values <- rev(seq(0.72,0.98,0.02))
lambda2values <- rev(seq(0.5,0.85,0.05))
# l1 = seq, l2 = 0, l3 = 100
# l1 = seq, l2 = 0.5, l3 = 0.5
# l1 = seq, l2 = 0.9, l3 = 0.9
# l1 = seq, l2 = 0.9, l3 = 7
# l1 = seq; l2 = 0.95; l3 = 7
# l1 = seq, l2 = 0.97; l3 = 7
# l1 = seq, l2 = 0.95, l3 = 20
# l1 = seq, 
l1 = 0.95;l3 = 14
# max it 1000. 
# tolerance 1e-3
library("hglasso")

lambda1values <-  rep(l1, length(lambda2values))
# lambda2values <- lambda1values
lambda3values <- rep(l3, length(lambda2values))

for(i in 1:length(lambda1values)){
  lambda1value <- lambda1values[i]
  lambda2value <- lambda2values[i]
  lambda3value <- lambda3values[i]
  HGL.ECOLI <- hglasso(S = corEcv4B6.ext, lambda1 = lambda1value, lambda2=lambda2value, lambda3=lambda3value, convergence = 1e-10
                       , maxiter = 1000, start = "cold", var.init = NULL, trace=TRUE)
  thetamat <- HGL.ECOLI$Theta
  attr(HGL.ECOLI, "l1l2l3") <- c(lambda1value,lambda2value,lambda3value)
  nedgesprecHGL <- (length(which(thetamat != 0))-length(diag(thetamat)))/2
  filename <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l1_",l1,"_l3_",l3,"/Ecv4B6.ext_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL,".rda")
  assign(paste0("Ecv4B6.ext_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), HGL.ECOLI)
  save(list = paste0("Ecv4B6.ext_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), file = filename)
}




####################################################################################
# Learn scalefree
####################################################################################
library(glasso)
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda")
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
corEcv4B6.ext <- cor(scaledEcv4B6.ext)
nvars <- ncol(scaledEcv4B6.ext)

# for(alpha in c(0.24,0.23,0.22,0.21)){
# for(alpha in rev(seq(0.36,0.39,0.01))){
# for(alpha in rev(seq(0.41,0.44,0.01))){
# for(alpha in rev(seq(0.35,0.45,0.01))){
 # for(alpha in rev(seq(0.305,0.345,0.005))){
   for(alpha in c(0.3)){
# for(alpha in rev(seq(0.05,0.45,0.05))){
  wistart <- diag(nvars)
  th.matrix <- matrix(nrow = nvars,ncol = nvars) 
  it <- 0
  while (it <= 1) {
    for(i in 1:(nrow(th.matrix)-1)){
      k <- i+1
      for(j in k:nrow(th.matrix)){
        th.matrix[i,j] <- th.matrix[j,i] <- alpha*(1/(sum(abs(wistart[i,][-i]))+wistart[i,i]) + 1/(sum(abs(wistart[j,][-j]))+wistart[j,j]))
      }
    }
    diag(th.matrix) <- (2*alpha)/diag(wistart)
    
    if (it ==0) {#wstart <- corRMSmatrix + th.matrix %*% diag(nvars)
      glasso.Ecv4B6 <- glasso(corEcv4B6.ext, 
                               rho = th.matrix, 
                               maxit = 1)
    } else { glasso.Ecv4B6 <- glasso(corEcv4B6.ext, rho = th.matrix, maxit = 1, 
                                      wi.init = wistart, 
                                      w.init = wstart, start = "warm")}
    
    
    wistart <- glasso.Ecv4B6$wi
    wstart <- glasso.Ecv4B6$w
    print(paste0("iteration ",it," done"))
    it <- it +1
  }
  
  attr(glasso.Ecv4B6, "alpha") <- alpha
  nedgesprecSFGL <- (length(which(glasso.Ecv4B6$wi != 0))-length(diag(glasso.Ecv4B6$wi)))/2
  filename <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree/ECV4B6.ext_glasso_sf_",nedgesprecSFGL,"_alpha_",alpha,"_it_1.rda")
  assign(paste0("ECV4B6.ext_glasso_sf_",nedgesprecSFGL,"_alpha_",alpha,"_it_1"), glasso.Ecv4B6)
  save(list = paste0("ECV4B6.ext_glasso_sf_",nedgesprecSFGL,"_alpha_",alpha,"_it_1"), file = filename)
}

load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_scalefree/glasso_sf_374.5_alpha_0.4_it_1.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6pearson_scalefree/glasso_sf_2183_alpha_0.35_it_1.rda")
pmatSF <- glasso_sf_2183_alpha_0.35_it_1$wi
pmatSF <- glasso_sf_374.5_alpha_0.4_it_1$wi
colnames(pmatSF)<- colnames(corEcv4B6)
graphSF <- graph_from_adjacency_matrix(pmatSF, mode = "undirected",diag = FALSE,weighted = "precision",add.colnames = NULL)
nedgesprecSF <- (length(which(pmatSF!= 0))-length(diag(pmatSF)))/2
edgelistSF <- as_edgelist(graphSF)
degree(graphSF)
###################################################################################
# Check the amount of True positives
###################################################################################
edgecomparisonHGL<- apply(edgelistRegulon,MARGIN = 1, function(y) apply(edgelistHGL, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y)))
sum(edgecomparisonHGL)
edgecomparisonHC<-apply(edgelistRegulon,MARGIN = 1, function(y) apply(edgelistHC, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y)))
sum(edgecomparisonHC)
edgecomparisonGL<-apply(edgelistRegulon,MARGIN = 1, function(y) apply(edgelistGL, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y)))
sum(edgecomparisonGL)
edgecomparisonSF <-apply(edgelistRegulon,MARGIN = 1, function(y) apply(edgelistSF, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y)))
sum(edgecomparisonSF)
unlist(apply(edgecomparisonHC, MARGIN = 1, function(x)edgelistRegulon[x,]))
unlist(apply(edgecomparisonHGL, MARGIN = 1, function(x)edgelistRegulon[x,]))
unlist(apply(edgecomparisonGL, MARGIN = 1, function(x)edgelistRegulon[x,]))
unlist(apply(edgecomparisonSF, MARGIN = 1, function(x)edgelistRegulon[x,]))

########################################################################
# Load the networks in lists like model evaluation
# apply the above 
########################################################################