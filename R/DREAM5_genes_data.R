#########################################################################
#'https://static-content.springer.com/esm/art%3A10.1038%2Fnmeth.2016/MediaObjects/41592_2012_BFnmeth2016_MOESM584_ESM.zip'
# cd data/Untitled/Trabajo/R_practice/exp_genes/rawdata && { curl -O https://static-content.springer.com/esm/art%3A10.1038%2Fnmeth.2016/MediaObjects/41592_2012_BFnmeth2016_MOESM584_ESM.zip ; cd -; }
# 
#########################################################################
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
DREAM5.N1.data.A <-read.table(file = 'rawdata/DREAM5_network_inference_challenge/Network1/input data/net1_expression_data.tsv', sep = '\t', header = TRUE)
TFset.N1.A <- read.table(file = 'rawdata/DREAM5_network_inference_challenge/Network1/input data/net1_transcription_factors.tsv', sep = '\t', header = FALSE)
DREAM5.N1.goldstandard.A <- read.table(file = 'rawdata/DREAM5_network_inference_challenge/Network1/gold standard/DREAM5_NetworkInference_GoldStandard_Network1.tsv', sep = '\t', header = FALSE)
DREAM5.N1.gene.ids <- read.table(file = 'rawdata/DREAM5_network_inference_challenge/Network1/anonymization/net1_gene_ids.tsv', sep = '\t', header = FALSE)
save(DREAM5.N1.data.A, file = "data/initial_data/DREAM5.N1.data.A.rda" )
save(TFset.N1.A,file = "data/initial_data/TFset.N1.A.rda" )
save(DREAM5.N1.goldstandard.A,file = "data/initial_data/DREAM5.N1.goldstandard.A.rda" )
save(DREAM5.N1.gene.ids, file = "data/initial_data/DREAM5.N1.gene.ids.rda")
# Check if match between identities and data
all.equal(DREAM5.N1.gene.ids$V1,names(DREAM5.N1.data.A)) #
# Change IDs to real names
DREAM5.N1.data <- DREAM5.N1.data.A
names(DREAM5.N1.data) <- DREAM5.N1.gene.ids$V2
# Check which TFs match identities
a <-which(TFset.N1.A$V1 ==DREAM5.N1.gene.ids$V1)
DREAM5.N1.gene.ids[a,]
TFset.N1 <- DREAM5.N1.gene.ids$V2[a]
########################################################################
# CHECK for unique edges
########################################################################
load("data/initial_data/DREAM5.N1.data.A.rda" )
load("data/initial_data/TFset.N1.A.rda" )
load("data/initial_data/DREAM5.N1.goldstandard.A.rda" )
load("data/initial_data/DREAM5.N1.gene.ids.rda")
load(file = "data/initial_data/edgelist_DREAM5.N1_gold.rda")
u1 <- unique(edgelist_DREAM5.N1_gold)
sames <- which(u1[,1]==u1[,2])
u1[sames,]
u2 <- u1[-sames,]
u3 <-apply(u1,MARGIN=1,function(x)apply(u1,MARGIN = 1, function(y) all(rev(y)==x)))
u4 <- which(u3==TRUE,arr.ind=TRUE)
u2[1279,]
u2[127,]

u4 <- u2[-u4[,1],]
nrow(u4)
edgelistRegulon.min <- u4



#############################################################################
# Learn BN network
#############################################################################
library(bnlearn)
library(igraph)


load(file = "data/initial_data/DREAM5.N1.data.A.rda" )
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))

for(k in c(1)){
  data <- scaledDREAM5.N1.data.A
  start <- NULL
  steps <- 50
  last <- 9950

  for (m in 0:(last/steps)) {
    i <- m*steps
    j <- i+steps
    HC.DREAM5.N1 <- hc(data, max.iter = steps, score = "bic-g",start = start)
    assign(paste0("DREAM5_N1_hc_",k,"_",i,"_",j,"i"), HC.DREAM5.N1)
    
    save(list = paste0("DREAM5_N1_hc_",k,"_",i,"_",j,"i"), 
         file = paste0("data/hciterations/perm",k,"/DREAM5_N1_hc_",k,"_",i,"_",j,"i.rda"))
    rm(list = paste0("DREAM5_N1_hc_",k,"_",i,"_",j,"i"))
    
    if(m==0){
      start <- HC.DREAM5.N1
    } else if(narcs(HC.DREAM5.N1) == narcs(start)){
      break
    } else {start <- HC.DREAM5.N1;HC.DREAM5.N1 <- NULL}
    
  }
}

 HC.ECOLI.moral <- moral(HC.ECOLI)
 HC.ECOLI.igraph <- as.undirected(igraph.from.graphNEL(as.graphNEL(HC.ECOLI.moral)))
 
 degreesHC <- sapply(nodes(HC.ECOLI.moral),function(x)bnlearn::degree(HC.ECOLI.moral,x))
 sort(degreesHC,decreasing = TRUE)
 connodes <- nodes(HC.ECOLI.moral)[which(degreesHC!=0)]
connodes%in%TFset.N1.A$V1 
#############################################################################
# Learn GLASSO network
#############################################################################
library(glasso)
load(file = "data/initial_data/DREAM5.N1.data.A.rda" )
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)

#tresholds <- seq(0.8,0.99,0.01)
#tresholds <- seq(0.7,0.79,0.01)
#tresholds <- seq(0.6,0.69,0.01)
#tresholds <- seq(0.5,0.59,0.01)
tresholds <- seq(0.4,0.49,0.01)

for(i in 1:length(tresholds)){
  GL.DREAM5.N1 <- glasso(corDREAM5.N1, rho = tresholds[i])
  attr(GL.DREAM5.N1, "rho") <- tresholds[i]
  nedgesprecGL <- (length(which(GL.DREAM5.N1$wi != 0))-length(diag(GL.DREAM5.N1$wi)))/2
  filename <- paste0("data/DREAM5.N1_glasso_pearson/DREAM5.N1_glasso_",nedgesprecGL,"_rho_",tresholds[i],".rda")
  assign(paste0("DREAM5.N1_glasso_",nedgesprecGL,"_rho_",tresholds[i]), GL.DREAM5.N1 )
  save(list = paste0("DREAM5.N1_glasso_",nedgesprecGL,"_rho_",tresholds[i]), file = filename)
}


pmat <- GL.ECOLI$wi
colnames(pmat)<- colnames(corEcv4B6)
graphGL <- graph_from_adjacency_matrix(pmat, mode = "undirected",diag = FALSE,weighted = "precision",add.colnames = NULL)
numberofedgesGL <- length(E(graphGL))
edgelistGL <- as_edgelist(graphGL)
####################################################################################
# Learn scalefree
####################################################################################
library(glasso)
load(file = "data/initial_data/DREAM5.N1.data.A.rda" )
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)
nvars <- ncol(scaledDREAM5.N1.data.A)

for(alpha in rev(seq(0.20,0.29,0.01))){
#for(alpha in rev(seq(0.31,0.39,0.01))){
# for(alpha in rev(seq(0.305,0.345,0.005))){
# for(alpha in c(0.3)){
# for(alpha in c(0.4)){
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
      glasso.DREAM5 <- glasso(corDREAM5.N1, 
                              rho = th.matrix, 
                              maxit = 1)
    } else { glasso.DREAM5 <- glasso(corDREAM5.N1, rho = th.matrix, maxit = 1, 
                                     wi.init = wistart, 
                                     w.init = wstart, start = "warm")}
    
    
    wistart <- glasso.DREAM5$wi
    wstart <- glasso.DREAM5$w
    print(paste0("iteration ",it," done"))
    it <- it +1
  }
  
  attr(glasso.DREAM5, "alpha") <- alpha
  nedgesprecSFGL <- (length(which(glasso.DREAM5$wi != 0))-length(diag(glasso.DREAM5$wi)))/2
  filename <- paste0("data/DREAM5.N1_glasso_sf_pearson/DREAM5.N1_glasso_sf_",nedgesprecSFGL,"_alpha_",alpha,"_it_1.rda")
  assign(paste0("DREAM5.N1_glasso_sf_",nedgesprecSFGL,"_alpha_",alpha,"_it_1"), glasso.DREAM5)
  save(list = paste0("DREAM5.N1_glasso_sf_",nedgesprecSFGL,"_alpha_",alpha,"_it_1"), file = filename)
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
################################################################################
# Learn Hub Glasso network
################################################################################
library("hglasso")
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
load(file = "data/initial_data/DREAM5.N1.data.A.rda" )
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)

lambda1values <- rev(seq(0.40,0.59,0.01))
#lambda1values <- rev(seq(0.60,0.86,0.01))
#lambda1values <- rev(seq(0.86,0.88,0.01))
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
  HGL.DREAM5.N1 <- hglasso(S = corDREAM5.N1, lambda1 = lambda1value, lambda2=lambda2value, lambda3=lambda3value, convergence = 1e-10
                           , maxiter = 1000, start = "cold", var.init = NULL, trace=TRUE)
  thetamat <- HGL.DREAM5.N1$Theta
  attr(HGL.DREAM5.N1, "l1l2l3") <- c(lambda1value,lambda2value,lambda3value)
  nedgesprecHGL <- (length(which(thetamat != 0))-length(diag(thetamat)))/2
  filename <- paste0("data/DREAM5.N1_hglasso_pearson/l2_",l2,"_l3_",l3,"/DREAM5.N1_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL,".rda")
  assign(paste0("DREAM5.N1_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), HGL.DREAM5.N1)
  save(list = paste0("DREAM5.N1_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), file = filename)
}

################################################################################
# Learn Hub Glasso network with varying lambda 2 
################################################################################
library("hglasso")
load(file = "data/initial_data/DREAM5.N1.data.A.rda" )
scaledDREAM5.N1.data.A <- data.frame(scale(DREAM5.N1.data.A))
corDREAM5.N1 <- cor(scaledDREAM5.N1.data.A)


#lambda2values <- rev(seq(0.55,0.65,0.01)) # Done, all with 14 edges
# l1 = 0.95;l3 = 14

lambda1values <- rev(seq(0.40,0.67,0.02)) 
#lambda1values <- rev(seq(0.68,0.98,0.02)) 
l1 = "l2";l2 = "";l3 = 10


# max it 1000. 
# tolerance 1e-3


#lambda1values <-  rep(l1, length(lambda2values))
 lambda2values <- lambda1values
lambda3values <- rep(l3, length(lambda2values))


for(i in 1:length(lambda1values)){
  lambda1value <- lambda1values[i]
  lambda2value <- lambda2values[i]
  lambda3value <- lambda3values[i]
  HGL.DREAM5.N1 <- hglasso(S = corDREAM5.N1, lambda1 = lambda1value, lambda2=lambda2value, lambda3=lambda3value, convergence = 1e-10
                       , maxit
                       er = 1000, start = "cold", var.init = NULL, trace=TRUE)
  thetamat <- HGL.DREAM5.N1$Theta
  attr(HGL.DREAM5.N1, "l1l2l3") <- c(lambda1value,lambda2value,lambda3value)
  nedgesprecHGL <- (length(which(thetamat != 0))-length(diag(thetamat)))/2
  filename <- paste0("data/DREAM5.N1_hglasso_pearson/l1_",l1,"_l3_",l3,"/DREAM5.N1_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL,".rda")
  assign(paste0("DREAM5.N1_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), HGL.DREAM5.N1)
  save(list = paste0("DREAM5.N1_hglasso_l1_",lambda1value,"_l2_",lambda2value,"_l3_",lambda3value,"_",nedgesprecHGL), file = filename)
}

