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
nrs1 <- seq(5450,9950,150)
nrs2 <- nrs1 + 50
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
rm(list = hc_genes_names)
names(hc_genes)


HC.ECOLI.morals <- lapply(hc_genes,moral)
nedgesmorals <- sapply(HC.ECOLI.morals, narcs)
HC.ECOLI.igraphs <- lapply(HC.ECOLI.morals, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))


HC.ECOLI.bn.igraphs <- lapply(hc_genes, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))

# HC.ECOLI.hubscore <- sapply(HC.ECOLI.igraphs,function(x) hub_score(x)$value)
# HC.ECOLI.nodes <- lapply(HC.ECOLI.morals,nodes)
# HC.ECOLI.degrees <- mapply(function(x,y) sapply(x, function(nodes)bnlearn::degree(y,nodes)), x = HC.ECOLI.nodes, y = HC.ECOLI.morals,SIMPLIFY  = FALSE)
# HC.ECOLI.sum.degrees <- sapply(HC.ECOLI.degrees,sum)
# HC.ECOLI.max.degrees <- sapply(HC.ECOLI.degrees,max)
# HC.ECOLI.connected.nodes <- mapply(function(x,y)x[which(y!=0)],x = HC.ECOLI.nodes,y = HC.ECOLI.degrees, SIMPLIFY = FALSE)
#Check nu welke van deze verbondennodes (connodes) is in TFSET. 
# TF binding sites 
load("results/TFnames.rda")
load("results/TFgenenames.rda")
load("results/dfconnections.rda")
load("results/edgelistRegulon.m3dnodes.rda")

# # TFs
# HC.ECOLI.sum.TFs <- sapply(HC.ECOLI.connected.nodes, function(x) sum(x%in%TFgenenames))
# # General # DEZE CHECKENN!!!
# HC.ECOLI.sum.connected.nodes <- sapply(HC.ECOLI.connected.nodes, function(x) length(x))
# dfconnections[2,1]
# dfconnections[,1]

# HC.ECOLI.mean.degrees<- HC.ECOLI.sum.degrees/HC.ECOLI.sum.connected.nodes

load("results/edgelistRegulon.min.rda")
HC.ECOLI.edgelists <- lapply(HC.ECOLI.igraphs, function(x) as_edgelist(x))

# a <- lapply(HC.ECOLI.edgelists, function(z) z %in% edgelistRegulon.min)
# b <- lapply(HC.ECOLI.edgelists, function(z) z %in% edgelistRegulon.min[,2:1])
# a$Ecv4B6.ext_hc1_0_50i


edgelistRegulon.min
# HERE ARE EDGECOMPARISONS GENERATED
# HC.ECOLI.edgecomparisons <-lapply(HC.ECOLI.edgelists, function(z)apply(edgelistRegulon.min,MARGIN = 1, function(y) apply(z, MARGIN = 1, function(x) all(rev(x) == y)||all(x == y))))
# assign(paste0("Ecv4B6.ext_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), HC.ECOLI.edgecomparisons)
# save(list = paste0("Ecv4B6.ext_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)]), file = paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.ext_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda"))
# HC.ECOLI.edgecomparisons <- Ecv4B6.ext_HC.ECOLI.edgecomparisons_5450_10000
HC.ECOLI.edgecomparisons <- get(load(file = paste0("results/Ecv4B6.ext_HC.ECOLI.edgecomparisons_",nrs1[1],"_",nrs2[length(nrs2)],".rda")))
HC.ECOLI.amount.edges <- sapply(HC.ECOLI.edgecomparisons,sum)


################################################################################
# BN load and order
################################################################################
nedgesbns <-lapply(HC.ECOLI.bn.igraphs,E)
nedgesbns <- sapply(nedgesbns,length)
nnodesbns <- length(V(HC.ECOLI.bn.igraphs[[1]]))
# numbersBN <- c(18,26,50,86) # old
numbersBN <- c(5,10,15,20,25,30,35)
numbersBN <- c(6,7,8,9,11,12,13,14,16)
whichsizesBN <- nedgesbns[numbersBN]

bnlist <- HC.ECOLI.bn.igraphs[numbersBN]
commu_betsbn <- list()

#################################################################
# Create random erdös-Renyi graph
#################################################################
# edgesRenyi <- c(numberofedgesBN,part2)
renyigraphs <- lapply(nedgesbns, sample_gnm, n = nnodesbns)
nedgesERs <-lapply(renyigraphs, E)
nedgesERs <- sapply(nedgesERs,length)
numbersER <- c(5,10,15,20,25,30,35)
whichsizesER <- nedgesERs[numbersER]
renyilist <- renyigraphs[numbersER]

# for (i in 1:length(renyilist)){
# assign(paste0("commu_renyi_unw_",whichsizesER[i],"_ECOLI"),cluster_edge_betweenness(as.undirected(renyilist[[i]]),weights =NA))
# save(list = paste0("commu_renyi_unw_",whichsizesER[[i]],"_ECOLI"),
#      file = paste0("results/communities_ER/commu_renyi_unw_",whichsizesER[[i]],"_ECOLI.rda"))
# rm(list = paste0("results/communities_ER/commu_renyi_unw_",whichsizesER[[i]],"_ECOLI.rda"))
# }

ER_communities_genes_list <- list.files(paste0("results/communities_ER"), full.names = T)
ER_communities_genes_names <- list.files(paste0("results/communities_ER"))
ER_communities_genes_names <- gsub(".rda", "", ER_communities_genes_names)

ER_communities_genes <- lapply(ER_communities_genes_list,function(x)get(load(x)))
names(ER_communities_genes)<- ER_communities_genes_names

ER_dends<- lapply(ER_communities_genes, as.dendrogram)
##############################################################
# Unweighted 
##############################################################
# for (i in 1:length(bnlist)){
# assign(paste0("commu_BN_unw_",whichsizesBN[[i]],"_ECOLI"),cluster_edge_betweenness(as.undirected(bnlist[[i]]),weights =NA))
# save(list = paste0("commu_BN_unw_",whichsizesBN[[i]],"_ECOLI"),
#      file = paste0("results/communities/commu_BN_unw_",whichsizesBN[[i]],"_ECOLI.rda"))
# rm(list = paste0("results/communities/commu_BN_unw_",whichsizesBN[[i]],"_ECOLI.rda"))
# }
############################################################
hc_random_list <- list.files(paste0("data/random_hciterations/perm",permused), full.names = T)
hc_random_names <- list.files(paste0("data/random_hciterations/perm",permused))
hc_random_names <- gsub(".rda", "", hc_random_names)

hc_random_networks <- lapply(hc_random_list, function(x)get(load(x)))
names(hc_random_networks) <- hc_random_names

HC.random.bn.igraphs <- lapply(hc_random_networks, function(x) as.undirected(igraph.from.graphNEL(as.graphNEL(x))))

nedgesRBN <-lapply(HC.random.bn.igraphs, E)
nedgesRBN <- sapply(nedgesRBN,length)
HC_random_networks <-HC.random.bn.igraphs[order(nedgesRBN)]
nedgesRBN <- nedgesRBN[order(nedgesRBN)]
numbersRBN <- c(13,28,42,57,72,87,102)

whichsizesRBN <- nedgesRBN[numbersRBN]
RBNlist <- HC_random_networks[numbersRBN]

sum((degree(RBNlist$random_n466_d1683_hc1_600_650i))==0)
sum((degree(RBNlist$random_n466_d1683_hc1_1800_1850i))==0)
degree.distribution(RBNlist$random_n466_d1683_hc1_1800_1850i)


# for (i in 1:length(RBNlist)){
#   assign(paste0("commu_RBN_unw_",whichsizesRBN[i],"_ECOLI"),cluster_edge_betweenness(as.undirected(RBNlist[[i]]),weights =NA))
#   save(list = paste0("commu_RBN_unw_",whichsizesRBN[[i]],"_ECOLI"),
#        file = paste0("results/communities_RBN/commu_RBN_unw_",whichsizesRBN[[i]],"_ECOLI.rda"))
#   rm(list = paste0("results/communities_RBN/commu_RBN_unw_",whichsizesRBN[[i]],"_ECOLI.rda"))
# }
# 

hc_communities_RBN_list <- lapply(whichsizesRBN, function(x)paste0("results/communities_RBN/commu_RBN_unw_",x,"_ECOLI.rda"))
hc_communities_RBN_names <- sapply(whichsizesRBN, function(x) paste0("commu_RBN_unw_",x,"_ECOLI"))


hc_communities_RBN <- lapply(hc_communities_RBN_list,function(x)get(load(x)))
names(hc_communities_RBN)<- hc_communities_RBN_names

RBN_dends<- lapply(hc_communities_RBN, as.dendrogram)
#############################################################
# p log p
#############################################################
hc_communities_genes_list <- sapply(whichsizesBN, function(x)paste0("results/communities/commu_BN_unw_",x,"_ECOLI.rda"))
hc_communities_genes_names <- sapply(whichsizesBN, function(x) paste0("commu_BN_unw_",x,"_ECOLI"))

SizestoGrep <- paste0("_",nrs1,"_",nrs2,"i")


hc_communities_genes <- lapply(hc_communities_genes_list,function(x)get(load(x)))
names(hc_communities_genes)<- hc_communities_genes_names


#############################################################################
# p log p dendograms area weighted
############################################################################

bn_dends <- lapply(hc_communities_genes, as.dendrogram)
# cut_at(hc_communities_genes[[3]],100)
# 
# commuobject <- hc_communities_genes[[3]]
# numb.commu <- 100
commu.plogp <- function(commuobject, numb.commu){
  # y <- ycoords
   cno <- cut_at(commuobject, no = numb.commu)
   cnoarreas <- c()
   
   for(i in 1:numb.commu){
    commuarrea <- length(which(cno==i))
   cnoarreas[i] <- commuarrea
   }
   totarea <- length(cno)
  # 
  logn <- log2(numb.commu)
  probs <- cnoarreas/totarea
  plogps <- probs*(log2(probs))
  
  plogp <- -sum(plogps)
  entr <- plogp/logn
  return(list(plogp,entr))
}
####
# test
####
commu.plogp(commuobject = commuobject,numb.commu = 10)

##################################################
# apply plogp function to community objects. 
##################################################
whichsizesBNchar <- as.character(whichsizesBN[1:4])
whichsizesBNchar <- as.character(whichsizesBN)
dim(whichsizesBNchar) <- (c(1,length(whichsizesBNchar))) 
dfbnnames <- apply(X = whichsizesBNchar, MARGIN = 2,FUN = function(x) paste0("BN",x))
ncom <- nnodesbns

dfbn <- array(data = NA, dim = c(ncom-1,length(dfbnnames),2), dimnames = list(as.character(2:ncom),dfbnnames,c("plogp","entropy"))) 
for(i in 1:length(dfbnnames)){
  output<- apply(X = matrix(2:ncom,nrow = 1, ncol = ncom-1) ,
                 MARGIN = 2, FUN = commu.plogp, 
                 commuobject = hc_communities_genes[[i]])
  dfbn[,i,1] <- sapply(output,function(x){x[[1]]})
  dfbn[,i,2] <- sapply(output,function(x){x[[2]]})
}

whichsizesERchar <- as.character(whichsizesER)
dim(whichsizesERchar) <- (c(1,length(whichsizesERchar))) 
dfERnames <- apply(X = whichsizesERchar, MARGIN = 2,FUN = function(x) paste0("ER",x))
ncom <- nnodesbns

dfER <- array(data = NA, dim = c(ncom-1,length(dfERnames),2), dimnames = list(as.character(2:ncom),dfERnames,c("plogp","entropy"))) 
for(i in 1:length(dfERnames)){
  output<- apply(X = matrix(2:ncom,nrow = 1, ncol = ncom-1) ,
                 MARGIN = 2, FUN = commu.plogp, 
                 commuobject = ER_communities_genes[[i]])
  dfER[,i,1] <- sapply(output,function(x){x[[1]]})
  dfER[,i,2] <- sapply(output,function(x){x[[2]]})
}

whichsizesRBNchar <- as.character(whichsizesRBN)
dim(whichsizesRBNchar) <- (c(1,length(whichsizesRBNchar))) 
dfRBNnames <- apply(X = whichsizesRBNchar, MARGIN = 2,FUN = function(x) paste0("RBN",x))
ncom <- nnodesbns

dfRBN <- array(data = NA, dim = c(ncom-1,length(dfRBNnames),2), dimnames = list(as.character(2:ncom),dfRBNnames,c("plogp","entropy"))) 
for(i in 1:length(dfRBNnames)){
  output<- apply(X = matrix(2:ncom,nrow = 1, ncol = ncom-1) ,
                 MARGIN = 2, FUN = commu.plogp, 
                 commuobject = hc_communities_RBN[[i]])
  dfRBN[,i,1] <- sapply(output,function(x){x[[1]]})
  dfRBN[,i,2] <- sapply(output,function(x){x[[2]]})
}


whichsizesPNchar <- as.character(whichsizesGL[1:4])
dim(whichsizesPNchar) <- (c(1,length(whichsizesPNchar))) 
dfpnnames <- apply(X = whichsizesPNchar, MARGIN = 2,FUN = function(x) paste0("PN",x))
ncom <- 648

dfpn <- array(data = NA, dim = c(ncom-1,length(dfpnnames),2), dimnames = list(as.character(2:ncom),dfpnnames,c("plogp","entropy"))) 
for(i in 1:length(dfpnnames)){
  output<- apply(X = matrix(2:ncom,nrow = 1, ncol = ncom-1) ,MARGIN = 2, FUN = commu.plogp.aw, commuobject = commu_betsgl[[i]], ycoords = lattitudes)
  dfpn[,i,1] <- sapply(output,function(x){x[[1]]})
  dfpn[,i,2] <- sapply(output,function(x){x[[2]]})
}




# plogp plot 
bluebn<- colorRampPalette(c("light blue","navy"), alpha = TRUE)(7)
blackcn <- colorRampPalette(c("grey","black"), alpha = TRUE)(5)


plot(log2(x=2:ncom),y = dfbn[,1,"plogp"], col = bluebn[[1]], 
     xlab = "log2(number of communities)", ylab = "I = - sum pi·log2(pi)", 
     xlim = c(0,11), ylim = c(0,11),
     main = "average Information gain communities", 
     xaxt= "n") 
axis(1,seq(1,12,1),round(2^seq(1,12,1)))
#points(log2(x=2:ncom),y = dfbn[,1,"plogp"],col = bluebn[[1]]) 
#points(log2(x=2:ncom),y = dfcn[,2,"plogp"], ylim = c(-3,0),col = blackcn[[2]])   
sapply(2:7, function(i,j)points(log2(x=2:ncom),
                                    y = dfbn[,i,"plogp"], 
                                    ylim = c(-3,0),col = bluebn[[i]]))
# points(log2(x=2:ncom),y = dfbn[,3,"plogp"], ylim = c(-3,0),col = bluebn[[3]])
# points(log2(x=2:ncom),y = dfbn[,4,"plogp"], ylim = c(-3,0),col = bluebn[[4]]) 
# 
# points(log2(x=2:ncom),y = dfcn[,3,"plogp"], ylim = c(-3,0),col = blackcn[[3]])  
# points(log2(x=2:ncom),y = dfcn[,4,"plogp"], ylim = c(-3,0),col = blackcn[[4]])
# points(log2(x=2:ncom),y = dfcn[,5,"plogp"], ylim = c(-3,0),col = blackcn[[5]])
greenER<- colorRampPalette(c("light green","dark green"), alpha = TRUE)(7)
sapply(1:7, function(i,j)points(log2(x=2:ncom),
                                y = dfER[,i,"plogp"], 
                                ylim = c(-3,0),col = greenER[[i]]))

redBNR<- colorRampPalette(c("pink","dark red"), alpha = TRUE)(7)
sapply(1:7, function(i,j)points(log2(x=2:ncom),
                                y = dfRBN[,i,"plogp"], 
                                ylim = c(-3,0),col = redBNR[[i]]))


lines(log2(x=1:ncom),log2(x=1:ncom),lty = 2)
 legend("bottomright",legend = dfbnnames,fill = bluebn)
legend("bottomright",legend = c(dfbnnames,dfERnames,dfRBNnames),fill = c(bluebn,greenER,redBNR), cex = 0.5)
dev.off()


plot(x, y, pch = 24, cex=2, col="blue", bg="red", lwd=2)

##################################################################
# Entropy BNs Ecoli
##################################################################
bluebn<- colorRampPalette(c("light blue","navy"), alpha = TRUE)(7)
plot(log2(x=2:ncom),y = dfbn[,1,"plogp"], col = bluebn[[1]], 
     xlab = "log2(number of communities)", ylab = "I = - sum pi·log2(pi)", 
     xlim = c(0,11), ylim = c(0,11),
     main = "average Information gain communities", 
     xaxt= "n") 
axis(1,seq(1,12,1),round(2^seq(1,12,1)))
#points(log2(x=2:ncom),y = dfbn[,1,"plogp"],col = bluebn[[1]]) 
#points(log2(x=2:ncom),y = dfcn[,2,"plogp"], ylim = c(-3,0),col = blackcn[[2]])   
sapply(2:7, function(i,j)points(log2(x=2:ncom),
                                y = dfbn[,i,"plogp"], 
                                ylim = c(-3,0),col = bluebn[[i]]))

lines(log2(x=1:ncom),log2(x=1:ncom),lty = 2)
legend("bottomright",legend = dfbnnames,fill = bluebn)
dev.off()
####################################################################
# Erdos Renyi 
####################################################################
plot(log2(x=2:ncom),y = dfER[,1,"plogp"], col = greenER[[1]], 
     xlab = "log2(number of communities)", ylab = "I = - sum pi·log2(pi)", 
     xlim = c(0,11), ylim = c(0,11),
     main = "average Information gain communities", 
     xaxt= "n") 
axis(1,seq(1,12,1),round(2^seq(1,12,1)))
#points(log2(x=2:ncom),y = dfbn[,1,"plogp"],col = bluebn[[1]]) 
#points(log2(x=2:ncom),y = dfcn[,2,"plogp"], ylim = c(-3,0),col = blackcn[[2]])   
sapply(2:7, function(i,j)points(log2(x=2:ncom),
                                y = dfER[,i,"plogp"], 
                                ylim = c(-3,0),col = greenER[[i]]))

lines(log2(x=1:ncom),log2(x=1:ncom),lty = 2)
legend("bottomright",legend = dfERnames,fill = greenER)
dev.off()

##################################################################
# Entropy RBNs random data
##################################################################
redBNR<- colorRampPalette(c("pink","dark red"), alpha = TRUE)(7)
plot(log2(x=2:ncom),y = dfRBN[,1,"plogp"], col = redBNR[[1]], 
     xlab = "log2(number of communities)", ylab = "I = - sum pi·log2(pi)", 
     xlim = c(0,11), ylim = c(0,11),
     main = "average Information gain communities", 
     xaxt= "n") 
axis(1,seq(1,12,1),round(2^seq(1,12,1)))
sapply(2:7, function(i,j)points(log2(x=2:ncom),
                                y = dfRBN[,i,"plogp"], 
                                ylim = c(-3,0),col = redBNR[[i]]))


lines(log2(x=1:ncom),log2(x=1:ncom),lty = 2)

legend("bottomright",legend = dfRBNnames,fill = redBNR, cex = 0.75)
dev.off()


#########################################################################################
x <- hc_communities_genes[[3]]
plot(x,y = HC.ECOLI.bn.igraphs[[3]],
  #col = membership(x),
  mark.groups = communities(x)
  #edge.color = c("black", "red")[crossing(x, y) + 1]
)

