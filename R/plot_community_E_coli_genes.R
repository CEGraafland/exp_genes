###########################################################
# Topology evaluation E.coli genes
###########################################################
setwd("~/data/Untitled/Trabajo/R_practice/exp_genes/")
# load Regulon and M3D data. 
rm(list = ls())
library(bnlearn)
library(igraph)
load("results/TFgenenames.rda")
load("results/edgelistRegulon.min.rda")
load("results/dataEcv4B6.ext.rda")
# scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
# corEcv4B6.ext <- cor(scaledEcv4B6.ext)
load("../Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_2850_2900i.rda")
######################################################################
# name networks
######################################################################
g <- Ecv4B6.ext_hc1_2850_2900i
# moralg <- moral(g)
# narcs(moralg)
# without partial_variation attribute
igraphg <- as.directed(igraph.from.graphNEL(as.graphNEL(g)))
# from partial_variation_evaluation_E_coli_genes
# load(file = "results/partvars/PartVarsHCtoPN_genes.rda")
# partvar_hc_graphs <- lapply(PartVarsHCtoPN_genes, graph_from_adjacency_matrix, mode = "undirected", diag = FALSE, weighted = TRUE)
# igraphg <-partvar_hc_graphs$Ecv4B6.ext_hc1_1800_1850i
# igraphg <- partvar_hc_graphs$Ecv4B6.ext_hc1_1800_1850i_PN2155
size.g <-length(E(igraphg))
###########################################################
# lineating graph nodes in Regulon and learned networks. 
###########################################################
nodesg <- names(V(igraphg))
nodesg%in%TFgenenames
sum(nodesg%in%TFgenenames)
TFnodesg <- nodesg[nodesg%in%TFgenenames]
tfg <- igraph::subgraph(igraphg,TFnodesg)
############################################################
# select nodes for sub-reference network regulon 
############################################################
# uxuR, lrp, fur, marA, nac, fucR,cbl,ompr,hcaR,tyrR, malt,chbR, cueR, gadW, exuR, birA simple,nikR, hyfR
# ulaR duidelijk 
# cusR, oxo,
# lexA para imagin
# hyfR and fhlA para imagin.
z <- "hyfR"
y <- "fhlA"

which(edgelistRegulon.min[,2]==z)
edgelistRegulon.min[which(edgelistRegulon.min[,2]==z),]
indexes <- c(which(edgelistRegulon.min[,1]==z),which(edgelistRegulon.min[,2]==z),
             which(edgelistRegulon.min[,1]==y),which(edgelistRegulon.min[,2]==y))
lrps <- edgelistRegulon.min[indexes,]
glrps <- graph_from_edgelist(lrps,directed = TRUE)
gregulonfull<- graph_from_edgelist(edgelistRegulon.min,directed = TRUE)
gregulon <- igraph::subgraph(gregulonfull,names(V(glrps)))
#########################################################
# Make subgraph of nodes that are in learned networks 
#########################################################
vi <- which(names(V(gregulon))%in%names(V(igraphg))==TRUE)
refnet <- igraph::subgraph(gregulon,vi)

V(refnet)[igraph::degree(refnet)==0]$col <- NA
V(refnet)[igraph::degree(refnet)!=0]$col <- "grey"
V(refnet)[igraph::degree(refnet)!=0&names(V(refnet))%in%TFgenenames]$col <- "red"
V(refnet)[igraph::degree(refnet)==0]$shape <- "none"
V(refnet)[igraph::degree(refnet)!=0]$shape <- "circle"

vi.g <- which(names(V(igraphg))%in%names(V(refnet))==TRUE)
g_nodesref <-igraph::subgraph(igraphg,vi.g)

V(igraphg)[vi.g]



V(g_nodesref)[igraph::degree(g_nodesref)==0]$col <- NA
V(g_nodesref)[igraph::degree(g_nodesref)!=0]$col <- "grey"
V(g_nodesref)[igraph::degree(g_nodesref)!=0&names(V(g_nodesref))%in%TFgenenames]$col <- "red"
V(g_nodesref)[igraph::degree(g_nodesref)==0]$shape <- "none"
V(g_nodesref)[igraph::degree(g_nodesref)!=0]$shape <- "circle"
load("~/data/Untitled/Trabajo/R_practice/exp_genes/results/communities/commu_BN_unw_2900_ECOLI.rda")
commuobject <-commu_BN_unw_2900_ECOLI

ncommu <- 256
V(g_nodesref)$membership <-cut_at(commuobject, no =ncommu)[vi.g]
# V(g_nodesref)$membership <- commuobject$membership[vi.g]

all.equal(cut_at(commuobject, no =20)[vi.g],cut_at(commuobject, no =256)[vi.g])

g.e1 <- which(duplicated(rbind(as_edgelist(g_nodesref), as_edgelist(refnet)), fromLast = TRUE))
g.e2 <- which(duplicated(rbind(as_edgelist(g_nodesref), as_edgelist(refnet)[,c(2,1)]), fromLast = TRUE))
E(g_nodesref)$col <- "grey" 
E(g_nodesref)[c(g.e1,g.e2)]$col <- "red" 

permut <- unlist(sapply(names(V(g_nodesref)), function(x)which(names(V(refnet))==x)))
g_nodesrefp <- permute(g_nodesref,permut)


membershiplist <- list()
for(i in 1:length(unique(V(g_nodesrefp)$membership))){
  ids <- V(g_nodesrefp)$membership == unique(V(g_nodesrefp)$membership)[[i]]
  membershiplist[[i]]<-V(g_nodesrefp)[ids]
}
membershiplist

###################################################################
# plot networks with communities
###################################################################
# plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,".pdf")
# plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,"_weights.pdf")
plotname <- paste0("figs/HC_",size.g,"_communities_20_50_256_TFs_",z,"_",y,".pdf")
pdf(plotname,height = 11, width = 10)
par(mfrow = c(2,2),mar = c(0,0,0.8,0) + 0.1,cex.main =2)

lo <- layout_nicely(refnet)
plot.igraph(refnet, layout = lo,
            vertex.color = V(refnet)$col,
            shape = V(refnet)$shape, 
            vertex.size = 20, vertex.label.cex = 1,
            edge.arrow.size = 0.5,
            main = "RegulonDB network")

plot(g_nodesrefp,layout = lo,
     vertex.color = V(g_nodesrefp)$col,
     shape = V(g_nodesrefp)$shape, 
     vertex.size = 20, vertex.label.cex =1,
     mark.groups = membershiplist,
     edge.color = E(g_nodesrefp)$col,
     # edge.label = round(E(g_nodesrefp)$weight,1),
     main = paste0("HC |E|=",size.g," ncom = ",ncommu))

dev.off()
