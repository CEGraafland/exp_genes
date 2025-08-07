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
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
corEcv4B6.ext <- cor(scaledEcv4B6.ext)
##############################################################
# load machine learning networks HC, Glasso, HGlasso, SFGlasso
##############################################################
# Hill Climbing
##############################################################
load("../Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_1000_1050i.rda")
load("../Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_3950_4000i.rda")
load("../Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_3200_3250i.rda")
load("../Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_500_550i.rda")
load("../Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_1800_1850i.rda")
load("../Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_2100_2150i.rda")
######################################################################
# glasso
######################################################################
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson/ECV4B6.ext_glasso_3618_rho_0.76.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson/ECV4B6.ext_glasso_3333_rho_0.77.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson/ECV4B6.ext_glasso_2377.5_rho_0.81.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson/ECV4B6.ext_glasso_2176_rho_0.82.rda")
######################################################################
# hglasso
######################################################################
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_l1min002_l3_7/Ecv4B6.ext_hglasso_l1_0.96_l2_0.94_l3_7_3962.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_0.95_l3_7/Ecv4B6.ext_hglasso_l1_0.76_l2_0.95_l3_7_3277.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_l1_l3_10/Ecv4B6.ext_hglasso_l1_0.76_l2_0.76_l3_10_3836.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_0.95_l3_7/Ecv4B6.ext_hglasso_l1_0.84_l2_0.95_l3_7_2102.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_hglasso/l2_l1_l3_10/Ecv4B6.ext_hglasso_l1_0.8_l2_0.8_l3_10_2379.rda")
#####################################################################
#scalefree
#####################################################################
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree/ECV4B6.ext_glasso_sf_3662.5_alpha_0.335_it_1.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree/ECV4B6.ext_glasso_sf_2187.5_alpha_0.35_it_1.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree/ECV4B6.ext_glasso_sf_2607_alpha_0.345_it_1.rda")
load("../Data/Ecoli_glasso/corECV4B6.ext.pearson_scalefree/ECV4B6.ext_glasso_sf_3105_alpha_0.34_it_1.rda")
######################################################################
# name networks
######################################################################
g <- Ecv4B6.ext_hc1_1000_1050i
g <- Ecv4B6.ext_hc1_3200_3250i
g <- Ecv4B6.ext_hc1_500_550i
g <- Ecv4B6.ext_hc1_1800_1850i
moralg <- moral(g)
narcs(moralg)
# without partial_variation attribute
igraphg <- as.undirected(igraph.from.graphNEL(as.graphNEL(moralg)))
# from partial_variation_evaluation_E_coli_genes
load(file = "results/partvars/PartVarsHCtoPN_genes.rda")
partvar_hc_graphs <- lapply(PartVarsHCtoPN_genes, graph_from_adjacency_matrix, mode = "undirected", diag = FALSE, weighted = TRUE)
igraphg <-partvar_hc_graphs$Ecv4B6.ext_hc1_1800_1850i
# igraphg <- partvar_hc_graphs$Ecv4B6.ext_hc1_1800_1850i_PN2155
size.g <-length(E(igraphg))



gl <- ECV4B6.ext_glasso_2377.5_rho_0.81
gl <- ECV4B6.ext_glasso_2176_rho_0.82
gl_setnames  <-function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)}
gl_pmat <- gl_setnames(gl)
# without partial variation attribute
gl_igraph <- graph_from_adjacency_matrix(gl_pmat,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL)
# from partial_variation_evaluation_E_coli_genes
load(file = "results/partvars/glasso_genes_partvarmats.rda")
partvar_glasso_graphs <- lapply(glasso_genes_partvarmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",diag = FALSE, weighted = TRUE))
gl_igraph <-partvar_glasso_graphs$ECV4B6.ext_glasso_2377.5_rho_0.81
size.gl <- length(E(gl_igraph))

# hgl <- Ecv4B6.ext_hglasso_l1_0.96_l2_0.94_l3_7_3962
hgl <- Ecv4B6.ext_hglasso_l1_0.88_l2_0.95_l3_7_2239
hgl <- Ecv4B6.ext_hglasso_l1_0.8_l2_0.8_l3_10_2379
hgl <- Ecv4B6.ext_hglasso_l1_0.82_l2_0.82_l3_10_1999
# hgl <- Ecv4B6.ext_hglasso_l1_0.76_l2_0.76_l3_10_3836
hgl <- Ecv4B6.ext_hglasso_l1_0.84_l2_0.95_l3_7_2102
h.setnames  <-function(x) {y <-x$Theta;colnames(y)<-colnames(corEcv4B6.ext);return(y)}
hgl_pmat <- h.setnames(hgl)
hgl_igraph <- graph_from_adjacency_matrix(hgl_pmat,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL)
# from partial_variation_evaluation_E_coli_genes

l2 <- "l1"
l3 <- 10
hglasso_genes_partvarmats <- get(load(file = paste0("results/partvars/hglasso_genes_partvarmats_l2_",l2,"_l3_",l3,".rda")))
partvar_hglasso_graphs <- lapply(hglasso_genes_partvarmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",diag = FALSE,add.colnames = NULL, weighted = TRUE))
nedgespartvar_hglasso_graphs <- sapply(partvar_hglasso_graphs,function(x)length(E(x)))
# hgl_igraph <- partvar_hglasso_graphs$Ecv4B6.ext_hglasso_l1_0.88_l2_0.95_l3_7_2239
hgl_igraph <- partvar_hglasso_graphs$Ecv4B6.ext_hglasso_l1_0.8_l2_0.8_l3_10_2379
size.hgl <- length(E(hgl_igraph))

sfgl<- ECV4B6.ext_glasso_sf_2187.5_alpha_0.35_it_1
sfgl<- ECV4B6.ext_glasso_sf_2607_alpha_0.345_it_1
sfgl <- ECV4B6.ext_glasso_sf_3105_alpha_0.34_it_1
sf.setnames  <-function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)}
sfgl_pmat <- sf.setnames(sfgl)
sfgl_igraph <- graph_from_adjacency_matrix(sfgl_pmat,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL)
# from partial_variation_evaluation_E_coli_genes
load(file = "results/partvars/glasso_sf_genes_partvarmats.rda")
partvar_glasso_sf_graphs <- lapply(glasso_sf_genes_partvarmats,function(x)graph_from_adjacency_matrix(x,mode = "undirected",diag = FALSE,add.colnames = NULL, weighted = TRUE))
sfgl_igraph <- partvar_glasso_sf_graphs$ECV4B6.ext_glasso_sf_2187.5_alpha_0.35_it_1
size.sfgl <- length(E(sfgl_igraph))
2187 - 1920
3662.5 - size.sfgl
###########################################################
# lineating graph nodes in Regulon and learned networks. 
###########################################################
nodesg <- names(V(igraphg))
nodesg%in%TFgenenames
sum(nodesg%in%TFgenenames)
TFnodesg <- nodesg[nodesg%in%TFgenenames]
tfg <- subgraph(igraphg,TFnodesg)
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

V(refnet)[degree(refnet)==0]$col <- NA
V(refnet)[degree(refnet)!=0]$col <- "grey"
V(refnet)[degree(refnet)!=0&names(V(refnet))%in%TFgenenames]$col <- "red"
V(refnet)[degree(refnet)==0]$shape <- "none"
V(refnet)[degree(refnet)!=0]$shape <- "circle"

vi.g <- which(names(V(igraphg))%in%names(V(refnet))==TRUE)
g_nodesref <-igraph::subgraph(igraphg,vi.g)

V(igraphg)[vi.g]



V(g_nodesref)[degree(g_nodesref)==0]$col <- NA
V(g_nodesref)[degree(g_nodesref)!=0]$col <- "grey"
V(g_nodesref)[degree(g_nodesref)!=0&names(V(g_nodesref))%in%TFgenenames]$col <- "red"
V(g_nodesref)[degree(g_nodesref)==0]$shape <- "none"
V(g_nodesref)[degree(g_nodesref)!=0]$shape <- "circle"
load("~/data/Untitled/Trabajo/R_practice/exp_genes/results/communities/commu_BN_unw_1850_ECOLI.rda")
commuobject <-commu_BN_unw_1850_ECOLI

V(g_nodesref)$membership <-cut_at(commuobject, no =300)[vi.g]
V(g_nodesref)$membership <- commuobject$membership[vi.g]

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

vi.gl <- which(names(V(gl_igraph))%in%names(V(refnet))==TRUE)
gl_nodesref <- igraph::subgraph(gl_igraph, vi.gl)

V(gl_nodesref)[degree(gl_nodesref)==0]$col <- NA
V(gl_nodesref)[degree(gl_nodesref)!=0]$col <- "grey"
V(gl_nodesref)[degree(gl_nodesref)!=0&names(V(gl_nodesref))%in%TFgenenames]$col <- "red"
V(gl_nodesref)[degree(gl_nodesref)==0]$shape <- "none"
V(gl_nodesref)[degree(gl_nodesref)!=0]$shape <- "circle"
gl.e1 <- which(duplicated(rbind(as_edgelist(gl_nodesref), as_edgelist(refnet)), fromLast = TRUE))
gl.e2 <- which(duplicated(rbind(as_edgelist(gl_nodesref), as_edgelist(refnet)[,c(2,1)]), fromLast = TRUE))
gl.e3 <- which(duplicated(rbind(as_edgelist(gl_nodesref), as_edgelist(hgl_nodesref)[,c(2,1)]),fromlast = TRUE))
gl.e4 <- which(duplicated(rbind(as_edgelist(gl_nodesref), as_edgelist(hgl_nodesref)), fromLast = TRUE))
E(gl_nodesref)$col <- "orange" 
E(gl_nodesref)[c(gl.e3,gl.e4)]$col <- "grey" 
E(gl_nodesref)[c(gl.e1,gl.e2)]$col <- "red" 


permutgl <- unlist(sapply(names(V(gl_nodesref)), function(x)which(names(V(refnet))==x)))
gl_nodesrefp <- permute(gl_nodesref,permutgl)



vi.hgl <- which(names(V(hgl_igraph))%in%names(V(refnet))==TRUE)
hgl_nodesref <- igraph::subgraph(hgl_igraph, vi.hgl)

hgl.vv1 <- which(!unique(as.vector(as_edgelist(hgl_nodesref)))%in% unique(as.vector(as_edgelist(gl_nodesref))))
hgl.v1 <- names(V(hgl_nodesref))==unique(as.vector(as_edgelist(hgl_nodesref)))[hgl.vv1]
V(hgl_nodesref)[degree(hgl_nodesref)==0]$col <- NA
V(hgl_nodesref)[degree(hgl_nodesref)!=0]$col <- "grey"
V(hgl_nodesref)[degree(hgl_nodesref)!=0&names(V(hgl_nodesref))%in%TFgenenames]$col <- "red"
V(hgl_nodesref)[degree(hgl_nodesref)==0]$shape <- "none"
V(hgl_nodesref)[degree(hgl_nodesref)!=0]$shape <- "circle"
V(hgl_nodesref)[!hgl.v1]$shape.col <- "black"
V(hgl_nodesref)[hgl.v1]$shape.col <- "blue"
hgl.e1 <- which(duplicated(rbind(as_edgelist(hgl_nodesref), as_edgelist(refnet)), fromLast = TRUE))
hgl.e2 <- which(duplicated(rbind(as_edgelist(hgl_nodesref), as_edgelist(refnet)[,c(2,1)]), fromLast = TRUE))
hgl.e3 <- which(duplicated(rbind(as_edgelist(hgl_nodesref), as_edgelist(gl_nodesref)[,c(2,1)]),fromlast = TRUE))
hgl.e4 <- which(duplicated(rbind(as_edgelist(hgl_nodesref), as_edgelist(gl_nodesref)), fromLast = TRUE))
E(hgl_nodesref)$col <- "blue" 
E(hgl_nodesref)[c(hgl.e3,hgl.e4)]$col <- "grey" 
E(hgl_nodesref)[c(hgl.e1,hgl.e2)]$col <- "red" 


permuthgl <- unlist(sapply(names(V(hgl_nodesref)), function(x)which(names(V(refnet))==x)))
hgl_nodesrefp <- permute(hgl_nodesref,permuthgl)





vi.sfgl <- which(names(V(sfgl_igraph))%in%names(V(refnet))==TRUE)
sfgl_nodesref <- igraph::subgraph(sfgl_igraph, vi.sfgl)

V(sfgl_nodesref)[degree(sfgl_nodesref)==0]$col <- NA
V(sfgl_nodesref)[degree(sfgl_nodesref)!=0]$col <- "grey"
V(sfgl_nodesref)[degree(sfgl_nodesref)!=0&names(V(sfgl_nodesref))%in%TFgenenames]$col <- "red"
V(sfgl_nodesref)[degree(sfgl_nodesref)==0]$shape <- "none"
V(sfgl_nodesref)[degree(sfgl_nodesref)!=0]$shape <- "circle"
sfgl.e1 <- which(duplicated(rbind(as_edgelist(sfgl_nodesref), as_edgelist(refnet)), fromLast = TRUE))
sfgl.e2 <- which(duplicated(rbind(as_edgelist(sfgl_nodesref), as_edgelist(refnet)[,c(2,1)]), fromLast = TRUE))
E(sfgl_nodesref)$col <- "grey" 
E(sfgl_nodesref)[c(sfgl.e1,sfgl.e2)]$col <- "red" 


permutsfgl <- unlist(sapply(names(V(sfgl_nodesref)), function(x)which(names(V(refnet))==x)))
sfgl_nodesrefp <- permute(sfgl_nodesref,permutsfgl)

# vi.tf <- which(names(V(refnet))%in%TFnodesg)
# tfrefnet1 <- subgraph(refnet,vi.tf)
# names(V(tfg))%in%names(V(tfrefnet1))
# names(V(tfg)[!names(V(tfg))%in%names(V(tfrefnet1))])
###################################################################
# plot networks
###################################################################
plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,".pdf")
plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,"_weights.pdf")
plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,"_weights_all.pdf")
pdf(plotname)
#, height = 7, width = 10
par(mfrow = c(2,2),mar = c(0,0,0.8,0) + 0.1)

lo <- layout_nicely(refnet)
plot.igraph(refnet, layout = lo,
            vertex.color = V(refnet)$col,
            shape = V(refnet)$shape, 
            vertex.size = 20, vertex.label.cex = 0.75,
            edge.arrow.size = 0.5,
            main = "RegulonDB network")

plot(g_nodesrefp,layout = lo,
     vertex.color = V(g_nodesrefp)$col,
     shape = V(g_nodesrefp)$shape, 
     vertex.size = 20, vertex.label.cex = 0.75,
     edge.color = E(g_nodesrefp)$col,
     edge.label = round(E(g_nodesrefp)$weight,1),
     main = paste0("HC |E|=",size.g))
plot(gl_nodesrefp,layout = lo,
     vertex.color = V(gl_nodesrefp)$col,shape = V(gl_nodesrefp)$shape,
     vertex.size = 20, 
     vertex.label.cex = 0.75,
     edge.color = E(gl_nodesrefp)$col,
     edge.label = round(E(gl_nodesrefp)$weight,1),
     main = paste0("Glasso |E|=",size.gl))
plot(hgl_nodesrefp,layout = lo,
     vertex.color = V(hgl_nodesrefp)$col,
     shape = V(hgl_nodesrefp)$shape, vertex.frame.color = V(hgl_nodesrefp)$shape.col,
     vertex.size = 20, 
     vertex.label.cex = 0.75,
     edge.color = E(hgl_nodesrefp)$col,
     edge.label = round(E(hgl_nodesrefp)$weight,1),
     main = paste0("HGlasso |E|=",size.hgl))
plot(sfgl_nodesrefp,layout = lo,
     vertex.color = V(sfgl_nodesrefp)$col,
     shape = V(sfgl_nodesrefp)$shape, vertex.size = 20, 
     vertex.label.cex = 0.75,
     edge.color = E(sfgl_nodesrefp)$col,
     edge.label = round(E(sfgl_nodesrefp)$weight,1),
     main = paste0("SFGlasso |E|=",size.sfgl))
dev.off()

###################################################################
# plot networks with communities
###################################################################
# plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,".pdf")
# plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,"_weights.pdf")
# plotname <- paste0("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/figs/networks_TFs_",z,"_",y,"_weights_all.pdf")
# pdf(plotname)
#, height = 7, width = 10
par(mfrow = c(2,2),mar = c(0,0,0.8,0) + 0.1)

lo <- layout_nicely(refnet)
plot.igraph(refnet, layout = lo,
            vertex.color = V(refnet)$col,
            shape = V(refnet)$shape, 
            vertex.size = 20, vertex.label.cex = 0.75,
            edge.arrow.size = 0.5,
            main = "RegulonDB network")





plot(g_nodesrefp,layout = lo,
     vertex.color = V(g_nodesrefp)$col,
     shape = V(g_nodesrefp)$shape, 
     vertex.size = 20, vertex.label.cex = 0.75,
     mark.groups = membershiplist,
     edge.color = E(g_nodesrefp)$col,
     edge.label = round(E(g_nodesrefp)$weight,1),
     main = paste0("HC |E|=",size.g))
plot(gl_nodesrefp,layout = lo,
     vertex.color = V(gl_nodesrefp)$col,shape = V(gl_nodesrefp)$shape,
     vertex.size = 20, 
     vertex.label.cex = 0.75,
     edge.color = E(gl_nodesrefp)$col,
     edge.label = round(E(gl_nodesrefp)$weight,1),
     main = paste0("Glasso |E|=",size.gl))
plot(hgl_nodesrefp,layout = lo,
     vertex.color = V(hgl_nodesrefp)$col,
     shape = V(hgl_nodesrefp)$shape, vertex.frame.color = V(hgl_nodesrefp)$shape.col,
     vertex.size = 20, 
     vertex.label.cex = 0.75,
     edge.color = E(hgl_nodesrefp)$col,
     edge.label = round(E(hgl_nodesrefp)$weight,1),
     main = paste0("HGlasso |E|=",size.hgl))
plot(sfgl_nodesrefp,layout = lo,
     vertex.color = V(sfgl_nodesrefp)$col,
     shape = V(sfgl_nodesrefp)$shape, vertex.size = 20, 
     vertex.label.cex = 0.75,
     edge.color = E(sfgl_nodesrefp)$col,
     edge.label = round(E(sfgl_nodesrefp)$weight,1),
     main = paste0("SFGlasso |E|=",size.sfgl))
dev.off()



