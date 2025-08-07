#####################################################################################
# E_coli_genes_data.R: APPLE MACBOOK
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
lf <- list.files("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/genes/", full.names = TRUE)
M3D <- readLines(lf[5])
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

save(dfdataM3D, file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfdataM3D.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfdataM3D.rda")
#####################################################################################
# Part 2: Regulon
# We check which M3D E_coli_genes are in the Ecv4B6 gene list:
# All/to much
#####################################################################################
# Rows Ecv4B6 zijn de genen, columns zijn de exp resultaten /data
Ecv4B6 <- read.csv("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/genes/E_coli_v4_Build_6/avg_E_coli_v4_Build_6_exps466probes4297.tab", sep = "\t", head = TRUE)
# Alleen maar namen
E_coli_genes <- unlist(lapply(strsplit(as.character(Ecv4B6[1][,1]),"[_]"), function(x)x[1]))

save(Ecv4B6, file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/Ecv4B6.rda")
save(E_coli_genes, file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/E_coli_genes.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/E_coli_genes.rda")
# int1 <- names(dfdataM3D) %in%  E_coli_genes
###################################################################################
# We chech which M3D E_coli_genes are in the interaction network list of REGULONDB:
# From these genes we have information 
###################################################################################
tinteractions <- readLines("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/genes/network_tf_gene.txt")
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
save(dfconnections,file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfconnections.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dfconnections.rda")
# We check the unique different sites from the connections
conTO <- unique(apply(dfconnections[2,],MARGIN = 2,FUN= as.character))
conFROM <- unique(apply(dfconnections[1,],MARGIN = 2,FUN= as.character))
conFROM %in% conTO
conTO %in%conFROM
# i.e. they are complementary
int2 <- E_coli_genes %in% conTO
int3 <- E_coli_genes %in% conFROM # no one because of Mayuscula!

# We combine the two datasets
targetgenes <- E_coli_genes[int2]
# Make dataframe of Ecv4B6: Eerste column zijn namen. Geselecteerde rijen zijn int2.
Ecv4B6subset <- Ecv4B6[int2,]
Ecv4B6subset2 <- Ecv4B6subset[,2:ncol(Ecv4B6subset)]
rownames(Ecv4B6subset2) <- targetgenes
dataEcv4B6 <- data.frame(t(Ecv4B6subset2))
save(dataEcv4B6,file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.rda")
scaledEcv4B6<- data.frame(scale(dataEcv4B6))
corEcv4B6 <- cor(scaledEcv4B6)
length(dataEcv4B6)
# Final genelist to learn networks from:
# dfdataECOLI<-  dfdataM3D[targetgenes]

# dfdataECOLI[,3]

###################################################################################
# Names of TFs and their belonging genes in TFSet.txt of regulonDB
###################################################################################
TFSet <- readLines("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/genes/TFSet.txt")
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
lineslistTFs[[177]]
# losersTFs <- which(lengthslinesTFs!=8)
# dfTFs <- data.frame(lineslistTFs)
# in de derde rij van de eerste colum ( heeft er maar één staat de gene name)
TFgenenames <- sapply(lineslistTFs, FUN = names)
save(TFgenenames,file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
# in de tweede rij van de eerste colum (heeft er maar één) staat de TF name
TFnames <- sapply(lineslistTFs, function(x)x[2,1])
save(TFnames,file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFnames.rda")
load(file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFnames.rda")


eqgenes <- apply(dfconnections[1,],MARGIN = 2, FUN = function(x)which(x==TFnames))
startedge <- TFgenenames[eqgenes]
endedge <- apply(dfconnections[2,],MARGIN = 2,FUN = function(x)x)

edgelistRegulon <- matrix(c(startedge,endedge),nrow = length(startedge),ncol=2)

save(edgelistRegulon,file = "/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.rda")
load("/Users/lisettegraafland/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.rda")
###############################################################################################
# General numbers data.
###############################################################################################
# Amount of TFs 
length(TFnames)
length(TFgenenames)
# regulatory interactions
nrow(edgelistRegulon)

all
unique.edgelist <-unique.array(edgelistRegulon,MARGIN = 1)
loops <-apply(unique.edgelist,MARGIN =1,function(x)x[1]==x[2])
unique.edgelist.wl <- unique.edgelist[-loops,]
unique.edgelist.wl
test <-unique.edgelist[-loops,][444,]
test[1]==test[2]


length(unique(dfconnections))