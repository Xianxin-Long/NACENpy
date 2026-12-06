#'@title Construct Node-weighted Network
#'@description Construct node-weighted network and non-weighted network of a protein from its PDB file
#' @param PDBFile a PDB file address name to be read, or the four letter PDB identifier for online file access.
#' @param EnergyThreshold threshold for linking two resides. If the contact energy between two residues less than the threshold, there is a link between them
#' @param WeightType Gives the node-weight type.
#' @param ResidueDis the maximum distance between two residue C_alpha atom
#' @param WeightFile file path to the node-weights file which defined by users when WeightType = "others". Default is NULL.
#' @param exefile file path to DSSP program on your system
#' @param plotflag logical, whether to plot the network. Here just output the network figure where vertex number is less 1000.
#' @return
#' \code{NACEN}  a list containing the network adjacency matrix (AM), node weights (NodeWeights) and residues information (PDBInform)
#' @references
#' Zhang, C.; Kim, S. H. Environment-dependent residue contact energies for proteins. Proc Natl Acad Sci U S A 2000, 97, 2550-2555.
#' Kabsch W & Sander C. Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features.
#' Biopolymers (1983) 22, 2577-2637. doi: 10.1002/bip.360221211.
#' @export
NACENConstructor <- function(PDBFile,EnergyThreshold=0,WeightType=c("SAS","Mass","Hydrophobicity","Polarity","none","others"),WeightFile=NULL,ResidueDis=7,exefile,plotflag=F){
  PDB2 <- bio3d::read.pdb(PDBFile,rm.insert=TRUE, rm.alt=TRUE)#load PDB file
  PDB <- bio3d::trim(PDB2, 'protein')
  #analysis PDB
  ca.inds <- bio3d::atom.select(PDB, "calpha")#select the C_alpha index
  C_alpha <- PDB$atom[ca.inds$atom, ]#get the xyz and b-factor

  #second structure analysis and accessibility wtih DSSP

  suppressWarnings(dsspFile <- bio3d::dssp(PDB,exefile = exefile))

  dsspPDBinform <- matrix(unlist(strsplit(names(dsspFile$sse),split = "_")),ncol = 3,byrow = T)[,1:2]
  PDBDssp <- data.frame(SS=unlist(dsspFile$sse),ACC=unlist(dsspFile$acc),Phi=unlist(dsspFile$phi),PSi=unlist(dsspFile$psi),chain=dsspPDBinform[,2],resno=dsspPDBinform[,1])
  PDBDssp$SS <- as.vector(PDBDssp$SS)
  MissSS <- which(PDBDssp$SS==" ")
  PDBDssp$SS[MissSS] <- as.vector(rep('X',length(MissSS)))#supplement the missing second structure as "X"

  #delete the missing residues according to the DSSP
  chains <- unique(PDBDssp$chain)
  AllMissIndex <- NULL
  MissRes <- NULL
  for (s in 1:length(chains)){
    tempmissRes <- setdiff(C_alpha$resno[which(C_alpha$chain==chains[s])],PDBDssp$resno[which(PDBDssp$chain==chains[s])])
    if (length(tempmissRes)>0){
      MissRes <- rbind(MissRes,data.frame(resno=tempmissRes,chain=rep(chains[s],length(tempmissRes))))
    }
  }

  if (is.null(nrow(MissRes))) {
    Index <- 1:nrow(C_alpha)
  }else if (nrow(MissRes) > 0){
    for (s in 1:nrow(MissRes)){
      tempmissIndex <- which(C_alpha$chain==MissRes$chain[s] & C_alpha$resno==MissRes$resno[s])
      AllMissIndex <- c(AllMissIndex,tempmissIndex)
    }
    Index <- (1:nrow(C_alpha))[-AllMissIndex]
  }

  PDBInform <- data.frame(C_alpha[Index,],PDBDssp,stringsAsFactors = F)


  #build the Residue Distance matrix
  DM <- data.matrix(bio3d::dm(PDB,inds="calpha"))[Index,Index]
  ATOMLable <- which(PDBInform$type !="HETATM") #delete the HETATM
  PDBInform <- PDBInform[ATOMLable,]
  DM<- DM[ATOMLable,ATOMLable]

  Energy <- data.frame(which(DM<ResidueDis,arr.ind = T))

  #load("E:/NACEN/NACEN/EnergyParameters.RData")
  #data(EnergyParameters)


  #according the residue second structure from PDBInform, construct the contact energy data frame
  for (s in 1:nrow(Energy)){
    i <- Energy$row[s]
    j <- Energy$col[s]

    iRes <- PDBInform$resid[i]
    jRes <- PDBInform$resid[j]

    if (PDBInform$SS[i]=="H"){
      if (PDBInform$SS[j]=="H"){
        Energy$CE[s] <- EnergyParameters$AA[which(rownames(EnergyParameters$AA)==iRes),which(colnames(EnergyParameters$AA)==jRes)]
      }else if (PDBInform$SS[j]=="E"){
        Energy$CE[s] <- EnergyParameters$AB[which(rownames(EnergyParameters$AB)==iRes),which(colnames(EnergyParameters$AB)==jRes)]
      }else{
        Energy$CE[s] <- EnergyParameters$AC[which(rownames(EnergyParameters$AC)==iRes),which(colnames(EnergyParameters$AC)==jRes)]
      }
    }else if (PDBInform$SS[i]=="E"){
      if (PDBInform$SS[j]=="H"){
        Energy$CE[s] <- EnergyParameters$AB[which(rownames(EnergyParameters$AB)==jRes),which(colnames(EnergyParameters$AB)==iRes)]
      }else if (PDBInform$SS[j]=="E"){
        Energy$CE[s] <- EnergyParameters$BB[which(rownames(EnergyParameters$BB)==iRes),which(colnames(EnergyParameters$BB)==jRes)]
      }
      else{
        Energy$CE[s] <- EnergyParameters$BC[which(rownames(EnergyParameters$BC)==iRes),which(colnames(EnergyParameters$BC)==jRes)]
      }
    }else{
      if (PDBInform$SS[j]=="H"){
        Energy$CE[s] <- EnergyParameters$AC[which(rownames(EnergyParameters$AC)==jRes),which(colnames(EnergyParameters$AC)==iRes)]
      }else if (PDBInform$SS[j]=="E"){
        Energy$CE[s] <- EnergyParameters$BC[which(rownames(EnergyParameters$BC)==jRes),which(colnames(EnergyParameters$BC)==iRes)]
      }else{
        Energy$CE[s] <- EnergyParameters$CC[which(rownames(EnergyParameters$CC)==iRes),which(colnames(EnergyParameters$CC)==jRes)]
      }
    }
  }

  #according energy, construct the adjacency matrix: AM
  EnergyFilter <- Energy[which(Energy$CE<EnergyThreshold),] #filter the energy between residues
  AM <- matrix(0,nrow=nrow(PDBInform),ncol = nrow(PDBInform))
  for (s in 1:nrow(EnergyFilter)){
    AM[EnergyFilter$row[s],EnergyFilter$col[s]] <- 1 # if the energy between i and j meet the EnergyThreshold, then AMij = 1
  }
  for (i in 1:(nrow(AM)-1)){
    AM[i,i+1] <- 1 #add the backbone
  }
  AM_all <- AM+t(AM) #since DM just calculate the half distance matrix
  NodeName <- paste(PDBInform$chain,PDBInform$resno,PDBInform$resid,sep=":")
  rownames(AM_all) <- NodeName
  colnames(AM_all) <- NodeName

  #construct the NodeWeights
  if (WeightType == "none"){
    NodeWeights <- rep(1,nrow(AM_all))
  }else if (WeightType == "SAS"){
    ResASA <- PDBInform$ACC/bio3d::aa2index(bio3d::aa321(PDBInform$resid),index = 'CHOC760101')#resiude accessible surface area; relative SAS = ACC/RASA
    NodeWeights <- 1-ParametersNormal(ResASA)
  }else if (WeightType == "Mass"){
    NodeWeights <- ParametersNormal(bio3d::aa2index(bio3d::aa321(PDBInform$resid),index='FASG760101')) #Mass from AAindex database
  }else if (WeightType == "Hydrophobicity"){
    NodeWeights <- ParametersNormal(bio3d::aa2index(bio3d::aa321(PDBInform$resid),index='SWER830101'))
  }else if (WeightType == "Polarity"){
    NodeWeights <- ParametersNormal(bio3d::aa2index(bio3d::aa321(PDBInform$resid),index='CHAM820101'))
  }else if (WeightType == "others"){
    NodeWeights <- as.numeric(utils::read.table(WeightFile,sep='\t',header=T)[,1])
  }

  #output the lists, including EM,AM,NodeWeights
  NACEN <- list(AM=AM_all,NodeWeights=NodeWeights,PDBInform=PDBInform)
  if (plotflag==T){
    if (nrow(NACEN$AM) < 1000){
      G<-igraph::graph.adjacency(data.matrix(NACEN$AM), mode="undirected")
      minC <- rep(-Inf, igraph::vcount(G))
      maxC <- rep(Inf, igraph::vcount(G))
      minC[1] <- maxC[1] <- 0
      x <- igraph::layout_with_fr(G, minx=minC, maxx=maxC,miny=minC, maxy=maxC)

      grDevices::pdf(file = paste(getwd(),"/NACENPlot.pdf",sep=''))
      igraph::plot.igraph(G,layout=x, vertex.size=(NACEN$NodeWeights)*200,vertex.label.cex=0.2,vertex.frame.color=NA,
                  vertex.color= "red", rescale=F, xlim=range(x[,1]), ylim=range(x[,2]))
      grDevices::dev.off()
      print("The network figure is saved in your current working directory")
    }else {
      print("The network is too large to plot.")
    }
  }
  return(NACEN)
}


#'@title Node Weights
#'@description Calculate normalized node weights from AAindex database
#' @param PDBresidues a  vector containing protein sequence character, 1-letter format
#' @param WeightType Gives the node-weight type. If WeightType = "other", other should be other entry ID in AAindex database
#' @return
#' \code{NodeWeights} a  vector containing node weights
#' @export
NodeW <- function(PDBresidues,WeightType=c("Mass","Hydrophobicity","Polarity","none","other")){
  if (WeightType == "none"){
    NodeWeights <- rep(1,length(PDBresidues))
  }else if (WeightType == "Mass"){
    NodeWeights <- ParametersNormal(bio3d::aa2index(PDBresidues,index='FASG760101')) #Mass from AAindex database
  }else if (WeightType == "Hydrophobicity"){
    NodeWeights <- ParametersNormal(bio3d::aa2index(PDBresidues,index='SWER830101'))
  }else if (WeightType == "Polarity"){
    NodeWeights <- ParametersNormal(bio3d::aa2index(PDBresidues,index='CHAM820101'))
  }else if (WeightType == "other"){
    NodeWeights <- ParametersNormal(bio3d::aa2index(PDBresidues,index='other'))
  }
  return(NodeWeights)
}

