# https://www.w3schools.com/html/html_div.asp
# https://www.w3schools.com/css/css_grid.asp
# https://www.google.com/search?q=how+to+resize+object+in+html+grid&rlz=1C5CHFA_enUS721US722&oq=how+to+resize+object+in+html+grid&gs_lcrp=EgZjaHJvbWUyBggAEEUYOTIHCAEQIRigATIHCAIQIRigATIHCAMQIRigATIHCAQQIRigATIHCAUQIRiPAtIBCTEwNDU0ajBqN6gCALACAA&sourceid=chrome&ie=UTF-8


#' HTGM4Ddriver
#'
#' @import minimalistGODB
#' @import randomGODB
#' @import HGNChelper
#' @import GoMiner
#' @import HTGM
#' @import HTGM2D
#' @import grDevices
#' @import stats
#' @importFrom gplots heatmap.2
#' @import vprint
#' @import png
#' @import magick
#' @import svglite
#' @import utils
#' @import graphics
#'
#' @description driver to invoke GoMiner and HTGM4D, and compare the results
#'
#' @param dir character string full path name to the directory acting as result repository
#' @param geneList character vector of user-supplied genes of interest
#' @param ontologies character vector of 2 ontologies e.g. c("biological_process","cellular_component")
#' @param GOGOA3 return value of subsetGOGOA() 
#' @param enrichThresh  numerical acceptance threshold for enrichment passed to GoMiner
#' @param countThresh numerical acceptance threshold for gene count passed to GoMiner
#' @param pvalThresh numerical acceptance threshold for pval
#' @param fdrThresh numerical acceptance threshold for fdr
#' @param nrand numeric number of randomizations to compute FDR
#' @param mn integer param passed to trimGOGOA3, min size threshold for a category
#' @param mx integer param passed to trimGOGOA3, max size threshold for a category
#' @param opt integer 0:1 parameter used to select randomization method
#' @param SVG3 Boolean if TRUE invoke combine3SVG()
#' @param browser character string c("Safari","Google Chrome","Firefox","Brave Browser")
#' @param verbose integer vector representing classes
#'
#' @examples
#' \dontrun{
#' # must be run in the R Console, NOT from RStudio Console
#' # because the window for edit() is not rendered properly
#' # in RStudio Console
#' 
#' # GOGOA3.RData is too large to include in the R package
#' # so I need to load it from a file that is not in the package.
#' # Since this is in a file in my own file system, I could not
#' # include this as a regular example in the package.
#' # you can generate it using the package 'minimalistGODB'
#' # or you can retrieve it from https://github.com/barryzee/GO/tree/main/databases
#' load("/Users/barryzeeberg/personal/GODB_RDATA/goa_human/GOGOA3_goa_human.RData")

#' geneList<-cluster52
#' ontologies<-c("biological_process","cellular_component")
#' dir<-tempdir()
#' odir<-HTGM4Ddriver(dir,geneList,ontologies,GOGOA3,enrichThresh=2,
#'  countThresh=5,pvalThresh=0.10,fdrThresh=0.10,nrand=100,mn=2,mx=2000)
#' }
#' 
#' @return returns the path name of the output subdirectory
#' 
#' @export
HTGM4Ddriver<-
  function(dir,geneList,ontologies,GOGOA3,enrichThresh=2,countThresh=5,
        pvalThresh=0.10,fdrThresh=0.10,nrand=100,mn,mx,opt=0,SVG3=FALSE,browser="Safari",verbose=1) {
    
    if(whoRanMe()!="R_Console")
      stop("editor must be run from R Console, NOT from RStudio Console!")
    
    stamp<-gsub(":","_",format(Sys.time(), "%a_%b_%d_%Y_%X"))
    title<-"HTGM4Dresults"
    subd<-sprintf("%s/%s_%s",dir,title,stamp)
    dir.create(subd)
    
    buildSubdirs(subd)

    # first run regular GoMiner as basis for comparison later
    l<-list()
    for(ontology in ontologies)
      l[[ontology]]<-GoMiner4(title=ontology,subd,geneList,GOGOA3,ontology,enrichThresh,
          countThresh,pvalThresh,fdrThresh,nrand,mn,mx,opt,verbose)
    #x_l<-l
    #save(x_l,file="data/x_l.RData")
    
    # next run HTGM2D
    pp<-preprocessDB(geneList,GOGOA3,ontology,mn,mx,thresh=.5,verbose=1)
    vprint(-1,verbose,c("names pp",names(pp)))
    geneList<-pp$sampleList
    GOGOA3<-pp$GOGOA3
    vprint(-1,verbose,"geneListDistHitters after preprocessDB")
    
    htgm4d<-HTGM4D(subd,geneList,ontologies,GOGOA3)
    
    # merge regular GoMiner and HTGM2D results
    mergeGoMinerHTGM2D(subd,htgm4d,l,ontologies,fdrThresh,browser)
    
    ofile<-pngBorder(subd,border="500",bcol="white")
    
    return(subd)
  }

#' whoRanMe
#'
#' @description wrapper for commandArgs()
#'
#' @examples
#' whoRanMe()
#'
#' @return Returns a character string containing the identity of who ran the program in which this is called.
#'
#' @export
whoRanMe<-
  function() {
    w<-commandArgs()[1]
    if(w=="R")
      return("R_Console")
    if(w=="RStudio")
      return("RStudio_Console")
    if(w=="/Library/Frameworks/R.framework/Resources/bin/exec/R")
      return("Terminal")
    return("unknown")
  }

#' buildSubdirs
#'  
#' @description create the directory structure for the output file
#' 
#' @param dir character string path name for the top level output directory
#' 
#' @examples
#' stamp<-gsub(":","_",format(Sys.time(), "%a_%b_%d_%Y_%X"))
#' dir<-sprintf("%s/%s/",tempdir(),stamp)
#' dir.create(dir)
#' print(c("dir: ",dir))
#' buildSubdirs(dir)
#' 
#' @return returns no values, but has side effect of creating some subdirectories
#' 
#' @export
buildSubdirs<-
  function(dir) {
    dir.create(sprintf("%s/%s",dir,"standards"))
    dir.create(sprintf("%s/%s/%s",dir,"standards","png"))
    dir.create(sprintf("%s/%s/%s",dir,"standards","svg"))
    
    dir.create(sprintf("%s/%s",dir,"components"))
    dir.create(sprintf("%s/%s/%s",dir,"components","png"))
    dir.create(sprintf("%s/%s/%s",dir,"components","svg"))
    
    dir.create(sprintf("%s/%s",dir,"composite"))
    dir.create(sprintf("%s/%s/%s",dir,"composite","png"))
    dir.create(sprintf("%s/%s/%s",dir,"composite","svg"))
    dir.create(sprintf("%s/%s/%s/%s",dir,"composite","svg","hyperGenes"))
  }

#' GoMiner4
#' 
#' @description version of GoMiner() to use with HTGM4D
#'
#' @param title character string descriptive title
#' @param dir character string full pathname to the directory acting result repository
#' @param sampleList character list of gene names
#' @param GOGOA3 return value of subsetGOGOA()
#' @param ontology character string c("molecular_function", "cellular_component", "biological_process")
#' @param enrichThresh  numerical acceptance threshold for enrichment
#' @param countThresh numerical acceptance threshold for gene count
#' @param pvalThresh numerical acceptance threshold for pval
#' @param fdrThresh numerical acceptance threshold for fdr
#' @param nrand numeric number of randomizations to compute FDR
#' @param mn integer param passed to trimGOGOA3, min size threshold for a category
#' @param mx integer param passed to trimGOGOA3, max size threshold for a category
#' @param opt integer 0:1 parameter used to select randomization method
#' @param verbose integer vector representing classes 
#'
#' @details
#' see full details in the original GoMiner()
#' this version differs from the original GoMiner
#' in returning "heatmap" now. I should make the
#' original GoMiner, but I am afraid of breaking
#' several programs that invoke the original GoMiner.
#'
#' @examples
#' \dontrun{
#' # GOGOA3.RData is too large to include in the R package
#' # so I need to load it from a file that is not in the package.
#' # Since this is in a file in my own file system, I could not
#' # include this as a regular example in the package.
#' # you can generate it using the package 'minimalistGODB'
#' # or you can retrieve it from https://github.com/barryzee/GO/tree/main/databases
#' load("/Users/barryzeeberg/personal/GODB_RDATA/goa_human/GOGOA3_goa_human.RData")
#' 
#' stamp<-gsub(":","_",format(Sys.time(), "%a_%b_%d_%Y_%X"))
#' dir<-sprintf("%s/%s/",tempdir(),stamp)
#' dir.create(dir)
#' print(c("dir: ",dir))
#' buildSubdirs(dir)
#' 
#' l<-GoMiner4("Cluster52",dir,cluster52,
#'  GOGOA3=GOGOA3,ontology="biological_process",enrichThresh=2,
#'  countThresh=5,pvalThresh=0.10,fdrThresh=0.10,nrand=2,mn=2,mx=200,opt=0,verbose=1)
#'}
#'
#' @return returns a list whose elements are an svg object and a heatmap
#' 
#' @export
GoMiner4<-
  function(title=NULL,dir,sampleList,GOGOA3,ontology,enrichThresh=2,
           countThresh=5,pvalThresh=0.10,fdrThresh=0.10,nrand=100,mn=2,mx=200,opt,verbose=1) {
    
    if(opt<0 | opt>1)
      stop(print(sprintf("Incorrect opt %d, must be 0 or 1",opt)))
    
    if(is.null(title))
     title<-"GoMiner"
    subd<-sprintf("%s/%s",dir,"standards")

    args<-sprintf("%s/args.txt",subd)
    write(sprintf("Output Results Directory: %s",dir),file=args,append=FALSE)
    write(sprintf("Ontology: %s",ontology),file=args,append=TRUE)
    write(sprintf("enrichThresh: %f",enrichThresh),file=args,append=TRUE)
    write(sprintf("countThresh: %f",countThresh),file=args,append=TRUE)
    write(sprintf("pvalThresh: %f",pvalThresh),file=args,append=TRUE)
    write(sprintf("fdrThresh: %f",fdrThresh),file=args,append=TRUE)
    write(sprintf("nrand: %d",nrand),file=args,append=TRUE)
    write(sprintf("mn: %d",mn),file=args,append=TRUE)
    write(sprintf("mx: %d",mx),file=args,append=TRUE)
    write(sprintf("opt: %d",opt),file=args,append=TRUE)
    
    write(sprintf("DATABASE:"),file=args,append=TRUE)
    write(sprintf("%s",GOGOA3$ontologies[[ontology]][1:3,]),file=args,append=TRUE)
    
    write(sprintf("sampleList:"),file=args,append=TRUE)
    write(sprintf("%s",sampleList),file=args,append=TRUE)
    
    metadata<-sprintf("%s/metadata.txt",subd)
    
    write(sprintf("Descriptive Title is %s",title),file=metadata,append=FALSE)
    message(sprintf("Gominer Results Directory is %s",subd))
    write(sprintf("Gominer Results Directory is %s",subd),file=metadata,append=TRUE)
    
    vprint(-1,verbose,"geneListDistHitters before preprocessDB")
    geneListDistHitters(sampleList,GOGOA3,ontology,FALSE)
    pp<-preprocessDB(sampleList,GOGOA3,ontology,mn,mx,thresh=.5,verbose)
    vprint(-1,verbose,c("names pp",names(pp)))
    sampleList<-pp$sampleList
    GOGOA3<-pp$GOGOA3
    vprint(-1,verbose,"geneListDistHitters after preprocessDB")
    geneListDistHitters(sampleList,GOGOA3,ontology,FALSE)
    
    DB<-GOGOA3$ontologies[[ontology]]
    
    tableSample3<-GOtable3(sampleList,DB)
    popList<-GOGOA3$genes[[ontology]]
    tablePop3<-GOtable3(popList,DB)
    
    #x_tableSample3<-tableSample3
    #save(x_tableSample3,file="data/x_tableSample3.RData")
    #x_tablePop3<-tablePop3
    #save(x_tablePop3,file="data/x_tablePop3.RData")
    
    m<-GOenrich3(tableSample3,tablePop3)
    hyper<-GOhypergeometric3(tableSample3,tablePop3)
    sink(sprintf("%s/%s",dir,"sink.txt"),append=TRUE)
    on.exit(sink())
    vprint(-1,verbose,c(title,"GOhypergeometric3 real geneList:"))
    vprint(-1,verbose,hyper[1:10])
    vprint(-1,verbose,c(log10(hyper[1]),log10(hyper[10])))
    sink()
    
    #x_sampleList1<-sampleList
    #save(x_sampleList1,file="data/x_sampleList1.RData")
    
    #x_tablePop31<-tablePop3
    #save(x_tablePop31,file="data/x_tablePop31.RData")
    
    #x_hyper1<-hyper
    #save(x_hyper1,file="data/x_hyper1.RData")
   
    fdr<-FDR(sampleList,tablePop3,hyper,GOGOA3,nrand,ontology,dir,opt)
    #save(fdr,file=sprintf("%s/%s",subd,"fdr.RData"))
    
    #x_m<-m
    #save(x_m,file="data/x_m.RData")
    #x_fdr<-fdr
    #save(x_fdr,file="data/x_fdr.RData")
    thresh<-GOthresh(m,fdr$sampleFDR,
                     enrichThresh=enrichThresh,countThresh=countThresh,pvalThresh=pvalThresh,fdrThresh=fdrThresh)
    
    #x_thresh<-thresh
    #save(x_thresh,file="data/x_thresh.RData")
    
    gce<-merge(tableSample3$gce,thresh,by.x="GO_NAME",by.y="Row.names")
    gce<-gce[order(gce[,"FDR"]),]
    
    heatmap<-GOheatmap(sampleList,DB,thresh,fdrThresh,verbose)
    
    if(is.null(heatmap))
      return(NULL)
    sink(sprintf("%s/%s",subd,"sink.txt"),append=TRUE)
    on.exit(sink())
    vprint(-1,verbose,c("NUMBER OF SIGNIFICANT ONTOLOGY CATEGORIES: ",nrow(heatmap)))
    vprint(-1,verbose,c("NUMBER OF SIGNIFICANT ONTOLOGY GENES: ",ncol(heatmap)))
    sink()
    write(sprintf("NUMBER OF SIGNIFICANT ONTOLOGY CATEGORIES: %d",nrow(heatmap)),file=metadata,append=TRUE)
    write(sprintf("NUMBER OF SIGNIFICANT ONTOLOGY GENES: %d",ncol(heatmap)),file=metadata,append=TRUE)
    if(nrow(heatmap)<2)
      return(NULL)
    
    l<-list()
    l$svg<-renderSVG(subd,heatmap,identifier=ontology,TRUE,verbose=-1)
    l$heatmap<-heatmap
    
    #save(l,file="x_lheatmap.RData")
    
    return(l)
  }

#' renderSVG
#' 
#' @description cluster a GoMiner (but not HTGM2D) heatmap and save it as an SVG file
#' 
#' @param dir character string containing path name of output directory
#' @param heatmap matrix to be clustered
#' @param identifier character string "side" or "below"
#' @param doRow Boolean if TRUE cluster row
#' @param verbose input param for vprint()
#' 
#' @examples
#' \donttest{
#' # takes too long to run in CRAN check
#' stamp<-gsub(":","_",format(Sys.time(), "%a_%b_%d_%Y_%X"))
#' dir<-sprintf("%s/%s/",tempdir(),stamp)
#' dir.create(dir)
#' print(c("dir: ",dir))
#' buildSubdirs(dir)
#' 
#' m<-matrix(data=1:16,nrow=4,ncol=4)
#' rownames(m)<-c("a","b","c","d")
#' colnames(m)<-c("a","b","c","d")
#' svg<-renderSVG(sprintf("%s/%s/",dir,"standards"),m,"example",verbose=-1)
#' }
#' 
#' @return returns a list containing the SVG file and the SVG
#' also has side effect of saving the svg file
#' 
#' @export 
renderSVG<-
  function(dir,heatmap,identifier,doRow=TRUE,verbose) {
    svgWidth<-2*(4.75 + ncol(heatmap)*.0792)*30/20.75
    vprint(-1,verbose,c("SVG WIDTH: ",svgWidth))
    svgHeight<-2*(1.25 + nrow(heatmap)*.0403)*20/12.00
    vprint(-1,verbose,c("SVG HEIGHT: ",svgHeight))
    
    file<-sprintf("%s/%s/GoMiner_%d_%d.svg",dir,"svg",nrow(heatmap),ncol(heatmap))
    message(sprintf("SVG Heatmap is stored as file://%s",file))
    
    cexRow<-(0.2 + 1/log10(nrow(heatmap)))*2
    cexCol<-(0.2 + 1/log10(ncol(heatmap)))*2
    svglite(filename=file,width=svgWidth,height=svgHeight)
    if(doRow==TRUE)
      hm<-heatmap.2(heatmap,col = heat.colors(n=100,rev=FALSE),trace="none",
        lhei=c(1,15),lwid=c(1,15),key=FALSE,margins = c(8, 50),cexRow=cexRow,cexCol=cexCol)
    else
      hm<-heatmap.2(heatmap,Rowv=FALSE,Colv=TRUE,dendrogram = "column",
        col = heat.colors(n=100,rev=FALSE),trace="none",lhei=c(.1,4),lwid=c(.1,4),
        key=FALSE,margins = c(8, 50),cexRow=cexRow,cexCol=cexCol)
    dev.off()
    
    #pfile<-sprintf("%s/GoMiner_%d_%d.png",dir,nrow(heatmap),ncol(heatmap))
    #pfile<-sprintf("%s/%s.png",dir,identifier)
    pfile<-sprintf("%s/%s/%s.png",dir,"png",identifier)
    message(sprintf("PNG Heatmap is stored as file://%s",pfile))
    
    if(doRow==TRUE)
      ph<-pngHeat(pfile,heatmap,labs=TRUE,Rowv=TRUE,Colv=TRUE)
    else
      ph<-pngHeat(pfile,heatmap,labs=TRUE,Rowv=FALSE,Colv=TRUE)
    
    l<-list()
    l$file<-file
    l$svg<-readLines(file)
    
    return(l)
  }

#' pngHeat
#' 
#' @description generate .png heatmap using parameters carefully computed by pngDims()
#' 
#' @param filename character string path name for .png output file
#' @param mat numerical matrix input for heatmap.2()
#' @param labs Boolean if TRUE display row and col labels
#' @param Rowv parameter for heatmap.2()
#' @param Colv parameter for heatmap.2()
#' @param res numeric screen resolution
#' @param border Boolean if TRUE add red border to periphery of png
#' @param verbose integer param passed to vprint()
#' 
#' @examples
#' \donttest{
#' # takes too long to run in CRAN check
#' stamp<-gsub(":","_",format(Sys.time(), "%a_%b_%d_%Y_%X"))
#' dir<-sprintf("%s/%s/",tempdir(),stamp)
#' dir.create(dir)
#' print(c("dir: ",dir))
#' buildSubdirs(dir)
#' 
#' m<-matrix(1:28,nrow=4,ncol=7)
#' pngHeat(filename=sprintf("%s/%s/%s",dir,"standards","xpng.png"),mat=m)
#' }
#' 
#' @return returns the path name for the output heatmap .png file
#' 
#' @export
pngHeat<-
  function(filename,mat,labs=FALSE,Rowv=TRUE,Colv=TRUE,res=300,border=FALSE,verbose=4) {
    l<-pngDims(mat)
    
    png(filename,width = l$width, height = l$height, units = "in", res = res)
    
    if(labs==FALSE) {
      labRow<-NA
      labCol<-NA
    }
    else {
      labRow<-rownames(mat)
      labCol<-colnames(mat)
    }
    
    phm<-heatmap.2(mat,cexRow=l$cex,cexCol=l$cex,
                   col = heat.colors(n=100,rev=FALSE),
                   trace="none",margins = l$margins,
                   lhei=l$lhei,lwid=l$lwid,key=FALSE,
                   Rowv=Rowv,Colv=Colv,
                   labRow=labRow,labCol=labCol,
                   dendrogram = 'column')                                                                         			
    dev.off()
    
    img <- image_read(filename) # read png as a magick object
    info <- image_info(img)
    
    width_in <- info$width / res
    height_in <- info$height / res
    # should match height and width as given in pngDims()
    vprint(4,verbose,c("BEFORE TRIMMING: ",height_in,width_in))
    
    trimmed<-image_trim(img)
    info <- image_info(trimmed)
    
    width_in <- info$width / res
    height_in <- info$height / res
    # should match height and width as given in pngDims()
    vprint(4,verbose,c("AFTER TRIMMING: ",height_in,width_in))
    
    img_trans <- image_transparent(trimmed, "white")
    
    # if you are paranoid about what is part of the png and
    # versus what is part of the browser background
    #if(border) { 
    # boxed_img <- image_border(img_trans, "red", "10x10")
    #image_write(boxed_img, path = filename, format = "png")
    #}
    
    image_write(img_trans, path = filename, format = "png")
    
    return(filename)
  }

#' pngDims
#' 
#' @description carefully compute the parameters for heatmap.2()
#' @param mat numerical matrix input for heatmap.2()
#' @param margins param passed to heatmap.2()
#' @param cex param passed to heatmap.2()
#' @param inchPerDendro numerical value how many inches to allocate to dendrogram
#' @param inchPerChar empirically determined value for character size, that
#' results in square heatmap elements
#' @param verbose integer param passed to vprint()
#' 
#' @details the goal here is to compute the parameters that result in square,
#' rather than rectangular, heatmap elements
#' 
#' @examples
#' m<-matrix(1:28,nrow=4,ncol=7)
#' pngDims(m)
#' 
#' @return returns a list of parameter values to be used by heatmap.2()
#' 
#' @export
pngDims<-
  function(mat,margins=c(50,50),cex=4,inchPerDendro=0.25,inchPerChar=0.05,verbose=4) {
    # inchPerChar=0.05 was empirically found to generate square heatmap entries
    nrow<-nrow(mat)
    ncol<-ncol(mat)
    
    # scale dims in order to improve readability of axis labels
    fudge_factor<-5
    
    # size of heatmap cell should permit label to be displayed
    inchPerCell<-inchPerChar*cex*fudge_factor
    inchPerHeatmap<-c(nrow,ncol)*inchPerCell
    lhei<-c(inchPerDendro,inchPerHeatmap[1])
    lwid<-c(inchPerDendro,inchPerHeatmap[2])
    
    # margins are in character units
    marginInches<-margins*(inchPerChar*cex)
    
    height<-inchPerDendro + inchPerHeatmap[1] + marginInches[1]
    width<-inchPerDendro + inchPerHeatmap[2] + marginInches[2]
    
    vprint(4,verbose,c("NROW",nrow))
    vprint(4,verbose,c("NCOL",ncol))
    vprint(4,verbose,c("inchPerCell",inchPerCell))
    vprint(4,verbose,c("inchPerHeatmap",inchPerHeatmap))
    vprint(4,verbose,c("lhei",lhei))
    vprint(4,verbose,c("lwid",lwid))
    vprint(4,verbose,c("marginInches",marginInches))
    vprint(4,verbose,c("height",height))
    vprint(4,verbose,c("width",width))
    
    l<-list()
    l$height<-height
    l$width<-width
    l$cex<-cex
    l$lhei<-lhei
    l$lwid<-lwid
    l$margins<-margins
    
    return(l)
  }

#' HTGM4D
#' 
#' @description run 4D version of GoMiner
#' 
#' @param dir character string full path name to the directory acting as result repository
#' @param geneList character vector of user-supplied genes of interest
#' @param ontologies character vector of 2 ontologies e.g. c("biological_process","cellular_component")
#' @param GOGOA3 return value of subsetGOGOA()  
#' 
#' @examples
#' \dontrun{
#' # GOGOA3.RData is too large to include in the R package
#' # so I need to load it from a file that is not in the package.
#' # Since this is in a file in my own file system, I could not
#' # include this as a regular example in the package.
#' # you can generate it using the package 'minimalistGODB'
#' # or you can retrieve it from https://github.com/barryzee/GO/tree/main/databases
#' load("/Users/barryzeeberg/personal/GODB_RDATA/goa_human/GOGOA3_goa_human.RData")
#'
#' stamp<-gsub(":","_",format(Sys.time(), "%a_%b_%d_%Y_%X"))
#' dir<-sprintf("%s/%s/",tempdir(),stamp)
#' dir.create(dir)
#' print(c("dir: ",dir))
#' buildSubdirs(dir)
#'
#' geneList<-cluster52
#' ontologies<-c("biological_process","cellular_component")
#' mat<-HTGM4D(dir,geneList,ontologies,GOGOA3)
#' }
#' 
#' @return returns a list containing the return value of Jaccard() and JaccardHeatMap4()
#' 
#' @export
HTGM4D<-
  function(dir,geneList,ontologies,GOGOA3) {
    m1<-catGenes(geneList,GOGOA3,ontologies[1])
    #x_m1<-m1
    #save(x_m1,file="data/x_m1.RData")
    m2<-catGenes(geneList,GOGOA3,ontologies[2])
    #x_m2<-m2
    #save(x_m2,file="data/x_m2.RData")
    
    mat<-Jaccard(sprintf("%s/%s/%s",dir,"composite","svg"),m1,m2)
    #x_jmat<-mat
    #save(x_jmat,file="data/x_jmat.RData")
    if(nrow(mat)>1)
      jHeatMap<-JaccardHeatMap4(dir,mat)
    l<-list()
    l$jHeatMap<-jHeatMap
    l$mat<-mat
    
    return(l)
  }



#' JaccardHeatMap4
#' 
#' @description use the Jaccard metric to construct HTGM2D heat map
#'
#' @param dir character string containing path name of output directory
#' @param mat return value of Jaccard()
#'
#' @details computes heatmap twice, once with and once without axis labels.
#' for the composite svg, the axis labels generate too much screen clutter.
#' the version with axis labels is used only for quality assurance checking.
#'
#' @examples
#' \donttest{
#' # takes too long to run in CRAN check
#' stamp<-gsub(":","_",format(Sys.time(), "%a_%b_%d_%Y_%X"))
#' dir<-sprintf("%s/%s/",tempdir(),stamp)
#' dir.create(dir)
#' print(c("dir: ",dir))
#' buildSubdirs(dir)
#'
#' jHeatMap<-JaccardHeatMap4(dir,x_jmat)
#' }
#' 
#' @return returns the return value of heatmap.2, and also saves hyperlinked SVG heatmap files to a results directory
#' 
#' @export
JaccardHeatMap4<-
  function(dir,mat) {
    catrs<-unique(mat[,"catr"])
    catcs<-unique(mat[,"catc"])
    back<-max(as.numeric(mat[,"p"]))
    jmat<-matrix(back,nrow=length(catrs),ncol=length(catcs))
    rownames(jmat)<-catrs
    colnames(jmat)<-catcs
    
    for(r in 1:nrow(mat))
      jmat[mat[r,"catr"],mat[r,"catc"]]<-as.numeric(mat[r,"p"])
    
    svgWidth<-(8.0 + 0.5*ncol(mat)) * 0.526
    svgHeight<-(8.0 + 0.5*nrow(mat)) * 0.526
    
    # generate HTGM2D with axes labels for quality assurance    
    filename<-sprintf("%s/%s/%s/%s",dir,"components","svg","HTGM2Dlabels.svg")
    svg(filename,width=svgWidth,height=svgHeight)
    # trick - use row for 'key' to get more space for long category names, but suppress key
    hm<-heatmap.2(jmat, col = heat.colors(n=100,rev=FALSE),trace="none",lmat=rbind( c(0, 3),
                                                                                    c(2,1), c(0,4) ),lhei=c(1,4,15),lwid=c(1,50),key=FALSE,margins = c(1, 30))
    dev.off()
    ff<-hyperlinks(filename,rownames(jmat[hm$rowInd,]),colnames(jmat[,hm$colInd]))
    ffLabs<-sprintf("%s/%s",dirname(ff),"HTGM2DLabelsHyperlinks")
    file.rename(ff,ffLabs)
    
    nrow<-nrow(jmat)
    ncol<-ncol(jmat)
    # generate HTGM2D with axes labels for quality assurance    
    pfilename<-sprintf("%s/%s/%s/%s",dir,"components","png","HTGM2Dlabels.png")
    message(sprintf("PNG Heatmap is stored as file://%s",pfilename))
    ph<-pngHeat(pfilename,jmat,labs=TRUE)
    
    filename<-sprintf("%s/%s/%s/%s",dir,"components","svg","HTGM2D.svg")
    svg(filename,width=svgWidth,height=svgHeight)
    # trick - use row for 'key' to get more space for long category names, but suppress key
    hm<-heatmap.2(jmat, labCol="", labRow="",col = heat.colors(n=100,rev=FALSE),trace="none",lmat=rbind( c(0, 3),
                                                                                                         c(2,1), c(0,4) ),lhei=c(1,4,15),lwid=c(1,50),key=FALSE,margins = c(1, 30))
    dev.off()
    ff<-hyperlinks(filename,rownames(jmat[hm$rowInd,]),colnames(jmat[,hm$colInd]))
    ffh<-sprintf("%s/%s",dirname(ff),"HTGM2DHyperlinks")
    file.rename(ff,ffh)
    
    pfilename<-sprintf("%s/%s/%s/%s",dir,"components","png","HTGM2D.png")
    message(sprintf("PNG Heatmap is stored as file://%s",pfilename))
    ph<-pngHeat(pfilename,jmat,labs=FALSE)
    
    l<-list()
    l$rowNames<-rownames(jmat[hm$rowInd,])
    l$colNames<-colnames(jmat[,hm$colInd])
    
    l$HTGM2Dfile<-ffh
    l$HTGM2Dlabelsfile<-ffLabs
    
    return(l)
  }

#' mergeGoMinerHTGM2D
#'
#' @description match the categories in the results of GoMiner and HTGM2D
#'
#' @param dir character string path name of output directory
#' @param htgm4d return value of HTGM4D()
#' @param l return value of GoMiner4()
#' @param ontologies character vector of 2 ontologies e.g. c("biological_process","cellular_component")
#' @param fdrThresh numeric background value to initialize matrix m
#' @param doRow Boolean param passed to heatmap.2
#' @param SVG3 Boolean if TRUE invoke combine3SVG() 
#' @param browser character string c("Safari","Google Chrome","Firefox","Brave Browser")
#' @param verbose param passed to vprint()
#' 
#' @return returns no values but has side effect of saving some .png and .svg images
#' 
#' @export
mergeGoMinerHTGM2D<-
  function(dir,htgm4d,l,ontologies,fdrThresh,doRow=FALSE,SVG3=FALSE,browser="Safari",verbose=4) {
    
    if(whoRanMe()!="R_Console")
      stop("editor must be run from R Console, NOT from RStudio Console!")
    
    mat<-htgm4d$mat # HTGM2D
    svg<-list()
    col<-c("catr","catc")
    ind<-list()
    ind[[1]]<-rev(htgm4d$jHeatMap$rowNames)
    ind[[2]]<-rev(htgm4d$jHeatMap$colNames)
    
    SVG<-list()
    
    identifier=c("side","below")
    
    for(i in 1:2) {
      hm1<-l[[ontologies[i]]]$heatmap # GoMiner
      cats<-unique(mat[,col[i]])
      
      # first determine categories in common between GoMiner and HTGM2D
      overlap<-intersect(cats,rownames(hm1))
      
      # next determine categories in HTGM2d but missing from GoMiner
      sd1<-setdiff(cats,rownames(hm1))
      
      # construct augmented GoMiner
      cnames<-colnames(hm1)
      m<-matrix(fdrThresh,nrow=length(sd1),ncol=length(cnames))
      colnames(m)<-cnames
      rownames(m)<-sd1
      rbind1<-rbind(hm1[overlap,],m)
      rbind1<-rbind1[ind[[i]],]
      
      # cluster genes but keep categories in same order as in HTGM2D
      
      ll<-renderSVG(sprintf("%s/%s",dir,"components"),rbind1,identifier=identifier[i],doRow=FALSE,verbose=-1)
      SVG[[i]]<-ll$svg
    } # for(i in 1:2)
    
    HTGM2D<-readLines(htgm4d$jHeatMap$HTGM2Dfile)
    HTGM2Dlabels<-readLines(htgm4d$jHeatMap$HTGM2Dlabelsfile)
    
    # next line works fine
    #writeLines(HTGM2D,sprintf("%s/HTGM2D.svg",subd))
    
    GoMinerSide<-SVG[[1]]
    GoMinerBelow<-SVG[[2]]
    
    subd<-sprintf("%s/%s/%s",dir,"components","svg")
    vprint(4,verbose,"SAVING")
    vprint(4,verbose,sprintf("%s/side.svg",subd))
    vprint(4,verbose,sprintf("%s/below.svg",subd))
    writeLines(GoMinerSide,sprintf("%s/side.svg",subd))
    writeLines(GoMinerBelow,sprintf("%s/below.svg",subd))
    
    # save the merged svg's in the correct directory so that
    # the gene hyperlinks will work correctly
    subd<-sprintf("%s/%s/%s",dir,"composite","svg")
    
    svgThree.svg<-combine3SVG(parseSVGline(HTGM2D),GoMinerSide,GoMinerBelow,browser)
    writeLines(svgThree.svg,sprintf("%s/svgThree.svg",subd))
    
    svgThreeLabels.svg<-combine3SVG(parseSVGline(HTGM2Dlabels),GoMinerSide,GoMinerBelow,browser)
    writeLines(svgThreeLabels.svg,sprintf("%s/svgThreeLabels.svg",subd))
  }

#' findSVGtags
#' 
#' @description locate <svg and </svg tags
#' 
#' @param svg svg object
#'
#' @examples
#' findSVGtags(x_svg1)
#' 
#' @return returns a vector containing the line numbers of the tags
#' 
#' @export
findSVGtags<-
  function(svg) {
    svgTag1<-grep("^<svg ",svg)
    svgTag2<-grep("^</svg>",svg)
    
    return(c(svgTag1,svgTag2))
  }

#' setSVGtransparency
#' 
#' @description modify svg code so that background opacity is set to 0
#' 
#' @param svg svg object
#' 
#' @details this prevents the background of one svg from overlaying the content
#' of a second svg in combine3SVG()
#' 
#' @examples
#' svgt<-setSVGtransparency(x_svg1)
#' 
#' @return returns modified version of svg object
#'
#' @export
setSVGtransparency<-
  function(svg) {
    #<rect x="-41.6" y="-51.1" width="499.2" height="613.2" fill="rgb(100%, 100%, 100%)" fill-opacity="0"/>
    lines<-grep("^<rect x=.+fill=\\\"rgb\\(100%, 100%, 100%\\).+fill-opacity=",svg)
    
    for(line in lines) {
      x<-sub("fill-opacity=.+$","fill-opacity=\"0\"/>",svg[line])
      svg[line]<-x
    }
    return(svg)
  }

#' editor
#' 
#' @description iteratively invoke edit() to allow user to adjust relative positions of svg's
#' 
#' @param svg an svg object
#' @param lines integer vector of svg line numbers
#' @param m numerical matrix of parameter values for svg "transform" tag
#' @param browser character string c("Safari","Google Chrome","Firefox","Brave Browser")
#'
#' @examples
#' \dontrun{
#' # must be run in the R Console, NOT from RStudio Console
#' # because the window for edit() is not rendered properly
#' # in RStudio Console
#' 
#' m<-matrix(nrow=2,ncol=4)
#' colnames(m)<-c("x","y","scale","rotate")
#' m[1,]<-c(300,0,.5,0)
#' m[2,]<-c(150,200,.5,90)
#' svg9<-editor(x_svg3,x_lines,m,browser="Safari")
#' }
#' 
#' @return returns an svg object
#' 
#' @export
editor<-
  function(svg,lines,m,browser) {
    
    if(whoRanMe()!="R_Console")
      stop("editor must be run from R Console, NOT from RStudio Console!")
    
    #x_lines<-lines
    #save(x_lines,file="x_lines.RData")
    
    dir<-tempdir()
    tmp.svg<-sprintf("%s/tmp.svg",dir)
    while(TRUE) {
      svg<-fillLines(svg,lines,m)
      writeLines(svg,tmp.svg)
      system(sprintf("open -a %s %s",browser,tmp.svg))
      m0<-m
      m<-edit(m)
      if(all.equal(m0,m)==TRUE)
        break
    }
    return(svg)
  }

#' fillLines
#' 
#' @description insert <g transform line into svg
#' 
#' @param svg an svg object
#' @param lines integer vector of svg line numbers
#' @param m numerical matrix of parameter values for svg "transform" tag
#'
#'
#' @examples
#' m<-matrix(nrow=2,ncol=4)
#' colnames(m)<-c("x","y","scale","rotate")
#' m[1,]<-c(300,0,.5,0)
#' m[2,]<-c(150,200,.5,90)
#' svg9<-fillLines(x_svg3,x_lines,m)
#' 
#' @return returns an svg object
#' 
#' @export
fillLines<-
  function(svg,lines,m) {
    for(i in 1:length(lines))
      svg[lines[i]]<-sprintf("<g transform=\"translate(%f, %f) scale(%f, %f) rotate(%f)\">",m[i,"x"],m[i,"y"],m[i,"scale"],m[i,"scale"],m[i,"rotate"])
    
    return(svg)
  }

#' combine3SVG
#' 
#' @description combine 3 svg objects into a single svg object
#'
#' @param svg1 an svg object, presumably the result of HTGM2D()
#' @param svg2 an svg object, presumably the result of GoMiner()
#' @param svg3 an svg object, presumably the result of GoMiner()
#' @param browser character string c("Safari","Google Chrome","Firefox","Brave Browser")
#' 
#' @details sort of works, but rendering of axis labels
#' are distorted for the "below" GoMiner heatmap
#' 
#' @examples
#' \dontrun{
#' # must be run in the R Console, NOT from RStudio Console
#' # because the window for edit() is not rendered properly
#' # in RStudio Console
#' 
#' svg9<-combine3SVG(x_svg1,x_svg2,x_svg3)
#' }
#' 
#' @return returns the composite svg object
#' 
#' @export
combine3SVG<-
  function(svg1,svg2,svg3,browser="Safari") {
    
    if(whoRanMe()!="R_Console")
      stop("editor must be run from R Console, NOT from RStudio Console!")
    
    x_svg1<-svg1
    x_svg2<-svg2
    x_svg3<-svg3
    #save(x_svg1,file="data/x_svg1.RData")
    #save(x_svg2,file="data/x_svg2.RData")
    #save(x_svg3,file="data/x_svg3.RData")
    
    
    tag1<-findSVGtags(svg1)
    tag2<-findSVGtags(svg2)
    tag3<-findSVGtags(svg3) 
    
    m<-matrix(nrow=2,ncol=4)
    colnames(m)<-c("x","y","scale","rotate")
    m[1,]<-c(300,0,.5,0)
    m[2,]<-c(150,200,.5,90)
    
    # the transforms are carried out in the order given within <g transform from left to right
    # the rotation is given by rotate(angle xcenter ycenter)
    # as a crude approximation, use xcenter as x component of translate() + 50
    t1<-svg1[1:tag1[1]]
    t3<-svg1[(tag1[1]+1):(tag1[2]-1)]
    
    t5<-sprintf("<g transform=\"translate(%f, %f) scale(%f, %f) rotate(%f %f %f)\">",
                m[1,"x"],m[1,"y"],m[1,"scale"],m[1,"scale"],m[1,"rotate"],m[1,"x"]+50,m[1,"y"]+50)
    t6<-svg2[(tag2[1]+1):(tag2[2]-1)]
    t7<-"</g>"
    
    t8<-sprintf("<g transform=\"translate(%f, %f) scale(%f, %f) rotate(%f %f %f)\">",
                m[2,"x"],m[2,"y"],m[2,"scale"],m[2,"scale"],m[2,"rotate"],m[2,"x"]+50,m[2,"y"]+50)
    
    t9<-svg3[(tag3[1]+1):(tag3[2]-1)]
    t10<-"</g>"
    
    t11<-svg1[tag1[2]:length(svg1)]
    
    svg<-(c(t1,t3,t5,t6,t7,t8,t9,t10,t11))
    svg<-setSVGtransparency(svg)
    
    lines<-grep("^<g transform",svg)
    svg<-editor(svg,lines,m,browser)
    
    return(svg)
  }

#' pngBorder
#' 
#' @description manual adjustment of border in composite png
#' 
#' @param dir character string path name for main output directory
#' @param border character string containing border width
#' @param bcol character string containing border color
#'         
#' @return returns path name of ofile
#' 
#' @export
pngBorder<-
  function(dir,border="500",bcol="white") {
    subd<-sprintf("%s/%s/%s",dir,"components","png")
    HTGM2D.png<-sprintf("%s/HTGM2D.png",subd)
    side.png<-sprintf("%s/side.png",subd)
    below.png<-sprintf("%s/below.png",subd)
    
    while(TRUE) {
      png<-pngDisplay3(HTGM2D.png,side.png,below.png,border=border,bcol=bcol)
      x<-readline(prompt=sprintf("Current border is %s. Enter new border or 'x' to exit: ",border))
      if(is.na(suppressWarnings(as.numeric(x))))
        break
      border<-x
    }
    
    subd<-sprintf("%s/%s/%s",dir,"composite","png")
    ofile<-sprintf("%s/pngDisplay3_%s.png",subd,border)
    message(sprintf("Saving composite png image as: %s",ofile))
    image_write(png,ofile)
    
    return(ofile)
  }

#' parseSVGline
#' 
#' @description scale the width and height parameters of <svg line in svg object
#' 
#' @param svg an svg object
#' 
#' @examples
#' s<-parseSVGline(x_svg1)
#' 
#' @return returns modified svg object
#' 
#' @export
parseSVGline<-
  function(svg) {
    line<-grep("^<svg",svg)
    # https://www.google.com/search?q=r+language+regular+expression+to+match+decimal+number&sca_esv=c210f170c8b6eac1&rlz=1C5CHFA_enUS721US722&biw=1531&bih=665&sxsrf=ANbL-n5jMcfF_xT_F9SqT8F7kUyw36CZ0Q%3A1774532133014&ei=JTbFads_vdDk2g-mo-bxCA&ved=0ahUKEwib5rir172TAxU9KFkFHaaROY4Q4dUDCBE&uact=5&oq=r+language+regular+expression+to+match+decimal+number&gs_lp=Egxnd3Mtd2l6LXNlcnAiNXIgbGFuZ3VhZ2UgcmVndWxhciBleHByZXNzaW9uIHRvIG1hdGNoIGRlY2ltYWwgbnVtYmVyMgoQABhHGNYEGLADMgoQABhHGNYEGLADMgoQABhHGNYEGLADMgoQABhHGNYEGLADMgoQABhHGNYEGLADMgoQABhHGNYEGLADMgoQABhHGNYEGLADMgoQABhHGNYEGLADSJMQUNIBWI8NcAJ4AZABAJgB9gGgAaQCqgEFMS4wLjG4AQPIAQD4AQGYAgSgArECwgIHECMYsAIYJ8ICBRAAGO8FmAMA4gMFEgExIECIBgGQBgiSBwUzLjAuMaAHuQyyBwUxLjAuMbgHqQLCBwUwLjMuMcgHCYAIAQ&sclient=gws-wiz-serp
    x <- regmatches(svg[line], gregexpr("[-+]?\\d*\\.?\\d+", svg[line]))[[1]]
    lx<-length(x)
    parms<-as.numeric(x[(lx-5):lx])
    names(parms)<-c("width","height","viewboxX","viewboxY","viewboxW","viewboxH")
    
    ss<-strsplit(svg[line]," ")[[1]]
    lss<-length(ss)
    s<-sprintf("%s %s %s width='%f' height='%f' viewBox='-50 -50 %f %f' >",ss[1],ss[2],ss[3],
               2364,3044,1516,1611)
    
    return(c(svg[1:(line-1)],s,svg[(line+1):(length(svg))]))
  }

#' pngDisplay3
#'
#' @description use magick package to display arrangement of aligned 3 pngs
#' 
#' @param HTGM2D.png character string path name for HTGM2D .png
#' @param side.png character string path name for side .png
#' @param below.png character string path name for below .png
#' @param border character string border size like "500"
#' @param bcol character string border color like "white"
#'
#' @examples
#' \donttest{
#' # takes too long to run in CRAN check
#' HTGM2D.png <- system.file("extdata/files", "HTGM2D.png", package = "HTGM4D")
#' side.png <- system.file("extdata/files", "side.png", package = "HTGM4D")
#' below.png <- system.file("extdata/files", "below.png", package = "HTGM4D")
#' png<-pngDisplay3(HTGM2D.png,side.png,below.png)
#' }
#' 
#' @return returns the path name of the output file .png
#' 
#' @export
pngDisplay3<-
  function(HTGM2D.png,side.png,below.png,border="500",bcol="white") {
    
    HTGM2D<-image_read(HTGM2D.png)
    side<-image_read(side.png)
    below<-image_read(below.png)
    
    # adding the border aligns the left edges of the HTGM2D and the "below" heatmaps
    bord<-sprintf("%sx0",border)
    img_vector <- c(image_border(HTGM2D, bcol, bord), side)
    side_by_side <- image_append(img_vector)
    
    img_vector<-c(side_by_side,image_rotate(below,90))
    ontop<-image_append(img_vector,stack=TRUE)
    
    devel<-FALSE
    if(devel) { # save some results for use in examples
      file.copy(HTGM2D.png,"/inst/extdata/files/HTGM2D.png")
      file.copy(side.png,"/inst/extdata/files/side.png")
      file.copy(below.png,"/inst/extdata/files/below.png")
    }
    
    dev.new(width=20,height=20)
    plot.new()
    plot(ontop)
    
    # this allows you to open the image in e.g. Safari which does not truncate like quartz does
    
    return(ontop)
  }
