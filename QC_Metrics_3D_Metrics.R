#QC_Metrics_3D_Metrics.R

#Makes 3D  graphs
library(tidyverse)
library(rgl)
library(webshot2)

#Directories And Global Variables
platform <- "NULL"
base.dir <- "/path/to/united_results/QC_Metrics_3DGraphs"

#For MiSeq250
MiSeq250_cov_met0 <- read_tsv(file.path(base.dir, "NGS_All_MiSeq250-M03242_cov.tsv"))
MiSeq250_cov_met1 <- data.frame(MiSeq250_cov_met0)
MiSeq250_cov_met2 <- na.omit(MiSeq250_cov_met1)

#For MiSeq300
MiSeq300_cov_met0 <- read_tsv(file.path(base.dir, "NGS_All_MiSeq300-M03242_cov.tsv"))
MiSeq300_cov_met1 <- data.frame(MiSeq300_cov_met0)
MiSeq300_cov_met2 <- na.omit(MiSeq300_cov_met1)


##Get 3D graph and Include the Missing Genes

MiSeq3D_Graphs <- function(MiSeqData) {
  

  cov_met_grouped <- MiSeqData %>%
    mutate(
      Missing_Genes = apply(MiSeqData, 1, function(x) length(which(x=="UNK"))),
      color = case_when(Missing_Genes == 0 ~ "Green",
                       Missing_Genes == 1 ~ "Yellow",
                       Missing_Genes == 2 ~ "Orange",
                       Missing_Genes == 3 ~ "Red")
    )
  
  
  ##The NAs don't plot, so we replace the NAs with a dummy number
  cov_met_grouped[is.na(cov_met_grouped)] <- 0
  
  #Set up interleave function to add vertical segments for better visualization between 2 points
  #this interleaves the elements of any two vectors
  interleave <- function(v1, v2) as.vector(rbind(v1, v2))

  
  #Open and set up the 3D graph
  open3d()
  cov_QC_metric_all <- plot3d(
    #Sets up Data points 
    x = cov_met_grouped$fimH.cov,
    y = cov_met_grouped$prn.cov,
    z = cov_met_grouped$ptxA.cov,
    xlab = "", ylab = "", zlab = "",
    type = "s", size = 0.75, lit = FALSE, col = cov_met_grouped$color)
  
  #Sets up Segments and intersections, shows how far down each dot goes
  segments3d(interleave(cov_met_grouped$fimH.cov, cov_met_grouped$fimH.cov), 
             interleave(cov_met_grouped$prn.cov, cov_met_grouped$prn.cov),
             interleave(cov_met_grouped$ptxA.cov, min(cov_met_grouped$ptxA.cov)),
             alpha = 0.4, col = "black") +
  #Set up background colors and axes lengths
    rgl.bbox(color = "gray50", 
             id = "gray50", 
             xlen = 0, ylen = 0, zlen = 0)
  axes3d(edges = c("x--", "y+-", "z--"), ntick = 6, cex = .75)
  rgl.material(color = "black")
  
  #Sets up axes label names
  mtext3d(paste0(platform, ("_fimH cov")), edge = "x--", line = 8)
  mtext3d(paste0(platform, ("_prn.cov")), edge = "y+-", line = 8)
  mtext3d(paste0(platform, ("_ptxA.cov")), edge = "z--", line = 10)
  
  #create legend
  legend3d("bottomleft", legend = paste('Missing', c('0', '1', '2', '3'), 'Genes'),
           pch = 16, col = c("green", "yellow", "orange", "red"), cex=0.55, inset=c(0)) 
  
  title3d(main = "3D plot", line = 1)
  
  #Sets up Graph Title 
  #bgplot3d({
  #  plot.new()
  #  title(main = 'Avg Cov. Between 3 Gene Targets', line = 3)
    
  #})
  
  #use this to display 3D plot
  rglwidget()
  #htmlwidgets::saveWidget(rglwidget(), file = file.path(base.dir,paste0(platform,'_3Dgraph' ,'.png')))
  
  #save 3D plot
  
  #rgl.snapshot(file.path(base.dir, paste0(platform,'_3Dgraph' ,'.png'), fmt = 'png'))
  
  #causes R to crash, try it outside the function
  #rgl.postscript(file.path(base.dir, paste0(platform,'_3Dgraph' ,'.pdf'), fmt = 'pdf'))
  
  #use this to close null device
  #close3d()
  

}

#MiSeq250
platform <- "MiSeq250"
#MiSeq250cov_QC_metric <- MiSeq3D_Graphs(MiSeq250_cov_met1)
#rgl.snapshot(MiSeq250cov_QC_metric, file.path(base.dir, paste0(platform,'_3Dgraph' ,'.png'), fmt = 'png'))
MiSeq3D_Graphs(MiSeq250_cov_met1)
# Add title to the graph
title3d(main = "3D plot", line = 4)
#snapshot3d(file.path(base.dir, paste0(platform,'_3Dgraph' ,'.png')), fmt = 'png', webshot = T)

#Saving problems, need to fix before completing
rgl.snapshot(file.path(base.dir, paste0(platform,'_3Dgraph' ,'.png')), fmt = 'png', top = TRUE)
#rgl.postscript(file.path(base.dir, paste0(platform,'_3Dgraph' ,'.pdf')), fmt = 'pdf')

close3d()

#MiSeq300
platform <- "MiSeq300"
MiSeq3D_Graphs(MiSeq300_cov_met1)
#Saving problems, need to fix before completing
#rgl.snapshot(file.path(base.dir, paste0(platform,'_3Dgraph' ,'.png')), fmt = 'png', top = TRUE)
#rgl.postscript(file.path(base.dir, paste0(platform,'_3Dgraph' ,'.pdf')), fmt = 'pdf')

##Save the image in 3dplot.png ANUSHA
#rgl.snapshot('3dplot.png', fmt = 'png' ,top=TRUE)

close3d()

#Get Session info
session.info <- list(sessionInfo = sessionInfo(), options(), RNGkind = RNGkind(), Sys.info = Sys.info(), Date = date())






###Tutorial
# #get 3D graph
# interleave <- function(v1, v2) as.vector(rbind(v1, v2))
# 
# #Done for Complete Cases of MiSeq250 Cov
# 
# open3d()
# cov_QC_metric <- plot3d(
#   #Sets up Data poins
#   #x = cov_met2$fimH.cov, xlab = "fimH cov",
#   #y = cov_met2$prn.cov, ylab = "prn.cov",
#   #z = cov_met2$ptxA.cov, zlab = "ptxA.cov",
#   x = cov_met2$fimH.cov,
#   y = cov_met2$prn.cov,
#   z = cov_met2$ptxA.cov,
#   xlab = "", ylab = "", zlab = "",
#   type = "s", size = 0.75, lit = FALSE, col = "green")
# #Sets up Graph Title 
# bgplot3d({
#   plot.new()
#   title(main = 'Ave Cov. Between 3 Gene Targets', line = 3)
# })
# #Sets up Segments and intersections, shows how far down each dot goes
# segments3d(interleave(cov_met2$fimH.cov, cov_met2$fimH.cov), 
#            interleave(cov_met2$prn.cov, cov_met2$prn.cov),
#            interleave(cov_met2$ptxA.cov, min(cov_met2$ptxA.cov)),
#            alpha = 0.4, col = "black") +
#   #Set up background colors and axes lengths
#   rgl.bbox(color = "gray50", 
#            id = "gray50", 
#            xlen = 0, ylen = 0, zlen = 0)
# axes3d(edges = c("x--", "y+-", "z--"), ntick = 6, cex = .75)
# rgl.material(color = "black")
# #Sets up axes label names
# mtext3d("fimH cov", edge = "x--", line = 8)
# mtext3d("prn.cov", edge = "y+-", line = 8)
# mtext3d("ptxA.cov", edge = "z--", line = 10)
# 
# 
# #use this to display 3D plot
# rglwidget() 
# 
# #use this to close null device
# close3d()
# 
