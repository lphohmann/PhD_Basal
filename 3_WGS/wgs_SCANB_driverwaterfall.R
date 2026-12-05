# Script: Driver mutation waterfallplot in SCAN-B and output sumarized driver data to file
# Author: Lennart Hohmann
# Date: 30.01.2024
#-------------------
# empty environment 
rm(list=ls())
# set working directory to the project directory
setwd("~/PhD_Workspace/Project_Basal/")
# cohort
cohort <- "SCANB"
#-------------------
# packages
source("./scripts/src/general_functions.R")
#source("./scripts/3_WGS/src/wgs_functions.R")
if (!require("pacman")) install.packages("pacman")
pacman::p_load(readxl,
               reshape2,
               GenVisR,
               data.table,
               RColorBrewer)
#-------------------
# set/create output directories
# for plots
output.path <- "./output/3_WGS/"
dir.create(output.path)
# for data
data.path <- "./data/SCANB/3_WGS/processed/"
dir.create(data.path)
#-------------------
# input paths
infile.1 <- "./data/SCANB/3_WGS/processed/drivermutations_ERpHER2nBasal.RData"
# output paths
#plot.file <- paste0(output.path,cohort,"_waterfall_ERpHER2nBasal.pdf")
plot.file <- paste0("~/Desktop/basal_wf.pdf")

#txt.file <- paste0(output.path,cohort,"_i.txt")
#-------------------
# storing objects
plot.list <- list() # object to store plots
plot.parameters <- list() # object to store parameters to plot base R plots again later
txt.out <- c() # object to store text output, if the output is not in string format use capture.output()

#######################################################################
# load SCANB data for ERpHER2nBasal samples
#######################################################################

driv.df <- loadRData(infile.1)

#######################################################################
# plot waterfall
#######################################################################

names(driv.df) <- c("sample", "gene", "mutation")

# map detailed classes to shared classes
mutation_map <- c(
  "indel_frameshift"          = "frameshift_indel",
  "point_nonsense"            = "nonsense",
  "point_missense"            = "missense",
  "indel_ess_splice"          = "splice_site",
  "point_ess_splice"          = "splice_site",
  "indel_inframe"             = "inframe_indel",
  "CN_amplification"          = "amplification",
  "rearr_deletion"            = "rearrangement",
  "rearr_translocation"       = "rearrangement",
  "rearr_inversion"           = "rearrangement",
  "rearr_tandem-duplication"  = "rearrangement",
  "point_silent"              = "silent"
)

# keep original annotation if you want to inspect it later
driv.df$mutation_original <- driv.df$mutation

# recode to shared classes
driv.df$mutation <- unname(mutation_map[driv.df$mutation])

myHierarchy <- data.table(
  mutation = c(
    "amplification",
    "frameshift_indel",
    "nonsense",
    "splice_site",
    "inframe_indel",
    "missense",
    "rearrangement"
  ),
  color = c(
    "#8dd3c7",
    "#80b1d3",
    "#bebada",
    "#b3de69",
    "#fccde5",
    "#ffffb3",
    "#feb24c"
  )
)

plot <- GenVisR::Waterfall(driv.df,
                           mutationHierarchy = myHierarchy,
                           plotA = NULL,
                           recurrence = 0,
                           geneMax = 3,
                           gridOverlay = TRUE,
                           sampleNames = FALSE,
                           drop = TRUE)
#drawPlot(plot)


# append to list
plot.list <- append(plot.list,list(plot))

#######################################################################
#######################################################################

# save plots
pdf(file = plot.file, onefile = TRUE, height = 10/2, width = 15/2)

for (i in 1:length(plot.list)) {
  drawPlot(plot.list[[i]])
  
  #grid::grid.newpage()
  #grid::grid.draw(plot.list[[i]])
  
  #print(plot.list[[i]])
}

dev.off()
