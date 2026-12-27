## synteny plotter

# load libraries
library(ggplot2)
library(syntenyPlotteR)
library(ggforce)


# location of data
# source("/Users/knedlo/synteny/")

setwd("/Users/martinknytl/Google\ Drive/My\ Drive/pracovni_slozka/vyzkum/my_publications/working/Xenopus_borealis/synteny/R")
# setwd("/Users/martinknytl/synteny")
dir <- "/Users/martinknytl/Google\ Drive/My\ Drive/pracovni_slozka/vyzkum/moje_publikace/rozpracovane/Xenopus_borealis/synteny/R"
# dir <- "/Users/martinknytl/synteny"
list.files(dir)

# read a table
chr_length <- read.table("chromosome_length.txt")
# alignment <- read.table("XTlongCDS_to_XB_Lsubgenome_plotter_final_order.txt")
# alignmentII <- read.table("XTlongCDS_to_XB_Ssubgenome_plotter_final_order.txt")
# chr_length <- read.delim("chromosome_length.txt", header=FALSE, sep='\t')
# alignment <- read.delim("XTlongCDS_to_XB_Lsubgenome_plotter_final.txt", header=FALSE, sep='\t')

chr_length_II <- read.table("chromosome_length_II.txt")
# alignmentIII <- read.table("XTlongCDS_to_XL_Lsubgenome_final_order.txt")
# alignmentIV <- read.table("XTlongCDS_to_XL_Ssubgenome_final_order.txt")

chr_length_III <- read.table("chromosome_length_III.txt")
alignmentV <- read.table("XLlongCDS_to_XB_Lsubgenome_final_order_deleted_Ssubgenome.txt")
alignmentVI <- read.table("XLlongCDS_to_XB_Ssubgenome_final_order_deleted_Lsubgenome.txt")

# definition of the microsynteny function
draw.microsynteny <- function(output,sizefile,...,fileformat = "png",colours = colours.default,w=13,h=5,opacity = .1,curve=.75,thickness=.5){
  #The below function converts coordinates to linear genome and creates syntenic diagonals
  synteny.data.reframing <- function(data,tar.y,ref.y,compiled.size){
    
    synteny <- data.frame()
    for (i in c(1:nrow(data))){
      reference = data[i,"ref.species"]
      target = data[i,"tar.species"]
      tar_chr = data[i,"tarchr"]
      ref_chr = data[i,"refchr"]
      dir = data[i, "dir"]
      tar_sizes = compiled.size[compiled.size$species == target,]
      names(tar_sizes) <- c("tarchr","size","species","xstart","xend")
      ref_sizes = compiled.size[compiled.size$species == reference,]
      names(ref_sizes) <- c("refchr","size","species","xstart","xend")
      tar_add = tar_sizes[as.character(tar_sizes$tarchr)==as.character(tar_chr),]$xstart
      ref_add = ref_sizes[as.character(ref_sizes$refchr)==as.character(ref_chr),]$xstart
      tar_xstart = data[i,"tarstart"] + tar_add
      tar_xend = data[i,"tarend"] + tar_add
      ref_xstart = data[i,"refstart"] + ref_add
      ref_xend = data[i,"refend"] + ref_add
      
      tar_x <- c(tar_xend + tar_xstart)/2
      ref_x <- c(ref_xstart + ref_xend)/2
      
      df <- data.frame(x = ref_x,y = ref_y, xend = tar_x, yend = tar_y, fill = ref_chr, ref = reference, tar = target) 
      synteny <- rbind(synteny,df)
      
    }
    return(synteny)
    
  }
  
  
  colours.default <- c("1" = "#BFD73B", "2" = "#39ACE2", "3" = "#F16E8A",
                       "4" = "#2DB995", "5" = "#855823", "6" = "#A085BD",
                       "7" = "#2EB560", "8" = "#D79128", "9" = "#FDBB63",
                       "10" = "#AFDFE5", "11" = "#BF1E2D", "12" = "purple4",
                       "13"= "#B59F31", "14" = "#F68B1F", "15" = "#EF374B",
                       "16" = "#D376FF", "17" = "#009445", "18" = "#CE4699",
                       "19" = "#7C9ACD", "20" = "#84C441", "21" = "#404F23",
                       "22" = "#607F4B", "23" = "#EBB4A9", "24" = "#F6EB83",
                       "25" = "#915F6D", "26" = "#602F92", "27" = "#81CEC6",
                       "28" = "#F8DA04", "29" = "peachpuff2", "30" = "gray85", "33" = "peachpuff3",
                       "W" = "#9590FF", "Z" = "#666666", "Y" = "#9590FF", "X" = "#666666",
                       "LGE22" = "grey", "LGE64" = "gray64",
                       "1A" = "pink", "1B" = "dark blue", "4A" = "light green",
                       "Gap" = "white", "LG2" = "black", "LG5" = "#CC99CC")
  
  xstart<-xend<-refchr<-tarchr<-x1<-x2<-y1<-y2<-x<-fill<-ref<-tar<-chromosome<-species<-NULL
  sizes <-read.delim(sizefile, header=FALSE) #to be consistent with naming in EH
  names(sizes) <- c("chromosome","size","species")
  sizes$size <- as.numeric(gsub(",","",sizes$size))
  
  count = 0
  compiled.size <- data.frame()
  #This adds gap in between  chromosomes and convert to "linear" genome
  for(i in unique(sizes$species)){
    size.intermediate <- sizes[sizes$species == i,]
    for (x in c(1:nrow(size.intermediate))){
      #print(i)
      if (x == 1){
        total_start = 1
        total_end = size.intermediate[x, "size"]
      } else {
        total_start = total_end + 6000000
        total_end = total_start + size.intermediate[x, "size"]
      }
      size.intermediate[x,"xstart"] = total_start
      size.intermediate[x, "xend"] = total_end
    }
    compiled.size <- rbind(compiled.size,size.intermediate)
  }
  
  #This calculates a position for each genome on the y axis
  for(z in unique(compiled.size$species)){
    compiled.size$y[compiled.size$species == z] <- count
    count = count + 2 }
  
  #makes a list of all synteny files input to function
  list.of.files <-  list()
  for(i in list(...)){
    list.of.files[[i]] <- i
  }
  
  #for each file in the list of synteny files prepare the polygon coordinates
  listsynt <- list()
  for(i in 1:length(list.of.files)){
    num <- i
    file <- list.of.files[[num]]
    dataTMP <- read.delim(file, header=FALSE)
    data2 <-dataTMP[,c(4,5,6,1,2,3,7,8,9)]
    colnames(data2) = c("tarchr", "tarstart", "tarend", "refchr", "refstart", "refend", "dir", "ref.species","tar.species")
    data2$tarstart <- as.numeric(gsub(",","",data2$tarstart))
    data2$tarend <- as.numeric(gsub(",","",data2$tarend))
    data2$refstart <- as.numeric(gsub(",","",data2$refstart))
    data2$refend <- as.numeric(gsub(",","",data2$refend))
    reference <- data2[1,"ref.species"]
    target <- data2[1,"tar.species"]
    ref_y <- compiled.size[compiled.size$species == reference,"y"]
    tar_y <- compiled.size[compiled.size$species == target,"y"]
    ref_y <- ref_y[1]
    tar_y <- tar_y[1] + 0.1
    x <- synteny.data.reframing(data2,tar_y,ref_y,compiled.size)
    x$fill <- as.factor(x$fill)
    listsynt[[i]] <- x
  }
  
  #ensure chromosomes in chromosome column are factors
  compiled.size$chromosome <-as.factor(compiled.size$chromosome)
  
  #prepare plot
  p <- ggplot2::ggplot()
  
  #for each file input to function which has been prepared for the polygon plot, plot onto graph
  for(i in 1:length(listsynt)){
    data <- listsynt[[i]]
    reference <- data[1,"ref"]
    target <- data[1,"tar"]
    ref_sizes <- compiled.size[compiled.size$species == reference,]
    tar_sizes <- compiled.size[compiled.size$species == target,]
    p = p + ggplot2::geom_rect(data=ref_sizes, mapping=ggplot2::aes(xmin=xstart, xmax=xend, ymin=y, ymax=y+0.10, fill=chromosome),
                               color="black", alpha = 0.85, size = 0.2, ) +
#      ggplot2::geom_text(data=ref_sizes,ggplot2::aes(x=(xstart+xend)/2,y=y+0.2,label=chromosome),size=2,angle=45) +
      ggplot2::geom_text(data=ref_sizes,mapping=ggplot2::aes(x=2,y=y, label=species),size=3,hjust = 1) +
      ggplot2::geom_rect(data=tar_sizes, mapping=ggplot2::aes(xmin=xstart, xmax=xend, ymin=y, ymax=y+0.10),fill="grey85",
                         color="black", alpha = 0.85, size = 0.2 ) +
      ggforce::geom_diagonal(data = data, strength = curve, alpha = opacity,linewidth = thickness,ggplot2::aes(x = x, y = y,xend = xend,yend = yend,colour = fill)) + 
#      ggplot2::geom_text(data=tar_sizes,ggplot2::aes(x=(xstart+xend)/2,y=y+0.2,label=chromosome),size=2) +
      ggplot2::geom_text(data=tar_sizes,mapping=ggplot2::aes(x=2,y=y, label=species),size=3,hjust = 1) 
  }
  
  #edit graph to keep colours constant and 'tidy' axis
  p = p +  ggplot2::scale_fill_manual(values = colours) +
    ggplot2::scale_color_manual(values= colours) + 
    ggplot2::theme(panel.background = ggplot2::element_blank(),
                   strip.background = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(),
                   axis.ticks.x=ggplot2::element_blank(),
                   axis.ticks.y=ggplot2::element_blank(),
                   legend.position="none")
  
  #save plot as image
  ggplot2::ggsave(paste0(output,".",fileformat),p,device = fileformat,width = w, height = h)
  print(p)
}

alignmentVII <- read.table("XTlongCDS_to_XB_Ssubgenome_plotter_final_order_trop_reference.txt")
alignmentVIII <- read.table("XTlongCDS_to_XL_Ssubgenome_final_order_trop_reference.txt")
alignmentIX <- read.table("XTlongCDS_to_XL_Lsubgenome_final_order_trop_reference.txt")
alignmentX <- read.table("XTlongCDS_to_XB_Lsubgenome_plotter_final_order_trop_reference.txt")
alignmentXI <- read.table("XLlongCDS_to_XB_Lsubgenome_final_order_deleted_Ssubgenome_XLL_reference.txt")
alignmentXII <- read.table("XL_Ssubgenome_longCDS_to_XB_Lsubgenome_final_order_deleted_XL_Lsubgenome.txt")

chr_length_IV <- read.table("chromosome_length_IV.txt")

# linear_microsynteny_XT_XBL_plot <- draw.microsynteny("linear_microsynteny_XTref_XBL_plot","chromosome_length_III.txt","XTlongCDS_to_XB_Lsubgenome_plotter_final_order_trop_reference.txt",fileformat = "png", h=4,opacity = .1,curve=.7, thickness=.2, colours = c("1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "gold", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "blue"))
# linear_microsynteny_XT_XBS_plot <- draw.microsynteny("linear_microsynteny_XTref_XBS_plot","chromosome_length_III.txt","XTlongCDS_to_XB_Ssubgenome_plotter_final_order_trop_reference.txt",fileformat = "png", h=4,opacity = .1,curve=.7, thickness=.2, colours = c("1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "gold", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "blue"))
linear_microsynteny_XBL_XT_XBS_plot <- draw.microsynteny("linear_microsynteny_XBL_XTref_XBS_plot","chromosome_length_III.txt","XTlongCDS_to_XB_Lsubgenome_plotter_final_order_trop_reference.txt", "XTlongCDS_to_XB_Ssubgenome_plotter_final_order_trop_reference.txt",fileformat = "png", h=4, opacity = .1,curve=.7, thickness=.3, colours = c("1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "gold", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "blue"))

# linear_microsynteny_XT_XLL_plot <- draw.microsynteny("linear_microsynteny_XTref_XLL_plot","chromosome_length_III.txt","XTlongCDS_to_XL_Lsubgenome_final_order_trop_reference.txt",fileformat = "png", h=4,opacity = .1,curve=.7, thickness=.2, colours = c("1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "gold", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "blue"))
# linear_microsynteny_XT_XLS_plot <- draw.microsynteny("linear_microsynteny_XTref_XLS_plot","chromosome_length_III.txt","XTlongCDS_to_XL_Ssubgenome_final_order_trop_reference.txt",fileformat = "png", h=4,opacity = .1,curve=.7, thickness=.2, colours = c("1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "gold", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "blue"))
linear_microsynteny_XLL_XT_XLS_plot <- draw.microsynteny("linear_microsynteny_XLL_XTref_XLS_plot","chromosome_length_III.txt","XTlongCDS_to_XL_Lsubgenome_final_order_trop_reference.txt", "XTlongCDS_to_XL_Ssubgenome_final_order_trop_reference.txt", fileformat = "png", h=4,opacity = .1,curve=.7, thickness=.3, colours = c("1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "gold", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "blue"))

linear_microsynteny_XBL_XLL_XT_XLS_XBS_plot <- draw.microsynteny("linear_microsynteny_XBL_XLL_XT_XLS_XBS_plot",
                                                                 "chromosome_length_III.txt","XLlongCDS_to_XB_Lsubgenome_final_order_deleted_Ssubgenome.txt", 
                                                                 "XTlongCDS_to_XL_Lsubgenome_final_order_trop_reference.txt", 
                                                                 "XTlongCDS_to_XL_Ssubgenome_final_order_trop_reference.txt", 
                                                                 "XLlongCDS_to_XB_Ssubgenome_final_order_deleted_Lsubgenome.txt", 
                                                                 fileformat = "png", w=13, h=5, opacity = .1,curve=.7, thickness=.3, 
                                                                 colours = c("1L" = "red", "2L" = "skyblue", "3L" = "darkgreen","4L" = "orange", "5L" = "pink4","6L" = "blue", "7L" = "black", "8L" = "grey", "9_10L" = "khaki3", 
                                                                             "1S" = "red", "2S" = "skyblue", "3S" = "darkgreen","4S" = "orange", "5S" = "pink4","6S" = "blue", "7S" = "black", "8S" = "grey", "9_10S" = "khaki3", 
                                                                             "1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "blue", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "gold"))

# plot for revision of the borealis paper (trop at the bottom)
chr_length_V <- read.table("chromosome_length_V.txt")
linear_microsynteny_XBS_XLS_XBL_XLL_XT_plot <- draw.microsynteny("linear_microsynteny_XLS_XBL_plot", "chromosome_length_V.txt", 
                                                      "XLlongCDS_to_XB_Ssubgenome_final_order_deleted_Lsubgenome.txt", 
                                                      "XL_Ssubgenome_longCDS_to_XB_Lsubgenome_final_order_deleted_XL_Lsubgenome.txt",
                                                      "XLlongCDS_to_XB_Lsubgenome_final_order_deleted_Ssubgenome.txt",
                                                      "XTlongCDS_to_XL_Lsubgenome_final_order_trop_reference.txt",
                                                      fileformat = "png", h=4,opacity = .1,curve=.7, thickness=.2, 
                                                      colours = c("1L" = "red", "2L" = "skyblue", "3L" = "darkgreen","4L" = "orange", "5L" = "pink4","6L" = "gold", "7L" = "black", "8L" = "grey", "9_10L" = "khaki3", 
                                                                  "1S" = "red", "2S" = "skyblue", "3S" = "darkgreen","4S" = "orange", "5S" = "pink4","6S" = "gold", "7S" = "black", "8S" = "grey", "9_10S" = "khaki3",
                                                                  "1" = "red", "2" = "skyblue", "3" = "darkgreen","4" = "orange", "5" = "pink4","6" = "gold", "7" = "black", "8" = "grey", "9" = "khaki3", "10" = "blue"))






# non-used plots
# linear_microsynteny_XT_XLL_cut_plot <- draw.microsynteny("linear_microsynteny_XT_XLL_1L_2L_plot","chromosome_length_III.txt","XTlongCDS_to_XL_Lsubgenome_final_order_1L_2L_cut.txt",fileformat = "pdf", w=13, h=5, opacity = .1,curve=.5, thickness=.3)

# linear style of the synteny plot 
# linear_microsynteny_XT_XBL_plot <- draw.microsynteny("linear_microsynteny_XT_XBL_plot","chromosome_length.txt","XTlongCDS_to_XB_Lsubgenome_plotter_final_order.txt",fileformat = "pdf", w=13, h=5, opacity = .1,curve=.5, thickness=.3, colours = c("1L" = "red", "2L" = "skyblue", "3L" = "darkgreen","4L" = "orange", "5L" = "pink4","6L" = "grey", "7L" = "black", "8L" = "blue", "9_10L" = "khaki3"))
# linear_microsynteny_XT_XBS_plot <- draw.microsynteny("linear_microsynteny_XT_XBS_plot","chromosome_length.txt","XTlongCDS_to_XB_Ssubgenome_plotter_final_order.txt",fileformat = "pdf", w=13, h=5, opacity = .1,curve=.5, thickness=.3, colours = c("1S" = "red", "2S" = "skyblue", "3S" = "darkgreen","4S" = "orange", "5S" = "pink4","6S" = "grey", "7S" = "black", "8S" = "blue", "9_10S" = "khaki3"))
# linear_microsynteny_XT_XBL_XBS_plot <- draw.microsynteny("linear_microsynteny_XT_XBL_XBS_plot","chromosome_length.txt", "XTlongCDS_to_XB_Lsubgenome_plotter_final_order.txt", "XTlongCDS_to_XB_Ssubgenome_plotter_final_order.txt",fileformat = "pdf", w=13, h=5, opacity = .1,curve=.5, thickness=.3, colours = c("1S" = "red", "2S" = "skyblue", "3S" = "darkgreen","4S" = "orange", "5S" = "pink4","6S" = "grey", "7S" = "black", "8S" = "blue", "9_10S" = "khaki3", "1L" = "red", "2L" = "skyblue", "3L" = "darkgreen","4L" = "orange", "5L" = "pink4","6L" = "grey", "7L" = "black", "8L" = "blue", "9_10L" = "khaki3"))

# linear_microsynteny_XT_XLL_plot <- draw.microsynteny("linear_microsynteny_XT_XLL_plot","chromosome_length_II.txt","XTlongCDS_to_XL_Lsubgenome_final_order.txt",fileformat = "pdf", w=13, h=5, opacity = .1,curve=.5, thickness=.3, colours = c("1L" = "red", "2L" = "skyblue", "3L" = "darkgreen","4L" = "orange", "5L" = "pink4","6L" = "grey", "7L" = "black", "8L" = "blue", "9_10L" = "khaki3"))
# linear_microsynteny_XT_XLS_plot <- draw.microsynteny("linear_microsynteny_XT_XLS_plot","chromosome_length_II.txt","XTlongCDS_to_XL_Ssubgenome_final_order.txt",fileformat = "pdf", w=13, h=5, opacity = .1,curve=.5, thickness=.3, colours = c("1S" = "red", "2s" = "skyblue", "3s" = "darkgreen","4S" = "orange", "5S" = "pink4","6S" = "grey", "7S" = "black", "8S" = "blue", "9_10S" = "khaki3"))
# linear_microsynteny_XT_XLL_XLS_plot <- draw.microsynteny("linear_microsynteny_XT_XLL_XLS_plot","chromosome_length_II.txt", "XTlongCDS_to_XL_Lsubgenome_final_order.txt","XTlongCDS_to_XL_Ssubgenome_final_order.txt",fileformat = "pdf", w=13, h=5, opacity = .1,curve=.5, thickness=.3, colours = c("1S" = "red", "2S" = "skyblue", "3S" = "darkgreen","4S" = "orange", "5S" = "pink4","6S" = "grey", "7S" = "black", "8S" = "blue", "9_10S" = "khaki3", "1L" = "red", "2L" = "skyblue", "3L" = "darkgreen","4L" = "orange", "5L" = "pink4","6L" = "grey", "7L" = "black", "8L" = "blue", "9_10L" = "khaki3"))

# linear_microsynteny_XBL_XLL_XT_XLS_XBS_plot <- draw.microsynteny("linear_microsynteny_XBL_XLL_XT_XLS_XBS_plot","chromosome_length_III.txt","XLlongCDS_to_XB_Lsubgenome_final_order_deleted_Ssubgenome.txt", "XTlongCDS_to_XL_Lsubgenome_final_order.txt", "XTlongCDS_to_XL_Ssubgenome_final_order.txt", "XLlongCDS_to_XB_Ssubgenome_final_order_deleted_Lsubgenome.txt", fileformat = "pdf", w=13, h=5, opacity = .1,curve=.7, thickness=.3, colours = c("1L" = "red", "2L" = "skyblue", "3L" = "darkgreen","4L" = "orange", "5L" = "pink4","6L" = "grey", "7L" = "black", "8L" = "blue", "9_10L" = "khaki3", "1S" = "red", "2S" = "skyblue", "3S" = "darkgreen","4S" = "orange", "5S" = "pink4","6S" = "grey", "7S" = "black", "8S" = "blue", "9_10S" = "khaki3"))