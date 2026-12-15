library("ggplot2")
library("ggpattern")
library("patchwork")
library("reshape2")
 
#plot consensus variants
plot_consensus <- function(results,refgenome,sampletype) {  
  maintable <- results[[paste0("maintable_",refgenome)]]
  if (sampletype == "both") {
    min_variants_per_center <- lapply(c("FF","FFPE"), function(sampletype) {
      #get maximum number of samples
      totalsamples <- nrow(results[[paste0("samples_",refgenome)]][results[[paste0("samples_",refgenome)]]$sampletype == sampletype,])
      
      #create cumulative data for minimum counts
      min_variants_per_center <- sapply(0:totalsamples,function(x) sum(maintable[,paste0("noofcenters_",sampletype)] >= x))
      names(min_variants_per_center) <- 0:totalsamples
      
      #for accurate results by table() define levels of total samples. not working for minimum counts.
      maintable[,paste0("noofcenters_",sampletype)] <- factor(maintable[,paste0("noofcenters_",sampletype)],levels = 0:totalsamples)
      
      #create number of samples found by specific centers
      variants_per_center <- as.numeric(table(maintable[,paste0("noofcenters_",sampletype)]))
      names(variants_per_center) <- factor(as.numeric(names(table(maintable[,paste0("noofcenters_",sampletype)]))))
      #add zero to match columns for merging
      variants_per_center[as.character(totalsamples)] <- 0
      
      df <- data.frame(centers = names(variants_per_center),
                       variants_per_center,
                       min_variants_per_center,
                       sampletype)
      
      return(df)
    })
    min_variants_per_center <- do.call(rbind,min_variants_per_center)
    min_variants_per_center_melt <- reshape2::melt(min_variants_per_center)
    min_variants_per_center_melt$centers <- factor(min_variants_per_center_melt$centers,levels = unique(min_variants_per_center_melt$centers))
    #plot cumulative and absolute data in one plot.
    p_cons_min <- ggplot() +
      geom_point(data = min_variants_per_center_melt[min_variants_per_center_melt$variable == "min_variants_per_center",],
                 mapping = aes(x = centers,y = value,col = sampletype)) +
      geom_bar(data = min_variants_per_center_melt[min_variants_per_center_melt$variable == "variants_per_center",],
               mapping = aes(x = centers,
                             y = value,fill = sampletype),
               stat = "identity",position = "dodge",col = "black") +
      geom_line(data = min_variants_per_center_melt[min_variants_per_center_melt$variable == "min_variants_per_center",],
                mapping = aes(x = centers,y = value,col = sampletype,
                              group = sampletype)) +
      scale_y_continuous(breaks = seq(0,max(min_variants_per_center_melt$value)+100,20),expand=c(0,10)) +
      coord_cartesian(ylim = c(0,max(min_variants_per_center_melt$value))) +
      labs(x = "centers", y = "#variants that > #centers") +
      theme_bw() +
      theme(panel.grid = element_blank())
  }
  return(p_cons_min)
}
 
plot_recall_precision <- function(stats){
  
  stats_melted <- melt(stats,id.vars = c("sample","sampletype","caller","refgenome","type"))
  
  # Sort bars increasing left to right (ascending F1 value)
  stats_melted_F1_FF <- stats_melted[stats_melted$variable == "F1" & stats_melted$sampletype == "FF",]
  sampleorder_by_f1_ff <- stats_melted_F1_FF$sample[order(stats_melted_F1_FF$value, decreasing = F)]
  stats_melted$sample <- factor(stats_melted$sample,
                                levels = sampleorder_by_f1_ff)
  
  #make lists of sublists for plotting in melted format
  stats_melted_recall <- list()
  stats_melted_precision <- list()
  stats_melted_TP <- list()
  stats_melted_lr_records <- list()
  stats_melted_sample_records <- list()
  for (sampletype in c("FF","FFPE")) {
    stats_melted_recall[[sampletype]] <- stats_melted[stats_melted$variable == "recall" & stats_melted$sampletype == sampletype,]
    stats_melted_precision[[sampletype]] <- stats_melted[stats_melted$variable == "precision" & stats_melted$sampletype == sampletype,]
    stats_melted_TP[[sampletype]] <- stats_melted[stats_melted$variable == "TP" & stats_melted$sampletype == sampletype,]
    stats_melted_lr_records[[sampletype]] <- stats_melted[stats_melted$variable == "lr_records" & stats_melted$sampletype == sampletype,]
    stats_melted_sample_records[[sampletype]] <- stats_melted[stats_melted$variable == "sample_records" & stats_melted$sampletype == sampletype,]
  }
  
  #plot recall
  p1_recall <- ggplot(mapping = aes(x = sample, y = value)) +
    geom_col(data = stats_melted_recall[["FF"]],
             col = "black",
             fill = "lightblue") +
    geom_text(data = stats_melted_recall[["FF"]],
              mapping = aes(y = value,
                            label = paste0(stats_melted_TP[["FF"]]$value," /",stats_melted_lr_records[["FF"]]$value),
                            vjust = -0.5),
              size = 9,
              size.unit = "pt") +
    geom_col_pattern(data = stats_melted_recall[["FFPE"]],
                     col = "black",
                     pattern = "stripe",
                     pattern_density = 0.5,
                     fill = "lightblue") +
    geom_text(data = stats_melted_recall[["FFPE"]],
              mapping = aes(y = value,
                            label = paste0(stats_melted_TP[["FFPE"]]$value," /",stats_melted_lr_records[["FFPE"]]$value),
                            vjust = -0.5),
              size = 9,
              size.unit = "pt") +
    scale_y_continuous(breaks = seq(0,1,0.1)) +
    coord_cartesian(ylim = c(0,1),expand = c(T,T,F,T)) +
    labs(y = "recall",x = "centers") +
    theme_bw() +
    theme(plot.margin = margin(10,10,0,10),
          axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
          panel.grid = element_blank())   # remove background lines
  
  p1_precision <- ggplot(mapping = aes(x = sample, y = value)) +
    geom_col(data = stats_melted_precision[["FF"]],
             col = "black",
             fill = "orange") +
    geom_text(data = stats_melted_precision[["FF"]],
              mapping = aes(y = value,
                            label = paste0(stats_melted_TP[["FF"]]$value," /",stats_melted_sample_records[["FF"]]$value),
                            vjust = 1.5),
              size = 9,
              size.unit = "pt") +
    geom_col_pattern(data = stats_melted_precision[["FFPE"]],
                     col = "black",
                     pattern = "stripe",
                     pattern_density = 0.5,
                     fill = "orange") +
    geom_text(data = stats_melted_precision[["FFPE"]],
              mapping = aes(y = value,
                            label = paste0(stats_melted_TP[["FFPE"]]$value," /",stats_melted_sample_records[["FFPE"]]$value),
                            vjust = 1.5),
              size = 9,
              size.unit = "pt") +
    scale_y_reverse(breaks = seq(0,1,0.1)) +
    coord_cartesian(ylim = c(0,1),expand = c(F,T,T,T)) +
    labs(y = "precision",x = "centers") +
    theme_bw() +
    theme(plot.margin = margin(0,10,10,10),
          panel.grid = element_blank())   # remove background lines
  
  p1 <- p1_recall / p1_precision + plot_layout(guides = 'collect')
  
  return(p1)
}
 
stats <- read.csv("figure1b_data.csv")
p1 <- plot_recall_precision(stats)
 
ggsave(filename = "figure4b.pdf", plot = p1, width = 10, height = 5)
 
load("five_results.RData")
 
five_pc_GRCh37 <- plot_consensus(results = five_results, refgenome = "GRCh37", sampletype = "both")
five_pc_GRCh38 <- plot_consensus(results = five_results, refgenome = "GRCh38", sampletype = "both")
 
ggsave(filename = "Fig4c_GRCh37.pdf", five_pc_GRCh37, width = 8, height = 5)
ggsave(filename = "Fig4d_GRCh38.pdf", five_pc_GRCh38, width = 8, height = 5)
