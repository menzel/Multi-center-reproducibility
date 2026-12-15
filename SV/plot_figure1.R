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
    min_variants_per_center_melt$pattern_group <- "none"
    min_variants_per_center_melt[min_variants_per_center_melt$sampletype == "FF",]$pattern_group <- "none"
    min_variants_per_center_melt[min_variants_per_center_melt$sampletype == "FFPE",]$pattern_group <- "stripe"
    
    #plot cumulative and absolute data in one plot.
    p_cons_min <- ggplot() +
      geom_point(data = min_variants_per_center_melt[min_variants_per_center_melt$variable == "min_variants_per_center",],
                 mapping = aes(x = centers,y = value)) +
      geom_col_pattern(data = min_variants_per_center_melt[min_variants_per_center_melt$variable == "variants_per_center",],
                       mapping = aes(x = centers,
                                     y = value,
                                     fill = sampletype,
                                     pattern = pattern_group),
                       col = "black",
                       position = "dodge",
                       pattern_density = 0.5) +
      geom_line(data = min_variants_per_center_melt[min_variants_per_center_melt$variable == "min_variants_per_center",],
                mapping = aes(x = centers,y = value,
                              group = sampletype, linetype = sampletype)) +
      scale_pattern_manual(values = c("stripe" = "stripe", "normal" = "none")) +
      scale_fill_manual(values = c("stripe" = "white", "normal" = "steelblue")) +
      scale_y_continuous(breaks = seq(0,max(min_variants_per_center_melt$value)+100,20),expand=c(0,10)) +
      coord_cartesian(ylim = c(0,max(min_variants_per_center_melt$value))) +
      labs(x = "centers", y = "#variants that > #centers") +
      theme_bw()
  }
  return(p_cons_min)
}

plot_recall_precision <- function(stats){
  stats_melted <- melt(stats,id.vars = c("sample","sampletype","caller","refgenome","type"))
  
  #set level to get all samples and order by f1 value
  stats_melted_F1_FF <- stats_melted[stats_melted$variable == "F1" & stats_melted$sampletype == "FF",]
  sampleorder_by_f1_ff <- stats_melted_F1_FF$sample[order(stats_melted_F1_FF$value,decreasing = F)]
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
                     alpha = 0.5,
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
          axis.line.x = element_blank())
  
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
                     alpha = 0.5,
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
    theme(plot.margin = margin(0,10,10,10),)
  
  p1 <- p1_recall / p1_precision + plot_layout(guides = 'collect')
  
  return(p1)
}

main_process_sample <- function(sample) {
  stats <- read.csv(paste0("~/ukd/projects/ZPM/wgs-pilot-lr/project-run-wgs-dnpm-pilot-lr/analysis/analyze-minda/figure1b_data_",sample,".csv"))
  p1 <- plot_recall_precision(stats)
  
  ggsave(filename =paste0("~/ukd/projects/ZPM/wgs-pilot-lr/project-run-wgs-dnpm-pilot-lr/analysis/analyze-minda/figure1b-",sample,".svg"),plot = p1,width = 10, height  = 5)
  
  load(paste0("~/ukd/projects/ZPM/wgs-pilot-lr/project-run-wgs-dnpm-pilot-lr/analysis/analyze-minda/",sample,"_results.RData"))
  
  if(sample == "five") {
    pc_GRCh37 <- plot_consensus(results = five_results,refgenome = "GRCh37",sampletype = "both")
    pc_GRCh38 <- plot_consensus(results = five_results,refgenome = "GRCh38",sampletype = "both")
  } else {
    pc_GRCh37 <- plot_consensus(results = seven_results,refgenome = "GRCh37",sampletype = "both")
    pc_GRCh38 <- plot_consensus(results = seven_results,refgenome = "GRCh38",sampletype = "both")
  }
  
  ggsave(filename = paste0("~/ukd/projects/ZPM/wgs-pilot-lr/project-run-wgs-dnpm-pilot-lr/analysis/analyze-minda/",sample,"_consensusplot_GRCh37.svg"),
         pc_GRCh37,width = 8,height = 5)
  ggsave(filename = paste0("~/ukd/projects/ZPM/wgs-pilot-lr/project-run-wgs-dnpm-pilot-lr/analysis/analyze-minda/",sample,"_consensusplot_GRCh38.svg"),
         pc_GRCh38,width = 8,height = 5)
}

for (sample in c("five","seven")) {
  main_process_sample(sample)
}


