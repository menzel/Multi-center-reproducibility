# Merge and Visualize Mutational Signature Exposures
#
# This script combines SigProfilerAssignment and FitMS exposure results across
# centers, prepares tables for visualization, and creates a pie-chart scatter
# plot.
#
# The SigProfilerAssignment-derived table is retained as an intermediate
# SigProfilerAssignment-based table and is used in the visualization workflow.
#
# Required packages:
#   ggplot2, scatterpie, RColorBrewer, readxl, dplyr, stringr
#
# Required objects:
#   centers, output_path, meth, path, samples
#
# Input files and paths are study-specific. See the repository README for
# expected inputs and outputs.


# Load packages ---------------------------------------------------------------

library(ggplot2)
library(scatterpie)
library(RColorBrewer)
library(readxl)


# 1. Combine SigProfilerAssignment results across centers ----------------------

for (center in centers) {
  print(center)
  
  expo <- read.table(
    paste0(
      output_path, center, "/", meth,
      "/Suggested_Solution/COSMIC_", meth,
      "_Decomposed_Solution/Activities/COSMIC_", meth,
      "_Activities.txt"
    ),
    sep = "\t",
    header = T,
    quote = ""
  )
  
  expo$Samples <- gsub("-T", "", expo$Samples)
  expo2 <- cbind(center = center, expo)
  
  out_tab <- bind_rows(out_tab, expo2)
}

out_tab <- out_tab[-c(1), c("center", "Samples", sigs)]
out_tab <- out_tab[
  ,
  -(which(colSums(out_tab[, -c(1, 2)], na.rm = T) == 0) + 2)
]
out_tab[is.na(out_tab)] <- 0

out_scatter <- out_tab

pseudo_names <- read.table(
  paste0(path, "zentren_ids_renamed.txt"),
  header = T,
  sep = "\t"
)

rownames(pseudo_names) <- paste0("DNPM_", pseudo_names$Standort)
pseudo_names2 <- pseudo_names$ID
names(pseudo_names2) <- rownames(pseudo_names)

# Add center and sample identifiers for plotting
out_scatter <- data.frame(
  center2 = sapply(out_scatter$center, function(x) {
    pseudo_names2[x]
  }),
  out_scatter
)

out_scatter <- data.frame(
  sample2 = stringr::str_split_i(out_scatter$Samples, "-DN", 1),
  out_scatter
)

out_scatter$center2 <- as.numeric(out_scatter$center2)


# 2. Write the SigProfilerAssignment-derived intermediate table ---------------

write.table(
  out_scatter,
  paste0(path, "scatter_", meth, "_results_all_centers_.xls"),
  sep = "\t",
  row.names = F,
  quote = F
)


# 3. Combine FitMS results across centers and samples --------------------------

for (center in centers) {
  print(center)
  
  for (i in 1:length(samples)) {
    FitMS_class <- "Other"
    samp <- samples[i]
    
    if (file.exists(
      paste0(center, "-", samp, "/SBS/", FitMS_class, "/exposures.tsv")
    )) {
      expo <- read.table(
        paste0(center, "-", samp, "/SBS/", FitMS_class, "/exposures.tsv"),
        sep = "\t",
        header = T,
        quote = "",
        check.names = F
      )
      
      expo2 <- cbind(
        center = center,
        sample = samp,
        signature = colnames(expo),
        value = as.numeric(t(expo))
      )
      
      expo2[, "signature"] <- gsub(
        paste0("GEL-", FitMS_class, "_common_"),
        "",
        expo2[, "signature"]
      )
      
      out_tab <- rbind(out_tab, expo2)
    } else {
      expo2 <- cbind(
        center = center,
        sample = samp,
        signature = "unassigned",
        value = 0
      )
      
      out_tab <- rbind(out_tab, expo2)
    }
  }
}

out_tab <- out_tab[-c(1), ]
out_tab$value <- as.numeric(out_tab$value)

write.table(
  out_tab,
  paste0(path, "SBS_results_all_centers_FitMS.xls"),
  sep = "\t",
  row.names = F,
  quote = F
)


# 4. Reshape FitMS results for pie-chart visualization -------------------------

# Check that this input filename matches the output written in Section 3.
out_tab <- read.table(
  paste0(path, "SBS_results_all_centers_FitMS.xls"),
  sep = "\t",
  header = T,
  check.names = F
)

sigs <- unique(out_tab$signature)[
  order(as.numeric(gsub("SBS", "", unique(out_tab$signature))))
]

out_scatter <- matrix(
  0,
  ncol = 2 + length(sigs),
  nrow = length(centers) * length(unique(out_tab$sample))
)

colnames(out_scatter) <- c("center", "sample", sigs)
out_scatter <- as.data.frame(out_scatter)

out_scatter[, "center"] <- sort(
  rep(centers, length(unique(out_tab$sample)))
)

out_scatter[, "sample"] <- rep(
  unique(out_tab$sample),
  length(centers)
)

for (center in centers) {
  print(center)
  
  for (samp in unique(out_tab$sample)) {
    for (sig in sigs) {
      ind <- which(
        out_tab$center == center &
          out_tab$sample == samp &
          out_tab$signature == sig
      )
      
      if (length(ind) == 1) {
        out_scatter[
          which(
            out_scatter$center == center &
              out_scatter$sample == samp
          ),
          sig
        ] <- out_tab[ind, "value"]
      }
    }
  }
}

pseudo_names <- read.table(
  paste0(path, "zentren_ids_renamed.txt"),
  header = T,
  sep = "\t"
)

rownames(pseudo_names) <- paste0("DNPM_", pseudo_names$Standort)
pseudo_names2 <- pseudo_names$ID
names(pseudo_names2) <- rownames(pseudo_names)

# Add center and sample identifiers for plotting
out_scatter <- data.frame(
  center2 = sapply(out_scatter$center, function(x) {
    pseudo_names2[x]
  }),
  out_scatter
)

out_scatter$center2 <- as.numeric(out_scatter$center2)

pseudo_names3 <- 1:length(unique(out_scatter$sample))
names(pseudo_names3) <- unique(out_scatter$sample)

out_scatter <- data.frame(
  sample3 = sapply(out_scatter$sample, function(x) {
    pseudo_names3[x]
  }),
  out_scatter
)

write.table(
  out_scatter,
  paste0(path, "scatter_SBS_results_all_centers_FitMS.xls"),
  sep = "\t",
  row.names = F,
  quote = F
)


# 5. Load annotations and prepare signature colors -----------------------------
# Visualization analogous to the SigProfilerAssignment pie-chart scatter plot

# Load the FitMS table prepared for plotting
out_scatter <- read.table(
  paste0(path, "scatter_SBS_results_all_centers_FitMS.xls"),
  sep = "\t",
  header = T,
  check.names = F
)

# Load center identifiers
pseudo_names <- read.table(
  paste0(path, "zentren_ids_renamed.txt"),
  header = T,
  sep = "\t"
)

rownames(pseudo_names) <- paste0("DNPM_", pseudo_names$Standort)
pseudo_names2 <- pseudo_names$ID
names(pseudo_names2) <- rownames(pseudo_names)

# Load the SigProfilerAssignment table used to align signature colors
out_scatter2 <- read.table(
  paste0(
    path,
    "scatter_SBS96_results_all_centers_SigProfilerAssignment.xls"
  ),
  sep = "\t",
  header = T,
  check.names = F
)

sigs_a <- colnames(out_scatter2[, -c(1:4)])

pal_color_a <- colorRampPalette(
  brewer.pal(12, "Set3")
)(length(sigs_a)) # Use the same colors as in SigProfiler

names(pal_color_a) <- sigs_a

pal_color <- colorRampPalette(
  brewer.pal(9, "Set3")
)(length(sigs))

pal_color[length(pal_color)] <- "cyan3"
names(pal_color) <- sigs

for (sig in sigs) {
  if (sig %in% sigs_a) {
    pal_color[sig] <- pal_color_a[sig]
  }
}

# Add signature descriptions
sigtab <- read_excel(paste0(path, "sbs_definition_2026.xls"))

rownames(sigtab) <- sigtab$SBS

sigs <- sapply(
  sigs,
  function(s) {
    paste0(s, "\n(", sigtab[s, 2], ")")
  }
)

colnames(out_scatter)[-c(1:4)] <- sapply(
  colnames(out_scatter)[-c(1:4)],
  function(s) {
    paste0(s, "\n(", sigtab[s, 2], ")")
  }
)

names(pal_color) <- sigs

# Add sample descriptions
pseudo_names3 <- 1:length(unique(out_scatter$sample))
names(pseudo_names3) <- unique(out_scatter$sample)

names(pseudo_names3) <- paste0(
  names(pseudo_names3),
  "\n(",
  read.table(
    paste0(path, "cancertypes.txt"),
    sep = "\t",
    header = T
  )[, 2],
  ")"
)


# 6. Create the pie-chart scatter plot -----------------------------------------

p <- ggplot() +
  geom_scatterpie(
    aes(x = center2, y = sample3),
    data = out_scatter,
    cols = sigs,
    color = NA
  ) +
  scale_fill_manual(values = pal_color) +
  coord_equal() +
  theme_minimal() +
  labs(
    x = "Center",
    y = "Sample",
    title = "FitMS"
  ) +
  guides(
    fill = guide_legend(
      title = "Signature",
      ncol = 2,
      nrow = 9
    )
  ) +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  theme(
    axis.title.x = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 16),
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(face = "bold", size = 7),
    title = element_text(face = "bold", size = 16),
    axis.text.x = element_text(face = "bold", size = 11),
    axis.text.y = element_text(face = "bold", size = 7)
  ) +
  scale_y_continuous(
    breaks = 1:length(pseudo_names3),
    labels = names(pseudo_names3)
  ) +
  scale_x_continuous(
    breaks = 1:length(pseudo_names2),
    labels = pseudo_names2
  )


















