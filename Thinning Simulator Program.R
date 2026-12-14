#Thinning Simulator of Brushy Ridge Stand 12

stand <- read.csv("BrushyRidge_Stand12.csv", header = TRUE)
stand$Species <- as.factor(stand$Species)

stand$spp.group <- "tolerant"
stand$spp.group[stand$Species== "LITU"] <- "intolerant"
stand$spp.group[stand$Species== "ACRU"] <- "rm"
stand$spp.group[stand$Species== "PIEC"] <- "intolerant"
stand$spp.group[stand$Species== "QUAL"] <- "wo"
stand$spp.group[stand$Species== "QUPR"] <- "co"
stand$spp.group[stand$Species== "QUVE"] <- "bo"
stand$spp.group[stand$Species== "QUCO"] <- "so"

source("01_stand_summary.R")
  # View
  round_tbl(stand_totals)
  round_tbl(by_species)
  round_tbl(by_dbh)
  round_tbl(by_cc)
  round_tbl(ba_spp_dbh)
  round_tbl(cf_spp_dbh)
  
source("02_stand_graphics.R")
  #View
  p1; p2; p3; p3b; p5a; p5b
  
  # Save (uncomment to write PNGs)
  # ggsave("fig1_diam_dist_tpa.png",  p1,  width = 8, height = 5, dpi = 300)
  # ggsave("fig2_species_ba.png",     p2,  width = 8, height = 5, dpi = 300)
  # ggsave("fig3_cc_species_ba.png",  p3,  width = 8, height = 5, dpi = 300)
  # ggsave("fig5_volume_dbh_bf.png",  p5b, width = 8, height = 5, dpi = 300)
  
source("03_thinning.R")
  #View
  p_thin
  # ggsave("fig_thin_summary.png", p_thin, width = 9, height = 5.5, dpi = 300)
  round_tbl(thin_by_group(trees, thin, "Species",  "BA"))
  round_tbl(thin_by_group(trees, thin, "CC",       "BA"))  # check: % removed matches cc_remove
  round_tbl(thin_by_group(trees, thin, "DBHclass", "TPA"))
  
  # Residual stand summaries in the same format as 01_stand_summary.R
  round_tbl(summarize_by(thin$residual, "Species"))
  round_tbl(summarize_by(thin$residual, "DBHclass"))
  round_tbl(summarize_by(thin$residual, "CC"))

source("04_cf_volume.R")    
  