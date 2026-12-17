# ========================================================================
# 02_diversity_plots.R  ·  Day 1 · genetic diversity
# WHEN  : after Day1_guide Part 8 (diversity commands)
# INPUT : results/div_HOL.hwe ... div_ANKW.hwe, results/freq_breed.frq.strat, results/het.het
# OUTPUT: plots d1_07 ... d1_10, results/tables/diversity_table.csv
# HOW   : run one line at a time with Ctrl+Enter (Cmd+Enter on Mac),
#         or the whole script with Ctrl+Shift+Enter
# ========================================================================

# ---- STEP 1. Set the working directory (the course folder) -------------------------
setwd("C:/Users/YourName/Documents/genomics_practical")  # CHANGE to your own folder; use / not \
# setwd("~/genomics_practical")                          # example for Ubuntu or macOS (remove the first #)
getwd()                                                  # prints the folder R is working in now
if (!dir.exists("results")) stop("Wrong folder: there is no 'results' folder here. Fix the setwd() line.")  # safety check

# ---- STEP 2. Install the packages (first time only) and load them ------------------
pkgs <- c("data.table", "ggplot2")  # the packages this script needs
for (p in pkgs) {                                         # go through the packages one by one
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)  # install it only if it is missing
  library(p, character.only = TRUE)                       # load it into this R session
}                                                         # end of the block above

# ---- STEP 3. Output folders, breed names/colours and the save function -------------
dir.create("plots/png", recursive = TRUE, showWarnings = FALSE)       # folder for PNG files (slides)
dir.create("plots/jpg", recursive = TRUE, showWarnings = FALSE)       # folder for JPG files
dir.create("plots/pdf", recursive = TRUE, showWarnings = FALSE)       # folder for PDF files (print, papers)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)  # folder for result tables (.csv)

breed_names   <- c(HOL = "Holstein", GUEL = "Brown Atlas", ZFU = "White Fulani", ANKW = "Ankole")  # breed code -> full name
breed_order   <- c("Holstein", "Brown Atlas", "White Fulani", "Ankole")                             # order on every plot
breed_colours <- c("Holstein" = "#0072B2", "Brown Atlas" = "#D55E00", # one fixed colour per breed (colour-blind safe)
                   "White Fulani" = "#009E73", "Ankole" = "#E69F00")                                 # one fixed colour per breed

add_breed <- function(dt, code_col = "FID") {             # adds a 'breed' column from the breed-code column
  dt <- as.data.table(dt)                                 # make sure the table is a data.table
  dt[, breed := factor(breed_names[as.character(get(code_col))], levels = breed_order)]  # code -> name, fixed order
  dt[]                                                    # return the table
}                                                         # end of the block above

theme_set(theme_bw(base_size = 14))                       # white background and large text for every ggplot

save_plot <- function(p, name, width = 8, height = 6) {   # saves one ggplot as PNG, JPG and PDF
  print(p)                                                # show the plot in the RStudio Plots pane
  ggsave(paste0("plots/png/", name, ".png"), p, width = width, height = height, dpi = 300)  # PNG, 300 dpi
  ggsave(paste0("plots/jpg/", name, ".jpg"), p, width = width, height = height, dpi = 300)  # JPG, 300 dpi
  ggsave(paste0("plots/pdf/", name, ".pdf"), p, width = width, height = height)             # PDF, sharp at any size
  message("Saved ", name, " as .png .jpg .pdf")           # confirmation in the Console
}                                                         # end of the block above

# ---- STEP 4. Observed (Ho) and expected (He) heterozygosity per breed ---------------------
codes <- c("HOL", "GUEL", "ZFU", "ANKW")                  # breed codes = file names div_<code>.hwe
div <- rbindlist(lapply(codes, function(b) {              # read one breed at a time
  h <- fread(paste0("results/div_", b, ".hwe"))[grepl("^ALL", TEST)]  # --hardy output of that breed
  data.table(FID = b,                                     # breed code
             Ho = mean(h$`O(HET)`, na.rm = TRUE),         # Ho = mean observed heterozygosity over SNPs
             He = mean(h$`E(HET)`, na.rm = TRUE))         # He = mean expected heterozygosity (2pq)
}))                                                       # end of the block above
print(div)                                                # one row per breed

# ---- STEP 5. Polymorphic SNPs (PN) and mean MAF per breed ---------------------------------
fs <- fread("results/freq_breed.frq.strat")               # --freq --within: one row per SNP per breed
fs[, maf := pmin(MAF, 1 - MAF)]                           # make sure it is the MINOR allele frequency
pn <- fs[, .(PN_pct   = 100 * mean(maf > 0, na.rm = TRUE),  # % of SNPs with both alleles present
             mean_MAF = mean(maf, na.rm = TRUE)),           # mean minor allele frequency
         by = .(FID = CLST)]                                # per breed (CLST = breed code)
print(pn)                                                 # one row per breed

# ---- STEP 6. Inbreeding coefficient F per animal (from --het) -----------------------------
het <- add_breed(fread("results/het.het"))                # --het: one row per animal, column F
Fb  <- het[, .(n = .N, mean_F = mean(F)), by = FID]       # number of animals and mean F per breed

# ---- STEP 7. One diversity table for the report -------------------------------------------
tab <- add_breed(Reduce(function(a, b) merge(a, b, by = "FID"), list(div, pn, Fb)))  # join the 3 tables by breed
tab <- tab[order(breed), .(breed, n,                      # keep and round the columns we need
                           Ho = round(Ho, 3), He = round(He, 3), # continues the command above
                           PN_pct = round(PN_pct, 1), mean_MAF = round(mean_MAF, 3), # continues the command above
                           mean_F = round(mean_F, 3))]    # continues the command above
print(tab)                                                # the table for your results log
fwrite(tab, "results/tables/diversity_table.csv")         # save it

# ---- STEP 8. Plot: Ho and He side by side ---------------------------------------------------
long <- melt(tab[, .(breed, Ho, He)], id.vars = "breed", variable.name = "measure")  # wide -> long for ggplot
p <- ggplot(long, aes(breed, value, fill = measure)) +    # x = breed, y = heterozygosity
  geom_col(position = position_dodge(0.8), width = 0.7) + # Ho and He bars next to each other
  geom_text(aes(label = sprintf("%.3f", value)),          # the value on each bar
            position = position_dodge(0.8), vjust = -0.4, size = 3.5) + # value label above each bar
  scale_fill_manual(values = c(Ho = "grey60", He = "#276B4E")) +  # colours for Ho and He
  labs(x = NULL, y = "Heterozygosity", fill = NULL,       # labels
       title = "Observed (Ho) and expected (He) heterozygosity per breed") # title of the plot
save_plot(p, "d1_07_Ho_He", 8, 5)                         # save as png, jpg, pdf

# ---- STEP 9. Plot: % polymorphic SNPs -------------------------------------------------------
p <- ggplot(tab, aes(breed, PN_pct, fill = breed)) +      # x = breed, y = % polymorphic SNPs
  geom_col(width = 0.7) +                                 # one bar per breed
  geom_text(aes(label = sprintf("%.1f%%", PN_pct)), vjust = -0.4) +  # the % on each bar
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = "% of SNPs polymorphic", title = "Polymorphic SNPs per breed")  # labels
save_plot(p, "d1_08_polymorphic_snps", 7, 5)              # save as png, jpg, pdf

# ---- STEP 10. Plot: MAF spectrum inside each breed ------------------------------------------
fs <- add_breed(fs, "CLST")                               # add the breed name
p <- ggplot(fs[!is.na(maf)], aes(maf, fill = breed)) +    # x = MAF inside the breed
  geom_histogram(bins = 25, colour = "white") +           # how many SNPs at each MAF
  facet_wrap(~ breed) +                                   # one panel per breed
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = "Minor allele frequency inside the breed", y = "SNPs",  # labels
       title = "Allele frequency spectrum per breed")     # title of the plot
save_plot(p, "d1_09_maf_per_breed", 9, 6)                 # save as png, jpg, pdf

# ---- STEP 11. Plot: inbreeding F per animal -------------------------------------------------
p <- ggplot(het, aes(breed, F, fill = breed)) +           # x = breed, y = F of each animal
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +         # box = middle 50% of the animals
  geom_jitter(width = 0.15, size = 1.5) +                 # one dot per animal
  geom_hline(yintercept = 0, linetype = 2) +              # F = 0: as heterozygous as expected
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = "F (from --het)", title = "Inbreeding coefficient F per animal",  # labels
       subtitle = "F > 0: more homozygous than expected · F < 0: more heterozygous") # subtitle of the plot
save_plot(p, "d1_10_F_het", 8, 5)                         # save as png, jpg, pdf
