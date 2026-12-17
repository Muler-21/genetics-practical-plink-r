# ========================================================================
# 01_qc_plots.R  ·  Day 1 · quality control plots
# WHEN  : after Day1_guide Part 7 (PLINK quality control)
# INPUT : results/raw.imiss, raw.frq, raw.hwe, raw_breed.lmiss, hwe_HOL/GUEL/ZFU.hwe,
#         results/breeds4, qc1_geno, qc2_mind, qc3_maf, breeds4_qc (.fam/.bim)
# OUTPUT: plots d1_01 ... d1_06, results/tables/qc_table.csv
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

# ---- STEP 4. Missing genotypes per animal (filter --mind 0.10) ------------------------
imiss <- add_breed(fread("results/raw.imiss"))           # PLINK --missing: one row per animal
p <- ggplot(imiss, aes(breed, F_MISS, colour = breed)) + # x = breed, y = share of SNPs missing
  geom_jitter(width = 0.2, size = 2.5) +                 # one dot per animal, spread sideways
  geom_hline(yintercept = 0.10, colour = "red", linetype = 2, linewidth = 0.8) +  # the --mind 0.10 threshold
  scale_colour_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = "Proportion of SNPs missing",       # axis label
       title = "Missing genotypes per animal, before QC",  # title
       subtitle = "Red line = --mind 0.10")              # subtitle
save_plot(p, "d1_01_missing_per_animal", 8, 5)           # save as png, jpg, pdf (8 x 5 inches)
imiss[, .(animals = .N,                                  # number of animals per breed
          mean_missing = round(mean(F_MISS), 3),         # mean missing rate per breed
          above_0.10 = sum(F_MISS > 0.10)), by = breed]  # animals that --mind 0.10 would remove

# ---- STEP 5. Missing genotypes per SNP in each breed (shows the chip versions) ---------
lmb <- add_breed(fread("results/raw_breed.lmiss"), "CLST")  # PLINK --missing --within: one row per SNP per breed
p <- ggplot(lmb, aes(F_MISS)) +                          # x = share of animals missing that SNP
  geom_histogram(bins = 40, fill = "grey40") +           # how many SNPs at each missing rate
  geom_vline(xintercept = 0.10, colour = "red", linetype = 2, linewidth = 0.8) +  # the --geno 0.10 threshold
  facet_wrap(~ breed, scales = "free_y") +               # one panel per breed
  labs(x = "Proportion of animals missing", y = "SNPs",  # axis labels
       title = "Missing genotypes per SNP, in each breed",  # title
       subtitle = "SNPs at 1.0 = never genotyped in that breed (other chip version)")  # subtitle
save_plot(p, "d1_02_missing_per_snp_breed", 10, 6)       # save as png, jpg, pdf
lmb[, .(SNPs_never_typed = sum(F_MISS == 1)), by = breed]  # SNPs missing in every animal of the breed

# ---- STEP 6. Minor allele frequency spectrum (filter --maf 0.05) ------------------------
frq <- fread("results/raw.frq")                          # PLINK --freq: one row per SNP
p <- ggplot(frq, aes(MAF)) +                             # x = minor allele frequency
  geom_histogram(bins = 50, fill = "grey40") +           # how many SNPs at each MAF
  geom_vline(xintercept = 0.05, colour = "red", linetype = 2, linewidth = 0.8) +  # the --maf 0.05 threshold
  labs(x = "Minor allele frequency (all 4 breeds)", y = "SNPs",  # axis labels
       title = "Allele frequency spectrum", subtitle = "Red line = --maf 0.05")  # titles
save_plot(p, "d1_03_maf_spectrum", 8, 5)                 # save as png, jpg, pdf
frq[, .(monomorphic = sum(MAF == 0, na.rm = TRUE), below_0.05 = sum(MAF < 0.05, na.rm = TRUE))]  # SNPs --maf would remove

# ---- STEP 7. HWE: all breeds pooled against each breed alone -----------------------------
# PLINK writes TEST = "ALL(NP)" when animals have no phenotype, so we keep rows starting with "ALL"
hwe <- rbind(                                             # stack the tables below into one table
  fread("results/raw.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "All breeds pooled")],  # 4 breeds together
  fread("results/hwe_HOL.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "Holstein")],       # Holstein alone
  fread("results/hwe_GUEL.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "Brown Atlas")],   # Brown Atlas alone
  fread("results/hwe_ZFU.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "White Fulani")]    # White Fulani alone
)[!is.na(P)]                                             # drop SNPs without a p-value
if (nrow(hwe) == 0) stop("No HWE rows read: check results/raw.hwe and results/hwe_*.hwe")  # safety check
hwe[, set := factor(set, levels = c("All breeds pooled", "Holstein", "Brown Atlas", "White Fulani"))]  # panel order
p <- ggplot(hwe, aes(-log10(P))) +                       # x = -log10(p): bigger = stronger deviation
  geom_histogram(bins = 60, fill = "grey40") +           # how many SNPs at each p-value
  geom_vline(xintercept = 6, colour = "red", linetype = 2, linewidth = 0.8) +  # p = 1e-6 -> -log10 = 6
  facet_wrap(~ set, scales = "free_y") +                 # one panel per set
  labs(x = "-log10(HWE p-value)", y = "SNPs",            # axis labels
       title = "HWE test: breeds pooled against each breed",  # title
       subtitle = "Right of the red line = p < 1e-6 (would be removed)")  # subtitle
save_plot(p, "d1_04_hwe_pooled_vs_breed", 10, 6)         # save as png, jpg, pdf
hwe[, .(SNPs_p_below_1e6 = sum(P < 1e-6)), by = set]     # pooled gives many more failures (Wahlund effect)

# ---- STEP 8. QC table: animals and SNPs left after each step ------------------------------
steps <- c("Start" = "breeds4", "--geno 0.10" = "qc1_geno", "--mind 0.10" = "qc2_mind", # QC step name = PLINK file it produced
           "--maf 0.05" = "qc3_maf", "HWE per breed" = "breeds4_qc")  # step name = PLINK file name
qc <- rbindlist(lapply(names(steps), function(s) data.table(         # one row per QC step
  step    = s,                                                        # name of the step
  animals = nrow(fread(paste0("results/", steps[[s]], ".fam"), header = FALSE)),  # rows in .fam = animals
  SNPs    = nrow(fread(paste0("results/", steps[[s]], ".bim"), header = FALSE))))) # rows in .bim = SNPs
qc[, `:=`(animals_removed = shift(animals) - animals,                 # animals lost at this step
          SNPs_removed    = shift(SNPs) - SNPs)]                      # SNPs lost at this step
print(qc)                                                             # show the table
fwrite(qc, "results/tables/qc_table.csv")                             # save it for the report

qc[, step := factor(step, levels = step)]                # keep the steps in their real order
p <- ggplot(qc, aes(step, SNPs, group = 1)) +            # x = QC step, y = SNPs left
  geom_line(colour = "grey50") +                         # line joining the steps
  geom_point(size = 3, colour = "#276B4E") +             # one point per step
  geom_text(aes(label = format(SNPs, big.mark = ",")), vjust = -1) +  # the number above each point
  scale_y_continuous(limits = c(0, max(qc$SNPs) * 1.1)) +  # y axis from 0, room for labels
  labs(x = NULL, y = "SNPs remaining", title = "SNPs remaining after each QC step")  # labels
save_plot(p, "d1_05_qc_steps", 9, 5)                     # save as png, jpg, pdf

# ---- STEP 9. Animals per breed after QC ------------------------------------------------------
fam <- add_breed(fread("results/breeds4_qc.fam", header = FALSE, # read the clean .fam file and add the breed name
                       col.names = c("FID", "IID", "PAT", "MAT", "SEX", "PHENO")))  # the clean .fam file
p <- ggplot(fam, aes(breed, fill = breed)) +             # x = breed
  geom_bar() +                                           # bar height = number of animals
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.4) +  # the count on each bar
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = "Animals", title = "Animals per breed after QC")  # labels
save_plot(p, "d1_06_animals_per_breed", 7, 5)            # save as png, jpg, pdf
