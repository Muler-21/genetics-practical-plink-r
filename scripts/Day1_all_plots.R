# ==========================================================================================
# Day1_all_plots.R  ·  ALL Day 1 plots in ONE script: QC, diversity, LD pruning, PCA
# Uses only the PLINK files you already have in results/:
#   raw.imiss, raw.lmiss, raw.frq, raw.hwe, raw_breed.lmiss, hwe_HOL/GUEL/ZFU.hwe, hwe_fail.txt,
#   breeds4 / qc1_geno / qc2_mind / qc3_maf / breeds4_qc / pruned (.fam .bim),
#   freq_breed.frq.strat, het.het, prune.prune.in, prune.prune.out, pca.eigenvec, pca.eigenval
# Output: plots/png, plots/jpg, plots/pdf (300 dpi) and results/tables/*.csv
# Run one line with Ctrl+Enter, or everything with Ctrl+Shift+Enter
# ==========================================================================================


# ==== PART 0. SETUP ======================================================================

# ---- 0.1 Working directory (the folder that CONTAINS results/) ----------------------------
setwd("C:/Users/YourName/Documents/genomics_practical")  # CHANGE to your own folder; use / not \
# setwd("~/genomics_practical")                          # example for Ubuntu or macOS (remove the first #)
getwd()                                                   # prints the folder R is working in now
if (!dir.exists("results")) stop("No 'results' folder here: fix the setwd() line")  # stops if the folder is wrong

# ---- 0.2 Packages: install only if missing, then load ---------------------------------------
pkgs <- c("data.table", "ggplot2")                        # data.table = fast reading, ggplot2 = plots
for (p in pkgs) {                                         # go through the packages one by one
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)  # install it the first time only
  library(p, character.only = TRUE)                       # load it
}                                                         # end of the block above

# ---- 0.3 Output folders -------------------------------------------------------------------
dir.create("plots/png", recursive = TRUE, showWarnings = FALSE)       # PNG files (slides)
dir.create("plots/jpg", recursive = TRUE, showWarnings = FALSE)       # JPG files
dir.create("plots/pdf", recursive = TRUE, showWarnings = FALSE)       # PDF files (print, papers)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)  # tables (.csv)

# ---- 0.4 Breed names, order, colours and ancestry ------------------------------------------
breed_names   <- c(HOL = "Holstein", GUEL = "Brown Atlas", ZFU = "White Fulani", ANKW = "Ankole")  # code -> name
breed_order   <- c("Holstein", "Brown Atlas", "White Fulani", "Ankole")                             # order on plots
breed_colours <- c("Holstein" = "#0072B2", "Brown Atlas" = "#D55E00", # one fixed colour per breed (colour-blind safe)
                   "White Fulani" = "#009E73", "Ankole" = "#E69F00")                                 # one colour per breed
breed_group   <- c("Holstein" = "European taurine", "Brown Atlas" = "North African taurine", # ancestry of each breed (used for point shapes)
                   "White Fulani" = "West African zebu", "Ankole" = "East African sanga")           # ancestry

add_breed <- function(dt, code_col = "FID") {             # adds a 'breed' column from a breed-code column
  dt <- as.data.table(dt)                                 # make sure it is a data.table
  dt[, breed := factor(breed_names[as.character(get(code_col))], levels = breed_order)]  # code -> name, fixed order
  dt[]                                                    # return the table
}                                                         # end of the block above

theme_set(theme_bw(base_size = 14))                       # white background, large text, for all plots

# ---- 0.5 Save function: every plot as PNG + JPG (300 dpi) + PDF -----------------------------
save_plot <- function(p, name, width = 8, height = 6) {   # p = ggplot, name = file name without extension
  print(p)                                                # show it in the Plots pane
  ggsave(paste0("plots/png/", name, ".png"), p, width = width, height = height, dpi = 300)  # PNG 300 dpi
  ggsave(paste0("plots/jpg/", name, ".jpg"), p, width = width, height = height, dpi = 300)  # JPG 300 dpi
  ggsave(paste0("plots/pdf/", name, ".pdf"), p, width = width, height = height)             # PDF (vector)
  message("Saved ", name, " (.png .jpg .pdf)")            # confirmation in the Console
}                                                         # end of the block above

read_bim <- function(f) fread(f, header = FALSE, col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))  # reads a .bim
read_fam <- function(f) fread(f, header = FALSE, col.names = c("FID", "IID", "PAT", "MAT", "SEX", "PHENO"))  # reads a .fam


# ==== PART 1. QUALITY CONTROL (before filtering) ==========================================

# ---- 1.1 Missing genotypes per animal (--mind 0.10) ------------------------------------------
imiss <- add_breed(fread("results/raw.imiss"))           # one row per animal: N_MISS, N_GENO, F_MISS
p <- ggplot(imiss, aes(breed, F_MISS, colour = breed)) + # x = breed, y = share of SNPs missing
  geom_jitter(width = 0.2, size = 2.5) +                 # one dot per animal
  geom_hline(yintercept = 0.10, colour = "red", linetype = 2, linewidth = 0.8) +  # --mind 0.10 threshold
  scale_colour_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = "Proportion of SNPs missing",       # axis label
       title = "Missing genotypes per animal (before QC)", # title of the plot
       subtitle = "Red line = --mind 0.10; ZFU and ANKW are high because of the chip version") # subtitle of the plot
save_plot(p, "d1_01_missing_per_animal", 8, 5)           # save it
imiss_tab <- imiss[, .(animals = .N,                     # animals per breed
                       mean_F_MISS = round(mean(F_MISS), 4),  # mean missing rate
                       above_0.10 = sum(F_MISS > 0.10)), by = breed][order(breed)]  # animals --mind would remove
print(imiss_tab)                                          # show the table
fwrite(imiss_tab, "results/tables/missing_per_animal.csv")  # save it

# ---- 1.2 Missing genotypes per SNP, all animals (--geno 0.10) --------------------------------
lmiss <- fread("results/raw.lmiss")                       # one row per SNP: N_MISS, N_GENO, F_MISS
p <- ggplot(lmiss, aes(F_MISS)) +                         # x = share of animals missing the SNP
  geom_histogram(bins = 50, fill = "grey40") +            # number of SNPs at each missing rate
  geom_vline(xintercept = 0.10, colour = "red", linetype = 2, linewidth = 0.8) +  # --geno 0.10 threshold
  labs(x = "Proportion of animals missing", y = "SNPs",   # axis labels
       title = "Missing genotypes per SNP (all 108 animals)", # title of the plot
       subtitle = "Peak near 0.23 = SNPs absent from the ZFU + ANKW chip (25 of 108 animals)") # subtitle of the plot
save_plot(p, "d1_02_missing_per_snp", 8, 5)               # save it
cat("SNPs above --geno 0.10:", sum(lmiss$F_MISS > 0.10), "\n")  # SNPs --geno will remove

# ---- 1.3 Missing genotypes per SNP inside each breed (shows the chip versions) ---------------
lmb <- add_breed(fread("results/raw_breed.lmiss"), "CLST")  # one row per SNP per breed (CLST = breed)
p <- ggplot(lmb, aes(F_MISS)) +                           # x = share of the breed missing the SNP
  geom_histogram(bins = 40, fill = "grey40") +            # number of SNPs at each missing rate
  facet_wrap(~ breed, scales = "free_y") +                # one panel per breed
  labs(x = "Proportion of animals missing (inside the breed)", y = "SNPs", # axis labels and title
       title = "Missing genotypes per SNP in each breed", # title of the plot
       subtitle = "Bars at 1.0 = SNPs never genotyped in that breed") # subtitle of the plot
save_plot(p, "d1_03_missing_per_snp_breed", 10, 6)        # save it
never <- lmb[, .(SNPs_never_typed = sum(F_MISS == 1)), by = breed][order(breed)]  # chip-gap SNPs per breed
print(never)                                              # ZFU and ANKW about 6,870
p <- ggplot(never, aes(breed, SNPs_never_typed, fill = breed)) +  # one bar per breed
  geom_col(width = 0.7) +                                 # bars
  geom_text(aes(label = format(SNPs_never_typed, big.mark = ",")), vjust = -0.4) +  # number on top
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours
  labs(x = NULL, y = "SNPs never genotyped", title = "SNPs missing in EVERY animal of the breed") # axis labels and title
save_plot(p, "d1_04_snps_never_typed", 7, 5)              # save it

# ---- 1.4 Minor allele frequency spectrum (--maf 0.05) ----------------------------------------
frq <- fread("results/raw.frq")                           # one row per SNP: A1, A2, MAF, NCHROBS
p <- ggplot(frq, aes(MAF)) +                              # x = minor allele frequency
  geom_histogram(bins = 50, fill = "grey40") +            # number of SNPs at each MAF
  geom_vline(xintercept = 0.05, colour = "red", linetype = 2, linewidth = 0.8) +  # --maf 0.05 threshold
  labs(x = "Minor allele frequency (4 breeds together)", y = "SNPs", # axis labels and title
       title = "Allele frequency spectrum (before QC)", subtitle = "Red line = --maf 0.05") # title of the plot
save_plot(p, "d1_05_maf_spectrum", 8, 5)                  # save it
frq[, .(monomorphic = sum(MAF == 0, na.rm = TRUE),        # SNPs with only one allele
        MAF_below_0.05 = sum(MAF < 0.05, na.rm = TRUE))]  # SNPs --maf 0.05 removes

# ---- 1.5 HWE: breeds pooled against each breed alone ------------------------------------------
# TEST is "ALL(NP)" when there is no phenotype, so keep rows that START with "ALL"
hwe <- rbind(                                             # stack the tables below into one table
  fread("results/raw.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "All breeds pooled")],  # 4 breeds together
  fread("results/hwe_HOL.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "Holstein")],       # inside Holstein
  fread("results/hwe_GUEL.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "Brown Atlas")],   # inside Brown Atlas
  fread("results/hwe_ZFU.hwe")[grepl("^ALL", TEST), .(SNP, P, set = "White Fulani")]    # inside White Fulani
)[!is.na(P)]                                              # drop SNPs without a p-value
hwe[, set := factor(set, levels = c("All breeds pooled", "Holstein", "Brown Atlas", "White Fulani"))]  # panel order
p <- ggplot(hwe, aes(-log10(P))) +                        # x = -log10(p): larger = stronger deviation
  geom_histogram(bins = 60, fill = "grey40") +            # number of SNPs
  geom_vline(xintercept = 6, colour = "red", linetype = 2, linewidth = 0.8) +  # p = 1e-6
  facet_wrap(~ set, scales = "free") +                    # one panel per set
  labs(x = "-log10(HWE p-value)", y = "SNPs",             # axis labels and title
       title = "Hardy-Weinberg test: pooled breeds against each breed", # title of the plot
       subtitle = "Right of red line = p < 1e-6. Pooled = Wahlund effect, not errors") # subtitle of the plot
save_plot(p, "d1_06_hwe_pooled_vs_breed", 10, 6)          # save it
hwe_tab <- hwe[, .(SNPs_tested = .N, p_below_1e6 = sum(P < 1e-6)), by = set]  # failures per set
print(hwe_tab)                                            # pooled >> within breed
fwrite(hwe_tab, "results/tables/hwe_failures.csv")        # save it
cat("SNPs removed for HWE (hwe_fail.txt):",               # print the result in the Console
    length(readLines("results/hwe_fail.txt")), "\n")      # number of SNPs in your exclude list


# ==== PART 2. QC SUMMARY ===================================================================

# ---- 2.1 Animals and SNPs left after each step ------------------------------------------------
steps <- c("Start" = "breeds4", "--geno 0.10" = "qc1_geno", "--mind 0.10" = "qc2_mind", # QC step name = PLINK file it produced
           "--maf 0.05" = "qc3_maf", "HWE per breed" = "breeds4_qc")  # step label = PLINK file name
qc <- rbindlist(lapply(names(steps), function(s) data.table(          # one row per step
  step    = s,                                                        # step label
  animals = nrow(read_fam(paste0("results/", steps[[s]], ".fam"))),   # rows in .fam = animals
  SNPs    = nrow(read_bim(paste0("results/", steps[[s]], ".bim"))))))  # rows in .bim = SNPs
qc[, `:=`(animals_removed = shift(animals) - animals,                 # animals lost at this step
          SNPs_removed    = shift(SNPs) - SNPs)]                      # SNPs lost at this step
print(qc)                                                             # the QC table for the report
fwrite(qc, "results/tables/qc_table.csv")                             # save it
qc[, step := factor(step, levels = step)]                             # keep the real order
p <- ggplot(qc, aes(step, SNPs, group = 1)) +                         # x = step, y = SNPs left
  geom_line(colour = "grey50") +                                      # line between steps
  geom_point(size = 3, colour = "#276B4E") +                          # one point per step
  geom_text(aes(label = format(SNPs, big.mark = ",")), vjust = -1) +  # number above each point
  scale_y_continuous(limits = c(0, max(qc$SNPs) * 1.1)) +             # start at 0, room for labels
  labs(x = NULL, y = "SNPs remaining", title = "SNPs remaining after each QC step") # axis labels and title
save_plot(p, "d1_07_qc_steps", 9, 5)                                  # save it

# ---- 2.2 Animals per breed after QC ------------------------------------------------------------
fam <- add_breed(read_fam("results/breeds4_qc.fam"))      # the clean animals
p <- ggplot(fam, aes(breed, fill = breed)) +              # x = breed
  geom_bar(width = 0.7) +                                 # bar = number of animals
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.4) +  # count on each bar
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours
  labs(x = NULL, y = "Animals", title = "Animals per breed after QC") # axis labels and title
save_plot(p, "d1_08_animals_per_breed", 7, 5)             # save it

# ---- 2.3 SNPs per chromosome after QC ------------------------------------------------------------
bim <- read_bim("results/breeds4_qc.bim")                 # the clean SNPs
p <- ggplot(bim[, .N, by = CHR], aes(factor(CHR), N)) +   # x = chromosome, y = SNPs
  geom_col(fill = "#276B4E") +                            # one bar per chromosome
  labs(x = "Chromosome", y = "SNPs", title = "SNPs per chromosome after QC") # axis labels and title
save_plot(p, "d1_09_snps_per_chromosome", 10, 5)          # save it


# ==== PART 3. GENETIC DIVERSITY ============================================================

# ---- 3.1 Read the per-breed allele frequencies and the LD-pruned SNP list ------------------------
fs <- add_breed(fread("results/freq_breed.frq.strat"), "CLST")  # one row per SNP per breed: MAF, NCHROBS
fs[, p1 := MAF]                                           # MAF column here = frequency of A1 in that breed
fs[, maf := pmin(p1, 1 - p1)]                             # minor allele frequency inside the breed
fs[, He := NCHROBS / (NCHROBS - 1) * 2 * p1 * (1 - p1)]   # expected heterozygosity 2pq, corrected for small n (Nei)
pruned_snps <- readLines("results/prune.prune.in")        # SNPs kept by LD pruning (used by --het)

# ---- 3.2 Observed heterozygosity and F per animal (het.het, on the pruned SNPs) -------------------
het <- add_breed(fread("results/het.het"))                # O(HOM), E(HOM), N(NM), F per animal
het[, Ho := 1 - `O(HOM)` / `N(NM)`]                       # Ho = share of genotyped SNPs that are heterozygous
# Note: E(HOM) and F come from the frequencies of ALL animals together, so F is relative to the 4-breed pool

# ---- 3.3 Diversity table per breed --------------------------------------------------------------
div <- merge(                                             # join the tables below by breed
  fs[, .(PN_pct   = round(100 * mean(maf > 0, na.rm = TRUE), 1),     # % polymorphic SNPs (all clean SNPs)
         mean_MAF = round(mean(maf, na.rm = TRUE), 3)), by = breed],  # mean MAF (all clean SNPs)
  fs[SNP %in% pruned_snps, .(He = round(mean(He, na.rm = TRUE), 3)), by = breed],  # He on the pruned SNPs
  by = "breed")                                           # column used to join the tables
div <- merge(div, het[, .(n = .N,                                     # animals
                          Ho = round(mean(Ho), 3),                    # mean Ho on the pruned SNPs
                          mean_F = round(mean(F), 3)), by = breed],   # mean F
             by = "breed")[order(breed)]                  # column used to join the tables
div <- div[, .(breed, n, Ho, He, PN_pct, mean_MAF, mean_F)]           # column order for the report
print(div)                                                             # the diversity table
fwrite(div, "results/tables/diversity_table.csv")                      # save it

# ---- 3.4 Ho and He per breed -----------------------------------------------------------------------
long <- melt(div[, .(breed, Ho, He)], id.vars = "breed", variable.name = "measure")  # long format for ggplot
p <- ggplot(long, aes(breed, value, fill = measure)) +    # x = breed, y = heterozygosity
  geom_col(position = position_dodge(0.8), width = 0.7) + # Ho and He side by side
  geom_text(aes(label = sprintf("%.3f", value)), position = position_dodge(0.8), # value label above each bar
            vjust = -0.4, size = 3.5) +                   # value on each bar
  scale_fill_manual(values = c(Ho = "grey60", He = "#276B4E")) +  # colours
  labs(x = NULL, y = "Heterozygosity (LD-pruned SNPs)", fill = NULL, # axis labels and title
       title = "Observed (Ho) and expected (He) heterozygosity", # title of the plot
       subtitle = "Ho < He: inbreeding or substructure · chip favours taurine breeds") # subtitle of the plot
save_plot(p, "d1_10_Ho_He", 8, 5)                         # save it

# ---- 3.5 Polymorphic SNPs per breed ------------------------------------------------------------------
p <- ggplot(div, aes(breed, PN_pct, fill = breed)) +      # x = breed, y = % polymorphic
  geom_col(width = 0.7) +                                 # bars
  geom_text(aes(label = sprintf("%.1f%%", PN_pct)), vjust = -0.4) +  # % on each bar
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours
  scale_y_continuous(limits = c(0, 105)) +                # room for the labels
  labs(x = NULL, y = "% of SNPs polymorphic", title = "Polymorphic SNPs per breed (PN)", # axis labels and title
       subtitle = "Ankole: only 5 animals, so rare alleles are easily missed") # subtitle of the plot
save_plot(p, "d1_11_polymorphic_snps", 7, 5)              # save it

# ---- 3.6 MAF spectrum inside each breed ------------------------------------------------------------
p <- ggplot(fs[!is.na(maf)], aes(maf, fill = breed)) +    # x = MAF inside the breed
  geom_histogram(bins = 25, colour = "white") +           # number of SNPs at each MAF
  facet_wrap(~ breed, scales = "free_y") +                # one panel per breed
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours
  labs(x = "Minor allele frequency inside the breed", y = "SNPs", # axis labels and title
       title = "Allele frequency spectrum per breed", subtitle = "Bar at 0 = SNPs fixed in that breed") # title of the plot
save_plot(p, "d1_12_maf_per_breed", 9, 6)                 # save it

# ---- 3.7 Inbreeding coefficient F per animal -----------------------------------------------------------
p <- ggplot(het, aes(breed, F, fill = breed)) +           # x = breed, y = F per animal
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +         # box = middle 50% of animals
  geom_jitter(width = 0.15, size = 1.8) +                 # one dot per animal
  geom_hline(yintercept = 0, linetype = 2) +              # F = 0: as expected from the pooled frequencies
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours
  labs(x = NULL, y = "F (plink --het)", title = "Inbreeding coefficient F per animal", # axis labels and title
       subtitle = "F > 0 more homozygous than expected · F < 0 more heterozygous") # subtitle of the plot
save_plot(p, "d1_13_F_het", 8, 5)                         # save it

# ---- 3.8 Ho per animal ----------------------------------------------------------------------------------
p <- ggplot(het, aes(breed, Ho, fill = breed)) +          # x = breed, y = Ho per animal
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +         # box per breed
  geom_jitter(width = 0.15, size = 1.8) +                 # one dot per animal
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours
  labs(x = NULL, y = "Observed heterozygosity", title = "Observed heterozygosity per animal") # axis labels and title
save_plot(p, "d1_14_Ho_per_animal", 8, 5)                 # save it


# ==== PART 4. LD PRUNING ===================================================================

# ---- 4.1 SNPs kept and removed by --indep-pairwise 50 5 0.2 ------------------------------------------
n_in  <- length(readLines("results/prune.prune.in"))      # SNPs kept (roughly independent)
n_out <- length(readLines("results/prune.prune.out"))     # SNPs removed (r2 > 0.2 with a neighbour)
cat("LD pruning: kept", n_in, " removed", n_out, "\n")    # print both
pr <- merge(bim[, .(before = .N), by = CHR],                         # SNPs per chromosome before pruning
            read_bim("results/pruned.bim")[, .(after = .N), by = CHR],  # SNPs per chromosome after pruning
            by = "CHR")                                   # column used to join the tables
pr_long <- melt(pr, id.vars = "CHR", variable.name = "set", value.name = "SNPs")  # long format
p <- ggplot(pr_long, aes(factor(CHR), SNPs, fill = set)) +  # x = chromosome
  geom_col(position = "dodge") +                          # before and after side by side
  scale_fill_manual(values = c(before = "grey70", after = "#276B4E")) +  # colours
  labs(x = "Chromosome", y = "SNPs", fill = NULL,         # axis labels and title
       title = sprintf("LD pruning: %s SNPs kept, %s removed", # title of the plot
                       format(n_in, big.mark = ","), format(n_out, big.mark = ","))) # continues the command above
save_plot(p, "d1_15_ld_pruning", 11, 5)                   # save it


# ==== PART 5. PCA =========================================================================

# ---- 5.1 Read the PCA output --------------------------------------------------------------------------
pca <- fread("results/pca.eigenvec", header = FALSE)      # FID, IID, PC1 ... PC20 (no header)
setnames(pca, c("FID", "IID", paste0("PC", 1:(ncol(pca) - 2))))  # name the columns
pca <- add_breed(pca)                                     # add the breed name
pca[, group := breed_group[as.character(breed)]]          # add the ancestry (point shape)
eigval <- scan("results/pca.eigenval")                    # variance of each PC
pve <- 100 * eigval / sum(eigval)                         # % of variance (of the 20 PCs computed)
lab <- function(i) sprintf("PC%d (%.1f%%)", i, pve[i])    # axis label like "PC1 (35.2%)"
print(round(pve, 1))                                      # % per PC

# ---- 5.2 PC1 against PC2 --------------------------------------------------------------------------------
p12 <- ggplot(pca, aes(PC1, PC2, colour = breed, shape = group)) +  # one point per animal
  geom_point(size = 3.5, alpha = 0.85) +                  # points
  scale_colour_manual(values = breed_colours) +           # breed colours
  labs(x = lab(1), y = lab(2), colour = "Breed", shape = "Ancestry", # axis labels and title
       title = "PCA of four cattle breeds (LD-pruned SNPs)") # title of the plot
save_plot(p12, "d1_16_pca_pc1_pc2", 9, 6)                 # save it

# ---- 5.3 PC1 against PC2 with a 95% ellipse per breed -------------------------------------------------------
p <- p12 + stat_ellipse(aes(group = breed), level = 0.95, linetype = 2, show.legend = FALSE) +  # ellipse per breed
  labs(subtitle = "Dashed = 95% ellipse of each breed")   # subtitle of the plot
save_plot(p, "d1_17_pca_pc1_pc2_ellipse", 9, 6)           # save it

# ---- 5.4 PC1 vs PC3 and PC2 vs PC3 ---------------------------------------------------------------------------
save_plot(p12 + aes(PC1, PC3) + labs(y = lab(3), title = "PCA: PC1 against PC3"), # same PCA plot with PC1 and PC3
          "d1_18_pca_pc1_pc3", 9, 6)                      # same plot, other axes
save_plot(p12 + aes(PC2, PC3) + labs(x = lab(2), y = lab(3), title = "PCA: PC2 against PC3"), # same PCA plot with PC2 and PC3
          "d1_19_pca_pc2_pc3", 9, 6)                      # same plot, other axes

# ---- 5.5 Scree plot ----------------------------------------------------------------------------------------------
scree <- data.table(PC = seq_along(pve), pve = pve)       # PC number and its %
p <- ggplot(scree, aes(factor(PC), pve)) +                # x = PC, y = %
  geom_col(fill = "grey45") +                             # one bar per PC
  geom_text(aes(label = sprintf("%.1f", pve)), vjust = -0.4, size = 3) +  # % on each bar
  labs(x = "Principal component", y = "% of variance (of 20 PCs)", # axis labels and title
       title = "Scree plot: how much each PC explains")   # title of the plot
save_plot(p, "d1_20_pca_scree", 9, 5)                     # save it

# ---- 5.6 Animals far from their own breed (possible mislabels or crossbreds) --------------------------------------
pca[, dist := sqrt((PC1 - mean(PC1))^2 + (PC2 - mean(PC2))^2), by = breed]  # distance to the breed centre
out <- pca[order(-dist)][1:5, .(FID, IID, breed, PC1 = round(PC1, 3), # the 5 animals furthest from their breed centre
                               PC2 = round(PC2, 3), dist = round(dist, 3))]  # 5 furthest animals
print(out)                                                # check these animals
fwrite(out, "results/tables/pca_outliers.csv")            # save the list

# ==== PART 6. MORE PLOTS ON Ho AND He ======================================================
# Uses objects made above: div (breed table), het (per animal), fs (per SNP per breed), bim (positions)

# ---- 6.1 Dumbbell: Ho and He of each breed joined by a line, with F_IS = 1 - Ho/He -------------
div[, FIS := round(1 - Ho / He, 3)]                       # F_IS > 0: fewer heterozygotes than expected
p <- ggplot(div, aes(y = breed)) +                        # one row per breed
  geom_segment(aes(x = Ho, xend = He, yend = breed), colour = "grey60", linewidth = 1.5) +  # gap between Ho and He
  geom_point(aes(x = Ho, colour = "Ho (observed)"), size = 5) +   # observed heterozygosity
  geom_point(aes(x = He, colour = "He (expected)"), size = 5) +   # expected heterozygosity
  geom_text(aes(x = pmax(Ho, He), label = paste0("F_IS = ", FIS)), hjust = -0.25, size = 4) +  # F_IS label
  scale_colour_manual(values = c("Ho (observed)" = "grey40", "He (expected)" = "#276B4E")) +   # colours
  scale_y_discrete(limits = rev(breed_order)) +           # Holstein at the top
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.25))) +  # room for the labels
  labs(x = "Heterozygosity (LD-pruned SNPs)", y = NULL, colour = NULL, # axis labels and title
       title = "Observed against expected heterozygosity", # title of the plot
       subtitle = "Length of the grey bar = heterozygote deficit (F_IS)") # subtitle of the plot
save_plot(p, "d1_21_Ho_He_dumbbell", 9, 5)                # save it
fwrite(div, "results/tables/diversity_table.csv")         # save the table again, now with F_IS

# ---- 6.2 Ho of every animal against the He of its breed --------------------------------------------
p <- ggplot(het, aes(breed, Ho, fill = breed)) +          # x = breed, y = Ho per animal
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +         # box per breed
  geom_jitter(width = 0.15, size = 1.6) +                 # one dot per animal
  geom_point(data = div, aes(breed, He), shape = 23, size = 5, # red diamond = He of the breed
             fill = "red", inherit.aes = FALSE) +         # red diamond = He of the breed
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours
  labs(x = NULL, y = "Heterozygosity", title = "Ho of each animal and He of its breed", # axis labels and title
       subtitle = "Red diamond = He. Animals far below it = more homozygous (inbred?)") # subtitle of the plot
save_plot(p, "d1_22_Ho_animals_vs_He", 8, 5)              # save it

# ---- 6.3 Ho against F per animal: the same information seen two ways ----------------------------------
p <- ggplot(het, aes(Ho, F, colour = breed)) +            # x = Ho, y = F of each animal
  geom_point(size = 3, alpha = 0.85) +                    # one point per animal
  scale_colour_manual(values = breed_colours) +           # breed colours
  labs(x = "Observed heterozygosity (Ho)", y = "F (plink --het)", colour = "Breed", # axis labels and title
       title = "Lower Ho = higher F", subtitle = "F = 1 - Ho / He, with He from all animals pooled") # title of the plot
save_plot(p, "d1_23_Ho_vs_F", 8, 6)                       # save it

# ---- 6.4 Per SNP: Ho against He inside each breed (from the --hardy files) -----------------------------
snp_h <- rbind(                                           # stack the tables below into one table
  fread("results/hwe_HOL.hwe")[grepl("^ALL", TEST), .(SNP, Ho = `O(HET)`, He = `E(HET)`, breed = "Holstein")], # read one PLINK output file
  fread("results/hwe_GUEL.hwe")[grepl("^ALL", TEST), .(SNP, Ho = `O(HET)`, He = `E(HET)`, breed = "Brown Atlas")], # read one PLINK output file
  fread("results/hwe_ZFU.hwe")[grepl("^ALL", TEST), .(SNP, Ho = `O(HET)`, He = `E(HET)`, breed = "White Fulani")] # read one PLINK output file
)                                                         # one row per SNP per breed (Ankole was not tested)
snp_h[, breed := factor(breed, levels = breed_order)]     # panel order
p <- ggplot(snp_h, aes(He, Ho)) +                         # x = expected, y = observed, per SNP
  geom_bin2d(bins = 60) +                                 # colour = how many SNPs in each small square
  geom_abline(colour = "red", linetype = 2) +             # Ho = He (perfect Hardy-Weinberg)
  scale_fill_viridis_c(trans = "log10") +                 # colour scale (log, so rare squares are visible)
  facet_wrap(~ breed) +                                   # one panel per breed
  coord_equal() +                                         # same scale on both axes
  labs(x = "Expected heterozygosity (He = 2pq)", y = "Observed heterozygosity (Ho)", fill = "SNPs", # axis labels and title
       title = "Ho against He for every SNP", subtitle = "On the red line = Hardy-Weinberg; below = too few heterozygotes") # title of the plot
save_plot(p, "d1_24_Ho_vs_He_per_snp", 12, 5)             # save it

# ---- 6.5 Distribution of He over SNPs in each breed ------------------------------------------------------
p <- ggplot(fs[SNP %in% pruned_snps & !is.na(He)], aes(He, colour = breed, fill = breed)) +  # x = He per SNP
  geom_density(alpha = 0.15, adjust = 1.5) +              # smoothed distribution per breed
  scale_colour_manual(values = breed_colours) +           # line colours
  scale_fill_manual(values = breed_colours) +             # fill colours
  labs(x = "He per SNP (2pq)", y = "Density", colour = "Breed", fill = "Breed", # axis labels and title
       title = "How He is spread over SNPs", subtitle = "Peak at 0 = SNPs fixed in that breed") # title of the plot
save_plot(p, "d1_25_He_density", 9, 5)                    # save it

# ---- 6.6 Mean He per chromosome and breed ----------------------------------------------------------------
he_chr <- fs[SNP %in% pruned_snps, .(He = mean(He, na.rm = TRUE)), by = .(breed, CHR)]  # mean He per chromosome
p <- ggplot(he_chr, aes(factor(CHR), He, colour = breed, group = breed)) +  # x = chromosome
  geom_line(linewidth = 0.8) + geom_point(size = 2) +     # one line per breed
  scale_colour_manual(values = breed_colours) +           # breed colours
  labs(x = "Chromosome", y = "Mean He", colour = "Breed", # axis labels and title
       title = "Expected heterozygosity per chromosome", subtitle = "Breeds keep their ranking on every chromosome") # title of the plot
save_plot(p, "d1_26_He_per_chromosome", 11, 5)            # save it

# ---- 6.7 He landscape along the genome (windows of 20 SNPs) ------------------------------------------------
land <- merge(fs[, .(SNP, breed, He)], bim[, .(SNP, CHR, BP)], by = "SNP")  # add the position of each SNP
setorder(land, breed, CHR, BP)                            # sort by breed, chromosome, position
land[, He_win := frollmean(He, 20, align = "center", na.rm = TRUE), by = .(breed, CHR)]  # mean He of 20 neighbours
chr_len <- bim[, .(len = max(BP)), by = CHR][order(CHR)]  # length of each chromosome
chr_len[, start := cumsum(as.numeric(len)) - len]         # where each chromosome starts on the x axis
land <- merge(land, chr_len[, .(CHR, start)], by = "CHR") # add the start
land[, pos := (start + BP) / 1e6]                         # position along the whole genome (Mb)
low <- land[!is.na(He_win), .(cut = quantile(He_win, 0.01)), by = breed]  # lowest 1% of windows per breed
p <- ggplot(land[!is.na(He_win)], aes(pos, He_win, colour = factor(CHR %% 2))) +  # x = genome, y = window He
  geom_point(size = 0.3) +                                # one point per window
  geom_hline(data = low, aes(yintercept = cut), colour = "red", linetype = 2) +  # lowest 1% line
  scale_colour_manual(values = c("grey30", "grey65"), guide = "none") +  # alternate chromosome colours
  facet_wrap(~ breed, ncol = 1) +                         # one panel per breed
  labs(x = "Position along the genome (Mb, chromosomes 1 to 29)", y = "He (mean of 20 SNPs)", # axis labels and title
       title = "Heterozygosity along the genome",         # title of the plot
       subtitle = "Dips below the red line = low-diversity regions (selection or ROH islands, see Day 2)") # subtitle of the plot
save_plot(p, "d1_27_He_landscape", 12, 9)                 # save it
low_regions <- land[low, on = "breed"][He_win <= cut, .(breed, CHR, BP, He_win = round(He_win, 3))]  # lowest-He windows
print(low_regions[, .(from_Mb = round(min(BP) / 1e6, 1), to_Mb = round(max(BP) / 1e6, 1), SNPs = .N), # print the result in the Console
                  by = .(breed, CHR)][order(breed, -SNPs)])  # where the low-diversity regions are
fwrite(low_regions, "results/tables/low_He_regions.csv")  # save them

message("Day 1 done: ", length(list.files("plots/png")), " PNG files in plots/png, tables in results/tables")  # final check
