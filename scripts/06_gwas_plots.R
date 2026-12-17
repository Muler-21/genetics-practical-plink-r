# ========================================================================
# 06_gwas_plots.R  ·  Day 2 · OPTION A · GWAS for milk yield
# WHEN  : after Day2_guide Part 4A (three plink --linear runs)
# INPUT : data/pheno_milk.txt, results/gwas_noPC.assoc.linear, gwas_PC3.assoc.linear,
#         results/gwas_breed.assoc.linear, results/top_snp.raw (optional)
# OUTPUT: plots d2_12 ... d2_16, results/tables/gwas_lambda.csv, gwas_top_hits.csv
# HOW   : run one line at a time with Ctrl+Enter (Cmd+Enter on Mac),
#         or the whole script with Ctrl+Shift+Enter
# ========================================================================

# ---- STEP 1. Set the working directory (the course folder) -------------------------
setwd("C:/Users/YourName/Documents/genomics_practical")  # CHANGE to your own folder; use / not \
# setwd("~/genomics_practical")                          # example for Ubuntu or macOS (remove the first #)
getwd()                                                  # prints the folder R is working in now
if (!dir.exists("results")) stop("Wrong folder: there is no 'results' folder here. Fix the setwd() line.")  # safety check

# ---- STEP 2. Install the packages (first time only) and load them ------------------
pkgs <- c("data.table", "ggplot2", "qqman")  # the packages this script needs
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

save_base <- function(draw, name, width = 10, height = 6, multi = FALSE) {  # saves base-R / package plots (qqman, detectRUNS)
  run <- function() { res <- draw(); if (inherits(res, "ggplot")) print(res) }  # draws the plot (also if it returns a ggplot)
  run()                                                   # show it in the RStudio Plots pane
  suffix <- if (multi) "_%02d" else ""                    # multi = TRUE: one file per page (_01, _02 ...)
  png(paste0("plots/png/", name, suffix, ".png"), width = width, height = height, units = "in", res = 300)  # open a PNG file
  run(); dev.off()                                        # draw into it and close it
  jpeg(paste0("plots/jpg/", name, suffix, ".jpg"), width = width, height = height, units = "in", res = 300, quality = 95)  # open a JPG file
  run(); dev.off()                                        # draw into it and close it
  pdf(paste0("plots/pdf/", name, ".pdf"), width = width, height = height)  # open a PDF (all pages in one file)
  run(); dev.off()                                        # draw into it and close it
  message("Saved ", name, " as .png .jpg .pdf")           # confirmation in the Console
}                                                         # end of the block above

# ---- STEP 4. The phenotype: milk per breed ---------------------------------------------------------------
milk <- add_breed(fread("data/pheno_milk.txt"))[milk > 0] # columns FID IID milk; -9 = missing, removed
milk[, .(animals = .N, mean_kg = round(mean(milk)), sd_kg = round(sd(milk))), by = breed][order(breed)]  # mean per breed
p <- ggplot(milk, aes(breed, milk, fill = breed)) +       # x = breed, y = milk of each animal
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +         # box = middle 50% of animals
  geom_jitter(width = 0.15, size = 1.5) +                 # one dot per animal
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = "Milk per lactation (kg, simulated)", title = "Milk yield per breed")  # labels
save_plot(p, "d2_12_milk_per_breed", 8, 5)                # save as png, jpg, pdf

# ---- STEP 5. Read the three GWAS runs -----------------------------------------------------------------------
read_gwas <- function(f) fread(f)[TEST == "ADD" & !is.na(P)]  # keep the SNP test rows (not the covariate rows)
noPC <- read_gwas("results/gwas_noPC.assoc.linear")       # run 1: no correction
PC3  <- read_gwas("results/gwas_PC3.assoc.linear")        # run 2: 3 PCs as covariates
brd  <- read_gwas("results/gwas_breed.assoc.linear")      # run 3: breed as covariate

lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)  # genomic inflation factor
bonf <- 0.05 / nrow(brd)                                  # Bonferroni threshold = 0.05 / number of SNPs
cat("SNPs tested:", nrow(brd), " Bonferroni p:", signif(bonf, 3), # print the result in the Console
    " -log10:", round(-log10(bonf), 2), "\n")             # print the threshold
lam <- data.table(run    = c("No correction", "3 PCs", "Breed"),                          # the three runs
                  lambda = round(c(lambda(noPC$P), lambda(PC3$P), lambda(brd$P)), 2),     # lambda of each run
                  SNPs_above_Bonferroni = c(sum(noPC$P < bonf), sum(PC3$P < bonf), sum(brd$P < bonf)))  # hits
print(lam)                                                # lambda near 1 = structure corrected
fwrite(lam, "results/tables/gwas_lambda.csv")             # save it

# ---- STEP 6. Manhattan plots (one per run) -------------------------------------------------------------------
save_base(function() manhattan(noPC, chr = "CHR", bp = "BP", p = "P", snp = "SNP",  # columns of the PLINK file
            genomewideline = -log10(bonf), suggestiveline = FALSE,                 # red line = Bonferroni
            col = c("grey30", "grey65"),                                           # alternate chromosome colours
            main = sprintf("Milk GWAS without correction (lambda = %.2f)", lambda(noPC$P))),  # title
          "d2_13_manhattan_noPC", 12, 5)                  # file name and size (inches)
save_base(function() manhattan(PC3, chr = "CHR", bp = "BP", p = "P", snp = "SNP", # Manhattan plot of run 2 (3 PCs)
            genomewideline = -log10(bonf), suggestiveline = FALSE, # threshold line on the plot
            col = c("grey20", "#8FB9A4"),                 # colours of the chromosomes
            main = sprintf("Milk GWAS with 3 PCs (lambda = %.2f)", lambda(PC3$P))), # title of the plot
          "d2_14_manhattan_PC3", 12, 5)                   # file name and size (inches)
save_base(function() manhattan(brd, chr = "CHR", bp = "BP", p = "P", snp = "SNP", # Manhattan plot of run 3 (breed covariate)
            genomewideline = -log10(bonf), suggestiveline = FALSE, # threshold line on the plot
            col = c("#12302B", "#5FA37F"),                # colours of the chromosomes
            main = sprintf("Milk GWAS with breed as covariate (lambda = %.2f)", lambda(brd$P))), # title of the plot
          "d2_14b_manhattan_breed", 12, 5)                # file name and size (inches)

# ---- STEP 7. QQ plots: observed against expected p-values ------------------------------------------------------
save_base(function() {                                    # draw the three QQ plots and save them
  par(mfrow = c(1, 3))                                    # three plots side by side
  qq(noPC$P, main = sprintf("No correction, lambda = %.2f", lambda(noPC$P)))  # run 1
  qq(PC3$P,  main = sprintf("3 PCs, lambda = %.2f", lambda(PC3$P)))           # run 2
  qq(brd$P,  main = sprintf("Breed, lambda = %.2f", lambda(brd$P)))           # run 3
}, "d2_15_qq", 15, 5.5)                                   # end of the drawing; file name and size (inches) follow

# ---- STEP 8. Top 10 SNPs for the gene detective -----------------------------------------------------------------
top <- brd[order(P)][1:10, .(CHR, SNP, BP, A1,            # the 10 smallest p-values of run 3
                             BETA = round(BETA, 1),       # effect of one copy of A1 (kg milk)
                             P = signif(P, 3),            # p-value
                             significant = P < bonf)]     # TRUE = above the Bonferroni line
print(top)                                                # look these up in a genome browser (UMD3.1)
fwrite(top, "results/tables/gwas_top_hits.csv")           # save them

# ---- STEP 9. Milk by genotype at the top SNP (needs results/top_snp.raw, see guide) -----------------------------
if (file.exists("results/top_snp.raw")) {                 # only if you ran the --recode A step
  g <- fread("results/top_snp.raw")                       # FID IID PAT MAT SEX PHENOTYPE <SNP>_<allele>
  setnames(g, 7, "dosage")                                # column 7 = copies of A1 (0, 1 or 2)
  gm <- merge(g[, .(FID, IID, dosage)], milk[, .(FID, IID, milk)], by = c("FID", "IID"))  # join genotype and milk
  gm <- add_breed(gm)                                     # add the breed name
  p <- ggplot(gm[!is.na(dosage)], aes(factor(dosage), milk, colour = breed)) +  # x = genotype, y = milk
    geom_jitter(width = 0.15, size = 2) +                 # one dot per animal
    facet_wrap(~ breed, scales = "free_y") +              # one panel per breed
    scale_colour_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
    labs(x = paste("Copies of allele A1 at", top$SNP[1]), y = "Milk (kg)",  # labels
         title = "Milk by genotype at the top SNP, inside each breed") # title of the plot
  save_plot(p, "d2_16_milk_by_genotype", 10, 6)           # save as png, jpg, pdf
}                                                         # end of the block above
