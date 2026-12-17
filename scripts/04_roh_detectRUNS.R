# ========================================================================
# 04_roh_detectRUNS.R  ·  Day 2 · runs of homozygosity (ROH) with detectRUNS
# WHEN  : after Day2_guide Part 2 (plink --recode to breeds4_qc.ped/.map, plink --homozyg)
# INPUT : results/breeds4_qc.ped, results/breeds4_qc.map, results/roh.hom (optional)
# OUTPUT: plots d2_01 ... d2_07, ROH tables in results/tables/
# HOW   : run one line at a time with Ctrl+Enter (Cmd+Enter on Mac),
#         or the whole script with Ctrl+Shift+Enter
# ========================================================================

# ---- STEP 1. Set the working directory (the course folder) -------------------------
setwd("C:/Users/YourName/Documents/genomics_practical")  # CHANGE to your own folder; use / not \
# setwd("~/genomics_practical")                          # example for Ubuntu or macOS (remove the first #)
getwd()                                                  # prints the folder R is working in now
if (!dir.exists("results")) stop("Wrong folder: there is no 'results' folder here. Fix the setwd() line.")  # safety check

# ---- STEP 2. Install the packages (first time only) and load them ------------------
pkgs <- c("data.table", "ggplot2", "detectRUNS")  # the packages this script needs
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

# ---- STEP 4. The input files -------------------------------------------------------------------
ped <- "results/breeds4_qc.ped"                           # clean genotypes (text PED), made by plink --recode
map <- "results/breeds4_qc.map"                           # SNP positions for that PED
if (!file.exists(ped) | !file.exists(map)) stop("Run the plink --recode step of Day2_guide Part 2 first")  # safety check

# ---- STEP 5. Detect ROH: consecutive-SNP method (Marras et al. 2015) ------------------------------
runs <- consecutiveRUNS.run(                              # scans every animal, SNP by SNP (takes 1-3 minutes)
  genotypeFile = ped, mapFile = map,                      # the input files
  ROHet = FALSE,                                          # FALSE = runs of HOMOzygosity
  minSNP = 15,                                            # at least 15 homozygous SNPs in a run
  minLengthBps = 1e6,                                     # at least 1 Mb long (shorter is unreliable on a 50K chip)
  maxGap = 1e6,                                           # a gap over 1 Mb between two SNPs breaks the run
  maxOppRun = 1,                                          # 1 heterozygous SNP allowed (genotyping errors)
  maxMissRun = 1)                                         # 1 missing genotype allowed
setDT(runs)                                               # convert to data.table
cat("ROH found:", nrow(runs), "\n")                       # total number of ROH in all animals
head(runs)                                                # group = breed, id = animal, chrom, nSNP, from, to, lengthBps
fwrite(runs, "results/tables/roh_runs_detectRUNS.csv")    # save every ROH

# ---- STEP 6. Summary tables by length class (0-2, 2-4, 4-8, 8-16, >16 Mb) --------------------------
sumr <- summaryRuns(runs = as.data.frame(runs), mapFile = map, genotypeFile = ped, # summary tables of the ROH (counts, lengths, classes)
                    Class = 2, snpInRuns = TRUE)          # many summary tables in one list
names(sumr)                                               # names of the tables in the list
sumr$summary_ROH_count                                    # number of ROH per length class and breed
sumr$summary_ROH_mean_class                               # mean ROH length per class and breed
for (n in names(sumr)) fwrite(as.data.table(sumr[[n]], keep.rownames = TRUE), # save each summary table as a .csv file
                              paste0("results/tables/roh_", n, ".csv"))  # save every table as .csv

# ---- STEP 7. F_ROH per animal = total length in ROH / length of genome covered -------------------
froh <- add_breed(Froh_inbreeding(runs = as.data.frame(runs), mapFile = map, genome_wide = TRUE), "group")  # one row per animal
froh_tab <- froh[, .(animals   = .N,                      # animals per breed
                     mean_FROH = round(mean(Froh_genome), 3),  # mean F_ROH per breed
                     min       = round(min(Froh_genome), 3),   # lowest animal
                     max       = round(max(Froh_genome), 3)),  # highest animal
                 by = breed][order(breed)]                # column used to join the tables
print(froh_tab)                                           # table for the results log
fwrite(froh, "results/tables/froh_per_animal.csv")        # save per animal
fwrite(froh_tab, "results/tables/froh_per_breed.csv")     # save per breed

p <- ggplot(froh, aes(breed, Froh_genome, fill = breed)) +  # x = breed, y = F_ROH of each animal
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +         # box = middle 50% of animals
  geom_jitter(width = 0.15, size = 1.5) +                 # one dot per animal
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = expression(F[ROH]), title = "Genomic inbreeding from ROH per breed")  # labels
save_plot(p, "d2_01_FROH_per_breed", 8, 5)                # save as png, jpg, pdf

# ---- STEP 8. Number of ROH against total length, one point per animal ------------------------------
ind <- add_breed(runs[, .(n_roh = .N, total_Mb = sum(lengthBps) / 1e6), by = .(group, id)], "group")  # per animal
p <- ggplot(ind, aes(total_Mb, n_roh, colour = breed)) +  # x = total Mb in ROH, y = number of ROH
  geom_point(size = 3, alpha = 0.85) +                    # one point per animal
  scale_colour_manual(values = breed_colours) +           # breed colours
  labs(x = "Total length in ROH (Mb)", y = "Number of ROH", colour = "Breed",  # labels
       title = "Many short ROH or a few long ones?")      # title of the plot
save_plot(p, "d2_02_ROH_number_vs_length", 8, 5)          # save as png, jpg, pdf

# ---- STEP 9. ROH per animal in each length class ------------------------------------------------------
runs[, class := cut(lengthBps / 1e6, c(1, 2, 4, 8, 16, Inf), right = FALSE,       # put each ROH in a length class
                    labels = c("1-2 Mb", "2-4 Mb", "4-8 Mb", "8-16 Mb", ">16 Mb"))] # continues the command above
n_anim <- fread(ped, select = 1, header = FALSE)[, .(n = .N), by = .(group = V1)]  # animals per breed (column 1 of PED)
cls <- merge(runs[, .(roh = .N), by = .(group, class)], n_anim, by = "group")      # ROH per class and breed
cls[, per_animal := roh / n]                              # divide by animals so breeds of different size compare
cls <- add_breed(cls, "group")                            # add the breed name
p <- ggplot(cls, aes(class, per_animal, fill = breed)) +  # x = length class, y = ROH per animal
  geom_col(position = "dodge") +                          # breeds side by side
  scale_fill_manual(values = breed_colours) +             # breed colours
  labs(x = "ROH length class", y = "ROH per animal", fill = "Breed",  # labels
       title = "ROH length classes: short = old, long = recent inbreeding") # title of the plot
save_plot(p, "d2_03_ROH_classes", 9, 5)                   # save as png, jpg, pdf

# ---- STEP 10. detectRUNS plots (several pages: the PDF holds all pages) -------------------------------
save_base(function() plot_Runs(runs = as.data.frame(runs)), # every ROH of every animal, one page per chromosome
          "d2_04_runs_per_animal", 12, 8, multi = TRUE)   # every ROH of every animal, one page per chromosome
save_base(function() plot_SnpsInRuns(runs = as.data.frame(runs), genotypeFile = ped, mapFile = map), # % of animals in a ROH at each SNP, per chromosome and breed
          "d2_05_snps_in_runs", 12, 6, multi = TRUE)      # % of animals in a ROH at each SNP, per chromosome and breed
for (b in unique(runs$group)) {                           # one Manhattan-like plot per breed
  save_base(function() plot_manhattanRuns(runs = as.data.frame(runs[group == b]), # ROH Manhattan plot of breed b
                                          genotypeFile = ped, mapFile = map), # the input files
            paste0("d2_06_roh_manhattan_", b), 12, 5)     # peaks = ROH islands
}                                                         # end of the block above

# ---- STEP 11. ROH islands: SNPs in a ROH in more than 50% of a breed ------------------------------------
islands <- tableRuns(runs = as.data.frame(runs), genotypeFile = ped, mapFile = map, threshold = 0.5)  # regions above 50%
print(islands)                                            # chromosome, start, end, breed of each island
fwrite(as.data.table(islands), "results/tables/roh_islands.csv")  # save the islands
# Ankole has only 5 animals: 50% = 3 animals, so its islands are uncertain.

# ---- STEP 12. Optional: compare with PLINK --homozyg (results/roh.hom) -----------------------------------
if (file.exists("results/roh.hom")) {                     # only if you ran plink --homozyg
  plink_runs <- readExternalRuns(inputFile = "results/roh.hom", program = "plink")  # read PLINK's ROH
  froh_plink <- as.data.table(Froh_inbreeding(runs = plink_runs, mapFile = map, genome_wide = TRUE))  # F_ROH from PLINK ROH
  both <- merge(froh[, .(id, group, detectRUNS = Froh_genome)], # same animals, F_ROH from the two programs side by side
                froh_plink[, .(id, PLINK = Froh_genome)], by = "id")  # same animals, two programs
  both <- add_breed(both, "group")                        # add the breed name
  p <- ggplot(both, aes(PLINK, detectRUNS, colour = breed)) +  # x = PLINK, y = detectRUNS
    geom_abline(linetype = 2) +                           # the 1:1 line (perfect agreement)
    geom_point(size = 3) +                                # one point per animal
    scale_colour_manual(values = breed_colours) +         # breed colours
    labs(x = expression(F[ROH] ~ "from PLINK --homozyg"), y = expression(F[ROH] ~ "from detectRUNS"), # axis labels and title
         colour = "Breed", title = "Two programs, same animals")  # labels
  save_plot(p, "d2_07_FROH_plink_vs_detectRUNS", 7, 6)    # save as png, jpg, pdf
}                                                         # end of the block above
