# ========================================================================
# 07_fst_scan_plots.R  ·  Day 2 · OPTION B · Fst scan along the genome
# WHEN  : after Day2_guide Part 4B (uses the per-SNP .fst files from Part 3)
# INPUT : results/fst_HOL_ZFU.fst (or another pair; columns CHR SNP POS NMISS FST)
# OUTPUT: plot d2_17_fst_scan_<pair>, results/tables/fst_scan_top_<pair>.csv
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

# ---- STEP 4. Choose the pair of breeds and read its per-SNP Fst ---------------------------------------------------
pair <- "HOL_ZFU"                                         # change to HOL_GUEL, GUEL_ZFU, ZFU_ANKW ...
f <- fread(paste0("results/fst_", pair, ".fst"), na.strings = c("NA", "nan", "NaN"))  # one row per SNP
f <- f[!is.na(FST)]                                       # drop SNPs without an Fst (monomorphic in both)
f[FST < 0, FST := 0]                                      # small negative estimates = no difference

# ---- STEP 5. Smooth: mean Fst of 10 neighbouring SNPs (single SNPs are noisy) ----------------------------------------
setorder(f, CHR, POS)                                     # sort by chromosome and position
f[, FST_win := frollmean(FST, 10, align = "center"), by = CHR]  # moving average inside each chromosome
cut99 <- quantile(f$FST_win, 0.99, na.rm = TRUE)          # top 1% of windows = candidate regions
cat("Mean Fst", pair, ":", round(mean(f$FST), 3),         # print the result in the Console
    " top-1% threshold:", round(cut99, 3), "\n")          # print both values

# ---- STEP 6. Manhattan-style plot of Fst ------------------------------------------------------------------------------
save_base(function() manhattan(f[!is.na(FST_win)], chr = "CHR", bp = "POS", p = "FST_win", snp = "SNP",  # columns
            logp = FALSE,                                 # plot Fst itself, not -log10
            ylab = "Fst (mean of 10 SNPs)", ylim = c(0, 1),  # y axis
            genomewideline = cut99, suggestiveline = FALSE,  # red line = top 1%
            col = c("#12302B", "#5FA37F"),                # alternate chromosome colours
            main = paste("Where do", gsub("_", " and ", pair), "differ most? (line = top 1%)")),  # title
          paste0("d2_17_fst_scan_", pair), 12, 5)         # file name and size (inches)

# ---- STEP 7. The regions above the line -------------------------------------------------------------------------------
top <- f[FST_win >= cut99][order(-FST_win)][, .(CHR, SNP, POS, FST = round(FST, 3), FST_win = round(FST_win, 3))]  # top windows
print(head(top, 15))                                      # the 15 highest
fwrite(top, paste0("results/tables/fst_scan_top_", pair, ".csv"))  # save them
# Next: look up the top regions in a genome browser (UMD3.1) and list the genes there.
