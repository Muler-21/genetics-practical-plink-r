# ========================================================================
# 05_fst_distance_plots.R  ·  Day 2 · differences between breeds (Fst, distance, relatives)
# WHEN  : after Day2_guide Part 3 (Fst loop, --distance, --genome)
# INPUT : results/fst_pairs.txt, results/dist.mdist, results/dist.mdist.id, results/rel.genome
# OUTPUT: plots d2_09 ... d2_11, results/tables/fst_pairs.csv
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

# ---- STEP 4. Pairwise Fst table ----------------------------------------------------------------------
fst <- fread("results/fst_pairs.txt")                     # columns: pop1 pop2 Fst (one row per pair)
fst[, `:=`(b1 = breed_names[pop1], b2 = breed_names[pop2])]  # breed codes -> full names
print(fst[order(Fst), .(b1, b2, Fst = round(Fst, 3))])    # from the closest to the most different pair
fwrite(fst, "results/tables/fst_pairs.csv")               # save it

# ---- STEP 5. Fst heatmap -------------------------------------------------------------------------------
full <- rbind(fst[, .(a = b1, b = b2, Fst)],              # each pair once ...
              fst[, .(a = b2, b = b1, Fst)])              # ... and mirrored, to fill both triangles
full[, `:=`(a = factor(a, levels = breed_order), b = factor(b, levels = breed_order))]  # fixed breed order
p <- ggplot(full, aes(a, b, fill = Fst)) +                # one tile per pair of breeds
  geom_tile(colour = "white") +                           # tiles with white borders
  geom_text(aes(label = sprintf("%.3f", Fst)), size = 5) +  # the Fst value in each tile
  scale_fill_gradient(low = "#F7F5EF", high = "#276B4E") +  # light = similar, dark green = different
  labs(x = NULL, y = NULL, title = "Pairwise Fst between breeds",  # labels
       subtitle = "0 = same gene pool · > 0.15 = strongly differentiated") # subtitle of the plot
save_plot(p, "d2_09_fst_heatmap", 7, 6)                   # save as png, jpg, pdf

# ---- STEP 6. Tree of all animals from genetic distance (1 - IBS) ----------------------------------------
d    <- as.matrix(fread("results/dist.mdist", header = FALSE))  # square matrix: distance between every 2 animals
ids  <- fread("results/dist.mdist.id", header = FALSE)    # FID and IID of the rows/columns
tree <- hclust(as.dist(d), method = "average")            # cluster the animals (UPGMA tree)
leaf_colour <- breed_colours[breed_names[ids$V1[tree$order]]]  # colour of each animal in tree order
save_base(function() {                                    # draw the tree and save it
  plot(tree, labels = FALSE, hang = -1, xlab = "", sub = "", ylab = "Distance", # draw the tree without animal names
       main = "Animals clustered by genetic distance (1 - IBS)")  # the tree
  points(seq_along(tree$order), rep(0, length(tree$order)), pch = 15, cex = 1.2, col = leaf_colour)  # breed colour under each animal
  legend("topright", legend = breed_order, fill = breed_colours[breed_order], bty = "n")  # legend
}, "d2_10_distance_tree", 12, 6)                          # end of the drawing; file name and size (inches) follow

# ---- STEP 7. Close relatives (pairs with PI_HAT > 0.2) ---------------------------------------------------
rel <- fread("results/rel.genome")                        # --genome --min 0.2: one row per related pair
if (nrow(rel) > 0) {                                      # only if some pairs were found
  rel[, pair := ifelse(FID1 == FID2, "Same breed", "Different breeds")]  # within or between breeds
  p <- ggplot(rel, aes(PI_HAT, fill = pair)) +            # x = PI_HAT (proportion IBD)
    geom_histogram(bins = 30) +                           # how many pairs at each PI_HAT
    geom_vline(xintercept = c(0.25, 0.5), linetype = 2) + # expected values for half-sibs and full-sibs/parent
    labs(x = "PI_HAT", y = "Pairs of animals", fill = NULL,  # labels
         title = "Related pairs (PI_HAT > 0.2)",          # title of the plot
         subtitle = "~0.25 half-sibs · ~0.5 parent-offspring or full sibs · ~1 same animal") # subtitle of the plot
  save_plot(p, "d2_11_relatedness", 8, 5)                 # save as png, jpg, pdf
  print(rel[order(-PI_HAT)][1:min(10, .N), .(FID1, IID1, FID2, IID2, PI_HAT)])  # the 10 most related pairs
}                                                         # end of the block above
