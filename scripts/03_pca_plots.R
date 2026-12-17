# ========================================================================
# 03_pca_plots.R  ·  Day 1 · principal component analysis (PCA)
# WHEN  : after Day1_guide Part 9 (plink --pca)
# INPUT : results/pca.eigenvec, results/pca.eigenval
# OUTPUT: plots d1_11 ... d1_14, results/tables/pca_outliers.csv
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

# ---- STEP 4. Read the PLINK PCA output -------------------------------------------------------
pca <- fread("results/pca.eigenvec", header = FALSE)      # FID, IID, then one column per PC (no header)
setnames(pca, c("FID", "IID", paste0("PC", 1:(ncol(pca) - 2))))  # name the columns PC1, PC2 ...
pca <- add_breed(pca)                                     # add the breed name from FID
breed_group <- c("Holstein" = "European taurine", "Brown Atlas" = "North African taurine", # ancestry of each breed (used for point shapes)
                 "White Fulani" = "West African zebu", "Ankole" = "East African sanga")  # ancestry of each breed
pca[, group := breed_group[as.character(breed)]]          # add the ancestry group (used for point shape)
eigval <- scan("results/pca.eigenval")                    # variance explained by each PC
pve <- 100 * eigval / sum(eigval)                         # as % of the PCs computed
lab <- function(i) sprintf("PC%d (%.1f%%)", i, pve[i])    # axis label like "PC1 (25.3%)"
round(pve, 1)                                             # print the % for each PC

# ---- STEP 5. PC1 against PC2 -----------------------------------------------------------------
p12 <- ggplot(pca, aes(PC1, PC2, colour = breed, shape = group)) +  # one point per animal
  geom_point(size = 3.5, alpha = 0.85) +                  # points, slightly transparent
  scale_colour_manual(values = breed_colours) +           # breed colours
  labs(x = lab(1), y = lab(2), colour = "Breed", shape = "Ancestry",  # labels
       title = "PCA of four cattle breeds")               # title of the plot
save_plot(p12, "d1_11_pca_pc1_pc2", 9, 6)                 # save as png, jpg, pdf

# ---- STEP 6. PC1 against PC3 and PC2 against PC3 -----------------------------------------------
p13 <- p12 + aes(PC1, PC3) + labs(y = lab(3), title = "PCA: PC1 against PC3")  # same plot, other axes
save_plot(p13, "d1_12_pca_pc1_pc3", 9, 6)                 # save as png, jpg, pdf
p23 <- p12 + aes(PC2, PC3) + labs(x = lab(2), y = lab(3), title = "PCA: PC2 against PC3")  # same plot, other axes
save_plot(p23, "d1_13_pca_pc2_pc3", 9, 6)                 # save as png, jpg, pdf

# ---- STEP 7. Scree plot: how much each PC explains ----------------------------------------------
scree <- data.table(PC = seq_along(pve), pve = pve)       # table: PC number and its %
p <- ggplot(scree, aes(factor(PC), pve)) +                # x = PC, y = % variance
  geom_col(fill = "grey45") +                             # one bar per PC
  geom_text(aes(label = sprintf("%.1f", pve)), vjust = -0.4, size = 3.5) +  # % on each bar
  labs(x = "Principal component", y = "% of variance (of the PCs computed)", title = "Scree plot")  # labels
save_plot(p, "d1_14_pca_scree", 8, 5)                     # save as png, jpg, pdf

# ---- STEP 8. Animals far from their own breed (possible mislabels or crossbreds) ------------------
pca[, dist := sqrt((PC1 - mean(PC1))^2 + (PC2 - mean(PC2))^2), by = breed]  # distance to the breed centre
out <- pca[order(-dist)][1:5, .(FID, IID, breed,           # the 5 animals furthest from their breed
                               PC1 = round(PC1, 3), PC2 = round(PC2, 3), dist = round(dist, 3))] # continues the command above
print(out)                                                # check these animals
fwrite(out, "results/tables/pca_outliers.csv")            # save the list
