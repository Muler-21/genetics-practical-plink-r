# ========================================================================
# 00_setup.R  ·  run ONCE before the course: install + test
# WHEN  : before Day 1 (pre-course checklist), and again if a package is missing
# INPUT : none (only checks that R, the packages and the folder work)
# OUTPUT: plots/png|jpg|pdf/00_test_plot, folders plots/ and results/tables/
# HOW   : run one line at a time with Ctrl+Enter (Cmd+Enter on Mac),
#         or the whole script with Ctrl+Shift+Enter
# ========================================================================

# ---- STEP 1. Set the working directory (the course folder) -------------------------
setwd("C:/Users/YourName/Documents/genomics_practical")  # CHANGE to your own folder; use / not \
# setwd("~/genomics_practical")                          # example for Ubuntu or macOS (remove the first #)
getwd()                                                  # prints the folder R is working in now
if (!dir.exists("results")) stop("Wrong folder: there is no 'results' folder here. Fix the setwd() line.")  # safety check

# ---- STEP 2. Install the packages (first time only) and load them ------------------
pkgs <- c("data.table", "ggplot2", "qqman", "detectRUNS")  # the packages this script needs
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

# ---- STEP 4. Test: make one small plot and save it ------------------------------------
test <- data.table(breed = factor(breed_order, levels = breed_order),  # the four breeds
                   animals = c(59, 24, 20, 5))                          # animals per breed in breeds4.ped
p <- ggplot(test, aes(breed, animals, fill = breed)) +   # x = breed, y = number of animals
  geom_col(width = 0.7) +                                # one bar per breed
  geom_text(aes(label = animals), vjust = -0.4) +        # the number on top of each bar
  scale_fill_manual(values = breed_colours, guide = "none") +  # breed colours, no legend
  labs(x = NULL, y = "Animals", title = "Test plot: animals per breed")  # labels
save_plot(p, "00_test_plot", 7, 5)                       # must print: Saved 00_test_plot as .png .jpg .pdf

# ---- STEP 5. Report -----------------------------------------------------------------
print(sapply(pkgs, function(x) as.character(packageVersion(x))))  # version of each installed package
list.files("plots", recursive = TRUE)                    # should list 00_test_plot.png, .jpg and .pdf
message("Setup OK: you are ready for the course.")       # if you see this, everything works
