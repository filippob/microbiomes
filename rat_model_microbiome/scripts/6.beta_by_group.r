
## SET UP
library("tools")
library("dplyr")
library("knitr")
library("vegan")
library("ggpubr")
library("ggrepel")
library("ggplot2")
library("PNWColors")
library("ggfortify")
library("tidyverse")
library("data.table")
library("scatterplot3d")

##### PARAMETERS ##############################################
basefolder = "/home/filippo/Documents/cremonesi/tunisian_rats/"
repo = "/home/filippo/Documents/cremonesi/metabarcoding"
metadataf = "microbiomes/rat_model_microbiome/Config/mapping_file_colitis.xlsx"
betaf = "colitis/Analysis/bray_curtis_distances.csv"
sample_prefix = "sample"
outdir = "colitis/Analysis/"
contrast_variable = "treatment"
base_treatment = "Normal"
###############################################################

## read beta div data
writeLines(" - reading the matrix of distances (beta diversity)")
fname = file.path(basefolder, betaf)
beta = fread(fname)

## read metadata
writeLines(" - reading the metadata")
fname = file.path(basefolder, metadataf)
if (file_ext(fname) == "xlsx") {
  
  metadata = readxl::read_xlsx(fname, sheet = 1, col_names = TRUE)
} else metadata = fread(fname, header = TRUE)

metadata <- metadata |> rename('sample-id' = "sample_id")
metadata <- mutate(metadata, `sample-id` = as.character(`sample-id`))
metadata <- select(metadata, -description)
metadata <- metadata |> mutate(`sample-id` = paste('sample', `sample-id`, sep="-"))

## same order for metadata as in beta
metadata <- metadata[match(beta$row, metadata$`sample-id`),]
sum(metadata$`sample-id` == beta$row)/nrow(metadata) ## sanity check

###############
## PCoA      ##
###############
writeLines(" - Principal Coordinates Analysis")

# Classical MDS
beta <- inner_join(metadata, beta, by = c("sample-id" = "row"))
d <- as.matrix(beta[,-c(1,2)])
row.names(d) = beta$`sample-id`
mds <- cmdscale(d, k = 3, eig = TRUE)

# Proportion of positive variance explained by each dimension
pos_eig <- pmax(mds$eig, 0)
var_explained <- pos_eig / sum(pos_eig)
imp = round(var_explained * 100, 1)

mds_D <- mds$points %>%
  as_tibble() %>%
  rename(dim1 = V1, dim2 = V2, dim3 = V3) %>%
  mutate(id = beta$`sample-id`, treatment = beta$treatment)

# Calculate group centroids
centroids <- mds_D %>%
  group_by(treatment) %>%
  summarise(
    dim1 = mean(dim1, na.rm = TRUE),
    dim2 = mean(dim2, na.rm = TRUE)
  )

g <- ggscatter(data = mds_D, x = "dim1", y = "dim2",
               label = NULL,
               color = "treatment",
               palette = "jco",
               size = 1, 
               ellipse = TRUE,
               ellipse.type = "convex",
               repel = TRUE)

g <- g + geom_text_repel(
    data = centroids,
    aes(x = dim1, y = dim2, label = treatment, color = treatment),
    size = 5,
    fontface = "bold",
    show.legend = FALSE
  ) + 
  theme(legend.position = "none") +
  xlab(paste("Dim 1 (",imp[1],"%)", sep="")) + ylab (paste("Dim 2 (",imp[2],"%)", sep=""))

fname = file.path(basefolder, outdir, "figures", "beta_div_2Dplot.png")
ggsave(filename = fname, plot = g, device = "png")

######
writeLines(" - plot of the first three dimensions, pairwise")
pal2 <- pnw_palette("Sunset2", n = 6)

p1 <- ggplot(data = mds_D, aes(x = dim1, y = dim2, color = treatment))+
  geom_point(size = 3) +
  # coord_fixed() +
  xlab(paste("Dim 1 (",imp[1],"%)", sep="")) + ylab (paste("Dim 2 (",imp[2],"%)", sep="")) + 
  scale_color_manual(values = pal2) +
  theme_bw() + stat_ellipse()

p2 <- ggplot(data = mds_D,
             mapping = aes(x = dim1, y = dim3,
                           color = treatment))+
  geom_point(size = 3) +
  # coord_fixed() +
  xlab(paste("Dim 1 (",imp[1],"%)", sep="")) + ylab (paste("Dim 3 (",imp[3],"%)", sep="")) +
  scale_color_manual(values = pal2) +
  theme_bw() + stat_ellipse()

p3 <- ggplot(data = mds_D, aes(x = dim2, y = dim3, color = treatment))+
  geom_point(size = 3) +
  # coord_fixed() +
  xlab(paste("Dim 2 (",imp[2],"%)", sep="")) + ylab (paste("Dim 3 (",imp[3],"%)", sep="")) + 
  scale_color_manual(values = pal2) +
  theme_bw() + stat_ellipse()


gg <- ggarrange(p1, p2, p3, ncol = 3,
          labels = c("A", "B", "C"),
          common.legend=TRUE, legend = "bottom")

fname = file.path(basefolder, outdir, "figures", "beta_div_pairwise.png")
ggsave(filename = fname, plot = gg, device = "png")

# library("geomtextpath")
# 
# hulls <- mds_D %>%
#   group_by(treatment) %>%
#   slice(chull(dim1, dim2)) %>%
#   group_modify(~ bind_rows(.x, .x[1, ])) %>%
#   ungroup()
# 
# g + geom_textpath(data = hulls,
#                 aes(x = dim1, y = dim2, label = treatment,
#                     group = treatment, colour = treatment),
#                 hjust = 0.2, size = 4,
#                 text_smoothing = 30,     # smooths sharp hull corners so text bends nicely
#                 inherit.aes = FALSE)

############ 3D PLOTS ####################################
writeLines(" - 3D plots")
treats = unique(mds_D$treatment)
colors <- c(Normal = "red", Colitis = "blue", Prednisolone = "gold", Sulfasalazine = "pink", 
            `JLE D1` = "darkgreen", `JLE D2` = "orange")
# Create color vector for each point
point_cols <- colors[mds_D$treatment]

fname = file.path(basefolder, outdir, "figures", "beta_div_3D_plot.png")
png(fname, width = 800, height = 600)
scatterplot3d(mds_D[,1:3], pch = 16, cex.symbols = 2,
              xlab = "dim 1",
              ylab = "dim 2",
              zlab = "dim 3",
              color = point_cols)

legend(
  "topright",
  legend = names(colors),
  col = colors,
  pch = 16,
  bty = "n",
  cex = 0.7
)
dev.off()

library("plotly")
writeLines(" - HTML 3D plot")
## 3D PLOT
p <- plot_ly(data = mds_D, 
             x = ~dim1, y = ~dim2, z = ~dim3,
             type = "scatter3d",
             color = ~ treatment,
             colors = colors) %>%
  # add_markers() %>%
  layout(scene = list(xaxis = list(title = 'dim1'),
                      yaxis = list(title = 'dim2'),
                      zaxis = list(title = 'dim3')),
         annotations = list(
           x = 0.005,
           y = 0.01,
           text = "",
           xref = 'paper',
           yref = 'paper',
           showarrow = FALSE
         ))

# p
fname = paste("3d-clustr-treatment", ".html", sep="")
fname = file.path(basefolder, outdir, fname)
htmlwidgets::saveWidget(p, fname)

####################
## permanova      ##
####################
print("Permanova on the whole dataset: comparison between types, treatmetns and type x treatment:")
fname = file.path(repo, "support_functions/parwise.adonis.r")
source(fname)

fpath = file.path(basefolder, outdir, "tables")
dir.create(fpath, showWarnings = FALSE)
fname = file.path(fpath, paste("permanova.txt",sep=""))
fwrite(x = list("PERMANOVA"), file = fname)
write(x = "PERMANOVA", file = fname)
obj <- adonis2(d ~ beta$treatment, permutations = 1000)
print(obj)
write(x = kable(obj), file = fname, append = TRUE)


print("DONE!")

