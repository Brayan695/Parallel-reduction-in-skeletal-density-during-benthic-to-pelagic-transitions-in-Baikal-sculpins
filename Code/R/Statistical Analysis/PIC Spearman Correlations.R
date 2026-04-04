library(readxl)
library(dplyr)
library(phytools)
library(nlme)
library(phylolm)
library(tidyr)
library(forcats)
library(ape)
library(geiger)
library(tibble)
library(ggplot2)

depth = read_xlsx("./depth_data.xlsx", sheet = "Table S2")
hydroxy = read.csv("./BMD Density Metrics/Avg_BMD_Results.csv")
thickness = read.csv("./BMD Density Metrics/Avg_Thickness_Results.csv")
porosity = read.csv("./BMD Density Metrics/Avg_Porosity_Results.csv")

test.tree = read.tree(text = "(Batrachocottus_multiradiatus:0.000133527,((Asprocottus_platycephalus:0.000311074,Limnocottus_pallidus:0.000235233)94:1.1743e-05,(((Comephorus_baikalensis:0.000226127,Comephorus_dybowskii:0.000331617)100:0.000671369,(((Cottocomephorus_grewingkii:0.00028322,Cottocomephorus_inermis:0.000550948)100:0.003170856,Paracottus_knerii:0.001606325)100:4.1879e-05,Procottus_jeittelesii:0.001218391)100:4.9774e-05)100:0.000237131,Neocottus_thermalis:0.000257491)94:7.33e-06)100:0.000157714);")

# PIC requires rooted, fully dichotomous tree
test.tree = midpoint.root(test.tree)
test.tree = multi2di(test.tree)

# ----------------------------
# Add missing depth rows
# ----------------------------

new_row = depth[1, ]
new_row[1, ] = NA
new_row$Tribe = "Comephorus"
new_row$Genus = "Comephorus"
new_row$Species = "baikalensis"
new_row$`Max. Depth (m)` = 1600
new_row$`K=10` = NA
new_row$`K=17` = NA
depth = rbind(depth, new_row)

new_row = depth[1, ]
new_row[1, ] = NA
new_row$Tribe = "Comephorus"
new_row$Genus = "Comephorus"
new_row$Species = "dybowskii"
new_row$`Max. Depth (m)` = 1600
new_row$`K=10` = NA
new_row$`K=17` = NA
depth = rbind(depth, new_row)

keep_species = c(
  "platycephalus", "pallidus", "thermalis", "multiradiatus", "knerii",
  "jeittelesii", "grewingkii", "inermis", "baikalensis", "dybowskii"
)

# ----------------------------
# Exact name mapping to tree tips
# ----------------------------

abbr_to_tree = c(
  "A._platycephalus" = "Asprocottus_platycephalus",
  "B._multiradiatus" = "Batrachocottus_multiradiatus",
  "C._baikalensis" = "Comephorus_baikalensis",
  "C._dybowskii" = "Comephorus_dybowskii",
  "C._grewingkii" = "Cottocomephorus_grewingkii",
  "C._inermis" = "Cottocomephorus_inermis",
  "L._pallidus" = "Limnocottus_pallidus",
  "N._thermalis" = "Neocottus_thermalis",
  "P._knerii" = "Paracottus_knerii",
  "P._jeittelesii" = "Procottus_jeittelesii"
)

species_to_tree = c(
  "platycephalus" = "Asprocottus_platycephalus",
  "multiradiatus" = "Batrachocottus_multiradiatus",
  "baikalensis" = "Comephorus_baikalensis",
  "dybowskii" = "Comephorus_dybowskii",
  "grewingkii" = "Cottocomephorus_grewingkii",
  "inermis" = "Cottocomephorus_inermis",
  "pallidus" = "Limnocottus_pallidus",
  "thermalis" = "Neocottus_thermalis",
  "knerii" = "Paracottus_knerii",
  "jeittelesii" = "Procottus_jeittelesii"
)

# ----------------------------
# Preprocess BMD
# ----------------------------

hydroxy$orig_name = hydroxy$Species
hydroxy$full_name = abbr_to_tree[hydroxy$orig_name]

hydroxy = hydroxy %>%
  separate(col = Species, into = c("Genus", "Species"), sep = "_") %>%
  filter(Species %in% keep_species) %>%
  mutate(
    Bone = recode(Bone, "Left_Dentary" = "Dentary")
  )

# ----------------------------
# Preprocess Thickness
# ----------------------------

thickness$orig_name = thickness$Species
thickness$full_name = abbr_to_tree[thickness$orig_name]

thickness = thickness %>%
  separate(col = Species, into = c("Genus", "Species"), sep = "_") %>%
  separate(col = Bone, into = c("Bone", "Other", "other2"), sep = "\\.", fill = "right") %>%
  filter(Species %in% keep_species) %>%
  select(-c(Other, other2))

# ----------------------------
# Preprocess Porosity
# ----------------------------

porosity$orig_name = porosity$Species
porosity$full_name = abbr_to_tree[porosity$orig_name]

porosity = porosity %>%
  separate(col = Species, into = c("Genus", "Species"), sep = "_") %>%
  filter(Species %in% keep_species) %>%
  mutate(
    Bone = recode(Bone, "Fifth.Ceratobranchial" = "Fifth_Ceratobranchial")
  )

# ----------------------------
# Preprocess Depth
# ----------------------------

depth = depth %>%
  filter(Species %in% keep_species) %>%
  mutate(
    full_name = species_to_tree[Species]
  )

# ----------------------------
# Build matrices
# ----------------------------

BMD_mat = hydroxy %>%
  select(full_name, Bone, Mean_Hydroxyapatite) %>%
  distinct() %>%
  pivot_wider(names_from = Bone, values_from = Mean_Hydroxyapatite) %>%
  column_to_rownames("full_name") %>%
  as.matrix()

thickness_mat = thickness %>%
  select(full_name, Bone, Mean_Thickness) %>%
  distinct() %>%
  pivot_wider(names_from = Bone, values_from = Mean_Thickness) %>%
  column_to_rownames("full_name") %>%
  as.matrix()

porosity_mat = porosity %>%
  select(full_name, Bone, Mean_BVF) %>%
  distinct() %>%
  pivot_wider(names_from = Bone, values_from = Mean_BVF) %>%
  column_to_rownames("full_name") %>%
  as.matrix()

depth_mat = depth %>%
  select(full_name, `Max. Depth (m)`) %>%
  distinct() %>%
  column_to_rownames("full_name") %>%
  as.matrix()

# optional renaming
colnames(BMD_mat)[colnames(BMD_mat) == "Fifth_Ceratobranchial"] = "Fifth ceratobranchial"
colnames(thickness_mat)[colnames(thickness_mat) == "Fifth_Ceratobranchial"] = "Fifth ceratobranchial"
colnames(porosity_mat)[colnames(porosity_mat) == "Fifth_Ceratobranchial"] = "Fifth ceratobranchial"

# ----------------------------
# Sanity checks
# ----------------------------

cat("Tree tips:\n")
print(sort(test.tree$tip.label))

cat("\nBMD row names:\n")
print(sort(rownames(BMD_mat)))

cat("\nThickness row names:\n")
print(sort(rownames(thickness_mat)))

cat("\nPorosity row names:\n")
print(sort(rownames(porosity_mat)))

cat("\nDepth row names:\n")
print(sort(rownames(depth_mat)))

cat("\nTree not in BMD:\n")
print(setdiff(test.tree$tip.label, rownames(BMD_mat)))

cat("\nBMD not in tree:\n")
print(setdiff(rownames(BMD_mat), test.tree$tip.label))

# ----------------------------
# Helper: correlate PIC(metric) with PIC(depth)
# ----------------------------

pic_vs_depth = function(metric_mat, depth_mat, phy, metric_name) {
  
  common_species = Reduce(
    intersect,
    list(rownames(metric_mat), rownames(depth_mat), phy$tip.label)
  )
  
  metric_mat = metric_mat[common_species, , drop = FALSE]
  depth_mat = depth_mat[common_species, , drop = FALSE]
  phy = keep.tip(phy, common_species)
  
  # make sure order matches tree exactly before cbind
  metric_mat = metric_mat[phy$tip.label, , drop = FALSE]
  depth_mat = depth_mat[phy$tip.label, , drop = FALSE]
  
  combined_mat = cbind(metric_mat, Depth = depth_mat[, 1])
  
  # treedata is optional here, but keeps alignment strict
  td = treedata(phy = phy, data = combined_mat, sort = TRUE)
  combined_aligned = td$data
  phy_aligned = td$phy
  
  # safeguard again after treedata
  if (!is.rooted(phy_aligned)) {
    phy_aligned = midpoint.root(phy_aligned)
  }
  phy_aligned = multi2di(phy_aligned)
  
  pic_data = apply(combined_aligned, 2, function(x) pic(x, phy_aligned))
  
  if (is.vector(pic_data)) {
    pic_data = matrix(pic_data, ncol = 1)
    colnames(pic_data) = colnames(combined_aligned)
  }
  
  depth_pic = pic_data[, "Depth"]
  metric_cols = setdiff(colnames(pic_data), "Depth")
  
  results = lapply(metric_cols, function(col) {
    ok = complete.cases(pic_data[, col], depth_pic)
    
    test = suppressWarnings(
      cor.test(
        pic_data[ok, col],
        depth_pic[ok],
        method = "spearman",
        exact = FALSE
      )
    )
    
    data.frame(
      Metric_Type = metric_name,
      Bone = col,
      N_Contrasts = sum(ok),
      Spearman_rho = unname(test$estimate),
      P_value = test$p.value,
      stringsAsFactors = FALSE
    )
  })
  
  results = do.call(rbind, results)
  results = results[order(results$P_value), ]
  
  return(list(
    results = results,
    pic_data = pic_data,
    aligned_data = combined_aligned,
    aligned_tree = phy_aligned
  ))
}

# ----------------------------
# Run analyses
# ----------------------------

BMD_depth_res = pic_vs_depth(BMD_mat, depth_mat, test.tree, "BMD")
thickness_depth_res = pic_vs_depth(thickness_mat, depth_mat, test.tree, "Thickness")
porosity_depth_res = pic_vs_depth(porosity_mat, depth_mat, test.tree, "Porosity")

# view results
BMD_depth_res$results
thickness_depth_res$results
porosity_depth_res$results

# combine all results
all_pic_depth_results = bind_rows(
  BMD_depth_res$results,
  thickness_depth_res$results,
  porosity_depth_res$results
)

print(all_pic_depth_results)

plot_data = all_pic_depth_results %>%
  mutate(
    Metric_Type = factor(
      Metric_Type,
      levels = c("BMD", "Thickness", "Porosity"),
      labels = c("Bone Mineral Density", "Thickness", "Porosity")
    ),
    rho_label = sprintf("%.2f", Spearman_rho),
    abs_rho = abs(Spearman_rho)
  )

make_metric_plot = function(df, metric_label, file_name = NULL) {
  df_sub = df %>%
    filter(Metric_Type == metric_label) %>%
    arrange(desc(Spearman_rho)) %>%
    mutate(Bone = factor(Bone, levels = Bone))
  
  if (nrow(df_sub) == 0) {
    stop(paste("No rows found for Metric_Type =", metric_label))
  }
  
  p = ggplot(df_sub, aes(x = Bone, y = 1)) +
    geom_point(
      aes(size = abs_rho, fill = Spearman_rho),
      shape = 21,
      color = "black",
      stroke = 0.4
    ) +
    geom_text(aes(label = rho_label), size = 5) +
    scale_size(range = c(8, 20), guide = "none") +
    scale_fill_gradient2(
      low = "#b2182b",
      mid = "#f7f7f7",
      high = "#2166ac",
      midpoint = 0,
      limits = c(-1, 1),
      name = "Spearman's Rank Correlation",
      guide = guide_colorbar(
        barwidth = 20,
        barheight = 1.5
      )
    ) +
    scale_y_continuous(NULL, breaks = NULL) +
    labs(
      title = metric_label,
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 18) +
    theme(
      plot.title = element_text(size = 24, face = "bold", hjust = 0.5),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 14),
      panel.grid = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(size = 16),
      legend.text = element_text(size = 14)
    )
  
  print(p)
  
  if (!is.null(file_name)) {
    ggsave(
      filename = file_name,
      plot = p,
      width = 7,
      height = 5,
      dpi = 300
    )
  }
  
  return(p)
}