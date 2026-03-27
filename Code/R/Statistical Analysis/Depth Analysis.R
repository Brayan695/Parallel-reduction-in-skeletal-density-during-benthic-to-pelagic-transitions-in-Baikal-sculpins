library(readxl)
library(dplyr)
library(phytools)
library(nlme)
library(phylolm)
library(tidyr)
library(forcats)
library(ape)
library(geiger)

depth = read_xlsx("./depth_data.xlsx", sheet = "Table S2")
hydroxy = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/Test/Avg_BMD_Results - Copy.csv")
thickness = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/Test/Thickness.csv")
porosity = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/BVF Results/AVG_BVF.csv")

test.tree = read.tree(text = '((((Cottocomephorus_inermis:0.550948,Cottocomephorus_grewingkii:0.28322):3.170856,Paracottus_knerii:1.606325):0.041879,((Comephorus_baikalensis:0.226127,Comephorus_dybowskii:0.331617):0.671369,(((Neocottus_thermalis:0.257491,Asprocottus_platycephalus:0.311074):0.00733,Limnocottus_pallidus:0.235233):0.011743,Batrachocottus_multiradiatus:0.133527):0.237131)):0.049774,Procottus_jeittelesii:1.218391);')
test.tree$edge.length[is.nan(test.tree$edge.length)] = 1e-8

# Tree Pruning

keep_species = c(
  "Cottocomephorus_grewingkii",
  "Cottocomephorus_inermis",
  "Procottus_jeittelesii",
  "Paracottus_knerii",
  "Batrachocottus_multiradiatus",
  "Limnocottus_pallidus",
  "Asprocottus_platycephalus",
  "Neocottus_thermalis"
)

pruned.tree = keep.tip(test.tree, keep_species)

# ---- Linear Regression ----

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

## Mineral Density Preprocess

hydroxy[,'full_name'] = hydroxy[,'Species']

hydroxy = hydroxy %>% separate(
  col = Species, into = c("Genus", "Species"), sep = "_"
) %>% filter(
  Species %in% c("platycephalus", "pallidus", 'thermalis', 'multiradiatus', 'knerii', 
                 'jeittelesii', 'grewingkii', 'inermis', 'baikalensis', 'dybowskii')
) %>% mutate(
  Bone = recode(Bone, "Left_Dentary" = "Dentary")
)

## Bone Thickness Preprocess

thickness[,'full_name'] = thickness[,'Species']

thickness = thickness %>% separate(
  col = Species, into = c("Genus", "Species"), sep = "_"
) %>% separate(
  col = Bone, into = c("Bone", "Other", "other2"), sep = "\\."
) %>% filter(
  Species %in% c("platycephalus", "pallidus", 'thermalis', 'multiradiatus', 'knerii', 
                 'jeittelesii', 'grewingkii', 'inermis', 'baikalensis', 'dybowskii')
) %>% select(
  -c(Other, other2)
)

## Bone Porosity Preprocess

porosity[,'full_name'] = porosity[,'Species']

porosity = porosity %>% separate(
  col = Species, into = c("Genus", "Species"), sep = "_"
) %>% filter(
  Species %in% c("platycephalus", "pallidus", 'thermalis', 'multiradiatus', 'knerii', 
                 'jeittelesii', 'grewingkii', 'inermis', 'baikalensis', 'dybowskii')
) %>% mutate(
  Bone = recode(Bone, "Fifth.Ceratobranchial" = "Fifth_Ceratobranchial")
)

## Depth Preprocess

depth = depth %>% filter(
  Species %in% c("platycephalus", "pallidus", 'thermalis', 'multiradiatus', 'knerii', 
                 'jeittelesii', 'grewingkii', 'inermis', 'baikalensis', 'dybowskii')
)

## Bone List

bone1 = unique(hydroxy$Bone)
bone2 = unique(porosity$Bone)

## Data Merging

mineral = merge(hydroxy, depth, by = c("Species")) %>% select(-Genus.x, -Genus.y)
thickness = merge(thickness, depth, by = c("Species")) %>% select(-Genus.x, -Genus.y)
porosity = merge(porosity, depth, by = c("Species")) %>% select(-Genus.x, -Genus.y)

## Phylogenetic Linear Models

model_summariesM = list()
model_summariesP = list()
model_summariesT = list()

for (bone in bone1) {
  bone_data = subset(mineral, Bone == bone)
  rownames(bone_data) = bone_data$full_name
  
  # shared_species = intersect(pruned.tree$tip.label, rownames(bone_data))
  # tree_sub = keep.tip(pruned.tree, shared_species)
  # bone_data = bone_data[tree_sub$tip.label, ]
  
  gl1 = phylolm(
    Mean_Hydroxyapatite ~ `Max. Depth (m)`,
    data = bone_data,
    phy = test.tree
  )
  
  model_summariesM[[bone]] = summary(gl1)
}

for (bone in bone1){
  print(model_summariesM[[bone]])
}

for (bone in bone2) {
  bone_data = subset(thickness, Bone == bone)
  rownames(bone_data) = bone_data$full_name
  
  # shared_species = intersect(pruned.tree$tip.label, rownames(bone_data))
  # tree_sub = keep.tip(pruned.tree, shared_species)
  # bone_data = bone_data[tree_sub$tip.label, ]
  
  gl2 = phylolm(
    Mean_Thickness ~ `Max. Depth (m)`,
    data = bone_data,
    phy = test.tree
  )
  
  model_summariesT[[bone]] = summary(gl2)
}

for (bone in bone2) {
  print(model_summariesT[[bone]])
}

for (bone in bone2) {
  bone_data = subset(porosity, Bone == bone)
  rownames(bone_data) = bone_data$full_name
  
  # shared_species = intersect(pruned.tree$tip.label, rownames(bone_data))
  # tree_sub = keep.tip(pruned.tree, shared_species)
  # bone_data = bone_data[tree_sub$tip.label, ]
  
  gl3 = phylolm(
    Mean_BVF ~ `Max. Depth (m)`,
    data = bone_data,
    phy = test.tree
  )
  
  model_summariesP[[bone]] = summary(gl3)
}

for (bone in bone2) {
  print(model_summariesP[[bone]])
}



# ---- ANOVA ----

# Read data
depth = read_xlsx("./depth_data.xlsx", sheet = "Table S2")
hydroxy = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/Test/Avg_BMD_Results - Copy.csv")
thickness = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/Test/Thickness.csv")
porosity = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/BVF Results/AVG_BVF.csv")

# Tree
test.tree = read.tree(text = '((((Cottocomephorus_inermis:0.550948,Cottocomephorus_grewingkii:0.28322):3.170856,Paracottus_knerii:1.606325):0.041879,((Comephorus_baikalensis:0.226127,Comephorus_dybowskii:0.331617):0.671369,(((Neocottus_thermalis:0.257491,Asprocottus_platycephalus:0.311074):0.00733,Limnocottus_pallidus:0.235233):0.011743,Batrachocottus_multiradiatus:0.133527):0.237131)):0.049774,Procottus_jeittelesii:1.218391);')
test.tree$edge.length[is.nan(test.tree$edge.length)] = 1e-8

# Add missing depth rows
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

# Preprocess hydroxy
hydroxy[, "full_name"] = hydroxy[, "Species"]

hydroxy = hydroxy %>%
  separate(
    col = Species,
    into = c("Genus", "Species"),
    sep = "_"
  ) %>%
  filter(
    Species %in% c("platycephalus", "pallidus", "thermalis", "multiradiatus", "knerii",
                   "jeittelesii", "grewingkii", "inermis", "baikalensis", "dybowskii")
  ) %>%
  mutate(
    Bone = recode(Bone, "Left_Dentary" = "Dentary")
  )

# Preprocess thickness
thickness[, "full_name"] = thickness[, "Species"]

thickness = thickness %>%
  separate(
    col = Species,
    into = c("Genus", "Species"),
    sep = "_"
  ) %>%
  separate(
    col = Bone,
    into = c("Bone", "Other", "other2"),
    sep = "\\."
  ) %>%
  filter(
    Species %in% c("platycephalus", "pallidus", "thermalis", "multiradiatus", "knerii",
                   "jeittelesii", "grewingkii", "inermis", "baikalensis", "dybowskii")
  ) %>%
  select(-c(Other, other2))

# Preprocess porosity
porosity[, "full_name"] = porosity[, "Species"]

porosity = porosity %>%
  separate(
    col = Species,
    into = c("Genus", "Species"),
    sep = "_"
  ) %>%
  filter(
    Species %in% c("platycephalus", "pallidus", "thermalis", "multiradiatus", "knerii",
                   "jeittelesii", "grewingkii", "inermis", "baikalensis", "dybowskii")
  ) %>%
  mutate(
    Bone = recode(Bone, "Fifth.Ceratobranchial" = "Fifth_Ceratobranchial")
  )

# Preprocess depth
depth = depth %>%
  filter(
    Species %in% c("platycephalus", "pallidus", "thermalis", "multiradiatus", "knerii",
                   "jeittelesii", "grewingkii", "inermis", "baikalensis", "dybowskii")
  ) %>%
  mutate(
    depth_group = ifelse(`Max. Depth (m)` > 800, "Deep", "Shallow")
  )

# Merge depth into datasets
mineral = merge(hydroxy, depth, by = "Species") %>%
  select(-Genus.x, -Genus.y)

thickness2 = merge(thickness, depth, by = "Species") %>%
  select(-Genus.x, -Genus.y)

porosity2 = merge(porosity, depth, by = "Species") %>%
  select(-Genus.x, -Genus.y)

# Choose metric
metric = "porosity2"   # "mineral", "thickness2", or "porosity2"

dat_in = switch(
  metric,
  "mineral" = mineral,
  "thickness2" = thickness2,
  "porosity2" = porosity2
)

# Choose response column
response_col = switch(
  metric,
  "mineral" = "Mean_Hydroxyapatite",
  "thickness2" = "Mean_Thickness",
  "porosity2" = "Mean_BVF"
)

# Bones
bones = unique(dat_in$Bone)

# Safe lookup for depth group by full species name
depth = depth %>%
  mutate(
    Genus_clean = ifelse(
      grepl("\\(", Genus),
      sub(".*\\((.*)\\).*", "\\1", Genus),
      Genus
    ),
    full_name = paste(Genus_clean, Species, sep = "_"),
    depth_group = ifelse(as.numeric(`Max. Depth (m)`) > 800, "Deep", "Shallow")
  ) %>%
  select(full_name, depth_group)

depth_group_fac = factor(depth$depth_group, levels = c("Shallow", "Deep"))
names(depth_group_fac) = depth$full_name

# Effect size helper functions

hedges_g = function(x_deep, x_shallow) {
  x_deep = x_deep[!is.na(x_deep)]
  x_shallow = x_shallow[!is.na(x_shallow)]
  
  n1 = length(x_deep)
  n2 = length(x_shallow)
  
  if (n1 < 2 || n2 < 2) {
    return(NA_real_)
  }
  
  s1 = sd(x_deep)
  s2 = sd(x_shallow)
  
  if (is.na(s1) || is.na(s2) || (s1 == 0 && s2 == 0)) {
    return(NA_real_)
  }
  
  m1 = mean(x_deep)
  m2 = mean(x_shallow)
  
  s_pooled = sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
  
  if (is.na(s_pooled) || s_pooled == 0) {
    return(NA_real_)
  }
  
  d = (m1 - m2) / s_pooled
  J = 1 - 3 / (4 * (n1 + n2) - 9)
  g = J * d
  
  return(g)
}

percent_diff = function(x_deep, x_shallow) {
  x_deep = x_deep[!is.na(x_deep)]
  x_shallow = x_shallow[!is.na(x_shallow)]
  
  if (length(x_deep) == 0 || length(x_shallow) == 0) {
    return(NA_real_)
  }
  
  shallow_mean = mean(x_shallow)
  
  if (is.na(shallow_mean) || shallow_mean == 0) {
    return(NA_real_)
  }
  
  100 * (mean(x_deep) - shallow_mean) / shallow_mean
}

# Storage
n_iter = 1000
bone_p = as.data.frame(matrix(NA_real_, nrow = n_iter, ncol = length(bones)))
colnames(bone_p) = bones
model_summaries = vector("list", n_iter)

# Effect size storage
hedges_g_by_bone = setNames(rep(NA_real_, length(bones)), bones)
deep_mean_by_bone = setNames(rep(NA_real_, length(bones)), bones)
shallow_mean_by_bone = setNames(rep(NA_real_, length(bones)), bones)
pct_diff_by_bone = setNames(rep(NA_real_, length(bones)), bones)

# Main loop
for (counter in seq_len(n_iter)) {
  
  model_summaries[[counter]] = vector("list", length(bones))
  names(model_summaries[[counter]]) = bones
  
  for (bone in bones) {
    
    bone_data = subset(dat_in, Bone == bone)
    rownames(bone_data) = bone_data$full_name
    
    # align measurement data to tree
    sorted_md = treedata(test.tree, bone_data, sort = TRUE)
    
    # response
    y = as.numeric(sorted_md$data[, response_col])
    names(y) = rownames(sorted_md$data)
    
    # align depth group to same taxa
    depth_group = depth_group_fac[names(y)]
    depth_group = droplevels(depth_group)
    names(depth_group) = names(y)
    
    cat("iter", counter, "-", bone, "\n")
    
    # phylogenetic ANOVA
    mod = aov.phylo(y ~ depth_group, phy = test.tree, nsim = 1000)
    
    s = attr(mod, "summary")
    bone_p[counter, bone] = s$`Pr(>F) given phy`[1]
    model_summaries[[counter]][[bone]] = s
    
    # Compute effect sizes once
    if (counter == 1) {
      deep_vals = y[depth_group == "Deep"]
      shallow_vals = y[depth_group == "Shallow"]
      
      hedges_g_by_bone[bone] = hedges_g(deep_vals, shallow_vals)
      deep_mean_by_bone[bone] = mean(deep_vals, na.rm = TRUE)
      shallow_mean_by_bone[bone] = mean(shallow_vals, na.rm = TRUE)
      pct_diff_by_bone[bone] = percent_diff(deep_vals, shallow_vals)
    }
  }
}

# Mean p-values per bone
mean_p = sapply(bone_p, mean, na.rm = TRUE)
sd_p = sapply(bone_p, sd, na.rm = TRUE)
mc_se = sd_p / sqrt(n_iter)

results = data.frame(
  Bone = names(mean_p),
  Mean_Phylo_P = as.numeric(mean_p),
  SD_Phylo_P = as.numeric(sd_p),
  MC_SE = as.numeric(mc_se),
  Shallow_Mean = as.numeric(shallow_mean_by_bone[names(mean_p)]),
  Deep_Mean = as.numeric(deep_mean_by_bone[names(mean_p)]),
  Percent_Difference = as.numeric(pct_diff_by_bone[names(mean_p)]),
  Hedges_g = as.numeric(hedges_g_by_bone[names(mean_p)])
)

results



