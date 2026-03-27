library(ape)
library(phytools)
library(ggplot2)
library(tidyr)
library(dplyr)

# Define the Newick format tree string
newick = "(((((C._alexandrae,C._inermis),C._grewingkii),P._knerii),((C._baikalensis,C._dybowskii),(((N._thermalis,A._platycephalus),L._pallidus),B._multiradiatus))),P._jeittelesii);"

# Read the Newick string into a phylogenetic tree object
tree = read.tree(text = newick)

# Plot the rectangular cladogram
plotTree(tree, type = "phylogram", ftype = "i", edge.width = 2)

# Load CSV data
test_data = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/BVF Results/BVF Results.csv")

data_long = test_data %>% 
  pivot_longer(cols = c("Dentary", 
                        "Neurocranium", 
                        "Ceratohyal", 
                        "Fifth.Ceratobranchial"), 
               names_to = "Bone", 
               values_to = "BVF")

# List of bones to process
bones_list = c('Neurocranium', 'Fifth.Ceratobranchial', 'Dentary', 'Ceratohyal')

# Subset relevant rows for species in the tree
species_in_tree = c("A._platycephalus", "C._baikalensis", "C._dybowskii", 
                     "C._grewingkii", "C._inermis", "P._knerii", 
                     "C._alexandrae", "P._jeittelesii", "L._pallidus", 
                     "N._thermalis", "B._multiradiatus")

species_order = c("C._alexandrae", "C._inermis", "C._grewingkii",
                   "P._knerii", "C._baikalensis", "C._dybowskii",
                   "N._thermalis", "A._platycephalus", "L._pallidus",
                   "B._multiradiatus", "P._jeittelesii")

# Filter data for relevant species and bones
filtered_data = data_long[data_long$Species %in% species_in_tree & data_long$Bone %in% bones_list, ]

# Calculate the mean of Hydroxyapatite for each bone for each species
mean_BVF = aggregate(BVF ~ Species + Bone, data = filtered_data, FUN = mean)

# Rename columns for clarity
colnames(mean_BVF) = c("Species", "Bone", "Mean_BVF")

# Error bar calculations
data_summary = filtered_data %>% 
  group_by(Species, Bone) %>% 
  summarize(mean = mean(BVF, na.rm = TRUE), 
            sd = sd(BVF, na.rm = TRUE), 
            n = n(), 
            se = sd / sqrt(n))

# Loop through each bone
for (bone in bones_list) {
  
  # Assign a bone name based on the bone title
  name = switch(bone,
                 'Dentary' = 'Dentary',
                 'Fifth.Ceratobranchial' = 'Fifth Ceratobranchial',
                 'Neurocranium' = 'Neurocranium',
                 'Ceratohyal' = 'Ceratohyal')
  
  # Assign a color based on the bone
  color = switch(name,
                  'Dentary' = '#FFB000',
                  'Fifth Ceratobranchial' = '#DC267F',
                  'Neurocranium' = '#FE6100',
                  'Ceratohyal' = '#648FFF')
  
  # Filter data for the current bone
  bone_data = mean_BVF[mean_BVF$Bone == bone, ]
  
  # Filter for species in the tree
  bone_data = bone_data[bone_data$Species %in% species_in_tree, ]
  
  # Subset Known column
  bone_matrix = as.matrix(bone_data['Mean_BVF'])
  
  # Set row names to species names
  rownames(bone_matrix) = bone_data$Species
  
  # Plot the tree with barplot for the current bone using the assigned color
  plotTree.barplot(tree, bone_matrix, 
                   args.barplot = list(xlim = c(0.0, 1.0), 
                                       col = color, 
                                       xaxt = "n"))
  
  # Add custom x-axis evenly spaced tick marks at intervals of 0.1
  axis(1, at = seq(0, 1, by = 0.1), labels = sprintf("%.1f", seq(0, 1, by = 0.1)))
  
  # Add title to the plot
  title(main = paste(name, 'Mean BVF'),
        xlab = 'Mean Bone Volume Fraction',
        cex.main = 1)
  
  # Generate a dot plot with error bars for the current bone
  bone_error_data = data_summary[data_summary$Bone == bone, ]
  
  # Create the ggplot object with horizontal bars and reversed species order
  dot_plot = ggplot(bone_error_data, aes(x = factor(Species, levels = species_order), y = mean)) +
    geom_bar(stat = "identity", fill = color) +                     # Bars for the mean
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),          # Error bars
                  width = 0.2, color = "black") +
    theme_minimal() +
    labs(title = paste(name, "Mean Bone Volume Fraction"),
         x = "Mean Bone Volume Fraction",
         y = "Species") +
    coord_flip() +                                                  # Flip the coordinates
    theme(axis.text.y = element_text(angle = 0, hjust = 1))         # Adjust y-axis text
  
  # Print the updated ggplot object
  print(dot_plot)
}
