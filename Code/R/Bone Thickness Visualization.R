library(ggplot2)
library(tidyr)
library(dplyr)

data = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/Code/BaikalSculpinBoneDensity/Data Records/Bone Thickness Measurements - Sheet1.csv")

data_long = data %>% 
  pivot_longer(cols = c("Dentary.Avg.Thickness", 
                        "Neurocranium.Avg.Thickness", 
                        "Ceratohyal.Avg.Thickness", 
                        "Fifth.Ceratobranchial.Avg.Thickness"), 
               names_to = "Bone", 
               values_to = "Thickness")

data_summary = data_long %>% 
  group_by(Species, Bone) %>% 
  summarize(mean = mean(Thickness, na.rm = TRUE), 
            sd = sd(Thickness, na.rm = TRUE), 
            n = n(), 
            se = sd / sqrt(n))

species_order = c("Cottocomephorus alexandrae", "Cottocomephorus inermis", "Cottocomephorus grewingkii",  
                   "Paracottus knerri", "Comephorus baikalensis", "Comephorus dybowskii",  
                   "Neocottus thermalis", "Asprocottus platycephalus", "Limnocottus pallidus",  
                   "Batrachocottus multiradiatus", "Procottus jeittelesii")

ggplot(data_summary, aes(x = Species, y = mean, fill = Bone)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), 
                position = position_dodge(0.9), 
                width = 0.25) +
  labs(title = "Average Bone Thickness by Species", 
       x = "Species", 
       y = "Average Thickness (mm)", 
       fill = "Bone") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  scale_fill_manual(values = c('#648FFF', '#FFB000', '#DC267F', '#FE6100'),
                    name = 'Bone',
                    breaks = c('Ceratohyal.Avg.Thickness', 'Dentary.Avg.Thickness', 'Fifth.Ceratobranchial.Avg.Thickness', 'Neurocranium.Avg.Thickness'),
                    labels = c('Ceratohyal', 'Dentary', 'Fifth Ceratobranchial', 'Neurocranium'))

# Individual Bone-Specific Plots
bones = unique(data_summary$Bone)

for (bone in bones) {
  # Filter data for the current bone
  bone_data = subset(data_summary, Bone == bone)
  
  # Assign a bone name based on the bone title
  name = switch(bone,
                 'Dentary.Avg.Thickness' = 'Dentary',
                 'Fifth.Ceratobranchial.Avg.Thickness' = 'Fifth Ceratobranchial',
                 'Neurocranium.Avg.Thickness' = 'Neurocranium',
                 'Ceratohyal.Avg.Thickness' = 'Ceratohyal')
  
  # Assign a color based on the bone
  color = switch(name,
                  'Dentary' = '#FFB000',
                  'Fifth Ceratobranchial' = '#DC267F',
                  'Neurocranium' = '#FE6100',
                  'Ceratohyal' = '#648FFF')
  
  # Create the plot for the current bone
  p = ggplot(bone_data, aes(x = factor(Species, levels = species_order), y = mean, fill = Species)) +
    geom_bar(stat = "identity", position = "dodge", fill = color) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), 
                  position = position_dodge(0.9), 
                  width = 0.25) +
    labs(title = paste("Average Thickness for", name), 
         x = "Species", 
         y = "Average Thickness (mm)", 
         fill = "Species") +
    coord_flip() +                                                  # Flip the coordinates
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1))
  
  # Print the plot
  print(p)
}
