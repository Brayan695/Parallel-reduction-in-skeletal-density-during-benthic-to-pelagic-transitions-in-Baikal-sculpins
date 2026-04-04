library(phytools)
library(nlme)
library(phylolm)

test.tree = read.tree(text = "(Batrachocottus_multiradiatus:0.000133527,((Asprocottus_platycephalus:0.000311074,Limnocottus_pallidus:0.000235233)94:1.1743e-05,(((Comephorus_baikalensis:0.000226127,Comephorus_dybowskii:0.000331617)100:0.000671369,(((Cottocomephorus_grewingkii:0.00028322,Cottocomephorus_inermis:0.000550948)100:0.003170856,Paracottus_knerii:0.001606325)100:4.1879e-05,Procottus_jeittelesii:0.001218391)100:4.9774e-05)100:0.000237131,Neocottus_thermalis:0.000257491)94:7.33e-06)100:0.000157714);")

hydroxy = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/Test/Avg_BMD_Results - Copy.csv")
thickness = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/Test/Thickness.csv")
porosity = read.csv("C:/Users/Brayan Gutierrez/Desktop/Lab/BVF Results/AVG_BVF.csv")

data1 = merge(hydroxy, thickness, by = c("Species", 'Bone'))
data = merge(data1, porosity, by = c("Species", 'Bone'))

bones = unique(data$Bone)

model_summariesT = list()
model_summariesP = list()
model_summariesPT = list()

for (bone in bones) {
  bone_data = subset(data, Bone == bone)
  
  BMD = bone_data$Mean_Hydroxyapatite
  thick = bone_data$Thickness
  por = bone_data$Mean_BVF
  
  rownames(bone_data) = bone_data$Species
  
  gl1 = phylolm(Mean_Hydroxyapatite~Thickness, data = bone_data, phy = test.tree)
  
  gl2 = phylolm(Mean_Hydroxyapatite~Mean_BVF, data = bone_data, phy = test.tree)
  
  gl3 = phylolm(Mean_Hydroxyapatite~Mean_BVF+Thickness, data = bone_data, phy = test.tree)
  
  model_summariesT[[bone]] = summary(gl1)
  model_summariesP[[bone]] = summary(gl2)
  model_summariesPT[[bone]] = summary(gl3)
  
  plot(thick, BMD, main = paste(bone, "Thickness"), ylab = 'Mean % Hydroxyapatite', xlab = 'Mean Bone Thickness')
  lmodel = lm(BMD~thick)
  abline(a=coef(lmodel)[1], b=coef(lmodel)[2])
  
  plot(por, BMD, main = paste(bone, "BVF"), ylab = 'Mean % Hydroxyapatite', xlab = 'Mean Bone Volume Fraction')
  lmodel = lm(BMD~por)
  abline(a=coef(lmodel)[1], b=coef(lmodel)[2])
  
}

model_summariesT$Ceratohyal
model_summariesT$Fifth_Ceratobranchial
model_summariesT$Neurocranium
model_summariesT$Left_Dentary

model_summariesP$Ceratohyal
model_summariesP$Fifth_Ceratobranchial
model_summariesP$Neurocranium
model_summariesP$Left_Dentary

model_summariesPT$Ceratohyal
model_summariesPT$Fifth_Ceratobranchial
model_summariesPT$Neurocranium
model_summariesPT$Left_Dentary
