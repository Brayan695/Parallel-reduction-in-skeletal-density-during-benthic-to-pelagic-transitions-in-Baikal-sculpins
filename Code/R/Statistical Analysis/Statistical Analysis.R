library(phytools)
library(nlme)
library(phylolm)

test.tree = read.tree(text = '((((Cottocomephorus_inermis:0.550948,Cottocomephorus_grewingkii:0.28322):3.170856,Paracottus_knerii:1.606325):0.041879,((Comephorus_baikalensis:0.226127,Comephorus_dybowskii:0.331617):0.671369,(((Neocottus_thermalis:0.257491,Asprocottus_platycephalus:0.311074):0.00733,Limnocottus_pallidus:0.235233):0.011743,Batrachocottus_multiradiatus:0.133527):0.237131)):0.049774,Procottus_jeittelesii:1.218391);')

test.tree$edge.length[is.nan(test.tree$edge.length)] = .4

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
