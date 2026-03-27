BMD = read.csv("./BMD Density Metrics/Avg_BMD_Results.csv")
BVF = read.csv("./BMD Density Metrics/Avg_Porosity_Results.csv")
Thick = read.csv("./BMD Density Metrics/Avg_Thickness_Results.csv")

BMD_bones = unique(BMD$Bone)
BVF_bones = unique(BVF$Bone)

for (i in 1:length(BMD_bones)) {
  print(BMD_bones[i])
  print(shapiro.test(subset(BMD, Bone == BMD_bones[i])$Mean_Hydroxyapatite))
}

for (i in 1:length(BVF_bones)) {
  print(BVF_bones[i])
  print(shapiro.test(subset(BVF, Bone == BVF_bones[i])$Mean_BVF))
}

for (i in 1:length(BVF_bones)) {
  print(BVF_bones[i])
  print(shapiro.test(subset(Thick, Bone == BVF_bones[i])$Mean_Thickness))
}
