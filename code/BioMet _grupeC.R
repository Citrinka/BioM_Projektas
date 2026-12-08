# BioMet_grupeC.R
# Biometrija, grupė C. Krūties vėžio duomenų statistinė analizė
#
# Bendri klinikiniai X: age_at_diagnosis, tumor_size,
#                       neoplasm_histologic_grade
# Genų raiškos X:       brca1, muc16, ahnak2
#
# Baigtys:
#   A dalis: tiesinė regresija,  mutation_count
#   B dalis: logistinė regresija, her2_status
#   C dalis: Kokso regresija,    overall_survival_months + overall_survival
#
# Prieš paleidžiant: darbo katalogas turi būti aplankas, kuriame yra
# šis failas ir Grupe_C.RData (RStudio: Session -> Set Working Directory
# -> To Source File Location).

# ------------------------------------------------------------------------------------------------------------------------------
# 0. Paketai

paketai <- c("car", "lmtest", "sandwich", "pROC", "survival", "survminer",
             "tidyverse", "gtsummary", "flextable", "broom.helpers")
for (p in paketai) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(tidyverse)
library(car)
library(pROC)
library(survival)
library(survminer)
library(gtsummary)
library(flextable)


# 1. Duomenų nuskaitymas
# Grupe_C.RData buvo sukurtas vieną kartą iš CSV failo šiuo kodu:
#duomenys <- read.csv("data/Grupe_C.csv", sep = ";", dec = ".",
#                     na.strings = c("", "NA"),
#                     stringsAsFactors = FALSE, check.names = FALSE)
#save(duomenys, file = "Grupe_C.RData")

load("Grupe_C.RData")   # sukuria objektą `duomenys` (1904 eilutės)


# --- 2. Analizei reikalingų duomenų paruošimas (bendras visoms regresijoms) ---
x_kintamieji <- c("age_at_diagnosis", "tumor_size",
                  "neoplasm_histologic_grade", "brca1", "muc16", "ahnak2")
analizes_kintamieji <- c("mutation_count", "her2_status",
                         "overall_survival_months", "overall_survival",
                         x_kintamieji)

analizes_duomenys <- na.omit(duomenys[, analizes_kintamieji])

# Histologinis laipsnis kategorinis (1 = atskaitos grupė)
analizes_duomenys$neoplasm_histologic_grade <- factor(
  analizes_duomenys$neoplasm_histologic_grade, levels = c(1, 2, 3))

# HER2: Negative = atskaitos grupė
analizes_duomenys$her2_status <- factor(
  analizes_duomenys$her2_status, levels = c("Negative", "Positive"))

cat("Stebėjimų analizėje:", nrow(analizes_duomenys), "iš", nrow(duomenys), "\n")  # 1770


#!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
# 3. Aprašomoji statistika (1 lentelė)    DĖL ŠITO NEŽINAU, NES REIKIA KORYNOS LENTELĖS KODĄ
aprasomoji_lentele <- analizes_duomenys %>%
  mutate(overall_survival = factor(overall_survival, levels = c(1, 0),
                                   labels = c("Gyva", "Mirusi"))) %>%
  tbl_summary(
    include = c(age_at_diagnosis, tumor_size, neoplasm_histologic_grade,
                brca1, muc16, ahnak2, mutation_count, her2_status,
                overall_survival_months, overall_survival),
    statistic = all_continuous() ~ "{median} ({p25}–{p75})",
    digits = list(c(tumor_size, mutation_count) ~ 0,
                  c(age_at_diagnosis, overall_survival_months) ~ 1,
                  c(brca1, muc16, ahnak2) ~ 2,
                  all_categorical() ~ c(0, 1)),
    label = list(age_at_diagnosis ~ "age_at_diagnosis (metai)",
                 tumor_size ~ "tumor_size (mm)",
                 overall_survival_months ~ "overall_survival_months (mėn.)")
  ) %>%
  modify_header(label = "**Kintamasis**")
print(aprasomoji_lentele)

aprasomoji_lentele %>%
  as_flex_table() %>%
  save_as_docx(path = "1_lentele_aprasomoji_statistika.docx")





# ------------------------------------------------------------------------------
# A DALIS. TIESINĖ REGRESIJA (mutation_count)
# Haroldas

# 1. Analizei reikalingų duomenų paruošimas
lin_duomenys <- analizes_duomenys

# Histologinis laipsnis yra ranginis kintamasis (1, 2, 3), todėl
# pagrindiniame modelyje jį laikome kategoriniu (faktoriumi).
lin_duomenys$neoplasm_histologic_grade <- factor(
  lin_duomenys$neoplasm_histologic_grade,
  levels = c(1, 2, 3)
)

n_pries <- nrow(lin_duomenys)
lin_duomenys <- lin_duomenys[complete.cases(lin_duomenys), ]
n_po <- nrow(lin_duomenys)

cat("Stebėjimų prieš pašalinant trūkstamas reikšmes:", n_pries, "\n")
cat("Stebėjimų modelyje:", n_po, "\n")
cat("Pašalinta stebėjimų dėl trūkstamų reikšmių:", n_pries - n_po, "\n\n")

# 3. Aprašomoji statistika
cat("mutation_count aprašomoji statistika visame duomenų rinkinyje:\n")
print(summary(duomenys$mutation_count))
cat("\nmutation_count aprašomoji statistika modelio imtyje:\n")
print(summary(lin_duomenys$mutation_count))
cat("\nHistologinio laipsnio dažniai ir procentai modelio imtyje:\n")
grade_dazniai <- table(
  lin_duomenys$neoplasm_histologic_grade
)

grade_procentai <- prop.table(grade_dazniai) * 100

grade_lentele <- data.frame(
  Laipsnis = names(grade_dazniai),
  N = as.vector(grade_dazniai),
  Procentai = round(as.vector(grade_procentai), 2)
)

print(grade_lentele)

skaitiniai <- c(
  "mutation_count", "age_at_diagnosis", "tumor_size",
  "brca1", "muc16", "ahnak2"
)

aprasomoji <- t(sapply(lin_duomenys[, skaitiniai], function(x) {
  c(
    n = sum(!is.na(x)),
    vidurkis = mean(x),
    SD = sd(x),
    mediana = median(x),
    minimumas = min(x),
    maksimumas = max(x)
  )
}))
cat("\nAprašomosios statistikos lentelė:\n")
print(round(aprasomoji, 3))


# 4. Koreliacinė analizė
# Histologinį laipsnį paverčiame skaitine rangine reikšme
koreliacijos_duomenys <- lin_duomenys[, c("mutation_count", x_kintamieji)]

koreliacijos_duomenys$neoplasm_histologic_grade <-
  as.numeric(as.character(
    koreliacijos_duomenys$neoplasm_histologic_grade
  ))

# Apskaičiuojama Spearmano koreliacijų matrica
spearman_koreliacija <- cor(
  koreliacijos_duomenys,
  method = "spearman",
  use = "complete.obs"
)

# Rezultatų pateikimas
print(round(spearman_koreliacija, 3))

# 5. Pradiniai grafikai
# 1 pav. Priklausomo kintamojo mutation_count pasiskirstymas.
png("01_mutation_count_pasiskirstymas.png", width = 900, height = 650)
hist(
  lin_duomenys$mutation_count,
  breaks = 30,
  main = "mutation_count pasiskirstymas",
  xlab = "Nustatytų mutacijų skaičius",
  ylab = "Pacienčių skaičius"
)
dev.off()


# 2 pav. Logaritmiškai transformuoto mutation_count pasiskirstymas.
png("02_log1p_mutation_count_pasiskirstymas.png", width = 900, height = 650)
hist(
  log1p(lin_duomenys$mutation_count),
  breaks = 30,
  main = "log1p(mutation_count) pasiskirstymas",
  xlab = "log(1 + mutation_count)",
  ylab = "Pacienčių skaičius"
)
dev.off()


# 3 pav. Mutacijų skaičiaus ryšys su amžiumi.
png("03_mutation_count_amzius.png", width = 900, height = 650)
plot(
  lin_duomenys$age_at_diagnosis,
  lin_duomenys$mutation_count,
  xlab = "Amžius diagnozės metu (metai)",
  ylab = "mutation_count",
  main = "mutation_count ir age_at_diagnosis ryšys",
  pch = 19, col = "grey50"
)
abline(lm(mutation_count ~ age_at_diagnosis, data = lin_duomenys), col = "red", lwd = 2)
dev.off()


# 4 pav. Mutacijų skaičius pagal histologinį laipsnį.
png("04_mutation_count_histologinis_laipsnis.png", width = 900, height = 650)
boxplot(
  mutation_count ~ neoplasm_histologic_grade,
  data = lin_duomenys,
  xlab = "Neoplasm histologic grade",
  ylab = "mutation_count",
  main = "mutation_count pagal histologinį laipsnį"
)
dev.off()


# Kruskalio–Voliso testas
kw_rez <- kruskal.test(
  mutation_count ~ neoplasm_histologic_grade,
  data = lin_duomenys
)

print(kw_rez)

# 6. Poriniai palyginimai, jeigu nustatytas statistiškai
# reikšmingas skirtumas tarp grupių.
if (kw_rez$p.value < 0.05) {
  
  poriniai <- pairwise.wilcox.test(
    lin_duomenys$mutation_count,
    lin_duomenys$neoplasm_histologic_grade,
    p.adjust.method = "holm",
    exact = FALSE
  )
  
  print(poriniai)
}

# 7. Tiesinės regresijos modeliai
# Pirmiausia sudaromas modelis su pradine Y reikšme.
# Histologinis laipsnis modelyje yra kategorinis kintamasis.
modelis_raw <- lm(
  mutation_count ~ age_at_diagnosis + tumor_size +
    neoplasm_histologic_grade + brca1 + muc16 + ahnak2,
  data = lin_duomenys
)


# Modelis su pradine Y
print(summary(modelis_raw))

# mutation_count yra skaičiavimo kintamasis ir jo pasiskirstymas
# dešiniškai asimetriškas. Todėl papildomai tikrinamas modelis,
# kuriame naudojama log(1 + mutation_count) transformacija.
modelis_log <- lm(
  log1p(mutation_count) ~ age_at_diagnosis + tumor_size +
    neoplasm_histologic_grade + brca1 + muc16 + ahnak2,
  data = lin_duomenys
)

# Modelis su transformuota Y
print(summary(modelis_log))

# 8. Modelio prielaidų diagnostika
# Keturi standartiniai diagnostiniai grafikai.
png("05_tiesines_regresijos_diagnostika.png", width = 1200, height = 1000)

par(mfrow = c(2, 2))
plot(modelis_log)

dev.off()
par(mfrow = c(1, 1))

cat("\nShapiro-Wilk liekanų normalumo testas (transformuotam modeliui):\n")
print(shapiro.test(residuals(modelis_log)))


cat("\nBreusch-Pagan dispersijos pastovumo testas:\n")
print(lmtest::bptest(modelis_log))

cat("\nMultikolinearumo diagnostika (VIF / GVIF):\n")
vif_rez <- car::vif(modelis_log)
print(vif_rez)


# Cook's distance
cook <- cooks.distance(modelis_log)

# Potencialiai įtakingi stebėjimai
itakingi <- which(cook > 4 / length(cook))

cat("Potencialiai įtakingų stebėjimų skaičius:",
    length(itakingi), "\n")

print(itakingi)


# 9. Rezultatų išsaugojimas
write.csv(
  aprasomoji,
  file = "tiesines_regresijos_aprasomoji_statistika.csv",
  row.names = TRUE
)


capture.output(
  summary(modelis_raw),
  file = "tiesine_regresija_pradine_Y.txt"
)

# Robustinės standartinės paklaidos (HC3)
robustiniai_rez <- lmtest::coeftest(
  modelis_log,
  vcov. = sandwich::vcovHC(
    modelis_log,
    type = "HC3"
  )
)

print(robustiniai_rez)

capture.output(
  summary(modelis_log),
  robustiniai_rez,
  file = "tiesine_regresija_transformuota_Y.txt"
)


# ------------------------------------------------------------------------------
# B DALIS. LOGISTINĖ REGRESIJA (...)















# ------------------------------------------------------------------------------
# C DALIS. KOKSO REGRESIJA (overall_survival)