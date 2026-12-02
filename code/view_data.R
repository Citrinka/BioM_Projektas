library(car)

proj <- "/Users/kuril/Desktop/VU/5_semestras/Biometrija/Projektas C/BioM_Projektas"

data <- read.csv(file.path(proj, "data", "Grupe_C.csv"), 
                 header=TRUE, sep=";", dec=".")

str(data)
ls(data)    # koks objekto pavadinimas?
dim(data)   # kiek eilučių iš stulpelių?  --> 1904   29
names(data) # stulpelių pavadinima

#dim(data$patient_id)

vars <- c("patient_id", "brca1", "muc16", "ahnak2",
          "age_at_diagnosis", "tumor_size", "er_status", "neoplasm_histologic_grade",
          "mutation_count", "her2_status", "overall_survival_months", "overall_survival")

str(data[vars])

sum(is.na(data$patient_id)) # 0

str(data [, c("brca1", "brca1_mut", "muc16", "muc16_mut", "ahnak2", "ahnak2_mut")])
summary(data [, c("brca1", "brca1_mut", "muc16", "muc16_mut", "ahnak2", "ahnak2_mut")])
# bra1, muc16, ahnak2 --> raiška
# bra1_mut, muc16_mut, ahnak2_mut --> mutacijos


#Perkodavimas:
# ER statusas: X, bazinė kategorija Negative
data$er_status <- factor(data$er_status, levels = c("Negative", "Positive"))

# HER2 statusas: tavo Y, 0/1
data$her2_01 <- recode(data$her2_status, "'Negative'=0; 'Positive'=1", as.factor = FALSE)

# Laipsnis: kategorinis, bazinis 1
data$neoplasm_histologic_grade <- factor(data$neoplasm_histologic_grade, levels = c(1, 2, 3))
                         
# Išgyvenamumas Kokso modeliui: mirtis = 1, gyva = 0
data$mirtis <- recode(data$overall_survival, "0=1; 1=0", as.factor = FALSE)
                         

