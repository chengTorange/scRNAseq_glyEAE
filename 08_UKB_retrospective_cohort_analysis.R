library(MatchIt)
library(dplyr)
library(survival)
library(data.table)
library(readr)
library(ggplot2)

BASE <- "/media/desk16/FANG-Cloud3/Lixiangyi/UKB_MStest_data"
# -------------------- 1. Load data --------------------
drug <- fread(file.path(BASE, "/data_gp_scripts.csv"))
drug <- drug[!duplicated(drug), ] 

body_econm <- read.csv(file.path(BASE, "econm.csv"),sep = ",", header = TRUE)
colnames(body_econm)[1] <- "Participant ID"


pop1 <- read.table(file.path(BASE, "pop.csv"),sep = ",", header = TRUE, quote = "")
colnames(pop1)[1] <- "Participant ID"


instance0_date <- read.csv(file.path(BASE, "data_participant_follow_up_date_birthday.csv"),sep = ",", header = TRUE)
instance0_date <- instance0_date[, c(1, 10)]
names(instance0_date) <- c("Participant.ID", "assessment_date")
colnames(instance0_date)[1] <- "Participant ID"

# -------------------- 2. UKB data handling --------------------
PH_MS   <- "Code has event date matching participants date of birth"
PH_DRUG <- "Code has event date in the future and is presumed to be a place-holder or other system default {2037-07-07}"

# -------------------- 3. Delete self-report MS participants before follow-up date --------------------

has_ms <- function(dise) {
  pos <- grepl("multiple sclerosis", dise, ignore.case = TRUE)
  neg <- grepl("not multiple sclerosis", dise, ignore.case = TRUE)
  sum(pos & !neg)
}

parti1 <- read.csv(file.path(BASE, "data_participant_instance0_diagnos.csv"))
parti2 <- read.csv(file.path(BASE, "data_participant_instance0_diagnos2.csv"))
colnames(parti1)[1] <- "Participant ID"
colnames(parti2)[1] <- "Participant ID"

parti1$MS <- apply(parti1, MARGIN = 1, FUN = has_ms)
parti2$MS <- apply(parti2, MARGIN = 1, FUN = has_ms)

parti <- merge(parti1, parti2, by = "Participant ID")
parti$MS <- parti$MS.x + parti$MS.y
parti <- parti[, c("Participant ID", "MS")]
parti_ms_base0 <- parti[parti$MS > 0, ]

# -------------------- 4. Merge data --------------------
indication_ms <- merge(drug, pop1, by="Participant ID")
all_data <- merge(indication_ms, body_econm, by = "Participant ID")
all_data <- all_data[!is.na(all_data$GP.prescription.records), ]

# -------------------- 5 Extract confounder information --------------------
match_icd <- function(pat) {
  Reduce(`|`, lapply(icd_cols, function(cl) grepl(pat, trimws(hesin_diag[[cl]]))))
}

hesin_diag <- read.csv(file.path(BASE, "./UKB_MStest_data/data_hesin_diag.csv"),sep = ",", header = TRUE, quote = "\"")

id_col   <- grep("participant|eid", names(hesin_diag),ignore.case = TRUE, value = TRUE)[1]
icd_cols <- grep("ICD10", names(hesin_diag), ignore.case = TRUE, value = TRUE)

hesin_diag$COPD         <- match_icd("^J44")
hesin_diag$depression   <- match_icd("^F32|^F33")
hesin_diag$bladder_dx   <- match_icd("^N31")
hesin_diag$hypertension <- match_icd("^I10|^I15")
hesin_diag$diabetes     <- match_icd("^E10|^E11|^E12|^E13|^E14")

idv <- hesin_diag[[id_col]]
comorb <- aggregate(
  hesin_diag[c("COPD","depression","bladder_dx","hypertension","diabetes")],
  by = list(`Participant ID` = idv), FUN = max
)
comorb[2:6] <- lapply(comorb[2:6], as.integer)
comorb$comorbidity_count <- rowSums(comorb[2:6]) 

n_med <- aggregate(`Drug name` ~ `Participant ID`, data = drug,FUN = function(x) length(unique(x)))
names(n_med)[2] <- "n_medications"

# -------------------- 6. Mark mAChR antagonists --------------------
drugs <- c("Anisodamine", "Propantheline", "Tolterodine", "Solifenacin",
           "Darifenacin", "Ipratropium", "Tiotropium", "Glycopyrronium")

drug_col <- "Drug name"    
all_data$Treatment <- grepl(paste(drugs, collapse = "|"),
                            all_data[[drug_col]],
                            ignore.case = TRUE, fixed = FALSE)

# Bladder dysfunction indicated drugs
bladder_specific <- c("Tolterodine", "Solifenacin", "Darifenacin")
all_data$bladder_rx <- grepl(paste(bladder_specific, collapse = "|"),
                             all_data[[drug_col]], ignore.case = TRUE)

all_data <- all_data[!grepl("Code has event date", all_data$`Date prescription was issued`), ]


# -------------------- 7. Covariates list and wash out periods--------------------
covariates <- c("Year.of.birth", "Sex",
                "Ethnic.background...Instance.0",
                "Townsend.deprivation.index.at.recruitment",
                "Smoking.status...Instance.0",
                "Alcohol.intake.frequency....Instance.0",
                "Vitamin.D...Instance.0",
                "Body.mass.index..BMI....Instance.0",
                "Standard.PRS.for.multiple.sclerosis..MS.",
                "Date.G35.first.reported..multiple.sclerosis.")

comorb_cols <- c("COPD","depression","bladder_dx","hypertension",
                 "diabetes","comorbidity_count")

# -------------------- 8. Main analysis pipeline----------------------------------
#Sensitivity analysis A
bladder_rx_id <- unique(all_data[["Participant ID"]][all_data$bladder_rx]) 
sens_A <- all_data[!(all_data[["Participant ID"]] %in% bladder_rx_id), ]

#Sensitivity analysis B
bladder_dx_id <- comorb[["Participant ID"]][comorb$bladder_dx == 1]
exclude_B    <- intersect(bladder_rx_id, bladder_dx_id)
sens_B       <- all_data[!(all_data[["Participant ID"]] %in% exclude_B), ]

SUB_DATA    <- all_data      

washout_thr <- -365      
label       <- "1 year wash out"   

to_date <- function(x) {
  x <- as.character(x)                    
  x[!is.na(x) & nchar(x) > 20] <- NA      
  x[x %in% c("", PH_MS, PH_DRUG)] <- NA   
  as.Date(x)                            
}

# --------------------- 9. mAChR antagonists exposed --------------------------------
treat_info <- SUB_DATA[SUB_DATA$Treatment, ]
treat_info$rx_date <- to_date(treat_info$`Date prescription was issued`)

drug_latest <- aggregate(rx_date ~ `Participant ID`, data = treat_info,
                         FUN = function(x) {
                           x <- x[!is.na(x)]
                           if (length(x) == 0) as.Date(NA) else max(x)
                         })

td <- merge(drug_latest, pop1, by = "Participant ID")
td$drug_date <- td$rx_date
td$ms_date   <- to_date(td$Date.G35.first.reported..multiple.sclerosis.)
td$Time      <- as.numeric(td$drug_date - td$ms_date)   
td <- td[!is.na(td$drug_date), ]                        

nt <- rbind(td[which(td$Time < washout_thr), ], td[is.na(td$Time), ])
nt <- merge(nt, body_econm, by = "Participant ID")
nt <- nt[!duplicated(nt), ]
nt$treat <- 1

# -------------------------10. Non-mAChR antagonists exposed -------------------------
control_ids <- setdiff(unique(SUB_DATA$`Participant ID`),
                       unique(treat_info$`Participant ID`))
ctrl <- pop1[pop1$`Participant ID` %in% control_ids, ]
ctrl <- merge(ctrl, body_econm, by = "Participant ID")
ctrl <- ctrl[!duplicated(ctrl), ]
ctrl$treat <- 0

# ------------------------- 11. Merge and Clean data ----------------------------
trt <- nt[,  c("Participant ID", "treat", covariates)]
ctl <- ctrl[, c("Participant ID", "treat", covariates)]
allx <- rbind(trt, ctl)

allx$ms_date <- to_date(allx$Date.G35.first.reported..multiple.sclerosis.)
allx$MS      <- ifelse(is.na(allx$ms_date), 0, 1)

allx <- allx[!(allx$`Participant ID` %in% parti_ms_base0$`Participant ID`), ]
allx <- merge(allx, instance0_date, by = "Participant ID")
allx$assessment_date <- to_date(allx$assessment_date)

allx <- allx[which(allx$ms_date > allx$assessment_date | is.na(allx$ms_date)), ]

# --------------------------- 12. Merge covariates and fill NA with 0-----------
allx <- merge(allx, comorb, by = "Participant ID", all.x = TRUE)
allx <- merge(allx, n_med,  by = "Participant ID", all.x = TRUE)
allx[comorb_cols][is.na(allx[comorb_cols])] <- 0
allx$n_medications[is.na(allx$n_medications)] <- 0

# -----------------------------13.Missing value handling + factor conversion-----
cl <- allx %>%
  filter(!is.na(Townsend.deprivation.index.at.recruitment),
         !is.na(Vitamin.D...Instance.0),
         !is.na(Body.mass.index..BMI....Instance.0),
         !is.na(Standard.PRS.for.multiple.sclerosis..MS.),
         !is.na(Alcohol.intake.frequency....Instance.0),
         !is.na(Smoking.status...Instance.0),
         !is.na(Ethnic.background...Instance.0)) %>%
  filter(Smoking.status...Instance.0 != "Prefer not to answer",
         Alcohol.intake.frequency....Instance.0 != "Prefer not to answer",
         Ethnic.background...Instance.0 !="Do not know",
         Ethnic.background...Instance.0 !="Prefer not to answer")
cl$Sex <- as.factor(cl$Sex)
cl$Smoking.status...Instance.0 <- as.factor(cl$Smoking.status...Instance.0)
cl$Alcohol.intake.frequency....Instance.0 <- as.factor(cl$Alcohol.intake.frequency....Instance.0)
cl$Ethnic.background...Instance.0 <- as.factor(cl$Ethnic.background...Instance.0)

# --------------------------- 14. PSM analysis--------------------------------------
set.seed(123)
m <- matchit(
  treat ~ Year.of.birth + Sex + Ethnic.background...Instance.0 +
    Townsend.deprivation.index.at.recruitment +
    Smoking.status...Instance.0 +
    Alcohol.intake.frequency....Instance.0 +
    Vitamin.D...Instance.0 +
    Body.mass.index..BMI....Instance.0 +
    Standard.PRS.for.multiple.sclerosis..MS. +
    COPD + depression + bladder_dx + hypertension + diabetes +
    comorbidity_count + n_medications,
  data = cl, method = "nearest", distance = "glm",
  ratio = 2, caliper = 0.2
)

p1 <- cobalt::love.plot(m,binary="std",thresholds = c(m=0.1),abs=T,var.order = "unadjusted") 
ggsave("SMD_loveplot_1year_test.svg", plot = p1, width = 8, height = 6)

# ----------------------------- 15. conditional logistic regression ----------------
md <- match.data(m)
fitx <- clogit(MS ~ treat + strata(subclass), data = md)

ORx <- exp(coef(fitx)["treat"])
CIx <- exp(confint(fitx)["treat", ])
px  <- summary(fitx)$coefficients["treat", "Pr(>|z|)"]

cat(sprintf("【%s】OR = %.4f，95%% CI = %.4f - %.4f，p = %.4f\n",
            label, ORx, CIx[1], CIx[2], px))
print(table(md$treat, md$MS))
