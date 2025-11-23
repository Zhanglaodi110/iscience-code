R code
1.SURVIVAL ALL
rm(list=ls())

# Load necessary packages
library(survival)
library(survminer)
library(dplyr)
library(ggplot2)

# Read data
data <- read.table("data.txt", sep="\t", header=TRUE, check.names = FALSE)
# Ensure EFS, OS, EFS-month, OS-month are numeric
data$EFS <- as.numeric(as.character(data$EFS))
data$OS <- as.numeric(as.character(data$OS))
data$`EFS-month` <- as.numeric(as.character(data$`EFS-month`))
data$`OS-month` <- as.numeric(as.character(data$`OS-month`))

# Create new variables for classification
data$leukocyte_group <- ifelse(data$leukocyte.count.at.diagnosis >= 50, ">=50", "<50")
data$cns_group <- ifelse(data$CNS.status.at.diagnosis == "CNS1", "CNS1", "Other")
data$karyotype_group <- ifelse(data$karyotype.at.diagnosis == "Normal", "Normal", "Abnormal")
data$risk_group_simple <- data$Final.risk.group  # Already classified, use directly

# Check created categorical variables
table(data$leukocyte_group)
table(data$cns_group)
table(data$karyotype_group)
table(data$risk_group_simple)
table(data$group)

#Dataset grouped by leukocyte count
# Leukocyte count >= 50
data_leuko_high <- data[data$leukocyte_group == ">=50", ]
# Leukocyte count < 50
data_leuko_low <- data[data$leukocyte_group == "<50", ]
# Dataset grouped by CNS status
# CNS1
data_cns1 <- data[data$cns_group == "CNS1", ]
# Other CNS status
data_cns_other <- data[data$cns_group == "Other", ]
# Dataset grouped by karyotype
# Normal karyotype
data_karyo_normal <- data[data$karyotype_group == "Normal", ]
# Abnormal karyotype
data_karyo_abnormal <- data[data$karyotype_group == "Abnormal", ]
# Dataset grouped by risk group
# Intermediate risk
data_risk_inter <- data[data$risk_group_simple == "Intermediate", ]
# High risk
data_risk_high <- data[data$risk_group_simple == "High", ]
# 1. Sensitivity Analysis: Leukocyte Count Grouping
# EFS survival analysis for leukocyte count >= 50
fit_leuko_high_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_leuko_high)
plt_leuko_high_efs <- ggsurvplot(fit_leuko_high_efs, 
                                 data = data_leuko_high,
                                 pval = TRUE,
                                 conf.int = TRUE,
                                 risk.table = TRUE,
                                 risk.table.col = "strata",
                                 linetype = "strata",
                                 surv.median.line = "hv",
                                 ggtheme = theme_bw(),
                                 palette = c("#E7B800", "#2E9FDF"),
                                 title = "EFS by Treatment Group (Leukocyte Count >= 50)",
                                 xlab = "months")  # Modify x-axis label
print(plt_leuko_high_efs)
# Save as PDF
pdf("leuko_high_efs.pdf", width = 10, height = 8)
print(plt_leuko_high_efs)
dev.off()

# OS survival analysis for leukocyte count >= 50
fit_leuko_high_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_leuko_high)
plt_leuko_high_os <- ggsurvplot(fit_leuko_high_os, 
                                data = data_leuko_high,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "OS by Treatment Group (Leukocyte Count >= 50)",
                                xlab = "months")  # Modify x-axis label
print(plt_leuko_high_os)
# Save as PDF
pdf("leuko_high_os.pdf", width = 10, height = 8)
print(plt_leuko_high_os)
dev.off()

# EFS survival analysis for leukocyte count < 50
fit_leuko_low_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_leuko_low)
plt_leuko_low_efs <- ggsurvplot(fit_leuko_low_efs, 
                                data = data_leuko_low,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "EFS by Treatment Group (Leukocyte Count < 50)",
                                xlab = "months")  # Modify x-axis label
print(plt_leuko_low_efs)
# Save as PDF
pdf("leuko_low_efs.pdf", width = 10, height = 8)
print(plt_leuko_low_efs)
dev.off()

# OS survival analysis for leukocyte count < 50
fit_leuko_low_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_leuko_low)
plt_leuko_low_os <- ggsurvplot(fit_leuko_low_os, 
                               data = data_leuko_low,
                               pval = TRUE,
                               conf.int = TRUE,
                               risk.table = TRUE,
                               risk.table.col = "strata",
                               linetype = "strata",
                               surv.median.line = "hv",
                               ggtheme = theme_bw(),
                               palette = c("#E7B800", "#2E9FDF"),
                               title = "OS by Treatment Group (Leukocyte Count < 50)",
                               xlab = "months")  # Modify x-axis label
print(plt_leuko_low_os)
# Save as PDF
pdf("leuko_low_os.pdf", width = 10, height = 8)
print(plt_leuko_low_os)
dev.off()
# 2. Sensitivity Analysis: CNS Status Grouping
# EFS survival analysis for CNS1
fit_cns1_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_cns1)
plt_cns1_efs <- ggsurvplot(fit_cns1_efs, 
                           data = data_cns1,
                           pval = TRUE,
                           conf.int = TRUE,
                           risk.table = TRUE,
                           risk.table.col = "strata",
                           linetype = "strata",
                           surv.median.line = "hv",
                           ggtheme = theme_bw(),
                           palette = c("#E7B800", "#2E9FDF"),
                           title = "EFS by Treatment Group (CNS1)",
                           xlab = "months")  # Modify x-axis label
print(plt_cns1_efs)
# Save as PDF
pdf("cns1_efs.pdf", width = 10, height = 8)
print(plt_cns1_efs)
dev.off()

# OS survival analysis for CNS1
fit_cns1_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_cns1)
plt_cns1_os <- ggsurvplot(fit_cns1_os, 
                          data = data_cns1,
                          pval = TRUE,
                          conf.int = TRUE,
                          risk.table = TRUE,
                          risk.table.col = "strata",
                          linetype = "strata",
                          surv.median.line = "hv",
                          ggtheme = theme_bw(),
                          palette = c("#E7B800", "#2E9FDF"),
                          title = "OS by Treatment Group (CNS1)",
                          xlab = "months")  # Modify x-axis label
print(plt_cns1_os)
# Save as PDF
pdf("cns1_os.pdf", width = 10, height = 8)
print(plt_cns1_os)
dev.off()

# EFS survival analysis for other CNS status
fit_cns_other_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_cns_other)
plt_cns_other_efs <- ggsurvplot(fit_cns_other_efs, 
                                data = data_cns_other,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "EFS by Treatment Group (CNS Other)",
                                xlab = "months")  # Modify x-axis label
print(plt_cns_other_efs)
# Save as PDF
pdf("cns_other_efs.pdf", width = 10, height = 8)
print(plt_cns_other_efs)
dev.off()

# OS survival analysis for other CNS status
fit_cns_other_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_cns_other)
plt_cns_other_os <- ggsurvplot(fit_cns_other_os, 
                               data = data_cns_other,
                               pval = TRUE,
                               conf.int = TRUE,
                               risk.table = TRUE,
                               risk.table.col = "strata",
                               linetype = "strata",
                               surv.median.line = "hv",
                               ggtheme = theme_bw(),
                               palette = c("#E7B800", "#2E9FDF"),
                               title = "OS by Treatment Group (CNS Other)",
                               xlab = "months")  # Modify x-axis label
print(plt_cns_other_os)
# Save as PDF
pdf("cns_other_os.pdf", width = 10, height = 8)
print(plt_cns_other_os)
dev.off()
# 3. Sensitivity Analysis: Karyotype Grouping
# EFS survival analysis for normal karyotype
fit_karyo_normal_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_karyo_normal)
plt_karyo_normal_efs <- ggsurvplot(fit_karyo_normal_efs, 
                                   data = data_karyo_normal,
                                   pval = TRUE,
                                   conf.int = TRUE,
                                   risk.table = TRUE,
                                   risk.table.col = "strata",
                                   linetype = "strata",
                                   surv.median.line = "hv",
                                   ggtheme = theme_bw(),
                                   palette = c("#E7B800", "#2E9FDF"),
                                   title = "EFS by Treatment Group (Normal Karyotype)",
                                   xlab = "months")  # Modify x-axis label
print(plt_karyo_normal_efs)
# Save as PDF
pdf("karyo_normal_efs.pdf", width = 10, height = 8)
print(plt_karyo_normal_efs)
dev.off()

# OS survival analysis for normal karyotype
fit_karyo_normal_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_karyo_normal)
plt_karyo_normal_os <- ggsurvplot(fit_karyo_normal_os, 
                                  data = data_karyo_normal,
                                  pval = TRUE,
                                  conf.int = TRUE,
                                  risk.table = TRUE,
                                  risk.table.col = "strata",
                                  linetype = "strata",
                                  surv.median.line = "hv",
                                  ggtheme = theme_bw(),
                                  palette = c("#E7B800", "#2E9FDF"),
                                  title = "OS by Treatment Group (Normal Karyotype)",
                                  xlab = "months")  # Modify x-axis label
print(plt_karyo_normal_os)
# Save as PDF
pdf("karyo_normal_os.pdf", width = 10, height = 8)
print(plt_karyo_normal_os)
dev.off()

# EFS survival analysis for abnormal karyotype
fit_karyo_abnormal_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_karyo_abnormal)
plt_karyo_abnormal_efs <- ggsurvplot(fit_karyo_abnormal_efs, 
                                     data = data_karyo_abnormal,
                                     pval = TRUE,
                                     conf.int = TRUE,
                                     risk.table = TRUE,
                                     risk.table.col = "strata",
                                     linetype = "strata",
                                     surv.median.line = "hv",
                                     ggtheme = theme_bw(),
                                     palette = c("#E7B800", "#2E9FDF"),
                                     title = "EFS by Treatment Group (Abnormal Karyotype)",
                                     xlab = "months")  # Modify x-axis label
print(plt_karyo_abnormal_efs)
# Save as PDF
pdf("karyo_abnormal_efs.pdf", width = 10, height = 8)
print(plt_karyo_abnormal_efs)
dev.off()

# OS survival analysis for abnormal karyotype
fit_karyo_abnormal_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_karyo_abnormal)
plt_karyo_abnormal_os <- ggsurvplot(fit_karyo_abnormal_os, 
                                    data = data_karyo_abnormal,
                                    pval = TRUE,
                                    conf.int = TRUE,
                                    risk.table = TRUE,
                                    risk.table.col = "strata",
                                    linetype = "strata",
                                    surv.median.line = "hv",
                                    ggtheme = theme_bw(),
                                    palette = c("#E7B800", "#2E9FDF"),
                                    title = "OS by Treatment Group (Abnormal Karyotype)",
                                    xlab = "months")  # Modify x-axis label
print(plt_karyo_abnormal_os)
# Save as PDF
pdf("karyo_abnormal_os.pdf", width = 10, height = 8)
print(plt_karyo_abnormal_os)
dev.off()
# 4. Sensitivity Analysis: Risk Group Grouping
# EFS survival analysis for intermediate risk group
fit_risk_inter_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_risk_inter)
plt_risk_inter_efs <- ggsurvplot(fit_risk_inter_efs, 
                                 data = data_risk_inter,
                                 pval = TRUE,
                                 conf.int = TRUE,
                                 risk.table = TRUE,
                                 risk.table.col = "strata",
                                 linetype = "strata",
                                 surv.median.line = "hv",
                                 ggtheme = theme_bw(),
                                 palette = c("#E7B800", "#2E9FDF"),
                                 title = "EFS by Treatment Group (Intermediate Risk)",
                                 xlab = "months")  # Modify x-axis label
print(plt_risk_inter_efs)
# Save as PDF
pdf("risk_inter_efs.pdf", width = 10, height = 8)
print(plt_risk_inter_efs)
dev.off()

# OS survival analysis for intermediate risk group
fit_risk_inter_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_risk_inter)
plt_risk_inter_os <- ggsurvplot(fit_risk_inter_os, 
                                data = data_risk_inter,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "OS by Treatment Group (Intermediate Risk)",
                                xlab = "months")  # Modify x-axis label
print(plt_risk_inter_os)
# Save as PDF
pdf("risk_inter_os.pdf", width = 10, height = 8)
print(plt_risk_inter_os)
dev.off()

# EFS survival analysis for high risk group
fit_risk_high_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_risk_high)
plt_risk_high_efs <- ggsurvplot(fit_risk_high_efs, 
                                data = data_risk_high,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "EFS by Treatment Group (High Risk)",
                                xlab = "months")  # Modify x-axis label
print(plt_risk_high_efs)
# Save as PDF
pdf("risk_high_efs.pdf", width = 10, height = 8)
print(plt_risk_high_efs)
dev.off()

# OS survival analysis for high risk group
fit_risk_high_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_risk_high)
plt_risk_high_os <- ggsurvplot(fit_risk_high_os, 
                               data = data_risk_high,
                               pval = TRUE,
                               conf.int = TRUE,
                               risk.table = TRUE,
                               risk.table.col = "strata",
                               linetype = "strata",
                               surv.median.line = "hv",
                               ggtheme = theme_bw(),
                               palette = c("#E7B800", "#2E9FDF"),
                               title = "OS by Treatment Group (High Risk)",
                               xlab = "months")  # Modify x-axis label
print(plt_risk_high_os)
# Save as PDF
pdf("risk_high_os.pdf", width = 10, height = 8)
print(plt_risk_high_os)
dev.off()
# 5. Survival Analysis for Original Matched Data (1:4)
# EFS survival analysis for original data
fit_orig_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data)
plt_orig_efs <- ggsurvplot(fit_orig_efs, 
                           data = data,
                           pval = TRUE,
                           conf.int = TRUE,
                           risk.table = TRUE,
                           risk.table.col = "strata",
                           linetype = "strata",
                           surv.median.line = "hv",
                           ggtheme = theme_bw(),
                           palette = c("#E7B800", "#2E9FDF"),
                           title = "EFS by Treatment Group (1:4 Matching - Original)",
                           xlab = "months")  # Modify x-axis label
print(plt_orig_efs)
# Save as PDF
pdf("match_orig_efs.pdf", width = 10, height = 8)
print(plt_orig_efs)
dev.off()

# OS survival analysis for original data
fit_orig_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data)
plt_orig_os <- ggsurvplot(fit_orig_os, 
                          data = data,
                          pval = TRUE,
                          conf.int = TRUE,
                          risk.table = TRUE,
                          risk.table.col = "strata",
                          linetype = "strata",
                          surv.median.line = "hv",
                          ggtheme = theme_bw(),
                          palette = c("#E7B800", "#2E9FDF"),
                          title = "OS by Treatment Group (1:4 Matching - Original)",
                          xlab = "months")  # Modify x-axis label
print(plt_orig_os)
# Save as PDF
pdf("match_orig_os.pdf", width = 10, height = 8)
print(plt_orig_os)
dev.off()
# Calculate Cox Proportional Hazards Models to Obtain HR and P-values
# Create function to run Cox models and save results
run_cox_model <- function(data, subgroup_name) {
  # EFS
  cox_efs <- coxph(Surv(`EFS-month`, EFS) ~ group, data=data)
  # OS
  cox_os <- coxph(Surv(`OS-month`, OS) ~ group, data=data)
  
  # Extract HR and P-values
  hr_efs <- exp(coef(cox_efs))
  hr_ci_efs <- exp(confint(cox_efs))
  p_efs <- summary(cox_efs)$coefficients[, "Pr(>|z|)"]
  
  hr_os <- exp(coef(cox_os))
  hr_ci_os <- exp(confint(cox_os))
  p_os <- summary(cox_os)$coefficients[, "Pr(>|z|)"]
  
  # Create results table
  result <- data.frame(
    Subgroup = subgroup_name,
    Outcome = c("EFS", "OS"),
    HR = c(hr_efs, hr_os),
    Lower_CI = c(hr_ci_efs[1], hr_ci_os[1]),
    Upper_CI = c(hr_ci_efs[2], hr_ci_os[2]),
    P_value = c(p_efs, p_os),
    n_HBV = c(sum(data$group == "HBV"), sum(data$group == "HBV")),
    n_NO_HBV = c(sum(data$group == "NO-HBV"), sum(data$group == "NO-HBV")),
    Events_HBV = c(sum(data$group == "HBV" & data$EFS == 1), sum(data$group == "HBV" & data$OS == 1)),
    Events_NO_HBV = c(sum(data$group == "NO-HBV" & data$EFS == 1), sum(data$group == "NO-HBV" & data$OS == 1))
  )
  
  return(result)
}

# Run Cox models for all subgroups
results <- rbind(
  # Original data (full)
  run_cox_model(data, "Overall"),
  
  # Leukocyte count grouping
  run_cox_model(data_leuko_high, "Leukocyte count >= 50"),
  run_cox_model(data_leuko_low, "Leukocyte count < 50"),
  
  # CNS status grouping
  run_cox_model(data_cns1, "CNS1"),
  run_cox_model(data_cns_other, "CNS Other"),
  
  # Karyotype grouping
  run_cox_model(data_karyo_normal, "Normal karyotype"),
  run_cox_model(data_karyo_abnormal, "Abnormal karyotype"),
  
  # Risk group grouping
  run_cox_model(data_risk_inter, "Intermediate risk"),
  run_cox_model(data_risk_high, "High risk")
)

# Format HR, CI and P-values
results$HR_CI <- sprintf("%.2f (%.2f-%.2f)", results$HR, results$Lower_CI, results$Upper_CI)
results$P_formatted <- sprintf("%.4f", results$P_value)
results$P_formatted <- ifelse(results$P_value < 0.05, paste0(results$P_formatted, "*"), results$P_formatted)

# Print sensitivity analysis results table
print(results[, c("Subgroup", "Outcome", "HR_CI", "P_formatted", "n_HBV", "n_NO_HBV", "Events_HBV", "Events_NO_HBV")])

# Create forest plots for Cox regression results
# Use only EFS results for forest plot
forest_data_efs <- results[results$Outcome == "EFS", ]
forest_data_efs$Subgroup <- factor(forest_data_efs$Subgroup, levels = rev(unique(forest_data_efs$Subgroup)))

# Create EFS forest plot
efs_forest <- ggplot(forest_data_efs, aes(x = HR, y = Subgroup)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  scale_x_continuous(trans = "log10") +
  labs(x = "Hazard Ratio (log scale)", y = "", 
       title = "Forest Plot of EFS Hazard Ratios by Subgroup",
       subtitle = "HBV vs. NO-HBV") +
  theme_bw() +
  theme(plot.title = element_text(face = "bold"),
        axis.text.y = element_text(size = 10)) +
  annotate("text", x = max(forest_data_efs$Upper_CI) * 1.1, 
           y = 1:nrow(forest_data_efs), 
           label = forest_data_efs$P_formatted, hjust = 0)

# Use only OS results for forest plot
forest_data_os <- results[results$Outcome == "OS", ]
forest_data_os$Subgroup <- factor(forest_data_os$Subgroup, levels = rev(unique(forest_data_os$Subgroup)))

# Create OS forest plot
os_forest <- ggplot(forest_data_os, aes(x = HR, y = Subgroup)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  scale_x_continuous(trans = "log10") +
  labs(x = "Hazard Ratio (log scale)", y = "", 
       title = "Forest Plot of OS Hazard Ratios by Subgroup",
       subtitle = "HBV vs. NO-HBV") +
  theme_bw() +
  theme(plot.title = element_text(face = "bold"),
        axis.text.y = element_text(size = 10)) +
  annotate("text", x = max(forest_data_os$Upper_CI) * 1.1, 
           y = 1:nrow(forest_data_os), 
           label = forest_data_os$P_formatted, hjust = 0)

# Save forest plots
pdf("EFS_forest_plot.pdf", width = 10, height = 8)
print(efs_forest)
dev.off()

pdf("OS_forest_plot.pdf", width = 10, height = 8)
print(os_forest)
dev.off()

# Save results table
write.csv(results, "sensitivity_analysis_results.csv", row.names = FALSE)







2.SURVIVAL PSM ALL
rm(list=ls())
# Load necessary packages
library(survival)
library(survminer)
library(dplyr)
library(ggplot2)

# Read data
data <- read.table("data.txt", sep="\t", header=TRUE, check.names = FALSE)

# Ensure EFS, OS, EFS-month, OS-month are numeric
data$EFS <- as.numeric(as.character(data$EFS))
data$OS <- as.numeric(as.character(data$OS))
data$`EFS-month` <- as.numeric(as.character(data$`EFS-month`))
data$`OS-month` <- as.numeric(as.character(data$`OS-month`))

# Create new variables for classification
data$leukocyte_group <- ifelse(data$leukocyte.count.at.diagnosis >= 50, ">=50", "<50")
data$cns_group <- ifelse(data$CNS.status.at.diagnosis == "CNS1", "CNS1", "Other")
data$karyotype_group <- ifelse(data$karyotype.at.diagnosis == "Normal", "Normal", "Abnormal")
data$risk_group_simple <- data$Final.risk.group  # Already classified, use directly

# Check created classification variables
table(data$leukocyte_group)
table(data$cns_group)
table(data$karyotype_group)
table(data$risk_group_simple)
table(data$group)
# Create datasets with different matching ratios

# Assume HBV group has n samples, select NO-HBV group in 1:3, 1:2, 1:1 ratios
hbv_samples <- data[data$group == "HBV", ]
n_hbv <- nrow(hbv_samples)

# For each subclass, find corresponding NO-HBV samples and select by ratio
create_matched_sample <- function(ratio) {
  result <- hbv_samples
  
  for (sc in unique(hbv_samples$subclass)) {
    # Find HBV samples in this subclass
    hbv_sc <- hbv_samples[hbv_samples$subclass == sc, ]
    # Find NO-HBV samples in this subclass
    nohbv_sc <- data[data$group == "NO-HBV" & data$subclass == sc, ]
    
    # If NO-HBV samples exist, select by ratio
    if (nrow(nohbv_sc) > 0) {
      n_select <- min(nrow(hbv_sc) * ratio, nrow(nohbv_sc))
      selected <- nohbv_sc[1:n_select, ]
      result <- rbind(result, selected)
    }
  }
  
  return(result)
}

# Create 1:3, 1:2, 1:1 matched datasets
data_1_3 <- create_matched_sample(3)
data_1_2 <- create_matched_sample(2)
data_1_1 <- create_matched_sample(1)

# Check sample sizes in each group
table(data$group)
table(data_1_3$group)
table(data_1_2$group)
table(data_1_1$group)
# Datasets grouped by leukocyte count
# Leukocyte count >= 50
data_leuko_high <- data[data$leukocyte_group == ">=50", ]
# Leukocyte count < 50
data_leuko_low <- data[data$leukocyte_group == "<50", ]

# Datasets grouped by CNS status
# CNS1
data_cns1 <- data[data$cns_group == "CNS1", ]
# Other CNS statuses
data_cns_other <- data[data$cns_group == "Other", ]

# Datasets grouped by karyotype
# Normal karyotype
data_karyo_normal <- data[data$karyotype_group == "Normal", ]
# Abnormal karyotype
data_karyo_abnormal <- data[data$karyotype_group == "Abnormal", ]

# Datasets grouped by risk group
# Intermediate risk
data_risk_inter <- data[data$risk_group_simple == "Intermediate", ]
# High risk
data_risk_high <- data[data$risk_group_simple == "High", ]

# 1. Sensitivity Analysis: Leukocyte Count Grouping

# EFS survival analysis for leukocyte count >= 50
fit_leuko_high_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_leuko_high)
plt_leuko_high_efs <- ggsurvplot(fit_leuko_high_efs, 
                                 data = data_leuko_high,
                                 pval = TRUE,
                                 conf.int = TRUE,
                                 risk.table = TRUE,
                                 risk.table.col = "strata",
                                 linetype = "strata",
                                 surv.median.line = "hv",
                                 ggtheme = theme_bw(),
                                 palette = c("#E7B800", "#2E9FDF"),
                                 title = "EFS by Treatment Group (Leukocyte Count >= 50)",
                                 xlab = "months")
print(plt_leuko_high_efs)
# Save as PDF
pdf("leuko_high_efs.pdf", width = 10, height = 8)
print(plt_leuko_high_efs)
dev.off()

# OS survival analysis for leukocyte count >= 50
fit_leuko_high_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_leuko_high)
plt_leuko_high_os <- ggsurvplot(fit_leuko_high_os, 
                                data = data_leuko_high,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "OS by Treatment Group (Leukocyte Count >= 50)",
                                xlab = "months")
print(plt_leuko_high_os)
# Save as PDF
pdf("leuko_high_os.pdf", width = 10, height = 8)
print(plt_leuko_high_os)
dev.off()

# EFS survival analysis for leukocyte count < 50
fit_leuko_low_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_leuko_low)
plt_leuko_low_efs <- ggsurvplot(fit_leuko_low_efs, 
                                data = data_leuko_low,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "EFS by Treatment Group (Leukocyte Count < 50)",
                                xlab = "months")
print(plt_leuko_low_efs)
# Save as PDF
pdf("leuko_low_efs.pdf", width = 10, height = 8)
print(plt_leuko_low_efs)
dev.off()

# OS survival analysis for leukocyte count < 50
fit_leuko_low_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_leuko_low)
plt_leuko_low_os <- ggsurvplot(fit_leuko_low_os, 
                               data = data_leuko_low,
                               pval = TRUE,
                               conf.int = TRUE,
                               risk.table = TRUE,
                               risk.table.col = "strata",
                               linetype = "strata",
                               surv.median.line = "hv",
                               ggtheme = theme_bw(),
                               palette = c("#E7B800", "#2E9FDF"),
                               title = "OS by Treatment Group (Leukocyte Count < 50)",
                               xlab = "months")
print(plt_leuko_low_os)
# Save as PDF
pdf("leuko_low_os.pdf", width = 10, height = 8)
print(plt_leuko_low_os)
dev.off()
# 2. Sensitivity Analysis: CNS Status Grouping

# EFS survival analysis for CNS1
fit_cns1_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_cns1)
plt_cns1_efs <- ggsurvplot(fit_cns1_efs, 
                           data = data_cns1,
                           pval = TRUE,
                           conf.int = TRUE,
                           risk.table = TRUE,
                           risk.table.col = "strata",
                           linetype = "strata",
                           surv.median.line = "hv",
                           ggtheme = theme_bw(),
                           palette = c("#E7B800", "#2E9FDF"),
                           title = "EFS by Treatment Group (CNS1)",
                           xlab = "months")
print(plt_cns1_efs)
# Save as PDF
pdf("cns1_efs.pdf", width = 10, height = 8)
print(plt_cns1_efs)
dev.off()

# OS survival analysis for CNS1
fit_cns1_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_cns1)
plt_cns1_os <- ggsurvplot(fit_cns1_os, 
                          data = data_cns1,
                          pval = TRUE,
                          conf.int = TRUE,
                          risk.table = TRUE,
                          risk.table.col = "strata",
                          linetype = "strata",
                          surv.median.line = "hv",
                          ggtheme = theme_bw(),
                          palette = c("#E7B800", "#2E9FDF"),
                          title = "OS by Treatment Group (CNS1)",
                          xlab = "months")
print(plt_cns1_os)
# Save as PDF
pdf("cns1_os.pdf", width = 10, height = 8)
print(plt_cns1_os)
dev.off()

# EFS survival analysis for other CNS statuses
fit_cns_other_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_cns_other)
plt_cns_other_efs <- ggsurvplot(fit_cns_other_efs, 
                                data = data_cns_other,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "EFS by Treatment Group (CNS Other)",
                                xlab = "months")
print(plt_cns_other_efs)
# Save as PDF
pdf("cns_other_efs.pdf", width = 10, height = 8)
print(plt_cns_other_efs)
dev.off()

# OS survival analysis for other CNS statuses
fit_cns_other_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_cns_other)
plt_cns_other_os <- ggsurvplot(fit_cns_other_os, 
                               data = data_cns_other,
                               pval = TRUE,
                               conf.int = TRUE,
                               risk.table = TRUE,
                               risk.table.col = "strata",
                               linetype = "strata",
                               surv.median.line = "hv",
                               ggtheme = theme_bw(),
                               palette = c("#E7B800", "#2E9FDF"),
                               title = "OS by Treatment Group (CNS Other)",
                               xlab = "months")
print(plt_cns_other_os)
# Save as PDF
pdf("cns_other_os.pdf", width = 10, height = 8)
print(plt_cns_other_os)
dev.off()
# 3. Sensitivity Analysis: Karyotype Grouping

# EFS survival analysis for normal karyotype
fit_karyo_normal_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_karyo_normal)
plt_karyo_normal_efs <- ggsurvplot(fit_karyo_normal_efs, 
                                   data = data_karyo_normal,
                                   pval = TRUE,
                                   conf.int = TRUE,
                                   risk.table = TRUE,
                                   risk.table.col = "strata",
                                   linetype = "strata",
                                   surv.median.line = "hv",
                                   ggtheme = theme_bw(),
                                   palette = c("#E7B800", "#2E9FDF"),
                                   title = "EFS by Treatment Group (Normal Karyotype)",
                                   xlab = "months")
print(plt_karyo_normal_efs)
# Save as PDF
pdf("karyo_normal_efs.pdf", width = 10, height = 8)
print(plt_karyo_normal_efs)
dev.off()

# OS survival analysis for normal karyotype
fit_karyo_normal_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_karyo_normal)
plt_karyo_normal_os <- ggsurvplot(fit_karyo_normal_os, 
                                  data = data_karyo_normal,
                                  pval = TRUE,
                                  conf.int = TRUE,
                                  risk.table = TRUE,
                                  risk.table.col = "strata",
                                  linetype = "strata",
                                  surv.median.line = "hv",
                                  ggtheme = theme_bw(),
                                  palette = c("#E7B800", "#2E9FDF"),
                                  title = "OS by Treatment Group (Normal Karyotype)",
                                  xlab = "months")
print(plt_karyo_normal_os)
# Save as PDF
pdf("karyo_normal_os.pdf", width = 10, height = 8)
print(plt_karyo_normal_os)
dev.off()

# EFS survival analysis for abnormal karyotype
fit_karyo_abnormal_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_karyo_abnormal)
plt_karyo_abnormal_efs <- ggsurvplot(fit_karyo_abnormal_efs, 
                                     data = data_karyo_abnormal,
                                     pval = TRUE,
                                     conf.int = TRUE,
                                     risk.table = TRUE,
                                     risk.table.col = "strata",
                                     linetype = "strata",
                                     surv.median.line = "hv",
                                     ggtheme = theme_bw(),
                                     palette = c("#E7B800", "#2E9FDF"),
                                     title = "EFS by Treatment Group (Abnormal Karyotype)",
                                     xlab = "months")
print(plt_karyo_abnormal_efs)
# Save as PDF
pdf("karyo_abnormal_efs.pdf", width = 10, height = 8)
print(plt_karyo_abnormal_efs)
dev.off()

# OS survival analysis for abnormal karyotype
fit_karyo_abnormal_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_karyo_abnormal)
plt_karyo_abnormal_os <- ggsurvplot(fit_karyo_abnormal_os, 
                                    data = data_karyo_abnormal,
                                    pval = TRUE,
                                    conf.int = TRUE,
                                    risk.table = TRUE,
                                    risk.table.col = "strata",
                                    linetype = "strata",
                                    surv.median.line = "hv",
                                    ggtheme = theme_bw(),
                                    palette = c("#E7B800", "#2E9FDF"),
                                    title = "OS by Treatment Group (Abnormal Karyotype)",
                                    xlab = "months")
print(plt_karyo_abnormal_os)
# Save as PDF
pdf("karyo_abnormal_os.pdf", width = 10, height = 8)
print(plt_karyo_abnormal_os)
dev.off()
# 4. Sensitivity Analysis: Risk Group Grouping
# EFS survival analysis for intermediate risk group
fit_risk_inter_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_risk_inter)
plt_risk_inter_efs <- ggsurvplot(fit_risk_inter_efs, 
                                 data = data_risk_inter,
                                 pval = TRUE,
                                 conf.int = TRUE,
                                 risk.table = TRUE,
                                 risk.table.col = "strata",
                                 linetype = "strata",
                                 surv.median.line = "hv",
                                 ggtheme = theme_bw(),
                                 palette = c("#E7B800", "#2E9FDF"),
                                 title = "EFS by Treatment Group (Intermediate Risk)",
                                 xlab = "months")
print(plt_risk_inter_efs)
# Save as PDF
pdf("risk_inter_efs.pdf", width = 10, height = 8)
print(plt_risk_inter_efs)
dev.off()

# OS survival analysis for intermediate risk group
fit_risk_inter_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_risk_inter)
plt_risk_inter_os <- ggsurvplot(fit_risk_inter_os, 
                                data = data_risk_inter,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "OS by Treatment Group (Intermediate Risk)",
                                xlab = "months")
print(plt_risk_inter_os)
# Save as PDF
pdf("risk_inter_os.pdf", width = 10, height = 8)
print(plt_risk_inter_os)
dev.off()

# EFS survival analysis for high risk group
fit_risk_high_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_risk_high)
plt_risk_high_efs <- ggsurvplot(fit_risk_high_efs, 
                                data = data_risk_high,
                                pval = TRUE,
                                conf.int = TRUE,
                                risk.table = TRUE,
                                risk.table.col = "strata",
                                linetype = "strata",
                                surv.median.line = "hv",
                                ggtheme = theme_bw(),
                                palette = c("#E7B800", "#2E9FDF"),
                                title = "EFS by Treatment Group (High Risk)",
                                xlab = "months")
print(plt_risk_high_efs)
# Save as PDF
pdf("risk_high_efs.pdf", width = 10, height = 8)
print(plt_risk_high_efs)
dev.off()

# OS survival analysis for high risk group
fit_risk_high_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_risk_high)
plt_risk_high_os <- ggsurvplot(fit_risk_high_os, 
                               data = data_risk_high,
                               pval = TRUE,
                               conf.int = TRUE,
                               risk.table = TRUE,
                               risk.table.col = "strata",
                               linetype = "strata",
                               surv.median.line = "hv",
                               ggtheme = theme_bw(),
                               palette = c("#E7B800", "#2E9FDF"),
                               title = "OS by Treatment Group (High Risk)",
                               xlab = "months")
print(plt_risk_high_os)
# Save as PDF
pdf("risk_high_os.pdf", width = 10, height = 8)
print(plt_risk_high_os)
dev.off()
# 5. Sensitivity Analysis: Different Matching Ratios
# EFS survival analysis for original data (1:4 matching)
fit_orig_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data)
plt_orig_efs <- ggsurvplot(fit_orig_efs, 
                           data = data,
                           pval = TRUE,
                           conf.int = TRUE,
                           risk.table = TRUE,
                           risk.table.col = "strata",
                           linetype = "strata",
                           surv.median.line = "hv",
                           ggtheme = theme_bw(),
                           palette = c("#E7B800", "#2E9FDF"),
                           title = "EFS by Treatment Group (1:4 Matching - Original)",
                           xlab = "months")
print(plt_orig_efs)
# Save as PDF
pdf("match_orig_efs.pdf", width = 10, height = 8)
print(plt_orig_efs)
dev.off()

# OS survival analysis for original data (1:4 matching)
fit_orig_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data)
plt_orig_os <- ggsurvplot(fit_orig_os, 
                          data = data,
                          pval = TRUE,
                          conf.int = TRUE,
                          risk.table = TRUE,
                          risk.table.col = "strata",
                          linetype = "strata",
                          surv.median.line = "hv",
                          ggtheme = theme_bw(),
                          palette = c("#E7B800", "#2E9FDF"),
                          title = "OS by Treatment Group (1:4 Matching - Original)",
                          xlab = "months")
print(plt_orig_os)
# Save as PDF
pdf("match_orig_os.pdf", width = 10, height = 8)
print(plt_orig_os)
dev.off()

# EFS survival analysis for 1:3 matching
fit_1_3_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_1_3)
plt_1_3_efs <- ggsurvplot(fit_1_3_efs, 
                          data = data_1_3,
                          pval = TRUE,
                          conf.int = TRUE,
                          risk.table = TRUE,
                          risk.table.col = "strata",
                          linetype = "strata",
                          surv.median.line = "hv",
                          ggtheme = theme_bw(),
                          palette = c("#E7B800", "#2E9FDF"),
                          title = "EFS by Treatment Group (1:3 Matching)",
                          xlab = "months")
print(plt_1_3_efs)
# Save as PDF
pdf("match_1_3_efs.pdf", width = 10, height = 8)
print(plt_1_3_efs)
dev.off()

# OS survival analysis for 1:3 matching
fit_1_3_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_1_3)
plt_1_3_os <- ggsurvplot(fit_1_3_os, 
                         data = data_1_3,
                         pval = TRUE,
                         conf.int = TRUE,
                         risk.table = TRUE,
                         risk.table.col = "strata",
                         linetype = "strata",
                         surv.median.line = "hv",
                         ggtheme = theme_bw(),
                         palette = c("#E7B800", "#2E9FDF"),
                         title = "OS by Treatment Group (1:3 Matching)",
                         xlab = "months")
print(plt_1_3_os)
# Save as PDF
pdf("match_1_3_os.pdf", width = 10, height = 8)
print(plt_1_3_os)
dev.off()

# EFS survival analysis for 1:2 matching
fit_1_2_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_1_2)
plt_1_2_efs <- ggsurvplot(fit_1_2_efs, 
                          data = data_1_2,
                          pval = TRUE,
                          conf.int = TRUE,
                          risk.table = TRUE,
                          risk.table.col = "strata",
                          linetype = "strata",
                          surv.median.line = "hv",
                          ggtheme = theme_bw(),
                          palette = c("#E7B800", "#2E9FDF"),
                          title = "EFS by Treatment Group (1:2 Matching)",
                          xlab = "months")
print(plt_1_2_efs)
# Save as PDF
pdf("match_1_2_efs.pdf", width = 10, height = 8)
print(plt_1_2_efs)
dev.off()

# OS survival analysis for 1:2 matching
fit_1_2_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_1_2)
plt_1_2_os <- ggsurvplot(fit_1_2_os, 
                         data = data_1_2,
                         pval = TRUE,
                         conf.int = TRUE,
                         risk.table = TRUE,
                         risk.table.col = "strata",
                         linetype = "strata",
                         surv.median.line = "hv",
                         ggtheme = theme_bw(),
                         palette = c("#E7B800", "#2E9FDF"),
                         title = "OS by Treatment Group (1:2 Matching)",
                         xlab = "months")
print(plt_1_2_os)
# Save as PDF
pdf("match_1_2_os.pdf", width = 10, height = 8)
print(plt_1_2_os)
dev.off()

# EFS survival analysis for 1:1 matching
fit_1_1_efs <- survfit(Surv(`EFS-month`, EFS) ~ group, data=data_1_1)
plt_1_1_efs <- ggsurvplot(fit_1_1_efs, 
                          data = data_1_1,
                          pval = TRUE,
                          conf.int = TRUE,
                          risk.table = TRUE,
                          risk.table.col = "strata",
                          linetype = "strata",
                          surv.median.line = "hv",
                          ggtheme = theme_bw(),
                          palette = c("#E7B800", "#2E9FDF"),
                          title = "EFS by Treatment Group (1:1 Matching)",
                          xlab = "months")
print(plt_1_1_efs)
# Save as PDF
pdf("match_1_1_efs.pdf", width = 10, height = 8)
print(plt_1_1_efs)
dev.off()

# OS survival analysis for 1:1 matching
fit_1_1_os <- survfit(Surv(`OS-month`, OS) ~ group, data=data_1_1)
plt_1_1_os <- ggsurvplot(fit_1_1_os, 
                         data = data_1_1,
                         pval = TRUE,
                         conf.int = TRUE,
                         risk.table = TRUE,
                         risk.table.col = "strata",
                         linetype = "strata",
                         surv.median.line = "hv",
                         ggtheme = theme_bw(),
                         palette = c("#E7B800", "#2E9FDF"),
                         title = "OS by Treatment Group (1:1 Matching)",
                         xlab = "months")
print(plt_1_1_os)
# Save as PDF
pdf("match_1_1_os.pdf", width = 10, height = 8)
print(plt_1_1_os)
dev.off()
# Calculate Cox proportional hazards models to obtain HR and P-values
# Create function to run Cox model and save results
run_cox_model <- function(data, subgroup_name) {
  # EFS
  cox_efs <- coxph(Surv(`EFS-month`, EFS) ~ group, data=data)
  # OS
  cox_os <- coxph(Surv(`OS-month`, OS) ~ group, data=data)
  
  # Extract HR and P-values
  hr_efs <- exp(coef(cox_efs))
  hr_ci_efs <- exp(confint(cox_efs))
  p_efs <- summary(cox_efs)$coefficients[, "Pr(>|z|)"]
  
  hr_os <- exp(coef(cox_os))
  hr_ci_os <- exp(confint(cox_os))
  p_os <- summary(cox_os)$coefficients[, "Pr(>|z|)"]
  
  # Create results table
  result <- data.frame(
    Subgroup = subgroup_name,
    Outcome = c("EFS", "OS"),
    HR = c(hr_efs, hr_os),
    Lower_CI = c(hr_ci_efs[1], hr_ci_os[1]),
    Upper_CI = c(hr_ci_efs[2], hr_ci_os[2]),
    P_value = c(p_efs, p_os),
    n_HBV = c(sum(data$group == "HBV"), sum(data$group == "HBV")),
    n_NO_HBV = c(sum(data$group == "NO-HBV"), sum(data$group == "NO-HBV")),
    Events_HBV = c(sum(data$group == "HBV" & data$EFS == 1), sum(data$group == "HBV" & data$OS == 1)),
    Events_NO_HBV = c(sum(data$group == "NO-HBV" & data$EFS == 1), sum(data$group == "NO-HBV" & data$OS == 1))
  )
  
  return(result)
}

# Run Cox models for all subgroups
results <- rbind(
  # Original data (complete)
  run_cox_model(data, "Overall (1:4 matching)"),
  
  # Leukocyte count groups
  run_cox_model(data_leuko_high, "Leukocyte count >= 50"),
  run_cox_model(data_leuko_low, "Leukocyte count < 50"),
  
  # CNS status groups
  run_cox_model(data_cns1, "CNS1"),
  run_cox_model(data_cns_other, "CNS Other"),
  
  # Karyotype groups
  run_cox_model(data_karyo_normal, "Normal karyotype"),
  run_cox_model(data_karyo_abnormal, "Abnormal karyotype"),
  
  # Risk groups
  run_cox_model(data_risk_inter, "Intermediate risk"),
  run_cox_model(data_risk_high, "High risk"),
  
  # Different matching ratios
  run_cox_model(data_1_3, "1:3 matching"),
  run_cox_model(data_1_2, "1:2 matching"),
  run_cox_model(data_1_1, "1:1 matching")
)

# Format HR, CI, and P-values
results$HR_CI <- sprintf("%.2f (%.2f-%.2f)", results$HR, results$Lower_CI, results$Upper_CI)
results$P_formatted <- sprintf("%.4f", results$P_value)
results$P_formatted <- ifelse(results$P_value < 0.05, paste0(results$P_formatted, "*"), results$P_formatted)

# Print sensitivity analysis results table
print(results[, c("Subgroup", "Outcome", "HR_CI", "P_formatted", "n_HBV", "n_NO_HBV", "Events_HBV", "Events_NO_HBV")])

# Create forest plots for Cox regression results
# Forest plot for EFS results only
forest_data_efs <- results[results$Outcome == "EFS", ]
forest_data_efs$Subgroup <- factor(forest_data_efs$Subgroup, levels = rev(unique(forest_data_efs$Subgroup)))

# Create EFS forest plot
efs_forest <- ggplot(forest_data_efs, aes(x = HR, y = Subgroup)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  scale_x_continuous(trans = "log10") +
  labs(x = "Hazard Ratio (log scale)", y = "", 
       title = "Forest Plot of EFS Hazard Ratios by Subgroup",
       subtitle = "HBV vs. NO-HBV") +
  theme_bw() +
  theme(plot.title = element_text(face = "bold"),
        axis.text.y = element_text(size = 10)) +
  annotate("text", x = max(forest_data_efs$Upper_CI) * 1.1, 
           y = 1:nrow(forest_data_efs), 
           label = forest_data_efs$P_formatted, hjust = 0)

# Forest plot for OS results only
forest_data_os <- results[results$Outcome == "OS", ]
forest_data_os$Subgroup <- factor(forest_data_os$Subgroup, levels = rev(unique(forest_data_os$Subgroup)))

# Create OS forest plot
os_forest <- ggplot(forest_data_os, aes(x = HR, y = Subgroup)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  scale_x_continuous(trans = "log10") +
  labs(x = "Hazard Ratio (log scale)", y = "", 
       title = "Forest Plot of OS Hazard Ratios by Subgroup",
       subtitle = "HBV vs. NO-HBV") +
  theme_bw() +
  theme(plot.title = element_text(face = "bold"),
        axis.text.y = element_text(size = 10)) +
  annotate("text", x = max(forest_data_os$Upper_CI) * 1.1, 
           y = 1:nrow(forest_data_os), 
           label = forest_data_os$P_formatted, hjust = 0)

# Save forest plots
pdf("EFS_forest_plot.pdf", width = 10, height = 8)
print(efs_forest)
dev.off()

pdf("OS_forest_plot.pdf", width = 10, height = 8)
print(os_forest)
dev.off()

# Save results table
write.csv(results, "sensitivity_analysis_results.csv", row.names = FALSE)




















3.COX 
rm(list = ls())
setwd("C:\\Users\\TIAN\\Desktop\\new2")
# Load necessary packages
library(survival)
library(survminer)
library(ggplot2)

# Read data
data <- read.table("os-data.txt", header = TRUE, sep = "\t", 
                   stringsAsFactors = TRUE)

# Ensure correct data types
data$months <- as.numeric(data$months)
data$status <- as.numeric(data$status)
data$type <- as.factor(data$type)

# Create survival object
surv_obj <- Surv(time = data$months, event = data$status)

# Kaplan-Meier analysis - grouped by type
fit_type <- survfit(surv_obj ~ type, data = data)

# Perform Cox proportional hazards model analysis
cox_model <- coxph(surv_obj ~ type, data = data)
cox_summary <- summary(cox_model)

# Extract Hazard Ratio (HR) and its 95% confidence interval
hr <- exp(cox_summary$coefficients[, "coef"])
lower_ci <- exp(cox_summary$coefficients[, "coef"] - 1.96 * cox_summary$coefficients[, "se(coef)"])
upper_ci <- exp(cox_summary$coefficients[, "coef"] + 1.96 * cox_summary$coefficients[, "se(coef)"])
p_value <- cox_summary$coefficients[, "Pr(>|z|)"]

# Format p-value using scientific notation
format_pvalue <- function(p) {
  if (p < 0.0001) {
    return("P < 0.0001")
  } else {
    return(sprintf("P = %.4f", p))
  }
}

# Format HR information
p_formatted <- format_pvalue(p_value)
hr_text <- sprintf("HR = %.2f (95%% CI: %.2f-%.2f), %s", 
                   hr, lower_ci, upper_ci, p_formatted)

# Plot survival curves - grouped by type (without log-rank p-value)
p <- ggsurvplot(fit_type, 
                data = data,
                risk.table = TRUE,
                pval = FALSE,  # Do not show log-rank p-value
                conf.int = TRUE,
                xlab = "Time (months)",
                ylab = "Survival probability",
                title = "Survival Curve by Type",
                xlim = c(0, 60),
                palette = "jco")

# Add HR information label to the plot (with formatted p-value)
p$plot <- p$plot + 
  annotate("label", x = 30, y = 0.25, 
           label = hr_text, 
           hjust = 0.5, 
           size = 3.5, 
           color = "black",
           fontface = "bold",
           fill = "white",
           alpha = 0.8)

# Save results as PDF
pdf("survival_curve_formatted_pvalue.pdf", width = 8, height = 6)
print(p)
dev.off()

# Also save as PNG for preview
png("survival_curve_formatted_pvalue.png", width = 800, height = 600, res = 120)
print(p)
dev.off()

# Print console message
cat("\nHazard Ratio (HR) and 95% Confidence Interval (formatted p-value):\n")
cat(hr_text, "\n")
