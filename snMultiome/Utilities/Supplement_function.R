library(survival)
library(ggfortify)
library(dplyr)
library(magrittr)
library(ggplot2)

survival.conversion.for.plotting <- function(cMeta) {
  survival.col.pairs <- list(
    EFS = c("EFS", "EFS.Censored"),
    OS  = c("OS",  "OS.Censored"),
    DFS = c("DFS", "DFS.Censored")
  )

  survival.data <- cMeta

  for (i in seq_along(survival.col.pairs)) {
    statistic  <- names(survival.col.pairs)[i]
    uncensored <- survival.col.pairs[[i]][1]
    censored   <- survival.col.pairs[[i]][2]

    survival.data[[uncensored]] <- as.numeric(survival.data[[uncensored]])
    survival.data[[censored]]   <- as.numeric(survival.data[[censored]])

    survival.data[[paste0("time.", statistic)]] <- ifelse(
      !is.na(survival.data[[uncensored]]),
      yes = survival.data[[uncensored]],
      no  = survival.data[[censored]]
    )
    survival.data[[paste0("status.", statistic)]] <- ifelse(
      !is.na(survival.data[[uncensored]]),
      yes = 1, no = 0
    )
  }

  return(survival.data)
}

.dichotomize_scores <- function(survival.data, score.name,
                                use_median, use_kmean, use_75percentile) {
  survival.data$Score    <- survival.data[[score.name]]
  survival.data$mpp.rank <- rank(survival.data[[score.name]])

  if (use_median) {
    survival.data <- survival.data %>%
      mutate(high.mpp = case_when(
        mpp.rank > (nrow(survival.data) * 1/2) ~ "2_High",
        mpp.rank <= (nrow(survival.data) * 1/2) ~ "1_Low"
      ))
  } else if (use_kmean) {
    kmeans_result <- kmeans(survival.data[[score.name]], centers = 2)
    cutoff <- mean(kmeans_result$centers)
    survival.data <- survival.data %>%
      mutate(high.mpp = case_when(
        Score > cutoff  ~ "2_High",
        Score <= cutoff ~ "1_Low"
      ))
  } else if (use_75percentile) {
    q75 <- summary(survival.data[[score.name]])[['3rd Qu.']]
    survival.data <- survival.data %>%
      mutate(high.mpp = case_when(
        Score > q75  ~ "2_High",
        Score <= q75 ~ "1_Low"
      ))
  } else {
    survival.data <- survival.data %>%
      mutate(high.mpp = case_when(
        mpp.rank >= (nrow(survival.data) * 0.6) ~ "2_High",
        mpp.rank <= (nrow(survival.data) * 0.4) ~ "1_Low"
      ))
  }

  return(survival.data)
}

.extract_score <- function(survival.data, seurat.object, score.name, metrics) {
  if (metrics == 'AUC') {
    if (score.name %in% rownames(seurat.object@assays$AUCell@counts)) {
      survival.data[[score.name]] <- seurat.object@assays$AUCell@counts[score.name, ]
    }
  }
  return(survival.data)
}

.run_cox_by_subtype <- function(survival.data, seurat.obj.name, co_variate) {
  
  if (seurat.obj.name == 'SS_tumor') {
    survival.data$mfs_month  <- as.numeric(survival.data$mfs_month)
    survival.data$status.MFS <- as.numeric(survival.data$status.MFS)
    if (co_variate) {
      os_km_fit <- survfit(Surv(time = mfs_month, event = status.MFS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = mfs_month, event = status.MFS) ~
                           high.mpp + Age + Fusion_status,
                         data = survival.data)
    } else {
      os_km_fit <- survfit(Surv(time = mfs_month, event = status.MFS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = mfs_month, event = status.MFS) ~ high.mpp,
                         data = survival.data)
    }

  } else if (seurat.obj.name == 'Ewing_tumor') {
    survival.data$status.OS <- as.numeric(survival.data$status.OS)
    survival.data$ovs_month <- as.numeric(survival.data$ovs_month)
    survival.data$Age_year  <- as.numeric(survival.data$Age_year)
    if (co_variate) {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~ high.mpp + Age_year + Sex,
                         data = survival.data)
    } else {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                         data = survival.data)
    }

  } else if (seurat.obj.name == 'OS_tumor') {
    survival.data$status.OS <- as.numeric(survival.data$status.OS)
    survival.data$ovs_month <- as.numeric(survival.data$ovs_month)
    survival.data$Age_year  <- as.numeric(survival.data$Age_year)
    if (co_variate) {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~ high.mpp + Age_year + Sex,
                         data = survival.data)
    } else {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                         data = survival.data)
    }

  } else if (seurat.obj.name %in% c('ARMS_tumor', 'RMS_tumor')) {
    survival.data$status.OS <- as.numeric(survival.data$status.OS)
    survival.data$ovs_month <- as.numeric(survival.data$ovs_month)
    survival.data$Age       <- as.numeric(survival.data$Age)
    if (co_variate) {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~
                           high.mpp + age_group + Sex + Fusion_status,
                         data = survival.data)
    } else {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                         data = survival.data)
    }

  } else if (seurat.obj.name == 'ERMS_tumor') {
    survival.data$status.OS <- as.numeric(survival.data$status.OS)
    survival.data$ovs_month <- as.numeric(survival.data$ovs_month)
    if (co_variate) {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~
                           high.mpp + age_group + Sex,
                         data = survival.data)
    } else {
      os_km_fit <- survfit(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                           data = survival.data)
      cox.test  <- coxph(Surv(time = ovs_month, event = status.OS) ~ high.mpp,
                         data = survival.data)
    }
  }

  # Extract p-value and HR
  cox.summary <- summary(cox.test)
  if (co_variate) {
    # Wald statistic p-value for the score coefficient specifically
    p.val <- cox.summary$coefficients['high.mpp2_High', 'Pr(>|z|)']
    HR    <- cox.summary$coefficients['high.mpp2_High', 'exp(coef)']
  } else {
    # Global Wald test when no covariates
    p.val <- cox.summary$waldtest[3]
    HR    <- cox.summary$coefficients['high.mpp2_High', 'exp(coef)']
  }

  return(list(os_km_fit = os_km_fit, p.val = p.val, HR = HR,
              cox.summary = cox.summary, survival.data = survival.data))
}

# -- Helper: build KM survival plot --

.build_km_plot <- function(os_km_fit, p.val, seurat.obj.name, survival.data,
                           Title_label, lower.limit) {
  p.os <- autoplot(os_km_fit) +
    labs(x = Title_label, y = "Survival Probability", title = "") +
    theme_classic() +
    theme(
      plot.title   = element_text(hjust = 0.5),
      axis.title.x = element_text(colour = "black", size = 25),
      axis.title.y = element_text(colour = "black", size = 25),
      axis.text    = element_text(size = 20),
      legend.title = element_text(face = "bold", size = 10)
    ) +
    scale_fill_manual(values = c('#f4a582', '#ca0020')) +
    scale_color_manual(values = c('#f4a582', '#ca0020'))

  p.save <- p.os +
    scale_fill_manual(values = c("white", "white", "white", "white")) +
    geom_step(aes(color = group), size = 5, alpha = 0.8) +
    geom_point(size = 5, shape = "+") +
    scale_color_manual(values = c('#f4a582', '#ca0020')) +
    annotate(geom = "text", label = paste0("p =", round(p.val, 5)),
             x = 140, y = 0.8, size = 5) +
    ggtitle(label = seurat.obj.name,
            subtitle = paste("n=", nrow(survival.data))) +
    scale_y_continuous(limits = c(lower.limit, 1))

  return(p.save)
}

do.survival.given.gene.set_Covariates_Final <- function(
    score.name, seurat.object, seurat.obj.name,
    use_median = TRUE, use_kmean = FALSE, use_75percentile = FALSE,
    lower.limit = 0.6, Title_label, x_pos, metrics, co_variate = FALSE
) {
  survival.data <- seurat.object@meta.data
  survival.data <- .extract_score(survival.data, seurat.object, score.name, metrics)
  survival.data <- .dichotomize_scores(survival.data, score.name,
                                       use_median, use_kmean, use_75percentile)

  cox_results <- .run_cox_by_subtype(survival.data, seurat.obj.name, co_variate)

  p.save <- .build_km_plot(
    cox_results$os_km_fit, cox_results$p.val,
    seurat.obj.name, cox_results$survival.data,
    Title_label, lower.limit
  )

  return(list(
    p.save,
    cox_results$p.val,
    cox_results$HR,
    table(cox_results$survival.data$high.mpp)[['2_High']]
  ))
}
