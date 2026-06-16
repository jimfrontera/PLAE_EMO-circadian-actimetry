# =============================================================================
# SENSITIVITY CHECK: Per-animal cosinor fits (animal = unit of replication)
# -----------------------------------------------------------------------------
# Purpose: The main analysis (ActimetryKronos.Rmd) fits one cosinor model per
# GROUP by pooling all animals' hourly activity averages, which does not
# explicitly account for animal identity. This script instead fits a separate
# cosinor model PER ANIMAL, extracts mesor / amplitude / acrophase per animal,
# and compares groups with simple t-tests where n = number of animals.
# This serves as a check on whether the direction and approximate magnitude of
# group differences reported in the main analysis are robust to accounting for
# animal-level replication, given the small sample size (n = 4-5 per group).
# Expects as input the same long-format CSV/XLSX structure as the main script
# (columns: Animal, Group, Day, Timepoint, Activity), averaged across days.
# =============================================================================

run_age <- function(csv_path, age_label) {

  df <- read.csv(csv_path)

  # Average activity across the 6 days for each animal at each timepoint
  df_avg <- aggregate(Activity ~ Animal + Group + Timepoint, data = df, FUN = mean)

  animals <- unique(df_avg$Animal)

  results <- data.frame(Animal = character(), Group = character(),
                         mesor = numeric(), amplitude = numeric(),
                         acrophase = numeric(), r_squared = numeric(),
                         stringsAsFactors = FALSE)

  for (a in animals) {
    sub <- df_avg[df_avg$Animal == a, ]
    sub <- sub[order(sub$Timepoint), ]

    fit <- lm(Activity ~ cos(2*pi*Timepoint/24) + sin(2*pi*Timepoint/24), data = sub)
    cf <- coef(fit)

    mesor     <- cf[1]
    beta_cos  <- cf[2]
    beta_sin  <- cf[3]
    amplitude <- sqrt(beta_cos^2 + beta_sin^2)
    phi       <- atan2(beta_sin, beta_cos)
    acro_hr   <- (phi * 24 / (2*pi)) %% 24
    r2        <- summary(fit)$r.squared

    results <- rbind(results, data.frame(
      Animal = a, Group = unique(sub$Group),
      mesor = mesor, amplitude = amplitude,
      acrophase = acro_hr, r_squared = r2
    ))
  }

  cat("\n================ ", age_label, " : per-animal cosinor parameters ================\n")
  print(results, row.names = FALSE)

  cat("\n--- Group means (per-animal fits) ---\n")
  print(aggregate(cbind(mesor, amplitude, acrophase, r_squared) ~ Group, data = results, FUN = mean))

  cat("\n--- t-tests comparing groups (animal = unit of replication, n = animals) ---\n")

  t_mesor <- t.test(mesor ~ Group, data = results)
  t_amp   <- t.test(amplitude ~ Group, data = results)
  t_acro  <- t.test(acrophase ~ Group, data = results)

  cat("\nMesor:\n");     print(t_mesor)
  cat("\nAmplitude:\n"); print(t_amp)
  cat("\nAcrophase:\n"); print(t_acro)

  return(results)
}

res40 <- run_age("/home/claude/P40.csv", "PD40")
res70 <- run_age("/home/claude/P70.csv", "PD70")

write.csv(res40, "/home/claude/per_animal_cosinor_PD40.csv", row.names = FALSE)
write.csv(res70, "/home/claude/per_animal_cosinor_PD70.csv", row.names = FALSE)
