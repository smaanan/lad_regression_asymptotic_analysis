# ------------------------------
# Summary table: beta1
# ------------------------------
summary_beta1 <- subset(results, Beta == "beta1")

# Create a combined column identifier
summary_beta1$Config <- paste0(
  "tau=", summary_beta1$Tau,
  "_", summary_beta1$Noise,
  "_a=", summary_beta1$Alpha
)

# Reshape to wide format
table_beta1 <- reshape(
  summary_beta1[, c("T", "Config", "Coverage")],
  idvar = "T",
  timevar = "Config",
  direction = "wide"
)

# Clean column names
colnames(table_beta1) <- gsub("Coverage.", "", colnames(table_beta1))

# Sort by T
table_beta1 <- table_beta1[order(table_beta1$T), ]

# View
print(table_beta1)

# Save
write.csv(table_beta1, "summary_beta1.csv", row.names = FALSE)

# ------------------------------
# Summary table: beta2
# ------------------------------
summary_beta2 <- subset(results, Beta == "beta2")

summary_beta2$Config <- paste0(
  "tau=", summary_beta2$Tau,
  "_", summary_beta2$Noise,
  "_a=", summary_beta2$Alpha
)

table_beta2 <- reshape(
  summary_beta2[, c("T", "Config", "Coverage")],
  idvar = "T",
  timevar = "Config",
  direction = "wide"
)

colnames(table_beta2) <- gsub("Coverage.", "", colnames(table_beta2))

table_beta2 <- table_beta2[order(table_beta2$T), ]

print(table_beta2)

write.csv(table_beta2, "summary_beta2.csv", row.names = FALSE)