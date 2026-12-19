# ============================================================
# Merge 16S ASV tables from multiple BMK runs by SEQUENCE
# ============================================================

# -----------------------------
# User paths
# -----------------------------
ath_table <- "C:/Users/loren/Downloads/ReAnalysis/allsample.txt"
ath_fasta <- "C:/Users/loren/Downloads/ReAnalysis/rep_set.fasta"

mag_table <- "C:/Users/loren/Downloads/ReAnalysis/allsampleM.txt"
mag_fasta <- "C:/Users/loren/Downloads/ReAnalysis/rep_setM.fasta"

out_table <- "C:/Users/loren/Downloads/ReAnalysis/merged_allsamples_by_sequence.txt"
out_fasta <- "C:/Users/loren/Downloads/ReAnalysis/merged_allsamples_by_sequence.fasta"

# -----------------------------
# Helper: read BMK-style table
# -----------------------------
read_bmk_table <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  
  # Remove BMK comment line like "# Constructed from biom file"
  lines <- lines[!grepl("^# Constructed", lines)]
  
  # Convert "#OTU ID" to "OTU_ID" so R can read it cleanly
  lines[1] <- sub("^#OTU ID", "OTU_ID", lines[1])
  
  df <- read.delim(
    text = lines,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  # Standardize first column name
  names(df)[1] <- "ASV_ID"
  
  # Make sure taxonomy exists
  if (!"taxonomy" %in% names(df)) {
    stop("No 'taxonomy' column found in: ", path)
  }
  
  df
}

# -----------------------------
# Helper: read FASTA with ASV -> sequence
# -----------------------------
read_fasta_map <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  
  hdr <- which(startsWith(lines, ">"))
  if (length(hdr) == 0) {
    stop("No FASTA headers found in: ", path)
  }
  
  ids <- sub("^>", "", lines[hdr])
  seqs <- character(length(ids))
  
  for (i in seq_along(hdr)) {
    start <- hdr[i] + 1
    end <- if (i < length(hdr)) hdr[i + 1] - 1 else length(lines)
    seq_raw <- paste(lines[start:end], collapse = "")
    seq_clean <- toupper(gsub("[^ACGTN]", "", seq_raw))
    seqs[i] <- seq_clean
  }
  
  data.frame(
    ASV_ID = ids,
    Sequence = seqs,
    stringsAsFactors = FALSE
  )
}

# -----------------------------
# Helper: attach sequence to table
# -----------------------------
attach_sequence <- function(table_path, fasta_path, source_name) {
  tab <- read_bmk_table(table_path)
  fa <- read_fasta_map(fasta_path)
  
  merged <- merge(tab, fa, by = "ASV_ID", all.x = TRUE, sort = FALSE)
  
  if (any(is.na(merged$Sequence))) {
    missing_asvs <- merged$ASV_ID[is.na(merged$Sequence)]
    stop(
      "These ASV IDs from ", source_name, " were not found in the FASTA file:\n",
      paste(missing_asvs, collapse = ", ")
    )
  }
  
  # Convert sample columns to numeric if needed
  sample_cols <- setdiff(names(merged), c("ASV_ID", "taxonomy", "Sequence"))
  for (cc in sample_cols) {
    merged[[cc]] <- as.numeric(merged[[cc]])
  }
  
  list(
    data = merged,
    sample_cols = sample_cols,
    source_name = source_name
  )
}

# -----------------------------
# Helper: collapse a source by sequence
# (safeguard in case identical sequences appear more than once)
# -----------------------------
collapse_by_sequence <- function(df, sample_cols) {
  # Collapse ASV IDs by sequence
  asv_map <- aggregate(
    ASV_ID ~ Sequence,
    data = df,
    FUN = function(x) paste(unique(x), collapse = ";")
  )
  
  # Collapse taxonomy by sequence
  tax_map <- aggregate(
    taxonomy ~ Sequence,
    data = df,
    FUN = function(x) paste(unique(x), collapse = " | ")
  )
  
  # Sum counts per sequence for all sample columns
  count_map <- aggregate(
    df[, sample_cols, drop = FALSE],
    by = list(Sequence = df$Sequence),
    FUN = sum,
    na.rm = TRUE
  )
  
  out <- merge(count_map, asv_map, by = "Sequence", all = TRUE, sort = FALSE)
  out <- merge(out, tax_map, by = "Sequence", all = TRUE, sort = FALSE)
  
  out
}

# -----------------------------
# Read both sources
# -----------------------------
ath <- attach_sequence(ath_table, ath_fasta, "Athuruga/Thudufushi")
mag <- attach_sequence(mag_table, mag_fasta, "Magoodhoo")

ath_c <- collapse_by_sequence(ath$data, ath$sample_cols)
mag_c <- collapse_by_sequence(mag$data, mag$sample_cols)

# -----------------------------
# Build master sequence list
# Order = first occurrence in Athuruga/Thudufushi, then new sequences from Magoodhoo
# -----------------------------
all_sequences <- unique(c(ath_c$Sequence, mag_c$Sequence))

master <- data.frame(
  Unified_ASV = paste0("ASV", seq_along(all_sequences)),
  Sequence = all_sequences,
  stringsAsFactors = FALSE
)

# Add provenance columns
master$ASV_ID_Athuruga_Thudufushi <- ""
master$taxonomy_Athuruga_Thudufushi <- ""
master$ASV_ID_Magoodhoo <- ""
master$taxonomy_Magoodhoo <- ""

# Add all sample columns with zeros
for (cc in ath$sample_cols) master[[cc]] <- 0
for (cc in mag$sample_cols) master[[cc]] <- 0

# -----------------------------
# Fill master from Athuruga/Thudufushi
# -----------------------------
pos_ath <- match(ath_c$Sequence, master$Sequence)

master$ASV_ID_Athuruga_Thudufushi[pos_ath] <- ath_c$ASV_ID
master$taxonomy_Athuruga_Thudufushi[pos_ath] <- ath_c$taxonomy

for (cc in ath$sample_cols) {
  master[[cc]][pos_ath] <- ath_c[[cc]]
}

# -----------------------------
# Fill master from Magoodhoo
# -----------------------------
pos_mag <- match(mag_c$Sequence, master$Sequence)

master$ASV_ID_Magoodhoo[pos_mag] <- mag_c$ASV_ID
master$taxonomy_Magoodhoo[pos_mag] <- mag_c$taxonomy

for (cc in mag$sample_cols) {
  master[[cc]][pos_mag] <- mag_c[[cc]]
}

# -----------------------------
# Final consensus taxonomy column
# Keep all information, but also provide one usable taxonomy column
# -----------------------------
consensus_taxonomy <- character(nrow(master))

for (i in seq_len(nrow(master))) {
  t1 <- master$taxonomy_Athuruga_Thudufushi[i]
  t2 <- master$taxonomy_Magoodhoo[i]
  
  if (nzchar(t1) && nzchar(t2)) {
    if (t1 == t2) {
      consensus_taxonomy[i] <- t1
    } else {
      consensus_taxonomy[i] <- paste(t1, t2, sep = " | ")
      warning("Different taxonomy found for sequence: ", master$Sequence[i])
    }
  } else if (nzchar(t1)) {
    consensus_taxonomy[i] <- t1
  } else if (nzchar(t2)) {
    consensus_taxonomy[i] <- t2
  } else {
    consensus_taxonomy[i] <- NA_character_
  }
}

master$taxonomy <- consensus_taxonomy

# -----------------------------
# Reorder columns:
# Unified ASV, sequence, original IDs, taxonomies, sample columns, final taxonomy
# -----------------------------
sample_cols_final <- c(ath$sample_cols, setdiff(mag$sample_cols, ath$sample_cols))

final_df <- master[, c(
  "Unified_ASV",
  "Sequence",
  "ASV_ID_Athuruga_Thudufushi",
  "ASV_ID_Magoodhoo",
  "taxonomy_Athuruga_Thudufushi",
  "taxonomy_Magoodhoo",
  sample_cols_final,
  "taxonomy"
)]

# -----------------------------
# Write final table
# -----------------------------
write.table(
  final_df,
  file = out_table,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

# -----------------------------
# Write merged FASTA
# -----------------------------
fasta_lines <- character()
for (i in seq_len(nrow(final_df))) {
  fasta_lines <- c(
    fasta_lines,
    paste0(">", final_df$Unified_ASV[i]),
    final_df$Sequence[i]
  )
}

writeLines(fasta_lines, con = out_fasta)

cat("Done.\n")
cat("Merged table written to: ", out_table, "\n", sep = "")
cat("Merged FASTA written to: ", out_fasta, "\n", sep = "")