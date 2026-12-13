# Run from the project root: Rscript script/data_prep/convert_globosa_to_arlequin.R
# Optional arguments: input STRUCTURE file, output .arp file, label scheme.
# Use "relabeled" as the third argument for input with the updated population labels.
# To enable the strataG writer: remotes::install_github("EricArcher/strataG")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Expected at most an input path, output path, and label scheme.")
label_scheme <- if (length(args) == 3L) args[3] else "original"
if (!label_scheme %in% c("original", "relabeled")) stop("Use original or relabeled.")
input <- if (length(args)) args[1] else
  "data/microsatellite/Physaria_globosa_structure_named.txt"
output <- if (length(args) >= 2L) args[2] else
  paste0(tools::file_path_sans_ext(input), ".arp")
if (!grepl("\\.arp$", output, ignore.case = TRUE)) stop("Use an .arp output path.")

lines <- trimws(readLines(input))
fields <- strsplit(lines[nzchar(lines)], "[[:space:]]+")
if (length(fields) < 2L) stop("Expected a locus header and at least one individual.")
loci <- fields[[1]]
records <- fields[-1]
if (anyDuplicated(loci) || any(lengths(records) != 3L + 2L * length(loci))) {
  stop("Expected unique locus names and three metadata columns plus two alleles per locus.")
}

rows <- do.call(rbind, records)
excluded_populations <- if (label_scheme == "original") c("EX_01", "EX_02", "EX_03") else
  c("TR_01", "TR_02", "EX_01")
keep <- !sub("_[0-9]+$", "", rows[, 1]) %in% excluded_populations
rows <- rows[keep, , drop = FALSE]
if (!nrow(rows)) stop("No individuals remain after applying the population exclusions.")
ids <- rows[, 1]
populations <- sub("_[0-9]+$", "", ids)
population_map <- unique(data.frame(code = rows[, 2], name = populations))
if (anyDuplicated(ids) || any(ids == populations) ||
    anyDuplicated(population_map$code) || anyDuplicated(population_map$name)) {
  stop("Expected unique individual IDs and a one-to-one mapping of population codes to names.")
}

# Resolve coordinates using the label scheme of the input file.
coordinates <- read.csv(
  "data/metadata/Physaria_population_name_crosswalk_relabeled.csv",
  encoding = "UTF-8"
)
coordinates <- coordinates[coordinates$species == "P. globosa", ]
coordinate_labels <- if (label_scheme == "original") coordinates$Wen_Label_original else
  coordinates$Wen_Label
if (anyDuplicated(coordinate_labels)) stop("Duplicate coordinate labels.")
i <- match(population_map$name, coordinate_labels)
longitude <- coordinates$long_workbook[i]
latitude <- coordinates$lat_workbook[i]
valid <- is.finite(longitude) & abs(longitude) <= 180 &
  is.finite(latitude) & abs(latitude) <= 90
if (!all(valid)) {
  stop("Missing or invalid sampling coordinates for: ",
       paste(population_map$name[!valid], collapse = ", "))
}

alleles <- rows[, -(1:3), drop = FALSE]
if (!all(grepl("^([0-9]+|-9)$", alleles))) stop("Unexpected allele value.")
alleles[alleles == "-9"] <- NA_character_
title <- "Physaria globosa microsatellites"

if (requireNamespace("strataG", quietly = TRUE)) {
  genotypes <- data.frame(id = ids, population = populations, alleles)
  names(genotypes)[-(1:2)] <- paste0(rep(loci, each = 2L), c(".1", ".2"))
  g <- strataG::df2gtypes(genotypes, ploidy = 2, description = title)
  if (!identical(strataG::getLociNames(g), loci)) stop("Locus order changed during import.")
  output <- strataG::arlequinWrite(g, file = output)
} else {
  message("strataG is unavailable. Using the base R Arlequin writer.")
  allele1 <- seq.int(1L, ncol(alleles), by = 2L)
  alleles[is.na(alleles)] <- "?"
  groups <- split(seq_along(ids), factor(populations, levels = unique(populations)))
  samples <- lapply(names(groups), function(population) {
    i <- groups[[population]]
    first <- apply(alleles[i, allele1, drop = FALSE], 1L, paste, collapse = " ")
    second <- apply(alleles[i, allele1 + 1L, drop = FALSE], 1L, paste, collapse = " ")
    c(sprintf('SampleName="%s"', population), paste0("SampleSize=", length(i)),
      "SampleData={", as.vector(rbind(paste(ids[i], "1", first), paste0("  ", second))),
      "}", "")
  })
  writeLines(c(
    "[Profile]", sprintf('Title="%s"', title), paste0("NbSamples=", length(groups)),
    "DataType=MICROSAT", "GenotypicData=1", "GameticPhase=0",
    "MissingData='?'", "LocusSeparator=WHITESPACE", "",
    "[Data]", "[[Samples]]", unlist(samples, use.names = FALSE)
  ), output)
}

# Use the sample order emitted by either Arlequin writer.
sample_lines <- grep("^SampleName=", trimws(readLines(output)), value = TRUE)
sample_names <- sub('^SampleName="([^"]+)"$', "\\1", sample_lines)
if (length(sample_names) != nrow(population_map) ||
    !setequal(sample_names, population_map$name)) {
  stop("The Arlequin sample names do not match the coordinate records.")
}
i <- match(sample_names, population_map$name)
geo_output <- paste0(tools::file_path_sans_ext(output), ".geo")
writeLines(paste(
  seq_along(sample_names), sprintf('"%s"', sample_names),
  format(longitude[i], digits = 15, scientific = FALSE, trim = TRUE, decimal.mark = "."),
  format(latitude[i], digits = 15, scientific = FALSE, trim = TRUE, decimal.mark = "."),
  1L, sep = "\t"
), geo_output)

message(sprintf("Wrote %s (%d individuals, %d populations, %d loci).",
                output, length(ids), nrow(population_map), length(loci)))
message(sprintf("Wrote %s (%d sampling locations).", geo_output, length(sample_names)))
