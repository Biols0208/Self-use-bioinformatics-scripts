#!/usr/bin/env Rscript
# GENESPACE: reuse a prepared flat results/ directory (OrthoFinder >= 3.1).
# No OrthoFinder inference, DIAMOND search, or input file copying is performed.
# Usage: Rscript run_genespace_of315.R [--check-only]
# Configuration: edit defaults below or set the corresponding GS_* variables.

suppressPackageStartupMessages({
    library(GENESPACE)
    library(data.table)
})

fail <- function(...) stop(..., call. = FALSE)
flag_env <- function(name, default = FALSE) {
    x <- tolower(Sys.getenv(name, if (default) "1" else "0"))
    if (!x %in% c("1", "0", "true", "false"))
        fail(name, " must be 0/1 or TRUE/FALSE")
    x %in% c("1", "true")
}

# ============================================================
# 0. Configuration
# ============================================================
wd <- Sys.getenv("GS_WD", "/input")
path2mcscanx <- Sys.getenv("GS_MCSCANX", "/opt/MCScanX")
n_cores <- suppressWarnings(as.integer(Sys.getenv("GS_CORES", "16")))
oneway_blast <- flag_env("GS_ONEWAY_BLAST", FALSE)
# OrthoFinder 3.1.5 root-level HOGs are in Orthogroups.tsv.
# Only set TRUE for genuine legacy N0.tsv (e.g. OrthoFinder 2.5.5).
use_hogs <- flag_env("GS_USE_HOGS", FALSE)
# Preserve the original script's default: reference-positioned pan-genes only.
show_unplaced <- flag_env("GS_SHOW_UNPLACED", FALSE)
require_orthologues <- flag_env("GS_REQUIRE_ORTHOLOGUES", FALSE)
# Only controls exported matrices, NOT genomes included in GENESPACE itself.
refs_arg <- Sys.getenv("GS_REFS", "all")
args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% c("--check-only"))) fail("Usage: Rscript run_genespace_of315.R [--check-only]")
check_only <- "--check-only" %in% args
if (is.na(n_cores) || n_cores < 1L) fail("GS_CORES must be a positive integer")
if (!dir.exists(wd)) fail("Working directory does not exist: ", wd)
wd <- normalizePath(wd, mustWork = TRUE)
res_dir <- file.path(wd, "results")
bed_dir <- file.path(wd, "bed")
pep_dir <- file.path(wd, "peptide")

cat("GENESPACE: reuse prepared OrthoFinder results\n",
    "Start: ", as.character(Sys.time()), "\n",
    "Working directory: ", wd, "\n",
    "GENESPACE version: ", as.character(packageVersion("GENESPACE")), "\n",
    "R version: ", R.version.string, "\n",
    "useHOGs: ", use_hogs, "\n",
    "onewayBlast: ", oneway_blast, "\n",
    "nCores: ", n_cores, "\n\n", sep = "")

# ============================================================
# 1. Check genome names and required input files
# ============================================================
check_files <- function(paths, label) {
    if (!length(paths)) fail(label, ": no files supplied")
    info <- file.info(paths)
    bad <- is.na(info$size) | info$isdir %in% TRUE | info$size <= 0
    if (any(bad)) {
        print(head(paths[bad], 20L))
        fail(label, ": ", sum(bad), " missing, empty, or invalid files")
    }
    invisible(paths)
}

for (d in c(bed_dir, pep_dir, res_dir)) {
    if (!dir.exists(d)) fail("Required directory not found: ", d)
}
bed_ids <- sub("\\.bed$", "", list.files(bed_dir, pattern = "\\.bed$"))
pep_ids <- sub("\\.fa$", "", list.files(pep_dir, pattern = "\\.fa$"))
if (!setequal(bed_ids, pep_ids)) {
    cat("Only in BED: ", paste(setdiff(bed_ids, pep_ids), collapse = ", "), "\n", sep = "")
    cat("Only in peptide: ", paste(setdiff(pep_ids, bed_ids), collapse = ", "), "\n", sep = "")
    fail("BED and peptide genome IDs do not match")
}
genome_ids <- sort(bed_ids)
n_genomes <- length(genome_ids)
if (n_genomes < 2L) fail("At least two genomes are required")
if (any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", genome_ids)))
    fail("Invalid GENESPACE genome ID(s): ", paste(genome_ids[!grepl("^[A-Za-z][A-Za-z0-9_.]*$", genome_ids)], collapse = ", "))
ref_ids <- if (identical(refs_arg, "all")) genome_ids else unique(trimws(strsplit(refs_arg, ",", fixed = TRUE)[[1L]]))
if (!length(ref_ids) || any(!ref_ids %in% genome_ids))
    fail("Invalid GS_REFS. Use all or comma-separated genome IDs")

bed_files <- setNames(file.path(bed_dir, paste0(genome_ids, ".bed")), genome_ids)
pep_files <- setNames(file.path(pep_dir, paste0(genome_ids, ".fa")), genome_ids)
species_file <- file.path(res_dir, "SpeciesIDs.txt")
sequence_file <- file.path(res_dir, "SequenceIDs.txt")
og_file <- file.path(res_dir, "Orthogroups.tsv")
hog_file <- file.path(res_dir, "N0.tsv")
tree_file <- file.path(res_dir, "SpeciesTree_rooted.txt")
required_files <- c(species_file, sequence_file, og_file, if (use_hogs) hog_file)
check_files(c(bed_files, pep_files, required_files), "Core input")
if (!use_hogs && file.exists(hog_file))
    cat("NOTE: N0.tsv exists but will NOT be used (GS_USE_HOGS=0).\n")
if (!file.exists(tree_file)) {
    warning("SpeciesTree_rooted.txt not found; species tree ordering is unavailable", call. = FALSE)
} else {
    check_files(tree_file, "Species tree")
    if (requireNamespace("ape", quietly = TRUE)) {
        tr <- ape::read.tree(tree_file)
        if (!inherits(tr, "phylo") || anyDuplicated(tr$tip.label) || !setequal(tr$tip.label, genome_ids))
            fail("Species tree tips do not match genome IDs")
    }
}

# Use the installed GENESPACE parsers, not a separate interpretation of IDs.
sid <- GENESPACE:::read_orthofinderSpeciesIDs(species_file)
if (!is.numeric(sid) || anyNA(sid) || any(!is.finite(sid)) || any(sid < 0 | sid != floor(sid)) ||
    anyDuplicated(sid) || is.null(names(sid)) || anyDuplicated(names(sid)) ||
    !setequal(names(sid), genome_ids)) {
    print(sid)
    fail("SpeciesIDs.txt is incompatible. Species names must match BED/FASTA basenames after GENESPACE parsing (normally use .fa)")
}
sid <- sid[genome_ids]
seqid <- GENESPACE:::read_orthofinderSequenceIDs(sequence_file)
if (!all(c("ofID", "id", "genomeNum") %in% names(seqid))) fail("Unexpected SequenceIDs parser output")
if (!nrow(seqid) || anyNA(seqid$ofID) || anyNA(seqid$id) ||
    any(!nzchar(seqid$id)) || anyDuplicated(seqid$ofID) ||
    any(!grepl("^[0-9]+_[0-9]+$", seqid$ofID)))
    fail("Invalid or duplicated entries in SequenceIDs.txt")
seqid[, genome := names(sid)[match(genomeNum, sid)]]
if (anyNA(seqid$genome)) fail("Unknown species number in SequenceIDs.txt")
if (anyDuplicated(seqid, by = c("genome", "id"))) fail("Duplicated gene ID within a species in SequenceIDs.txt")
seq_by_genome <- split(seqid$id, seqid$genome)
ofid_by_genome <- split(seqid$ofID, seqid$genome)

cat("Detected genomes: ", n_genomes, "\n", paste(genome_ids, collapse = "\n"), "\n\n", sep = "")

# ============================================================
# 2. Validate gene ID mapping and root orthogroups
# ============================================================
cat("========== Gene ID checks ==========\n")
# A strict bijection is deliberate: the BED, peptide and OF run should be
# based on the same protein-coding gene set. Do not silently discard genes.
assert_same_ids <- function(a, b, a_label, b_label, genome) {
    if (anyNA(a) || anyNA(b) || any(!nzchar(a)) || any(!nzchar(b)) ||
        anyDuplicated(a) || anyDuplicated(b))
        fail("Empty or duplicated IDs: ", genome, " (", a_label, "/", b_label, ")")
    if (!setequal(a, b)) {
        cat("Only in ", a_label, ": ", paste(head(setdiff(a, b), 10L), collapse = ", "), "\n", sep = "")
        cat("Only in ", b_label, ": ", paste(head(setdiff(b, a), 10L), collapse = ", "), "\n", sep = "")
        fail("Gene ID mismatch: ", genome, " (", a_label, "/", b_label, ")")
    }
}

id_qc <- rbindlist(lapply(genome_ids, function(g) {
    b <- fread(bed_files[[g]], sep = "\t", header = FALSE,
               colClasses = "character", quote = "", showProgress = FALSE)
    if (ncol(b) != 4L || !nrow(b)) fail("Expected nonempty 4-column BED: ", g)
    st <- suppressWarnings(as.numeric(b[[2L]]))
    en <- suppressWarnings(as.numeric(b[[3L]]))
    if (anyNA(b[[1L]]) || any(!nzchar(b[[1L]])) ||
        any(!is.finite(st) | !is.finite(en) | st < 0 | en <= st |
            st != floor(st) | en != floor(en) | en > .Machine$integer.max))
        fail("Invalid BED coordinates: ", g)
    bed_gene_ids <- b[[4L]]
    # Same full FASTA header semantics as GENESPACE's Biostrings reader.
    pep_gene_ids <- names(GENESPACE:::get_nAA(pep_files[[g]]))
    of_gene_ids <- seq_by_genome[[g]]
    if (!length(pep_gene_ids) || !length(of_gene_ids)) fail("No peptide/OF IDs: ", g)
    if (any(grepl("[:,[:space:]]", bed_gene_ids)))
        fail("BED IDs contain colon, comma or whitespace: ", g)
    assert_same_ids(bed_gene_ids, pep_gene_ids, "BED", "peptide", g)
    assert_same_ids(bed_gene_ids, of_gene_ids, "BED", "SequenceIDs", g)
    cat(sprintf("%-32s %9d genes: PASS\n", g, length(bed_gene_ids)))
    data.table(genome = g, bed_genes = length(bed_gene_ids),
               peptide_genes = length(pep_gene_ids), of_genes = length(of_gene_ids))
}))

# parse_ogs expects the exact Orthogroup header and species columns.
# Do NOT rename an arbitrary HOG table or fabricate N0.tsv.
check_group_table <- function(path, hog = FALSE) {
    tab <- fread(path, sep = "\t", header = TRUE, colClasses = "character",
                 check.names = FALSE, quote = "", na.strings = NULL, showProgress = FALSE)
    meta <- if (hog) c("HOG", "OG", "Gene Tree Parent Clade") else "Orthogroup"
    if (!nrow(tab) || anyDuplicated(names(tab)) ||
        !identical(head(names(tab), length(meta)), meta) ||
        !setequal(setdiff(names(tab), meta), genome_ids)) {
        print(names(tab))
        fail("Incompatible group table header: ", path)
    }
    groups <- tab[[1L]]
    if (anyNA(groups) || any(!nzchar(trimws(groups))) || anyDuplicated(trimws(groups)))
        fail("Missing or duplicated group IDs: ", path)
    counts <- vapply(genome_ids, function(g) {
        x <- tab[[g]]
        x <- x[!is.na(x) & nzchar(trimws(x))]
        ids <- trimws(unlist(strsplit(x, ",", fixed = TRUE), use.names = FALSE))
        if (any(!nzchar(ids)) || anyDuplicated(ids)) fail("Empty or duplicated group member: ", g, " in ", path)
        missing <- setdiff(ids, seq_by_genome[[g]])
        if (length(missing)) {
            print(head(missing, 10L))
            fail("Orthogroup members absent from SequenceIDs.txt: ", g)
        }
        if (!length(ids)) fail("No assigned orthogroup members for ", g)
        length(ids)
    }, integer(1L))
    cat(basename(path), ": ", nrow(tab), " groups; member IDs validated\n", sep = "")
    counts
}
id_qc[, og_assigned := unname(check_group_table(og_file)[genome])]
if (use_hogs) id_qc[, hog_assigned := unname(check_group_table(hog_file, hog = TRUE)[genome])]
id_qc[, og_unassigned := of_genes - og_assigned]
print(id_qc)
# Unassigned genes are legitimate; they are not evidence of gene loss.

# ============================================================
# 3. Validate each required BLAST file and optional orthologues
# ============================================================
cat("\n========== Protein similarity files ==========\n")
pairs <- CJ(query = genome_ids, target = genome_ids)
pairs[, blast := file.path(res_dir, sprintf("Blast%s_%s.txt.gz", sid[query], sid[target]))]
pairs[, present := file.exists(blast)]
if (!oneway_blast) {
    check_files(pairs$blast, "Reciprocal BLAST")
} else {
    # For each unordered pair including self, at least one real file must exist.
    reverse_path <- file.path(res_dir, sprintf("Blast%s_%s.txt.gz", sid[pairs$target], sid[pairs$query]))
    if (any(!pairs$present & !file.exists(reverse_path))) {
        print(head(pairs[!present & !file.exists(reverse_path), .(query, target, blast)], 20L))
        fail("Incomplete one-way BLAST data")
    }
    check_files(pairs$blast[pairs$present], "One-way BLAST")
}
# Sample every present gzip file; this does not scan all rows or verify CRCs.
check_blast_sample <- function(path, q, t) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con, n = 5L, warn = FALSE)
    if (!length(lines)) fail("No decompressed BLAST hits: ", path)
    fields <- strsplit(lines, "\t", fixed = TRUE)
    if (any(lengths(fields) != 12L)) fail("Expected 12 BLAST outfmt 6 fields: ", path)
    qids <- vapply(fields, `[`, character(1L), 1L)
    tids <- vapply(fields, `[`, character(1L), 2L)
    if (any(!qids %in% ofid_by_genome[[q]]) || any(!tids %in% ofid_by_genome[[t]]))
        fail("BLAST IDs/direction do not match SequenceIDs.txt: ", path)
    invisible(TRUE)
}
for (i in which(pairs$present)) {
    check_blast_sample(pairs$blast[i], pairs$query[i], pairs$target[i])
}
expected_pairs <- n_genomes * (n_genomes + 1L) / 2L
cat("BLAST files checked: ", sum(pairs$present), "\n",
    "Expected GENESPACE unordered pairs (including self): ", expected_pairs, "\n", sep = "")

orth <- pairs[query != target, .(query, target)]
orth[, path := file.path(res_dir, sprintf("%s__v__%s.tsv", query, target))]
orth[, present := file.exists(path)]
if (any(orth$present)) {
    check_files(orth$path[orth$present], "Pairwise orthologues")
    for (i in which(orth$present)) {
        h <- names(fread(orth$path[i], sep = "\t", header = TRUE, nrows = 0L,
                         check.names = FALSE, showProgress = FALSE))
        if (length(h) != 3L || !identical(h[2:3], c(orth$query[i], orth$target[i])))
            fail("Invalid pairwise orthologue header: ", orth$path[i])
    }
}
cat("Pairwise orthologue files: ", sum(orth$present), "/", nrow(orth), "\n", sep = "")
if (any(!orth$present)) {
    msg <- "Missing pairwise orthologue files: NSOrtho evidence and broad PAV may be incomplete."
    if (require_orthologues) fail(msg) else warning(msg, call. = FALSE)
}

# ============================================================
# 4. Initialize GENESPACE and verify that it recognizes results/
# ============================================================
cat("\n========== GENESPACE preflight ==========\n")
gpar <- init_genespace(
    wd = wd,
    genomeIDs = genome_ids,
    ploidy = rep(1L, n_genomes),
    path2mcscanx = path2mcscanx,
    rawOrthofinderDir = NA,
    onewayBlast = oneway_blast,
    useHOGs = use_hogs,
    orthofinderInBlk = FALSE,
    nCores = n_cores,
    dotplots = "never"
)
if (!setequal(gpar$genomeIDs, genome_ids) ||
    !identical(normalizePath(gpar$paths$results, mustWork = TRUE), normalizePath(res_dir, mustWork = TRUE)))
    fail("GENESPACE initialized unexpected genome IDs or results path")
if (length(gpar$shellCalls$mcscanx_h) != 1L || is.na(gpar$shellCalls$mcscanx_h))
    fail("GENESPACE could not find a usable MCScanX_h: ", path2mcscanx)

# Prevent invoking OrthoFinder even if a future GENESPACE fallback is reached.
# Keep the original OF source directory untouched; this path is intentionally absent.
disabled_of_dir <- file.path(wd, ".orthofinder_disabled")
if (file.exists(disabled_of_dir)) fail("Reserved path already exists: ", disabled_of_dir)
gpar$shellCalls$orthofinder <- NA_character_
gpar$paths$orthofinder <- disabled_of_dir
gpar$paths$rawOrthofinder <- disabled_of_dir

# Require fresh recognition, not a stale $synteny object.
gpar$synteny <- NULL
gcheck <- GENESPACE:::set_syntenyParams(gpar)
blast_md <- gcheck$synteny$blast
if (length(gcheck$synteny$SpeciesIDs) != 1L || is.na(gcheck$synteny$SpeciesIDs) ||
    !file.exists(gcheck$synteny$SpeciesIDs) || is.null(blast_md) || !nrow(blast_md))
    fail("Prepared results/ was not recognized. Aborting before run_genespace()")
if (!all(c("query", "target", "queryBlast", "targetBlast", "synHits") %in% names(blast_md)))
    fail("Unexpected GENESPACE synteny metadata format")
pair_key <- function(q, t) paste(pmin(q, t), pmax(q, t), sep = "\t")
observed <- pair_key(as.character(blast_md$query), as.character(blast_md$target))
expected <- unique(pair_key(pairs$query, pairs$target))
if (nrow(blast_md) != expected_pairs || anyDuplicated(observed) || !setequal(observed, expected))
    fail("GENESPACE did not recognize all unordered genome comparisons (including self)")
raw_blast <- unique(c(blast_md$queryBlast, blast_md$targetBlast))
raw_blast <- raw_blast[!is.na(raw_blast) & nzchar(raw_blast)]
check_files(raw_blast, "GENESPACE-recognized BLAST files")
if (!oneway_blast && length(raw_blast) != n_genomes^2)
    fail("GENESPACE did not recognize all reciprocal BLAST files")
syn_files <- unique(blast_md$synHits)
cat("GENESPACE pairwise entries: ", nrow(blast_md), "/", expected_pairs, "\n",
    "Existing syntenicHits: ", sum(file.exists(syn_files)), "/", length(syn_files), "\n",
    "Prepared results recognized: PASS\n", sep = "")
if (any(file.exists(syn_files))) check_files(syn_files[file.exists(syn_files)], "Existing syntenicHits")

# ============================================================
# 5. Cache provenance / safe resume
# ============================================================
# Fast file metadata comparison, not a content checksum. Reuse only caches
# generated after this script established the same input manifest.
manifest_path <- file.path(res_dir, ".genespace_reuse_manifest.rds")
input_paths <- sort(unique(c(unname(bed_files), unname(pep_files), required_files,
                             pairs$blast[pairs$present], orth$path[orth$present],
                             if (file.exists(tree_file)) tree_file)))
fi <- file.info(input_paths)
manifest <- list(schema = 1L, genespace = as.character(packageVersion("GENESPACE")),
                 genomes = genome_ids, ploidy = rep(1L, n_genomes),
                 params = gpar$params[setdiff(names(gpar$params), "nCores")],
                 mcscanx = gpar$shellCalls$mcscanx_h,
                 files = data.frame(path = input_paths, size = fi$size,
                                    mtime = as.numeric(fi$mtime), stringsAsFactors = FALSE))
cache_dirs <- file.path(wd, c("syntenicHits", "pangenes", "riparian", "dotplots"))
cache_present <- any(vapply(cache_dirs, function(d) {
    dir.exists(d) && length(list.files(d, all.files = TRUE, no.. = TRUE, recursive = TRUE)) > 0L
}, logical(1L))) || any(file.exists(file.path(res_dir, c("combBed.txt", "blkCoords.txt", "gsParams.rda"))))
if (file.exists(manifest_path)) {
    old_manifest <- readRDS(manifest_path)
    if (!identical(old_manifest, manifest))
        fail("Input files or GENESPACE parameters changed since the previous run. Use a clean working directory; old caches are not safe to reuse")
    cat("Input manifest matches; resume permitted.\n")
} else if (cache_present) {
    fail("Existing GENESPACE caches without a matching manifest. Use a fresh working directory containing only bed/, peptide/ and prepared OrthoFinder results/ files")
}
if (check_only) {
    cat("\nPRE-FLIGHT PASS. No GENESPACE analysis performed.\n")
    quit(save = "no", status = 0L)
}
if (!file.exists(manifest_path)) saveRDS(manifest, manifest_path)

# ============================================================
# 6. Run / resume GENESPACE without running OrthoFinder
# ============================================================
cat("\n========== Running / resuming GENESPACE ==========\n")
out <- run_genespace(
    gsParam = gpar,
    overwrite = FALSE,
    overwriteBed = FALSE,
    overwriteSynHits = FALSE,
    overwriteInBlkOF = FALSE,
    makePairwiseFiles = FALSE
)
if (!setequal(out$genomeIDs, genome_ids)) fail("Unexpected genome IDs returned by run_genespace()")
all_genomes <- out$genomeIDs
comb_bed_file <- file.path(out$paths$results, "combBed.txt")
check_files(comb_bed_file, "Final combined BED")
comb_bed <- GENESPACE:::read_combBed(comb_bed_file)
if (!all(c("genome", "id", "ofID", "og", "globOG") %in% names(comb_bed)) ||
    !setequal(unique(comb_bed$genome), all_genomes) || anyNA(comb_bed$ofID) || anyNA(comb_bed$og))
    fail("Final combBed.txt is incomplete")
if (!identical(out$params$useHOGs, use_hogs)) fail("Unexpected HOG mode in final GENESPACE parameters")
if (isTRUE(out$params$orthofinderInBlk)) fail("Unexpected in-block OrthoFinder mode")
cb_counts <- comb_bed[, .(final_genes = .N), by = genome]
if (anyDuplicated(comb_bed, by = c("genome", "id")) ||
    any(cb_counts$final_genes != id_qc$bed_genes[match(cb_counts$genome, id_qc$genome)]))
    fail("Final combined BED gene counts/IDs do not match validated input")

# ============================================================
# 7. Export reference-specific pan-gene / PAV / copy matrices
# ============================================================
# PASS = GENESPACE positioned syntenic pan-gene representative membership,
# not proof that every member is a direct anchor. Arrays are separately flagged.
# NSOrtho = non-syntenic orthologue. badOG is not syntenic evidence.
# All counts are unique gene IDs per pgID x genome, NOT genome-wide CNV calls.
# pgID is reference-specific and must not be merged across references by ID alone.

out_dir <- file.path(wd, "PAV_Matrices")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(id_qc, file.path(out_dir, "Input_gene_ID_QC.tsv"), sep = "\t")
fwrite(pairs, file.path(out_dir, "Input_BLAST_QC.tsv"), sep = "\t")
fwrite(orth, file.path(out_dir, "Input_orthologue_QC.tsv"), sep = "\t")

clean_members <- function(x) {
    x <- trimws(as.character(unlist(x, recursive = TRUE, use.names = FALSE)))
    unique(x[!is.na(x) & nzchar(x)])
}
flatten_col <- function(x) {
    if (!is.list(x)) return(x)
    vapply(x, function(z) {
        z <- clean_members(z)
        if (length(z)) paste(z, collapse = ";") else NA_character_
    }, character(1L))
}

write_matrix <- function(df, prefix, ref) {
    path <- file.path(out_dir, paste0(prefix, "_Ref_", ref, ".csv"))
    # Write to a temporary file before replacing only the intended export.
    tmp <- tempfile(pattern = ".matrix_", tmpdir = out_dir)
    on.exit(unlink(tmp), add = TRUE)
    fwrite(df, tmp, sep = ",", quote = "auto", na = "NA")
    if (!file.rename(tmp, path)) fail("Cannot save: ", path)
    invisible(path)
}

export_ref <- function(ref_id) {
    cat("\nReference: ", ref_id, "\n", sep = "")
    wide <- as.data.table(query_pangenes(
        gsParam = out, refGenome = ref_id, transform = TRUE,
        showArrayMem = TRUE, showNSOrtho = TRUE,
        maxMem2Show = Inf, showUnPlacedPgs = show_unplaced
    ))
    long <- as.data.table(query_pangenes(
        gsParam = out, refGenome = ref_id, transform = FALSE,
        showArrayMem = TRUE, showNSOrtho = TRUE,
        maxMem2Show = Inf, showUnPlacedPgs = show_unplaced
    ))
    meta_cols <- c("pgID", "interpChr", "interpOrd", "og", "repGene", "genome", "chr", "start", "end")
    if (!nrow(wide) || !all(c(meta_cols, all_genomes) %in% names(wide)))
        fail("Empty pan-gene matrix or missing genome/metadata columns: ", ref_id)
    if (!nrow(long) || !all(c("pgID", "genome", "id", "ofID", "flag", "interpOrd") %in% names(long)))
        fail("Unexpected long-format pan-gene table: ", ref_id)
    if (anyNA(wide$pgID) || anyDuplicated(wide$pgID) || !setequal(wide$pgID, long$pgID))
        fail("Pan-gene IDs are duplicated or inconsistent between wide and long output: ", ref_id)
    if (anyNA(long$genome) || any(!long$genome %in% all_genomes) ||
        anyNA(long$id) || any(!nzchar(long$id)) || anyNA(long$ofID) ||
        anyNA(long$flag) || any(!long$flag %in% c("PASS", "array", "badOG", "NSOrtho")))
        fail("Unknown gene IDs, genome IDs or pan-gene flags: ", ref_id)

    metadata <- as.data.frame(wide[, ..meta_cols])
    detailed <- as.data.frame(wide[, c(meta_cols, all_genomes), with = FALSE])
    detailed[] <- lapply(detailed, flatten_col)
    # Use the original wide table only for display. Count directly from the
    # long table to avoid treating suffixes (*, +), blanks or list cells as IDs.
    counts <- long[, .(
        all_n = uniqueN(ofID),
        syn_n = uniqueN(ofID[flag == "PASS" & !is.na(interpOrd)]),
        array_n = uniqueN(ofID[flag == "array"]),
        ns_n = uniqueN(ofID[flag == "NSOrtho"])
    ), by = .(pgID, genome)]
    make_counts <- function(field) {
        z <- copy(metadata)
        for (g in all_genomes) {
            sub <- counts[counts$genome == g]
            v <- sub[[field]][match(z$pgID, sub$pgID)]
            # Absent rows are zeros only after the input/wide schema is valid.
            v[is.na(v)] <- 0L
            z[[g]] <- as.integer(v)
        }
        z
    }
    as_pav <- function(z) {
        for (g in all_genomes) z[[g]] <- as.integer(z[[g]] > 0L)
        z
    }
    cn_all <- make_counts("all_n")
    cn_syn <- make_counts("syn_n")
    cn_array <- make_counts("array_n")
    cn_ns <- make_counts("ns_n")
    for (g in all_genomes) {
        if (any(cn_syn[[g]] + cn_array[[g]] + cn_ns[[g]] > cn_all[[g]]))
            fail("Unexpected overlapping flags for the same gene within a pan-gene entry: ", ref_id)
        wide_pav <- vapply(wide[[g]], function(x) as.integer(length(clean_members(x)) > 0L), integer(1L))
        if (!identical(unname(wide_pav), as.integer(cn_all[[g]] > 0L)))
            fail("Wide and long pan-gene presence calls disagree: ", ref_id, " / ", g)
    }
    # NS orthologue evidence for an unprovided directional file is not a
    # confident absence. Use NA for affected zeros in the NS-specific PAV.
    # Non-syntenic annotations are added through pan-gene representatives,
    # which need not belong to the selected reference genome.
    ns_pav <- as_pav(cn_ns)
    if (any(!orth$present)) {
        missing_targets <- unique(orth$target[!orth$present])
        for (g in missing_targets) ns_pav[[g]][ns_pav[[g]] == 0L] <- NA_integer_
    }
    write_matrix(detailed, "PanGene_matrix", ref_id)
    write_matrix(as_pav(cn_all), "PAV_binary", ref_id)
    write_matrix(as_pav(cn_syn), "PAV_syntenic", ref_id)
    write_matrix(cn_all, "CopyNumber_all", ref_id)
    write_matrix(cn_syn, "CopyNumber_syntenic", ref_id)
    write_matrix(cn_array, "CopyNumber_array", ref_id)
    write_matrix(ns_pav, "PAV_nonSyntenic", ref_id)
    cat("  Saved 7 matrices; pan-gene entries: ", nrow(wide), "\n", sep = "")
    nrow(wide)
}

status <- rbindlist(lapply(ref_ids, function(ref) {
    tryCatch({
        n <- export_ref(ref)
        data.table(reference = ref, status = "PASS", pangenes = n, error = NA_character_)
    }, error = function(e) {
        message("EXPORT FAILED [", ref, "]: ", conditionMessage(e))
        data.table(reference = ref, status = "FAIL", pangenes = NA_integer_, error = conditionMessage(e))
    })
}))
fwrite(status, file.path(out_dir, "PAV_export_status.tsv"), sep = "\t", na = "NA")

# ============================================================
# 8. Summary
# ============================================================
summary_file <- file.path(out_dir, "PAV_summary.txt")
summary_lines <- c(
    "GENESPACE prepared-results analysis summary",
    paste("Date:", Sys.time()),
    paste("GENESPACE:", packageVersion("GENESPACE")),
    paste("Genomes:", length(all_genomes)),
    paste("Genome IDs:", paste(all_genomes, collapse = ", ")),
    paste("Root-group parser:", if (use_hogs) "legacy N0.tsv" else "Orthogroups.tsv"),
    paste("Reciprocal BLAST:", !oneway_blast),
    paste("Orthologue files:", sum(orth$present), "/", nrow(orth)),
    paste("Include unplaced pan-genes:", show_unplaced),
    paste("Final distinct GENESPACE og labels:", uniqueN(comb_bed$og)),
    paste("Exported references:", sum(status$status == "PASS"), "/", nrow(status)),
    "", "Gene counts:", capture.output(print(cb_counts)),
    "", "Export status:", capture.output(print(status)),
    "", "Interpretation:",
    "PAV_binary = any reported membership (including arrays and NSOrtho).",
    "PAV_syntenic / CopyNumber_syntenic = positioned PASS membership only; not individual anchor validation.",
    "CopyNumber_all = distinct genes per reference-specific pan-gene entry, not genomic CNV.",
    "CopyNumber_array = array-flagged membership; not necessarily a local tandem copy at the reference locus.",
    "PAV_nonSyntenic = NSOrtho membership; some zeros become NA when directional orthologue files are missing.",
    "0 = not detected under the current annotation and GENESPACE analysis; not proven evolutionary gene loss.",
    "Do not sum pan-gene copy counts across rows to infer whole-genome gene copy numbers."
)
writeLines(summary_lines, summary_file)
cat("\nSummary: ", summary_file, "\n", sep = "")
print(status)
if (any(status$status != "PASS")) fail("One or more reference exports failed; see PAV_export_status.tsv")
cat("All requested references exported successfully. End: ", as.character(Sys.time()), "\n", sep = "")
