###############################################################################
# aggregate_interactions.R
#
# Merges per-sample DuplexDiscovereR duplex groups (DGs) into one
# non-redundant table of listed snoRNA - partner interactions.
#
#   1. keep each sample's snoRNA-partner DGs: one arm's gene_id is a listed
#      snoRNA, the other arm's gene_type is in partner_biotypes (same rule
#      run_intarna.py applies)
#   1b. proximity-ligation samples: keep DGs with IntaRNA n_bp >= intarna_min_bp,
#       per sample, before merging
#   2. merge DGs across samples around seeds (highest-read DG first; every
#      member must overlap the seed on both arms by >= merge_min_frac of the
#      shorter arm, so merges cannot chain). Reported arms = span of the
#      members' DG arms.
#   3. pool read support of the DGs in each merged entry
#   4. annotate each entry with its seed DG's annotation (DuplexDiscovereR's
#      per-sample annotation; the merged span is not re-annotated); the listed
#      snoRNA arm goes on the left
#   4b. binding site: the seed DG's IntaRNA hybrid in genomic coordinates
#       (left_site_*, right_site_* in the tables; sno_site_*, pc_site_* in the
#       rds, whose arms are A/B; n_bp, hybrid_E, hybridDP) and site_support =
#       share of the entry's reads whose own DG hybrid overlaps the seed's
#       hybrid on both RNAs (>= merge_min_frac of the shorter site)
#   5. write a full table and a min_reads-filtered subset
#
###############################################################################

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

library(DuplexDiscovereR)
library(InteractionSet)
library(GenomicRanges)
library(data.table)

rds_files <- as.character(snakemake@input[["rds"]])
sample_names <- as.character(snakemake@params[["samples"]])
protocols <- as.character(snakemake@params[["protocols"]])
cell_types <- as.character(snakemake@params[["cell_types"]])
min_reads <- as.integer(snakemake@params[["min_reads"]])
merge_min_frac <- as.numeric(snakemake@params[["merge_min_frac"]])

stopifnot(
  "samples/protocols length mismatch" =
    length(rds_files) == length(sample_names) &&
    length(rds_files) == length(protocols) &&
    length(rds_files) == length(cell_types)
)

ch <- function(x) as.character(x)

# listed snoRNA IDs: gene IDs in column 4 (BED-like) or column 1 (one ID per
# line); "ID1-ID2" entries (overlapping annotations) match either ID.
sno_list <- fread(as.character(snakemake@input[["snorna_list"]]), header = FALSE)
sno_ids <- unique(unlist(strsplit(trimws(as.character(sno_list[[if (ncol(sno_list) >= 4) 4 else 1]])), "-", fixed = TRUE)))
partner <- as.character(snakemake@params[["partner"]])
message("listed snoRNA IDs: ", length(sno_ids),
        " | partner biotypes: ", paste(partner, collapse = ", "))

# TRUE where arm 1 is a listed snoRNA and arm 2 a partner biotype.
# NA ids/types never match (%in% returns FALSE for NA).
sno_partner <- function(id1, type2) ch(id1) %in% sno_ids & ch(type2) %in% partner

# ---------------------------------------------------------------------------
# 1. load and filter per-sample DGs
# ---------------------------------------------------------------------------
gi_list <- lapply(seq_along(rds_files), function(i) {
  gi <- readRDS(rds_files[i])
  m <- mcols(gi)
  keep <- sno_partner(m$gene_id.A, m$gene_type.B) | sno_partner(m$gene_id.B, m$gene_type.A)
  message("[", sample_names[i], "] ", sum(keep), " / ", length(gi), " DGs")
  gi[keep]
})
names(gi_list) <- sample_names

# ---------------------------------------------------------------------------
# 1b. IntaRNA hybrid of every DG, then the base-pairing filter for
#     proximity-ligation samples
# ---------------------------------------------------------------------------
intarna_files <- as.character(snakemake@input[["intarna"]])
proximity_samples <- as.character(snakemake@params[["proximity_samples"]])
min_bp <- as.integer(snakemake@params[["intarna_min_bp"]])
names(intarna_files) <- sample_names

to_genome <- function(s0, e0, st, p1, p2) {
  minus <- st == "-"
  list(as.integer(fifelse(minus, e0 - p2 + 1L, s0 + p1 - 1L)),
       as.integer(fifelse(minus, e0 - p1 + 1L, s0 + p2 - 1L)))
}

for (s in names(gi_list)) {
  gi <- gi_list[[s]]
  if (length(gi) == 0L) next
  sc <- fread(intarna_files[[s]],
              select = c("dg_id", "guide_arm", "len_guide", "len_partner", "n_bp",
                         "E", "hybridDP", "start1", "end1", "start2", "end2"),
              colClasses = list(character = c("dg_id", "guide_arm", "hybridDP")))
  m <- match(as.character(mcols(gi)$dg_id), sc$dg_id)
  stopifnot("DG missing from IntaRNA table" = !anyNA(m))
  sc <- sc[m]

  a <- anchors(gi, "first"); b <- anchors(gi, "second")
  gA <- sc$guide_arm == "A"
  stopifnot("guide_arm must be A or B" = all(sc$guide_arm %in% c("A", "B")))
  gs  <- fifelse(gA, start(a), start(b)); ge <- fifelse(gA, end(a), end(b))
  gst <- fifelse(gA, as.character(strand(a)), as.character(strand(b)))
  ps  <- fifelse(gA, start(b), start(a)); pe <- fifelse(gA, end(b), end(a))
  pst <- fifelse(gA, as.character(strand(b)), as.character(strand(a)))
  stopifnot("IntaRNA arm lengths differ from the DG arms" =
              all(sc$len_guide == ge - gs + 1L & sc$len_partner == pe - ps + 1L))

  sno <- to_genome(gs, ge, gst, sc$start1, sc$end1)
  pc  <- to_genome(ps, pe, pst, sc$start2, sc$end2)
  mcols(gi)$sno_site_s <- sno[[1]]; mcols(gi)$sno_site_e <- sno[[2]]
  mcols(gi)$pc_site_s  <- pc[[1]];  mcols(gi)$pc_site_e  <- pc[[2]]
  mcols(gi)$n_bp       <- as.integer(fifelse(is.na(sc$n_bp), 0L, as.integer(sc$n_bp)))
  mcols(gi)$hybrid_E   <- as.numeric(sc$E)
  mcols(gi)$hybridDP   <- ch(sc$hybridDP)

  if (s %in% proximity_samples) {
    keep <- mcols(gi)$n_bp >= min_bp
    message(sprintf("  [%-38s] IntaRNA bp >= %d: %8d / %8d",
                    s, min_bp, sum(keep), length(keep)))
    gi <- gi[keep]
  }
  gi_list[[s]] <- gi
}

# Samples with no DGs left contribute nothing, so drop them
n_dg <- vapply(gi_list, length, integer(1))
if (any(n_dg == 0)) {
  message("dropping samples with no DGs left: ",
          paste(sample_names[n_dg == 0], collapse = ", "))
  nonempty     <- n_dg > 0
  gi_list      <- gi_list[nonempty]
  sample_names <- sample_names[nonempty]
  protocols    <- protocols[nonempty]
  cell_types   <- cell_types[nonempty]
}
stopifnot("no sample has any DG left" = length(gi_list) > 0)

# ---------------------------------------------------------------------------
# 2. build the cross-sample superset by seed-based merging
#
# Pool every sample's DGs and decide which pairs are compatible on the DG
# arms. Then, take the unassigned DG with the most reads as a seed, and assign it
# and every unassigned DG compatible with THAT SEED to one entry. Every member must match
# the seed itself, not just a neighbour, so entries cannot chain into long
# "staircases". Each DG belongs to exactly one entry, so read support needs no
# re-mapping.
# ---------------------------------------------------------------------------
pool <- rbindlist(lapply(seq_along(gi_list), function(i) {
  gi <- gi_list[[i]]
  a <- anchors(gi, "first"); b <- anchors(gi, "second")
  m <- mcols(gi)
  data.table(chrA = as.character(seqnames(a)), sA = start(a), eA = end(a),
             stA = as.character(strand(a)),
             chrB = as.character(seqnames(b)), sB = start(b), eB = end(b),
             stB = as.character(strand(b)),
             # DuplexDiscovereR's per-sample annotation of each arm
             gidA = ch(m$gene_id.A), gnA = ch(m$gene_name.A), gtA = ch(m$gene_type.A),
             gidB = ch(m$gene_id.B), gnB = ch(m$gene_name.B), gtB = ch(m$gene_type.B),
             sample = sample_names[i], protocol = protocols[i], cell_type = cell_types[i],
             n_reads = as.integer(m$n_reads),
             # IntaRNA hybrid
             snoS = m$sno_site_s, snoE = m$sno_site_e,
             pcS = m$pc_site_s, pcE = m$pc_site_e,
             n_bp = m$n_bp, hE = m$hybrid_E, hDP = ch(m$hybridDP))
}))
message("pooled DGs: ", nrow(pool), " | merging DG arms: ",
        sprintf("overlap >= %g of the shorter arm, both arms", merge_min_frac))

pooled_gi <- GInteractions(
  GRanges(pool$chrA, IRanges(pool$sA, pool$eA), strand = pool$stA),
  GRanges(pool$chrB, IRanges(pool$sB, pool$eB), strand = pool$stB),
  mode = "strict")
a <- anchors(pooled_gi, "first")
sw <- !(as.character(seqnames(a)) == pool$chrA & start(a) == pool$sA &
        end(a) == pool$eA & as.character(strand(a)) == pool$stA)
rm(a)
pool[sw, `:=`(chrA = chrB, chrB = chrA, stA = stB, stB = stA,
              sA = sB, sB = sA, eA = eB, eB = eA,
              gidA = gidB, gidB = gidA, gnA = gnB, gnB = gnA, gtA = gtB, gtB = gtA)]
message("pooled DGs with anchors swapped by strict mode: ", sum(sw))

# Search per chromosome/strand pair
pool[, grp := .GRP, by = .(chrA, stA, chrB, stB)]
grp_ix <- split(seq_len(nrow(pool)), pool$grp)
message("chromosome-pair groups: ", length(grp_ix),
        " | largest: ", max(lengths(grp_ix)), " DGs")
hq <- vector("list", length(grp_ix)); hs <- vector("list", length(grp_ix))
for (g in seq_along(grp_ix)) {
  ix <- grp_ix[[g]]
  h <- findOverlaps(pooled_gi[ix], pooled_gi[ix], use.region = "same")
  q <- ix[queryHits(h)]; s <- ix[subjectHits(h)]
  rm(h)
  ovA <- pmin(pool$eA[q], pool$eA[s]) - pmax(pool$sA[q], pool$sA[s]) + 1L
  ovB <- pmin(pool$eB[q], pool$eB[s]) - pmax(pool$sB[q], pool$sB[s]) + 1L
  wA <- pmin(pool$eA[q] - pool$sA[q], pool$eA[s] - pool$sA[s]) + 1L
  wB <- pmin(pool$eB[q] - pool$sB[q], pool$eB[s] - pool$sB[s]) + 1L
  ok <- ovA >= merge_min_frac * wA & ovB >= merge_min_frac * wB
  hq[[g]] <- q[ok]; hs[[g]] <- s[ok]
}
hq <- unlist(hq, use.names = FALSE); hs <- unlist(hs, use.names = FALSE)
pool[, grp := NULL]
rm(grp_ix)
rm(pooled_gi)
message("compatible DG pairs (incl. self): ", length(hq))

nb <- split(hs, factor(hq, levels = seq_len(nrow(pool))))
rm(hq, hs)
cl <- integer(nrow(pool))
seed <- integer(0)       # seed[k] = pool row of entry k's seed DG
k <- 0L
for (i in order(-pool$n_reads, seq_len(nrow(pool)))) {
  if (cl[i] != 0L) next
  k <- k + 1L
  seed[k] <- i
  m <- nb[[i]]
  cl[c(i, m[cl[m] == 0L])] <- k
}
rm(nb)
pool[, idx := cl]

# reported arms: span of the members' DG arms
span <- pool[, .(chrA = chrA[1], sA = min(sA), eA = max(eA), stA = stA[1],
                 chrB = chrB[1], sB = min(sB), eB = max(eB), stB = stB[1]), keyby = idx]
stopifnot("entries must be numbered 1..k" = identical(span$idx, seq_len(k)))
message("superset: ", k, " interactions from ", nrow(pool), " DGs")
message("merged arm width A (median / p99 / max): ",
        paste(quantile(span$eA - span$sA + 1L, c(.5, .99, 1)), collapse = " / "),
        " | B: ",
        paste(quantile(span$eB - span$sB + 1L, c(.5, .99, 1)), collapse = " / "))

# ---------------------------------------------------------------------------
# 3. read support per entry
# ---------------------------------------------------------------------------
agg <- pool[, {
  bp <- .SD[, .(v = as.integer(sum(n_reads))), by = protocol]
  .(n_reads_total     = sum(n_reads),
    n_samples         = uniqueN(sample),
    n_protocols       = uniqueN(protocol),
    protocols         = paste(sort(unique(protocol)), collapse = ","),
    reads_by_protocol = paste(sprintf("%s:%d", bp$protocol, bp$v), collapse = ";"),
    n_cell_types      = uniqueN(cell_type),
    cell_types        = paste(sort(unique(cell_type)), collapse = ","))
}, keyby = idx]
stopifnot(identical(agg$idx, seq_len(k)))

# ---------------------------------------------------------------------------
# 3b. site support: share of an entry's reads whose own DG hybrid overlaps the
#     seed's hybrid on both RNAs (>= merge_min_frac of the shorter site, the
#     same rule as the arm merge). Members without a hybrid do not agree; an
#     entry whose seed has no hybrid gets NA.
# ---------------------------------------------------------------------------
site_ov <- function(s1, e1, s2, e2) {
  (pmin(e1, e2) - pmax(s1, s2) + 1L) >= merge_min_frac * (pmin(e1 - s1, e2 - s2) + 1L)
}
ref <- pool[seed][pool$idx, .(snoS, snoE, pcS, pcE)]
pool[, agree := site_ov(snoS, snoE, ref$snoS, ref$snoE) & site_ov(pcS, pcE, ref$pcS, ref$pcE)]
pool[is.na(agree), agree := FALSE]
rm(ref)
sup <- pool[, .(site_support = sum(n_reads[agree]) / sum(n_reads)), keyby = idx]
stopifnot(identical(sup$idx, seq_len(k)))
sup[is.na(pool$snoS[seed]), site_support := NA_real_]

# ---------------------------------------------------------------------------
# 4. annotation from the seed DG; listed snoRNA arm on the left
# ---------------------------------------------------------------------------
sd <- pool[seed]
left_is_A <- sno_partner(sd$gidA, sd$gtB)
stopifnot("seed DG fails the snoRNA-partner rule" =
            all(left_is_A | sno_partner(sd$gidB, sd$gtA)))

slim <- data.table(
  left_name     = fifelse(left_is_A, sd$gnA,   sd$gnB),
  left_id       = fifelse(left_is_A, sd$gidA,  sd$gidB),
  left_type     = fifelse(left_is_A, sd$gtA,   sd$gtB),
  left_chrom    = fifelse(left_is_A, span$chrA, span$chrB),
  left_start    = fifelse(left_is_A, span$sA,   span$sB),
  left_end      = fifelse(left_is_A, span$eA,   span$eB),
  left_strand   = fifelse(left_is_A, span$stA,  span$stB),
  right_name    = fifelse(left_is_A, sd$gnB,   sd$gnA),
  right_id      = fifelse(left_is_A, sd$gidB,  sd$gidA),
  right_type    = fifelse(left_is_A, sd$gtB,   sd$gtA),
  right_chrom   = fifelse(left_is_A, span$chrB, span$chrA),
  right_start   = fifelse(left_is_A, span$sB,   span$sA),
  right_end     = fifelse(left_is_A, span$eB,   span$eA),
  right_strand  = fifelse(left_is_A, span$stB,  span$stA),
  n_reads       = agg$n_reads_total,
  n_samples     = agg$n_samples,
  n_protocols   = agg$n_protocols,
  protocols     = agg$protocols,
  reads_by_protocol = agg$reads_by_protocol,
  n_cell_types  = agg$n_cell_types,
  cell_types    = agg$cell_types,
  left_site_start  = sd$snoS,
  left_site_end    = sd$snoE,
  right_site_start = sd$pcS,
  right_site_end   = sd$pcE,
  n_bp             = sd$n_bp,
  hybrid_E         = sd$hE,
  hybridDP         = sd$hDP,
  site_support     = round(sup$site_support, 3)
)

stopifnot("binding site outside the reported arms" = with(slim, all(is.na(left_site_start) | (
  left_site_start >= left_start & left_site_end <= left_end &
  right_site_start >= right_start & right_site_end <= right_end))))
message("binding sites: ", sum(!is.na(slim$left_site_start)), " of ", nrow(slim),
        " interactions have a hybrid")
message("site width snoRNA (median / p90): ",
        paste(quantile(slim$left_site_end - slim$left_site_start + 1L, c(.5, .9), na.rm = TRUE), collapse = " / "),
        " | partner: ",
        paste(quantile(slim$right_site_end - slim$right_site_start + 1L, c(.5, .9), na.rm = TRUE), collapse = " / "))
message("site_support < 1 in ", sum(slim$site_support < 1, na.rm = TRUE), " interactions (",
        sum(slim$n_samples > 1), " have > 1 sample)")

superset <- GInteractions(
  GRanges(span$chrA, IRanges(span$sA, span$eA), strand = span$stA),
  GRanges(span$chrB, IRanges(span$sB, span$eB), strand = span$stB))
mcols(superset) <- S4Vectors::DataFrame(
  gene_id.A = sd$gidA, gene_name.A = sd$gnA, gene_type.A = sd$gtA,
  gene_id.B = sd$gidB, gene_name.B = sd$gnB, gene_type.B = sd$gtB,
  agg[, !"idx"],
  sno_site_start = sd$snoS, sno_site_end = sd$snoE,
  pc_site_start = sd$pcS, pc_site_end = sd$pcE,
  n_bp = sd$n_bp, hybrid_E = sd$hE, hybridDP = sd$hDP,
  site_support = sup$site_support)

# ---------------------------------------------------------------------------
# 5. write
# ---------------------------------------------------------------------------
setorder(slim, -n_reads)
message("interactions: ", nrow(slim))
message("left arm biotypes:")
print(table(slim$left_type, useNA = "ifany"))
message("right arm biotypes (top 12):")
print(head(sort(table(slim$right_type, useNA = "ifany"), decreasing = TRUE), 12))

fwrite(slim, snakemake@output[["merged"]], sep = "\t")
saveRDS(superset, snakemake@output[["superset_rds"]])

filt <- slim[n_reads >= min_reads]
message("filtered: ", nrow(filt), " of ", nrow(slim), " (n_reads >= ", min_reads, ")")
fwrite(filt, snakemake@output[["filtered"]], sep = "\t")
