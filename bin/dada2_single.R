suppressMessages(suppressWarnings({
    library(dada2)
}))

args <- commandArgs(trailingOnly = TRUE)

# Helper to extract named argument
get_arg <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) > 0) args[idx + 1] else default
}

rget_args_multi <- function(args, flag) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(NULL)
  start <- idx + 1
  # collect until next flag (starts with --) or end of args
  end <- start
  while (end <= length(args) && !startsWith(args[end], "--")) {
    end <- end + 1
  }
  if (end == start) return(NULL)
  args[start:(end - 1)]
}

input_fwd <- rget_args_multi(args, "--input_fwd")
input_rev <- rget_args_multi(args, "--input_rev")
nproc       <- as.integer(get_arg(args, "--nproc",        "1"))
truncQ      <- as.integer(get_arg(args, "--truncQ",       "2"))
truncLen <- as.integer(get_arg(args, "--truncLen",  "400"))
maxEE    <- as.double(get_arg(args,  "--maxEE",     "2"))

getN <- function(x) sum(getUniques(x))
dir.create("filtered", showWarnings = FALSE)

# ── DADA2 for one orientation group (own error model) ─────────────────────────
run_one_orientation <- function(fns, tag) {
  if (is.null(fns) || length(fns) == 0) {
    message("[", tag, "] no input files - skipping")
    return(NULL)
  }
  sids <- sub(paste0("_", tag, "\\.fastq$"), "", basename(fns))
  filt <- file.path("filtered", paste0(sids, "_", tag, "_filt.fastq.gz"))
  names(filt) <- sids

  out <- filterAndTrim(fns, filt, truncLen = truncLen,
                       maxN = 0, maxEE = maxEE, 
                       truncQ = truncQ, rm.phix = TRUE,
                       compress = TRUE, multithread = nproc)
  rownames(out) <- sids

  ok <- file.exists(filt)
  if (!all(ok)) message("[", tag, "] dropping ", sum(!ok), " sample(s) with zero reads: ",
                        paste(sids[!ok], collapse = ", "))
  if (!any(ok)) return(list(seqtab = NULL, out = out, denoised = NULL))
  filt <- filt[ok]

  err <- learnErrors(filt, multithread = nproc, nbases = 1e9, qualityType = "FastqQuality")
  dd <- lapply(filt, function(f) {
    drp <- derepFastq(f, qualityType = "FastqQuality")   # encoding set here
    dada(drp, err = err, multithread = nproc, verbose = FALSE)
  })
  names(dd) <- names(filt)

  list(seqtab = makeSequenceTable(dd), out = out, denoised = sapply(dd, getN))
}

fwd <- run_one_orientation(input_fwd, "fwd")
rev <- run_one_orientation(input_rev, "rev")

# ── Merge fwd + rev tables (rev reads were already flipped by vsearch --orient,
#    so ASVs are in the same orientation; identical ASVs are summed per sample) ─
tabs <- Filter(Negate(is.null), list(fwd$seqtab, rev$seqtab))
if (length(tabs) == 0) stop("No reads survived filtering in either orientation.")
seqtab <- if (length(tabs) == 1) tabs[[1]] else mergeSequenceTables(tables = tabs, repeats = "sum")

# chimeras (on the merged table)
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = nproc, verbose = FALSE)

# saving the ASV table
final_seqtab <- as.data.frame(t(seqtab.nochim))
final_seqtab <- cbind(
  SeqID = rownames(final_seqtab),
  final_seqtab
)
write.table(final_seqtab, file="asv_table.tsv",sep="\t",quote=FALSE,row.names=FALSE) 

# tracking reads through the pipeline (fwd + rev summed, split shown for QC)
all_ids <- union(rownames(fwd$out), rownames(rev$out))
pick <- function(x, ids) {
  if (is.null(x)) return(rep(0, length(ids)))
  v <- x[ids]; v[is.na(v)] <- 0; as.numeric(v)
}
col <- function(o, cn) if (is.null(o$out)) NULL else o$out[, cn]

final_track <- data.frame(
  SampleID  = all_ids,
  input_fwd = pick(col(fwd, "reads.in"), all_ids),
  input_rev = pick(col(rev, "reads.in"), all_ids),
  filtered  = pick(col(fwd, "reads.out"), all_ids) + pick(col(rev, "reads.out"), all_ids),
  denoised  = pick(fwd$denoised, all_ids) + pick(rev$denoised, all_ids),
  nonchim   = pick(rowSums(seqtab.nochim), all_ids),
  stringsAsFactors = FALSE
)

# saving results - track control, taxonomy and abundances
write.table(final_track,file="track_control.tsv",sep="\t",quote=FALSE,row.names=FALSE)

# saving also the FASTA file - for taxonomic assignment purpose
asv_seqs <- colnames(seqtab.nochim)
asv_headers <- paste0(">",colnames(seqtab.nochim))
fasta_lines <- c(rbind(asv_headers, asv_seqs))
writeLines(fasta_lines, "ASV_sequences.fasta")