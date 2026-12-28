merge_and_regenerate_consensus <- function(
    input_fasta_file,
    min_cluster_size        = 6,
    phred_threshold         = 15,
    iupac_min_count         = 3,
    iupac_min_prop          = 0.2,
    max_pairwise_distance   = 0,     # 0 => only identical consensuses merge
    align_suffix            = align_fastq_with_mafft.output_suffix_align,
    iupac_guard             = TRUE,
    iupac_delta_abs         = NULL,  # NULL => use max_pairwise_distance
    iupac_delta_rel         = 0,     # e.g. 0.005 allows 0.5% of ungapped length
    membership = NULL, model_dir = NULL, raw_input = NULL
){
  stopifnot(file.exists(input_fasta_file))
  suppressPackageStartupMessages({
    library(Biostrings); library(ShortRead); library(IRanges); library(stringr)
  })
  
  # --- helpers ---------------------------------------------------------------
  find_aligned_fastq <- function(stem, dir, align_suffix) {
    files <- list.files(dir, pattern = "\\.fastq$", full.names = TRUE)
    base  <- basename(files)
    hits  <- files[startsWith(base, stem) & endsWith(base, paste0(align_suffix, ".fastq"))]
    if (!length(hits)) stop("No aligned FASTQ for stem=", stem,
                            " suffix=", align_suffix, " in ", dir)
    hits[[1]]
  }
  
  # C++ now loaded externally. Compile once with:
  # Rcpp::sourceCpp("hamming_mismatches_aligned_dual.cpp")
  if (!exists("hamming_mismatches_aligned_dual", mode="function", inherits=FALSE) ||
      !"global_edits" %in% names(formals(hamming_mismatches_aligned_dual))) {
    Rcpp::cppFunction("
SEXP hamming_mismatches_aligned_dual(Rcpp::CharacterVector seqs,
                                     bool ambig = false,
                                     bool return_percent = false, bool global_edits = false) {
  int n = seqs.size(); if (n == 0) Rcpp::stop(\"Need >=1 seq\");
  std::vector<std::string> s(n);
  size_t L = Rcpp::as<std::string>(seqs[0]).size();
  for (int i = 0; i < n; ++i) {
    s[i] = Rcpp::as<std::string>(seqs[i]);
    if (!global_edits && s[i].size() != L) Rcpp::stop(\"All sequences equal length.\");
  }
  unsigned mask[256]; std::fill(mask, mask+256, 0u);
  auto setmask=[&](char c,unsigned m){
    mask[(unsigned char)std::toupper((unsigned char)c)]=m;
    mask[(unsigned char)std::tolower((unsigned char)c)]=m;
  };
  setmask('A',1u); setmask('C',2u); setmask('G',4u); setmask('T',8u);
  setmask('R',1u|4u); setmask('Y',2u|8u); setmask('S',2u|4u); setmask('W',1u|8u);
  setmask('K',4u|8u); setmask('M',1u|2u); setmask('B',2u|4u|8u); setmask('D',1u|4u|8u);
  setmask('H',1u|2u|8u); setmask('V',1u|2u|4u); setmask('N',1u|2u|4u|8u);
  auto is_acgt=[](unsigned char u)->bool { return (u=='A'||u=='C'||u=='G'||u=='T'); };

  if (global_edits) {
    // Exact global edit distance from the first sequence to each other sequence.
    // Expand the band until the result is provably exact. N is not a wildcard.
    mask[(unsigned char)'N']=0u;
    const std::string &ref=s[0];const int w=ref.size();
    Rcpp::IntegerVector dst(n-1);
    for (int h=1;h<n;++h) {
      const std::string &v=s[h];const int r=v.size(),width=std::max(r,w);
      int band=std::min(width,std::max(4,std::abs(r-w)));
      std::vector<int> prev(w+1),cur(w+1);
      while (true) {
        const int inf=width+2;
        std::fill(prev.begin(),prev.end(),inf);
        for(int j=0;j<=std::min(w,band);++j)prev[j]=j;
        for(int i=1;i<=r;++i){
          const int lo=std::max(0,i-band),hi=std::min(w,i+band);
          if(lo)cur[lo-1]=inf;else cur[0]=i;
          for(int j=std::max(1,lo);j<=hi;++j) {
            const unsigned char a=v[i-1],b=ref[j-1];
            int sub=(a==b || (mask[a]&mask[b]))?0:1;
            cur[j]=std::min(prev[j-1]+sub,std::min(cur[j-1]+1,prev[j]+1));
          }
          if(hi<w)cur[hi+1]=inf;
          std::swap(prev,cur);
        }
        if(prev[w]<=band || band==width){dst[h-1]=prev[w];break;}
        band=std::min(width,std::max(1,2*band));
      }
    }
    return dst;
  }
  Rcpp::NumericMatrix D(n,n); for (int i=0;i<n;++i) D(i,i)=0.0;
  for (int i=0;i<n-1;++i){
    const std::string &a=s[i];
    for (int j=i+1;j<n;++j){
      const std::string &b=s[j];
      size_t mis=0;
      for (size_t k=0;k<L;++k){
        char ca=a[k], cb=b[k];
        if (ca=='-' && cb=='-') continue;
        if (ca=='-' || cb=='-') { ++mis; continue; }
        unsigned char ua=std::toupper((unsigned char)ca),
                      ub=std::toupper((unsigned char)cb);
        if (ambig) { if ((mask[ua] & mask[ub])==0u) ++mis; }
        else       { if (!(is_acgt(ua)&&is_acgt(ub)&&ua==ub)) ++mis; }
      }
      double val = return_percent ? (L?(100.0*(double)mis/(double)L):NA_REAL) : (double)mis;
      D(i,j)=D(j,i)=val;
    }
  }
  if (n==2) return return_percent?Rcpp::wrap(D(0,1)):Rcpp::wrap((int)D(0,1));
  return D;
}", plugins = "cpp11")
  }
  
  .as_square <- function(Draw, nm) if (is.matrix(Draw)) { dimnames(Draw) <- list(nm,nm); Draw } else {
    matrix(c(0,Draw,Draw,0), 2, 2, dimnames = list(nm,nm))
  }
  
  .iupac_mask <- c(A=1L,C=2L,G=4L,T=8L,R=5L,Y=10L,S=6L,W=9L,K=12L,M=3L,B=14L,D=13L,H=11L,V=7L,N=15L,"-"=0L)
  homopoly_mask_iupac_allow_gaps <- function(s, min_len = 6L) {
    x <- strsplit(toupper(s), "", fixed = TRUE)[[1]]; n <- length(x); m <- rep(FALSE, n)
    i <- 1L
    while (i <= n) {
      ai <- x[i]; if (!(ai %in% c("A","C","G","T"))) { i <- i + 1L; next }
      anchor <- .iupac_mask[ai]; j <- i + 1L; run <- 1L
      while (j <= n) {
        aj <- x[j]; if (aj == "-") { j <- j + 1L; next }
        if (bitwAnd(anchor, .iupac_mask[aj]) == 0L) break
        run <- run + 1L; j <- j + 1L
      }
      if (run >= min_len) m[i:(j-1L)] <- TRUE
      i <- j
    }
    m
  }
  
  trim_and_dist_for_merge <- function(cons_set, hp_min = 6L, di_rep = 4L, tri_rep = 4L) {
    L <- unique(width(cons_set)); stopifnot(length(L)==1L); L <- as.integer(L)
    del <- rep(FALSE, L)
    
    for (s in as.character(cons_set)) del[ homopoly_mask_iupac_allow_gaps(s, hp_min) ] <- TRUE
    
    bases <- c("A","C","G","T")
    di  <- as.vector(outer(bases, bases, paste0))
    tri <- as.vector(outer(outer(bases, bases, paste0), bases, paste0))
    dinu <- vapply(di,  function(m) paste0(rep(m,  di_rep),  collapse=""), "")
    triu <- vapply(tri, function(m) paste0(rep(m, tri_rep), collapse=""), "")
    
    for (s in as.character(cons_set)) {
      ch <- strsplit(s, "", fixed=TRUE)[[1]]
      ac <- ch %in% c("A","C","G","T","a","c","g","t")
      idx <- which(ac); if (!length(idx)) next
      subj <- DNAString(paste0(toupper(ch[idx]), collapse=""))
      for (mot in c(dinu, triu)) {
        hits <- matchPattern(mot, subj); if (!length(hits)) next
        hs <- start(hits); he <- hs + width(hits) - 1L
        for (h in seq_along(hs)) del[idx[hs[h]]:idx[he[h]]] <- TRUE
      }
    }
    
    keep <- !del
    trimmed <- vapply(as.character(cons_set), function(s) {
      ch <- strsplit(s, "", fixed=TRUE)[[1]]
      if (!any(keep)) "" else paste0(ch[keep], collapse="")
    }, "", USE.NAMES = FALSE) |> DNAStringSet() |> `names<-`(names(cons_set))
    
    nm <- names(trimmed)
    Draw <- hamming_mismatches_aligned_dual(as.character(trimmed), ambig=TRUE, return_percent=FALSE)
    list(trimmed = trimmed, D_counts = .as_square(Draw, nm), kept_length = sum(keep), keep = keep)
  }
  
  reliable_merge_distances <- function(cons_set, keep_mask) {
    # A consensus letter can oppose a merge only when its constituent bases
    # meet the existing quality and support requirements in the original reads.
    reliable <- lapply(seq_along(cons_set), function(i) {
      id <- names(cons_set)[i]
      read_ids <- names_core_by_id[[id]]
      idx <- unname(ali_index[read_ids])
      if (anyNA(idx)) stop("Missing aligned qualities for cluster ", id)
      read_sequences <- as.character(reads_in_by_id[[id]])
      read_qualities <- ali_qchar[idx]
      alignment_length <- width(cons_set)[i]
      if (any(nchar(read_sequences) != alignment_length) || any(nchar(read_qualities) != alignment_length)) {
        stop("Sequence and quality lengths differ from consensus for cluster ", id)
      }
      seq_mat <- do.call(rbind, strsplit(read_sequences, "", fixed=TRUE))
      qual_mat <- do.call(rbind, lapply(read_qualities, function(q) utf8ToInt(q) - 33L))
      counts <- vapply(c("A", "C", "G", "T"), function(base) {
        colSums(seq_mat == base & qual_mat >= phred_threshold)
      }, numeric(ncol(seq_mat)))
      counts <- matrix(counts, nrow=ncol(seq_mat), ncol=4L, dimnames=list(NULL, c("A", "C", "G", "T")))
      gap_counts <- colSums(seq_mat == "-")
      calls <- strsplit(as.character(cons_set[i]), "", fixed=TRUE)[[1L]]
      vapply(seq_along(calls), function(column) {
        call <- calls[column]
        if (call == "-") return(gap_counts[column] >= iupac_min_count)
        if (call == "N" || !call %in% names(IUPAC_CODE_MAP)) return(FALSE)
        states <- strsplit(IUPAC_CODE_MAP[[call]], "", fixed=TRUE)[[1L]]
        all(counts[column, states] >= iupac_min_count)
      }, logical(1L))
    })
    nm <- names(cons_set)
    original_sequences <- vapply(as.character(cons_set), function(sequence) {
      paste0(strsplit(sequence, "", fixed=TRUE)[[1L]][keep_mask], collapse="")
    }, character(1L))
    raw_distances <- .as_square(hamming_mismatches_aligned_dual(
      original_sequences, ambig=TRUE, return_percent=FALSE), nm)
    chars <- lapply(as.character(cons_set), function(s) strsplit(s, "", fixed=TRUE)[[1L]])
    Dcounts <- matrix(0, length(chars), length(chars), dimnames=list(nm, nm))
    blocked <- max(nchar(as.character(cons_set)), max_pairwise_distance, 0) + 1
    for (first in seq_len(length(chars) - 1L)) {
      for (second in seq.int(first + 1L, length(chars))) {
        comparable <- keep_mask & reliable[[first]] & reliable[[second]]
        covered <- comparable & chars[[first]] != "-" & chars[[second]] != "-"
        # Reconsider only mismatches that previously exceeded the merge tolerance.
        distance <- if (any(covered) && raw_distances[first, second] > max_pairwise_distance) {
          hamming_mismatches_aligned_dual(c(
            paste0(chars[[first]][comparable], collapse=""),
            paste0(chars[[second]][comparable], collapse="")
          ), ambig=TRUE, return_percent=FALSE)
        } else blocked
        Dcounts[first, second] <- Dcounts[second, first] <- distance
      }
    }
    Dcounts
  }

  process_consensus_for_cluster <- function(cluster_seqs, cluster_qual_char_lists,
                                            min_phred, iupac_min_count, iupac_min_prop) {
    seq_mat  <- do.call(rbind, strsplit(as.character(cluster_seqs), ""))
    qual_mat <- do.call(rbind, lapply(cluster_qual_char_lists, \(q) utf8ToInt(paste(q, collapse="")) - 33))
    L <- ncol(seq_mat); cons <- character(L)
    for (i in seq_len(L)) {
      b <- seq_mat[,i]; q <- qual_mat[,i]
      is_gap <- b=="-"; is_nuc <- b %in% c("A","C","G","T")
      valid <- which((q >= min_phred & is_nuc) | is_gap)
      if (length(valid) < 3) valid <- order(q, decreasing=TRUE)[seq_len(min(3, length(q)))]
      tbl <- table(b[valid]); nuc <- tbl[names(tbl)%in%c("A","C","G","T")]
      gap <- ifelse(is.na(tbl["-"]), 0, tbl["-"]); nuc_n <- sum(nuc, na.rm=TRUE)
      if (gap > nuc_n) { cons[i] <- "-" } else {
        total <- sum(nuc); if (total==0) { cons[i] <- "N"; next }
        keep <- nuc >= iupac_min_count & (nuc/total) >= iupac_min_prop
        bases <- names(nuc)[keep]; if (!length(bases)) bases <- names(nuc)[which.max(nuc)]
        keys <- sapply(IUPAC_CODE_MAP, \(b) paste0(sort(strsplit(b, "")[[1]]), collapse=""))
        lk   <- setNames(names(IUPAC_CODE_MAP)[!duplicated(keys)], keys[!duplicated(keys)])
        cons[i] <- lk[[ paste0(sort(bases), collapse="") ]] %||% paste0(bases, collapse="")
      }
    }
    call <- paste0(cons, collapse="")
    if (!is.null(model_dir))
      call <- rambo_tract_lengths(call, as.character(cluster_seqs), cluster_qual_char_lists, model_dir)
    call
  }
  
  `%||%` <- function(a,b) if (is.null(a)) b else a
  strip_outlier <- function(x) sub("_OUTLIER$", "", x, perl = TRUE)
  .count_iupac <- function(s) stringr::str_count(s, "[RYKMSWBDHVN]")
  
  pairwise_IMD_percent <- function(inlier_seq_char, cap = 200L) {
    n <- length(inlier_seq_char); if (n < 2) return(NA_real_)
    idx <- if (n > cap) sort(sample.int(n, cap)) else seq_len(n)
    ss  <- inlier_seq_char[idx]; L <- unique(nchar(ss)); stopifnot(length(L)==1L)
    D   <- hamming_mismatches_aligned_dual(ss, ambig=FALSE, return_percent=FALSE)
    stats::median((if (is.matrix(D)) D[upper.tri(D)] else as.numeric(D)) / L * 100, na.rm=TRUE)
  }
  
  # --- I/O -------------------------------------------------------------------
  stem <- sub("_final$", "", tools::file_path_sans_ext(basename(input_fasta_file)))
  dir_out <- dirname(input_fasta_file)
  
  # clean old merged outputs
  allf <- list.files(dir_out, full.names = TRUE)
  bn <- basename(allf)
  # stringr-basiertes Escaping ohne gsub; Backslash als ASCII 92
  escape_regex_fixed <- function(s) {
    specials <- c(intToUtf8(92), "[", "]", "{", "}", "(", ")", "+", "*", "^", "$", ".", "|", "?", "-")
    out <- s
    for (ch in specials) {
      out <- stringr::str_replace_all(out, stringr::fixed(ch), paste0(intToUtf8(92), ch))
    }
    out
  }
  rx <- escape_regex_fixed(stem)
  dead <- stringr::str_detect(bn, stringr::regex(paste0("^", rx, "_CL[0-9_]+_merged[.]fasta$"))) |
    stringr::str_detect(bn, stringr::regex(paste0("^", rx, "_final_merged[.]fasta$")))
  if (any(dead)) suppressWarnings(unlink(allf[dead], force = TRUE))
  
  per_cluster_fasta <- list.files(dir_out,
                                  pattern = paste0("^", rx, "_CL[0-9]+[.]fasta$"), full.names = TRUE)
  if (!length(per_cluster_fasta)) stop("No per-cluster FASTA in ", dir_out)
  
  cons_all <- readDNAStringSet(input_fasta_file)
  if (!length(cons_all)) stop("Empty consensus file: ", input_fasta_file)
  
  if (length(cons_all) == 1L) {
    out1 <- file.path(dir_out, paste0(stem, "_final_merged.fasta"))
    writeXStringSet(cons_all, out1)
    nm <- names(cons_all)
    return(list(cluster_names = nm,
                membership_map = list(setNames(nm, nm)),
                initial_consensus_dist_matrix = matrix(0,1,1, dimnames=list(nm,nm))))
  }
  
  if (!is.null(model_dir))
    Rcpp::sourceCpp(file.path(model_dir, "length_call.cpp"), env=environment())
  cn   <- names(cons_all)
  cid  <- stringr::str_extract(cn, "^CL[0-9]+")
  nseq <- as.integer(stringr::str_extract(cn, "(?<=_NSEQ)[0-9]+"))
  keep <- !is.na(cid) & nseq >= min_cluster_size
  if (!any(keep)) stop("No consensus meets min_cluster_size=", min_cluster_size)
  
  cons_tbl <- data.frame(
    consensus_name = cn[keep],
    consensus_seq  = as.character(cons_all)[keep],
    cluster_id     = cid[keep],
    nseq           = nseq[keep],
    stringsAsFactors = FALSE
  )
  
  # map cluster id -> fasta path, pre-read to avoid repeated I/O
  pc_ids <- stringr::str_extract(basename(per_cluster_fasta), "CL[0-9]+")
  mm     <- match(pc_ids, cons_tbl$cluster_id)
  per_cluster_fasta <- per_cluster_fasta[!is.na(mm)]
  pc_ids            <- pc_ids[!is.na(mm)]
  
  # cache reads per cluster
  reads_by_id     <- setNames(vector("list", length(pc_ids)), pc_ids)
  reads_in_by_id  <- setNames(vector("list", length(pc_ids)), pc_ids)
  names_core_by_id<- setNames(vector("list", length(pc_ids)), pc_ids)
  for (i in seq_along(pc_ids)) {
    rd <- readDNAStringSet(per_cluster_fasta[i])
    reads_by_id[[i]] <- rd
    in_mask <- !endsWith(names(rd), "_OUTLIER")
    rd_in   <- rd[in_mask]
    reads_in_by_id[[i]] <- rd_in
    names_core_by_id[[i]] <- sub("_OUTLIER$", "", names(rd_in), perl=TRUE)
  }
  
  id_to_idx <- setNames(seq_along(pc_ids), pc_ids)
  
  aligned_fastq_path <- find_aligned_fastq(stem, dir_out, align_suffix)
  fq <- ShortRead::readFastq(aligned_fastq_path)
  ali_ids   <- as.character(ShortRead::id(fq))
  ali_qchar <- Biostrings::quality(fq) |> Biostrings::quality() |> as.character()
  ali_index <- setNames(seq_along(ali_ids), ali_ids)
  
  # --- merge groups by trimmed-count distances -------------------------------
  cons_set <- DNAStringSet(cons_tbl$consensus_seq) |> `names<-`(cons_tbl$cluster_id)
  td       <- trim_and_dist_for_merge(cons_set, hp_min = 6L, di_rep = 4L, tri_rep = 4L)
  # Read evidence at the same unmasked markers used for primary clustering.
  markers <- attr(membership,"merge_markers")
  new_primary <- isTRUE(attr(membership,"primary_changed"))
  blocked <- matrix(FALSE,length(cons_set),length(cons_set),dimnames=list(names(cons_set),names(cons_set)))
  if (length(markers)) {
    markers <- markers[td$keep[markers]]
  }
  if (length(markers)) {
    k <- match(ali_ids,membership$sequence)
    if (anyNA(k) || anyDuplicated(k)) stop("Merge membership and aligned reads do not agree.")
    lab <- membership$cluster_id[k]; out <- membership$is_outlier[k]
    bases <- c("A","C","G","T"); L <- length(markers)
    dna <- ShortRead::sread(fq)
    xx <- vapply(markers,function(j) as.character(Biostrings::subseq(dna,start=j,width=1L)),
                 character(length(ali_ids)))
    qq <- t(vapply(ali_qchar,function(q) (utf8ToInt(q)-33L)[markers],integer(L)))
    dim(qq) <- if (L==1L) c(length(ali_ids),1L) else dim(qq)
    profiles <- list(); all_counts <- list(); strict <- list()
    for (id in names(cons_set)) {
      group <- lab==as.integer(sub("^CL","",id)); core <- which(group & !out)
      x <- xx[core,,drop=FALSE]; hq <- qq[core,,drop=FALSE]>=15
      ct <- matrix(vapply(bases,function(b) colSums(x==b & hq),numeric(L)),L,4L)
      all_counts[[id]] <- matrix(vapply(bases,function(b) colSums(xx[group,,drop=FALSE]==b),numeric(L)),L,4L)
      m <- max.col(ct,ties.method="first"); hit <- ct[cbind(seq_len(L),m)]; depth <- rowSums(ct)
      observed <- strsplit(as.character(cons_set[id]),"",fixed=TRUE)[[1L]][markers]
      profiles[[id]] <- ifelse(hit>=3 & 3*hit>=2*depth & observed==bases[m],m,NA_integer_)
      strict[[id]] <- hit>=10L & hit==depth
    }
    ids <- names(cons_set)
    for (i in seq_len(length(ids)-1L)) for (j in (i+1L):length(ids)) {
      a <- ids[i]; b <- ids[j]; pa <- profiles[[a]]; pb <- profiles[[b]]
      ok <- which(!is.na(pa) & !is.na(pb) & pa!=pb)
      if (!length(ok)) next
      if (!new_primary) ok <- ok[strict[[a]][ok] & strict[[b]][ok] &
          all_counts[[a]][cbind(ok,pb[ok])]==0L & all_counts[[b]][cbind(ok,pa[ok])]==0L]
      if (length(ok)) blocked[a,b] <- blocked[b,a] <- TRUE
    }
  }

  .build_merge_with_iupac_guard <- function(
    merge_ids, min_cluster_size,
    ali_index, ali_qchar,
    phred_threshold, iupac_min_count, iupac_min_prop,
    iupac_delta_abs, iupac_delta_rel
  ){
    acc_ids <- character(0)
    pooled_reads <- DNAStringSet()
    pooled_in    <- DNAStringSet()
    current_cons <- NULL
    current_iup  <- 0L
    current_ulen <- 0L
    
    for (id in merge_ids) {
      # A single-link chain must not indirectly reunite a protected pair.
      if (protect && length(acc_ids) &&
          any(blocked[unlist(original_members_by_id[acc_ids]), original_members_by_id[[id]],drop=FALSE])) next
      j  <- id_to_idx[[id]]
      rd <- reads_by_id[[j]]
      rd_in <- reads_in_by_id[[j]]
      if (length(rd_in) < min_cluster_size && length(acc_ids) == 0L) next
      
      rd_in_new <- c(pooled_in, rd_in)
      if (length(rd_in_new) < min_cluster_size) next
      
      rn_core <- c(unlist(names_core_by_id[match(acc_ids, pc_ids)]), names_core_by_id[[j]])
      if (!identical(as.character(rn_core), as.character(names(rd_in_new)))) {
        stop("Read and quality memberships differ during consensus merging.")
      }
      idx <- unname(ali_index[rn_core])
      if (anyNA(idx)) next
      
      cons_new <- process_consensus_for_cluster(
        cluster_seqs            = rd_in_new,
        cluster_qual_char_lists = ali_qchar[idx],
        min_phred       = phred_threshold,
        iupac_min_count = iupac_min_count,
        iupac_min_prop  = iupac_min_prop
      )
      n_iup_new <- .count_iupac(cons_new)
      ulen_new  <- nchar(gsub("-", "", cons_new))
      
      abs_limit <- if (is.null(iupac_delta_abs)) as.integer(max(0, max_pairwise_distance)) else as.integer(iupac_delta_abs)
      rel_limit <- as.integer(ceiling(iupac_delta_rel * max(1L, ulen_new)))
      allow_inc <- max(abs_limit, rel_limit)
      
      inc <- n_iup_new - current_iup
      if (length(acc_ids) == 0L) {
        acc_ids      <- c(acc_ids, id)
        pooled_reads <- rd
        pooled_in    <- rd_in
        current_cons <- cons_new
        current_iup  <- n_iup_new
        current_ulen <- ulen_new
      } else if (inc <= allow_inc) {
        acc_ids      <- c(acc_ids, id)
        pooled_reads <- c(pooled_reads, rd)
        pooled_in    <- rd_in_new
        current_cons <- cons_new
        current_iup  <- n_iup_new
        current_ulen <- ulen_new
      } else {
        # reject this candidate
        next
      }
    }
    list(accepted_ids = acc_ids,
         pooled_reads = pooled_reads,
         consensus    = current_cons,
         n_iupac      = current_iup,
         ulen         = current_ulen)
  }
  
  initial <- list(pc=pc_ids, rd=reads_by_id, rin=reads_in_by_id, ids=names_core_by_id)
  # Compare protected merging with the original only if it would actually split a group.
  for (protect in if (!any(blocked) || max_pairwise_distance<0) FALSE else if (new_primary) TRUE else c(FALSE,TRUE)) {
  pc_ids <- initial$pc; reads_by_id <- initial$rd; reads_in_by_id <- initial$rin
  names_core_by_id <- initial$ids; id_to_idx <- setNames(seq_along(pc_ids),pc_ids)
  original_members_by_id <- setNames(as.list(pc_ids), pc_ids)
  Dcounts  <- td$D_counts
  if (protect) Dcounts[blocked] <- pmax(Dcounts[blocked],max_pairwise_distance+1L)
  
  groups <- if (max_pairwise_distance < 0 || length(cons_set) < 2L) {
    setNames(as.list(names(cons_set)), names(cons_set))
  } else {
    hc   <- hclust(as.dist(Dcounts), method = "single")
    lab  <- cutree(hc, h = max_pairwise_distance)
    sp   <- split(names(cons_set), lab)
    lapply(sp, sort) |> `names<-`(vapply(sp, `[[`, character(1), 1))
  }
  

  # First retain the existing merge decisions, including the IUPAC guard.
  # Then allow reliable evidence to reconcile whole accepted output groups.
  for (merge_pass in seq_len(2L)) {
    merged_cons  <- list()
    merged_mems  <- list()
    merged_reads <- list()
    skipped_small <- 0L

    for (step in seq_len(nrow(cons_tbl))) {
    if (!length(groups)) break

    merge_ids <- groups[[1L]]
    seed_id <- names(groups)[[1L]]
    groups <- groups[-1L]

    ord <- order(Dcounts[seed_id, merge_ids], na.last = NA)
    merge_ids <- merge_ids[ord]

    if (protect && !iupac_guard) {
      # The optional IUPAC guard is independent of protection of a supported split.
      allowed <- character()
      for (id in merge_ids) if (!length(allowed) ||
          !any(blocked[unlist(original_members_by_id[allowed]),original_members_by_id[[id]],drop=FALSE]))
        allowed <- c(allowed,id)
    } else allowed <- merge_ids
    built <- if (!iupac_guard) {
      member_idx  <- unname(id_to_idx[allowed])
      pooled_reads<- do.call(c, reads_by_id[member_idx])
      list(
        accepted_ids = allowed,
        pooled_reads = pooled_reads,
        consensus    = NULL,
        n_iupac      = NA_integer_,
        ulen         = NA_integer_
      )
    } else {
      .build_merge_with_iupac_guard(
        merge_ids           = merge_ids,
        min_cluster_size    = min_cluster_size,
        ali_index           = ali_index,
        ali_qchar           = ali_qchar,
        phred_threshold     = phred_threshold,
        iupac_min_count     = iupac_min_count,
        iupac_min_prop      = iupac_min_prop,
        iupac_delta_abs     = iupac_delta_abs,
        iupac_delta_rel     = iupac_delta_rel
      )
    }

    if (!length(built$accepted_ids)) {
      skipped_small <- skipped_small + 1L
      next
    }

    # compute consensus if not already available
    pooled_reads <- built$pooled_reads
    in_mask <- !endsWith(names(pooled_reads), "_OUTLIER")
    pooled_in <- pooled_reads[in_mask]
    rn_core <- sub("_OUTLIER$", "", names(pooled_in), perl=TRUE)
    idx <- unname(ali_index[rn_core])

    merged_seq <- if (is.null(built$consensus)) {
      process_consensus_for_cluster(
        cluster_seqs            = pooled_in,
        cluster_qual_char_lists = ali_qchar[idx],
        min_phred       = phred_threshold,
        iupac_min_count = iupac_min_count,
        iupac_min_prop  = iupac_min_prop
      )
    } else built$consensus

    in_chr <- as.character(pooled_in)
    Lr <- unique(nchar(in_chr))
    if (length(Lr) != 1L) {
      stop("Inlier reads must share the same alignment length.")
    }

    imd <- pairwise_IMD_percent(in_chr, cap = 200L)

    d_to_cons <- vapply(
      seq_along(in_chr),
      function(i)
        hamming_mismatches_aligned_dual(
          c(in_chr[i], merged_seq),
          ambig = TRUE,
          return_percent = FALSE
        ),
      numeric(1)
    )

    mdc <- stats::median(100 * d_to_cons / Lr, na.rm = TRUE)
    n_iup <- stringr::str_count(merged_seq, "[RYKMSWBDHVN]")
    ulen  <- nchar(gsub("-", "", merged_seq))
    nin   <- length(in_chr)

    core <- paste0(
      "CL",
      paste0(
        sub("^CL", "", sort(built$accepted_ids)),
        collapse = "_"
      )
    )

    label <- paste0(
      core,
      "_IMD", formatC(imd, digits=2, format="f"),
      "_MDC", formatC(mdc, digits=2, format="f"),
      "_NIUPAC", n_iup,
      "_NSEQ", nin,
      "_LEN", ulen
    )


    merged_cons[[label]] <- merged_seq
    merged_mems[[label]] <- unlist(original_members_by_id[built$accepted_ids], use.names=FALSE)
    merged_reads[[label]] <- pooled_reads

    merge_ids <- setdiff(merge_ids, built$accepted_ids)
    groups <- c(
      groups,
      setNames(as.list(merge_ids), merge_ids)
    )
  }

    if (length(groups)) stop("Not all merge groups were processed.")
    if (merge_pass == 2L || max_pairwise_distance < 0 || length(merged_cons) < 2L) break

    # Accepted groups are indivisible, so new joins cannot undo an old decision.
    unit_ids <- sub("_IMD.*$", "", names(merged_cons))
    original_members_by_id <- setNames(merged_mems, unit_ids)
    reads_by_id <- setNames(merged_reads, unit_ids)
    reads_in_by_id <- lapply(reads_by_id, function(rd) rd[!endsWith(names(rd), "_OUTLIER")])
    names_core_by_id <- lapply(reads_in_by_id, function(rd) names(rd))
    pc_ids <- unit_ids
    id_to_idx <- setNames(seq_along(unit_ids), unit_ids)
    unit_cons <- DNAStringSet(unlist(merged_cons, use.names=FALSE))
    names(unit_cons) <- unit_ids
    unit_dist <- reliable_merge_distances(unit_cons, td$keep)
    if (protect) for (a in seq_len(length(unit_ids)-1L)) for (b in (a+1L):length(unit_ids)) {
      if (any(blocked[original_members_by_id[[a]],original_members_by_id[[b]],drop=FALSE]))
        unit_dist[a,b] <- unit_dist[b,a] <- max(unit_dist[a,b],max_pairwise_distance+1L)
    }
    unit_tree <- hclust(as.dist(unit_dist), method="complete")
    unit_labels <- cutree(unit_tree, h=max_pairwise_distance)
    if (length(unique(unit_labels)) == length(unit_ids)) break
    groups <- lapply(split(unit_ids, unit_labels), sort)
    names(groups) <- vapply(groups, `[[`, character(1), 1L)

    Dcounts <- unit_dist
  }

  if (!protect && any(blocked) && max_pairwise_distance>=0) {
    affected <- any(vapply(merged_mems,function(g) any(blocked[g,g,drop=FALSE]),logical(1)))
    if (!affected) break
    previous <- list(cons=merged_cons, mems=merged_mems, reads=merged_reads, skipped=skipped_small)
  } else if (protect && !new_primary) {
    # An existing split is retained only if no input read requires more edits.
    # Reads in emitted groups use their own group; other reads can use any group.
    if (is.null(raw_input)) {
      raw_reads <- ShortRead::sread(fq); raw_ids <- ali_ids
    } else {
      if (!file.exists(raw_input)) stop("Cannot check the merge against input reads: ",raw_input)
      original <- if (grepl("[.]fa(sta)?$",raw_input,ignore.case=TRUE))
        ShortRead::readFasta(raw_input) else ShortRead::readFastq(raw_input)
      raw_reads <- ShortRead::sread(original); raw_ids <- as.character(ShortRead::id(original))
    }
    raw_reads <- toupper(gsub("-","",as.character(raw_reads),fixed=TRUE))
    raw_lab <- membership$cluster_id[match(raw_ids,membership$sequence)]
    scores <- vector("list",2L)
    for (arm in 1:2) {
      mems <- if (arm==1L) previous$mems else merged_mems
      calls <- if (arm==1L) previous$cons else merged_cons
      mapping <- setNames(rep(seq_along(mems),lengths(mems)),unlist(mems,use.names=FALSE))
      owner <- unname(mapping[paste0("CL",raw_lab)])
      best <- rep(Inf,length(raw_reads))
      for (g in seq_along(calls)) {
        ix <- which(is.na(owner) | owner==g)
        if (!length(ix)) next
        target <- gsub("-","",calls[[g]],fixed=TRUE)
        d <- hamming_mismatches_aligned_dual(c(target,raw_reads[ix]),global_edits=TRUE)
        best[ix] <- pmin(best[ix],d)
      }
      scores[[arm]] <- best
    }
    if (any(scores[[2L]]>scores[[1L]])) {
      merged_cons <- previous$cons; merged_mems <- previous$mems
      merged_reads <- previous$reads; skipped_small <- previous$skipped
    }
  }
  } # protected / original merge

  # Write only the groups from the selected merge, keeping FASTA and read memberships in sync.
  for (nm in names(merged_reads)) {
    core <- sub("_IMD.*$","",nm)
    Biostrings::writeXStringSet(merged_reads[[nm]], file.path(dir_out,paste0(stem,"_",core,"_merged.fasta")))
  }

  out_fasta <- if (length(merged_cons)) {
    DNAStringSet(unlist(merged_cons, use.names = FALSE)) |> `names<-`(names(merged_cons))
  } else {
    DNAStringSet(cons_tbl$consensus_seq) |> `names<-`(cons_tbl$cluster_id)
  }
  
  final_path <- file.path(dir_out, paste0(stem, "_final_merged.fasta"))
  if (file.exists(final_path)) suppressWarnings(unlink(final_path, force = TRUE))
  writeXStringSet(out_fasta, final_path)
  
  message("Sample ", stem, ": ",
          nrow(cons_tbl), " input clusters, ",
          length(merged_cons), " merged groups written, ",
          skipped_small, " skipped for size.")
  
  list(
    cluster_names = names(merged_cons),
    membership_map = merged_mems,
    initial_consensus_dist_matrix = td$D_counts
  )
}


collect_final_merged_consensus <- function(
    input_dir      = ".",
    suffix_pattern = "_final_merged\\.fasta$",
    input_suffix   = NULL, model_dirs = NULL
) {
  if (is.null(input_suffix)) {
    if (!exists("input_suffix", envir = .GlobalEnv, inherits = TRUE)) {
      stop("input_suffix must be provided or exist in the global environment")
    }
    input_suffix <- get("input_suffix", envir = .GlobalEnv, inherits = TRUE)
  }
  
  recover_high_noise_consensus(input_dir, model_dirs=model_dirs)

  fasta_files <- list.files(input_dir, pattern = suffix_pattern, full.names = TRUE)
  
  if (length(fasta_files) == 0) {
    stop("No *_final_merged.fasta files found in: ", input_dir)
  }
  
  all_metadata <- lapply(fasta_files, function(f) {
    seqs <- Biostrings::readDNAStringSet(f)
    if (length(seqs) == 0) return(NULL)
    
    file_base <- basename(f)
    
    sample_name <- sub(paste0("_", input_suffix, ".*"), "", file_base)
    
    if (identical(sample_name, file_base)) {
      warning("Could not extract sample name from file: ", file_base)
      return(NULL)
    }
    
    data.frame(
      sample     = sample_name,
      cluster_id = stringr::str_extract(names(seqs), "^CL\\d+(?:_\\d+)*"),
      IMD        = as.numeric(stringr::str_extract(names(seqs), "(?<=_IMD)[0-9.]+")),
      MDC        = as.numeric(stringr::str_extract(names(seqs), "(?<=_MDC)[0-9.]+")),
      NIUPAC     = as.integer(stringr::str_extract(names(seqs), "(?<=_NIUPAC)\\d+")),
      NSEQ       = as.integer(stringr::str_extract(names(seqs), "(?<=_NSEQ)\\d+")),
      LEN        = as.integer(stringr::str_extract(names(seqs), "(?<=_LEN)\\d+")),
      stringsAsFactors = FALSE
    )
  })
  
  all_metadata_df <- dplyr::bind_rows(all_metadata)
  return(all_metadata_df)
}



# All numerical settings and implementation details of the residual correction
# are local to this helper. No configuration variable is reassigned.
recover_high_noise_consensus <- function(input_dir, threshold=0.75, model_dirs=NULL) {
  stopifnot(length(threshold)==1L, is.finite(threshold), threshold>=0, threshold<1)
  membership_path <- file.path(input_dir,'results_cluster.rds')
  if (!file.exists(membership_path)) return(invisible(FALSE))
  results <- readRDS(membership_path)
  eligible <- vapply(results,function(member) {
    if (!is.data.frame(member) || !nrow(member) ||
        !all(c('sequence','cluster_id','is_outlier') %in% names(member))) return(FALSE)
    flag <- toupper(as.character(member$is_outlier))
    if (anyNA(member$cluster_id) || anyNA(flag) || !all(flag %in% c('0','1','TRUE','FALSE'))) return(FALSE)
    mean(member$cluster_id==0L | flag %in% c('1','TRUE')) > threshold
  },logical(1))
  if (!any(eligible)) return(invisible(FALSE))
  masked_suffix <- get0('filter_homopolymer_alignment.output_suffix',inherits=TRUE,ifnotfound='_nohomo')
  work_dir <- tempfile('rambo_residual_')
  dir.create(work_dir)
  undo <- list()
  committed <- FALSE
  original_membership <- file.path(work_dir,'original_membership.rds')
  had_seed <- exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
  if (had_seed) original_seed <- get('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
  on.exit({
    if (!committed) {
      for (restore in rev(undo)) restore()
      if (file.exists(original_membership) &&
          !file.copy(original_membership,membership_path,overwrite=TRUE))
        warning('Could not restore original clustering file.',call.=FALSE)
    }
    unlink(work_dir,recursive=TRUE)
    if (had_seed) assign('.Random.seed',original_seed,envir=.GlobalEnv) else
      if (exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)) rm('.Random.seed',envir=.GlobalEnv)
  },add=TRUE)

  high_noise_settings <- function(threshold = 0.75) {
    stopifnot(length(threshold) == 1L, is.finite(threshold), threshold >= 0, threshold < 1)
    list(threshold = threshold, profile_phred = 20L, core_phred = 15L,
         minimum_base_support = 5L, minimum_cluster_reads = 6L,
         modal_fraction = 0.75, backbone_acgt_fraction = 0.90,
         stable_backbone_fraction = 0.95, read_backbone_coverage = 0.90,
         substitution_fit_tail = 0.01, length_mad_multiplier = 3,
         minimum_residual_fraction = 0.50, minimum_half_reads = 6L,
         maximum_iupac = 10L)
  }

  high_noise_members <- function(member) {
    stopifnot(is.data.frame(member),
              all(c('sequence', 'cluster_id', 'is_outlier') %in% names(member)),
              !anyDuplicated(member$sequence), !anyNA(member$sequence),
              !anyNA(member$cluster_id), all(member$cluster_id >= 0),
              all(member$cluster_id == as.integer(member$cluster_id)))
    flag <- toupper(as.character(member$is_outlier))
    stopifnot(!anyNA(flag), all(flag %in% c('0', '1', 'TRUE', 'FALSE')))
    member$is_outlier <- as.integer(flag %in% c('1', 'TRUE'))
    member
  }

  high_noise_folds <- function(ids) {
    if (!requireNamespace('digest', quietly = TRUE)) stop('R package digest is required.')
    vapply(ids, function(id) {
      hash <- digest::digest(enc2utf8(id), algo = 'sha256', serialize = FALSE)
      as.integer(strtoi(substr(hash, 8L, 8L), 16L) %% 2L)
    }, integer(1), USE.NAMES = FALSE)
  }

  high_noise_zero_compatible <- function(a, b) {
    a <- strsplit(toupper(gsub('-', '', a, fixed = TRUE)), '', fixed = TRUE)[[1L]]
    b <- strsplit(toupper(gsub('-', '', b, fixed = TRUE)), '', fixed = TRUE)[[1L]]
    if (!length(a) || length(a) != length(b)) return(FALSE)
    mask <- c(A=1L,C=2L,G=4L,T=8L,R=5L,Y=10L,S=6L,W=9L,K=12L,M=3L,
              B=14L,D=13L,H=11L,V=7L,N=0L)
    x <- unname(mask[a]); y <- unname(mask[b])
    if (anyNA(x) || anyNA(y)) return(FALSE)
    all(bitwAnd(x, y) != 0L)
  }

  high_noise_select <- function(masked_fq, full_fq, membership, threshold = 0.75,
                                minor_table = NULL) {
    cfg <- high_noise_settings(threshold)
    member <- high_noise_members(membership)
    ids <- as.character(ShortRead::id(masked_fq))
    full_ids <- as.character(ShortRead::id(full_fq))
    stopifnot(length(ids) > 0L, !anyDuplicated(ids), !anyDuplicated(full_ids),
              setequal(ids, member$sequence), setequal(ids, full_ids))
    member <- member[match(ids, member$sequence), , drop = FALSE]
    full_fq <- full_fq[match(ids, full_ids)]
    labs <- as.integer(member$cluster_id)
    outlier <- member$is_outlier != 0L
    residual <- labs == 0L | outlier
    n_noise <- sum(residual)
    result <- list(settings = cfg, input_reads = length(ids), noise_before = n_noise,
                   noise_fraction_before = n_noise / length(ids),
                   warning = n_noise / length(ids) > threshold,
                   selection_accepted = FALSE, selected_ids = character(),
                   selected_reads = 0L, minPts_changed = FALSE,
                   reason = 'Noise warning threshold not exceeded')
    if (!result$warning) return(result)
    seq <- do.call(rbind, strsplit(toupper(as.character(ShortRead::sread(masked_fq))), '', fixed=TRUE))
    q <- do.call(rbind, lapply(as.character(Biostrings::quality(Biostrings::quality(masked_fq))), utf8ToInt)) - 33L
    stopifnot(is.matrix(seq), identical(dim(seq), dim(q)), !anyNA(q), all(q >= 0))
    bases <- c('A','C','G','T')
    valid <- matrix(seq %in% bases, nrow = nrow(seq))
    high_q <- valid & q >= cfg$profile_phred
    result$observed_nongap_quality_scores <- sort(unique(as.vector(q[seq != '-'])))
    if (is.null(minor_table)) minor_table <- detect_rare_minor_dual(masked_fq)$minor_table
    pos <- if (nrow(minor_table)) sort(unique(as.integer(minor_table$pos))) else integer()
    stopifnot(!anyNA(pos), all(pos >= 1L & pos <= ncol(seq)))
    result$native_informative_positions <- length(pos)
    folds <- high_noise_folds(ids)
    halves <- lapply(0:1, function(h) residual & folds == h)
    result$residual_half_sizes <- vapply(halves, sum, integer(1))
    result$fold_by_read <- stats::setNames(folds, ids)
    if (min(result$residual_half_sizes) < cfg$minimum_half_reads) {
      result$reason <- 'Insufficient residual-half depth'
      return(result)
    }
    profile <- function(keep, phred = cfg$profile_phred) {
      count <- t(vapply(bases, function(b) colSums(
        seq[keep, , drop=FALSE] == b & q[keep, , drop=FALSE] >= phred), numeric(ncol(seq))))
      depth <- colSums(count)
      mode <- max.col(t(count), ties.method = 'first')
      support <- count[cbind(mode, seq_len(ncol(count)))]
      list(counts=count, depth=depth, base=bases[mode], confident=
        depth >= cfg$minimum_base_support & support >= cfg$minimum_base_support &
        support >= cfg$modal_fraction * pmax(depth, 1))
    }
    profiles <- lapply(halves, profile)
    backbone <- colMeans(valid[residual, , drop=FALSE]) >= cfg$backbone_acgt_fraction
    stable <- profiles[[1L]]$confident & profiles[[2L]]$confident
    compare <- backbone
    compare[pos] <- TRUE
    conflicts <- which(stable & profiles[[1L]]$base != profiles[[2L]]$base & compare)
    shared <- backbone & stable
    result$backbone_columns <- sum(backbone)
    result$mutually_confident_backbone_columns <- sum(shared)
    result$stable_backbone_fraction <- sum(shared) / max(1L, sum(backbone))
    result$conflicting_half_positions_1based <- conflicts
    if (length(conflicts) || result$stable_backbone_fraction < cfg$stable_backbone_fraction) {
      result$reason <- 'Residual half-consensuses are conflicting or insufficiently callable'
      return(result)
    }
    residual_mode <- profiles[[1L]]$base
    diagnostic <- integer()
    core_contrasts <- list()
    core_sizes <- table(labs[labs > 0L & !outlier])
    cores <- as.integer(names(core_sizes)[core_sizes >= cfg$minimum_cluster_reads])
    for (cl in sort(cores)) {
      cp <- profile(labs == cl & !outlier, cfg$core_phred)
      supported <- cp$counts >= 3L & sweep(cp$counts, 2L, .25 * pmax(cp$depth,1), '>=')
      for (j in which(colSums(supported) == 0L & cp$depth > 0L)) {
        supported[which.max(cp$counts[,j]), j] <- TRUE
      }
      found <- pos[vapply(pos, function(j) stable[j] && cp$depth[j] > 0L &&
        any(supported[,j] & bases != residual_mode[j]), logical(1))]
      diagnostic <- union(diagnostic, found)
      core_contrasts[[as.character(cl)]] <- found
    }
    repeated <- list()
    for (j in pos[stable[pos]]) for (b in seq_along(bases)) {
      if (bases[b] != residual_mode[j] && all(vapply(profiles, function(p)
          p$counts[b,j] >= cfg$minimum_base_support, logical(1)))) {
        diagnostic <- union(diagnostic, j)
        repeated[[length(repeated)+1L]] <- list(position_1based=j, base=bases[b],
          half_counts=vapply(profiles, function(p) p$counts[b,j], numeric(1)))
      }
    }
    diagnostic <- sort(diagnostic)
    result$core_contrasts_1based <- core_contrasts
    result$repeated_residual_alternatives <- repeated
    result$diagnostic_positions_1based <- diagnostic
    result$diagnostic_profile <- paste0(residual_mode[diagnostic], collapse='')
    lengths <- nchar(gsub('-', '', as.character(ShortRead::sread(full_fq)), fixed=TRUE))
    selected <- integer()
    evidence <- list()
    for (h in 0:1) {
      train <- halves[[2L-h]]
      centre <- stats::median(lengths[train])
      raw_mad <- stats::median(abs(lengths[train] - centre))
      radius <- cfg$length_mad_multiplier * max(1, 1.4826 * raw_mad)
      for (i in which(halves[[h+1L]])) {
        observed <- valid[i,] & shared
        mismatches <- sum(seq[i,observed] != profiles[[2L-h]]$base[observed])
        expected <- sum(10^(-q[i,observed] / 10))
        tail <- stats::ppois(mismatches-1, expected, lower.tail=FALSE)
        covered <- sum(observed) / max(1L, sum(shared))
        sequence_fit <- covered >= cfg$read_backbone_coverage && tail >= cfg$substitution_fit_tail
        length_fit <- abs(lengths[i]-centre) <= radius
        joint_fit <- all(high_q[i,diagnostic] & seq[i,diagnostic] == residual_mode[diagnostic])
        accepted <- sequence_fit && length_fit && joint_fit
        evidence[[length(evidence)+1L]] <- data.frame(sequence=ids[i], fold=h,
          substitutions=mismatches, expected_substitutions_from_Phred=expected,
          gross_fit_tail=tail, backbone_coverage=covered, ungapped_length=lengths[i],
          training_length_center=centre, training_length_radius=radius,
          length_fit=length_fit, joint_profile_fit=joint_fit, selected=accepted)
        if (accepted) selected <- c(selected, i)
      }
    }
    result$read_evidence <- do.call(rbind, evidence)
    half_support <- vapply(0:1, function(h) sum(folds[selected] == h), integer(1))
    result$joint_candidate_count <- length(selected)
    result$joint_candidate_half_support <- half_support
    if (length(selected) < cfg$minimum_residual_fraction*n_noise || min(half_support) < cfg$minimum_half_reads) {
      result$reason <- 'No majority residual profile passes joint, opposite-half and length checks'
      return(result)
    }
    result$selection_accepted <- TRUE
    result$selected_ids <- ids[selected]
    result$selected_reads <- length(selected)
    result$selected_half_ids <- lapply(0:1, function(h) ids[selected[folds[selected] == h]])
    result$new_label <- max(labs) + 1L
    result$reason <- 'Dominant residual profile passes the fixed selection checks'
    result
  }

  high_noise_native_groups <- function(full_fastq_path, selection, work_dir) {
    stopifnot(selection$selection_accepted)
    dir.create(work_dir, recursive=TRUE, showWarnings=FALSE)
    groups <- c(list(candidate=selection$selected_ids),
                stats::setNames(selection$selected_half_ids, c('half0','half1')))
    outputs <- list()
    for (name in names(groups)) {
      dest <- file.path(work_dir, name)
      dir.create(dest, recursive=TRUE, showWarnings=FALSE)
      stopifnot(file.copy(full_fastq_path, file.path(dest, 'residual_aligned.fastq'), overwrite=TRUE))
      member <- data.frame(sequence=groups[[name]], cluster_id=1L, is_outlier=0L)
      set.seed(1L)
      generate_consensus_with_export(list(residual_aligned=member), fastq_dir=dest,
        min_cluster_size=6L, phred_threshold=15L, iupac_min_count=3L,
        iupac_min_prop=.25, output_suffix='_final', seed=1L)
      set.seed(1L)
      merge_and_regenerate_consensus(file.path(dest, 'residual_aligned_final.fasta'),
        min_cluster_size=6L, phred_threshold=15L, iupac_min_count=3L,
        iupac_min_prop=.25, max_pairwise_distance=0L, align_suffix='_aligned')
      outputs[[name]] <- Biostrings::readDNAStringSet(file.path(dest, 'residual_aligned_final_merged.fasta'))
    }
    one_each <- all(lengths(outputs) == 1L)
    seqs <- if (one_each) vapply(outputs, function(s) gsub('-', '', as.character(s), fixed=TRUE), '') else character()
    no_n <- one_each && !any(grepl('N', seqs, fixed=TRUE))
    ambiguity_ok <- one_each && all(nchar(gsub('[ACGT]', '', seqs)) <= 10L)
    compatible <- one_each && all(vapply(list(c(1,2),c(1,3),c(2,3)), function(i)
      high_noise_zero_compatible(seqs[i[1]], seqs[i[2]]), logical(1)))
    list(accepted=one_each && no_n && ambiguity_ok && compatible, outputs=outputs,
         checks=list(one_output_per_group=one_each, no_N=no_n, at_most_10_IUPAC=ambiguity_ok,
                     zero_compatible_distance=compatible, lengths=nchar(seqs),
                     literal_identical=one_each && length(unique(seqs)) == 1L))
  }

  high_noise_cluster_ids <- function(header) {
    token <- sub('_(IAD|IMD).*$', '', header)
    if (!grepl('^CL[0-9]+(_[0-9]+)*$', token)) stop('Unrecognized native consensus header: ', header)
    as.integer(strsplit(sub('^CL', '', token), '_', fixed=TRUE)[[1L]])
  }

  high_noise_supported_header <- function(sequence, fq, cluster_ids) {
    stopifnot(length(fq) >= 6L)
    s <- as.character(ShortRead::sread(fq))
    stopifnot(length(unique(nchar(c(s, sequence)))) == 1L)
    set.seed(1L)
    sub_ids <- if (length(s) > 200L) sort(sample.int(length(s), 200L)) else seq_along(s)
    pairs <- utils::combn(sub_ids, 2L)
    # Same aligned-column divergence definitions as the native post-merge headers.
    # The native C++ scorer has function-local scope, so it cannot be called here.
    chars <- lapply(toupper(s), function(x) strsplit(x, '', fixed=TRUE)[[1L]])
    cons <- strsplit(toupper(sequence), '', fixed=TRUE)[[1L]]
    mask <- c(A=1L,C=2L,G=4L,T=8L,R=5L,Y=10L,S=6L,W=9L,K=12L,M=3L,
              B=14L,D=13L,H=11L,V=7L,N=15L,'-'=0L)
    distance <- function(a,b,ambig=FALSE) {
      gaps <- a=='-' | b=='-'
      mismatch <- if (ambig) bitwAnd(unname(mask[a]),unname(mask[b])) == 0L else
        !(a==b & a %in% c('A','C','G','T'))
      mismatch[gaps] <- a[gaps] != b[gaps]
      100 * sum(mismatch) / length(a)
    }
    pair_distance <- vapply(seq_len(ncol(pairs)), function(i)
      distance(chars[[pairs[1L,i]]], chars[[pairs[2L,i]]]), numeric(1))
    distances <- vapply(chars, function(x) distance(x,cons,TRUE), numeric(1))
    paste0('CL', paste(sort(unique(cluster_ids)), collapse='_'),
           '_IMD', formatC(stats::median(pair_distance),digits=2,format='f'),
           '_MDC', formatC(stats::median(distances),digits=2,format='f'),
           '_NIUPAC', nchar(gsub('[ACGT-]', '', sequence)), '_NSEQ', length(fq),
           '_LEN', nchar(gsub('-', '', sequence, fixed=TRUE)))
  }


  apply_one <- function(sample_name, original, case_dir) {
    member <- high_noise_members(original)
    noise <- member$cluster_id == 0L | member$is_outlier != 0L
    final_path <- file.path(input_dir, paste0(sample_name, '_final_merged.fasta'))
    if (!file.exists(final_path)) stop('Missing native baseline output: ', final_path)
    full_path <- file.path(input_dir, paste0(sample_name, '.fastq'))
    masked_path <- file.path(input_dir, paste0(sample_name, masked_suffix, '.fastq'))
    full <- ShortRead::readFastq(full_path)
    masked <- ShortRead::readFastq(masked_path)
    selection <- high_noise_select(masked, full, member, threshold)
    if (!selection$selection_accepted) return(NULL)
    native <- suppressMessages(high_noise_native_groups(full_path, selection, file.path(case_dir, 'native')))
    if (!native$accepted) return(NULL)
    baseline <- if (file.info(final_path)$size > 0)
      Biostrings::readDNAStringSet(final_path) else Biostrings::DNAStringSet()
    candidate <- native$outputs$candidate
    # The original split-half test decides membership; only the accepted ONT consensus is length-called.
    model_dir <- model_dirs[[sample_name]]
    if (!is.null(model_dir)) {
      Rcpp::sourceCpp(file.path(model_dir, "length_call.cpp"), env=environment())
      ix <- match(selection$selected_ids,as.character(ShortRead::id(full)))
      stopifnot(!anyNA(ix))
      rd <- full[ix]
      q <- as.character(Biostrings::quality(Biostrings::quality(rd)))
      candidate <- Biostrings::DNAStringSet(rambo_tract_lengths(as.character(candidate),
        as.character(ShortRead::sread(rd)),q,model_dir)) |> `names<-`(names(candidate))
    }
    sequences <- gsub('-', '', as.character(baseline), fixed=TRUE)
    candidate_sequence <- gsub('-', '', as.character(candidate), fixed=TRUE)
    unique_sequences <- unique(sequences)
    groups <- lapply(unique_sequences, function(s) which(sequences == s))
    out <- lapply(groups, function(ix) list(sequence=as.character(baseline[ix[1L]]),
      header=names(baseline)[ix[1L]], clusters=sort(unique(unlist(lapply(names(baseline)[ix],
        high_noise_cluster_ids)))), changed=length(ix)>1L))
    target <- match(candidate_sequence, unique_sequences)
    if (is.na(target)) {
      target <- length(out)+1L
      out[[target]] <- list(sequence=as.character(candidate), header=names(candidate),
                           clusters=integer(), changed=TRUE)
    }
    out[[target]]$clusters <- sort(unique(c(out[[target]]$clusters, selection$new_label)))
    out[[target]]$changed <- TRUE
    updated <- original
    rescued_rows <- match(selection$selected_ids, updated$sequence)
    stopifnot(!anyNA(rescued_rows), all(noise[rescued_rows]))
    updated$cluster_id[rescued_rows] <- selection$new_label
    updated$is_outlier[rescued_rows] <- if (is.logical(original$is_outlier)) FALSE else
      if (is.character(original$is_outlier)) '0' else 0L
    stopifnot(identical(updated[!noise,,drop=FALSE], original[!noise,,drop=FALSE]))
    full_ids <- as.character(ShortRead::id(full))
    normalized <- high_noise_members(updated)
    stage <- file.path(case_dir, 'staged')
    before <- file.path(case_dir, 'before')
    dir.create(stage); dir.create(before)
    mapped <- rep(FALSE, nrow(normalized))
    output_counts <- integer(length(out))
    for (i in seq_along(out)) {
      keep <- normalized$cluster_id %in% out[[i]]$clusters & normalized$is_outlier == 0L
      stopifnot(!any(mapped & keep))
      mapped <- mapped | keep
      fi <- match(normalized$sequence[keep], full_ids)
      stopifnot(!anyNA(fi), length(fi)>=6L)
      group_fq <- full[fi]
      output_counts[i] <- length(fi)
      if (out[[i]]$changed) out[[i]]$header <- high_noise_supported_header(
        out[[i]]$sequence, group_fq, out[[i]]$clusters)
      core <- sub('_(IAD|IMD).*$', '', out[[i]]$header)
      seq_out <- ShortRead::sread(group_fq)
      names(seq_out) <- as.character(ShortRead::id(group_fq))
      Biostrings::writeXStringSet(seq_out, file.path(stage,paste0(sample_name,'_',core,'_merged.fasta')))
    }
    final <- Biostrings::DNAStringSet(vapply(out, `[[`, '', 'sequence'))
    names(final) <- vapply(out, `[[`, '', 'header')
    stopifnot(all(sequences %in% gsub('-', '', as.character(final), fixed=TRUE)))
    encoded_counts <- as.integer(sub('.*_NSEQ([0-9]+).*', '\\1', names(final)))
    stopifnot(identical(encoded_counts, output_counts), all(mapped[rescued_rows]))
    new_noise <- normalized$cluster_id == 0L | normalized$is_outlier != 0L
    stopifnot(sum(new_noise) + sum(!new_noise & !mapped) + sum(output_counts) == nrow(normalized))
    Biostrings::writeXStringSet(final, file.path(stage,basename(final_path)))
    old_files <- list.files(input_dir,full.names=TRUE)
    old_files <- old_files[startsWith(basename(old_files),paste0(sample_name,'_CL')) &
                           grepl('_merged\\.fasta$',basename(old_files))]
    old_files <- unique(c(old_files,final_path))
    for (f in old_files) if (!file.copy(f,file.path(before,basename(f)),overwrite=FALSE))
      stop('Could not temporarily back up output: ',f)
    new_files <- list.files(stage,full.names=TRUE)
    rollback <- function() {
      unlink(file.path(input_dir,basename(new_files)))
      for (f in old_files) if (!file.copy(file.path(before,basename(f)),f,overwrite=TRUE))
        warning('Could not restore output: ',f,call.=FALSE)
    }
    committed <- FALSE
    on.exit(if (!committed) rollback(),add=TRUE)
    for (f in new_files) if (!file.copy(f,file.path(input_dir,basename(f)),overwrite=TRUE))
      stop('Could not write corrected output: ',f)
    obsolete <- old_files[!basename(old_files) %in% basename(new_files)]
    if (length(obsolete)) {
      unlink(obsolete)
      if (any(file.exists(obsolete))) stop('Could not remove obsolete cluster output.')
    }
    committed <- TRUE
    list(membership=updated, rollback=rollback)
  }

  for (i in which(eligible)) {
    sample_name <- names(results)[i]
    case_dir <- file.path(work_dir,paste0('sample_',i))
    dir.create(case_dir)
    result <- tryCatch(apply_one(sample_name,results[[i]],case_dir),error=function(e) {
      warning('Residual correction skipped for ',sample_name,': ',conditionMessage(e),call.=FALSE)
      NULL
    })
    if (!is.null(result)) {
      results[[i]] <- result$membership
      undo[[length(undo)+1L]] <- result$rollback
    }
  }
  if (length(undo)) {
    if (!file.copy(membership_path,original_membership,overwrite=FALSE))
      stop('Could not temporarily back up the clustering file.')
    staged_membership <- file.path(work_dir,'updated_membership.rds')
    saveRDS(results,staged_membership)
    if (!file.copy(staged_membership,membership_path,overwrite=TRUE))
      stop('Could not save the updated clustering file.')
  }
  committed <- TRUE
  invisible(length(undo)>0L)
}
