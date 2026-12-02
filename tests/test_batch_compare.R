# Variant set contracts and complete snapshot roundtrip, without cohort inputs.
source("src/batch_compare.R")
api <- new.env(parent=globalenv())
for (name in c("backend","variant_backend","variant_jobs","annotation_backend"))
  sys.source(file.path("src", paste0(name,".R")), api)
test <- function() {
  tmp <- tempfile(); dir.create(tmp, mode="0700"); on.exit(unlink(tmp, recursive=TRUE))
  ids <- sprintf("chr1:%d:A:G", seq_len(508L))
  lines <- c("chrom\tpos\tref\talt\ttrait\tbuild", sprintf("chr1\t%d\tA\tG\ttrait-a\tGRCh38", seq_along(ids)),
    "chr1\t10\tA\tG\ttrait-b\tGRCh38", "chr1\t11\tA\tT\ttrait-c\tGRCh37")
  p <- batch_parse_input(lines,"GRCh38",api$parse_variant_query)
  stopifnot(nrow(p$rows)==510L, p$rows$input_status[510L]=="BUILD_MISMATCH",
    identical(p$source$source_trait[509L],"trait-b"), identical(p$rows$input_query[509L],ids[10L]))
  p2 <- batch_parse_input(c("chr1:1", "rs123", "chr1:3:A:T", "chr1:17:A:C"),"GRCh38",api$parse_variant_query)
  stopifnot(p2$rows$input_status[2L]=="INVALID_INPUT")
  # A controlled fixture of bcftools stdout exercises the production batched
  # VCF join, including a second ALT, a multi-allelic record and no match.
  mock <- new.env(parent=api)
  mock$variant_check_resources <- function(resources) TRUE
  mock$variant_vcf_info <- function(vcf, chrom) list(state=data.frame(path="x"))
  mock$variant_file_state <- function(path) data.frame(path="x")
  mock$variant_run <- function(args, timeout) {
    stopifnot("-R" %in% args)
    records <- sprintf("chr1\t%d\trs%d\tA\tG\tPASS", seq_along(ids), seq_along(ids))
    list(text = paste(c(records,"chr1\t1\trs1\tA\tC\tPASS","chr1\t3\trs3\tA\tT,C\tPASS"),collapse="\n"))
  }
  resource <- list(build="GRCh38",vcf_registry=data.frame(chrom="chr1",vcf="x"))
  resolved <- batch_resolve_records(p$rows, resource, mock)
  stopifnot(sum(resolved$vcf_status=="RESOLVED")==509, identical(resolved$variant_id[seq_along(ids)],ids))
  failed <- batch_resolve_records(p2$rows, resource, mock)
  stopifnot(identical(failed$vcf_status,c("AMBIGUOUS","NOT_QUERIED","NO_EXACT_RECORD","NO_EXACT_RECORD")))
  glgc <- c("chrom_hg38\tpos_b38\tnea\tea\ttrait\tgencode_release\tgencode_assembly\thas_splice_window_hit",
    "1\t1\tC\tA\tfirst\t50\tGRCh38.p14\ttrue", "1\t1\tA\tG\tsecond\t50\tGRCh38.p14\ttrue",
    "1\t15\tA\tT\tthird\t50\tGRCh38.p14\tfalse","1\t1\tA\tAT\tfourth\t50\tGRCh38.p14\ttrue")
  g <- batch_parse_input(glgc,"GRCh38",api$parse_variant_query,"source_snv")
  stopifnot(nrow(g$rows)==2L,identical(g$rows$input_row,1:2),all(g$rows$source_gencode_release=="50"))
  gr <- batch_resolve_records(g$rows,resource,mock)
  stopifnot(identical(gr$variant_id,c("chr1:1:A:C","chr1:1:A:G")),
    identical(gr$effect_allele_literal_match,c("REF","ALT")),all(gr$vcf_status=="RESOLVED"))
  palindromic <- batch_parse_input(c(glgc[1L],"1\t1\tC\tG\tfirst\t50\tGRCh38.p14\ttrue"),"GRCh38",api$parse_variant_query)
  pal_api <- list2env(as.list(mock,all.names=TRUE),parent=api)
  pal_api$variant_run <- function(...) list(text="chr1\t1\trs1\tG\tC\tPASS")
  pr <- batch_resolve_records(palindromic$rows,resource,pal_api)
  stopifnot(pr$effect_allele_literal_match=="REF",pr$strand_alignment=="PALINDROMIC_UNRESOLVED")
  normalized <- c("chrom_hg38_normalized\tpos_hg38_normalized\tref_hg38_normalized\talt_hg38_normalized\tea\tnea\tcanonical_universe_inclusion_status\tgencode_assembly\thas_splice_window_hit",
    "1\t1\tA\tG\tG\tA\tINCLUDED_CANONICAL_VARIANT\tGRCh38.p14\ttrue",
    "1\t3\tA\tG\tG\tA\tUNRESOLVED\tGRCh38.p14\ttrue")
  gn <- batch_parse_input(normalized,"GRCh38",api$parse_variant_query,"source_snv")
  nr <- batch_resolve_records(gn$rows,resource,mock)
  stopifnot(nr$variant_id[1]=="chr1:1:A:G",nr$input_status[2]=="EXCLUDED_BY_SOURCE")
  # Real production index builder and GRCh38 coordinate semantics on both strands.
  gtf <- file.path(tmp,"synthetic.gtf")
  rows <- "##description: synthetic test annotation of human genome (GRCh38), version 50"
  for (strand in c("+","-")) {
    gene <- if (strand == "+") "GF" else "GR"
    a <- paste0('gene_id "',gene,'"; gene_name "',gene,'"; gene_type "coding";')
    tx <- paste0(a,' transcript_id "T',gene,'"; transcript_type "coding";')
    row <- function(f,s,e,attrs) paste("chr1","test",f,s,e,".",strand,".",attrs,sep="\t")
    rows <- c(rows,row("gene",100,300,a),row("transcript",100,300,tx),
      row("exon",100,149,paste0(tx,' exon_number "',if (strand=="+") 1 else 2,'";')),
      row("exon",200,300,paste0(tx,' exon_number "',if (strand=="+") 2 else 1,'";')))
  }
  writeLines(rows, gtf); db <- file.path(tmp,"annotation.sqlite")
  processx::run("python3",c("scripts/build_annotation.py","build","--gtf",gtf,"--output",db,"--release","50",
    "--source-url","https://example.invalid/gencode50"))
  a <- api$load_annotation_resources(db,"50")
  annot <- batch_sites(resolved, a,"GRCh38",0L,getwd())
  stopifnot(identical(annot$rows$site_count[c(149L,150L,199L,200L)],c(0L,2L,2L,0L)),
    all(annot$sites$pos1==annot$sites$site_pos1), nrow(annot$sites)==4L,
    any(with(annot$sites, strand=="-" & site_type=="donor" & pos1==199L)))
  # Repeat attempts at one allele remain independent runs; other profiles do not leak.
  idx <- data.frame(job_dir=c("run-a","run-b","run-c","run-d","run-e"), batch="batch-x",
    variant=c(ids[1L],ids[1L],ids[1L],ids[2L],ids[3L]), source_id=c("p","p","other","p","p"),
    status=c("COMPLETE","QUEUED","COMPLETE","COMPLETE","COMPLETE"), result_ready=c(TRUE,FALSE,TRUE,TRUE,TRUE),
    completed=12L,success=12L,failed=0L)
  mock$list_variant_job_statuses <- function(root) idx
  mock$load_variant_job_result <- function(path, root) {
    if (path=="run-d") stop("changed receipt")
    list(variant=data.frame(chrom="chr1",pos1=if (path=="run-e") 3L else 1L,ref="A",alt="G",build="GRCh38"),
      provenance=list(config=list(start1=1L,end1=200L,mapq=20L)),
      group_summary=data.frame(genotype=c("0/0","0/1"),analyzed_n=c(8,4)),
      junctions=data.frame(chrom="chr1",count_sum=5), rna_bases=data.frame(base="G",count=1))
  }
  mock$variant_genotype_association <- function(r) data.frame(status=c("OK","LOW_SUPPORT"),beta=c(.5,NA))
  mock$variant_bin_ratio_association <- function(r) stop("unavailable legacy bins")
  b <- list(id="p", label="fixture", variant_resources=resource, job_root=tmp,profile_dir=tmp)
  denied <- resolved[1:2,]
  denied$vcf_status <- c("AMBIGUOUS","NO_EXACT_RECORD")
  denied$variant_id <- NA_character_
  stopifnot(all(batch_saved_evidence(denied,b,mock,FALSE)$rows$rna_status=="UNRESOLVED_VARIANT"))
  evidence <- batch_saved_evidence(resolved,b,mock,TRUE)
  stopifnot(identical(evidence$rows$saved_runs[1:3],c(2L,1L,1L)),evidence$rows$rna_status[1]=="PARTIAL",
    evidence$rows$rna_status[2]=="SEE_JOBS",evidence$rows$rna_status[3]=="AVAILABLE",
    nrow(evidence$jobs)==4L,nrow(evidence$groups)==4L,nrow(evidence$junction_model)==4L,
    all(is.na(evidence$junction_model$beta[evidence$junction_model$status=="LOW_SUPPORT"])),
    any(grepl("legacy bins",evidence$jobs$model_note)), length(batch_ready_queries(evidence$rows))==505L)
  # Full batch pipeline writes a 508-variant immutable snapshot even when
  # a chromosome is unconfigured. The GENCODE branch can still be compared.
  vm <- file.path(tmp,"vcf.tsv"); sm <- file.path(tmp,"samples.tsv")
  writeLines(c("chrom\tvcf\tbuild","chr2\t/mock.vcf.gz\tGRCh38"),vm)
  writeLines(c("vcf_sample\tbam\tbuild","sample\t/mock.bam\tGRCh38"),sm)
  b$variant_resources <- api$load_variant_resources(vm,sm)
  path <- batch_run(ids,b,a,"GRCh38",0L,FALSE,getwd())
  second <- batch_run(ids,b,a,"GRCh38",1L,FALSE,getwd())
  stopifnot(path != second, length(batch_saved_paths(b))==2L, file.exists(file.path(path,"metadata.json")))
  s <- batch_read_result(path,"variants"); sites <- batch_read_result(path,"sites")
  stopifnot(nrow(s)==508L,all(s$vcf_status=="CONTIG_UNCONFIGURED"),all(s$window_bp==0),
    nrow(sites)==4L,nrow(batch_read_result(second,"sites"))==12L, all(s$gencode_release==50L))
  archive <- tempfile(tmpdir=tmp); batch_archive(path,archive)
  check <- utils::unzip(archive, list=TRUE)$Name
  stopifnot(setequal(check,c(paste0(batch_files(),".tsv"),"metadata.json")))
  rejects <- function(expr) inherits(tryCatch({force(expr);NULL},error=identity),"error")
  # The selected clinical trait rows can have gaps in their source numbering.
  # Refresh after reconnect keeps those IDs, all input columns and the original filters.
  glgc_lines <- c(glgc[1L],glgc[2L],glgc[4L],glgc[3L])
  initial <- batch_run(glgc_lines,b,a,"GRCh38",7L,FALSE,getwd(),"source_snv")
  before <- tools::md5sum(file.path(initial,c("source_rows.tsv","metadata.json")))
  updated <- batch_run(NULL,b,a,NULL,NULL,NULL,getwd(),previous=initial)
  refresh_meta <- batch_check_snapshot(updated,b)
  stopifnot(updated!=initial,identical(before,tools::md5sum(names(before))),
    identical(batch_read_result(initial,"source_rows"),batch_read_result(updated,"source_rows")),
    identical(batch_read_result(updated,"variants")$input_row,c(1L,3L)),refresh_meta$window_bp==7L,
    refresh_meta$source_filter=="source_snv",identical(refresh_meta$refreshed_from,basename(initial)),
    identical(refresh_meta$models_included,FALSE))
  other_release <- a; other_release$release <- "48"
  stopifnot(rejects(batch_run(NULL,b,other_release,NULL,NULL,NULL,getwd(),previous=initial)))
  other_annotation <- a; other_annotation$metadata$source_sha256 <- "other"
  stopifnot(rejects(batch_run(NULL,b,other_annotation,NULL,NULL,NULL,getwd(),previous=initial)))
  wrong <- b; wrong$id <- "other"
  stopifnot(rejects(batch_check_snapshot(path,wrong)),!length(batch_saved_paths(wrong)))
  link <- file.path(dirname(path),"comparison-123TZ-alias")
  stopifnot(file.symlink(path,link),rejects(batch_check_snapshot(link,b)))
  file.rename(file.path(second,"sites.tsv"),file.path(second,"sites.bak"))
  stopifnot(rejects(batch_check_snapshot(second,b)))
  file.symlink(file.path(second,"sites.bak"),file.path(second,"sites.tsv"))
  stopifnot(rejects(batch_check_snapshot(second,b)),!(second %in% batch_saved_paths(b)))
  cat("changed", file=file.path(path,"groups.tsv"),append=TRUE)
  stopifnot(rejects(batch_archive(path,archive,bundle=b)))
  cat("PASS: 508 synthetic SNPs, per-row resolution, strand-aware GENCODE windows, frozen RNA evidence, restart and whole-set ZIP.\n")
}
test()
