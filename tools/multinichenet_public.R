# Native MultiNicheNet calculations from the archived formal comparison.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,args[[1]] %in% c("startup","accept","real"))
mode <- args[[1]]
W <- normalizePath(Sys.getenv("LP_RUN_ROOT"),mustWork=TRUE)
data_root <- Sys.getenv("LONGIPERSIST_DATA_DIR")
stopifnot(nzchar(data_root))
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
assets <- file.path(data_root,"resources/nichenet")
options(warn=2,useFancyQuotes=TRUE,mc.cores=1L)
# Temporary files are confined to the fresh directory supplied by the launcher.
Sys.setenv(XDG_CACHE_HOME=tempdir(),R_USER_CACHE_DIR=tempdir())
stage <- "LOAD"; warnings_seen <- list(); expected_empty <- character(); normalization_checks <- character(); fixture_coverage <- NULL; constant_prior_audit <- NULL; constant_acceptance <- NULL
namespace_warning <- "replacing previous import ‘e1071::element’ by ‘ggplot2::element’ when loading ‘nichenetr’"
gg_warning <- paste0("The `size` argument of `element_rect()` is deprecated as of ggplot2 3.4.0.\n",
  "ℹ Please use the `linewidth` argument instead.\n",
  "ℹ The deprecated feature was likely used in the multinichenetr package.\n",
  "  Please report the issue at\n",
  "  <https://github.com/browaeysrobin/multinichenetr/issues>.")
# The frozen scuttle 1.22.0 functions are retained; only two inspected
# deprecation conditions may be recorded and resumed, in their exact scope.
allowed_normalization_deprecation <- function(w) {
  if(!stage %in% c("EXPRESSION","NORMALIZATION_ACCEPTANCE") ||
     !identical(class(w),c("deprecatedWarning","warning","condition")) ||
     !is.null(w$package)) return(FALSE)
  spec <- list(librarySizeFactors=c("scrapper::centerSizeFactors",".library_size_factors(assay(x, assay.type), ...)"),
               normalizeCounts=c("scrapper::normalizeCounts",".local(x, ...)"))
  if(!is.character(w$old) || length(w$old)!=1L || !w$old %in% names(spec)) return(FALSE)
  e<-spec[[w$old]]
  expected<-paste0("'",w$old,"' is deprecated.\nUse '",e[1],"' instead.\nSee help(\"Deprecated\")")
  origins<-vapply(seq_len(sys.nframe()),function(i) { f<-sys.function(i); if(is.function(f) && !is.null(environment(f))) environmentName(environment(f)) else "" },character(1))
  identical(w$new,e[1]) && identical(conditionMessage(w),expected) &&
    identical(paste(deparse(conditionCall(w)),collapse=" "),e[2]) &&
    any(origins=="scuttle") && as.character(packageVersion("scuttle"))=="1.22.0"
}
# A frozen prior column is exactly zero: retain it and the native calculation.
# Resume only its three inspected conditions, with origin and actual values bound.
constant_prediction_context <- function(w) {
  if(!stage %in% c("ACTIVITY","CONSTANT_ACCEPTANCE") ||
     !identical(class(w),c("simpleWarning","warning","condition"))) return(NULL)
  msg<-conditionMessage(w);cc<-conditionCall(w)
  first<-identical(msg,"all target gene probability score predictions have same value") &&
    is.call(cc) && identical(cc[[1]],as.name("evaluate_target_prediction")) && length(cc)%in%c(3L,4L)
  corr<-identical(msg,"the standard deviation is zero") &&
    paste(deparse(cc),collapse=" ") %in% c("cor(prediction, response)",'cor(prediction, response, method = "s")')
  if(!first && !corr) return(NULL)
  native<-get("evaluate_target_prediction",asNamespace("nichenetr"))
  ii<-which(vapply(seq_len(sys.nframe()),function(i)identical(sys.function(i),native),logical(1)))
  if(length(ii)!=1L || as.character(packageVersion("nichenetr"))!="2.2.0") return(NULL)
  e<-sys.frame(ii);keys<-c("ligand_oi","prediction_vector","response_vector")
  if(!all(vapply(keys,exists,logical(1),envir=e,inherits=FALSE))) return(NULL)
  lig<-get("ligand_oi",e,inherits=FALSE);pred<-get("prediction_vector",e,inherits=FALSE);resp<-get("response_vector",e,inherits=FALSE)
  if(!identical(lig,"IGFL3") || !is.numeric(pred) || length(pred)<4L || length(pred)!=length(resp) ||
     !all(is.finite(pred)) || !all(pred==0) || anyNA(resp) || !all(resp%in%c(FALSE,TRUE)) ||
     !any(resp==TRUE) || !any(resp==FALSE)) return(NULL)
  # Bioconductor may wrap stats::cor as a derivedDefaultMethod; S4 attributes
  # differ, while its body, formals and namespace must remain exactly native.
  if(corr && !any(vapply(seq_len(sys.nframe()),function(i) {
    f<-sys.function(i);is.function(f) && identical(body(f),body(stats::cor)) &&
      identical(formals(f),formals(stats::cor)) && identical(environment(f),environment(stats::cor))
  },logical(1)))) return(NULL)
  list(ligand="IGFL3",prediction_n=length(pred),prediction_min=0,prediction_max=0,response_positive=sum(resp),
       condition=if(first)"CONSTANT_FROZEN_PREDICTION" else "UNDEFINED_NATIVE_CORRELATION",native_column_retained=TRUE)
}
warn_handler <- function(w) {
  msg <- enc2utf8(conditionMessage(w))
  context<-constant_prediction_context(w)
  if (!is.null(context)) {
    code <- context$condition
  } else if (allowed_normalization_deprecation(w)) {
    code <- paste0("DEPRECATED_", w$old)
  } else if (identical(stage,"NICHENETR_NAMESPACE_LOAD") && identical(msg,namespace_warning) &&
             !any(vapply(warnings_seen,function(x)identical(x$message,msg),logical(1)))) {
    code <- "NAMESPACE_IMPORT_REPLACED"
  } else if (identical(stage,"ABUNDANCE") && identical(msg,gg_warning) && inherits(w,"lifecycle_warning_deprecated")) {
    code <- "DEPRECATED_ELEMENT_RECT_SIZE"
  } else if (stage %in% c("ACTIVITY","EMPTY_ACCEPTANCE") && msg %in% expected_empty) {
    code <- "EMPTY_TARGET_GENE_SET"
  } else {
    stop(w)
  }
  warnings_seen[[length(warnings_seen)+1L]] <<- list(stage=stage,code=code,message=msg,old=w$old,constant_prediction=context)
  invokeRestart("muffleWarning")
}
out <- file(Sys.getenv("LP_OUTPUT_PATH"),open="wb",blocking=TRUE,raw=TRUE)
emit <- function(name,b) {
  if(!is.raw(b)) b <- charToRaw(enc2utf8(b))
  writeBin(charToRaw(paste0("LPFILE\t",name,"\t",length(b),"\n")),out)
  writeBin(b,out);writeBin(charToRaw("\n"),out);flush(out)
}
if(mode=="startup") {
  stopifnot(!grepl(" ",tempdir(),fixed=TRUE))
  inc<-file(Sys.getenv("LP_INPUT_PATH"),open="rb",blocking=TRUE,raw=TRUE)
  stopifnot(identical(readLines(inc,n=1L,warn=FALSE),"LP_STARTUP_REQUEST_v1"))
  got<-readBin(inc,what="raw",n=512L)
  stopifnot(identical(got,as.raw(rep(0:255,2))))
  emit("STARTUP_BINARY.bin",rev(got));close(inc);close(out)
  cat("STARTUP_OK\n");quit(save="no",status=0L)
}
jout <- function(name,x) emit(name,paste0(jsonlite::toJSON(x,auto_unbox=TRUE,pretty=TRUE,null="null",na="null",digits=16),"\n"))
csv_raw <- function(x) {
  con <- rawConnection(raw(),open="wb")
  on.exit(close(con),add=TRUE)
  write.table(as.data.frame(x),con,sep=",",row.names=FALSE,col.names=TRUE,quote=TRUE,na="NA",eol="\n")
  rawConnectionValue(con)
}
cout <- function(name,x) emit(name,csv_raw(x))
need <- function(x,msg) if(!isTRUE(x)) stop(msg,call.=FALSE)
map_names <- function(x) make.names(convert_alias_to_symbols(as.character(x),organism="human",verbose=FALSE))
make_fixture <- function(LT,LR) {
  genes <- unique(c("TNF","TNFRSF1A",head(sort(rownames(LT)),1600),
    head(rownames(LT)[order(LT[,"TNF"],decreasing=TRUE)],300),
    head(sort(unique(c(LR$ligand,LR$receptor))),300)))
  genes <- genes[genes %in% union(rownames(LT),union(LR$ligand,LR$receptor))]
  genes <- c(genes,"LP_ALL_ZERO","LP_TWO_SAMPLES","LP_THREE_SAMPLES","LP_FIVE_PERCENT")
  md <- expand.grid(cell=seq_len(20),celltype=c("Macrophage","Malignant"),group=c("Pre","Post"),patient=paste0("T",1:5),stringsAsFactors=FALSE)
  md$sample <- paste(md$patient,md$group,sep="_")
  md$barcode <- paste0("fixture_",seq_len(nrow(md)))
  # Fixed engineering fixture: broad gene abundance and deterministic gene/sample
  # variation. No RNG, native-fit output, ranking, or real data selects these values.
  mu <- exp(seq(log(.5),log(30),length.out=length(genes)))
  patient_multiplier <- seq(.9,1.1,length.out=5)[match(md$patient,paste0("T",1:5))]
  sample_index <- match(md$sample,unique(md$sample))
  lambda <- outer(mu,patient_multiplier) * exp(.18*sin(outer(seq_along(genes),sample_index,function(g,s)1.37*g+2.11*s)))
  u <- (outer(seq_along(genes),seq_len(nrow(md)),function(g,c)(g*1049+c*1543+g*c*17+floor(c/20)*997)%%104729)+.5)/104729
  need(all(u>0 & u<1),"FIXTURE_QUANTILE_DOMAIN")
  m <- matrix(qpois(as.vector(u),as.vector(lambda)),nrow=length(genes))
  need(all(is.finite(m)) && all(m>=0 & m==floor(m)),"FIXTURE_INTEGER_COUNTS")
  pb <- vapply(split(seq_len(nrow(md)),paste(md$sample,md$celltype,sep="/")),function(ii)rowSums(m[,ii,drop=FALSE]),numeric(length(genes)))
  distinct_totals <- apply(pb,2,function(x)length(unique(x)))
  positive_span <- apply(pb,2,function(x)max(x)/min(x[x>0]))
  need(all(distinct_totals>=100) && all(positive_span>=20),"FIXTURE_ABUNDANCE_COVERAGE")
  need(all(apply(pb,1,function(x)length(unique(x)))>1),"FIXTURE_SAMPLE_VARIATION")
  fixture_coverage <<- list(status="ENGINEERING_FIXTURE_ONLY",gene_mean_range=c(.5,30),patient_multipliers=seq(.9,1.1,length.out=5),gene_sample_log_amplitude=.18,
    before_controls_distinct_totals=as.list(distinct_totals),before_controls_positive_span=as.list(positive_span),random_draws=0,
    thresholds=list(distinct_totals_min=100,positive_span_min=20),formula="u=(g*1049+c*1543+g*c*17+floor(c/20)*997 mod 104729 + 0.5)/104729; lambda=mu*patient_multiplier*exp(0.18*sin(1.37*g+2.11*sample_index))")
  up <- head(rownames(LT)[order(LT[,"TNF"],decreasing=TRUE)],120)
  down <- head(setdiff(sort(rownames(LT)),up),120)
  m[genes %in% up,md$group=="Post"] <- m[genes %in% up,md$group=="Post"]*3
  m[genes %in% down,md$group=="Pre"] <- m[genes %in% down,md$group=="Pre"]*3
  m[genes=="TNF",md$group=="Post" & md$celltype=="Macrophage"] <- m[genes=="TNF",md$group=="Post" & md$celltype=="Macrophage"]*4
  m[genes=="LP_ALL_ZERO",] <- 0
  m[genes=="LP_TWO_SAMPLES",] <- as.integer(md$sample %in% c("T1_Pre","T2_Pre"))*5
  m[genes=="LP_THREE_SAMPLES",] <- as.integer(md$sample %in% c("T1_Pre","T2_Pre","T3_Pre"))*5
  m[genes=="LP_FIVE_PERCENT",] <- as.integer(md$cell==1)*5
  rownames(m)<-genes;colnames(m)<-md$barcode
  SingleCellExperiment::SingleCellExperiment(assays=list(counts=Matrix::Matrix(m,sparse=TRUE)),colData=S4Vectors::DataFrame(md))
}
load_real <- function(mapping) {
  incon<-file(Sys.getenv("LP_INPUT_PATH"),open="rb",blocking=TRUE,raw=TRUE);on.exit(close(incon),add=TRUE)
  matrices<-vector("list",10);metadata<-vector("list",10)
  for(k in seq_len(10)) {
    line<-readLines(incon,n=1,warn=FALSE);need(length(line)==1,"INPUT_HEADER")
    h<-jsonlite::fromJSON(line);nr<-as.integer(h$nr);nc<-as.integer(h$nc);nz<-as.integer(h$nnz)
    expected_samples<-unlist(lapply(c("P04","P05","P15","P16","P34"),function(p)paste0(p,c("_M1-1","_M2-1"))))
    need(identical(h$sample,expected_samples[k]) && identical(h$patient,substr(expected_samples[k],1,3)) && identical(h$group,if(k%%2==1)"Pre" else "Post"),"INPUT_SAMPLE_IDENTITY")
    need(identical(h$feature_sha256,digest::digest(paste0(paste(mapping$ensembl,collapse=intToUtf8(10)),intToUtf8(10)),algo="sha256",serialize=FALSE)),"FEATURE_ORDER")
    need(nr==nrow(mapping) && nc>0 && nz>0,"INPUT_DIMENSIONS")
    p<-readBin(incon,integer(),nr+1L,size=4L,endian="little")
    j<-readBin(incon,integer(),nz,size=4L,endian="little")
    x<-readBin(incon,numeric(),nz,size=8L,endian="little")
    need(length(x)==nz && length(j)==nz && length(p)==nr+1L && p[1]==0 && tail(p,1)==nz,"SPARSE_FRAME_LENGTH")
    rowmat<-new("dgRMatrix",Dim=c(nr,nc),p=p,j=j,x=x)
    validObject(rowmat)
    matrices[[k]]<-as(rowmat,"CsparseMatrix")
    metadata[[k]]<-data.frame(sample=h$sample,patient=h$patient,group=h$group,barcode=h$barcodes,celltype=h$roles,stringsAsFactors=FALSE)
    rm(p,j,x,rowmat);gc()
  }
  mat<-do.call(cbind,matrices);md<-do.call(rbind,metadata);rm(matrices,metadata);gc()
  rownames(mat)<-mapping$final_name;colnames(mat)<-md$barcode
  need(ncol(mat)==13674L && nrow(mat)==56334L && length(mat@x)==61949084L,"FULL_INPUT_SIZE")
  SingleCellExperiment::SingleCellExperiment(assays=list(counts=mat),colData=S4Vectors::DataFrame(md))
}
check_normalization_compatibility <- function() {
  previous<-stage;stage<<-"NORMALIZATION_ACCEPTANCE"
  on.exit({stage<<-previous},add=TRUE)
  x<-matrix(c(1,0,6,2,6,0,3,0,18),nrow=3,
            dimnames=list(paste0("g",1:3),c("a","b","c")))
  sf<-colSums(x)/mean(colSums(x));sf<-sf/mean(sf)
  expected<-log1p(t(t(x)/sf))/log(2)
  for(kind in c("dense","sparse")) {
    a<-if(kind=="dense")x else Matrix::Matrix(x,sparse=TRUE)
    obj<-SingleCellExperiment::SingleCellExperiment(list(counts=a))
    n_before<-length(warnings_seen)
    obj<-scuttle::computeLibraryFactors(obj);obj<-scuttle::logNormCounts(obj)
    need(identical(as.matrix(assay(obj,"logcounts")),expected),paste0("NORMALIZATION_OPERATION_IDENTICAL_",kind))
    need(identical(as.numeric(SingleCellExperiment::sizeFactors(obj)),as.numeric(sf)),"NORMALIZATION_SIZE_FACTORS")
    new<-warnings_seen[seq.int(n_before+1L,length(warnings_seen))]
    need(length(new)==2L && identical(vapply(new,function(x)x$old,character(1)),c("librarySizeFactors","normalizeCounts")),"NORMALIZATION_WARNING_CONTRACT")
  }
  fake<-simpleWarning("LP_UNKNOWN_WARNING_MUST_STOP")
  rejected<-tryCatch({warn_handler(fake);FALSE},condition=function(e)identical(conditionMessage(e),"LP_UNKNOWN_WARNING_MUST_STOP"))
  need(isTRUE(rejected),"UNKNOWN_WARNING_NOT_REJECTED")
  normalization_checks<<-c("native_dense_operation_identical","native_sparse_zero_operation_identical","unequal_positive_library_factors","two_exact_deprecations_recorded","unknown_warning_rejected")
}
check_constant_prediction <- function() {
  previous<-stage;stage<<-"CONSTANT_ACCEPTANCE";on.exit({stage<<-previous},add=TRUE)
  little<-cbind(IGFL3=rep(0,4),CONTROL=c(.1,.2,.8,.9));rownames(little)<-paste0("g",1:4)
  setting<-list(from="IGFL3",name="CONSTANT_PRIOR_ACCEPTANCE",response=setNames(c(FALSE,FALSE,TRUE,TRUE),rownames(little)))
  reference_warnings<-list()
  reference<-withCallingHandlers(evaluate_target_prediction(setting,little),warning=function(w) {
    reference_warnings[[length(reference_warnings)+1L]]<<-list(message=conditionMessage(w),classes=class(w));invokeRestart("muffleWarning")
  })
  need(length(reference_warnings)==3L && identical(vapply(reference_warnings,function(x)x$message,character(1)),
    c("all target gene probability score predictions have same value",rep("the standard deviation is zero",2))) &&
    all(vapply(reference_warnings,function(x)identical(x$classes,c("simpleWarning","warning","condition")),logical(1))),"CONSTANT_REFERENCE_CONDITIONS")
  n_before<-length(warnings_seen);actual<-evaluate_target_prediction(setting,little)
  need(identical(reference,actual) && length(warnings_seen)-n_before==3L,"CONSTANT_NATIVE_OUTPUT_IDENTICAL")
  need(is.na(actual$pearson) && is.na(actual$spearman) && is.finite(actual$aupr_corrected),"CONSTANT_NA_NOT_ZERO")
  control_setting<-setting;control_setting$from<-"CONTROL";control_setting$name<-"FINITE_PRIOR_ACCEPTANCE"
  n_before<-length(warnings_seen);control<-evaluate_target_prediction(control_setting,little)
  need(length(warnings_seen)==n_before && is.finite(control$pearson) && control$auroc==1,"CONSTANT_FINITE_CONTROL")
  for(kind in c("other_ligand","nonzero_constant")) {
    bad<-little;bad_setting<-setting
    if(kind=="other_ligand") {colnames(bad)[1]<-"CONTROL_ZERO";bad_setting$from<-"CONTROL_ZERO"} else bad[,"IGFL3"]<-1
    rejected<-tryCatch({withCallingHandlers(evaluate_target_prediction(bad_setting,bad),warning=warn_handler);FALSE},
      condition=function(e)identical(conditionMessage(e),"all target gene probability score predictions have same value"))
    need(isTRUE(rejected),paste0("CONSTANT_SCOPE_REJECTION_",kind))
  }
  constant_acceptance<<-list(status="PASS",checks=c("complete_native_output_and_NA_identical","three_exact_conditions","finite_control","other_ligand_rejected","nonzero_constant_rejected"),
    raw_four_gene_reference=as.data.frame(reference),note="This small-matrix native AUPR is not an activity estimate for the real data; undefined correlations cause native drop_na exclusion.")
}
run <- function() {
  for(pkg in c("TMB","glmmTMB","nichenetr","multinichenetr")) {
    stage <<- if(pkg=="nichenetr") "NICHENETR_NAMESPACE_LOAD" else paste0(pkg,"_LOAD")
    suppressPackageStartupMessages(library(pkg,character.only=TRUE))
  }
  need(sum(vapply(warnings_seen,function(x)identical(x$message,namespace_warning),logical(1)))==1,"NAMESPACE_WARNING_CONTRACT")
  for(pkg in c("dplyr","tidyr","tibble","SingleCellExperiment","Matrix"))
    suppressPackageStartupMessages(library(pkg,character.only=TRUE))
  BiocParallel::register(BiocParallel::SerialParam(),default=TRUE)
  if(mode=="accept") {check_normalization_compatibility();check_constant_prediction()}
  versions<-vapply(c("multinichenetr","nichenetr","muscat","edgeR","scater"),function(x)as.character(packageVersion(x)),character(1))
  need(identical(unname(versions),c("2.0.1","2.2.0","1.26.0","4.10.3","1.40.2")),"ENVIRONMENT_VERSION_DRIFT")
  stage <<- "PRIOR"
  LRall<-readRDS(file.path(assets,"lr_network_human_allInfo_30112033.rds"))
  LT<-readRDS(file.path(assets,"ligand_target_matrix_nsga2r_final.rds"))
  colnames(LT)<-map_names(colnames(LT));rownames(LT)<-map_names(rownames(LT))
  need(!anyDuplicated(rownames(LT)) && !anyDuplicated(colnames(LT)),"PRIOR_NAME_COLLISION")
  LR<-LRall %>% dplyr::mutate(ligand=map_names(ligand),receptor=map_names(receptor)) %>% dplyr::distinct(ligand,receptor) %>% dplyr::filter(ligand %in% colnames(LT))
  LTnames_full<-dimnames(LT)
  LT<-LT[,unique(LR$ligand),drop=FALSE];rm(LRall);gc()
  need(all(is.finite(LT)),"NONFINITE_FROZEN_PRIOR")
  prior_sd<-vapply(seq_len(ncol(LT)),function(j)sd(LT[,j]),numeric(1))
  need(identical(colnames(LT)[prior_sd==0],"IGFL3") && all(LT[,"IGFL3"]==0),"FROZEN_CONSTANT_PRIOR_IDENTITY")
  constant_prior_audit<<-list(status="EXACT_ZERO_COLUMN_RETAINED",ligand="IGFL3",rows=nrow(LT),ligands=ncol(LT),
    expected_nonempty_behavior="Raw Pearson/Spearman undefined; native drop_na excludes this activity record, not a zero-activity estimate",expected_empty_behavior="Native empty-target NA record retained")
  axis_in_prior<-any(LR$ligand=="TNF" & LR$receptor=="TNFRSF1A")
  if(mode=="accept") {
    inc<-file(Sys.getenv("LP_INPUT_PATH"),open="rb",blocking=TRUE,raw=TRUE);h<-jsonlite::fromJSON(readLines(inc,n=1,warn=FALSE))
    pp<-readBin(inc,integer(),h$nr+1L,size=4,endian="little");jj<-readBin(inc,integer(),h$nnz,size=4,endian="little");xx<-readBin(inc,numeric(),h$nnz,size=8,endian="little");close(inc)
    decoded<-new("dgRMatrix",Dim=as.integer(c(h$nr,h$nc)),p=pp,j=jj,x=xx)
    need(identical(as.matrix(decoded),matrix(c(2,0,0,7,0,3,0,0,5,0,11,0),3,4,byrow=TRUE)),"CROSS_LANGUAGE_SPARSE_ROUNDTRIP")
    sce<-make_fixture(LT,LR)
    mapping<-data.frame(ensembl=rownames(sce),symbol=rownames(sce),mapping_status="FIXTURE",final_name=rownames(sce))
    LT<-LT[rownames(LT) %in% rownames(sce),,drop=FALSE]
  } else {
    mapping<-read.delim(Sys.getenv("LP_GENE_MAPPING"),check.names=FALSE,stringsAsFactors=FALSE)
    converted<-mapping$symbol;u<-mapping$mapping_status=="UNIQUE"
    alias_table<-get("geneinfo_alias_human",envir=asNamespace("nichenetr")) %>% dplyr::distinct(alias,symbol)
    ambiguity<-alias_table %>% dplyr::count(alias,name="n_symbols") %>% dplyr::filter(n_symbols>1) %>% dplyr::pull(alias)
    ambiguous_alias<-u & mapping$symbol %in% ambiguity
    mapping$mapping_status[ambiguous_alias]<-"AMBIGUOUS_ALIAS_SOURCE"
    u<-mapping$mapping_status=="UNIQUE"
    unique_alias<-alias_table %>% dplyr::filter(!alias %in% ambiguity)
    idx<-match(converted[u],unique_alias$alias)
    v<-converted[u];v[!is.na(idx)]<-unique_alias$symbol[idx[!is.na(idx)]]
    converted[u]<-make.names(v)
    collision<-duplicated(converted)|duplicated(converted,fromLast=TRUE)|is.na(converted)|!nzchar(converted)
    mapping$mapping_status[u & collision]<-"AMBIGUOUS_ALIAS"
    converted[collision | !u]<-mapping$ensembl[collision | !u];mapping$final_name<-converted
    need(!anyDuplicated(mapping$final_name),"SCE_NAME_COLLISION")
    need(sum(mapping$final_name=="TNF")==1 && sum(mapping$final_name=="TNFRSF1A")==1,"AXIS_MAPPING")
    LTnames<-dimnames(LT);rm(LT);gc()
    sce<-load_real(mapping)
  }
  colData(sce)$sample_original<-as.character(sce$sample)
  colData(sce)$sample<-make.names(as.character(sce$sample))
  colData(sce)$group<-factor(sce$group,levels=c("Pre","Post"))
  colData(sce)$patient<-factor(sce$patient)
  colData(sce)$celltype<-factor(sce$celltype,levels=c("Macrophage","Malignant"))
  meta<-as.data.frame(colData(sce));sm<-meta %>% dplyr::distinct(sample,patient,group)
  design<-model.matrix(~0+group+patient,data=sm)
  need(nrow(sm)==10 && length(unique(sm$patient))==5 && qr(design)$rank==6 && nrow(sm)-qr(design)$rank==4,"PAIRED_DESIGN")
  need(all(table(meta$sample,meta$celltype)>=10),"NATIVE_MIN_CELLS")
  grouping_tbl<-sm %>% transmute(sample=as.character(sample),group=as.character(group))
  celltypes<-c("Macrophage","Malignant")
  sample_table<-meta %>% dplyr::count(sample,patient,group,celltype,name="cells")
  cout("samples.csv",sample_table)
  jout("stage_loading.json",list(status="PASS",genes=nrow(sce),cells=ncol(sce),design_rank=qr(design)$rank,residual_df=4,versions=as.list(versions)))
  totals<-Matrix::rowSums(assay(sce,"counts"))
  map_audit<-mapping %>% dplyr::mutate(total_umi=as.numeric(totals))
  jout("MAPPING_AUDIT.json",list(status="PASS",counts=as.list(table(mapping$mapping_status)),total_umi=sum(totals),ambiguous_or_unmapped_umi=sum(totals[!mapping$mapping_status %in% c("UNIQUE","FIXTURE")]),note="GENCODE v25 is the mapping release, not a claim about alignment reference."))
  stage <<- "ABUNDANCE"
  abundance_info<-get_abundance_info(sce=sce,sample_id="sample",group_id="group",celltype_id="celltype",min_cells=10,senders_oi=celltypes,receivers_oi=celltypes,batches=NA)
  stage <<- "FREQUENCY"
  frq_list<-get_frac_exprs(sce=sce,sample_id="sample",celltype_id="celltype",group_id="group",batches=NA,min_cells=10,fraction_cutoff=.05,min_sample_prop=.5)
  genes_oi<-frq_list$expressed_df %>% dplyr::filter(expressed) %>% dplyr::pull(gene) %>% unique()
  if(mode=="accept") {
    need(!"LP_ALL_ZERO" %in% genes_oi && !"LP_TWO_SAMPLES" %in% genes_oi &&
       "LP_THREE_SAMPLES" %in% genes_oi && "LP_FIVE_PERCENT" %in% genes_oi,"FIXTURE_FILTER_BOUNDARIES")
    f5<-frq_list$frq_df %>% dplyr::filter(gene=="LP_FIVE_PERCENT")
    need(nrow(f5)>0 && all(abs(f5$fraction_sample-.05)<1e-14),"ACTUAL_FIVE_PERCENT_FREQUENCY")
  }
  map_audit$kept_native_union<-map_audit$final_name %in% genes_oi
  cout("background_filtering.csv",map_audit)
  jout("stage_filtering.json",list(status="PASS",before=nrow(sce),union_expressed=length(genes_oi),fraction_cutoff=.05,min_sample_prop=.5))
  sce<-sce[rownames(sce) %in% genes_oi,];rm(totals,map_audit);gc()
  stage <<- "EXPRESSION"
  abundance_expression_info<-process_abundance_expression_info(sce=sce,sample_id="sample",group_id="group",celltype_id="celltype",min_cells=10,senders_oi=celltypes,receivers_oi=celltypes,lr_network=LR,batches=NA,frq_list=frq_list,abundance_info=abundance_info)
  cout("source_expression.csv.gz",abundance_expression_info$celltype_info$avg_df)
  jout("stage_expression.json",list(status="PASS",native=TRUE,normalization="Native library-size log normalization and native pseudobulk TMM after union expression filter"))
  stage <<- "DE"
  DE_info<-get_DE_info(sce=sce,sample_id="sample",group_id="group",celltype_id="celltype",batches=NA,covariates="patient",contrasts_oi="'Post-Pre','Pre-Post'",min_cells=10,expressed_df=frq_list$expressed_df)
  celltype_de<-DE_info$celltype_de$de_output_tidy
  need(all(c("gene","cluster_id","logFC","p_val","p_adj","contrast") %in% names(celltype_de)),"DE_SCHEMA")
  need(setequal(unique(celltype_de$cluster_id),celltypes) && setequal(unique(celltype_de$contrast),c("Post-Pre","Pre-Post")),"DE_COMPLETENESS")
  need(all(is.finite(celltype_de$logFC)) && all(is.finite(celltype_de$p_val)) && all(is.finite(celltype_de$p_adj)) && all(celltype_de$p_val>=0 & celltype_de$p_val<=1 & celltype_de$p_adj>=0 & celltype_de$p_adj<=1) && !anyDuplicated(celltype_de[c("gene","cluster_id","contrast")]),"DE_NONFINITE_OR_KEYS")
  rev<-dplyr::inner_join(celltype_de %>% dplyr::filter(contrast=="Post-Pre") %>% dplyr::select(gene,cluster_id,logFC,p_val),
     celltype_de %>% dplyr::filter(contrast=="Pre-Post") %>% dplyr::select(gene,cluster_id,logFC,p_val),by=c("gene","cluster_id"),suffix=c("_forward","_reverse"))
  need(nrow(rev)*2==nrow(celltype_de) && max(abs(rev$logFC_forward+rev$logFC_reverse))<1e-8 && max(abs(rev$p_val_forward-rev$p_val_reverse))<1e-8,"PAIRED_CONTRAST_SYMMETRY")
  for(i in seq_along(celltypes))cout(paste0("de_",i,".csv.gz"),celltype_de %>% dplyr::filter(cluster_id==celltypes[i]))
  jout("stage_de.json",list(status="PASS",rows=nrow(celltype_de),design_rank=6,residual_df=4,empirical_pval=FALSE,raw_p_for_target_selection=TRUE,contrast_symmetry=TRUE))
  sender_receiver_de<-combine_sender_receiver_de(sender_de=celltype_de,receiver_de=celltype_de,senders_oi=celltypes,receivers_oi=celltypes,lr_network=LR)
  rm(sce,DE_info,frq_list,abundance_info);gc()
  if(mode=="real") {
    LT<-readRDS(file.path(assets,"ligand_target_matrix_nsga2r_final.rds"))
    dimnames(LT)<-LTnames_full;LT<-LT[,unique(LR$ligand),drop=FALSE]
    need(identical(dimnames(LT),LTnames),"PRIOR_RELOAD_NAMES")
  }
  target_audit<-list();expected_empty <<- character()
  native_cache_keys<-setNames(vector("list",length(celltypes)),celltypes)
  for(ct in celltypes) for(cr in c("Post-Pre","Pre-Post")) for(dir in c("up","down")) {
    d<-celltype_de %>% dplyr::filter(cluster_id==ct,contrast==cr)
    selected<-d$gene[d$p_val<=.05 & if(dir=="up")d$logFC>=.5 else d$logFC<=-.5]
    bg<-intersect(d$gene,rownames(LT));targets<-intersect(selected,bg)
    need(length(bg)>0 && "IGFL3"%in%colnames(LT) && all(is.finite(LT[bg,"IGFL3"])) && all(LT[bg,"IGFL3"]==0),"ACTUAL_BACKGROUND_CONSTANT_PRIOR")
    native_key<-paste(targets,collapse=".")
    if(length(targets)) native_cache_keys[[ct]]<-unique(c(native_cache_keys[[ct]],native_key))
    target_audit[[length(target_audit)+1L]]<-list(receiver=ct,contrast=cr,direction=dir,native_geneset_key_sha256=digest::digest(native_key,algo="sha256",serialize=FALSE),selected_n=length(selected),intersected_n=length(targets),background_n=length(bg),ratio=if(length(bg))length(targets)/length(bg) else NA_real_,constant_prior_ligand="IGFL3",constant_prior_expected=if(length(targets))"ABSENT_NATIVE_DROP_NA" else "RETAINED_NATIVE_EMPTY_NA")
    if(!length(targets))expected_empty <<- c(expected_empty,paste0("For Celltype ",ct," in condition ",cr," there seem to be no ",if(dir=="up")"upregulated" else "downregulated"," DE genes - so ligand activities will be NA. Please check the DE output."))
  }
  stage <<- "ACTIVITY"
  real_expected_empty<-expected_empty
  LAT<-get_ligand_activities_targets_DEgenes(receiver_de=celltype_de,receivers_oi=celltypes,ligand_target_matrix=LT,logFC_threshold=.5,p_val_threshold=.05,p_val_adj=FALSE,top_n_target=250,verbose=TRUE,n.cores=1)
  need(all(c("ligand_activities","de_genes_df") %in% names(LAT)),"LAT_SCHEMA")
  need(all(c("ligand","activity","contrast","target","ligand_target_weight","receiver","direction_regulation","activity_scaled") %in% names(LAT$ligand_activities)),"LAT_COLUMNS")
  need(setequal(unique(LAT$ligand_activities$receiver),celltypes) && setequal(unique(LAT$ligand_activities$contrast),c("Post-Pre","Pre-Post")) && setequal(unique(LAT$ligand_activities$direction_regulation),c("up","down")),"LAT_COMPLETENESS")
  observed_empty<-vapply(Filter(function(x)x$stage=="ACTIVITY" && is.null(x$constant_prediction),warnings_seen),function(x)x$message,character(1))
  need(length(observed_empty)==length(real_expected_empty) && setequal(observed_empty,real_expected_empty),"EMPTY_WARNING_BINDING")
  native_constant_warnings<-Filter(function(x)x$stage=="ACTIVITY" && !is.null(x$constant_prediction),warnings_seen)
  # Match the frozen native cache: ordered gene-set keys, reset by receiver.
  # Opposite contrast/direction branches can reuse one prediction calculation.
  expected_constant_calls<-sum(lengths(native_cache_keys))
  need(length(native_constant_warnings)==3L*expected_constant_calls,"CONSTANT_WARNING_COUNT")
  constant_prior_audit$native_prediction_calls_expected<-expected_constant_calls
  constant_prior_audit$native_warning_count<-length(native_constant_warnings)
  constant_prior_audit$cache_key_sha256<-lapply(native_cache_keys,function(keys)as.list(vapply(keys,digest::digest,character(1),algo="sha256",serialize=FALSE)))
  for(x in target_audit) {
    z<-LAT$ligand_activities %>% dplyr::filter(ligand=="IGFL3",receiver==x$receiver,contrast==x$contrast,direction_regulation==x$direction)
    if(x$intersected_n>0) need(nrow(z)==0L,"CONSTANT_NATIVE_DROP_NA_NOT_PRESERVED") else
      need(nrow(z)==1L && is.na(z$activity) && is.na(z$target) && is.na(z$ligand_target_weight),"CONSTANT_NATIVE_EMPTY_NA_NOT_PRESERVED")
  }
  act_unique<-LAT$ligand_activities %>% dplyr::distinct(ligand,activity,contrast,receiver,direction_regulation,activity_scaled)
  if(mode=="accept") {
    need(all(vapply(target_audit,function(x)x$intersected_n>0,logical(1))),"FIXTURE_NONEMPTY_TARGET_BRANCHES")
    finite_groups <- act_unique %>% dplyr::group_by(receiver,contrast,direction_regulation) %>% dplyr::summarise(has_finite=any(is.finite(activity)),.groups="drop")
    need(nrow(finite_groups)==8L && all(finite_groups$has_finite),"FIXTURE_FINITE_ACTIVITY_BRANCHES")
  }
  cout("ligand_activities.csv.gz",act_unique)
  cout("tnf_targets.csv.gz",LAT$ligand_activities %>% dplyr::filter(ligand=="TNF"))
  jout("stage_activity.json",list(status="ENGINEERING_COMPLETE",targets=target_audit,undefined_activities=sum(!is.finite(act_unique$activity)),empty_target_warning_count=length(expected_empty),constant_prior=constant_prior_audit,constant_warning_count=length(native_constant_warnings),constant_prior_branch_audit=target_audit))
  if(mode=="accept") {
    stage <<- "EMPTY_ACCEPTANCE"
    empty_de<-celltype_de %>% dplyr::filter(cluster_id=="Malignant",contrast=="Post-Pre") %>% dplyr::mutate(logFC=0,p_val=1,p_adj=1)
    expected_empty <<- vapply(c("upregulated","downregulated"),function(d)paste0("For Celltype Malignant in condition Post-Pre there seem to be no ",d," DE genes - so ligand activities will be NA. Please check the DE output."),character(1))
    emptyLAT<-get_ligand_activities_targets_DEgenes(receiver_de=empty_de,receivers_oi="Malignant",ligand_target_matrix=LT,logFC_threshold=.5,p_val_threshold=.05,p_val_adj=FALSE,top_n_target=250,verbose=FALSE,n.cores=1)
    empty_warnings<-vapply(Filter(function(x)x$stage=="EMPTY_ACCEPTANCE",warnings_seen),function(x)x$message,character(1))
    e<-emptyLAT$ligand_activities
    need(nrow(e)==2*ncol(LT) && setequal(e$ligand,colnames(LT)) && setequal(e$direction_regulation,c("up","down")) &&
       all(is.na(e$activity)) && all(is.na(e$target)) && all(is.na(e$ligand_target_weight)) &&
       length(empty_warnings)==2 && setequal(empty_warnings,expected_empty),"EMPTY_TARGET_NOT_ZERO")
    rm(empty_de,emptyLAT)
  }
  stage <<- "PRIORITIZATION"
  contrast_tbl<-tibble(contrast=c("Post-Pre","Pre-Post"),group=c("Post","Pre"))
  sender_receiver_tbl<-sender_receiver_de %>% dplyr::distinct(sender,receiver)
  PT<-generate_prioritization_tables(sender_receiver_info=abundance_expression_info$sender_receiver_info,sender_receiver_de=sender_receiver_de,ligand_activities_targets_DEgenes=LAT,contrast_tbl=contrast_tbl,sender_receiver_tbl=sender_receiver_tbl,grouping_tbl=grouping_tbl,scenario="regular",fraction_cutoff=.05,abundance_data_receiver=abundance_expression_info$abundance_data_receiver,abundance_data_sender=abundance_expression_info$abundance_data_sender,ligand_activity_down=FALSE)
  native<-PT$group_prioritization_tbl
  key<-c("contrast","group","sender","receiver","ligand","receptor")
  need(all(c(key,"prioritization_score","top_group","fraction_expressing_ligand_receptor") %in% names(native)),"PRIORITY_SCHEMA")
  same_score_cols<-c("prioritization_score",grep("^scaled_",names(native),value=TRUE),"max_scaled_activity","fraction_expressing_ligand_receptor")
  consistency<-native %>% dplyr::group_by(dplyr::across(dplyr::all_of(key))) %>% dplyr::summarise(dplyr::across(dplyr::all_of(same_score_cols),~dplyr::n_distinct(.x,na.rm=FALSE)),.groups="drop")
  need(all(as.matrix(consistency[,same_score_cols,drop=FALSE])==1),"DUPLICATE_REPRESENTATION_INCONSISTENT")
  unique_scores<-native %>% dplyr::group_by(dplyr::across(dplyr::all_of(key))) %>%
    dplyr::summarise(prioritization_score=dplyr::first(prioritization_score),
      matches_top_group=any(as.character(top_group)==as.character(group)),
      passes_coexpression=any(fraction_expressing_ligand_receptor>0),
      representation_count=dplyr::n(),.groups="drop") %>% dplyr::mutate(top_group_eligible=matches_top_group & passes_coexpression,rankable_score=dplyr::if_else(is.finite(prioritization_score),prioritization_score,NA_real_)) %>%
    dplyr::group_by(contrast,group) %>% dplyr::mutate(n_all_edges=sum(is.finite(prioritization_score)),rank_all_edges=rank(-rankable_score,ties.method="average",na.last="keep")) %>%
    dplyr::group_by(contrast,group,sender,receiver) %>% dplyr::mutate(n_this_edge=sum(is.finite(prioritization_score)),rank_this_edge=rank(-rankable_score,ties.method="average",na.last="keep"),n_eligible=sum(is.finite(prioritization_score)&top_group_eligible),rank_eligible=rank(-dplyr::if_else(top_group_eligible,rankable_score,NA_real_),ties.method="average",na.last="keep"),n_unrankable=sum(!is.finite(prioritization_score))) %>% dplyr::ungroup()
  if(mode=="accept") {
    finite_groups <- unique_scores %>% dplyr::group_by(contrast,group,sender,receiver) %>% dplyr::summarise(has_finite=any(is.finite(prioritization_score)),.groups="drop")
    need(nrow(finite_groups)==8L && all(finite_groups$has_finite),"FIXTURE_FINITE_NATIVE_BRANCHES")
  }
  raw_full<-native %>% dplyr::left_join(unique_scores %>% dplyr::select(-prioritization_score),by=key)
  edges<-expand.grid(sender=celltypes,receiver=celltypes,stringsAsFactors=FALSE)
  for(i in seq_len(4))cout(paste0("rank_",i,".csv.gz"),raw_full %>% dplyr::filter(sender==edges$sender[i],receiver==edges$receiver[i]))
  axis<-unique_scores %>% dplyr::filter(sender=="Macrophage",receiver=="Malignant",ligand=="TNF",receptor=="TNFRSF1A")
  axis<-dplyr::left_join(contrast_tbl,axis,by=c("contrast","group")) %>%
    dplyr::mutate(axis_status=dplyr::case_when(!axis_in_prior~"ABSENT_FROZEN_PRIOR",
      !"TNF" %in% genes_oi | !"TNFRSF1A" %in% genes_oi~"GENE_NOT_IN_NATIVE_EXPRESSED_UNION",
      is.na(sender)~"NOT_RETAINED_AFTER_NATIVE_DE_ACTIVITY_JOIN",
      !is.finite(prioritization_score)~"UNDEFINED_NATIVE_SCORE",
      !passes_coexpression~"SCORED_ZERO_NATIVE_COEXPRESSION",
      !matches_top_group~"SCORED_NOT_NATIVE_TOP_GROUP",
      TRUE~"SCORED_AND_NATIVE_TOP_GROUP"),
      sender="Macrophage",receiver="Malignant",ligand="TNF",receptor="TNFRSF1A",
      ligand_DE_present=vapply(contrast,function(cr)any(celltype_de$gene=="TNF" & celltype_de$cluster_id=="Macrophage" & celltype_de$contrast==cr),logical(1)),
      receptor_DE_present=vapply(contrast,function(cr)any(celltype_de$gene=="TNFRSF1A" & celltype_de$cluster_id=="Malignant" & celltype_de$contrast==cr),logical(1)),
      TNF_activity_present=vapply(contrast,function(cr)any(act_unique$ligand=="TNF" & act_unique$receiver=="Malignant" & act_unique$contrast==cr & act_unique$direction_regulation=="up"),logical(1)),
      TNF_activity_finite=vapply(contrast,function(cr)any(is.finite(act_unique$activity[act_unique$ligand=="TNF" & act_unique$receiver=="Malignant" & act_unique$contrast==cr & act_unique$direction_regulation=="up"])),logical(1)))
  cout("axis_results.csv",axis)
  cout("component_comparison.csv",PT$group_prioritization_table_source %>% dplyr::filter(sender=="Macrophage",receiver=="Malignant",ligand=="TNF",receptor=="TNFRSF1A"))
  jout("stage_prioritization.json",list(status="ENGINEERING_COMPLETE",native_rows=nrow(native),unique_candidates=nrow(unique_scores),fixed_axis_rows=nrow(axis),ranking_denominator="All native candidates; tied top-group representations counted once. No top-N truncation."))
  public_warnings <- lapply(warnings_seen, function(x) x[c("stage", "code", "constant_prediction")])
  jout("COMPARISON_SUMMARY.json",list(status="ENGINEERING_COMPLETE",mode=mode,patients=5,samples=10,axis="Macrophage->Malignant TNF-TNFRSF1A",axis_results=axis,unique_candidates=nrow(unique_scores),native_rows=nrow(native),targets=target_audit,warnings=public_warnings,normalization_compatibility=normalization_checks,fixture_coverage=fixture_coverage,constant_prior=constant_prior_audit,constant_acceptance=constant_acceptance,scientific_precision="UNESTABLISHED",native_score_is_group_level=TRUE,not_a_treatment_causal_effect=TRUE,fixture_checks=if(mode=="accept")c("paired_rank6","contrast_symmetry","sparse_and_zero","two_vs_three_samples","exact_five_percent","empty_target_NA","complete_native_priority","broad_abundance_and_sample_variation","nonempty_finite_activity_branches","finite_priority_all_eight_branches","constant_prior_native_output_and_scope","constant_native_drop_na_and_empty_NA") else character()))
  emit("R_SESSION.txt",paste(c(R.version.string, vapply(loadedNamespaces(), function(p) paste(p, as.character(packageVersion(p))), character(1))), collapse="\n"))
}
withCallingHandlers(run(),warning=warn_handler)
close(out)