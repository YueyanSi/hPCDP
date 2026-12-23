n_workers <- getOption("hpcdp.workers", 4L)
run_mode <- getOption("hpcdp.mode", "full")
worker_cores <- getOption("hpcdp.cores", NULL)
#In the following path settings, please change them to your local paths.
base_dir <- getOption("hpcdp.base_dir",
  "./Simulation/second simulation")
resume_dir <- getOption("hpcdp.resume_dir", NULL)

hpcdp_parallel_main <- function() {
  stopifnot(length(n_workers)==1L, is.finite(n_workers), n_workers>=1L,
            n_workers==as.integer(n_workers), run_mode %in% c("full","smoke"))
  n_workers <- as.integer(n_workers)
  if (!is.null(worker_cores)) {
    stopifnot(.Platform$OS.type=="windows", length(worker_cores)>=n_workers,
      all(is.finite(worker_cores)), all(worker_cores>=0),
      all(worker_cores==as.integer(worker_cores)), !anyDuplicated(worker_cores),
      all(worker_cores < min(63L, parallel::detectCores())))
  }
  original_file <- file.path(base_dir, "hpcdp_xd_rep.R")
  cpp_files <- file.path(base_dir, c("hpcdp_function.cpp","sampling_pcdp.cpp"))
  stopifnot(all(file.exists(c(original_file, cpp_files))))
  packages <- c("Rcpp","RcppArmadillo","mclust","mcclust","mcclust.ext","mvtnorm")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("Install missing packages first: ", paste(missing,collapse=", "))

  original <- parse(original_file, encoding="UTF-8", keep.source=FALSE)
  assignment_name <- function(x) {
    if (is.call(x) && identical(x[[1L]], as.name("<-")) && is.symbol(x[[2L]]))
      as.character(x[[2L]]) else ""
  }
  config_names <- c("n1_values","n2","d1","d2_values","omega1","omega2","n_rep",
    "R","B","Th","K1","rho_grid","methods_order")
  definition_names <- c("generate_data","minvi_labels")
  selected <- vapply(as.list(original), assignment_name, character(1))
  stopifnot(all(c(config_names,definition_names) %in% selected))
  setup_code <- original[selected %in% c(config_names,definition_names)]
  find_rep_loop <- function(x) {
    if (is.call(x) && identical(x[[1L]],as.name("for"))) {
      if (identical(x[[2L]],as.name("rep_id"))) return(x)
      return(find_rep_loop(x[[4L]]))
    }
    parts <- if (is.expression(x)) as.list(x) else
      if (is.call(x) && identical(x[[1L]],as.name("{"))) as.list(x)[-1L] else list()
    if (length(parts)) {
      for (part in parts) {
        found <- find_rep_loop(part)
        if (!is.null(found)) return(found)
      }
    }
    NULL
  }
  rep_loop <- find_rep_loop(original)
  if (is.null(rep_loop) || !identical(rep_loop[[4L]][[1L]],as.name("{")))
    stop("Original loop structure changed; review this runner before running.")
  statements <- as.list(rep_loop[[4L]])[-1L]
  
  is_csv_write <- vapply(statements, function(x)
    is.call(x) && identical(x[[1L]],as.name("write.csv")), logical(1))
  stopifnot(sum(is_csv_write)==2L)
  # Exclude timing statements imported from the original rep script.
  is_timing <- vapply(statements, function(x)
    assignment_name(x) %in% c("t0", "runtime_results"), logical(1))
  rep_code <- as.call(c(list(as.name("{")),
    statements[!(is_csv_write | is_timing)]))
  settings <- new.env(parent=baseenv())
  eval(setup_code, settings)
  if (run_mode=="smoke") {
    settings$n1_values <- 30; settings$d2_values <- 2; settings$n_rep <- 2L
    settings$R <- 30L; settings$B <- 10L; settings$Th <- 2L
  }
  stopifnot(settings$R>settings$B+1L, settings$B>=0L, settings$Th>=1L)
  values <- as.list(settings)[c(config_names,"K2")]
  tasks <- expand.grid(rep_id=seq_len(settings$n_rep),
    n1=settings$n1_values, d2=settings$d2_values, KEEP.OUT.ATTRS=FALSE)
  tasks$id <- seq_len(nrow(tasks))
  tasks <- lapply(seq_len(nrow(tasks)), function(i) as.list(tasks[i,,drop=FALSE]))
  n_workers <- min(n_workers,length(tasks))
  run_dir <- if (!is.null(resume_dir)) resume_dir else
    getOption("hpcdp.output_dir",file.path(base_dir,paste0(
      "hpcdp_2sim_experiment_A_parallel_",run_mode,"_",
      format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid())))
  dir.create(run_dir,recursive=TRUE,showWarnings=FALSE)
  run_dir <- normalizePath(run_dir,winslash="/",mustWork=TRUE)
  checkpoint_dir <- file.path(run_dir,"checkpoints")
  dir.create(checkpoint_dir,showWarnings=FALSE)
  manifest <- list(version=1L, mode=run_mode, settings=values,
    md5=tools::md5sum(c(original_file,cpp_files)), R_version=R.version.string,
    packages=setNames(vapply(packages,function(p) as.character(utils::packageVersion(p)),
      character(1)),packages), RNG=c("Mersenne-Twister","Inversion","Rejection"))
  manifest_file <- file.path(run_dir,"manifest.rds")
  if (file.exists(manifest_file)) {
    if (!identical(readRDS(manifest_file),manifest))
      stop("Resume configuration/source/package version differs; use a new output directory.")
  } else {
    if (!is.null(resume_dir)) stop("Resume directory has no matching manifest.rds.")
    saveRDS(manifest,manifest_file)
  }
  writeLines(capture.output(str(manifest)),file.path(run_dir,"configuration.txt"))

  thread_vars <- c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
                   "VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS","MAKEFLAGS")
  old_vars <- Sys.getenv(thread_vars,unset=NA_character_,names=TRUE)
  on.exit({
    Sys.unsetenv(thread_vars[is.na(old_vars)])
    to_restore <- old_vars[!is.na(old_vars)]
    if (length(to_restore)) do.call(Sys.setenv,as.list(to_restore))
  },add=TRUE)
  do.call(Sys.setenv,as.list(setNames(c(rep("1",5),"-j1"),thread_vars)))
  cache_dir <- file.path(tempdir(),"hpcdp_cpp_cache")
  dir.create(cache_dir,showWarnings=FALSE)
  cpp_env <- new.env(parent=globalenv())
  for (f in cpp_files) Rcpp::sourceCpp(f,env=cpp_env,cacheDir=cache_dir,
    rebuild=FALSE,showOutput=FALSE)
  message(sprintf("%d tasks; %d workers; output: %s",
    length(tasks),n_workers,run_dir))
  cl <- parallel::makePSOCKcluster(n_workers, useXDR=FALSE,
    rscript_args="--vanilla", outfile=file.path(run_dir,"workers.log"))
  on.exit(try(parallel::stopCluster(cl),silent=TRUE),add=TRUE)
  worker_init <- function(core,lib_paths,cpp_files,cache_dir,setup_code,values,rep_code) {
    if (!is.null(core)) {
      command <- sprintf(paste0("$p=Get-Process -Id %d; ",
        "$p.ProcessorAffinity=[IntPtr]%.0f; $p.PriorityClass='BelowNormal'"),
        Sys.getpid(),2^core)
      status <- system2("powershell.exe",c("-NoProfile","-NonInteractive",
        "-WindowStyle","Hidden","-Command",shQuote(command)))
      if (status!=0L) stop("Cannot set the requested worker affinity.")
    }
    .libPaths(lib_paths)
    for (p in c("Rcpp","RcppArmadillo","mclust","mcclust","mcclust.ext","mvtnorm"))
      suppressPackageStartupMessages(library(p,character.only=TRUE))
    for (f in cpp_files) Rcpp::sourceCpp(f,env=.GlobalEnv,cacheDir=cache_dir,
      rebuild=FALSE,showOutput=FALSE)
    stopifnot(exists("gibbs_markov_multivariate",envir=.GlobalEnv,mode="function"),
      exists("gibbs_markov_multivariate_pcdp",envir=.GlobalEnv,mode="function"),
      exists("gibbs_hdp_multivariate_sim",envir=.GlobalEnv,mode="function"))
    eval(setup_code,.GlobalEnv)
    list2env(values,.GlobalEnv)
    assign("rep_code",rep_code,.GlobalEnv)
    RNGkind("Mersenne-Twister","Inversion","Rejection")
    Sys.getpid()
  }
  environment(worker_init) <- baseenv()
  for (i in seq_along(cl)) parallel::clusterCall(cl[i],worker_init,
    if (is.null(worker_cores)) NULL else worker_cores[i], .libPaths(),
    cpp_files,cache_dir,setup_code,values,rep_code)
  run_one <- function(task) {
    tryCatch({
      e <- list2env(task,parent=.GlobalEnv)
      e$nj <- c(task$n1,get("n2",.GlobalEnv)); e$n <- sum(e$nj)
      e$ix1 <- seq_len(e$nj[1]); e$ix2 <- e$nj[1]+seq_len(e$nj[2])
      e$idx_groups <- list(e$ix1,e$ix2)
      e$ari_results <- NULL
      message(sprintf("START task=%d, n1=%d, d2=%d, pid=%d",
        task$id,task$n1,task$d2,Sys.getpid()))
      eval(get("rep_code",.GlobalEnv),e)
      result <- list(task=task,ari=e$ari_results)
      path <- file.path(get("checkpoint_dir",.GlobalEnv),sprintf("task_%03d.rds",task$id))
      temporary <- paste0(path,".",Sys.getpid(),".tmp")
      saveRDS(result,temporary,compress=FALSE)
      if (!file.rename(temporary,path)) stop("Checkpoint rename failed: ",path)
      message(sprintf("DONE task=%d",task$id))
      result
    },error=function(err) list(task=task,error=conditionMessage(err)))
  }
  # Do not serialize this manager's environment (which includes native pointers).
  environment(run_one) <- baseenv()
  parallel::clusterExport(cl,"checkpoint_dir",envir=environment())

  existing <- lapply(tasks,function(task) {
    path <- file.path(checkpoint_dir,sprintf("task_%03d.rds",task$id))
    if (!file.exists(path)) return(NULL)
    x <- tryCatch(readRDS(path),error=function(e) NULL)
    if (is.null(x) || !identical(x$task,task) || is.null(x$ari))
      stop("Invalid checkpoint: ",path)
    x
  })
  pending <- tasks[vapply(existing,is.null,logical(1))]
  message(sprintf("%d complete; %d pending. Progress: %s",
    length(tasks)-length(pending),length(pending),file.path(run_dir,"workers.log")))
  results <- parallel::parLapplyLB(cl,pending,run_one,chunk.size=1L)
  results <- c(Filter(Negate(is.null),existing),results)
  results <- results[order(vapply(results,function(x) x$task$id,integer(1)))]
  failed <- vapply(results,function(x) !is.null(x$error),logical(1))
  good <- results[!failed]
  if (length(good)) {
    ari_results <- do.call(rbind,lapply(good,`[[`,"ari"))
    write.csv(ari_results,file.path(run_dir,"ARI_all_replications.csv"),row.names=FALSE)
  }
  if (any(failed)) stop("Tasks failed (completed tasks are checkpointed): ",
    paste(vapply(results[failed],function(x) paste0(x$task$id,": ",x$error),character(1)),collapse="; "))
  ari_summary <- aggregate(ARI~n1+n2+d1+d2+method+group+view,data=ari_results,
    FUN=function(x) c(mean=mean(x),sd=sd(x),n=length(x)))
  ari_summary <- do.call(data.frame,ari_summary)
  write.csv(ari_summary,file.path(run_dir,"ARI_summary.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(run_dir,"sessionInfo.txt"))
  message("Saved in: ",run_dir)
  invisible(run_dir)
}
hpcdp_parallel_main()
