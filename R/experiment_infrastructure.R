# Experiment-level data infrastructure ----------------------------------------

.pheno_as_df <- function(x) {
  if (is.null(x)) return(data.frame(stringsAsFactors = FALSE))
  if (is.data.frame(x)) return(x)
  as.data.frame(x, stringsAsFactors = FALSE)
}

.pheno_id <- function(prefix = "id") {
  paste0(prefix, "_", substr(digest::digest(paste(Sys.time(), stats::runif(1)), algo = "sha256"), 1, 12))
}

.pheno_norm_path <- function(path, mustWork = FALSE) {
  normalizePath(path, winslash = "/", mustWork = mustWork)
}

.pheno_rel_path <- function(path, root) {
  p <- .pheno_norm_path(path, FALSE); r <- sub("/$", "", .pheno_norm_path(root, FALSE))
  if (startsWith(p, paste0(r, "/"))) substring(p, nchar(r) + 2L) else p
}

#' Create an experiment-level phenotyping object
#'
#' `pheno_experiment()` is the 0.5.0 container above projects, acquisitions,
#' phenotypes, longitudinal series, files, registries, and provenance. It is
#' deliberately lightweight: large tables may remain external in Parquet or
#' DuckDB and be referenced by the experiment manifest.
#'
#' @param study Study identifier.
#' @param title Human-readable title.
#' @param root Optional experiment root directory.
#' @param metadata Named list of general metadata.
#' @param design Optional experimental-design table.
#' @param tables Named list of in-memory tables.
#' @param schema_version Internal experiment schema version.
#' @return A `pheno_experiment`.
#' @export
#' @examples
#' pheno_experiment("soybean_drought", "Soybean drought imaging")
#' pheno_experiment("maize_n", root = tempdir(), metadata = list(year = 2026))
#' pheno_experiment("bean_disease", design = data.frame(plot=1:3,trt=c("A","B","C")))
pheno_experiment <- function(study, title = study, root = NULL, metadata = list(),
                             design = NULL, tables = list(), schema_version = "0.5") {
  stopifnot(is.character(study), length(study) == 1L, nzchar(study))
  if (!is.null(root)) root <- .pheno_norm_path(root, FALSE)
  structure(list(
    experiment_id = .pheno_id("exp"), study = study, title = title, root = root,
    schema_version = schema_version, metadata = metadata, design = design,
    tables = tables, files = data.frame(), variables = data.frame(),
    germplasm = data.frame(), locations = data.frame(), sensors = data.frame(),
    protocols = data.frame(), people = data.frame(), licenses = data.frame(),
    access = list(policy = "private"), lineage = data.frame(),
    provenance = list(created = format(Sys.time(), tz="UTC", usetz=TRUE),
                      R = R.version.string,
                      package = tryCatch(as.character(utils::packageVersion("OmniPhenoR")),
                                         error=function(e) "development"))
  ), class = "pheno_experiment")
}

#' @rdname pheno-print-core
#' @export
print.pheno_experiment <- function(x, ...) {
  cat("<pheno_experiment>", x$study, "\n")
  cat("  id:", x$experiment_id, " schema:", x$schema_version, "\n")
  cat("  tables:", length(x$tables), " files:", nrow(x$files), "\n")
  cat("  variables:", nrow(x$variables), " germplasm:", nrow(x$germplasm), "\n")
  invisible(x)
}

#' Convert a legacy project to an experiment
#' @param x `pheno_project` or `pheno_experiment`.
#' @param root Optional replacement root.
#' @return `pheno_experiment`.
#' @export
#' @examples
#' pheno_as_experiment(pheno_project("demo"))
#' pheno_as_experiment(pheno_project("demo", metadata=list(year=2026)))
#' pheno_as_experiment(pheno_experiment("already"))
pheno_as_experiment <- function(x, root = NULL) {
  if (inherits(x, "pheno_experiment")) return(x)
  if (!inherits(x, "pheno_project")) stop("x must be pheno_project or pheno_experiment.", call.=FALSE)
  e <- pheno_experiment(x$study, root = root %||% x$root, metadata = x$metadata, design = x$design)
  e$tables$results <- x$results
  e$provenance$converted_from <- "pheno_project"
  e
}

#' Create or open an experiment catalog
#'
#' @param root Catalog directory.
#' @param create Create the directory/index when absent.
#' @return A `pheno_catalog`.
#' @export
#' @examples
#' c1 <- pheno_catalog(file.path(tempdir(), "pheno_catalog_demo"))
#' c2 <- pheno_catalog(file.path(tempdir(), "pheno_catalog_demo"), create=TRUE)
#' pheno_catalog_summary(c1)
pheno_catalog <- function(root, create = TRUE) {
  root <- .pheno_norm_path(root, FALSE)
  if (create && !dir.exists(root)) dir.create(root, recursive=TRUE)
  index <- file.path(root, "catalog.csv")
  if (create && !file.exists(index)) utils::write.csv(data.frame(
    experiment_id=character(), study=character(), title=character(), root=character(),
    schema_version=character(), updated=character(), stringsAsFactors=FALSE), index, row.names=FALSE)
  structure(list(root=root, index=index), class="pheno_catalog")
}

#' Add an experiment to a catalog
#' @param catalog `pheno_catalog`.
#' @param experiment `pheno_experiment`.
#' @param replace Replace an existing experiment id.
#' @return Updated catalog invisibly.
#' @export
#' @examples
#' c <- pheno_catalog(file.path(tempdir(),"cat_add")); e<-pheno_experiment("s1",root=tempdir())
#' pheno_catalog_add(c,e)
#' pheno_catalog_find(c,study="s1")
#' pheno_catalog_summary(c)
pheno_catalog_add <- function(catalog, experiment, replace = TRUE) {
  if (!inherits(catalog,"pheno_catalog") || !inherits(experiment,"pheno_experiment")) stop("Invalid catalog/experiment.",call.=FALSE)
  x <- utils::read.csv(catalog$index, stringsAsFactors=FALSE)
  if (replace) x <- x[x$experiment_id != experiment$experiment_id,,drop=FALSE]
  row <- data.frame(experiment_id=experiment$experiment_id, study=experiment$study,
                    title=experiment$title, root=experiment$root %||% "",
                    schema_version=experiment$schema_version,
                    updated=format(Sys.time(),tz="UTC",usetz=TRUE),stringsAsFactors=FALSE)
  utils::write.csv(rbind(x,row), catalog$index, row.names=FALSE)
  invisible(catalog)
}

#' Find experiments in a catalog
#' @param catalog `pheno_catalog`.
#' @param study,title Optional regular-expression filters.
#' @return Tibble.
#' @export
#' @examples
#' c<-pheno_catalog(file.path(tempdir(),"cat_find")); pheno_catalog_find(c)
#' pheno_catalog_find(c,study="soy")
#' pheno_catalog_find(c,title="drought")
pheno_catalog_find <- function(catalog, study = NULL, title = NULL) {
  x<-utils::read.csv(catalog$index,stringsAsFactors=FALSE)
  if(!is.null(study))x<-x[grepl(study,x$study,ignore.case=TRUE),,drop=FALSE]
  if(!is.null(title))x<-x[grepl(title,x$title,ignore.case=TRUE),,drop=FALSE]
  tibble::as_tibble(x)
}

#' Summarize an experiment catalog
#' @param catalog `pheno_catalog`.
#' @return One-row tibble.
#' @export
#' @examples
#' c<-pheno_catalog(file.path(tempdir(),"cat_sum")); pheno_catalog_summary(c)
#' pheno_catalog_summary(pheno_catalog(file.path(tempdir(),"cat_sum2")))
#' pheno_catalog_find(c)
pheno_catalog_summary <- function(catalog) {
  x<-utils::read.csv(catalog$index,stringsAsFactors=FALSE)
  tibble::tibble(experiments=nrow(x),schema_versions=paste(sort(unique(x$schema_version)),collapse=", "),root=catalog$root)
}

#' Compute SHA-256 checksums
#' @param paths File paths.
#' @return Tibble with file, size, and SHA-256.
#' @export
#' @examples
#' f<-tempfile();writeLines("phenotype",f);pheno_checksum(f)
#' f2<-tempfile();writeLines("image",f2);pheno_checksum(c(f,f2))
#' pheno_checksum(character())
pheno_checksum <- function(paths) {
  paths<-as.character(paths)
  if(!length(paths))return(tibble::tibble(path=character(),size=numeric(),sha256=character()))
  ok<-file.exists(paths)
  tibble::tibble(path=paths,size=ifelse(ok,file.info(paths)$size,NA_real_),
                 sha256=vapply(seq_along(paths),function(i)if(ok[i])digest::digest(file=paths[i],algo="sha256",serialize=FALSE)else NA_character_,character(1)))
}

#' Register experiment files with portable paths and checksums
#' @param experiment `pheno_experiment`.
#' @param paths Files to register.
#' @param type Semantic file type.
#' @param acquisition_id Optional acquisition identifier.
#' @param license Optional license id.
#' @return Updated experiment.
#' @export
#' @examples
#' f<-tempfile(fileext=".csv");writeLines("x,y\n1,2",f);e<-pheno_experiment("demo",root=tempdir())
#' e<-pheno_file_register(e,f,type="phenotype_table");e$files
#' pheno_file_info(e)
pheno_file_register <- function(experiment, paths, type="data", acquisition_id=NA_character_, license=NA_character_) {
  if(!inherits(experiment,"pheno_experiment"))stop("experiment must be pheno_experiment.",call.=FALSE)
  ck<-pheno_checksum(paths);root<-experiment$root
  rel<-if(is.null(root))ck$path else vapply(ck$path,.pheno_rel_path,character(1),root=root)
  add<-data.frame(file_id=vapply(seq_along(paths),function(i).pheno_id("file"),character(1)),
                  path=rel,type=type,format=tolower(tools::file_ext(paths)),size=ck$size,sha256=ck$sha256,
                  acquisition_id=acquisition_id,license=license,registered=format(Sys.time(),tz="UTC",usetz=TRUE),
                  stringsAsFactors=FALSE)
  experiment$files<-rbind(.pheno_as_df(experiment$files),add);experiment
}

#' Inspect registered files
#' @param experiment `pheno_experiment`.
#' @param type Optional file-type filter.
#' @return Tibble.
#' @export
#' @examples
#' e<-pheno_experiment("demo");pheno_file_info(e)
#' pheno_file_info(e,type="image")
#' nrow(pheno_file_info(e))
pheno_file_info <- function(experiment,type=NULL){x<-.pheno_as_df(experiment$files);if(!is.null(type)&&nrow(x))x<-x[x$type%in%type,,drop=FALSE];tibble::as_tibble(x)}

#' Relocate an experiment root without rewriting relative paths
#' @param experiment `pheno_experiment`.
#' @param root New root.
#' @return Updated experiment.
#' @export
#' @examples
#' e<-pheno_experiment("demo",root=tempdir());pheno_relocate(e,tempdir())
#' pheno_relocate(e,file.path(tempdir(),"moved"))$root
#' inherits(pheno_relocate(e,tempdir()),"pheno_experiment")
pheno_relocate <- function(experiment,root){experiment$root<-.pheno_norm_path(root,FALSE);experiment$provenance$relocated<-format(Sys.time(),tz="UTC",usetz=TRUE);experiment}

#' Create a file-integrity manifest
#' @param experiment `pheno_experiment`.
#' @param output Optional CSV file.
#' @param refresh Recalculate checksums from current files.
#' @return Manifest tibble.
#' @export
#' @examples
#' e<-pheno_experiment("demo");pheno_manifest(e)
#' out<-tempfile(fileext=".csv");pheno_manifest(e,out);file.exists(out)
#' pheno_manifest(e,refresh=FALSE)
pheno_manifest <- function(experiment,output=NULL,refresh=FALSE){
  x<-.pheno_as_df(experiment$files)
  if(refresh&&nrow(x)&&!is.null(experiment$root)){
    full<-ifelse(grepl("^([A-Za-z]:|/)",x$path),x$path,file.path(experiment$root,x$path));ck<-pheno_checksum(full);x$size<-ck$size;x$sha256<-ck$sha256}
  if(!is.null(output))utils::write.csv(x,output,row.names=FALSE);tibble::as_tibble(x)
}

#' Verify an experiment manifest
#' @param experiment `pheno_experiment`.
#' @return Tibble with existence and checksum status.
#' @export
#' @examples
#' e<-pheno_experiment("demo");pheno_verify_manifest(e)
#' f<-tempfile();writeLines("x",f)
#' e<-pheno_file_register(pheno_experiment("d",root=tempdir()),f)
#' pheno_verify_manifest(e)
#' all(c("exists","checksum_ok")%in%names(pheno_verify_manifest(e)))
pheno_verify_manifest <- function(experiment){
  x<-.pheno_as_df(experiment$files);if(!nrow(x))return(tibble::tibble(file_id=character(),exists=logical(),checksum_ok=logical()))
  full<-ifelse(grepl("^([A-Za-z]:|/)",x$path),x$path,file.path(experiment$root%||%"",x$path));ex<-file.exists(full);now<-rep(NA_character_,length(full));now[ex]<-pheno_checksum(full[ex])$sha256
  tibble::tibble(file_id=x$file_id,path=x$path,exists=ex,checksum_ok=ex & now==x$sha256,current_sha256=now,registered_sha256=x$sha256)
}

#' Describe a storage backend
#' @param backend One of `memory`, `rds`, `csv`, `parquet`, or `duckdb`.
#' @param root Optional storage root.
#' @return `pheno_storage`.
#' @export
#' @examples
#' pheno_storage("memory")
#' pheno_storage("parquet",tempdir())
#' pheno_storage("duckdb",tempdir())
pheno_storage <- function(backend=c("memory","rds","csv","parquet","duckdb"),root=NULL){backend<-match.arg(backend);structure(list(backend=backend,root=root),class="pheno_storage")}

#' Write a phenotype table using an explicit backend
#' @param x Data frame.
#' @param path Output path.
#' @param backend `rds`, `csv`, or `parquet`.
#' @return Path invisibly.
#' @export
#' @examples
#' p<-tempfile(fileext=".rds");pheno_table_write(data.frame(x=1:3),p,"rds")
#' p2<-tempfile(fileext=".csv");pheno_table_write(data.frame(x=1:3),p2,"csv")
#' if (requireNamespace("arrow", quietly = TRUE))
#'   pheno_table_write(data.frame(x=1:3),tempfile(fileext=".parquet"),"parquet")
pheno_table_write <- function(x,path,backend=c("rds","csv","parquet")){
  backend<-match.arg(backend);if(backend=="rds")saveRDS(x,path)else if(backend=="csv")utils::write.csv(x,path,row.names=FALSE)else{if(!requireNamespace("arrow",quietly=TRUE))stop("Optional package 'arrow' is required.",call.=FALSE);arrow::write_parquet(x,path)};invisible(path)
}

#' Read a phenotype table
#' @param path Input path.
#' @param backend `rds`, `csv`, or `parquet`.
#' @return Data frame/table.
#' @export
#' @examples
#' p<-tempfile(fileext=".rds");saveRDS(data.frame(x=1:3),p);pheno_table_read(p,"rds")
#' p2<-tempfile(fileext=".csv");utils::write.csv(data.frame(x=1:3),p2,row.names=FALSE)
#' pheno_table_read(p2,"csv")
#' if (requireNamespace("arrow", quietly = TRUE)) {
#'   pp<-tempfile(fileext=".parquet")
#'   pheno_table_write(data.frame(x=1:3),pp,"parquet"); pheno_table_read(pp,"parquet")
#' }
pheno_table_read <- function(path,backend=c("rds","csv","parquet")){
  backend<-match.arg(backend);if(backend=="rds")readRDS(path)else if(backend=="csv")utils::read.csv(path,stringsAsFactors=FALSE)else{if(!requireNamespace("arrow",quietly=TRUE))stop("Optional package 'arrow' is required.",call.=FALSE);arrow::read_parquet(path)}
}

#' Open an optional DuckDB connection
#' @param path Database path or `:memory:`.
#' @param read_only Open read-only.
#' @return DBI connection.
#' @export
#' @examples
#' if (requireNamespace("duckdb", quietly = TRUE) &&
#'     requireNamespace("DBI", quietly = TRUE)) {
#'   con <- pheno_db(":memory:"); DBI::dbDisconnect(con, shutdown=TRUE)
#'   con <- pheno_db(tempfile(fileext=".duckdb"))
#'   DBI::dbDisconnect(con, shutdown=TRUE)
#'   con <- pheno_db(":memory:", read_only=FALSE)
#'   DBI::dbDisconnect(con, shutdown=TRUE)
#' }
pheno_db <- function(path=":memory:",read_only=FALSE){if(!requireNamespace("duckdb",quietly=TRUE)||!requireNamespace("DBI",quietly=TRUE))stop("Optional packages 'duckdb' and 'DBI' are required.",call.=FALSE);DBI::dbConnect(duckdb::duckdb(),dbdir=path,read_only=read_only)}

#' Query a phenotype table with simple filters
#' @param x Data frame or `pheno_experiment`.
#' @param table Experiment table name when `x` is an experiment.
#' @param ... Named equality filters.
#' @return Tibble.
#' @export
#' @examples
#' d<-data.frame(trt=c("A","A","B"),value=1:3);pheno_query(d,trt="A")
#' e<-pheno_experiment("d",tables=list(traits=d));pheno_query(e,"traits",trt="B")
#' pheno_query(d)
pheno_query <- function(x,table=NULL,...){if(inherits(x,"pheno_experiment")){if(is.null(table)||is.null(x$tables[[table]]))stop("Unknown experiment table.",call.=FALSE);x<-x$tables[[table]]};x<-as.data.frame(x);flt<-list(...);for(n in names(flt))x<-x[x[[n]]%in%flt[[n]],,drop=FALSE];tibble::as_tibble(x)}

#' Register data lineage
#' @param experiment `pheno_experiment`.
#' @param input_id,output_id Registered file/object identifiers.
#' @param operation Operation label.
#' @param details Optional details.
#' @return Updated experiment.
#' @export
#' @examples
#' e<-pheno_experiment("demo");e<-pheno_lineage_add(e,"raw1","mask1","segmentation");e$lineage
#' e<-pheno_lineage_add(e,"mask1","traits1","morphology",details="v1");nrow(e$lineage)
#' pheno_lineage(e)
pheno_lineage_add <- function(experiment,input_id,output_id,operation,details=""){
  row<-data.frame(input_id=input_id,output_id=output_id,operation=operation,details=details,timestamp=format(Sys.time(),tz="UTC",usetz=TRUE),stringsAsFactors=FALSE);experiment$lineage<-rbind(.pheno_as_df(experiment$lineage),row);experiment
}

#' Inspect data lineage
#' @param experiment `pheno_experiment`.
#' @param id Optional input/output id filter.
#' @return Tibble.
#' @export
#' @examples
#' e<-pheno_experiment("d");pheno_lineage(e)
#' e<-pheno_lineage_add(e,"a","b","segment");pheno_lineage(e,"a")
#' nrow(pheno_lineage(e))
pheno_lineage <- function(experiment,id=NULL){x<-.pheno_as_df(experiment$lineage);if(!is.null(id)&&nrow(x))x<-x[x$input_id==id|x$output_id==id,,drop=FALSE];tibble::as_tibble(x)}

#' Validate a tabular schema
#' @param data Data frame.
#' @param schema Named list mapping columns to `character`, `numeric`, `integer`, `logical`, or `Date`.
#' @param required Required column names.
#' @return Diagnostic tibble.
#' @export
#' @examples
#' pheno_schema_validate(data.frame(id="a",value=1),
#'   list(id="character",value="numeric"),c("id","value"))
#' pheno_schema_validate(data.frame(id="a"),list(id="character",value="numeric"),"value")
#' pheno_schema_validate(data.frame(day=as.Date("2026-01-01")),list(day="Date"))
pheno_schema_validate <- function(data,schema,required=names(schema)){
  rows<-lapply(names(schema),function(n){present<-n%in%names(data);actual<-if(present)class(data[[n]])[1]else NA_character_;expected<-schema[[n]];ok<-present&&((expected=="numeric"&&is.numeric(data[[n]]))||(expected=="integer"&&is.integer(data[[n]]))||(expected=="character"&&is.character(data[[n]]))||(expected=="logical"&&is.logical(data[[n]]))||(expected=="Date"&&inherits(data[[n]],"Date")));data.frame(field=n,required=n%in%required,present=present,expected=expected,actual=actual,valid=ok||(!present&&!(n%in%required)),stringsAsFactors=FALSE)});tibble::as_tibble(do.call(rbind,rows))
}

#' Remove an experiment from a catalog
#' @param catalog `pheno_catalog`.
#' @param experiment_id Experiment id.
#' @return Catalog invisibly.
#' @export
#' @examples
#' c<-pheno_catalog(file.path(tempdir(),"cat_remove"));pheno_catalog_remove(c,"missing")
#' pheno_catalog_find(c)
#' pheno_catalog_summary(c)
pheno_catalog_remove <- function(catalog,experiment_id){x<-utils::read.csv(catalog$index,stringsAsFactors=FALSE);x<-x[x$experiment_id!=experiment_id,,drop=FALSE];utils::write.csv(x,catalog$index,row.names=FALSE);invisible(catalog)}

#' Verify registered files
#' @param experiment `pheno_experiment`.
#' @return Manifest verification tibble.
#' @export
#' @examples
#' pheno_file_verify(pheno_experiment("demo"))
#' e<-pheno_experiment("demo");nrow(pheno_file_verify(e))
#' names(pheno_file_verify(e))
pheno_file_verify <- function(experiment) pheno_verify_manifest(experiment)

#' Create a schema definition
#' @param fields Named character vector/list of expected types.
#' @param required Required fields.
#' @param version Schema version.
#' @return `pheno_schema`.
#' @export
#' @examples
#' pheno_schema(c(id="character",value="numeric"))
#' pheno_schema(c(id="character",day="numeric"),required="id")
#' pheno_schema(c(date="Date"),version="1")
pheno_schema <- function(fields,required=names(fields),version="1"){structure(list(fields=as.list(fields),required=required,version=version),class="pheno_schema")}

#' Migrate experiment schema metadata
#'
#' This function performs conservative metadata-level migrations only. Future
#' releases can add explicit data transformations by source/target version.
#'
#' @param experiment `pheno_experiment`.
#' @param to Target schema version.
#' @return Updated experiment.
#' @export
#' @examples
#' pheno_migrate(pheno_experiment("demo"),"0.5")
#' pheno_migrate(pheno_experiment("demo"),"0.6")$schema_version
#' inherits(pheno_migrate(pheno_experiment("demo"),"0.5"),"pheno_experiment")
pheno_migrate <- function(experiment,to="0.5"){from<-experiment$schema_version;experiment$schema_version<-to;experiment$provenance$migrations<-c(experiment$provenance$migrations%||%list(),list(list(from=from,to=to,time=format(Sys.time(),tz="UTC",usetz=TRUE))));experiment}

#' Open a large external dataset
#' @param path Dataset path.
#' @param backend `parquet` or `csv`.
#' @return Arrow Dataset when available or an in-memory data frame.
#' @export
#' @examples
#' p<-tempfile(fileext=".csv")
#' utils::write.csv(data.frame(x=1:3),p,row.names=FALSE)
#' pheno_dataset(p,"csv")
#' if (requireNamespace("arrow", quietly = TRUE)) {
#'   pp<-tempfile(fileext=".parquet")
#'   pheno_table_write(data.frame(x=1:3),pp,"parquet")
#'   pheno_dataset(pp,"parquet")
#' }
pheno_dataset <- function(path,backend=c("parquet","csv")){backend<-match.arg(backend);if(backend=="csv")return(utils::read.csv(path,stringsAsFactors=FALSE));if(!requireNamespace("arrow",quietly=TRUE))stop("Optional package 'arrow' is required.",call.=FALSE);arrow::open_dataset(path,format="parquet")}

#' Register an R table with DuckDB
#' @param con DBI connection.
#' @param name Table name.
#' @param data Data frame.
#' @param overwrite Overwrite existing table.
#' @return `TRUE` invisibly.
#' @export
#' @examples
#' if (requireNamespace("duckdb", quietly = TRUE) &&
#'     requireNamespace("DBI", quietly = TRUE)) {
#'   con<-pheno_db()
#'   pheno_db_register(con,"traits",data.frame(x=1:3))
#'   pheno_db_register(con,"traits",data.frame(x=1:3),overwrite=TRUE)
#'   pheno_db_query(con,"SELECT * FROM traits")
#'   DBI::dbDisconnect(con,shutdown=TRUE)
#' }
pheno_db_register <- function(con,name,data,overwrite=TRUE){if(!requireNamespace("DBI",quietly=TRUE))stop("DBI required.",call.=FALSE);DBI::dbWriteTable(con,name,data,overwrite=overwrite);invisible(TRUE)}

#' Query DuckDB/DBI connection
#' @param con DBI connection.
#' @param sql SQL query.
#' @return Tibble.
#' @export
#' @examples
#' if (requireNamespace("duckdb", quietly = TRUE) &&
#'     requireNamespace("DBI", quietly = TRUE)) {
#'   con<-pheno_db()
#'   pheno_db_register(con,"traits",data.frame(x=1:3))
#'   pheno_db_query(con,"SELECT 1 AS x")
#'   pheno_db_query(con,"SELECT COUNT(*) AS n FROM traits")
#'   pheno_db_query(con,"SELECT * FROM traits LIMIT 5")
#'   DBI::dbDisconnect(con,shutdown=TRUE)
#' }
pheno_db_query <- function(con,sql){if(!requireNamespace("DBI",quietly=TRUE))stop("DBI required.",call.=FALSE);tibble::as_tibble(DBI::dbGetQuery(con,sql))}
