# MIAPPE and BrAPI interoperability -------------------------------------------

#' MIAPPE 1.2 core mapping used by OmniPhenoR
#'
#' The mapping is intentionally a focused interoperability layer rather than a
#' claim to reproduce every field of the MIAPPE standard. Release validation
#' should compare this table to the current official MIAPPE 1.2 checklist.
#'
#' @return Tibble of sections, fields, requirement level, and OmniPhenoR source.
#' @export
#' @references
#' Papoutsoglou EA et al. (2020). Enabling reusability of plant phenomic
#' datasets with MIAPPE 1.1. New Phytologist 227:260-273.
#' doi:10.1111/nph.16544. Current checklist version: MIAPPE 1.2.
#' @examples
#' pheno_miappe_mapping()
#' subset(pheno_miappe_mapping(), requirement=="required")
#' subset(pheno_miappe_mapping(), section=="Observed variable")
pheno_miappe_mapping <- function(){
  tibble::tribble(
    ~section,~field,~requirement,~source,
    "Investigation","Investigation unique ID","required","experiment_id",
    "Investigation","Investigation title","required","title",
    "Investigation","Investigation description","recommended","metadata.description",
    "Study","Study unique ID","required","study",
    "Study","Study start date","recommended","metadata.start_date",
    "Study","Study end date","recommended","metadata.end_date",
    "Study","Study type","recommended","metadata.study_type",
    "Person","Person name","recommended","people.name",
    "Person","Person ORCID","recommended","people.orcid",
    "Location","Location name","required","locations.name",
    "Location","Location latitude","recommended","locations.latitude",
    "Location","Location longitude","recommended","locations.longitude",
    "Biological material","Biological material ID","required","germplasm.germplasm_id",
    "Biological material","Genus species","required","germplasm.species",
    "Observed variable","Variable ID","required","variables.variable_id",
    "Observed variable","Trait","required","variables.trait",
    "Observed variable","Method","required","variables.method",
    "Observed variable","Scale","required","variables.scale",
    "Observed variable","Unit","recommended","variables.unit",
    "Data file","Data file link","recommended","files.path"
  )
}

.pheno_get_source_value <- function(e, source){
  bits<-strsplit(source,"\\.")[[1]];x<-e
  for(b in bits){if(is.null(x[[b]]))return(NULL);x<-x[[b]]}
  x
}

#' Validate core MIAPPE-aligned metadata
#' @param experiment `pheno_experiment`.
#' @param strict If `TRUE`, recommended missing fields also make overall status incomplete.
#' @return List with field diagnostics and summary.
#' @export
#' @examples
#' e<-pheno_experiment("demo","Demo");pheno_miappe_validate(e)
#' e<-pheno_register(e,"germplasm",pheno_germplasm("g1","A","Zea mays"))
#' pheno_miappe_validate(e)$summary
#' pheno_miappe_validate(e,strict=TRUE)$fields
pheno_miappe_validate <- function(experiment,strict=FALSE){
  map<-pheno_miappe_mapping();present<-vapply(map$source,function(s){v<-.pheno_get_source_value(experiment,s);!is.null(v)&&length(v)>0&&any(!is.na(v)&nzchar(as.character(v)))},logical(1));fields<-map;fields$present<-present;fields$status<-ifelse(present,"present",ifelse(map$requirement=="required","missing_required","missing_recommended"));reqmiss<-sum(fields$status=="missing_required");recmiss<-sum(fields$status=="missing_recommended");list(fields=fields,summary=tibble::tibble(standard="MIAPPE",version="1.2",required_missing=reqmiss,recommended_missing=recmiss,complete=reqmiss==0&&(!strict||recmiss==0)))
}

#' Export MIAPPE-aligned experiment metadata
#'
#' @param experiment `pheno_experiment`.
#' @param path Optional output path.
#' @param format `list`, `json`, or `tsv`.
#' @return Export object or path invisibly.
#' @export
#' @examples
#' e<-pheno_experiment("demo","Demo");pheno_miappe_export(e,format="list")
#' p<-tempfile(fileext=".tsv");pheno_miappe_export(e,p,"tsv");file.exists(p)
#' if (requireNamespace("jsonlite", quietly = TRUE))
#'   pheno_miappe_export(e,tempfile(fileext=".json"),"json")
pheno_miappe_export <- function(experiment,path=NULL,format=c("list","json","tsv")){
  format<-match.arg(format);map<-pheno_miappe_mapping();value<-lapply(map$source,function(s).pheno_get_source_value(experiment,s));flat<-data.frame(section=map$section,field=map$field,requirement=map$requirement,value=vapply(value,function(v)if(is.null(v))""else paste(as.character(v),collapse=" | "),character(1)),stringsAsFactors=FALSE);obj<-list(standard="MIAPPE",version="1.2",experiment_id=experiment$experiment_id,fields=flat)
  if(format=="list")return(obj)
  if(is.null(path))stop("path is required for json/tsv export.",call.=FALSE)
  if(format=="tsv")utils::write.table(flat,path,sep="\t",row.names=FALSE,quote=TRUE) else {if(!requireNamespace("jsonlite",quietly=TRUE))stop("Optional package 'jsonlite' is required.",call.=FALSE);writeLines(jsonlite::toJSON(obj,auto_unbox=TRUE,pretty=TRUE),path)};invisible(path)
}

#' Import a MIAPPE-aligned export
#' @param x Object or path produced by `pheno_miappe_export`.
#' @return Minimal `pheno_experiment` retaining imported MIAPPE fields.
#' @export
#' @examples
#' x<-pheno_miappe_export(pheno_experiment("demo","Demo"),format="list");pheno_miappe_import(x)
#' p<-tempfile(fileext=".tsv")
#' pheno_miappe_export(pheno_experiment("demo"),p,"tsv")
#' pheno_miappe_import(p)
#' inherits(pheno_miappe_import(x),"pheno_experiment")
pheno_miappe_import <- function(x){
  if(is.character(x)&&length(x)==1&&file.exists(x)){if(grepl("\\.json$",x,ignore.case=TRUE)){if(!requireNamespace("jsonlite",quietly=TRUE))stop("jsonlite required.",call.=FALSE);z<-jsonlite::fromJSON(x);fields<-z$fields}else fields<-utils::read.delim(x,stringsAsFactors=FALSE)}else fields<-x$fields
  getv<-function(field){v<-fields$value[fields$field==field];if(length(v)&&!is.na(v[1])&&nzchar(v[1]))v[1]else NA_character_}
  study <- getv("Study unique ID"); if(is.na(study)) study <- "miappe_import"
  title <- getv("Investigation title"); if(is.na(title)) title <- "Imported MIAPPE"
  e<-pheno_experiment(study=study,title=title)
  desc <- getv("Investigation description"); if(!is.na(desc)) e$metadata$description <- desc
  loc <- getv("Location name"); if(!is.na(loc)) e <- pheno_register(e,"location",pheno_location("miappe_location",loc))
  gid <- getv("Biological material ID"); sp <- getv("Genus species"); if(!is.na(gid)||!is.na(sp)) e <- pheno_register(e,"germplasm",pheno_germplasm(ifelse(is.na(gid),"miappe_material",gid),ifelse(is.na(gid),"Imported material",gid),ifelse(is.na(sp),"unknown",sp)))
  vid <- getv("Variable ID"); trait <- getv("Trait"); method <- getv("Method"); scale <- getv("Scale"); unit <- getv("Unit"); if(!is.na(trait)&&!is.na(method)&&!is.na(scale)) e <- pheno_register(e,"variable",pheno_variable(ifelse(is.na(vid),"miappe_variable",vid),trait,method,scale,ifelse(is.na(unit),"unspecified",unit)))
  e$metadata$miappe_import<-fields;e$metadata$standards<-unique(c(e$metadata$standards%||%character(),"MIAPPE 1.2"));e$provenance$miappe_version<-"1.2";e
}

#' Report missing metadata before export
#' @param experiment `pheno_experiment`.
#' @param standard Currently `miappe`.
#' @return Diagnostic tibble.
#' @export
#' @examples
#' pheno_metadata_missing(pheno_experiment("demo"))
#' e<-pheno_experiment("demo")
#' e<-pheno_register(e,"variable",
#'   pheno_variable("v","height","ruler","continuous","cm"));pheno_metadata_missing(e)
#' subset(pheno_metadata_missing(e),requirement=="required")
pheno_metadata_missing <- function(experiment,standard="miappe"){if(tolower(standard)!="miappe")stop("Only MIAPPE mapping is currently implemented.",call.=FALSE);x<-pheno_miappe_validate(experiment)$fields;x[x$present==FALSE,c("section","field","requirement","source","status"),drop=FALSE]}

#' Configure a BrAPI client
#'
#' @param base_url BrAPI server base URL.
#' @param token Optional bearer token; preferably leave `NULL` and manage
#' credentials outside package objects. The token is never shown by
#' `print()` (it is reported only as `<redacted>`/`<none>`), but it is still
#' stored in the object, so `str()`/`dput()`/`saveRDS()` would expose it.
#' @param version BrAPI major/minor version.
#' @return `pheno_brapi`.
#' @export
#' @references
#' Selby P et al. (2019). BrAPI—an application programming interface for plant
#' breeding applications. Bioinformatics 35:4147-4155. doi:10.1093/bioinformatics/btz190.
#' Selby P et al. (2025). BrAPI v2: real-world applications for data integration
#' and collaboration. Database 2025:baaf048. doi:10.1093/database/baaf048.
#' @examples
#' pheno_brapi("https://example.org")
#' pheno_brapi("https://example.org","token",version="2.1")
#' pheno_brapi_status(pheno_brapi("https://example.org"))
pheno_brapi <- function(base_url,token=NULL,version="2.1"){structure(list(base_url=sub("/$","",base_url),token=token,version=version),class="pheno_brapi")}

#' @rdname pheno-print-core
#' @export
print.pheno_brapi <- function(x, ...) {
  # Never print the token (or credentials embedded in the URL): printing a
  # client in a log, report, or vignette must not leak the secret. Note this
  # only guards print(); str(), dput(), and saveRDS() still expose the
  # stored token, so prefer managing credentials outside the object.
  url <- x$base_url %||% "<missing>"
  url <- sub("[?#].*$", "", url)
  url <- sub("^([A-Za-z][A-Za-z0-9+.-]*://)[^/@]+@", "\\1<redacted>@", url)
  has_token <- !is.null(x$token) && length(x$token) > 0L &&
    any(nzchar(as.character(x$token)))
  cat("<pheno_brapi>\n")
  cat("  base_url:", url, "\n")
  cat("  version:", x$version %||% "<missing>", "\n")
  cat("  token:", if (has_token) "<redacted>" else "<none>", "\n")
  invisible(x)
}

#' Inspect a BrAPI client without network access
#' @param client `pheno_brapi`.
#' @return One-row tibble.
#' @export
#' @examples
#' pheno_brapi_status(pheno_brapi("https://example.org"))
#' pheno_brapi_status(pheno_brapi("https://example.org",version="2.1"))
#' pheno_brapi_status(pheno_brapi("https://example.org","secret"))$has_token
pheno_brapi_status <- function(client){tibble::tibble(base_url=client$base_url,version=client$version,has_token=!is.null(client$token),httr2_available=requireNamespace("httr2",quietly=TRUE))}

#' List prioritized BrAPI v2 capabilities
#' @param client Optional client.
#' @return Tibble of modules/entities/endpoints.
#' @export
#' @examples
#' pheno_brapi_capabilities()
#' subset(pheno_brapi_capabilities(),module=="Phenotyping")
#' pheno_brapi_capabilities(pheno_brapi("https://example.org"))
pheno_brapi_capabilities <- function(client=NULL){tibble::tribble(~module,~entity,~endpoint,~direction,
  "Core","Studies","/brapi/v2/studies","read/write",
  "Core","Locations","/brapi/v2/locations","read/write",
  "Germplasm","Germplasm","/brapi/v2/germplasm","read/write",
  "Phenotyping","ObservationUnits","/brapi/v2/observationunits","read/write",
  "Phenotyping","Observations","/brapi/v2/observations","read/write",
  "Phenotyping","ObservationVariables","/brapi/v2/variables","read/write",
  "Phenotyping","Traits","/brapi/v2/traits","read/write",
  "Phenotyping","Methods","/brapi/v2/methods","read/write",
  "Phenotyping","Scales","/brapi/v2/scales","read/write")}

#' Prepare or execute a BrAPI request
#'
#' Network access is opt-in. `dry_run=TRUE` is the default and is the mode used
#' in examples, tests, and vignettes.
#'
#' @param client `pheno_brapi`.
#' @param endpoint Endpoint path.
#' @param method HTTP verb.
#' @param body Optional request body.
#' @param dry_run Return request specification without network activity.
#' @return Request specification or parsed response.
#' @export
#' @examples
#' c<-pheno_brapi("https://example.org");pheno_brapi_call(c,"/brapi/v2/studies")
#' pheno_brapi_call(c,"/brapi/v2/observations","POST",body=list(observationDbId="x"))
#' # Live network call (not run in checks; needs a real BrAPI server):
#' \dontrun{pheno_brapi_call(c,"/brapi/v2/studies",dry_run=FALSE)}
pheno_brapi_call <- function(client,endpoint,method=c("GET","POST","PUT","DELETE"),body=NULL,dry_run=TRUE){method<-match.arg(method);spec<-list(url=paste0(client$base_url,endpoint),method=method,body=body,version=client$version,authenticated=!is.null(client$token));if(dry_run)return(structure(spec,class="pheno_brapi_request"));if(!requireNamespace("httr2",quietly=TRUE))stop("Optional package 'httr2' is required for network calls.",call.=FALSE);req<-httr2::request(spec$url);if(!is.null(client$token))req<-httr2::req_auth_bearer_token(req,client$token);if(!is.null(body))req<-httr2::req_body_json(req,body);req<-switch(method,GET=req,POST=httr2::req_method(req,"POST"),PUT=httr2::req_method(req,"PUT"),DELETE=httr2::req_method(req,"DELETE"));resp<-httr2::req_perform(req);httr2::resp_body_json(resp,simplifyVector=TRUE)}

#' Map an experiment to BrAPI payloads
#' @param experiment `pheno_experiment`.
#' @param dry_run Always `TRUE` unless the caller explicitly sends payloads.
#' @return Named list of BrAPI-like payloads.
#' @export
#' @examples
#' pheno_brapi_export(pheno_experiment("demo","Demo"))
#' e<-pheno_experiment("demo")
#' v<-pheno_variable("v","height","ruler","continuous","cm")
#' e<-pheno_register(e,"variable",v)
#' names(pheno_brapi_export(e))
pheno_brapi_export <- function(experiment,dry_run=TRUE){list(study=list(studyDbId=experiment$study,studyName=experiment$title),locations=experiment$locations,germplasm=experiment$germplasm,observationVariables=experiment$variables,observations=experiment$tables$observations%||%data.frame(),dry_run=dry_run)}

#' Import a frozen BrAPI fixture or response
#' @param x BrAPI-like list.
#' @return `pheno_experiment`.
#' @export
#' @examples
#' fx<-list(study=list(studyDbId="S1",studyName="Trial"),
#'   germplasm=data.frame(germplasmDbId="G1",germplasmName="Line"))
#' pheno_brapi_import(fx)
#' inherits(pheno_brapi_import(fx),"pheno_experiment")
#' pheno_brapi_import(list(study=list(studyDbId="S2")))$study
pheno_brapi_import <- function(x){s<-x$study%||%list();study<-s$studyDbId%||%"brapi_import";title<-s$studyName%||%"BrAPI import";e<-pheno_experiment(study=study,title=title);if(!is.null(x$germplasm)){g<-as.data.frame(x$germplasm,stringsAsFactors=FALSE);if(nrow(g)){id<-if("germplasmDbId"%in%names(g))g$germplasmDbId else seq_len(nrow(g));nm<-if("germplasmName"%in%names(g))g$germplasmName else as.character(id);e$germplasm<-data.frame(germplasm_id=id,name=nm,species=if("species"%in%names(g))g$species else NA_character_,accession=NA_character_,pedigree=NA_character_,stringsAsFactors=FALSE)}};if(!is.null(x$observationVariables)){v<-as.data.frame(x$observationVariables,stringsAsFactors=FALSE);if(nrow(v)){id<-if("observationVariableDbId"%in%names(v))v$observationVariableDbId else seq_len(nrow(v));nm<-if("observationVariableName"%in%names(v))v$observationVariableName else as.character(id);e$variables<-data.frame(variable_id=id,trait=nm,method=NA_character_,scale=NA_character_,unit=NA_character_,ontology=NA_character_,accession=NA_character_,stringsAsFactors=FALSE)}};e$metadata$brapi_source<-x;e$metadata$standards<-unique(c(e$metadata$standards%||%character(),"BrAPI v2"));e$provenance$brapi_version<-"2.x";e}
