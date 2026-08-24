# FAIR diagnostics, packaging, snapshots, and publication ---------------------

#' Diagnostic FAIR audit
#'
#' This is an evidence checklist, not a FAIR certification or universal score.
#'
#' @param experiment `pheno_experiment`.
#' @return Tibble of FAIR principle, evidence, status, and recommendation.
#' @export
#' @references
#' Wilkinson MD et al. (2016). The FAIR Guiding Principles for scientific data
#' management and stewardship. Scientific Data 3:160018.
#' doi:10.1038/sdata.2016.18.
#' @examples
#' pheno_fair_audit(pheno_experiment("demo"))
#' e<-pheno_experiment("demo");e$metadata$doi<-"10.x/demo";pheno_fair_audit(e)
#' subset(pheno_fair_audit(e),status!="pass")
pheno_fair_audit <- function(experiment){
  pid<-!is.null(experiment$metadata$doi)||!is.null(experiment$metadata$pid)
  rich<-length(experiment$metadata)>=3
  linked<-nrow(experiment$files)>0
  indexed<-!is.null(experiment$metadata$repository)
  protocol<-!is.null(experiment$metadata$access_url)||!is.null(experiment$metadata$repository)
  policy<-experiment$access$policy%||%"private"
  conditions<-experiment$access$conditions%||%""
  auth<-policy=="open" || (policy%in%c("restricted","private","embargoed") && nzchar(conditions))
  formal<-nrow(experiment$variables)>0
  vocab<-nrow(experiment$variables)>0&&"accession"%in%names(experiment$variables)&&any(!is.na(experiment$variables$accession)&nzchar(experiment$variables$accession))
  relations<-nrow(experiment$lineage)>0
  plural<-length(experiment$tables)>0||nrow(experiment$files)>0
  license<-nrow(experiment$licenses)>0
  prov<-length(experiment$provenance)>0
  community<-!is.null(experiment$metadata$standards)&&length(experiment$metadata$standards)>0
  tibble::tibble(principle=c("F1","F2","F3","F4","A1","A1.2","I1","I2","I3","R1","R1.1","R1.2","R1.3"),
    evidence=c(pid,rich,linked,indexed,protocol,auth,formal,vocab,relations,plural,license,prov,community),
    status=ifelse(c(pid,rich,linked,indexed,protocol,auth,formal,vocab,relations,plural,license,prov,community),"pass","incomplete"),
    recommendation=c("Assign a persistent identifier","Add rich study metadata","Link metadata to registered files","Register/index dataset in a repository","Document retrieval/access protocol","Document authentication/authorization if needed","Use machine-readable structured metadata","Use resolvable controlled vocabulary identifiers","Record qualified relations/lineage","Provide sufficient domain attributes","Declare explicit data usage license","Record detailed provenance","Use community standards such as MIAPPE/BrAPI where relevant"))
}

#' Audit common privacy and publication hazards
#' @param experiment `pheno_experiment`.
#' @return Diagnostic tibble.
#' @export
#' @examples
#' pheno_privacy_audit(pheno_experiment("demo"))
#' e<-pheno_experiment("demo",metadata=list(contact="name@example.org"));pheno_privacy_audit(e)
#' e<-pheno_experiment("demo",root="C:/Users/name/project");pheno_privacy_audit(e)
pheno_privacy_audit <- function(experiment){
  txt<-paste(utils::capture.output(utils::str(unclass(experiment),max.level=4)),collapse=" ")
  tibble::tibble(check=c("email","absolute_windows_path","absolute_unix_path","token_keyword","precise_coordinates"),
    detected=c(grepl("[[:alnum:]._%+-]+@[[:alnum:].-]+\\.[A-Za-z]{2,}",txt),grepl("[A-Za-z]:[/\\\\]",txt),grepl("(/home/|/Users/)",txt),grepl("token|secret|password",txt,ignore.case=TRUE),nrow(experiment$locations)>0&&any(is.finite(experiment$locations$latitude)&is.finite(experiment$locations$longitude))),
    action=c("Review whether personal contact should be public","Replace local absolute paths with relative paths","Replace local absolute paths with relative paths","Remove credentials from objects/files","Consider coordinate precision/privacy before publication"))
}

#' Publication readiness checklist
#' @param experiment `pheno_experiment`.
#' @return List of checks and overall readiness.
#' @export
#' @examples
#' pheno_publish_check(pheno_experiment("demo"))
#' e<-pheno_experiment("demo");e$licenses<-pheno_license("cc","CC BY 4.0")
#' pheno_publish_check(e)$ready
#' names(pheno_publish_check(e))
pheno_publish_check <- function(experiment){m<-pheno_miappe_validate(experiment)$summary;fair<-pheno_fair_audit(experiment);privacy<-pheno_privacy_audit(experiment);checks<-tibble::tibble(check=c("MIAPPE required metadata","FAIR license/provenance evidence","Manifest integrity","Privacy review"),pass=c(m$required_missing==0,all(fair$status[fair$principle%in%c("R1.1","R1.2")]=="pass"),all(pheno_verify_manifest(experiment)$checksum_ok%in%c(TRUE,NA)),!any(privacy$detected[privacy$check%in%c("absolute_windows_path","token_keyword")])),detail=c(paste(m$required_missing,"required fields missing"),paste(sum(fair$status=="incomplete"),"FAIR evidence items incomplete"),"Verify registered files","Review detected privacy items"));list(checks=checks,ready=all(checks$pass))}

#' Create an experiment snapshot
#' @param experiment `pheno_experiment`.
#' @param label Optional label.
#' @return `pheno_snapshot`.
#' @export
#' @examples
#' pheno_snapshot(pheno_experiment("demo"))
#' pheno_snapshot(pheno_experiment("demo"),"before_analysis")
#' s<-pheno_snapshot(pheno_experiment("demo"));s$study
pheno_snapshot <- function(experiment,label=format(Sys.time(),"%Y%m%dT%H%M%S")){man<-pheno_manifest(experiment,refresh=TRUE);structure(list(label=label,experiment_id=experiment$experiment_id,study=experiment$study,schema_version=experiment$schema_version,files=man,n_files=nrow(man),table_rows=vapply(experiment$tables,function(x)if(is.data.frame(x))nrow(x)else NA_integer_,integer(1)),created=format(Sys.time(),tz="UTC",usetz=TRUE)),class="pheno_snapshot")}

#' Compare experiment snapshots
#' @param old,new `pheno_snapshot` objects.
#' @return List of file and table differences.
#' @export
#' @examples
#' e<-pheno_experiment("demo");a<-pheno_snapshot(e,"a");b<-pheno_snapshot(e,"b");pheno_diff(a,b)
#' pheno_diff(a,b)$summary
#' names(pheno_diff(a,b))
pheno_diff <- function(old,new){of<-old$files;nf<-new$files;oid<-if(!is.null(of)&&"path"%in%names(of))of$path else character();nid<-if(!is.null(nf)&&"path"%in%names(nf))nf$path else character();changed<-intersect(oid,nid);chg<-changed[vapply(changed,function(id){i<-match(id,oid);j<-match(id,nid);!identical(of$sha256[i],nf$sha256[j])},logical(1))];list(summary=tibble::tibble(added=length(setdiff(nid,oid)),removed=length(setdiff(oid,nid)),changed=length(chg)),added=setdiff(nid,oid),removed=setdiff(oid,nid),changed=chg)}

#' Pack a portable research-data bundle
#' @param experiment `pheno_experiment`.
#' @param path Output directory.
#' @param profile metadata, analysis, archive, or complete.
#' @param overwrite Overwrite existing directory.
#' @return Output path invisibly.
#' @export
#' @examples
#' p<-file.path(tempdir(),"phenopack_demo")
#' pheno_pack(pheno_experiment("demo"),p,"metadata",overwrite=TRUE);dir.exists(p)
#' p2<-file.path(tempdir(),"phenopack_archive")
#' pheno_pack(pheno_experiment("demo"),p2,"archive",overwrite=TRUE)
#' list.files(p)
pheno_pack <- function(experiment,path,profile=c("metadata","analysis","archive","complete"),overwrite=FALSE){profile<-match.arg(profile);if(dir.exists(path)){if(!overwrite)stop("path exists; set overwrite=TRUE.",call.=FALSE);unlink(path,recursive=TRUE)};dir.create(path,recursive=TRUE);dir.create(file.path(path,"metadata"));dir.create(file.path(path,"tables"));saveRDS(experiment,file.path(path,"metadata","experiment.rds"));man<-pheno_manifest(experiment);utils::write.csv(man,file.path(path,"metadata","files.csv"),row.names=FALSE);if(nrow(man))writeLines(paste(man$sha256,man$path),file.path(path,"checksums.sha256"))else writeLines(character(),file.path(path,"checksums.sha256"));writeLines(pheno_dataset_readme(experiment),file.path(path,"README.md"));if(nrow(experiment$licenses))utils::write.csv(experiment$licenses,file.path(path,"metadata","licenses.csv"),row.names=FALSE);cit<-pheno_citation(experiment);cff<-c("cff-version: 1.2.0",paste0("title: ",dQuote(cit$title)),"type: dataset",paste0("message: ",dQuote("Please cite this dataset using the metadata supplied by the authors.")));if(!is.na(cit$doi))cff<-c(cff,paste0("doi: ",cit$doi));writeLines(cff,file.path(path,"CITATION.cff"));if(profile%in%c("analysis","archive","complete"))for(n in names(experiment$tables))if(is.data.frame(experiment$tables[[n]]))saveRDS(experiment$tables[[n]],file.path(path,"tables",paste0(n,".rds")));if(profile%in%c("archive","complete"))writeLines(pheno_reproducibility_bundle(experiment,format="text"),file.path(path,"metadata","provenance.txt"));if(profile=="complete"&&nrow(experiment$files)){dir.create(file.path(path,"files"));for(i in seq_len(nrow(experiment$files))){src<-experiment$files$path[i];if(!grepl("^([A-Za-z]:|/)",src)&&!is.null(experiment$root))src<-file.path(experiment$root,src);if(file.exists(src)){rel<-experiment$files$path[i];if(grepl("^([A-Za-z]:|/)",rel))rel<-basename(rel);dest<-file.path(path,"files",rel);dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE);file.copy(src,dest,overwrite=TRUE)}}};invisible(path)}

#' Generate a dataset README
#' @param experiment `pheno_experiment`.
#' @return Character vector of Markdown lines.
#' @export
#' @examples
#' pheno_dataset_readme(pheno_experiment("demo","Demo experiment"))
#' cat(pheno_dataset_readme(pheno_experiment("demo")),sep="\n")
#' length(pheno_dataset_readme(pheno_experiment("demo")))>3
pheno_dataset_readme <- function(experiment){c(paste0("# ",experiment$title),"",paste0("Study ID: `",experiment$study,"`"),paste0("Experiment ID: `",experiment$experiment_id,"`"),paste0("OmniPhenoR schema: `",experiment$schema_version,"`"),"","## Contents",paste0("- Registered files: ",nrow(experiment$files)),paste0("- Phenotyping variables: ",nrow(experiment$variables)),paste0("- Germplasm records: ",nrow(experiment$germplasm)),"","## Reproducibility","See metadata/ and checksum/provenance files in the portable bundle.")}

#' Create a reproducibility bundle summary
#' @param experiment `pheno_experiment`.
#' @param format `list` or `text`.
#' @return List or text.
#' @export
#' @examples
#' pheno_reproducibility_bundle(pheno_experiment("demo"))
#' pheno_reproducibility_bundle(pheno_experiment("demo"),"text")
#' length(pheno_reproducibility_bundle(pheno_experiment("demo"),"text"))>0
pheno_reproducibility_bundle <- function(experiment,format=c("list","text")){format<-match.arg(format);x<-list(experiment_id=experiment$experiment_id,study=experiment$study,schema_version=experiment$schema_version,created=experiment$provenance$created,R=R.version.string,OmniPhenoR=tryCatch(as.character(utils::packageVersion("OmniPhenoR")),error=function(e)"development"),session=utils::capture.output(utils::sessionInfo()),files=pheno_manifest(experiment),lineage=experiment$lineage,standards=experiment$metadata$standards%||%character());if(format=="list")x else utils::capture.output(utils::str(x,max.level=3))}

#' Create a simple citation record for an experiment dataset
#' @param experiment `pheno_experiment`.
#' @return Named list suitable for later CITATION.cff generation.
#' @export
#' @examples
#' pheno_citation(pheno_experiment("demo","Demo"))
#' e<-pheno_experiment("demo",metadata=list(doi="10.1234/demo"));pheno_citation(e)$doi
#' names(pheno_citation(e))
pheno_citation <- function(experiment){list(type="dataset",title=experiment$title,identifier=experiment$experiment_id,doi=experiment$metadata$doi%||%NA_character_,authors=experiment$people,license=experiment$licenses,date_released=experiment$metadata$release_date%||%NA_character_)}

#' Open a portable phenotyping bundle
#' @param path Bundle directory produced by `pheno_pack`.
#' @return `pheno_experiment`.
#' @export
#' @examples
#' p<-file.path(tempdir(),"pack_open_demo")
#' pheno_pack(pheno_experiment("demo"),p,overwrite=TRUE)
#' pheno_pack_open(p)
#' inherits(pheno_pack_open(p),"pheno_experiment")
#' pheno_pack_open(p)$study
pheno_pack_open <- function(path){p<-file.path(path,"metadata","experiment.rds");if(!file.exists(p))stop("No experiment.rds found in bundle.",call.=FALSE);readRDS(p)}
