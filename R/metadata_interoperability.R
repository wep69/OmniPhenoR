# Metadata registries and semantic interoperability ---------------------------

#' Define an observed phenotyping variable
#'
#' @param variable_id Stable variable id.
#' @param trait Biological trait concept.
#' @param method Measurement/computation method.
#' @param scale Scale representation.
#' @param unit Unit label.
#' @param ontology Optional ontology name.
#' @param accession Optional ontology accession/URI.
#' @return One-row `pheno_variable` data frame.
#' @export
#' @examples
#' pheno_variable("cc_exg","green canopy cover","ExG + Otsu","proportion","1")
#' pheno_variable("height","plant height","ruler","continuous","cm")
#' pheno_variable("sev","disease severity","segmented lesion area","proportion","1",
#'   "Crop Ontology","CO_0000000")
pheno_variable <- function(variable_id,trait,method,scale,unit,ontology=NA_character_,accession=NA_character_){structure(data.frame(variable_id,trait,method,scale,unit,ontology,accession,stringsAsFactors=FALSE),class=c("pheno_variable","data.frame"))}

#' Define germplasm metadata
#' @param germplasm_id Identifier.
#' @param name Germplasm/cultivar name.
#' @param species Scientific species name.
#' @param accession Optional accession.
#' @param pedigree Optional pedigree.
#' @return One-row data frame.
#' @export
#' @examples
#' pheno_germplasm("g1","BRS Jade","Gossypium hirsutum")
#' pheno_germplasm("g2","Line 27","Zea mays",accession="ACC27")
#' pheno_germplasm("g3","Cultivar A","Glycine max",pedigree="P1/P2")
pheno_germplasm <- function(germplasm_id,name,species,accession=NA_character_,pedigree=NA_character_){data.frame(germplasm_id,name,species,accession,pedigree,stringsAsFactors=FALSE)}

#' Define an experimental location
#' @param location_id Identifier.
#' @param name Name.
#' @param latitude,longitude Coordinates.
#' @param elevation Elevation in m.
#' @param environment Field, greenhouse, chamber, etc.
#' @return One-row data frame.
#' @export
#' @examples
#' pheno_location("loc1","Field A",-6.96,-35.69,623,"field")
#' pheno_location("loc2","Greenhouse",environment="greenhouse")
#' pheno_location("loc3","Growth chamber",environment="growth_chamber")
pheno_location <- function(location_id,name,latitude=NA_real_,longitude=NA_real_,elevation=NA_real_,environment=NA_character_){data.frame(location_id,name,latitude,longitude,elevation,environment,stringsAsFactors=FALSE)}

#' Define sensor metadata
#' @param sensor_id Identifier.
#' @param type Sensor type.
#' @param manufacturer,model Manufacturer/model.
#' @param serial Optional serial number.
#' @param details Named list or text details.
#' @return One-row data frame.
#' @export
#' @examples
#' pheno_sensor("rgb1","RGB camera","Canon","EOS")
#' pheno_sensor("swir1","hyperspectral","Specim","SWIR",details="900-2500 nm")
#' pheno_sensor("uav1","UAV RGB","DJI","Mavic")
pheno_sensor <- function(sensor_id,type,manufacturer=NA_character_,model=NA_character_,serial=NA_character_,details=NA_character_){data.frame(sensor_id,type,manufacturer,model,serial,details=as.character(details),stringsAsFactors=FALSE)}

#' Define an experimental or processing protocol
#' @param protocol_id Identifier.
#' @param name Protocol name.
#' @param version Version.
#' @param uri Optional persistent URI.
#' @param description Description.
#' @return One-row data frame.
#' @export
#' @examples
#' pheno_protocol("p1","RGB acquisition","1.0")
#' pheno_protocol("p2","Leaf segmentation","2.1",description="ExG threshold")
#' pheno_protocol("p3","UAV mission","2026-01",uri="https://example.org/protocol")
pheno_protocol <- function(protocol_id,name,version=NA_character_,uri=NA_character_,description=NA_character_){data.frame(protocol_id,name,version,uri,description,stringsAsFactors=FALSE)}

#' Define a contributor
#' @param person_id Identifier.
#' @param name Name.
#' @param orcid Optional ORCID.
#' @param role Role.
#' @param affiliation Affiliation.
#' @return One-row data frame.
#' @export
#' @examples
#' pheno_person("p1","Researcher A",role="investigator")
#' pheno_person("p2","Researcher B",orcid="0000-0000-0000-0000",role="analyst")
#' pheno_person("p3","Technician C",role="data_collector",affiliation="University")
pheno_person <- function(person_id,name,orcid=NA_character_,role=NA_character_,affiliation=NA_character_){data.frame(person_id,name,orcid,role,affiliation,stringsAsFactors=FALSE)}

#' Define a data/model/software license record
#' @param license_id Identifier.
#' @param name License name.
#' @param uri License URI.
#' @param applies_to Data, image, model, software, or metadata.
#' @return One-row data frame.
#' @export
#' @examples
#' pheno_license("ccby4","CC BY 4.0","https://creativecommons.org/licenses/by/4.0/","data")
#' pheno_license("mit","MIT","https://opensource.org/license/mit","software")
#' pheno_license("restricted","Restricted use",applies_to="images")
pheno_license <- function(license_id,name,uri=NA_character_,applies_to="data"){data.frame(license_id,name,uri,applies_to,stringsAsFactors=FALSE)}

#' Define an access policy
#' @param policy One of open, embargoed, restricted, private.
#' @param conditions Human-readable conditions.
#' @param embargo_until Optional date.
#' @return `pheno_access_policy`.
#' @export
#' @examples
#' pheno_access_policy("open")
#' pheno_access_policy("embargoed","release after publication",as.Date("2027-01-01"))
#' pheno_access_policy("restricted","request access from data steward")
pheno_access_policy <- function(policy=c("open","embargoed","restricted","private"),conditions="",embargo_until=as.Date(NA)){policy<-match.arg(policy);structure(list(policy=policy,conditions=conditions,embargo_until=embargo_until),class="pheno_access_policy")}

#' Validate common phenotyping units
#' @param unit Unit labels.
#' @param dimension Optional expected dimensions.
#' @return Tibble.
#' @export
#' @examples
#' pheno_unit_validate(c("cm","cm2","1","%"))
#' pheno_unit_validate(c("pixel","pixel2","degree-day"))
#' pheno_unit_validate(c("cm","unknown"),dimension=c("length","unknown"))
pheno_unit_validate <- function(unit,dimension=NULL){known<-c("1","%","cm","mm","m","cm2","mm2","m2","pixel","pixel2","degree-day","C","kg","g");tibble::tibble(unit=unit,dimension=if(is.null(dimension))NA_character_ else dimension,recognized=unit%in%known)}

#' Add registry rows to an experiment
#' @param experiment `pheno_experiment`.
#' @param what Registry: variable, germplasm, location, sensor, protocol, person, or license.
#' @param x Data frame returned by the corresponding constructor.
#' @return Updated experiment.
#' @export
#' @examples
#' e<-pheno_experiment("d")
#' e<-pheno_register(e,"variable",
#'   pheno_variable("v","height","ruler","continuous","cm"));nrow(e$variables)
#' e<-pheno_register(e,"germplasm",pheno_germplasm("g","Cultivar","Zea mays"));nrow(e$germplasm)
#' e<-pheno_register(e,"sensor",pheno_sensor("s","RGB"));nrow(e$sensors)
pheno_register <- function(experiment,what=c("variable","germplasm","location","sensor","protocol","person","license"),x){what<-match.arg(what);slot<-switch(what,variable="variables",germplasm="germplasm",location="locations",sensor="sensors",protocol="protocols",person="people",license="licenses");experiment[[slot]]<-rbind(.pheno_as_df(experiment[[slot]]),as.data.frame(x));experiment}

#' Export experiment metadata as JSON
#' @param experiment `pheno_experiment`.
#' @param path Optional path; if omitted returns JSON text.
#' @param pretty Pretty-print.
#' @return JSON text invisibly or character string.
#' @export
#' @examples
#' if (requireNamespace("jsonlite", quietly = TRUE)) {
#'   pheno_to_json(pheno_experiment("demo"))
#'   pheno_to_json(pheno_experiment("demo"),tempfile(fileext=".json"))
#'   pheno_from_json(pheno_to_json(pheno_experiment("demo")))
#' }
pheno_to_json <- function(experiment,path=NULL,pretty=TRUE){if(!requireNamespace("jsonlite",quietly=TRUE))stop("Optional package 'jsonlite' is required.",call.=FALSE);txt<-jsonlite::toJSON(unclass(experiment),auto_unbox=TRUE,pretty=pretty,null="null",na="null");if(is.null(path))return(txt);writeLines(txt,path,useBytes=TRUE);invisible(path)}

#' Import experiment metadata from JSON
#' @param x JSON text or path.
#' @return `pheno_experiment`.
#' @export
#' @examples
#' if (requireNamespace("jsonlite", quietly = TRUE)) {
#'   j<-pheno_to_json(pheno_experiment("demo")); pheno_from_json(j)
#'   p<-tempfile(); pheno_to_json(pheno_experiment("demo"),p); pheno_from_json(p)
#'   inherits(pheno_from_json(pheno_to_json(pheno_experiment("x"))),
#'            "pheno_experiment")
#' }
pheno_from_json <- function(x){if(!requireNamespace("jsonlite",quietly=TRUE))stop("Optional package 'jsonlite' is required.",call.=FALSE);txt<-if(length(x)==1&&file.exists(x))paste(readLines(x,warn=FALSE),collapse="\n")else x;z<-jsonlite::fromJSON(txt,simplifyVector=TRUE);for(n in c("files","variables","germplasm","locations","sensors","protocols","people","licenses","lineage"))if(is.null(z[[n]]))z[[n]]<-data.frame();class(z)<-"pheno_experiment";z}

#' Export lightweight JSON-LD-like experiment metadata
#'
#' This function creates a compact JSON-LD document using schema.org terms for
#' dataset-level discovery. It is not a complete domain ontology mapping.
#'
#' @param experiment `pheno_experiment`.
#' @param path Optional output path.
#' @return JSON-LD text or path invisibly.
#' @export
#' @examples
#' if (requireNamespace("jsonlite", quietly = TRUE)) {
#'   pheno_to_jsonld(pheno_experiment("demo","Demo dataset"))
#'   pheno_to_jsonld(pheno_experiment("demo"),tempfile(fileext=".jsonld"))
#'   grepl("Dataset",pheno_to_jsonld(pheno_experiment("demo")))
#' }
pheno_to_jsonld <- function(experiment,path=NULL){if(!requireNamespace("jsonlite",quietly=TRUE))stop("Optional package 'jsonlite' is required.",call.=FALSE);obj<-list(`@context`="https://schema.org",`@type`="Dataset",identifier=experiment$experiment_id,name=experiment$title,description=experiment$metadata$description%||%NA_character_,license=if(nrow(experiment$licenses))experiment$licenses$uri else NULL,dateCreated=experiment$provenance$created);txt<-jsonlite::toJSON(obj,auto_unbox=TRUE,pretty=TRUE,na="null",null="null");if(is.null(path))return(txt);writeLines(txt,path);invisible(path)}
