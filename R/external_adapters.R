# PlantCV, LeafMachine2, and external adapters -----------------------------

#' PlantCV backend status or dispatcher
#' @param x Optional image input.
#' @param task `status` or `segment`.
#' @param ... Passed to `pheno_plantcv_segment()`.
#' @return Status table or `pheno_prediction`.
#' @export
#' @references
#' Schuhl H et al. (2026). PlantCV v4: Image analysis software for
#' high-throughput plant phenotyping. *Plant Phenome Journal* 9:e70065.
#' \doi{10.1002/ppj2.70065}.
#' @examples
#' pheno_plantcv(task="status")
#' mock<-function(z) pheno_segment(z,"ExG");
#'     pheno_plantcv(pheno_data("leaf_rgb"),"segment",adapter=mock)
#' pheno_plantcv(pheno_data("leaf_rgb"), "segment", adapter = function(z) pheno_data("leaf_mask"))
pheno_plantcv <- function(x=NULL,task=c("status","segment"),...){task<-match.arg(task);if(task=="status")return(pheno_python_validate("plantcv",initialize=FALSE));pheno_plantcv_segment(x,...)}

#' Segment with PlantCV or an explicit PlantCV adapter
#'
#' The explicit `adapter` route is recommended for stable scientific workflows
#' because PlantCV workflows are highly configurable. A conservative built-in
#' path is provided for basic RGB files when PlantCV is installed, but should be
#' validated for each deployment domain.
#'
#' @param x RGB image or existing image file.
#' @param adapter Optional R function performing PlantCV-compatible segmentation.
#' @param object_type PlantCV Otsu object type for the basic built-in path.
#' @param image_id Optional identifier.
#' @param ... Passed to adapter.
#' @return `pheno_prediction`.
#' @export
#' @examples
#' mock<-function(z) pheno_segment(z,"ExG")
#' p<-pheno_plantcv_segment(pheno_data("leaf_rgb"),adapter=mock); p$engine
#' pheno_plantcv_segment(pheno_data("leaf_rgb"),adapter=function(z) pheno_data("leaf_mask"))
pheno_plantcv_segment <- function(x,adapter=NULL,object_type=c("light","dark"),image_id=NULL,...){object_type<-match.arg(object_type);if(!is.null(adapter)){m<-adapter(x,...);if(inherits(m,"pheno_prediction"))return(m);m<-as.matrix(m)!=0;return(pheno_prediction(m,engine="plantcv_adapter",image_id=image_id,classes=c("background","foreground"),provenance=list(adapter="user-supplied")))};if(!.pheno_pkg_available("reticulate"))stop("reticulate is required for PlantCV.",call.=FALSE);if(!is.character(x)||length(x)!=1L||!file.exists(x))stop("Built-in PlantCV path requires an existing RGB image file; use adapter= for other workflows.",call.=FALSE);if(!isTRUE(tryCatch(reticulate::py_module_available("plantcv"),error=function(e)FALSE)))stop("Python module 'plantcv' is unavailable. OmniPhenoR will not install it automatically.",call.=FALSE);pcv<-reticulate::import("plantcv",delay_load=FALSE)$plantcv;img<-pcv$readimage(filename=normalizePath(x,winslash="/",mustWork=TRUE))$img;gray<-pcv$rgb2gray_hsv(rgb_img=img,channel="s");mask<-pcv$threshold$otsu(gray_img=gray,object_type=object_type);m<-as.matrix(reticulate::py_to_r(mask))!=0;pheno_prediction(m,engine="plantcv",image_id=image_id,classes=c("background","foreground"),provenance=list(input_path=normalizePath(x,winslash="/"),object_type=object_type))}

#' PlantCV-derived morphology through OmniPhenoR canonical masks
#' @param x Image/path or `pheno_prediction`.
#' @param adapter Optional PlantCV segmentation adapter.
#' @param ... Passed to segmentation/morphology.
#' @return Morphology table.
#' @export
#' @examples
#' mock<-function(z) pheno_data("leaf_mask")
#' pheno_plantcv_morphology(pheno_data("leaf_rgb"),adapter=mock)
#' p<-pheno_prediction(pheno_data("leaf_mask")); pheno_plantcv_morphology(p)
pheno_plantcv_morphology <- function(x,adapter=NULL,...){p<-if(inherits(x,"pheno_prediction"))x else pheno_plantcv_segment(x,adapter=adapter);pheno_morphology(p$mask,...)}

#' Create a custom external/Python model adapter
#' @param predict R function that returns a canonical or convertible result.
#' @param task Task label.
#' @param classes Optional classes.
#' @param metadata Additional metadata.
#' @return `pheno_python_model_adapter`.
#' @export
#' @examples
#' a<-pheno_python_model(function(x) data.frame(class="leaf",confidence=.9,
#'   xmin=1,ymin=1,xmax=5,ymax=5),"object_detection")
#' a$task
#' pheno_detect(matrix(0,10,10),a)
pheno_python_model <- function(predict,task=c("object_detection","instance_segmentation","classification","semantic_segmentation"),classes=NULL,metadata=list()){task<-match.arg(task);if(!is.function(predict))stop("predict must be a function.",call.=FALSE);structure(list(predict=predict,task=task,classes=classes,metadata=metadata),class="pheno_python_model_adapter")}

#' Inspect a LeafMachine2 installation
#' @param path Optional LeafMachine2 repository directory.
#' @return One-row tibble.
#' @export
#' @references
#' Weaver WN, Smith SA (2023). From leaves to labels: Building modular machine
#' learning networks for rapid herbarium specimen analysis with LeafMachine2.
#' *Applications in Plant Sciences* 11:e11548. \doi{10.1002/aps3.11548}.
#' @examples
#' pheno_leafmachine_status()
#' pheno_leafmachine_status(tempdir())
#' pheno_leafmachine_status(Sys.getenv("LEAFMACHINE2_HOME", unset = tempdir()))
pheno_leafmachine_status <- function(path=NULL){path<-path %||% getOption("OmniPhenoR.leafmachine2",Sys.getenv("LEAFMACHINE2_HOME",unset=""));ok<-nzchar(path)&&dir.exists(path)&&file.exists(file.path(path,"LeafMachine2.py"));ver<-if(ok&&file.exists(file.path(path,"VERSION")))trimws(readLines(file.path(path,"VERSION"),n=1,warn=FALSE))else NA_character_;tibble::tibble(available=ok,path=if(nzchar(path))normalizePath(path,winslash="/",mustWork=FALSE)else NA_character_,version=ver,note=if(ok)"Repository detected; models/environment still require separate validation."else"Set path or option OmniPhenoR.leafmachine2 to a LeafMachine2 repository.")}

#' Prepare or run LeafMachine2 externally
#' @param path LeafMachine2 repository.
#' @param config Optional YAML configuration path.
#' @param python Python executable.
#' @param execute Execute the command. Default `FALSE` returns a dry-run plan.
#' @param args Additional command-line arguments.
#' @return Command plan or execution status.
#' @export
#' @examples
#' pheno_leafmachine_run(tempdir(),execute=FALSE)
#' pheno_leafmachine_run(tempdir(),python="python",args="--help",execute=FALSE)
#' pheno_leafmachine_run(tempdir(), config = file.path(tempdir(), "config.yaml"), execute = FALSE)
pheno_leafmachine_run <- function(path,config=NULL,python="python",execute=FALSE,args=character()){script<-file.path(path,"LeafMachine2.py");cmd_args<-c(normalizePath(script,winslash="/",mustWork=FALSE),args);plan<-list(program=python,args=cmd_args,working_directory=normalizePath(path,winslash="/",mustWork=FALSE),config=if(is.null(config))NULL else normalizePath(config,winslash="/",mustWork=FALSE),execute=execute);if(!isTRUE(execute))return(plan);if(!file.exists(script))stop("LeafMachine2.py not found.",call.=FALSE);if(!is.null(config))warning("LeafMachine2 configuration selection is version-specific. The config path is recorded in the plan but not passed through an undocumented CLI flag; place/select the configuration according to the validated LeafMachine2 workflow.",call.=FALSE);old<-setwd(path);on.exit(setwd(old),add=TRUE);status<-system2(python,cmd_args,stdout=TRUE,stderr=TRUE);attr(status,"command_plan")<-plan;status}

#' Import LeafMachine2 tabular outputs
#' @param path Output directory or CSV file.
#' @param pattern CSV filename pattern.
#' @return Named list of tables, or canonical detection when recognizable box columns exist.
#' @export
#' @examples
#' d<-tempdir()
#' f<-file.path(d,"lm2_demo.csv")
#' utils::write.csv(data.frame(class="leaf",confidence=.9,
#'   xmin=1,ymin=1,xmax=5,ymax=5),f,row.names=FALSE)
#' pheno_leafmachine_import(f); unlink(f)
#' pheno_leafmachine_import(file.path(tempdir(), "directory_without_outputs"))
pheno_leafmachine_import <- function(path,pattern="[.]csv$"){files<-if(file.exists(path)&&!dir.exists(path))path else list.files(path,pattern=pattern,recursive=TRUE,full.names=TRUE);if(!length(files))return(list());tabs<-stats::setNames(lapply(files,function(f)utils::read.csv(f,stringsAsFactors=FALSE,check.names=FALSE)),basename(files));for(nm in names(tabs)){z<-tabs[[nm]];aliases<-list(class=c("class","label","component"),confidence=c("confidence","conf","score"),xmin=c("xmin","x_min"),ymin=c("ymin","y_min"),xmax=c("xmax","x_max"),ymax=c("ymax","y_max"));mapped<-list();for(k in names(aliases)){hit<-intersect(aliases[[k]],names(z));if(length(hit))mapped[[k]]<-z[[hit[1]]]} ;if(all(c("class","xmin","ymin","xmax","ymax")%in%names(mapped))){if(is.null(mapped$confidence))mapped$confidence<-rep(1,length(mapped$class));return(pheno_detection(as.data.frame(mapped),engine="leafmachine2",provenance=list(source_file=files[match(nm,basename(files))])))} };tabs}

#' Run an external backend with explicit execution control
#' @param backend `leafmachine2` or `command`.
#' @param program External executable for `command`.
#' @param args Command arguments.
#' @param execute Execute rather than return a plan.
#' @param ... Backend-specific arguments.
#' @return Command plan or backend result.
#' @export
#' @examples
#' pheno_backend_run("command",program="python",args="--version",execute=FALSE)
#' pheno_backend_run("leafmachine2",path=tempdir(),execute=FALSE)
#' pheno_backend_run("command", program = "Rscript", args = "--version", execute = FALSE)
pheno_backend_run <- function(backend=c("leafmachine2","command"),program=NULL,args=character(),execute=FALSE,...){backend<-match.arg(backend);if(backend=="leafmachine2")return(pheno_leafmachine_run(execute=execute,args=args,...));if(is.null(program))stop("program is required for command backend.",call.=FALSE);plan<-list(program=program,args=args,execute=execute);if(!execute)return(plan);system2(program,args,stdout=TRUE,stderr=TRUE)}
