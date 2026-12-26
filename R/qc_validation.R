#' Image and mask quality-control summary
#'
#' Reports dimensions, finite-pixel fraction, dynamic range, channel saturation,
#' intensity moments, and a simple gradient-energy sharpness proxy. These are
#' screening diagnostics and should not be converted into universal acceptance
#' thresholds without calibration to the acquisition protocol.
#'
#' @param x RGB image, gray matrix, or mask.
#' @param saturation_low Lower unit-scale saturation threshold.
#' @param saturation_high Upper unit-scale saturation threshold.
#' @return A one-row tibble.
#' @export
#' @examples
#' pheno_qc(pheno_data("leaf_rgb"))
#' pheno_qc(pheno_data("leaf_gray"))
#' pheno_qc(pheno_data("leaf_mask"))
pheno_qc <- function(x,saturation_low=.01,saturation_high=.99) {
  if(is.array(x)&&length(dim(x))==3L){g<-.pheno_gray(x);u<-.pheno_rgb_unpack(x);v<-c(u$R,u$G,u$B);mx<-max(v,na.rm=TRUE);unit<-if(mx<=1.0001)v else v/255}
  else {g<-as.matrix(x);v<-as.numeric(g);mx<-max(v,na.rm=TRUE);unit<-if(mx<=1.0001)v else v/max(v,na.rm=TRUE)}
  fin<-is.finite(v); gf<-g;gf[!is.finite(gf)]<-mean(gf,na.rm=TRUE)
  dx<-if(ncol(gf)>1) gf[,-1,drop=FALSE]-gf[,-ncol(gf),drop=FALSE] else 0
  dy<-if(nrow(gf)>1) gf[-1,,drop=FALSE]-gf[-nrow(gf),,drop=FALSE] else 0
  grad_energy<-mean(c(dx^2,dy^2),na.rm=TRUE)
  tibble::tibble(height=nrow(g),width=ncol(g),finite_fraction=mean(fin),missing_fraction=mean(!fin),
                 min=min(v[fin]),max=max(v[fin]),dynamic_range=diff(range(v[fin])),mean=mean(v[fin]),sd=stats::sd(v[fin]),
                 low_saturation_fraction=mean(unit<=saturation_low,na.rm=TRUE),high_saturation_fraction=mean(unit>=saturation_high,na.rm=TRUE),
                 gradient_energy=grad_energy)
}

#' Audit an OmniPhenoR object or workflow result
#'
#' Collects package version, R version, capability status, settings, and optional
#' SHA-256 hashes for file inputs. Audit records are intended to travel with
#' frozen phenotyping outputs.
#'
#' @param x Optional object to audit.
#' @param files Optional existing files to hash.
#' @return A named list.
#' @export
#' @examples
#' pheno_audit()
#' pheno_audit(pheno_project("trial1"))
#' f <- tempfile(); writeLines("phenotyping",f); pheno_audit(files=f)$files
pheno_audit <- function(x=NULL,files=NULL) {
  fh<-NULL
  if(length(files)){
    if(any(!file.exists(files))) stop("All files supplied to files= must exist.",call.=FALSE)
    fh<-tibble::tibble(path=normalizePath(files,winslash="/",mustWork=TRUE),sha256=vapply(files,digest::digest,character(1),file=TRUE,algo="sha256"))
  }
  list(timestamp=format(Sys.time(),tz="UTC",usetz=TRUE),R=R.version.string,
       package=tryCatch(as.character(utils::packageVersion("OmniPhenoR")),error=function(e)"development"),
       class=if(is.null(x)) NULL else class(x),settings=if(!is.null(x)&&is.list(x))x$settings else NULL,
       capabilities=pheno_capabilities(),files=fh)
}

#' Run frozen scientific validation checks
#'
#' Executes deterministic software checks on frozen synthetic scenarios. Version
#' 0.2.0 adds group-split leakage checks, model-probability segmentation,
#' uncertainty ordering, overlap-aware tiling, and expanded texture ground
#' truth. These are implementation checks, not claims of field accuracy.
#'
#' @param scope `"all"`, `"rgb"`, `"morphology"`, `"disease"`, `"texture"`,
#'   `"ml"`, or `"tiling"`.
#' @return A tibble with check, estimate, target, tolerance, and pass columns.
#' @export
#' @examples
#' pheno_validate("rgb")
#' pheno_validate("ml")
#' pheno_validate("all")
pheno_validate <- function(scope=c("all","rgb","morphology","disease","texture","ml","tiling")) {
  scope<-match.arg(scope); rows<-list()
  add<-function(domain,check,estimate,target,tolerance){rows[[length(rows)+1L]]<<-data.frame(domain,check,estimate,target,tolerance,pass=is.finite(estimate)&&abs(estimate-target)<=tolerance,stringsAsFactors=FALSE)}
  if(scope%in%c("all","rgb")){
    a<-pheno_rgb_indices(data.frame(R=.2,G=.6,B=.1),c("NGRDI","GLI","ExG"));b<-pheno_rgb_indices(data.frame(R=51,G=153,B=25.5),c("NGRDI","GLI","ExG"),scale="byte")
    add("rgb","NGRDI scale invariance",a$NGRDI,b$NGRDI,1e-12);add("rgb","GLI scale invariance",a$GLI,b$GLI,1e-12);add("rgb","ExG scale invariance",a$ExG,b$ExG,1e-12)
  }
  if(scope%in%c("all","morphology")){
    m<-matrix(FALSE,20,20);m[6:15,6:15]<-TRUE;z<-pheno_morphology(m,connectivity=4)
    add("morphology","square area",z$area_px,100,0);add("morphology","square perimeter (Crofton)",z$perimeter_px,37.59,0.5)
    rect<-pheno_validation_data("geometry")$rectangle;zr<-pheno_morphology(rect,connectivity=4);add("morphology","frozen rectangle area",zr$area_px,1200,0)
  }
  if(scope%in%c("all","disease")){
    lm<-matrix(TRUE,10,10);sm<-matrix(FALSE,10,10);sm[1:2,]<-TRUE;z<-pheno_disease(leaf_mask=lm,lesion_mask=sm)
    add("disease","known 20 percent severity",z$summary$severity_percent,20,0)
    d<-pheno_validation_data("disease");for(i in seq_along(d$truth_percent)){q<-pheno_disease(leaf_mask=d$leaf_mask,lesion_mask=d$lesion_masks[[i]]);add("disease",paste0("frozen severity ",d$truth_percent[i]," percent"),q$summary$severity_percent,d$truth_percent[i],0.05)}
  }
  if(scope%in%c("all","texture")){
    const<-matrix(1,16,16);fo<-pheno_first_order(const);add("texture","constant first-order variance",fo$variance,0,1e-14)
    ft<-pheno_fft_texture(const);add("texture","constant centered spectral power",ft$low_frequency_fraction,0,1e-14)
    td<-pheno_validation_data("texture");h<-pheno_glrlm(td$horizontal,levels=2,angles=c(0,90));
    # Directional stripe scenarios should not have identical long-run emphasis.
    diff_lre<-abs(diff(h$LRE[match(c(0,90),h$angle)]));add("texture","directional GLRLM distinction",as.numeric(diff_lre>0),1,0)
  }
  if(scope%in%c("all","ml")){
    md<-pheno_validation_data("ml");fun<-function(z)md$probability[,,2];pred<-pheno_segment_dl(pheno_data("leaf_rgb"),fun,classes=md$classes,threshold=.5,qc=FALSE)
    met<-pheno_segmentation_metrics(md$truth_mask,pred);add("ml","function-model perfect Dice",met$dice,1,0);add("ml","function-model perfect IoU",met$iou,1,0)
    u1<-mean(pheno_uncertainty(md$probability));u2<-mean(pheno_uncertainty(md$ambiguous_probability));add("ml","ambiguous probability has higher entropy",as.numeric(u2>u1),1,0)
    ds<-pheno_dl_dataset(as.list(seq_len(12)),targets=rep(c("A","B"),6),groups=rep(paste0("plant",1:6),each=2),task="classification");sp<-pheno_dl_split(ds,seed=260824)
    overlap<-length(Reduce(intersect,list(sp$groups$train,sp$groups$validation,sp$groups$test)));add("ml","group split has zero leakage",overlap,0,0)
  }
  if(scope%in%c("all","tiling")){
    x<-pheno_data("leaf_gray");tt<-pheno_tile(x,tile_size=32,overlap=8);merged<-pheno_merge_tiles(tt);add("tiling","overlap merge exact reconstruction",max(abs(merged-x)),0,1e-12)
    m<-pheno_data("leaf_mask");mt<-pheno_tile(m,tile_size=32,overlap=8);mm<-pheno_merge_tiles(mt,logical_output=TRUE);add("tiling","logical tile reconstruction",mean(mm==m),1,0)
  }
  tibble::as_tibble(do.call(rbind,rows))
}
