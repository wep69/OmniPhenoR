#' Frozen synthetic teaching data
#'
#' Returns deterministic image and mask objects used in examples and tests.
#' They are pedagogical simulations, not field evidence.
#'
#' @param name One of `"leaf_rgb"`, `"leaf_gray"`, `"leaf_mask"`,
#'   `"lesion_mask"`, `"canopy_rgb"`, `"growth_series"`, `"disease_series"`,
#'   `"drought_recovery"`, or `"weather_series"`.
#' @return A numeric array, logical matrix, or deterministic teaching data frame, depending on `name`.
#' @export
#' @examples
#' dim(pheno_data("leaf_rgb"))
#' mean(pheno_data("leaf_mask"))
#' range(pheno_data("leaf_gray"))
pheno_data <- function(name = c("leaf_rgb","leaf_gray","leaf_mask","lesion_mask","canopy_rgb",
                               "growth_series","disease_series","drought_recovery","weather_series")) {
  name <- match.arg(name)
  set.seed(260823)
  if (name == "growth_series") {
    plants <- sprintf("P%02d", 1:12); days <- seq(0, 28, by = 7)
    trt <- rep(c("control","nitrogen","drought"), each = 4); block <- rep(1:4, 3)
    rows <- list(); n <- 0L
    for (i in seq_along(plants)) for (d in days) {
      n <- n + 1L; shift <- c(control=0,nitrogen=8,drought=-10)[trt[i]]
      area <- 12 + (105 + shift)/(1 + exp((13 - d)/4)) + stats::rnorm(1,0,1.5)
      green <- pmax(.2, pmin(.95, .88 - ifelse(d > 21, (d-21)*(.025 + ifelse(trt[i]=="drought",.018,0)), 0) + stats::rnorm(1,0,.01)))
      rows[[n]] <- data.frame(plant_id=plants[i], treatment=trt[i], block=block[i], environment="E1",
                              day=d, date=as.Date("2026-05-01")+d, leaf_area=area, green_fraction=green)
    }
    z <- do.call(rbind, rows)
    a <- z[c("plant_id","treatment","block","environment","day","date")]; a$trait <- "leaf_area"; a$value <- z$leaf_area
    b <- z[c("plant_id","treatment","block","environment","day","date")]; b$trait <- "green_fraction"; b$value <- z$green_fraction
    return(rbind(a,b))
  }
  if (name == "disease_series") {
    plants <- sprintf("D%02d",1:12); days <- seq(0,28,by=7); geno <- rep(c("G1","G2"),each=6); rows<-list();n<-0L
    for(i in seq_along(plants)) for(d in days){n<-n+1L; rate<-if(geno[i]=="G1") .22 else .14; sev<-100/(1+exp(4-rate*d))+stats::rnorm(1,0,1.8);rows[[n]]<-data.frame(plant_id=plants[i],genotype=geno[i],day=d,severity=pmax(0,pmin(100,sev)))}
    return(do.call(rbind,rows))
  }
  if (name == "drought_recovery") {
    plants<-sprintf("R%02d",1:10);days<-0:35;trt<-rep(c("control","stress"),each=5);rows<-list();n<-0L
    for(i in seq_along(plants)) for(d in days){n<-n+1L;base<-.82+.003*d;if(trt[i]=="stress"&&d>=14&&d<24)base<-base-.025*(d-14);if(trt[i]=="stress"&&d>=24)base<-.57+.025*(d-24);rows[[n]]<-data.frame(plant_id=plants[i],treatment=trt[i],day=d,canopy_cover=pmax(.1,pmin(.98,base+stats::rnorm(1,0,.008))),green_fraction=pmax(.1,pmin(.95,base+.05+stats::rnorm(1,0,.008))))}
    return(do.call(rbind,rows))
  }
  if (name == "weather_series") {
    day<-0:35;env<-rep(c("E1","E2"),each=length(day));dd<-rep(day,2);phase<-2*pi*dd/18
    tmean<-24+2*sin(phase)+ifelse(env=="E2",1,0);return(data.frame(environment=env,day=dd,date=as.Date("2026-05-01")+dd,tmin=tmean-6,tmax=tmean+6,tmean=tmean,rain=pmax(0,8*sin(2*pi*dd/9)),vpd=1.2+.6*pmax(0,sin(phase)),soil_moisture=.28-.002*dd+.04*pmax(0,sin(2*pi*dd/9))))
  }
  nr <- 96L; nc <- 128L
  yy <- matrix(rep(seq(-1, 1, length.out = nr), nc), nr, nc)
  xx <- matrix(rep(seq(-1, 1, length.out = nc), each = nr), nr, nc)
  leaf <- (xx/0.72)^2 + (yy/0.42)^2 <= 1
  vein <- abs(yy - 0.06 * sin(7 * xx)) < 0.018 & leaf
  lesion <- (((xx + 0.22)/0.18)^2 + ((yy - 0.05)/0.12)^2 <= 1 |
             ((xx - 0.28)/0.12)^2 + ((yy + 0.08)/0.10)^2 <= 1) & leaf
  tex <- 0.04 * sin(22 * xx) + 0.025 * cos(31 * yy) + matrix(stats::rnorm(nr*nc, 0, 0.018), nr, nc)
  R <- matrix(0.86, nr, nc); G <- matrix(0.60, nr, nc); B <- matrix(0.80, nr, nc)
  R[leaf] <- 0.18 + tex[leaf]; G[leaf] <- 0.58 + 0.7*tex[leaf]; B[leaf] <- 0.16 + 0.4*tex[leaf]
  R[vein] <- 0.24; G[vein] <- 0.48; B[vein] <- 0.18
  R[lesion] <- 0.50; G[lesion] <- 0.29; B[lesion] <- 0.12
  arr <- array(NA_real_, c(nr,nc,3), dimnames = list(NULL,NULL,c("R","G","B")))
  arr[,,1] <- pmin(pmax(R,0),1); arr[,,2] <- pmin(pmax(G,0),1); arr[,,3] <- pmin(pmax(B,0),1)
  if (name == "leaf_rgb") return(arr)
  if (name == "leaf_mask") return(leaf)
  if (name == "lesion_mask") return(lesion)
  if (name == "leaf_gray") return(.pheno_gray(arr))
  # a simple canopy with repeated green crowns over brown soil
  nr2 <- 120L; nc2 <- 160L
  a <- array(0, c(nr2,nc2,3), dimnames=list(NULL,NULL,c("R","G","B")))
  a[,,1] <- 0.48; a[,,2] <- 0.36; a[,,3] <- 0.22
  centers <- expand.grid(r = seq(18, nr2-12, by=22), c = seq(18, nc2-12, by=24))
  Y <- row(matrix(0,nr2,nc2)); X <- col(matrix(0,nr2,nc2))
  for (k in seq_len(nrow(centers))) {
    crown <- ((Y-centers$r[k])/7)^2 + ((X-centers$c[k])/9)^2 <= 1
    a[,,1][crown] <- 0.15; a[,,2][crown] <- 0.55; a[,,3][crown] <- 0.13
  }
  a
}
