large_clean_las <- function(las) {
  if (!inherits(las, 'LAS') || lidR::npoints(las) < 1) stop('Expected a nonempty LAS tile.',call.=FALSE)
  needed <- c('X','Y','Z','Classification')
  if (!all(needed %in% names(las))) stop('Missing required XYZ/Classification columns.',call.=FALSE)
  d <- data.frame(X=las$X,Y=las$Y,Z=las$Z,Classification=as.integer(las$Classification))
  if (anyNA(d$Classification) || any(d$Classification<0L | d$Classification>255L)) stop('Invalid LAS classification.',call.=FALSE)
  h <- rlas::header_create(d)
  old <- las@header@PHB
  for (axis in c('X','Y','Z')) {
    for (suffix in c(' scale factor',' offset')) {
      key <- paste0(axis,suffix); val <- old[[key]]
      if (length(val)!=1L || !is.finite(val) || (suffix==' scale factor' && val<=0)) stop('Invalid LAS coordinate encoding: ',key,call.=FALSE)
      h[[key]] <- val
    }
    q <- (d[[axis]]-h[[paste0(axis,' offset')]])/h[[paste0(axis,' scale factor')]]
    if (any(!is.finite(q)) || any(round(q) < -2147483648 | round(q) > 2147483647)) stop('XYZ does not fit original LAS scale/offset.',call.=FALSE)
  }
  # Format 0 contains the selected standard fields. Preserve support for extended
  # classification codes by using format 6 when necessary (no custom dimensions).
  if (any(d$Classification>31L)) {
    h[['Point Data Format ID']] <- 6L
    h[['Point Data Record Length']] <- 30L
    h[['Version Minor']] <- 4L
    h[['Header Size']] <- 375L
    h[['Offset to point data']] <- 375L
    h[['Number of points by return']] <- rep(0L,15L)
  }
  cr <- sf::st_crs(las)
  if (h[['Version Minor']] == 4L || is.na(cr$epsg)) {
    h[['Version Minor']] <- 4L
    h[['Header Size']] <- 375L
    h[['Offset to point data']] <- 375L
    h[['Number of points by return']] <- rep(0L,15L)
    h[['Global Encoding']][['WKT']] <- TRUE
  }
  out <- lidR::LAS(d,header=h,check=FALSE,index=las@index)
  out <- sf::`st_crs<-`(out,cr)
  if (!isTRUE(sf::st_crs(out)==cr)) stop('Working LAS CRS reconstruction failed.',call.=FALSE)
  if (lidR::npoints(out)!=lidR::npoints(las) ||
      !identical(out$X,las$X) || !identical(out$Y,las$Y) || !identical(out$Z,las$Z) ||
      !identical(as.integer(out$Classification),as.integer(las$Classification)))
    stop('Working LAS header reconstruction changed point data.',call.=FALSE)
  out
}
