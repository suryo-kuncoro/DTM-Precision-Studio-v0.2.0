# Raster-only gap reconstruction and smoothing. The source is never written.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Usage: Rscript smoothing_pipeline.R run_config.json')
suppressPackageStartupMessages({library(terra);library(sf);library(jsonlite)})
p <- fromJSON(args[1]); run <- normalizePath(p$run_dir,winslash='/',mustWork=TRUE)
stage <- 'validation'; logpath <- file.path(run,'analysis.log')
event <- function(level,msg){cat(sprintf('[%s] [%s] %s\n',stage,level,msg),file=logpath,append=TRUE);cat('APP_EVENT:',toJSON(list(type='log',level=level,stage=stage,message=msg),auto_unbox=TRUE),'\n',sep='');flush.console()}
progress <- function(s,n){stage<<-s;cat('APP_EVENT:',toJSON(list(type='progress',stage=s,progress=n),auto_unbox=TRUE),'\n',sep='');flush.console()}
metric_summary <- function(r){r<-r[is.finite(r)];if(!length(r))return(list(n=0,bias_m=NA,rmse_m=NA,mae_m=NA,nmad_m=NA,p95_abs_m=NA));list(n=length(r),bias_m=mean(r),rmse_m=sqrt(mean(r^2)),mae_m=mean(abs(r)),nmad_m=1.4826*median(abs(r-median(r))),p95_abs_m=unname(quantile(abs(r),.95)))}
scalar <- function(x,lo,hi){is.numeric(x)&&length(x)==1L&&is.finite(x)&&x>=lo&&x<=hi}
flag <- function(x)is.logical(x)&&length(x)==1L&&!is.na(x)
main <- function(){
  progress('Validate DTM input',2)
  # Old configs retain the v0.2.0 behavior unless the reconstruction controls are enabled.
  defaults<-list(fill_gaps=FALSE,fill_radius_m=2.5,fill_min_fraction=.15,median_first=FALSE,max_change_m=0)
  for(k in names(defaults))if(is.null(p[[k]]))p[[k]]<-defaults[[k]]
  stopifnot(file.exists(p$input),p$method%in%c('GAUSSIAN','MEDIAN','NONE'),scalar(p$sigma_m,.001,100),scalar(p$window,3,31),p$window==floor(p$window),p$window%%2==1,scalar(p$min_support,0,1),scalar(p$review_m,0,1000),flag(p$fill_gaps),scalar(p$fill_radius_m,.001,100),scalar(p$fill_min_fraction,.01,1),flag(p$median_first),scalar(p$max_change_m,0,1000))
  if(p$method=='NONE'&&!p$fill_gaps)stop('Enable gap filling or select a smoothing filter.')
  scratch<-file.path(run,'scratch');dir.create(scratch);terraOptions(tempdir=scratch,memfrac=.35,todisk=TRUE,datatype='FLT8S',progress=0)
  wo<-list(datatype='FLT8S',gdal=c('COMPRESS=DEFLATE','BIGTIFF=YES','TILED=YES'))
  wo_mask<-list(datatype='INT1U',gdal=c('COMPRESS=DEFLATE','BIGTIFF=YES','TILED=YES'))
  file_out<-function(name)file.path(run,name)
  tmp<-function(name)file.path(scratch,paste0(name,'.tif'))
  original<-rast(p$input);if(nlyr(original)!=1L)stop('Select a single-band elevation GeoTIFF.')
  cr<-st_crs(crs(original));if(is.na(cr)||!isTRUE(st_is_longlat(cr)==FALSE)||!isTRUE(tolower(cr$units_gdal)%in%c('metre','meter','metres','meters','m')))stop('DTM must have a valid projected CRS in metres. Fix metadata or reproject outside this module.')
  rr<-res(original);if(any(!is.finite(rr))||any(rr<=0))stop('Invalid raster resolution.')
  glob<-function(x,f) as.numeric(global(x,f,na.rm=TRUE)[1,1])
  valid<-glob(original,'notNA');if(valid<=0||!is.finite(glob(original,'min'))||!is.finite(glob(original,'max')))stop('Raster is empty or contains non-finite elevations.')
  if(!isTRUE(p$confirm_units))stop('Confirm elevations are in metres and checkpoints use the same vertical datum.')
  cp<-NULL;if(nzchar(p$checkpoints)){cp<-read.csv(p$checkpoints,stringsAsFactors=FALSE);stopifnot(all(c('X','Y','Z')%in%names(cp)),nrow(cp)>0,all(vapply(cp[c('X','Y','Z')],is.numeric,logical(1))),all(is.finite(as.matrix(cp[c('X','Y','Z')]))));if(any(c('original_z','smoothed_z','original_residual_m','smoothed_residual_m','paired_valid','filled_only')%in%names(cp)))stop('Checkpoint CSV contains reserved output column names.')}
  nx<-ny<-0
  if(p$method=='GAUSSIAN'){
    nx<-ceiling(3*p$sigma_m/rr[1]);ny<-ceiling(3*p$sigma_m/rr[2]);if(nx>50||ny>50)stop('Gaussian kernel exceeds 101 cells per axis. Reduce sigma or use an appropriate raster resolution.')
    w<-outer((-ny:ny)*rr[2],(-nx:nx)*rr[1],function(y,x)exp(-(x^2+y^2)/(2*p$sigma_m^2)));w<-w/sum(w)
  }else if(p$method=='MEDIAN'){w<-matrix(1/(p$window^2),p$window,p$window)}else w<-matrix(1,1,1)
  if(p$fill_gaps){
    fx<-floor(p$fill_radius_m/rr[1]+1e-12);fy<-floor(p$fill_radius_m/rr[2]+1e-12)
    if(fx<1||fy<1)stop('Gap radius must reach at least one cell on both raster axes.')
    if(fx>50||fy>50)stop('Gap radius exceeds 101 cells per axis. Reduce the radius; the input is not resampled.')
  }
  event('INFO',sprintf('%s | kernel %d x %d | resolution %.6g x %.6g m | valid input cells %.0f',p$method,nrow(w),ncol(w),rr[1],rr[2],valid))
  event('INFO','Disk-backed processing. Temporary disk use can be several times the size of an uncompressed output. No resampling, no full-raster R vector.')
  base<-original
  filled_n<-0;fill_details<-NULL
  if(p$fill_gaps){
    progress('Identify locally bracketed gaps',10)
    present0<-ifel(is.na(original),0,1,filename=tmp('original_present'),overwrite=TRUE,wopt=wo_mask)
    # Strict cardinal-axis support on the ORIGINAL raster: no recursive filling.
    # A candidate must have original values to its left, right, above and below,
    # each within radius. This is a local bracket, not a topological footprint test.
    direction<-function(nr,nc,rows,cols,name){
      m<-matrix(NA_real_,nr,nc);m[rows,cols]<-1
      focal(present0,w=m,fun='sum',na.rm=TRUE,fillvalue=0,filename=tmp(name),overwrite=TRUE,wopt=wo)>0
    }
    west<-direction(3,2*fx+1,2,seq_len(fx),'west')
    east<-direction(3,2*fx+1,2,(fx+2):(2*fx+1),'east')
    north<-direction(2*fy+1,3,seq_len(fy),2,'north')
    south<-direction(2*fy+1,3,(fy+2):(2*fy+1),2,'south')
    progress('Calculate bounded IDW gap estimates',23)
    d2<-outer(((-fy):fy)*rr[2],((-fx):fx)*rr[1],function(y,x)x*x+y*y)
    inside<-d2>0 & d2<=p$fill_radius_m^2*(1+1e-12)
    count_w<-matrix(NA_real_,nrow(d2),ncol(d2));count_w[inside]<-1
    idw<-count_w;idw[inside]<-1/d2[inside];idw<-idw/sum(idw,na.rm=TRUE)
    required<-max(4,ceiling(sum(inside)*p$fill_min_fraction))
    local_n<-focal(present0,w=count_w,fun='sum',na.rm=TRUE,fillvalue=0,filename=tmp('gap_count'),overwrite=TRUE,wopt=wo)
    den0<-focal(present0,w=idw,fun='sum',na.rm=TRUE,fillvalue=0,filename=tmp('gap_weight'),overwrite=TRUE,wopt=wo)
    num0<-focal(original,w=idw,fun='sum',na.rm=TRUE,na.policy='only',fillvalue=NA,filename=tmp('gap_numerator'),overwrite=TRUE,wopt=wo)
    estimate<-num0/den0
    eligible<-is.na(original)&west&east&north&south&local_n>=required&den0>0&is.finite(estimate)
    progress('Write gap-filled elevation and provenance',38)
    base<-ifel(eligible,estimate,original,filename=file_out('DTM_gap_filled.tif'),overwrite=FALSE,wopt=wo)
    filled_n<-glob(is.na(original)&!is.na(base),'sum')
    if(!isTRUE(compareGeom(original,base,stopOnError=FALSE))||glob(!is.na(original)&is.na(base),'sum')!=0||glob(ifel(is.na(original),0,base!=original),'sum')!=0)stop('Gap fill changed an original valid cell or grid.')
    # 0=NoData (unfilled), 1=original valid, 2=estimated new cell.
    provenance<-ifel(!is.na(original),1,ifel(!is.na(base),2,0),filename=file_out('DTM_provenance.tif'),overwrite=FALSE,wopt=wo_mask)
    fill_details<-list(radius_m=p$fill_radius_m,min_fraction=p$fill_min_fraction,min_original_neighbors=required,method='single-pass circular IDW power 2, four-axis original support',new_cells=filled_n,remaining_nodata=ncell(original)-valid-filled_n,provenance_codes=list(unfilled=0,original_valid=1,estimated=2))
    event('INFO',sprintf('Filled %.0f raster cells; %.0f NoData cells remain. Estimates are not observations. Inspect provenance, especially near concave boundaries.',filled_n,fill_details$remaining_nodata))
    rm(present0,west,east,north,south,local_n,den0,num0,estimate,eligible,provenance);gc(FALSE)
  }
  progress('Filter supported terrain',48)
  working<-base
  support_for<-function(x,weights,label){
    present<-ifel(is.na(x),0,1,filename=tmp(paste0(label,'_valid')),overwrite=TRUE,wopt=wo_mask)
    focal(present,w=weights,fun='sum',na.rm=TRUE,fillvalue=0,filename=tmp(paste0(label,'_support')),overwrite=TRUE,wopt=wo)
  }
  median_pass<-function(x,label){
    mw<-matrix(1/(p$window^2),p$window,p$window)
    md<-focal(x,w=p$window,fun='median',na.rm=TRUE,na.policy='omit',fillvalue=NA,filename=tmp(paste0(label,'_candidate')),overwrite=TRUE,wopt=wo)
    ds<-support_for(x,mw,label)
    ifel(is.na(x),NA,ifel(is.finite(md)&ds>=p$min_support-1e-12&ds>0,md,x),filename=tmp(paste0(label,'_result')),overwrite=TRUE,wopt=wo)
  }
  if(p$median_first&&p$method=='GAUSSIAN'){
    event('INFO','Optional median pre-pass: can remove narrow real features; compare profiles.')
    working<-median_pass(base,'pre_median')
  }
  retained<-0;guard_rejected<-0
  if(p$method=='NONE'){
    smooth<-writeRaster(base,file_out('DTM_smoothed.tif'),overwrite=FALSE,wopt=wo)
  }else{
    den<-support_for(working,w,'filter')
    if(p$method=='GAUSSIAN'){
      num<-focal(working,w=w,fun='sum',na.rm=TRUE,fillvalue=NA,filename=tmp('weighted_sum'),overwrite=TRUE,wopt=wo)
      candidate<-num/den
    }else candidate<-focal(working,w=p$window,fun='median',na.rm=TRUE,na.policy='omit',fillvalue=NA,filename=tmp('median'),overwrite=TRUE,wopt=wo)
    supported<-is.finite(candidate)&den>=p$min_support-1e-12&den>0
    retained<-glob(ifel(is.na(base),0,ifel(supported,0,1)),'sum')
    accepted<-supported
    if(p$max_change_m>0){
      within<-abs(candidate-base)<=p$max_change_m
      guard_rejected<-glob(ifel(is.na(base),0,ifel(supported&!within,1,0)),'sum')
      accepted<-supported&within
    }
    progress('Write final DTM on original grid',68)
    # No smoothing into remaining NoData. A rejected final candidate retains the
    # gap-filled baseline (not the optional median intermediate). No clipping.
    smooth<-ifel(is.na(base),NA,ifel(accepted,candidate,base),filename=file_out('DTM_smoothed.tif'),overwrite=FALSE,wopt=wo)
  }
  if(!isTRUE(compareGeom(original,smooth,stopOnError=FALSE))||glob(is.na(base)!=is.na(smooth),'sum')!=0)stop('Output grid or post-fill mask changed during smoothing.')
  progress('Write elevation difference and statistics',78)
  # Difference exists only at originally valid cells; a filled cell has no original
  # reference elevation and must not be interpreted as zero change.
  delta<-writeRaster(smooth-original,file_out('DTM_difference.tif'),overwrite=FALSE,wopt=wo)
  changed<-glob(abs(delta)>0,'sum')
  stats<-list(valid_cells=valid,filled_cells=filled_n,output_valid_cells=valid+filled_n,remaining_nodata_cells=ncell(original)-valid-filled_n,changed_cells=changed,retained_low_support_cells=retained,retained_change_guard_cells=guard_rejected,mean_change_m=glob(delta,'mean'),rmse_change_m=glob(delta,'rms'),mae_change_m=glob(abs(delta),'mean'),min_change_m=glob(delta,'min'),max_change_m=glob(delta,'max'),max_abs_change_m=glob(abs(delta),'max'),review_threshold_m=p$review_m,review_cells=if(p$review_m>0)glob(abs(delta)>p$review_m,'sum')else NULL)
  write_json(stats,file_out('change_summary.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
  result<-list(status='COMPLETED_REVIEW_REQUIRED',mode='SMOOTH',app_version='0.2.1',original_source=normalizePath(p$input,winslash='/',mustWork=TRUE),original_size_bytes=file.info(p$input)$size,original_modified=as.character(file.info(p$input)$mtime),source_unchanged_by_application=TRUE,method=p$method,kernel_rows=nrow(w),kernel_cols=ncol(w),resolution_m=rr,crs=cr$wkt,fill=fill_details,change=stats,checkpoint_qc=NULL,software=list(R=R.version.string,terra=as.character(packageVersion('terra'))),parameters=p)
  if(!is.null(cp)){
    progress('Compare independent checkpoints',90)
    xy<-as.matrix(cp[c('X','Y')]);a<-terra::extract(original,xy,method='simple')[,1];b<-terra::extract(smooth,xy,method='simple')[,1];ok<-is.finite(a)&is.finite(b);new<-!is.finite(a)&is.finite(b)
    cp$original_z<-a;cp$smoothed_z<-b;cp$original_residual_m<-a-cp$Z;cp$smoothed_residual_m<-b-cp$Z;cp$paired_valid<-ok;cp$filled_only<-new
    write.csv(cp,file_out('checkpoint_residuals.csv'),row.names=FALSE)
    result$checkpoint_qc<-list(total=nrow(cp),paired_n=sum(ok),paired_coverage=sum(ok)/nrow(cp),original_coverage=sum(is.finite(a))/nrow(cp),output_coverage=sum(is.finite(b))/nrow(cp),original=metric_summary(cp$original_residual_m[ok]),smoothed=metric_summary(cp$smoothed_residual_m[ok]),newly_filled=metric_summary(cp$smoothed_residual_m[new]))
    write_json(result$checkpoint_qc,file_out('checkpoint_summary.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
  }
  write_json(result,file_out('manifest.tmp'),auto_unbox=TRUE,pretty=TRUE,na='null');if(!file.rename(file_out('manifest.tmp'),file_out('manifest.json')))stop('Manifest commit failed.')
  # Release temporary SpatRaster references before scratch deletion on Windows.
  objs<-intersect(c('base','working','smooth','delta','den','num','candidate','supported','accepted','within'),ls())
  rm(list=objs);gc(FALSE);unlink(scratch,recursive=TRUE)
  if(dir.exists(scratch))event('WARNING','Temporary scratch files remain; remove after application exits if needed.')
  progress('Complete — review QC',100);event('INFO','Final DTM saved. Review provenance, signed differences, checkpoints and drainage profiles. Original source not modified.')
}
tryCatch(main(),error=function(e){event('FATAL',conditionMessage(e));quit(save='no',status=1L)})
