# Independent raster-only terrain post-processing. Original raster is read-only.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Usage: Rscript smoothing_pipeline.R run_config.json')
suppressPackageStartupMessages({library(terra);library(sf);library(jsonlite)})
p <- fromJSON(args[1]); run <- normalizePath(p$run_dir,winslash='/',mustWork=TRUE)
stage <- 'validation'; logpath <- file.path(run,'analysis.log')
event <- function(level,msg){cat(sprintf('[%s] [%s] %s\n',stage,level,msg),file=logpath,append=TRUE);cat('APP_EVENT:',toJSON(list(type='log',level=level,stage=stage,message=msg),auto_unbox=TRUE),'\n',sep='');flush.console()}
progress <- function(s,n){stage<<-s;cat('APP_EVENT:',toJSON(list(type='progress',stage=s,progress=n),auto_unbox=TRUE),'\n',sep='');flush.console()}
metric_summary <- function(r){r<-r[is.finite(r)];if(!length(r))return(list(n=0,bias_m=NA,rmse_m=NA,mae_m=NA,nmad_m=NA,p95_abs_m=NA));list(n=length(r),bias_m=mean(r),rmse_m=sqrt(mean(r^2)),mae_m=mean(abs(r)),nmad_m=1.4826*median(abs(r-median(r))),p95_abs_m=unname(quantile(abs(r),.95)))}
scalar <- function(x,lo,hi){is.numeric(x)&&length(x)==1L&&is.finite(x)&&x>=lo&&x<=hi}
main <- function(){
  progress('Validate DTM input',2)
  stopifnot(file.exists(p$input),p$method%in%c('GAUSSIAN','MEDIAN'),scalar(p$sigma_m,.001,100),scalar(p$window,3,31),p$window==floor(p$window),p$window%%2==1,scalar(p$min_support,0,1),scalar(p$review_m,0,1000))
  scratch<-file.path(run,'scratch');dir.create(scratch);terraOptions(tempdir=scratch,memfrac=.35,todisk=TRUE,datatype="FLT8S",progress=0)
  wo<-list(datatype='FLT8S',gdal=c('COMPRESS=DEFLATE','BIGTIFF=YES','TILED=YES'))
  file_out<-function(name)file.path(run,name)
  original<-rast(p$input);if(nlyr(original)!=1L)stop('Select a single-band elevation GeoTIFF.')
  cr<-st_crs(crs(original));if(is.na(cr)||!isTRUE(st_is_longlat(cr)==FALSE)||!isTRUE(tolower(cr$units_gdal)%in%c('metre','meter','metres','meters','m')))stop('DTM must have a valid projected CRS in metres. Fix metadata or reproject outside this module.')
  rr<-res(original);if(any(!is.finite(rr))||any(rr<=0))stop('Invalid raster resolution.')
  glob<-function(x,f) as.numeric(global(x,f,na.rm=TRUE)[1,1])
  valid<-glob(original,'notNA');if(valid<=0||!is.finite(glob(original,'min'))||!is.finite(glob(original,'max')))stop('Raster is empty or contains non-finite elevations.')
  # Vertical units/datum must be confirmed by the operator; CRS alone cannot prove them.
  if(!isTRUE(p$confirm_units))stop('Confirm elevations are in metres and checkpoints use the same vertical datum.')
  cp<-NULL;if(nzchar(p$checkpoints)){cp<-read.csv(p$checkpoints,stringsAsFactors=FALSE);stopifnot(all(c('X','Y','Z')%in%names(cp)),nrow(cp)>0,all(vapply(cp[c('X','Y','Z')],is.numeric,logical(1))),all(is.finite(as.matrix(cp[c('X','Y','Z')]))));if(any(c('original_z','smoothed_z','original_residual_m','smoothed_residual_m','paired_valid')%in%names(cp)))stop('Checkpoint CSV contains reserved output column names.')}
  if(p$method=='GAUSSIAN'){
    nx<-ceiling(3*p$sigma_m/rr[1]);ny<-ceiling(3*p$sigma_m/rr[2]);if(nx>50||ny>50)stop('Gaussian kernel exceeds 101 cells per axis. Reduce sigma or use an appropriate raster resolution.')
    w<-outer((-ny:ny)*rr[2],(-nx:nx)*rr[1],function(y,x)exp(-(x^2+y^2)/(2*p$sigma_m^2)));w<-w/sum(w)
  }else{w<-matrix(1/(p$window^2),p$window,p$window)}
  event('INFO',sprintf('%s | kernel %d x %d cells | resolution %.6g x %.6g m | valid input cells %.0f',p$method,nrow(w),ncol(w),rr[1],rr[2],valid))
  progress('Calculate valid neighborhood support',15)
  present<-ifel(is.na(original),0,1,filename=file.path(scratch,'valid.tif'),overwrite=TRUE,wopt=wo)
  den<-focal(present,w=w,fun='sum',na.rm=TRUE,fillvalue=0,filename=file.path(scratch,'support.tif'),overwrite=TRUE,wopt=wo)
  progress('Apply raster filter',35)
  if(p$method=='GAUSSIAN'){
    num<-focal(original,w=w,fun='sum',na.rm=TRUE,fillvalue=NA,filename=file.path(scratch,'weighted_sum.tif'),overwrite=TRUE,wopt=wo)
    candidate<-num/den
  }else candidate<-focal(original,w=p$window,fun='median',na.rm=TRUE,na.policy='omit',fillvalue=NA,filename=file.path(scratch,'median.tif'),overwrite=TRUE,wopt=wo)
  # Never fill source NoData. Leave poorly supported or undefined estimates unchanged.
  progress('Preserve source mask and write DTM',55)
  accepted<-is.finite(candidate)&den>=p$min_support-1e-12&den>0
  smooth<-ifel(is.na(original),NA,ifel(accepted,candidate,original),filename=file_out('DTM_smoothed.tif'),overwrite=FALSE,wopt=wo)
  if(!isTRUE(compareGeom(original,smooth,stopOnError=FALSE))||glob(is.na(original)!=is.na(smooth),'sum')!=0)stop('Output grid or NoData mask changed.')
  progress('Write elevation difference and statistics',75)
  delta<-writeRaster(smooth-original,file_out('DTM_difference.tif'),overwrite=FALSE,wopt=wo)
  changed<-glob(abs(delta)>0,'sum'); retained<-glob(ifel(is.na(original),0,ifel(accepted,0,1)),'sum')
  stats<-list(valid_cells=valid,changed_cells=changed,retained_low_support_cells=retained,mean_change_m=glob(delta,'mean'),rmse_change_m=glob(delta,'rms'),mae_change_m=glob(abs(delta),'mean'),min_change_m=glob(delta,'min'),max_change_m=glob(delta,'max'),max_abs_change_m=glob(abs(delta),'max'),review_threshold_m=p$review_m,review_cells=if(p$review_m>0)glob(abs(delta)>p$review_m,'sum')else NULL)
  write_json(stats,file_out('change_summary.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
  result<-list(status='COMPLETED_REVIEW_REQUIRED',mode='SMOOTH',app_version='0.2.0',original_source=normalizePath(p$input,winslash='/',mustWork=TRUE),original_size_bytes=file.info(p$input)$size,original_modified=as.character(file.info(p$input)$mtime),source_unchanged_by_application=TRUE,method=p$method,kernel_rows=nrow(w),kernel_cols=ncol(w),resolution_m=rr,crs=cr$wkt,change=stats,checkpoint_qc=NULL,software=list(R=R.version.string,terra=as.character(packageVersion('terra'))),parameters=p)
  if(!is.null(cp)){
    progress('Compare independent checkpoints',90)
    xy<-as.matrix(cp[c('X','Y')]);a<-terra::extract(original,xy,method='simple')[,1];b<-terra::extract(smooth,xy,method='simple')[,1];ok<-is.finite(a)&is.finite(b)
    cp$original_z<-a;cp$smoothed_z<-b;cp$original_residual_m<-a-cp$Z;cp$smoothed_residual_m<-b-cp$Z;cp$paired_valid<-ok
    write.csv(cp,file_out('checkpoint_residuals.csv'),row.names=FALSE)
    result$checkpoint_qc<-list(total=nrow(cp),paired_n=sum(ok),paired_coverage=sum(ok)/nrow(cp),original=metric_summary(cp$original_residual_m[ok]),smoothed=metric_summary(cp$smoothed_residual_m[ok]))
    write_json(result$checkpoint_qc,file_out('checkpoint_summary.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
  }
  write_json(result,file_out('manifest.tmp'),auto_unbox=TRUE,pretty=TRUE,na='null');if(!file.rename(file_out('manifest.tmp'),file_out('manifest.json')))stop('Manifest commit failed.')
  # Release file-backed temporary objects before deleting scratch on Windows.
  rm(present,den,candidate,accepted,smooth,delta);if(exists('num',inherits=FALSE))rm(num);gc(FALSE)
  unlink(scratch,recursive=TRUE);if(dir.exists(scratch))event('WARNING','Temporary scratch files remain; remove after application exits if needed.')
  progress('Complete — review QC',100);event('INFO','Smoothed DTM and signed difference saved. Original source not modified. Review checkpoints and microtopography; smoothing is not automatic accuracy improvement.')
}
tryCatch(main(),error=function(e){event('FATAL',conditionMessage(e));quit(save='no',status=1L)})
