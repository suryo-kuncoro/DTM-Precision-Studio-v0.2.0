# DTM-only pipeline. Bounded disk-backed windows; no point thinning.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Usage: Rscript dtm_pipeline.R run_config.json')
suppressPackageStartupMessages({library(lidR);library(sf);library(terra);library(jsonlite)})
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]);source(file.path(dirname(script),'clean_las.R'))
cfg <- fromJSON(args[1]); run <- normalizePath(cfg$run_dir,winslash='/',mustWork=TRUE); stage <- 'validation'; logpath <- file.path(run,'analysis.log')
event <- function(level,msg){cat(sprintf('[%s] [%s] %s\n',stage,level,msg),file=logpath,append=TRUE);cat('APP_EVENT:',toJSON(list(type='log',level=level,stage=stage,message=msg),auto_unbox=TRUE),'\n',sep='');flush.console()}
progress <- function(s,p){stage<<-s;cat('APP_EVENT:',toJSON(list(type='progress',stage=s,progress=p),auto_unbox=TRUE),'\n',sep='');flush.console()}
countarg <- function(x){stopifnot(length(x)==1,is.finite(x),x>0,x==floor(x),x<=2^53-1);sprintf('%.0f',x)}
stream <- function(a){exe<-Sys.getenv('LIDR_STREAM_EXE');if(!file.exists(exe))stop('Streaming helper missing.');Sys.setenv(LIDR_STREAM_LOG=logpath);rc<-system2(exe,vapply(a,shQuote,character(1)),stdout='',stderr='');if(rc!=0L)stop('Streaming helper failed; partial split is not valid.')}
metric_summary <- function(r){r<-r[is.finite(r)];if(!length(r))return(list(n=0,bias_m=NA,rmse_m=NA,mae_m=NA,nmad_m=NA,p95_abs_m=NA));list(n=length(r),bias_m=mean(r),rmse_m=sqrt(mean(r^2)),mae_m=mean(abs(r)),nmad_m=1.4826*median(abs(r-median(r))),p95_abs_m=unname(quantile(abs(r),.95)))}
main <- function(){
  p<-cfg;stopifnot(file.exists(p$input),p$ground%in%c('CSF','PTD','PMF','CLASS2'),p$interpolation%in%c('TIN','IDW'))
  t<-p$tile;h<-p$halo;r<-p$resolution;pad<-ceiling(h/r)*r
  stopifnot(is.finite(t),t==floor(t),t>0,h>0,h<t,r>0,abs(t/r-round(t/r))<1e-7,((t+2*pad)/r)^2<=1e7,p$support>=0,p$support<=h,p$idw_radius>0,p$idw_radius<=h,p$cap>=1000,p$cap<=1e8,p$batch>=1,p$batch<=2e6)
  if(p$ground=='PTD'&&(!'ptd'%in%getNamespaceExports('lidR')||p$ptd_res>h))stop('PTD unavailable in installed lidR or seed grid exceeds halo.')
  if(p$ground=='PMF'&&h<12)stop('PMF trial preset requires halo >=12 m.')
  if(p$ground=='CSF'&&p$cloth>h)stop('Cloth resolution must not exceed halo.')
  terraOptions(tempdir=run,progress=0)
  lidR::set_lidr_threads(1)
  meta<-file.path(run,'input_header.json');stream(c('inspect',p$input,meta));a<-fromJSON(meta);n<-as.numeric(a$points);stopifnot(is.finite(n),n>0,n<=2^53-1)
  cr<-if(is.null(a$crs_wkt))st_crs(NA)else st_crs(a$crs_wkt)
  if(is.na(cr)&&p$epsg>0)cr<-st_crs(as.integer(p$epsg))
  if(is.na(cr)||!isTRUE(st_is_longlat(cr)==FALSE)||!isTRUE(tolower(cr$units_gdal)%in%c('metre','meter','metres','meters','m')))stop('A projected CRS in metres is required. Supply the correct fallback EPSG only if missing.')
  event('INFO',sprintf('Source: %.0f points | CRS: %s | %s + %s',n,cr$input,p$ground,p$interpolation))
  checkpoints<-NULL
  if(nzchar(p$checkpoints)){checkpoints<-read.csv(p$checkpoints,stringsAsFactors=FALSE);stopifnot(all(c('X','Y','Z')%in%names(checkpoints)),nrow(checkpoints)>0,all(vapply(checkpoints[c('X','Y','Z')],is.numeric,logical(1))),all(is.finite(as.matrix(checkpoints[c('X','Y','Z')]))));event('INFO','Checkpoints must be independent surveyed ground, in identical CRS and vertical datum.')}
  raw<-file.path(run,'raw_tiles');progress('Streaming input',5);stream(c('split',p$input,raw,'--tile',countarg(t),'--batch',countarg(p$batch),'--limit',countarg(p$cap)))
  ix<-read.csv(file.path(raw,'tiles.csv'),colClasses=c('numeric','numeric','numeric','character'));stopifnot(nrow(ix)>0,sum(ix$n)==n,!anyDuplicated(paste(ix$ix,ix$iy)),all(file.exists(file.path(raw,ix$file))))
  keys<-paste(ix$ix,ix$iy,sep=':');lookup<-setNames(seq_len(nrow(ix)),keys)
  neighbors<-function(j){k<-expand.grid(x=ix$ix[j]+(-1:1),y=ix$iy[j]+(-1:1));unname(na.omit(lookup[paste(k$x,k$y,sep=':')]))}
  for(j in seq_len(nrow(ix)))if(sum(ix$n[neighbors(j)])>p$cap)stop('Buffered window upper bound exceeds cap at ',keys[j],'. Reduce tile size or adjust cap if RAM permits.')
  dir.create(file.path(run,'dtm_tiles'));dir.create(file.path(run,'support_tiles'));dir.create(file.path(run,'overlap_tiles'))
  dpaths<-spaths<-opaths<-rep('',nrow(ix));qc<-vector('list',nrow(ix));wo<-list(datatype='FLT8S',gdal=c('COMPRESS=DEFLATE','BIGTIFF=YES','TILED=YES'))
  tpl<-function(x,y,x1,y1)rast(xmin=x,xmax=x1,ymin=y,ymax=y1,resolution=r,crs=cr$wkt)
  event('INFO','Local classification and interpolation with halo. Not assumed equivalent to global processing. No normalization, no tree metrics.')
  for(j in seq_len(nrow(ix))){
    x<-ix$ix[j]*t;y<-ix$iy[j]*t;x1<-x+t;y1<-y+t;lab<-sprintf('Tile %d/%d [%s]',j,nrow(ix),keys[j]);progress(lab,10+70*(j-1)/nrow(ix));event('INFO',paste(lab,'read buffered window'))
    f<-sprintf('-inside %.10f %.10f %.10f %.10f',x-h-1e-7,y-h-1e-7,x1+h+1e-7,y1+h+1e-7)
    g<-readLAS(file.path(raw,ix$file[neighbors(j)]),select='xyzc',filter=f)
    if(is.null(g)||npoints(g)==0)stop(lab,': empty buffered window.')
    if(is.na(st_crs(g)))st_crs(g)<-cr
    if(!isTRUE(st_crs(g)==cr))stop(lab,': CRS mismatch.')
    nc<-sum(g$X>=x&g$X<x1&g$Y>=y&g$Y<y1);if(nc!=ix$n[j]||npoints(g)>p$cap)stop(lab,': core count or window limit mismatch.')
    g<-large_clean_las(g)
    if(isTRUE(p$dedup))g<-filter_duplicates(g)
    if(isTRUE(p$noise)){g<-classify_noise(g,sor(k=as.integer(p$sor_k),m=p$sor_m));g<-filter_poi(g,Classification!=18L)}
    if(npoints(g)>0&&p$ground!='CLASS2'){
      event('INFO',paste(lab,p$ground,'ground classification'))
      alg<-switch(p$ground,CSF=csf(cloth_resolution=p$cloth,class_threshold=p$threshold,rigidness=as.integer(p$rigidness)),PTD=getExportedValue('lidR','ptd')(res=p$ptd_res,distance=p$ptd_distance,angle=p$ptd_angle),PMF=pmf(ws=c(3,6,9,12),th=c(.2,.4,.6,1)))
      g<-classify_ground(g,alg,last_returns=FALSE)
    }
    lay<-tpl(x-pad,y-pad,x1+pad,y1+pad);ground_n<-sum(g$Classification==2L);core_ground<-sum(g$Classification==2L&g$X>=x&g$X<x1&g$Y>=y&g$Y<y1)
    # Empty/insufficient support is explicitly NoData, never a synthetic elevation.
    dt<-lay;values(dt)<-NA_real_;dist<-dt
    if(ground_n>=3){
      gg<-filter_poi(g,Classification==2L);event('INFO',paste(lab,'terrain interpolation'))
      interp<-if(p$interpolation=='TIN')tin(extrapolate=knnidw(k=3L,p=1,rmax=p$idw_radius))else knnidw(k=as.integer(p$idw_k),p=2,rmax=p$idw_radius)
      # Interpolation failures (e.g. collinear ground) are not silently replaced.
      dt<-rasterize_terrain(gg,res=lay,algorithm=interp,use_class=2L,pkg='terra');if(!isTRUE(compareGeom(dt,lay,stopOnError=FALSE)))stop(lab,': unexpected terrain grid.')
      dens<-rasterize_density(gg,res=lay,pkg='terra');occ<-ifel(!is.na(dens)&dens>0,1,NA);dist<-distance(occ)
      if(p$support>0)dt<-ifel(dist<=p$support,dt,NA)
      rm(gg,dens,occ)
    }else event('WARNING',paste(lab,'fewer than three ground points; core is NoData.'))
    core<-crop(dt,ext(x,x1,y,y1),snap='near');dc<-crop(dist,ext(x,x1,y,y1),snap='near');valid<-sum(is.finite(values(core,mat=FALSE)))
    dpaths[j]<-file.path(run,'dtm_tiles',sprintf('dtm_%06d.tif',j));spaths[j]<-file.path(run,'support_tiles',sprintf('support_%06d.tif',j));opaths[j]<-file.path(run,'overlap_tiles',sprintf('overlap_%06d.tif',j));writeRaster(core,dpaths[j],overwrite=TRUE,wopt=wo);writeRaster(dc,spaths[j],overwrite=TRUE,wopt=wo);writeRaster(dt,opaths[j],overwrite=TRUE,wopt=wo)
    qc[[j]]<-data.frame(tile=keys[j],input_points=ix$n[j],buffer_ground_points=ground_n,core_ground_points=core_ground,valid_cells=valid,total_cells=ncell(core),coverage=valid/ncell(core));write.table(qc[[j]],file.path(run,'tile_qc.csv'),sep=',',row.names=FALSE,col.names=j==1,append=j>1)
    event('INFO',sprintf('%s complete | core ground %.0f | DTM coverage %.1f%%',lab,core_ground,100*valid/ncell(core)));rm(g,dt,dist,core,dc,lay);gc(FALSE)
  }
  progress('Seam QC',82);seams<-list();seamfile<-file.path(run,'seam_qc.csv');writeLines('tile_a,tile_b,joint_cells,overlap_cells,p95_abs_m,rmse_m,status',seamfile)
  for(j in seq_len(nrow(ix))){for(d in list(c(1,0),c(0,1),c(1,1),c(1,-1))){k<-unname(lookup[paste(ix$ix[j]+d[1],ix$iy[j]+d[2],sep=':')]);if(is.na(k))next;aa<-rast(opaths[j]);bb<-rast(opaths[k]);ee<-terra::intersect(ext(aa),ext(bb));if(is.null(ee))next;aa<-crop(aa,ee,snap='near');bb<-crop(bb,ee,snap='near');if(!isTRUE(compareGeom(aa,bb,stopOnError=FALSE)))stop('Seam grids mismatch.');v<-values(aa,mat=FALSE)-values(bb,mat=FALSE);m<-metric_summary(v);status<-if(m$n==0)'NO_JOINT_SUPPORT'else if(m$p95_abs_m>p$seam)'REVIEW'else 'PASS';line<-data.frame(tile_a=keys[j],tile_b=keys[k],joint_cells=m$n,overlap_cells=length(v),p95_abs_m=m$p95_abs_m,rmse_m=m$rmse_m,status=status);write.table(line,seamfile,sep=',',row.names=FALSE,col.names=FALSE,append=TRUE);seams[[length(seams)+1L]]<-status};if(j%%500==0)event('INFO',sprintf('Seam checks: %d/%d tiles',j,nrow(ix)))}
  progress('GeoTIFF export',90);mosaic<-function(paths,out){v<-if(length(paths)==1)rast(paths[1])else terra::vrt(paths);writeRaster(v,out,overwrite=TRUE,wopt=wo);if(!file.exists(out))stop('Raster export failed.');rast(out)}
  dtm<-mosaic(dpaths,file.path(run,'DTM.tif'));mosaic(spaths,file.path(run,'ground_support_distance_m.tif'))
  tab<-do.call(rbind,qc);if(sum(tab$valid_cells)==0)stop('All DTM cells are NoData. Review ground classification.')
  result<-list(status='COMPLETED_REVIEW_REQUIRED',mode='GENERATE',app_version='0.2.1',source=p$input,point_count=sprintf('%.0f',n),tile_count=nrow(ix),ground_method=p$ground,interpolation=p$interpolation,crs=cr$wkt,coverage_of_occupied_tile_cells=sum(tab$valid_cells)/sum(tab$total_cells),seam_review_count=sum(unlist(seams)%in%c('REVIEW','NO_JOINT_SUPPORT')),seam_pairs=length(seams),checkpoint_qc=NULL,software=list(R=R.version.string,lidR=as.character(packageVersion('lidR')),terra=as.character(packageVersion('terra'))),parameters=p)
  if(!is.null(checkpoints)){pred<-terra::extract(dtm,as.matrix(checkpoints[c('X','Y')]))[,1];checkpoints$DTM_Z<-pred;checkpoints$residual_m<-pred-checkpoints$Z;write.csv(checkpoints,file.path(run,'checkpoint_residuals.csv'),row.names=FALSE);result$checkpoint_qc<-c(metric_summary(checkpoints$residual_m),list(total=nrow(checkpoints),coverage=sum(is.finite(pred))/nrow(checkpoints)))}
  write_json(result,file.path(run,'manifest.tmp'),auto_unbox=TRUE,pretty=TRUE,na='null');if(!file.rename(file.path(run,'manifest.tmp'),file.path(run,'manifest.json')))stop('Manifest commit failed.')
  if(!isTRUE(p$keep_raw))unlink(raw,recursive=TRUE)
  progress('Complete — review QC',100);event('INFO','DTM exported. Review coverage, seam QC and independent checkpoints before use.')
}
tryCatch(main(),error=function(e){event('FATAL',conditionMessage(e));quit(save='no',status=1L)})
