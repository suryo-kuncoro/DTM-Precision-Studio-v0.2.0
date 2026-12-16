# Mandatory Windows CI: raster-only pipeline, masks, weights, paired checkpoints.
suppressPackageStartupMessages({library(terra);library(jsonlite)})
parse('r/smoothing_pipeline.R')
root<-tempfile('smoothing synthetic ');dir.create(root)
r<-rast(nrows=11,ncols=11,xmin=500000,xmax=500011,ymin=100000,ymax=100011,crs='EPSG:32647');v<-rep(10,ncell(r));v[61]<-20;v[1]<-NA_real_;values(r)<-v
src<-file.path(root,'original.tif');writeRaster(r,src,overwrite=TRUE,wopt=list(datatype='FLT8S'));hash<-tools::md5sum(src)
xy<-xyFromCell(r,c(61,62,1));cp<-data.frame(X=xy[,1],Y=xy[,2],Z=10);check<-file.path(root,'check.csv');write.csv(cp,check,row.names=FALSE)
for(method in c('GAUSSIAN','MEDIAN')){
 out<-file.path(root,method);dir.create(out);cfg<-list(mode='SMOOTH',input=src,output=root,run_dir=out,checkpoints=check,method=method,sigma_m=1,window=3,min_support=.5,review_m=.1,confirm_units=TRUE)
 config<-file.path(out,'run_config.json');write_json(cfg,config,auto_unbox=TRUE);exe<-file.path(R.home('bin'),if(.Platform$OS.type=='windows')'Rscript.exe'else'Rscript');rc<-system2(exe,c('--vanilla',shQuote(normalizePath('r/smoothing_pipeline.R')),shQuote(config)));stopifnot(rc==0L,file.exists(file.path(out,'manifest.json')))
 s<-rast(file.path(out,'DTM_smoothed.tif'));d<-rast(file.path(out,'DTM_difference.tif'));sv<-values(s,mat=FALSE);dv<-values(d,mat=FALSE);stopifnot(compareGeom(r,s),identical(is.na(v),is.na(sv)),max(abs(dv-(sv-v)),na.rm=TRUE)<1e-9,identical(hash,tools::md5sum(src)))
 expected<-if(method=='MEDIAN')10 else 10+10/sum(outer(-3:3,-3:3,function(y,x)exp(-(x^2+y^2)/2)))
 stopifnot(abs(sv[61]-expected)<1e-8,abs(sv[121]-10)<1e-8)
 m<-fromJSON(file.path(out,'manifest.json'));stopifnot(m$checkpoint_qc$paired_n==2,m$checkpoint_qc$smoothed$rmse_m<m$checkpoint_qc$original$rmse_m,m$change$valid_cells==120,m$change$review_cells>0)
}
# Constant surface with a NoData hole and full neighborhood requirement.
c<-rast(r);values(c)<-replace(rep(7,ncell(c)),61,NA_real_);src2<-file.path(root,'constant.tif');writeRaster(c,src2);out<-file.path(root,'constant');dir.create(out);cfg<-list(mode='SMOOTH',input=src2,output=root,run_dir=out,checkpoints='',method='GAUSSIAN',sigma_m=1,window=3,min_support=1,review_m=0,confirm_units=TRUE);config<-file.path(out,'run_config.json');write_json(cfg,config,auto_unbox=TRUE);rc<-system2(exe,c('--vanilla',shQuote(normalizePath('r/smoothing_pipeline.R')),shQuote(config)));stopifnot(rc==0L);a<-values(rast(file.path(out,'DTM_smoothed.tif')),mat=FALSE);stopifnot(is.na(a[61]),max(abs(a-7),na.rm=TRUE)<1e-8)
cat('Raster smoothing tests passed.\n')
