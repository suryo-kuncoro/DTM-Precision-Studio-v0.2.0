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
# Reconstruction: recover a small bounded hole, never expand straight outer
# edges or propagate into a large hole. Keep measured cells exact with filter off.
g<-rast(nrows=25,ncols=25,xmin=500000,xmax=500025,ymin=100000,ymax=100025,crs='EPSG:32647')
z<-matrix(7,25,25);z[,1:2]<-NA_real_;z[12:14,6:8]<-NA_real_;z[11:17,17:23]<-NA_real_
gv<-as.vector(t(z));values(g)<-gv;gp<-file.path(root,'holes.tif');writeRaster(g,gp,wopt=list(datatype='FLT8S'));ghash<-tools::md5sum(gp)
out<-file.path(root,'fill');dir.create(out)
gcells<-c(cellFromRowCol(g,13,7),cellFromRowCol(g,14,20),cellFromRowCol(g,12,2),cellFromRowCol(g,10,10))
gxy<-xyFromCell(g,gcells);gcheck<-file.path(root,'fill_check.csv');write.csv(data.frame(X=gxy[,1],Y=gxy[,2],Z=7),gcheck,row.names=FALSE)
cfg<-list(mode='SMOOTH',input=gp,output=root,run_dir=out,checkpoints=gcheck,method='NONE',sigma_m=.75,window=3,min_support=.5,review_m=.1,confirm_units=TRUE,fill_gaps=TRUE,fill_radius_m=3,fill_min_fraction=.15,median_first=FALSE,max_change_m=0)
invoke<-function(cfg){config<-file.path(cfg$run_dir,'run_config.json');write_json(cfg,config,auto_unbox=TRUE);system2(exe,c('--vanilla',shQuote(normalizePath('r/smoothing_pipeline.R')),shQuote(config)))}
stopifnot(invoke(cfg)==0L)
gs<-rast(file.path(out,'DTM_smoothed.tif'));gf<-rast(file.path(out,'DTM_gap_filled.tif'));gm<-values(rast(file.path(out,'DTM_provenance.tif')),mat=FALSE);gd<-values(rast(file.path(out,'DTM_difference.tif')),mat=FALSE);a<-values(gs,mat=FALSE)
stopifnot(compareGeom(g,gs),compareGeom(g,gf),identical(a,values(gf,mat=FALSE)),identical(ghash,tools::md5sum(gp)),all(a[!is.na(gv)]==gv[!is.na(gv)]),abs(a[gcells[1]]-7)<1e-9,is.na(a[gcells[2]]),is.na(a[gcells[3]]),all(gm[gcells]==c(2,0,0,1)),is.na(gd[gcells[1]]),all(gd[!is.na(gv)]==0))
# The nine small-hole cells should all have four-direction original support.
small<-as.vector(t(row(z)>=12&row(z)<=14&col(z)>=6&col(z)<=8))
stopifnot(all(abs(a[small]-7)<1e-9),all(gm[small]==2),all(gm[!is.na(gv)]==1))
m<-fromJSON(file.path(out,'manifest.json'));stopifnot(m$fill$new_cells==sum(is.na(gv)&is.finite(a)),m$checkpoint_qc$paired_n==1,m$checkpoint_qc$newly_filled$n==1,m$checkpoint_qc$output_coverage==.5)
# A guard rejects large candidate changes and preserves the input, not clipping.
out<-file.path(root,'guard');dir.create(out)
cfg<-list(mode='SMOOTH',input=src,output=root,run_dir=out,checkpoints='',method='GAUSSIAN',sigma_m=1,window=3,min_support=.5,review_m=.1,confirm_units=TRUE,fill_gaps=FALSE,median_first=TRUE,max_change_m=.2)
stopifnot(invoke(cfg)==0L)
a<-values(rast(file.path(out,'DTM_smoothed.tif')),mat=FALSE)
m<-fromJSON(file.path(out,'manifest.json'));stopifnot(a[61]==20,is.na(a[1]),m$change$retained_change_guard_cells>0,identical(hash,tools::md5sum(src)))
cat('Bounded gap reconstruction and smoothing guard tests passed.\n')
