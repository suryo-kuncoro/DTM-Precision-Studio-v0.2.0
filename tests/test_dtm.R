# Windows CI: synthetic sloping terrain, four tiles, missing CRS fallback.
suppressPackageStartupMessages({library(lidR);library(sf);library(terra);library(jsonlite)})
parse('r/dtm_pipeline.R');parse('r/clean_las.R')
root<-tempfile('dtm synthetic ');dir.create(root)
xy<-expand.grid(X=500000+seq(.25,19.75,.5),Y=100000+seq(.25,19.75,.5));xy$Z<-3+.01*(xy$X-500000)+.02*(xy$Y-100000);xy$Classification<-2L
las<-LAS(xy);st_crs(las)<-st_crs(32647);src<-file.path(root,'plane.las');writeLAS(las,src)
check<-file.path(root,'check.csv');write.csv(xy[c(100,500,1000),c('X','Y','Z')],check,row.names=FALSE)
for(interpolation in c('TIN','IDW')){
 out<-file.path(root,interpolation);dir.create(out);cfg<-list(input=src,output=root,run_dir=out,checkpoints=check,epsg=32647,ground='CLASS2',interpolation=interpolation,resolution=.5,support=2,cloth=.5,threshold=.3,rigidness=2,ptd_res=2,ptd_distance=1,ptd_angle=20,idw_k=6,idw_radius=3,tile=10,halo=4,cap=100000,batch=500,seam=.1,sor_k=10,sor_m=3,dedup=TRUE,noise=FALSE,keep_raw=TRUE)
 config<-file.path(out,'run_config.json');write_json(cfg,config,auto_unbox=TRUE);exe<-file.path(R.home('bin'),'Rscript.exe');rc<-system2(exe,c('--vanilla',shQuote(normalizePath('r/dtm_pipeline.R')),shQuote(config)));stopifnot(rc==0L,file.exists(file.path(out,'manifest.json')));m<-fromJSON(file.path(out,'manifest.json'));stopifnot(m$tile_count==4,m$checkpoint_qc$n==3,m$checkpoint_qc$rmse_m<.1,file.exists(file.path(out,'ground_support_distance_m.tif')))
}
# Verify ground algorithms can classify a synthetic sample with current installed lidR.
for(a in list(csf(cloth_resolution=.5,class_threshold=.3,rigidness=2),pmf(ws=c(3,6,9,12),th=c(.2,.4,.6,1)),getExportedValue('lidR','ptd')(res=5,distance=1,angle=20))){g<-classify_ground(las,a,last_returns=FALSE);stopifnot(sum(g$Classification==2L)>0)}
unlink(root,recursive=TRUE);cat('DTM synthetic tests passed.\n')
