library('ncdf4')
library('ncdf4.helpers')
library('matlab')
library('fields')
library('raster')
library('zoo')
setwd("/storage/home/hcoda1/5/pfremont3/p-jweitz3-0/model_double_gyre/variables_extraction")
r <- raster(nrow=3, ncol=3)
values(r) <- 1:ncell(r)
s <- raster(nrow=10, ncol=10)
s <- resample(r, s, method='bilinear')

data <- ncdf4::nc_open('mld_DT02_c1m_reg2.0.nc')
data_mld <- ncvar_get(data, 'mld')


lim_north_n=66
lim_south_n=40
lim_north_s=38
lim_south_s=12

lim_east_n = -10
lim_west_n = -62
lim_east_s = -16
lim_west_s = -68

data_grid_n <- expand.grid(lats=seq(lim_south_n, lim_north_n, 2), 
                           longs=seq(lim_west_n, lim_east_n, 2))
data_grid_s <- expand.grid(lats=seq(lim_south_s, lim_north_s, 2), 
                           longs=seq(lim_west_s, lim_east_s, 2))

pdf(file='area.pdf',width=123,height=50)
maps::map(database="world",fill=T,col="grey80",border="gray80",xpd=TRUE)
points(data_grid_n$longs, data_grid_n$lats, pch=19, cex=2, col=scales::alpha('red', 0.7))
points(data_grid_s$longs, data_grid_s$lats, pch=19, cex=2, col=scales::alpha('blue', 0.7))
dev.off()

lo <- ncvar_get(data, 'lon')
la <- ncvar_get(data, 'lat')
longi<-seq(0,358,2)
longi[91:180] =as.numeric(longi[91:180])-360
double_gyre_grid <- rbind(data_grid_n, data_grid_s)
double_gyre_grid$id <- paste(double_gyre_grid$longs, double_gyre_grid$lats, sep='_')


mlds <- NULL
for (i in 1:12){
  mld <- as.vector(data_mld[,,i])
  grid <- expand.grid(lo=longi, la=la)
  grid <- cbind(grid, mld)
  grid$mld[grid$mld==1e+09]<-NA
  grid$id <- paste(grid$lo, grid$la, sep='_')
  grid <- grid[grid$id %in% double_gyre_grid$id,]
  mlds <- append(mlds, grid$mld)
}
mx_mld <- max(mlds, na.rm=T)
mn_mld <- min(mlds, na.rm=T)
pnt=cbind(x =c(100,105,105,100), y =c(35,35,55,55))
datas_mld <- list()
pdf(file='mld.pdf',width=123,height=50)
for (i in 1:12){
  mld <- as.vector(data_mld[,,i])
  grid <- expand.grid(lo=longi, la=as.integer(la))
  grid <- cbind(grid, mld)
  grid$mld[grid$mld==1e+09]<-NA
  grid$id <- paste(grid$lo, grid$la, sep='_')
  grid <- grid[grid$id %in% double_gyre_grid$id,]
  colset <- jet.colors(101)
  grid$col <- round((grid$mld-mn_mld)*100/(mx_mld-mn_mld))+1
  datas_mld[[i]] <- grid
  maps::map(database="world",fill=T,col="grey80",border="gray80",xpd=TRUE)
  points(grid$lo, grid$la,col=colset[grid$col], pch=15, cex=6.5)
  SDMTools::legend.gradient(pnt,colset,limits=c(round(mn_mld),round(mx_mld)),title='MLD [m]',cex=5)
}
dev.off()

lats_new <- linspace(12, 65, 145)
lons_new <- linspace(-61, -12, 125)
data_interpolated <- list()
pdf('test_mld.pdf')
for (i in 1:12){
  test0 <- datas_mld[[i]]
  test0$lo[test0$la<40] <- test0$lo[test0$la<40]+6
  dim_la <- length(unique(test0$la))
  dim_lo <- length(unique(test0$lo))
  test <- t(matrix(test0$mld, nrow =dim_la , ncol = dim_lo, byrow = T))
  
  to_appro<- data.frame(lo=test0$lo[is.na(test0$mld)], lt=test0$la[is.na(test0$mld)])
  test1 <- na.approx(test)
  test2 <- na.approx(t(test1))
  dta <- t(test2)
  
  to_replace <- which(is.na(dta))
  dta1 <- dta
  for (k in to_replace){
    i_c <- ceil(k/dim_lo)
    i_r <- k-(i_c-1)*dim_lo
    far <-1
    new_v <- NA
    while(is.na(new_v)){
      if (i_r <=0){
        r1 <- 1
      } else{
        r1 <- max(1,i_r-far)
      } 
      r2 <- min(dim_lo, (i_r+far))
      if (i_c <=0){
        c1 <- 1
      } else{
        c1 <- max(1,i_c-far)
      } 
      c2 <- min(dim_la, (i_c+far))
      new_v <- mean(dta[r1:r2, c1:c2], na.rm=T)
      
      far <- far+1
    }
    dta1[k] <- mean(dta[r1:r2, c1:c2], na.rm=T)
  }
  
  #dta[is.na(dta)]<- mean(dta, na.rm=T)
  image(dta1, zlim=c(mn_mld,mx_mld))
  to_pred <- data.frame(la=test0$la[is.na(test0$mld)], lo=test0$lo[is.na(test0$mld)])
  #test[is.na(test)] <- 1
  obj <- list(x=unique(test0$lo), y=unique(test0$la), z=dta1)
  interpol_lin <- interp.surface.grid(obj = obj, grid = list(x=lons_new, y=lats_new))
  image(interpol_lin$z, zlim=c(round(mn_mld),round(mx_mld)))
  data_interpolated[[i]] <- interpol_lin
}
dev.off()

data_all_year <- NULL
dates <- c(30, 31)
for (i in 1:12){
  mlds <- data_interpolated[[i]]$z
  mlds1 <- data_interpolated[[i%%12+1]]$z
  interp <- mapply(FUN=linspace, a=mlds, b=mlds1, n=dates[i%%2+1])
  data_all_year <- rbind(data_all_year, interp)
}
min_mld <- min(data_all_year)
max_mld <- max(data_all_year)
pdf('mld_allyear.pdf')
for (i in c(seq(351, 365, 1), seq(1, 350,1))){
  image(matrix(data_all_year[i,], nrow = 125, ncol=145), zlim=c(min_mld,max_mld))
}
dev.off()

count=0
for (i in c(seq(351, 365, 1), seq(1, 350,1))){
  mat <- matrix(data_all_year[i,], nrow = 125, ncol=145)
  mat_t <- t(mat)
  vec <- as.vector(mat_t)
  write(vec, paste('../MLD/MLD_na_', count, '.txt', sep=''), sep = ' ', 
              ncolumns = length(data_all_year[i,]))
  count=count+1
}
test <- read.table('../MLD/MLD_na_0.txt', sep=' ')
c=1
mat_mld <- matrix(0, nrow=125, ncol=145)
for (i in 1:125){
  for (j in 1:145){
    mat_mld[i,j]= as.numeric(test[c])
    c=c+1
  }
}


