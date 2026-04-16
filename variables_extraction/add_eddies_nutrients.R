library('matlab')
library('SDMTools')
name <- commandArgs(trailingOnly = T)[1]
maxnut <- commandArgs(trailingOnly = T)[2]
name1 <- commandArgs(trailingOnly = T)[3]
setwd('/home/pfremont/scratch/model_double_gyre/variables_extraction')
eddies_nut_field <- function(vari,maxnut, name, name1){
  lats_new <- linspace(12, 65, 145)
  lons_new <- linspace(-61, -12, 125)
  nlt =length(lats_new)
  nlo = length(lons_new)
  new_d_eddies <- array(NA, dim = c(length(lons_new), length(lats_new), 365))
  for (t in seq(0,364,1)){
    nut_woa <- as.numeric(read.table(paste('../Nutrients/Nutrients_',name,'_woa18/Nut_field_',name,'_woa18_',t,'.txt', sep='')))
    eddies_nut <- as.numeric(read.table(paste('../Nutrients/Nutrients_na_eddies_alone_',maxnut,'/Nut_field_log_phi_na_eddies_alone_',maxnut,'_', t, '.txt', sep='')))
    if (name1=='na3'){
       neg_sign_north <- rep(c(rep(1, nlt/2), rep(-1, nlt/2)), nlo)
       eddies_nut=eddies_nut*neg_sign_north
    }
    new_nuts <- nut_woa+eddies_nut
    new_nuts[new_nuts<0] <- 0
    write(new_nuts, paste('Nut_field_log_phi_',name1, '_eddies_',maxnut,'_woa18_', t, '.txt', sep=''), ncolumns = length(new_nuts), sep=' ')
    new_nuts[new_nuts==0] <- 0.000001
    new_nuts_mat <- t(matrix(new_nuts, nrow=length(lats_new), ncol=length(lons_new)))
    new_d_eddies[,,t+1] <- new_nuts_mat
  }
  
  print(round(min(new_d_eddies, na.rm=T),2))
  print(round(max(new_d_eddies, na.rm=T),2))
  pnt=cbind(x =c(1.2,1.35,1.35,1.2), y =c(0.2,0.7,0.7,0.2)) 
  pdf(paste(vari,'_',name1, '_log_eddies_all_year_',maxnut,'.pdf', sep=''))
  for (l in seq(1, 365,1)){
    image(log(new_d_eddies[,,l]), zlim=c(min(log(new_d_eddies), na.rm=T),max(log(new_d_eddies), na.rm=T)),
          xlim = c(0,1.5), ylim=c(0,1))
    SDMTools::legend.gradient(pnt, limits = c(round(min(new_d_eddies, na.rm=T),2), 
                                    round(max(new_d_eddies, na.rm=T),2)),
                    cols = heat.colors(100))
  }
  
  dev.off()
}

eddies_nut_field('no3',maxnut, name, name1)
