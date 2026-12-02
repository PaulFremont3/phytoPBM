library('RColorBrewer')
library('plotrix')
ny <- commandArgs(trailingOnly = T)[1]
gt = commandArgs(trailingOnly = T)[2]
gr=commandArgs(trailingOnly = T)[3]
ty=commandArgs(trailingOnly = T)[4]

files <- list.files(pattern='n_survivors_5__')
files_part <- list.files(pattern='number_of_particles_5__')
files_stats <- list.files(pattern='mean_stats_5__')


files=files[ifelse(grepl(paste( "1_", gt,"_",gr, sep=''), files), T, F) & ifelse(grepl(paste( "_10_", sep=''), files), T, F)]
files_part=files_part[ifelse(grepl(paste( "1_", gt,"_",gr, sep=''), files_part), T, F) & ifelse(grepl(paste( "_10_", sep=''), files_part), T, F)]
files_stats=files_stats[ifelse(grepl(paste( "1_", gt,"_",gr, sep=''), files_stats), T, F) & ifelse(grepl(paste( "_10_", sep=''), files_stats), T, F)]
files = files[!grepl("init", files)]
files = files[!grepl("offset", files)]

files_part=files_part[!grepl("init", files_part)]
files_part=files_part[!grepl("offset", files_part)]

print(length(files))
print(length(files_part))
print(length(files_stats))

if (ty=='richness'){
	i1=1
	i2=2
	i3=3
	i4=17
	i5=18
	i6=19
	i7=32
	i8=33
	i9=34
	inc=1
} else if (ty=='shannon'){
	i1=7
        i2=8
        i3=9
	i4=23
        i5=24
        i6=25
        i7=38
        i8=39
        i9=40
	inc=0.25
}
m0s <- NULL
Ks <- NULL
n_surv <- NULL
n_parts <- NULL
n_maxR <- NULL
n_minR <- NULL
n_meanR <- NULL
n_maxR_N <- NULL
n_minR_N <- NULL
n_meanR_N <- NULL
n_maxR_S <- NULL
n_minR_S <- NULL
n_meanR_S <- NULL
trspts=NULL
Vrs=NULL
i=1
for (f in files){
  print(f)
  n <- read.table(f)
  n_surv <- append(n_surv, n$V1)
  m0_0 <- strsplit(f, split='_100_')[[1]][2]
  m0 <- strsplit(m0_0, split=paste( '_',ny, sep=''))[[1]][1]
  m0s <- append(m0s, m0)

  vr=strsplit(f, 'vref')[[1]][2]
  vr=strsplit(vr, '_1.0.txt')[[1]][1]
  Vrs = c(Vrs, vr)

  tr=strsplit(f,'woa18_1_1_')[[1]][2]
  tr0=strsplit(tr, '_100_')[[1]][1]
  trspts=c(trspts, tr0)
  if (tr0 !='0'){ 
    K_0 <- strsplit(f, split='__log_phi_na2')[[1]][1]
    K <- strsplit(K_0, split='_K')[[1]][2]
    Ks <- append(Ks, K)
  } else{
    K <- '0'
    Ks <- append(Ks, K)
  } 
  print(files_part[i])
  np <- read.table(files_part[i])
  np=as.vector(np)
  np=unlist(np)
  m_np40 <- mean(np[(length(np)-365*20):length(np)])
  n_parts<-append(n_parts, m_np40)

  nmR <- read.table(files_stats[i])
  if (tr0 !='0'){
    n_maxR <- append(n_maxR, nmR$V2[i1])
    n_meanR <- append(n_meanR,nmR$V2[i2])
    n_minR <- append(n_minR, nmR$V2[i3])
    
    n_maxR_N <- append(n_maxR_N, nmR$V2[i4])
    n_meanR_N <- append(n_meanR_N,nmR$V2[i5])
    n_minR_N <- append(n_minR_N, nmR$V2[i6])

    n_maxR_S <- append(n_maxR_S, nmR$V2[i7])
    n_meanR_S <- append(n_meanR_S,nmR$V2[i8])
    n_minR_S <- append(n_minR_S, nmR$V2[i9])

  } else{
    n_maxR <- append(n_maxR, nmR$V2[i1])
    n_meanR <- append(n_meanR, nmR$V2[i2])
    n_minR <- append(n_minR, nmR$V2[i3])

    n_maxR_N <- append(n_maxR_N, nmR$V2[i4])
    n_meanR_N <- append(n_meanR_N,nmR$V2[i5])
    n_minR_N <- append(n_minR_N, nmR$V2[i6])

    n_maxR_S <- append(n_maxR_S, nmR$V2[i7])
    n_meanR_S <- append(n_meanR_S,nmR$V2[i8])
    n_minR_S <- append(n_minR_S, nmR$V2[i9])
  }
  i=i+1
  
}
print(trspts)

print('ok')
V <- 5.8e6*5.e6/(125*145)
m0s <- as.numeric(m0s)
ord <- order(m0s)
n_surv <- n_surv[ord]
Ks <- Ks[ord]
n_parts <- n_parts[ord]
m0s <- m0s[ord]
n_maxR <- n_maxR[ord]
n_minR <- n_minR[ord]
n_meanR <- n_meanR[ord]
n_maxR_N <- n_maxR_N[ord]
n_minR_N <- n_minR_N[ord]
n_meanR_N <- n_meanR_N[ord]
n_maxR_S <- n_maxR_S[ord]
n_minR_S <- n_minR_S[ord]
n_meanR_S <- n_meanR_S[ord]
trspts=trspts[ord]
Vrs=Vrs[ord]
print(Vrs)
print(m0s)
print(trspts)

files_euler=c(paste('../simulations_Euler/n_survivors_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_',gt,'_',gr,'_dz2-0.45_vref100_0_euler.txt', sep=''),
	      paste('../simulations_Euler/n_survivors_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_',gt,'_',gr,'_dz2-0.45_vref10_0_euler.txt', sep=''),
	      paste('../simulations_Euler/n_survivors_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_',gt,'_',gr,'_dz2-0.45_vref1_0_euler.txt', sep=''))
files_stats_euler=c(paste('../simulations_Euler/mean_stats_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_',gt,'_',gr,'_dz2-0.45_vref100_0_euler.txt', sep=''),
		    paste('../simulations_Euler/mean_stats_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_',gt,'_',gr,'_dz2-0.45_vref10_0_euler.txt', sep=''), 
		    paste('../simulations_Euler/mean_stats_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_',gt,'_',gr,'_dz2-0.45_vref1_0_euler.txt', sep=''))
vrefs_euler=c(100, 10, 1)

n_surv_eulers=NULL
n_maxR_eulers=NULL
n_meanR_eulers=NULL
n_minR_eulers=NULL
n_maxR_eulers_N=NULL
n_meanR_eulers_N=NULL
n_minR_eulers_N=NULL
n_maxR_eulers_S=NULL
n_meanR_eulers_S=NULL
n_minR_eulers_S=NULL
for (i in 1:length(files_euler)){
  file_euler=files_euler[i]
  print(file_euler)
  file_stats_euler=files_stats_euler[i]
  n <- read.table(file_euler)
  n_surv_euler <-  n$V1
  n_surv_eulers=c(n_surv_eulers, n_surv_euler)
  nmR <- read.table(file_stats_euler)
  n_maxR_euler <-  nmR$V2[i1]
  n_meanR_euler <- nmR$V2[i2]
  n_minR_euler <-  nmR$V2[i3]
  n_maxR_euler_N <-  nmR$V2[i4]
  n_meanR_euler_N <- nmR$V2[i5]
  n_minR_euler_N <-  nmR$V2[i6]
  n_maxR_euler_S <-  nmR$V2[i7]
  n_meanR_euler_S <- nmR$V2[i8]
  n_minR_euler_S <-  nmR$V2[i9]


  n_maxR_eulers=c(n_maxR_eulers, n_maxR_euler)
  n_meanR_eulers=c(n_meanR_eulers, n_meanR_euler)
  n_minR_eulers=c(n_minR_eulers, n_minR_euler)
  
  n_maxR_eulers_N=c(n_maxR_eulers_N, n_maxR_euler_N)
  n_meanR_eulers_N=c(n_meanR_eulers_N, n_meanR_euler_N)
  n_minR_eulers_N=c(n_minR_eulers_N, n_minR_euler_N)

  n_maxR_eulers_S=c(n_maxR_eulers_S, n_maxR_euler_S)
  n_meanR_eulers_S=c(n_meanR_eulers_S, n_meanR_euler_S)
  n_minR_eulers_S=c(n_minR_eulers_S, n_minR_euler_S)
}
print('euler')
print(n_maxR_eulers)
print(n_meanR_eulers)
print(n_minR_eulers)
print(n_maxR_eulers_N)
print(n_meanR_eulers_N)
print(n_minR_eulers_N)
print(n_maxR_eulers_S)
print(n_meanR_eulers_S)
print(n_minR_eulers_S)

colos <-  brewer.pal(4, 'Dark2')
names(colos)<- c('1',  '10', '100', '1000')
vrefs=c(1, 10, 100, 1000)


Vrs=as.numeric(Vrs)
m0s=as.numeric(m0s)


par(mgp = c(3, 1, 0), lwd=2, mar = c(15, 15, 0.1, 0.1))

pdf(paste('modeled_',ty,'_m0_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
selo <- trspts!="0"
print(trspts)
mio =  0
mxo = max( c(as.numeric(n_surv[selo]) , n_surv_eulers)) +1
plot(0,0, xlim=c(min(as.numeric(m0s[selo])/V), max(as.numeric(m0s[selo])/V)), ylim=c(mio, mxo), col=scales::alpha('white', 0), 
     xlab='m0/V (mmolN/m3)', ylab='Number of surviving species', cex.axis=4, cex.lab=1.5, log='x', xaxt='n', yaxt='n')
xrange <- range(as.numeric(m0s[selo])/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 2, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25,  lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    print(k)
    print(sel)
    print(n_surv[sel])
    print(colos[as.character(k)])
    points(m0s[sel]/V , n_surv[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]/V , n_surv[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_surv_euler in n_surv_eulers){
  vr=vrefs_euler[j]
  abline(h=n_surv_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()

mio0 = 0
mxo0= max(c(as.numeric(n_maxR[trspts!='0']), n_maxR_eulers))+inc
pdf(paste('modeled_max_',ty,'_m0_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(as.numeric(m0s[selo])/V), max(as.numeric(m0s[selo])/V)), ylim=c(mio0, mxo0), col=scales::alpha('white', 0),
     xlab='m0/V (mmolN/m3)', ylab='Maximum mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', xaxt='n', yaxt='n')
xrange <- range(as.numeric(m0s[selo])/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2,  mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(m0s[sel]/V, n_maxR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]/V, n_maxR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_maxR_euler in n_maxR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_maxR_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()

mio1 = 0
mxo1= max(c(as.numeric(n_minR[trspts!='0']), n_minR_eulers))+inc
pdf(paste('modeled_min_',ty,'_m0_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(as.numeric(m0s[selo])/V), max(as.numeric(m0s[selo])/V)), ylim=c(mio1, mxo1), col=scales::alpha('white', 0),
     xlab='m0/V (mmolN/m3)', ylab='Minimum mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', xaxt='n', yaxt='n')
xrange <- range(as.numeric(m0s[selo])/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(m0s[sel]/V, n_minR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]/V, n_minR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_minR_euler in n_minR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_minR_euler, col=colos[as.character(vr)], lwd=2)
  j=j+1
}

dev.off()

mio2 = 0

mxo2= max(c( as.numeric(n_meanR[trspts!='0']), n_meanR_eulers))+inc
pdf(paste('modeled_mean_',ty,'_m0_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(as.numeric(m0s[selo])/V), max(as.numeric(m0s[selo])/V)), ylim=c(mio2, mxo2), col=scales::alpha('white', 0),
     xlab='m0/V (mmolN/m3)', ylab='Average mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', xaxt='n',yaxt='n')
xrange <- range(as.numeric(m0s[selo])/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)

for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(m0s[sel]/V, n_meanR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]/V, n_meanR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_meanR_euler in n_meanR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_meanR_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}

dev.off()



pdf(paste('modeled_',ty,'_t-exclu_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
selo <- trspts!="0"
print(trspts)
mio =  0
mxo = max( c(as.numeric(n_surv[selo]) , n_surv_eulers)) +1
plot(0,0, xlim=c(min(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V), max(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V)), ylim=c(mio, mxo), col=scales::alpha('white', 0),
     xlab='m0*Vref/V', ylab='Number of surviving species', cex.axis=4, cex.lab=1.5, log='x', xaxt='n', yaxt='n')
xrange <- range(as.numeric(m0s[selo])*Vrs[selo]/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 2, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25,  lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    print(k)
    print(sel)
    print(n_surv[sel])
    print(colos[as.character(k)])
    points(m0s[sel]*Vrs[sel]/V , n_surv[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]*Vrs[sel]/V , n_surv[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_surv_euler in n_surv_eulers){
  vr=vrefs_euler[j]
  abline(h=n_surv_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()

mio0 = 0
mxo0= max(c(as.numeric(n_maxR[trspts!='0']), n_maxR_eulers))+inc
pdf(paste('modeled_max_',ty,'_t-exclu_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V), max(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V)), ylim=c(mio0, mxo0), col=scales::alpha('white', 0),
     xlab='m0*Vref/V', ylab='Maximum mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', xaxt='n', yaxt='n')
xrange <- range(as.numeric(m0s[selo])*Vrs[selo]/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2,  mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(m0s[sel]*Vrs[sel]/V, n_maxR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]*Vrs[sel]/V, n_maxR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_maxR_euler in n_maxR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_maxR_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()

mio1 = 0
mxo1= max(c(as.numeric(n_minR[trspts!='0']), n_minR_eulers))+inc
pdf(paste('modeled_min_',ty,'_t-exclu_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V), max(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V)), ylim=c(mio1, mxo1), col=scales::alpha('white', 0),
     xlab='m0*Vref/V', ylab='Minimum mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', xaxt='n', yaxt='n')
xrange <- range(as.numeric(m0s[selo])*Vrs[selo]/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(m0s[sel]*Vrs[sel]/V, n_minR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]*Vrs[sel]/V, n_minR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_minR_euler in n_minR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_minR_euler, col=colos[as.character(vr)], lwd=2)
  j=j+1
}
dev.off()


mio2 = 0

mxo2= max(c( as.numeric(n_meanR[trspts!='0']), n_meanR_eulers))+inc
pdf(paste('modeled_mean_',ty,'_t-exclu_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V), max(as.numeric(m0s[selo])*as.numeric(Vrs[selo])/V)), ylim=c(mio2, mxo2), col=scales::alpha('white', 0),
     xlab='m0*Vref/V', ylab='Average mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', xaxt='n',yaxt='n')
xrange <- range(as.numeric(m0s[selo])*Vrs[selo]/V, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)

for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(m0s[sel]*Vrs[sel]/V, n_meanR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(m0s[sel]*Vrs[sel]/V, n_meanR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_meanR_euler in n_meanR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_meanR_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()




print(n_parts)
pdf(paste('modeled_',ty,'_n_part_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio, mxo), col=scales::alpha('white', 0), xaxt='n',yaxt='n',
     xlab='Mean number of particles', ylab='Number of surviving species', cex.axis=4, cex.lab=1.5,  log='x')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)

for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_surv[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_surv[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_surv_euler in n_surv_eulers){
  vr=vrefs_euler[j]
  abline(h=n_surv_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()




mio0 = 0
mxo0= max(c(as.numeric(n_maxR[trspts!='0']), n_maxR_eulers))+inc
print(mxo0)
print(n_maxR[trspts!='0'])
pdf(paste('modeled_max_',ty,'_n_part_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio0, mxo0), col=scales::alpha('white', 0), xaxt='n',yaxt='n',
     xlab='Mean number of particles', ylab='Maximum mean number of surviving species', cex.axis=4, cex.lab=1.5, log='x')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_maxR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_maxR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_maxR_euler in n_maxR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_maxR_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}




plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio0, mxo0), col=scales::alpha('white', 0), xaxt='n',yaxt='n',
     xlab='Mean number of particles', ylab='Maximum mean number of surviving species', cex.axis=4, cex.lab=1.5, log='x', main='North')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_maxR_N[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_maxR_N[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_maxR_euler_N in n_maxR_eulers_N){
  vr=vrefs_euler[j]
  abline(h=n_maxR_euler_N, col=colos[as.character(vr)], lwd=4)
  j=j+1
}

plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio0, mxo0), col=scales::alpha('white', 0), xaxt='n',yaxt='n',
     xlab='Mean number of particles', ylab='Maximum mean number of surviving species', cex.axis=4, cex.lab=1.5, log='x', main='South')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_maxR_S[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_maxR_S[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_maxR_euler_S in n_maxR_eulers_S){
  vr=vrefs_euler[j]
  abline(h=n_maxR_euler_S, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()

mio1 = 0
mxo1= max(c(as.numeric(n_minR[trspts!='0']), n_minR_eulers))+inc
pdf(paste('modeled_min_',ty,'_n_part_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio1, mxo1), col=scales::alpha('white', 0),xaxt='n', yaxt='n',
     xlab='Mean number of particles', ylab='Minimum mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_minR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_minR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_minR_euler in n_minR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_minR_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}

plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio1, mxo1), col=scales::alpha('white', 0),xaxt='n', yaxt='n',
     xlab='Mean number of particles', ylab='Minimum mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', main='North')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_minR_N[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_minR_N[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_minR_euler_N in n_minR_eulers_N){
  vr=vrefs_euler[j]
  abline(h=n_minR_euler_N, col=colos[as.character(vr)], lwd=4)
  j=j+1
}

plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio1, mxo1), col=scales::alpha('white', 0),xaxt='n', yaxt='n',
     xlab='Mean number of particles', ylab='Minimum mean number of surviving species', cex.axis=4, cex.lab=1.5,  log='x', main='South')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_minR_S[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_minR_S[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_minR_euler_S in n_minR_eulers_S){
  vr=vrefs_euler[j]
  abline(h=n_minR_euler_S, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()

mio2 = 0
mxo2= max(c(as.numeric(n_meanR[trspts!='0']), n_meanR_eulers))+inc
pdf(paste('modeled_mean_',ty,'_n_part_tdeath_trade_off_',ny,'_',gt,'.pdf', sep=''), width=10)
plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio2, mxo2), col=scales::alpha('white', 0),xaxt='n',yaxt='n',
     xlab='Mean number of particles', ylab='Average mean number of surviving species', cex.axis=4, cex.lab=1.5, log='x')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_meanR[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_meanR[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_meanR_euler in n_meanR_eulers){
  vr=vrefs_euler[j]
  abline(h=n_meanR_euler, col=colos[as.character(vr)], lwd=4)
  j=j+1
}

plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio2, mxo2), col=scales::alpha('white', 0),xaxt='n',yaxt='n',
     xlab='Mean number of particles', ylab='Average mean number of surviving species', cex.axis=4, cex.lab=1.5, log='x', main='North')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_meanR_N[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_meanR_N[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_meanR_euler_N in n_meanR_eulers_N){
  vr=vrefs_euler[j]
  abline(h=n_meanR_euler_N, col=colos[as.character(vr)], lwd=4)
  j=j+1
}

plot(0,0, xlim=c(min(n_parts), max(n_parts)), ylim=c(mio2, mxo2), col=scales::alpha('white', 0),xaxt='n',yaxt='n',
     xlab='Mean number of particles', ylab='Average mean number of surviving species', cex.axis=4, cex.lab=1.5, log='x', main='South')
xrange <- range(n_parts, na.rm = TRUE)
major.ticks <- 10^seq(floor(log10(xrange[1])), ceiling(log10(xrange[2])))
minor.ticks <- as.vector(outer(1:9, major.ticks, `*`))
minor.ticks <- minor.ticks[minor.ticks > xrange[1] & minor.ticks < xrange[2]]
axis(1, at = major.ticks,
     labels = parse(text = paste0("10^", log10(major.ticks))),
     tcl = -0.5, cex.axis = 4, lwd.ticks = 2, mgp=c(3, 3, 0))
axis(1, at = minor.ticks, labels = FALSE, tcl = -0.25, lwd.ticks = 2)
axis(2, lwd.ticks = 2, las=2, cex.axis = 4)
box(lwd=3)
for (k in unique(vrefs)){
  if (k!='0'){
    sel <- Vrs==k & trspts=='1'
    points(n_parts[sel], n_meanR_S[sel] , pch=19, cex=3, col=colos[as.character(k)])
    points(n_parts[sel], n_meanR_S[sel] ,  lwd=4, col=colos[as.character(k)] , type='l')
  }
}
j=1
for (n_meanR_euler_S in n_meanR_eulers_S){
  vr=vrefs_euler[j]
  abline(h=n_meanR_euler_S, col=colos[as.character(vr)], lwd=4)
  j=j+1
}
dev.off()

set_col=brewer.pal(5, 'Dark2')
pdf('legend_tdeath.pdf')
plot(0,0, col='white', xlim=c(0,11.5), ylim=c(0, 60), axes=FALSE, frame.plot=F, xlab = '', ylab='')
color.legend(0, 0, 4, 50,rect.col = set_col[1:4],legend = c(1, 10, 100, 1000),gradient = 'y',cex=2)
dev.off()
