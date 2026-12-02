#!/bin/Rscript
library('vioplot')
library('RColorBrewer')

type=commandArgs(trailingOnly = T)[1]

files_ibm=c(paste("mean_",type,"_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_500000_10_1_5_9.8_vref1_1.0.txt", sep=''), paste('mean_',type,'_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_170000_10_1_5_9.8_vref10_1.0.txt', sep=''), paste('mean_',type,'_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_200000_10_1_5_9.8_vref100_1.0.txt', sep=''))

files_euler=c(paste('mean_',type,'_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_9.8_vref1_0_euler.txt', sep=''), paste('mean_',type,'_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_9.8_vref10_0_euler.txt', sep=''), paste('mean_',type,'_5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_9.8_vref100_0_euler.txt', sep=''))
files_euler=paste('../simulations_euler_2/', files_euler, sep='')

vrefs=c(1, 10, 100)
to_plot=list()
tests=list()
for (i in 1:3){
	r_i=read.table(files_ibm[i])
	r_e=read.table(files_euler[i])
	r_i=as.matrix(r_i)
	r_e=as.matrix(r_e)
	
	r_i_n = as.vector(r_i[1:73,])
	r_i_s = as.vector(r_i[74:145,])
	#print(r_i_s)

	r_e_n = as.vector(r_e[1:73,])
        r_e_s = as.vector(r_e[74:145,])

	tests[['N']]=c(tests[['N']], wilcox.test(r_i_n, r_e_n, paired=T)$p.value)
	tests[['S']]=c(tests[['S']], wilcox.test(r_i_s, r_e_s, paired=T)$p.value)

	to_plot[['N']][[2*i-1]]= r_i_n
	to_plot[['N']][[2*i]]= r_e_n
	to_plot[['S']][[2*i-1]]= r_i_s
	to_plot[['S']][[2*i]]= r_e_s
	to_plot[['DN']][[i]]=r_i_n-r_e_n
	to_plot[['DS']][[i]]=r_i_s-r_e_s

}


plot_func=function(to_plot, tests){
	totest=unlist(to_plot)
	#print(totest)
        mx=max(totest, na.rm=T)
        print(mx)
	vioplot(to_plot,  ylim=c(min(totest, na.rm=T), 1.12*mx), yaxt='n', xaxt='n')
        axis(1,  lwd = 0, lwd.ticks = 3, las = 1, cex.axis=2, mgp = c(3, 2, 0), labels=rep(c('IBM', 'Euler'), 3), at=1:length(to_plot))
        axis(2, lwd = 0, lwd.ticks = 3, las = 1, cex.axis=2)
        medians=lapply(to_plot, function(x){median(x, na.rm=T)})
        medians=unlist(medians)
        means=lapply(to_plot, function(x){mean(x, na.rm=T)})
        means=unlist(means)
	box(lwd = 3)
        stripchart(to_plot, method='jitter', vertical=T, pch=19, add=T, col='black', cex=0.1)
        points(1:length(to_plot), medians, col='white', cex=1.5, pch=19)
        points(1:length(to_plot), means, col='white', cex=1.5, pch=23)
	j=1
	tests_adj=p.adjust(tests, 'BH')
        for (p in tests_adj){
                if (p<0.001){
                        text('***', x=j*2-1+0.5, y=1.1*mx, cex=2)
                        segments(j*2-1, 1.05*mx, j*2-1+1, lwd=3)
                } else if (p<0.01){
                        text('**', x=j*2-1+0.5,y=1.1*mx, cex=2)
                        segments(j*2-1, 1.05*mx, j*2-1+1, lwd=3)
                } else if (p<0.05){
                        text('*', x=j*2-1+0.5,y=1.1*mx, cex=2)
                        segments(j*2-1, 1.05*mx, j*2-1+1, lwd=3)
                }
                j=j+1
        }
}

plot_func_bis=function(to_plot, tests, cols){
	totest=unlist(to_plot)

	amx=max(abs(totest), na.rm=T)
	par(mar = c(5.1, 5.5, 1, 1))
	vioplot(to_plot, col=cols,ylim=c(-1.1*amx, 1.1*amx), yaxt='n', xaxt='n')
	axis(1,  lwd = 0, lwd.ticks = 3, las = 1, cex.axis=4, mgp = c(3, 3, 0), labels=vrefs, at=1:length(to_plot))
        axis(2, lwd = 0, lwd.ticks = 3, las = 1, cex.axis=4)
	medians=lapply(to_plot, function(x){median(x, na.rm=T)})
        medians=unlist(medians)
	box(lwd = 3)
        stripchart(to_plot, method='jitter', vertical=T, pch=19, add=T, col='black', cex=0.1)
        points(1:length(to_plot), medians, col='white', cex=1.5, pch=19)
	j=1
	tests_adj=p.adjust(tests, 'BH')
        for (p in tests_adj){
                if (p<0.001){
                        text('***', x=j, y=1.07*amx, cex=4)
                } else if (p<0.01){
                        text('**', x=j,y=1.07*amx, cex=4)
                } else if (p<0.05){
                        text('*', x=j,y=1.07*amx, cex=4)
                }
                j=j+1
        }
	abline(h=0, lwd=3)
}
colos <-  brewer.pal(4, 'Dark2')
pdf(paste('violin_plot_',type,'.pdf',sep=''), width=10)
	for (v in c('N', 'S')){ 
		for (i in 1:6){
			print(median(to_plot[[v]][[i]]))
		}
		plot_func(to_plot[[v]], tests[[v]])
	}

	plot_func_bis(to_plot[['DN']], tests[['N']], colos[1:3])
	plot_func_bis(to_plot[['DS']], tests[['S']],  colos[1:3])
dev.off()



