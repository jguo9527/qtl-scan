library(qtl)
#########################composit map##############################

P1list=read.table(file.choose(), check.names = F,sep="\t")
P2list=read.table(file.choose(),check.names = F,sep="\t")

colnames(P1list)=NULL
colnames(P2list)=NULL
composit=rbind(P1list,P2list)
write.table(composit,"composit_geno.txt",quote=F,col.names = F,row.names = F,sep="\t")

compositgeno=read.table(file.choose(), check.names = F,sep="\t")
comositgeno_new=compositgeno
comositgeno_new[,1]=as.factor(c(paste(compositgeno[1:1522,1],"_P1"),paste(compositgeno[1523:2538,1],"_P2")))
write.table(comositgeno_new,"composit_geno.txt",quote=F,col.names = F,row.names = F,sep="\t")
#########################import data##############################
mydata <- read.cross("mapqtl", genfile="PCG_P1_geno.txt",
                   phefile="PCG_pheno.txt", mapfile="PCG_P1_map.txt")
PCG=jittermap(mydata)
plot(PCG)
summary(PCG)

phenopeek=PCG$pheno
colnames(phenopeek)
PCG1<- est.rf(PCG)
PCG2 <- calc.errorlod(PCG1, error.prob=0.01)
top.errorlod(PCG2)
PCG3 <- calc.genoprob(PCG2, step=1, error.prob=0.01)
###########interval mapping scan#############
out.hk <- scanone(PCG3,pheno.col=20,method="hk")
summary(out.hk)
max(out.hk)
plot(out.hk)

#################### permutation tests (significance threshold for identifying QTL)#############
load(url("http://www.rqtl.org/various.RData"))
operm.hk = scanone(PCG3, method="hk", n.perm=1000, pheno.col=20)
plot(operm.hk)
summary(operm.hk, alpha=c(0.05, 0.1)) 
#P1map 5%: 4.43; 1%: 4.96
#P2map 5%:
###########################simulate genotype probability##################
PCG4 = sim.geno(PCG3, step=1, n.draws=100, error.prob = 0.001)
qtl=makeqtl(PCG4, chr=c("group6"), pos=15.1)
summary(fitqtl(PCG4, qtl=qtl, pheno.col=20, get.ests=TRUE)) 

################repeat genome scan, controlling for large effect of the QTL on chrXX#################
out.hk.c6=addqtl(PCG4, pheno.col=20, qtl=qtl)
summary(out.hk.c6)
summary(out.hk.c6, perms=operm.hk, alpha=0.05, pvalues=TRUE)
#while our permutation results do not formally apply in the present case, in which we are
#controlling for the locus on chr7, they nevertheless provide a reasonable guide
plot(out.hk.c8, ylab="LOD score")
plot(out.hk, out.hk.c8, col=c("blue", "red"), ylab="LOD score")
#our sig threshold using scanone method="hk" is 4.56 (alpha=0.05)
abline(h=4.43, col="black", lty=2)#find 10@3.53 sig above threshold
#any additional qtls
qtl2=makeqtl(PCG4, c(7,10), c(50,3.53))

###########################permutation tests for two##################
operm2= scantwo(PCG4,pheno.col=21, method="hk", n.perm=1000)
############controlling QTL on chr10, and perform 2-d scan on chr7 to assess the evidence for a second QTL on chr7##############
qtl2=makeqtl(zebra1, 10, 3.53)
out.hk.ap=addpair(PCG4, pheno.col=21, qtl=qtl, chr=c("group8"), verbose=FALSE)
summary(out.hk.ap, perms=operm2, pval=TRUE)
plot(out.hk.ap, lower="fv1", upper="av1")
summary(operm2)#the permutation results do not formally apply to the present situation,
#as they concern the global null hypothesis(of no QTL), while the scan was conditional on
#the locus on chr10. however, they provide useful landmarks for evaluating evidence.
#7@36 is a second QTL having strong additive effect,
#lod.av1 is above the threshold. (4.75 vs. 4.49)
qtl3=makeqtl(zebra1, c(7,7,10), c(36, 50, 3.53))
out.hk.c77.c10=addqtl(zebra1, pheno.col=2, qtl=qtl3)
summary(out.hk.c77.c10)
max(out.hk.c77.c10)
plot(out.hk, out.hk.c77.c10, col=c("black","limegreen"), ylab="LOD score", lty=c(1,3),
     cex.lab=1.25) 
35
#our sig threshold using scanone method="hk" is 4.36 (alpha=0.05)
abline(h=4.56, col="black", lty=2)
legend("topright",box.col="white", c("IM (method='hk')","After controlling for 7@50.0,7@36.0
                                     & 10@3.5", "Significance threshold"), text.col=c("black","limegreen","black"),
       lwd=c(2.5,2.5,2.5), lty=c(1,3,2), col=c("black","limegreen", "black"), pt.cex=1, cex=1,
       inset=0.12)
qtl4=makeqtl(zebra1, c(7,7,10), c(36, 50, 3.53))
out.hk.c77.c10=addqtl(zebra1, pheno.col=2, qtl=qtl4)
summary(out.hk.c77.c10)
max(out.hk.c77.c10)
plot(out.hk, out.hk.c77.c10, col=c("blue", "red"))
#our sig threshold using scanone method="hk" is 4.36 (alpha=0.05)
abline(h=4.36, col="gray", lty=2)
#nothing significant anymore (QTL on chr14 not sig anymore), after controlling two linked QTL on chr7
plot(out.hk, out.hk.c77.c10, col=c("black","green"), ylab="LOD score", lty=c(1,3), cex.lab=1.25) 
###########composite mapping#############
qtl <- makeqtl(PCG4, chr=c("group2","group13"), pos=c(23,45), what="prob")
out.fq <- fitqtl(PCG4, qtl=qtl, method="hk")
summary(out.fq)
summary(fitqtl(PCG4, qtl=qtl, method="hk", get.ests=TRUE, dropone=FALSE))
out.fqi <- fitqtl(PCG4, qtl=qtl, method="hk", formula=y~Q1*Q2)
out.fqi <- fitqtl(PCG4, qtl=qtl, method="hk", formula=y~Q1+Q2+Q1:Q2)
summary(out.fqi)
addint(PCG3, qtl=qtl, method="hk")

rqtl <- refineqtl(PCG4, qtl=qtl, method="hk")
rqtl
summary(out.fqr <- fitqtl(PCG4, qtl=rqtl, method="hk"))
plotLodProfile(rqtl)
plot(out.hk, chr=c("group2","group6"), col="red", add=TRUE)
out.aq <- addqtl(PCG4, qtl=rqtl, method="hk")
plot(out.aq)
print(pen <- calc.penalties(operm2))
out.sq <- stepwiseqtl(PCG4, max.qtl=5, penalties=pen, method="hk", verbose=2)
out.sq
###########stepwiseqtl mapping#############
mimulus.prob <- calc.genoprob(PCG2, step=1, error.prob=0.001, map.function="kosambi", stepwidth="fixed")
mimulus.qtl_cim <- sim.geno(mimulus.prob, n.draws=16, step=1, off.end=0, error.prob=0.001,
                            map.function="kosambi", stepwidth="fixed")
stepwiseqtl(mimulus.qtl_cim, pheno.col=2, penalties=pen,method="hk",  model="normal", refine.locations=TRUE, verbose=TRUE)
out.cim <- cim(mimulus.qtl_cim, pheno.col=16, n.marcovar= 4, window=15, method="hk", error.prob=0.001, map.function="kosambi")
summary(out.cim)