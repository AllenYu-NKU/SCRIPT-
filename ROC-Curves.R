
library(survival)
library(survminer)
library(timeROC)
inputFile<-"risk-GSE32894.txt"

bioROC=function(inputFile=null,rocFile=null){
  rt=read.table(inputFile,header=T,sep="\t")
  ROC_rt=timeROC(T=rt$futime,delta=rt$fustat,
                 marker=rt$riskScore,cause=1,
                 weighting='aalen',
                 times=c(1:10),ROC=TRUE)
  pdf(file=rocFile,width=5,height=5)
  plot(ROC_rt,time=1,col='green',title=FALSE,lwd=2)
  plot(ROC_rt,time=3,col='blue',add=TRUE,title=FALSE,lwd=2)
  plot(ROC_rt,time=5,col='red',add=TRUE,title=FALSE,lwd=2)
  legend('bottomright',
         c(paste0('AUC at 1 years: ',sprintf("%.03f",ROC_rt$AUC[1])),
           paste0('AUC at 3 years: ',sprintf("%.03f",ROC_rt$AUC[3])),
           paste0('AUC at 5 years: ',sprintf("%.03f",ROC_rt$AUC[5]))),
         col=c("green",'blue','red'),lwd=2,bty = 'n')
  dev.off()
}

bioROC(inputFile="risk-GSE32894.txt",rocFile="ROC5-GSE32894.pdf")
