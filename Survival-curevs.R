
library(survival)
library(survminer)
rt<-read.table("risk-test.txt",header=T,sep="\t",row.names = 1)

rt$futime
diff=survdiff(Surv(futime, fustat) ~risk,data = rt)
pValue=1-pchisq(diff$chisq,df=1)
pValue=signif(pValue,4)
pValue=format(pValue, scientific = TRUE)
km<-survfit(Surv(futime, fustat)~risk,data = rt)
ggsurvplot(km, 
           pval=paste0("p=",pValue), 
           pval.coord = c(0, 0.1),
           pval.size =5,
           #pval.method=TRUE,
           #pval.method.size=5, 
           #pval.method.coord=c(1,0.1),
           conf.int=T, 
           conf.int.alpha =0.2,
           risk.table=TRUE,
           risk.table.height = 0.25, 
           palette=c("red", "blue"),
           title="Kaplan-Meier Curve for OS ", 
           legend.labs=c("High-Risk", "Low-Risk"), 
           legend.title="Risk",  
           surv.median.line = "hv" ,
           break.x.by=1 ,
           break.y.by=0.25 ,
           #xlim= c(0,80), 
           ylim=c(0,1), 
           xlab="Time(years)",
           
           
) 

