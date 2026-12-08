#--------------------------------------------------------------
#Ben Neely
#11/30/2026
#Compare Channel Catfish hoop net and gill net catch precision
#--------------------------------------------------------------

## Clear R
cat("\014")  
rm(list=ls())

## Install and load packages
## Checks if package is installed, installs if not, activates for current session
if("FSA" %in% rownames(installed.packages()) == FALSE) {install.packages("FSA")}
library(FSA)

if("rio" %in% rownames(installed.packages()) == FALSE) {install.packages("rio")}
library(rio)

if("patchwork" %in% rownames(installed.packages()) == FALSE) {install.packages("patchwork")}
library(patchwork)

if("tidyverse" %in% rownames(installed.packages()) == FALSE) {install.packages("tidyverse")}
library(tidyverse)

## Set ggplot theme
pubtheme=theme_classic()+
  theme(panel.grid=element_blank(), 
        panel.background=element_blank(),
        plot.background=element_blank(),
        panel.border=element_rect(fill="transparent"),
        axis.title=element_text(size=22,color="black",face="bold"),
        axis.text=element_text(size=18,color="black"),
        legend.position=c(0.01,0.01),
        legend.justification=c("left","bottom"),
        legend.background=element_rect(fill="transparent"),
        legend.title=element_blank(),
        legend.text=element_text(size=22),
        legend.key.width=unit(1.2,"cm"))
options(scipen=999)

## Read in data with import
bthnsamp=import("bthnsamp_2026.csv")
bthnfish=import("bthnfish_2026.csv")
gnsamp=import("gnsamp_2026.csv")
gnfish=import("gnfish_2026.csv")

## Set seed for reproducibility
set.seed(1130)

################################################################################
## Functions to calculate RSE and RSE percentiles with replacement
# Function to calculate RSE
calc_rse=function(x) {
  mu=mean(x)
  n=length(x)
  if(mu==0 || n<2) return(Inf)
  se=sd(x)/sqrt(n)
  return(se/mu)
}

# Function to calculate RSE percentiles with replacement
rsefunc=function(data,reps=1000,sample_sizes=seq(2,50,by=1)) {
  data=na.omit(data)
  if(length(data)<2) return(NULL)
  
  res_list=lapply(sample_sizes, function(n) {
    rse_vals=replicate(reps, {
      sample_data=sample(data,size=n,replace=TRUE)
      calc_rse(sample_data)
    })
    tibble(n=n,
           rse70=quantile(rse_vals,0.70,na.rm=TRUE),
           rse80=quantile(rse_vals,0.80,na.rm=TRUE),
           rse90=quantile(rse_vals,0.90,na.rm=TRUE))
  })
  
  bind_rows(res_list)
}
################################################################################

################################################################################
################################################################################
## Objective 2 - Compare catch rate precision between gears
## Start with BTHN
## Clean up fish data just a bit
bthnfish1=bthnfish%>%
  expandCounts(~group_count)%>%
  select(fsid=fish_sample_id,
         impd=impoundment_code,
         tl=length)

## Clean up sample data just a bit
bthnsamp1=bthnsamp%>%
  select(fsid=fish_sample_id,
         impd=impoundment_code)

## Calculate number of fish per net
bthnfish2=bthnfish1%>%
  group_by(impd,fsid)%>%
  summarize(bthncpe=n(),
            .groups="drop")

## Combine with samples to account for zero catch sites
bthnout=bthnsamp1%>%
  left_join(bthnfish2,by=c("impd","fsid"))%>%
  replace_na(list(bthncpe=0))%>%
  select(impd,fsid,bthncpe)

# Apply to BTHN CPE
bthn_rse=bthnout%>%
  group_by(impd)%>%
  group_map(~{
    rsefunc(.x$bthncpe)%>%
      select(n,rse70,rse80,rse90)%>%
      mutate(impd=.y$impd)
  })%>%
  bind_rows()%>%
  mutate(across(starts_with("rse"), ~ ifelse(is.infinite(.), NA, .)),
         gear="Baited tandem hoop net")

################################################################################
## Now with GN
## Clean up fish data just a bit
gnfish1=gnfish%>%
  expandCounts(~group_count)%>%
  select(fsid=fish_sample_id,
         impd=impoundment_code,
         tl=length)

## Clean up sample data just a bit
gnsamp1=gnsamp%>%
  select(fsid=fish_sample_id,
         impd=impoundment_code)

## Calculate number of fish per net
gnfish2=gnfish1%>%
  group_by(impd,fsid)%>%
  summarize(gncpe=n(),
            .groups="drop")

## Combine with samples to account for zero catch sites
gnout=gnsamp1%>%
  left_join(gnfish2,by=c("impd","fsid"))%>%
  replace_na(list(gncpe=0))%>%
  select(impd,fsid,gncpe)

# Apply to GN CPE
gn_rse=gnout%>%
  group_by(impd)%>%
  group_map(~{
    rsefunc(.x$gncpe)%>%
      select(n,rse70,rse80,rse90)%>%
      mutate(impd=.y$impd)
  })%>%
  bind_rows()%>%
  mutate(across(starts_with("rse"), ~ ifelse(is.infinite(.), NA, .)),
         gear="Gill net")

################################################################################
## First step is to plot a statewide look
## This will look 80th percentile RSE values at each sample size across all lakes
## We'll report the median and IQR
## This is interpreted as the expected RSE that can be attained 80% of the time with x gears
## Combine estimates for both gears
plotdat=bind_rows(bthn_rse,gn_rse)

## Summarize median and IQR of RSE across lakes for each gear and sample size
plotdat1=plotdat%>%
  group_by(gear,n)%>%
  summarize(med_rse=median(rse80,na.rm=T),
            q25=quantile(rse80,0.25,na.rm=T),
            q75=quantile(rse80,0.75,na.rm=T),
            .groups="drop")

## Export data for making presentation plots
#export(plotdat1,"presentation/figures/obj2dat1.csv")

## Create plot
combplot=ggplot(plotdat1,aes(x=n,y=med_rse,ymin=q25,ymax=q75))+
  geom_hline(aes(yintercept=0.25),color="gray80",linewidth=1.1)+
  geom_line(aes(color=gear,linetype=gear),linewidth=1.2)+
  geom_ribbon(aes(fill=gear),alpha=0.2)+
  scale_color_manual(name="Gear",
                     values=c("#0072B2","#D55E00"))+
  scale_fill_manual(name="Gear",
                    values=c("#0072B2","#D55E00"))+
  scale_linetype_manual(name="Gear",
                        values=c("solid","dotted"))+
  scale_x_continuous(breaks=seq(0,50,by=5),
                     labels=c("0","5","10","15","20","25",
                              "30","35","40","45","50"),
                     name=expression("Net deployments"))+
  scale_y_continuous(breaks=seq(0,1,0.05),
                     name=expression("Estimated RSE of CPE among impoundments"))+
  coord_cartesian(xlim=c(0,53),
                  ylim=c(0,1.01),
                  expand=F)+
  pubtheme

################################################################################
## Now we want to look at lake-specific effort estimates
##Calculate minimum nets needed to reach RSE25 for each percentile (0.7, 0.8, 0.9)
effdat=plotdat%>%
  group_by(impd,gear)%>%
  summarize(n70=n[which(rse70<=0.25)[1]],
            n80=n[which(rse80<=0.25)[1]],
            n90=n[which(rse90<=0.25)[1]],
            .groups="drop")%>%
  # Fill in lakes that never achieved <= 0.25 within 50 nets
  mutate(probs=is.na(n80))

## Need to identify impoundments where there was no gill net effort and bthn effort > 50
effdat1=effdat%>%
  group_by(impd)%>%
  mutate(sym_nogn=if_else(!any(gear=="Gill net"),"\u002a",""),
         sym_bthn50=if_else(any(gear=="Baited tandem hoop net" & probs),"\u207a",""),
         impd_lbl=paste0(impd,sym_bthn50,sym_nogn))%>%
  ungroup()

## Order impoundments based on descending BTHN effort needed to be precise
ords=effdat1%>%
  filter(gear=="Baited tandem hoop net")%>%
  arrange(n80,n90)%>%
  pull(impd_lbl)

effdat2=effdat1%>%
  mutate(impd_lbl=factor(impd_lbl,levels=ords))

## Export data for making presentation plots
#export(effdat2,"presentation/figures/obj2dat2.csv")

## Create plot for lake-specific effort estimates
## Annotate impd name to indicate no GN and required BTHN effort > 50
lakeplot=ggplot(data=effdat2,aes(y=impd_lbl,x=n80,xmin=n70,xmax=n90,color=gear,shape=gear))+
  geom_hline(aes(yintercept=impd_lbl),color="gray92",linewidth=0.5)+
  geom_pointrange(position=position_dodge(width=0.6),
                  size=0.7,linewidth=0.8,
                  na.rm=T)+
  scale_color_manual(name="Gear",
                     values=c("#0072B2","#D55E00"))+
  scale_shape_manual(name="Gear",
                     values=c(16,17))+
  scale_x_continuous(breaks=seq(0,50,by=5))+
  labs(x=expression("Net deployments for RSE"[25]),
       y=expression("Impoundment"))+
  coord_cartesian(xlim=c(0,53),
                  ylim=c(0,37.9),
                  expand=F)+
  pubtheme+
  theme(legend.position=c(0.99,0.01),
        legend.justification=c("right","bottom"))

################################################################################
## Combine plots and export
obj2out=combplot|lakeplot
ggsave(plot=obj2out,"obj 2-precision/cpe_precision.png",width=20,height=10,units="in",bg="white")