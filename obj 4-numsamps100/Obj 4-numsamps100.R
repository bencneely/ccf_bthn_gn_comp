#--------------------------------------------------------------
#Ben Neely
#11/30/2026
#Compare number of nets to get 100 stock-size Channel Catfish in hoop nets and gill nets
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
        legend.position=c(0.01,0.99),
        legend.justification=c("left","top"),
        legend.background=element_rect(fill="transparent"),
        legend.title=element_blank(),
        legend.text=element_text(size=18),
        legend.key.width=unit(1.2,"cm"))
options(scipen=999)

## Read in data with import
bthnfish=import("bthnfish_2026.csv")
bthnsamp=import("bthnsamp_2026.csv")
gnfish=import("gnfish_2026.csv")
gnsamp=import("gnsamp_2026.csv")

## Set seed for reproducibility
set.seed(1130)

################################################################################
## Build functions to resample catch
## Function to estimate expected stock catch from 1 to 50 nets
catch_accum=function(data,reps=1000,sample_sizes=1:50) {
  data=na.omit(data)
  
  res_list=lapply(sample_sizes,function(n) {
    catch_vals=replicate(reps, {
      samp=sample(data,size=n,replace=T)
      sum(samp)
    })
    
    tibble(n=n,exp_catch=median(catch_vals,na.rm=T))
  })
  
  bind_rows(res_list)
}

## Function to simulate nets required to catch 100 stock-length fish
catch100=function(data,reps=1000,target=100,max_nets=50) {
  data=na.omit(data)
  if(sum(data) == 0) return(tibble(n70=NA, n80=NA, n90=NA))
  
  net_counts=replicate(reps, {
    samp=sample(data,size=max_nets,replace=T)
    reach_target=which(cumsum(samp)>=target)
    if(length(reach_target)>0) reach_target[1] else NA
  })
  
  tibble(n70=quantile(net_counts,0.70,na.rm=T),
    n80=quantile(net_counts,0.80,na.rm=T),
    n90=quantile(net_counts,0.90,na.rm=T))
}
################################################################################

################################################################################
################################################################################
## Objective 4 - Compare number of samples needed to capture 100 individuals between gears
## Clean up BTHN data to get number of fish per net
bthn_catch1=bthnfish%>%
  expandCounts(~group_count)%>%
  select(fsid=fish_sample_id,impd=impoundment_code,tl=length)%>%
  group_by(impd,fsid)%>%
  summarize(catch=n(),
            .groups="drop")

## Combine with sample data to account for zeros
bthnout=bthnsamp%>%
  select(fsid=fish_sample_id,
         impd=impoundment_code)%>%
  left_join(bthn_catch1,
            by=c("impd","fsid"))%>%
  replace_na(list(catch=0))%>%
  select(impd,
         fsid,
         catch)

## Clean up GN data to get number of fish per net
gn_catch1=gnfish%>%
  expandCounts(~group_count)%>%
  select(fsid=fish_sample_id,impd=impoundment_code,tl=length)%>%
  group_by(impd,fsid)%>%
  summarize(catch=n(),
            .groups="drop")

## Combine with sample data to account for zeros
gnout=gnsamp%>%
  select(fsid=fish_sample_id,
         impd=impoundment_code)%>%
  left_join(gn_catch1,
            by=c("impd","fsid"))%>%
  replace_na(list(catch=0))%>%
  select(impd,
         fsid,
         catch)

################################################################################
## First step is to plot a statewide look
## Estimate catch at each sample size for each gear across all lakes
bthn_catch=bthnout%>%
  group_by(impd)%>%
  group_map(~{
    catch_accum(.x$catch)%>%
      mutate(impd=.y$impd)
  })%>%
  bind_rows()%>%
  mutate(gear="Baited tandem hoop net")

## Now we'll apply the function to estimate catch at each sample size
gn_catch=gnout%>%
  group_by(impd)%>%
  group_map(~{
    catch_accum(.x$catch)%>%
      mutate(impd=.y$impd)
  })%>%
  bind_rows()%>%
  mutate(gear="Gill net")

################################################################################
## Summarize statewide median and IQR across lakes for each gear and sample size
plotdat_catch=bind_rows(bthn_catch,gn_catch)%>%
  group_by(gear,n)%>%
  summarize(med_catch=median(exp_catch,na.rm=T),
            q25=quantile(exp_catch,0.25,na.rm=T),
            q75=quantile(exp_catch,0.75,na.rm=T),
            .groups="drop")

## Export data for making presentation plots
#export(plotdat_catch,"presentation/figures/obj4dat1.csv")

## Create the catch accumulation plot
combplot=ggplot(plotdat_catch,aes(x=n,y=med_catch,ymin=q25,ymax=q75))+
  geom_hline(yintercept=100,color="gray80",linewidth=1.1)+
  geom_line(aes(color=gear,linetype=gear),linewidth=1.2)+
  geom_ribbon(aes(fill=gear),alpha=0.2)+
  scale_color_manual(values=c("#0072B2","#D55E00"))+
  scale_fill_manual(values=c("#0072B2","#D55E00"))+
  scale_linetype_manual(values=c("solid","dotted"))+
  scale_x_continuous(breaks=seq(0,50,5),
                     name=expression("Net deployments"))+
  scale_y_log10(breaks=c(1,10,100,1000),
                name=expression("Expected catch"))+
  coord_cartesian(xlim=c(0,53),
                  ylim=c(1,2000), 
                  expand=F)+
  pubtheme

################################################################################
## Lake specific plot

################################################################################
## Now we want to look at lake-specific effort estimates
## Apply the function to estimate effort to catch 100 fish at each lake
bthn_eff=bthnout%>%
  group_by(impd)%>%
  group_map(~{
    catch100(.x$catch)%>%
      mutate(impd=.y$impd)
  })%>%
  bind_rows()%>%
  mutate(gear="Baited tandem hoop net")

gn_eff=gnout%>%
  group_by(impd)%>%
  group_map(~{
    catch100(.x$catch)%>%
      mutate(impd=.y$impd)
  })%>%
  bind_rows()%>%
  mutate(gear="Gill net")

## Combine and plot
effdat=bind_rows(bthn_eff,gn_eff)%>%
  mutate(probs=is.na(n80))

effdat1=effdat%>%
  group_by(impd)%>%
  mutate(sym_nogn=if_else(!any(gear=="Gill net"),"\u002a",""),
         sym_bthn50=if_else(any(gear=="Baited tandem hoop net" & probs),"\u207a",""),
         impd_lbl=paste0(impd,sym_bthn50,sym_nogn))%>%
  ungroup()

## Set impd order so the most BTHNs needed are on top for plotting purposes
ords=effdat1%>%
  filter(gear=="Baited tandem hoop net")%>%
  arrange(n80,n90)%>%
  pull(impd_lbl)

effdat2=effdat1%>%
  mutate(impd_lbl=factor(impd_lbl,levels=ords))

## Export data for making presentation plots
#export(effdat2,"presentation/figures/obj4dat2.csv")

## Create lake-specific plot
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
  labs(x=expression("Net deployments for 100 fish"),
       y=expression("Impoundment"))+
  coord_cartesian(xlim=c(0,53),
                  ylim=c(0,37.9),
                  expand=F)+
  pubtheme

################################################################################
## Combine plots and export
obj4out=combplot|lakeplot
ggsave(plot=obj4out,"obj 4-numsamps100/fish100.png",width=20,height=10,units="in",bg="white")
