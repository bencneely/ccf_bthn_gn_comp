#--------------------------------------------------------------
#Ben Neely
#11/30/2026
#Compare Channel Catfish hoop net and gill net size structure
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

if("lqmm" %in% rownames(installed.packages()) == FALSE) {install.packages("lqmm")}
library(lqmm)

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
        legend.position=c(0.01,1.01),
        legend.justification=c("left","top"),
        legend.background=element_rect(fill="transparent"),
        legend.title=element_blank(),
        legend.text=element_text(size=18),
        legend.key.width=unit(1.2,"cm"))
options(scipen=999)

## Set seed for reproducibility
set.seed(1130)

## Read in data with import
bthnfish=import("bthnfish_2026.csv")
gnfish=import("gnfish_2026.csv")

## Clean up BTHN data a bit
bthnfish1=bthnfish%>%
  expandCounts(~group_count)%>%
  mutate(gear="Baited tandem hoop net",
         impoundment_code=factor(impoundment_code),
         gear=factor(gear))%>%
  select(impd=impoundment_code,
         spp=species,
         tl=length,
         gear)

## Clean up GN data and only keep the most current year
gnfish1=gnfish%>%
  expandCounts(~group_count)%>%
  mutate(gear="Gill net",
         impoundment_code=factor(impoundment_code),
         gear=factor(gear))%>%
  select(impd=impoundment_code,
         spp=species,
         tl=length,
         gear)

## Combine BTHN and GN data into one data set and set GN as the reference gear
tmp=bind_rows(bthnfish1,gnfish1)%>%
  mutate(gear=relevel(gear,ref="Gill net"))

## To keep things fair, we're only going to compare 27 pops sampled with both gears
dat=tmp%>%
  filter(!is.na(tl))%>%
  group_by(impd)%>%
  filter(n_distinct(gear)==2)%>%
  ungroup()%>%
  mutate(impd=droplevels(impd))

################################################################################
## Let's run some linear quantile mixed models on fish length
## We'll set gear as a fixed effect and impd as a random effect
## Look at 10th percentile, median, and 90th percentile of fish lengths
## Use derivative-free Nelder-Mead to avoid errors caused by unbalanced sample sizes

################################
## 10th percentile
q10mod=lqmm(data=dat,
            fixed=tl~gear,
            random=~1,
            group=impd,
            tau=0.10,
            control=lqmmControl(method="df"))

## Look at model summary
summary(q10mod)
## Tells us the 10th percentile length of GN was 339 mm
## 10th percentile length of BTHN was 339-5~334 mm and not statistically different (P=0.696)

################################
## 50th percentile
q50mod=lqmm(data=dat,
            fixed=tl~gear,
            random=~1,
            group=impd,
            tau=0.50,
            control=lqmmControl(method="df"))

## Look at model summary
summary(q50mod)
## Tells us the 50th percentile (median) length of GN was 428 mm
## 50th percentile length of BTHN was 428-38~390 mm and statistically different (P<0.001)

################################
## 90th percentile
q90mod=lqmm(data=dat,
            fixed=tl~gear,
            random=~1,
            group=impd,
            tau=0.90,
            control=lqmmControl(method="df"))

## Look at model summary
summary(q90mod)
## Tells us the 90th percentile (median) length of GN was 525 mm
## 90th percentile length of BTHN was 525-55~470 mm and statistically different (P<0.001)

################################################################################
## Organize data so we can plot
## Only keeping lakes with BTHN and GN data
impdlist=dat%>%
  filter(!is.na(tl),!is.na(gear))%>%
  group_by(impd)%>%
  summarize(gear_count=n_distinct(gear))%>%
  filter(gear_count==2)%>%
  pull(impd)%>%
  as.character()

## Build 5 mm length grid to encompass all observed fish lengths
lens=seq(floor(min(dat$tl,na.rm=TRUE)/5)*5,
         ceiling(max(dat$tl,na.rm = TRUE)/5)*5,
         by=5)

## Compute ECDF per lake and gear at each 5 mm length grid
## This gives us the cumulative proportion of fish in each lake/gear/length group
lake_ecdf=dat%>%
  filter(impd %in% impdlist,!is.na(tl)) %>%
  group_by(impd,gear) %>%
  reframe(cum_prop=ecdf(tl)(lens),
          tl=lens)

## Summarize ECDF across lakes
## Search the 27 lakes for each gear and report 25th, 50th, and 75th percentile cum prop at each length
summ_ecdf=lake_ecdf%>%
  group_by(gear,tl)%>%
  summarize(median_prop=median(cum_prop),
            lower_iqr=quantile(cum_prop,0.25),
            upper_iqr=quantile(cum_prop,0.75),
            .groups="drop")

## Export data for making presentation plots
#export(summ_ecdf,"presentation/figures/obj3dat.csv")

## Create plot
ggplot(summ_ecdf,aes(x=tl,color=gear,fill=gear))+
  geom_ribbon(aes(ymin=lower_iqr,ymax=upper_iqr),alpha=0.2,color=NA)+
  geom_line(aes(y=median_prop,linetype=gear),linewidth=1)+
  geom_hline(yintercept=c(0.1,0.5,0.9),linetype="dashed",color="gray50")+
  annotate("text",x=800,y=0.90,label="Delta~TL == 55~mm*',' ~ italic(P) < 0.001",
           hjust=1,vjust=0,size=5.5,color="gray20",parse=T)+
  annotate("text",x=800,y=0.50,label="Delta~TL == 38~mm*',' ~ italic(P) < 0.001",
           hjust=1,vjust=0,size=5.5,color="gray20",parse=T)+
  annotate("text",x=800,y=0.10,label="Delta~TL == 5~mm*',' ~ italic(P) == 0.696",
           hjust=1,vjust=0,size=5.5,color="gray20",parse=T)+
  scale_linetype_manual(values=c("Baited tandem hoop net"="solid","Gill net"="dotted"),
                        breaks=c("Baited tandem hoop net","Gill net"))+
  scale_color_manual(values=c("Baited tandem hoop net"="#0072B2","Gill net"="#D55E00"),
                     breaks=c("Baited tandem hoop net","Gill net"))+
  scale_fill_manual(values=c("Baited tandem hoop net"="#0072B2","Gill net"="#D55E00"),
                    breaks=c("Baited tandem hoop net","Gill net"))+
  scale_x_continuous(breaks=seq(200,800,100),
                     name=expression("Total length (mm)"))+
  scale_y_continuous(breaks=seq(0,1,0.10),
                     name=expression("Cumulative proportion"))+
  coord_cartesian(xlim=c(195,815),
                  ylim=c(-0.01,1.01),
                  expand=F)+
pubtheme

## Export plot
ggsave(plot=last_plot(),"obj 3-size structure/lengthstructure.png",width=11.2,height=7,units="in",bg="white")