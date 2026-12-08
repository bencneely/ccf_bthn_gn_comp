#--------------------------------------------------------------
#Ben Neely
#11/30/2026
#Compare precision of Channel Catfish CPE estimates from hoop net and gill net data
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
        legend.position="none")
options(scipen=999)

## Read in data with import
bthnsamp=import("bthnsamp_2026.csv")
bthnfish=import("bthnfish_2026.csv")
gnsamp=import("gnsamp_2026.csv")
gnfish=import("gnfish_2026.csv")

## Identify sample sites so we can filter
sites=c("ANCL","ATCG","ATCJ","ATSL","BBSL","BKSL","BRSL","CASL","CBCL","CRSL",
        "DGSL","FLML","FLSL","GESL","HICL","HOCB","HOCC","HORR","HTCA","HTCL",
        "JWSL","LVSL","LYSL","MCLA","MGSL","MISL","MPSL","NBOL","NOSL","OSSL",
        "OTSL","PTSB","SBCA","SNSL","STCL","WLSL","WOSL")

## Set seed for reproducibility
set.seed(1130)

################################################################################
################################################################################
## Objective 1 - Compare catch rate between gears from 2026 data
## Clean up BTHN data a bit
## Sample data
bthnsamp1=bthnsamp%>%
  filter(impoundment_code %in% sites)%>%
  mutate(gear="BTHN")%>%
  select(impd=impoundment_code,
         loc=location,
         gear)

## Fish data
bthnfish1=bthnfish%>%
  filter(impoundment_code %in% sites)%>%
  expandCounts(~group_count)%>%
  select(impd=impoundment_code,
         loc=location,
         spp=species,
         tl=length)

#####################################
## Calculate BTHN total catch and catch of 380 mm fish at each site
bthnsumm=bthnfish1%>%
  group_by(impd,loc)%>%
  summarize(n=n(),
            .groups="drop")

bthnsumm380=bthnfish1%>%
  filter(tl>=380)%>%
  group_by(impd,loc)%>%
  summarize(n380=n(),
            .groups="drop")
## Combine into single dataframe
bthncatchdat=bthnsumm%>%
  left_join(bthnsumm380,by=c("impd","loc"))

## Merge with sample data to account for sites with zero catch
bthncpedat=bthnsamp1%>%
  left_join(bthncatchdat,
            by=c("impd","loc"))%>%
  replace_na(list(n=0,n380=0))

## Calculate CPE with SE and RSE for each population and each size
bthn_cpe=bthncpedat%>%
  group_by(impd)%>%
  summarize(bthn_nets=n(),
            bthn_n=sum(n),
            bthn_cpe_tot=mean(n),
            bthn_se_tot=se(n),
            bthn_n380=sum(n380),
            bthn_cpe_380=mean(n380),
            bthn_se_380=se(n380),
            .groups="drop")

#####################################
## Clean up GN data a bit
## Sample data
gnsamp1=gnsamp%>%
  filter(impoundment_code %in% sites)%>%
  mutate(gear="GN")%>%
  select(impd=impoundment_code,
         loc=location,
         gear,
         yr)

## Fish data
gnfish1=gnfish%>%
  filter(impoundment_code %in% sites)%>%
  expandCounts(~group_count)%>%
  select(impd=impoundment_code,
         loc=location,
         spp=species,
         tl=length)

#####################################
## Calculate GN total catch and catch of 380 mm fish at each site
gnsumm=gnfish1%>%
  group_by(impd,loc)%>%
  summarize(n=n(),
            .groups="drop")

gnsumm380=gnfish1%>%
  filter(tl>=380)%>%
  group_by(impd,loc)%>%
  summarize(n380=n(),
            .groups="drop")

## Combine into single dataframe
gncatchdat=gnsumm%>%
  left_join(gnsumm380,by=c("impd","loc"))

## Merge with sample data to account for sites with zero catch
gncpedat=gnsamp1%>%
  left_join(gncatchdat,
            by=c("impd","loc"))%>%
  replace_na(list(n=0,n380=0))

## Calculate CPE with SE and RSE for each population and each size
gn_cpe=gncpedat%>%
  group_by(impd)%>%
  summarize(gn_nets=n(),
            gn_n=sum(n),
            gn_cpe_tot=mean(n),
            gn_se_tot=se(n),
            gn_n380=sum(n380),
            gn_cpe_380=mean(n380),
            gn_se_380=se(n380),
            .groups="drop")

#####################################
## Combine and look for relationship between BTHN and GN CPE
compdat=bthn_cpe%>%
  inner_join(gn_cpe,by="impd")

## Export data for making presentation plots
#export(compdat,"presentation/figures/obj1dat.csv")

#####################################
## Fit linear model for total CPE
modtot=lm(gn_cpe_tot~bthn_cpe_tot,data=compdat)
summary(modtot)
#r2=0.015
#P=0.538

## Total CPE
plottot=ggplot(compdat,aes(x=bthn_cpe_tot,y=gn_cpe_tot))+
  geom_point(aes(x=bthn_cpe_tot,y=gn_cpe_tot))+
  geom_errorbar(aes(xmin=bthn_cpe_tot-bthn_se_tot,
                    xmax=bthn_cpe_tot+bthn_se_tot),
                width=0)+
  geom_errorbar(aes(ymin=gn_cpe_tot-gn_se_tot,
                    ymax=gn_cpe_tot+gn_se_tot),
                width=0)+
  geom_smooth(method="lm",color="black",linetype="dashed")+
  scale_x_continuous(breaks=seq(0,250,25),
                     name=expression("Baited tandem hoop net CPE"))+
  scale_y_continuous(breaks=seq(0,20,5),
                     name=expression("Gill net CPE"))+
  annotate("text",label="italic(r)^2 == '0.015'",
           x=Inf,y=Inf,hjust=1.15,vjust=1.3,size=6,parse=T)+
  annotate("text",label="italic(P) == '0.538'",
           x=Inf,y=Inf,hjust=1.15,vjust=3.5,size=6,parse=T)+
  coord_cartesian(xlim=c(-0.5,240),
                  ylim=c(0,17),
                  expand=F)+
  pubtheme

ggsave(plot=plottot,"obj 1-cpe/cpe1.png",width=8,height=4,units="in",bg="white")
################################################################################
################################################################################
## If we want to include catch of legal-to-harvest fish
#####################################
## Fit linear model for CPE380
mod380=lm(gn_cpe_380~bthn_cpe_380,data=compdat)
summary(mod380)
#r2=0.120
#P=0.077

## CPE380
plot380=ggplot(compdat,aes(x=bthn_cpe_380,y=gn_cpe_380))+
  geom_point(aes(x=bthn_cpe_380,y=gn_cpe_380))+
  geom_errorbar(aes(xmin=bthn_cpe_380-bthn_se_380,
                    xmax=bthn_cpe_380+bthn_se_380),
                width=0)+
  geom_errorbar(aes(ymin=gn_cpe_380-gn_se_380,
                    ymax=gn_cpe_380+gn_se_380),
                width=0)+
  geom_smooth(method="lm",color="black",linetype="dashed")+
  scale_x_continuous(breaks=seq(0,90,10),
                     name=expression("Baited tandem hoop net CPE"[380]))+
  scale_y_continuous(breaks=seq(0,12,2),
                     name=expression("Gill net CPE"[380]))+
  annotate("text",label="italic(r)^2 == '0.120'",
           x=Inf,y=Inf,hjust=1.15,vjust=1.3,size=6,parse=T)+
  annotate("text",label="italic(P) == '0.077'",
           x=Inf,y=Inf,hjust=1.15,vjust=3.5,size=6,parse=T)+
  coord_cartesian(xlim=c(-0.5,93),
                  ylim=c(0,12.1),
                  expand=F)+
  pubtheme

## Combine and export CPE plots
plotout=plottot/plot380
ggsave(plot=plotout,"obj 1-cpe/cpe2.png",height=6,width=8,units="in",bg="white")