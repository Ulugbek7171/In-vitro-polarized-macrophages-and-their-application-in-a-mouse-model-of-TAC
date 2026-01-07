### 20251027
## all_Mac_gene_pattern_F10116-F10497-grouping 
library(dplyr)
library(ggplot2)
library(Rmisc)
gdiv_Mac_groups <- gdiv_Mac$plot@data
## Mac_Group 1
gdiv_Mac_groupsGroup1 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  1 - genes: 1144"
  )
### Plotting line plot
gdiv_Mac_groupsGroup1XX <- gdiv_Mac_groupsGroup1
gdiv_Mac_groupsGroup1XX <- gdiv_Mac_groupsGroup1XX[,3:5]
gdiv_Mac_groupsGroup1XX$Class <- NULL
names(gdiv_Mac_groupsGroup1XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup1XX <- na.omit(gdiv_Mac_groupsGroup1XX)
gdiv_Mac_groupsGroup1XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup1XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G1_Mac <- ggplot(gdiv_Mac_groupsGroup1XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group1 (n=1144 genes)")

## Mac_Group 2
gdiv_Mac_groupsGroup2 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  2 - genes: 582"
  )
### Plotting line plot
gdiv_Mac_groupsGroup2XX <- gdiv_Mac_groupsGroup2
gdiv_Mac_groupsGroup2XX <- gdiv_Mac_groupsGroup2XX[,3:5]
gdiv_Mac_groupsGroup2XX$Class <- NULL
names(gdiv_Mac_groupsGroup2XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup2XX <- na.omit(gdiv_Mac_groupsGroup2XX)
gdiv_Mac_groupsGroup2XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup2XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G2_Mac <- ggplot(gdiv_Mac_groupsGroup2XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group2 (n=582 genes)")

## Mac_Group 3
gdiv_Mac_groupsGroup3 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  3 - genes: 510"
  )
### Plotting line plot
gdiv_Mac_groupsGroup3XX <- gdiv_Mac_groupsGroup3
gdiv_Mac_groupsGroup3XX <- gdiv_Mac_groupsGroup3XX[,3:5]
gdiv_Mac_groupsGroup3XX$Class <- NULL
names(gdiv_Mac_groupsGroup3XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup3XX <- na.omit(gdiv_Mac_groupsGroup3XX)
gdiv_Mac_groupsGroup3XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup3XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G3_Mac <- ggplot(gdiv_Mac_groupsGroup3XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group3 (n=510 genes)")

## Mac_Group 4
gdiv_Mac_groupsGroup4 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  4 - genes: 1738"
  )
### Plotting line plot
gdiv_Mac_groupsGroup4XX <- gdiv_Mac_groupsGroup4
gdiv_Mac_groupsGroup4XX <- gdiv_Mac_groupsGroup4XX[,3:5]
gdiv_Mac_groupsGroup4XX$Class <- NULL
names(gdiv_Mac_groupsGroup4XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup4XX <- na.omit(gdiv_Mac_groupsGroup4XX)
gdiv_Mac_groupsGroup4XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup4XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G4_Mac <- ggplot(gdiv_Mac_groupsGroup4XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group4 (n=1738 genes)")

## Mac_Group 5
gdiv_Mac_groupsGroup5 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  5 - genes: 312"
  )
### Plotting line plot
gdiv_Mac_groupsGroup5XX <- gdiv_Mac_groupsGroup5
gdiv_Mac_groupsGroup5XX <- gdiv_Mac_groupsGroup5XX[,3:5]
gdiv_Mac_groupsGroup5XX$Class <- NULL
names(gdiv_Mac_groupsGroup5XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup5XX <- na.omit(gdiv_Mac_groupsGroup5XX)
gdiv_Mac_groupsGroup5XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup5XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G5_Mac <- ggplot(gdiv_Mac_groupsGroup5XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group5 (n=312 genes)")

## Mac_Group 6
gdiv_Mac_groupsGroup6 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  6 - genes: 213"
  )
### Plotting line plot
gdiv_Mac_groupsGroup6XX <- gdiv_Mac_groupsGroup6
gdiv_Mac_groupsGroup6XX <- gdiv_Mac_groupsGroup6XX[,3:5]
gdiv_Mac_groupsGroup6XX$Class <- NULL
names(gdiv_Mac_groupsGroup6XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup6XX <- na.omit(gdiv_Mac_groupsGroup6XX)
gdiv_Mac_groupsGroup6XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup6XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G6_Mac <- ggplot(gdiv_Mac_groupsGroup6XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group6 (n=213 genes)")

## Mac_Group 7
gdiv_Mac_groupsGroup7 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  7 - genes: 419"
  )
### Plotting line plot
gdiv_Mac_groupsGroup7XX <- gdiv_Mac_groupsGroup7
gdiv_Mac_groupsGroup7XX <- gdiv_Mac_groupsGroup7XX[,3:5]
gdiv_Mac_groupsGroup7XX$Class <- NULL
names(gdiv_Mac_groupsGroup7XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup7XX <- na.omit(gdiv_Mac_groupsGroup7XX)
gdiv_Mac_groupsGroup7XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup7XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G7_Mac <- ggplot(gdiv_Mac_groupsGroup7XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group7 (n=419 genes)")

## Mac_Group 8
gdiv_Mac_groupsGroup8 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  8 - genes: 1113"
  )
### Plotting line plot
gdiv_Mac_groupsGroup8XX <- gdiv_Mac_groupsGroup8
gdiv_Mac_groupsGroup8XX <- gdiv_Mac_groupsGroup8XX[,3:5]
gdiv_Mac_groupsGroup8XX$Class <- NULL
names(gdiv_Mac_groupsGroup8XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup8XX <- na.omit(gdiv_Mac_groupsGroup8XX)
gdiv_Mac_groupsGroup8XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup8XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G8_Mac <- ggplot(gdiv_Mac_groupsGroup8XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group8 (n=1113 genes)")

## Mac_Group 9
gdiv_Mac_groupsGroup9 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  9 - genes: 58"
  )
### Plotting line plot
gdiv_Mac_groupsGroup9XX <- gdiv_Mac_groupsGroup9
gdiv_Mac_groupsGroup9XX <- gdiv_Mac_groupsGroup9XX[,3:5]
gdiv_Mac_groupsGroup9XX$Class <- NULL
names(gdiv_Mac_groupsGroup9XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup9XX <- na.omit(gdiv_Mac_groupsGroup9XX)
gdiv_Mac_groupsGroup9XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup9XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G9_Mac <- ggplot(gdiv_Mac_groupsGroup9XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group9 (n=58 genes)")

## Mac_Group 10
gdiv_Mac_groupsGroup10 <-
  subset(
    gdiv_Mac_groups,
    gdiv_Mac_groups$title == "Group:  10 - genes: 86"
  )
### Plotting line plot
gdiv_Mac_groupsGroup10XX <- gdiv_Mac_groupsGroup10
gdiv_Mac_groupsGroup10XX <- gdiv_Mac_groupsGroup10XX[,3:5]
gdiv_Mac_groupsGroup10XX$Class <- NULL
names(gdiv_Mac_groupsGroup10XX)[2] <- "Timepoint"
gdiv_Mac_groupsGroup10XX <- na.omit(gdiv_Mac_groupsGroup10XX)
gdiv_Mac_groupsGroup10XXSummary <-
  summarySE(
    gdiv_Mac_groupsGroup10XX,
    measurevar = "value",
    groupvars = c("Timepoint")
  )
timepointsH <- factor(c("0d","1d","8d","16d"))
# pdf(file = "./gdiv_Mac_groups_Analysis/gdiv_Mac_groupsGroup1/gdiv_Mac_groupsGroup1.pdf")
G10_Mac <- ggplot(gdiv_Mac_groupsGroup10XXSummary, aes(x=factor(Timepoint,levels = timepointsH),y=value, group=1)) + 
  # geom_errorbar(aes(ymin=value-se, ymax=value+se), colour="blue", width=.1, position=pd) +
  geom_line(colour="blue", linetype="solid", linewidth=1.5) + 
  geom_point(colour="blue", size =3, shape=21, fill="blue")+
  theme(panel.background = element_rect(colour = 'black', fill = 'white', size = .75, linetype='solid'))+
  ggtitle("Group10 (n=86 genes)")

