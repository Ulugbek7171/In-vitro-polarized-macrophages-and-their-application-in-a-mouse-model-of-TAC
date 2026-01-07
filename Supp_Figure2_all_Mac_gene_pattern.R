
#----------------------------------------
# Model 2 (LVH-LV1-LV8BM-LV16BM)
#----------------------------------------
library(DEGreport)
library(scales)

gdiv_Mac <- degPatterns( 
  dgecpm_Mac,
  metadata = Metadata_Gene_dynamic2,
  minc = 15,
  summarize = "merge",
  time = "SampleName",
  col = "Condition",
  consensusCluster = FALSE,
  reduce = FALSE,
  #cutoff = 0.7,
  scale = TRUE,
  pattern = NULL,
  groupDifference = NULL,
  eachStep = FALSE,
  plot = TRUE,
  fixy = NULL
)

gdiv_Mac$plot$data$SampleName <- 
  factor(gdiv_Mac$plot$data$SampleName,
         levels = c("0d", "1d", "8d", "16d"))  # chronological order

gdiv_Mac$plot # if above does not work, run this function to reorder time poin!!!

library(ggplot2)
### Plotting
p <- plot(gdiv_Mac$plot) 
p <- p + theme(panel.background = element_rect(colour = 'black', fill = 'white', size = 0.75, linetype='solid'))
p <- p + theme(axis.title=element_text(size=10,face="bold")) 
p <- p + theme(strip.text.x = element_text(size = 10, colour = "black",face="bold",family="Times")) 
p <- p + theme(strip.background = element_blank())
p <- p + theme(legend.position =  "bottom")
p <- p + theme(plot.title=element_text(family="Times", face="bold", size=10))
p <- p + theme(axis.text.x = element_text(face="bold", color="black",size=10,angle = 90)) 
p <- p + theme(axis.text.y = element_text(face="bold", color="black",size=10)) 
pdf(file = "./Gene_dynamic_F10116-F10497_Mac.pdf",width = 10)
print(p)

