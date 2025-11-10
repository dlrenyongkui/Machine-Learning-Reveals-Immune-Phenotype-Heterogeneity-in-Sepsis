

library(flexmix)
library(mclust)
library(ggplot2)
library(dplyr)
library(lcmm)
library(tidyr)
library(tibble)
data<-read.csv("...")

## Data organization and processing
dt1<-data

dt1%>%
  select(subject_id,`HR1`,`HR2`,`HR3`,`HR4`,`HR5`,`HR6`,`HR7`,
         `HR8`,`HR9`,`HR10`,`HR11`,`HR12`)->dt1
#
time_mapping <- c("HR1" = 2, "HR2" = 4,"HR3" =6,"HR4" = 8,"HR5" = 10,"HR6" = 12,"HR7" = 14,
                  "HR8" =16,"HR9" = 18,"HR10" = 20,"HR11" =22,"HR12" = 24)#
#转化成long data
dt_long1 <- dt1 %>%
  pivot_longer(cols = -subject_id, names_to = "time", values_to = "hr")%>%
  mutate(time = as.numeric(time_mapping[time])) 

#
dt2<-data

dt2%>%
  select(subject_id,"SBP1","SBP2","SBP3","SBP4","SBP5","SBP6",
         ,"SBP7","SBP8","SBP9","SBP10","SBP11","SBP12")->dt2
#
time_mapping2 <- c("SBP1" = 2, "SBP2" = 4,"SBP3" = 6,"SBP4" = 8,"SBP5" =10,"SBP6" = 12,"SBP7" = 14,
                   "SBP8" = 16,"SBP9" =18,"SBP10" = 20,"SBP11" = 22,"SBP12" = 24)#
#Convert to long data 
dt_long2 <- dt2 %>%
  pivot_longer(cols = -subject_id, names_to = "time", values_to = "SBP")%>%
  mutate(time = as.numeric(time_mapping2[time])) 
##
dt3<-data

dt3%>%
  select(subject_id,"SPO21","SPO22","SPO23","SPO24","SPO25","SPO26",
         ,"SPO27","SPO28","SPO29","SPO210","SPO211","SPO212")->dt3
#
time_mapping3 <- c("SPO21" = 2, "SPO22" = 4,"SPO23" = 6,"SPO24" = 8,"SPO25" =10,"SPO26" = 12,"SPO27" =14,
                   "SPO28" = 16,"SPO29" = 18,"SPO210" = 20,"SPO211" =22,"SPO212" = 24)#
#转化成long data
dt_long3 <- dt3 %>%
  pivot_longer(cols = -subject_id, names_to = "time", values_to = "spo2")%>%
  mutate(time = as.numeric(time_mapping3[time])) 

dt_long<-cbind(dt_long1,sbp=dt_long2$SBP,spo2=dt_long3$spo2)

#######
#Calculate the average vital signs of each patient within 12 hours

data_avg <- dt_long %>%
  group_by(subject_id) %>%
  summarise(
    HR_avg = mean(hr),
    SBP_avg = mean(sbp),
    SPO2_avg = mean(spo2),
  ) %>%
  ungroup()

head(data_avg)


## Construct multiple trajectories
varNames <- c("hr","spo2","sbp") 
library(lcmm)
library(gbmt)

m1_3 <- gbmt(x.names=varNames, unit="subject_id", time="time", d=2, ng=1, data=dt_long, scaling=0) 
m2_3 <- gbmt(x.names=varNames, unit="subject_id", time="time", d=2, ng=2, data=dt_long, scaling=0) 
m3_3 <- gbmt(x.names=varNames, unit="subject_id", time="time", d=2, ng=3, data=dt_long, scaling=0)
m4_3 <- gbmt(x.names=varNames, unit="subject_id", time="time", d=2, ng=4, data=dt_long, scaling=0)
m5_3 <- gbmt(x.names=varNames, unit="subject_id", time="time", d=2, ng=5, data=dt_long, scaling=0)

models <- list(m1_3, m2_3, m3_3, m4_3, m5_3)
lapply(models, summary)

#####AIC、BIC、CIC、AVEPP#####
ICs<-rbind(m1_3$ic,m2_3$ic, m3_3$ic,m4_3$ic,m5_3$ic)
ICs<-as.data.frame(ICs)
#average posterior probability.
data1c <- m1_3$appa
data2c <- m2_3$appa
data3c <- m3_3$appa
data4c <- m4_3$appa
data5c <- m5_3$appa
max_length <- max(length(data1c), length(data2c), length(data3c), length(data4c), length(data5c))
traj_1 <- c(data1c, rep(NA, max_length - length(data1c)))
traj_2 <- c(data2c, rep(NA, max_length - length(data2c)))
traj_3 <- c(data3c, rep(NA, max_length - length(data3c)))
traj_4 <- c(data4c, rep(NA, max_length - length(data4c)))
traj_5 <- c(data5c, rep(NA, max_length - length(data5c)))
avePP <- data.frame(traj_1,traj_2, traj_3, traj_4,traj_5 )
avePP_t <- t(avePP)
colnames(avePP_t) <- c("G1", "G2", "G3","G4","G5")
avePP_t<-as.data.frame(avePP_t)
avePP_t$model <- row.names(avePP_t)
row.names(avePP_t) <- NULL
avePP_t<-avePP_t[,c(6,1,2,3,4,5)]
table<-cbind(avePP_t,ICs)

get_group_proportions <- function(model, model_name) {
  group_counts <- table(model$assign) 
  group_proportions <- prop.table(group_counts) 
  cat("Model:", model_name, "\n")
  print(group_proportions)
  cat("\n")
}
get_group_proportions(m1_3, "m1_3")
get_group_proportions(m2_3, "m2_3")
get_group_proportions(m3_3, "m3_3")
get_group_proportions(m4_3, "m4_3")
get_group_proportions(m5_3, "m5_3")

data$cluster3<-m3_3$assign
data_avg$cluster3<-m3_3$assign


##cluster3 trajectory


pca_selected1 <- dplyr::select(data_avg, subject_id,cluster3)
#pca_selected <- subset(pca_data,select = c("id","cluster"))


data_joined1 <- left_join(dt_long, pca_selected1, by = "subject_id")

data_joined1$cluster3 <-factor(data_joined1$cluster3,levels=c(1,2,3),labels=c("A","B","C"))

####################################################
##Plot a trajectory graph
######################################################
### HR trajectories

hr_ci1 <- data_joined1 %>%
  group_by(cluster3, time) %>%
  summarise(
    HR_mean = mean(hr, na.rm = TRUE),
    HR_sd = sd(hr, na.rm = TRUE),
    n = n(),
    HR_se = HR_sd / sqrt(n), 

    HR_ci_lower = HR_mean - qt(0.975, n - 1) * HR_se,
    HR_ci_upper = HR_mean + qt(0.975, n - 1) * HR_se
  ) %>%
  ungroup()

ggplot(hr_ci1, aes(x = time, y = HR_mean, group = factor(cluster3), color = factor(cluster3))) +
  geom_line(size = 0.8) +                 
  geom_point(size = 1.0) +                    
  geom_ribbon(
    aes(ymin = HR_ci_lower, ymax = HR_ci_upper, fill = factor(cluster3)),
    alpha = 0.2  
  ) +
  labs(
    title = "Heart Rate (HR) Trajectory with 95% Confidence Interval",
    x = "Time (Hour)",
    y = "Heart Rate (bpm)",
    color = "Trajectory",
    fill = "Trajectory"
  ) +
  theme_minimal() +
  scale_color_brewer(palette = "Set1") +     
  scale_fill_brewer(palette = "Set1")

##SBP trajectories


sbp_ci1 <- data_joined1 %>%
  group_by(cluster3, time) %>%
  summarise(
    sbp_mean = mean(sbp, na.rm = TRUE),
    sbp_sd = sd(sbp, na.rm = TRUE),
    n = n(),
    sbp_se = sbp_sd / sqrt(n),
    sbp_ci_lower = sbp_mean - qt(0.975, n - 1) * sbp_se,
    sbp_ci_upper = sbp_mean + qt(0.975, n - 1) * sbp_se
  ) %>%
  ungroup()

ggplot(sbp_ci1, aes(x = time, y = sbp_mean, group = factor(cluster3), color = factor(cluster3))) +
  geom_line(size = 0.8) +
  geom_point(size = 1.0) +
  geom_ribbon(aes(ymin =  sbp_ci_lower, ymax = sbp_ci_upper, fill = factor(cluster3)), alpha = 0.2) +
  labs(title = "Systolic Blood Pressure Trajectory with 95% CI",
       x = "Time (Hour)", y = "Systolic Blood Pressure (mmHg)",
       color = "Trajectory", fill = "Trajectory") +
  theme_minimal()

##spo2 trajectories


spo2_ci1 <- data_joined1 %>%
  group_by(cluster3, time) %>%
  summarise(
    spo2_mean = mean(spo2, na.rm = TRUE),
    spo2_sd = sd(spo2, na.rm = TRUE),
    n = n(),
    spo2_se = spo2_sd / sqrt(n),
    spo2_ci_lower = spo2_mean - qt(0.975, n - 1) * spo2_se,
    spo2_ci_upper = spo2_mean + qt(0.975, n - 1) * spo2_se
  ) %>%
  ungroup()

ggplot(spo2_ci1, aes(x = time, y = spo2_mean, group = factor(cluster3), color = factor(cluster3))) +
  geom_line(size = 0.8) +
  geom_point(size = 1.0) +
  geom_ribbon(aes(ymin =  spo2_ci_lower, ymax = spo2_ci_upper, fill = factor(cluster3)), alpha = 0.2) +
  labs(title = "SPO2  Trajectory with 95% CI ",
       x = "Time (Hour)", y = "SPO2(%)",
       color = "Trajectory", fill = "Trajectory") +
  theme_minimal()

##Clustering Analysis

set.seed(123)

results<-ConsensusClusterPlus(d=data2, 
                              maxK = 5, 
                              reps=500, 
                              pItem=0.8,
                              pFeature=1, 
                              clusterAlg="km", 
                              title="untitled_consensus_cluster",
                              innerLinkage="average", 
                              finalLinkage="average", 
                              distance="euclidean",
                              tmyPal=NULL,
                              plot="png",
                              seed=NULL) 


calcICL(results,title="consensus_cluster",plot=NULL,writeTable=FALSE)
results[[3]][["consensusTree"]] 
r1=results [[3]][["consensusClass"]] 


##Survival Analysis 
surv.point<-survfit(Surv(time_28d, event_28d==1)~cluster3,data=data)

km<-ggsurvplot(surv.point, 
               title  = "",
               xlab = "days", 
               ylab = "Survival probability(%)", 
               font.tickslab = 12,#c(12, "plain", "darkgreen"), 
               legend = c(0.2, 0.2), 
               legend.title ="", 
               legend.labs = c("Trajector A","Trajector B","Trajector C"),
               size = 1,  
               linetype = "strata", 
               break.x.by=7, 
               break.y.by=0.2, 
               surv.scale="percent" , 
               palette ="lancet", 
               conf.int = T, 
               pval = T,   
               pval.coord = c(12, 0.57), 
               pval.size = 4, 
               pval.method=TRUE, 
               pval.method.size=4,
               pval.method.coord=c(9,0.57),
               surv.median.line = "hv",  
               risk.table = "absolute", 
               risk.table.col = "strata",
               risk.table.y.text.col = TRUE, 
               risk.table.y.text = T, 
               risk.table.height = 0.2,  
               risk.table.title="Number at risk",
               xlim = c(0, 30),
               ylim = c(0.5, 1)
)
km

###########Correlation Heatmap
correlate(varechem, varespec) %>% 
  qcorrplot() +
  geom_square() +
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(11, "Spectral"),
                       name = NULL) +
  theme(legend.key.height = unit(1.5, "cm"),
        legend.key.width = unit(0.35, "cm"))


mantel <- mantel_test( varespec,varechem,
                       spec_select = list("Trajectory A"=1:1,
                                          "Trajectory B"=2:2,
                                          "Trajectory C"=3:3)) %>% 
  
  mutate(rd = cut(r, breaks = c(-Inf, 0.2, 0.4, Inf),
                  labels = c("< 0.2", "0.2 - 0.4", ">= 0.4")),
         pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
                  labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")))

pal = c("olivedrab3","lightslateblue","lightgray")


qcorrplot(correlate(varechem), type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(data = mantel,
              aes(colour = pd, size = rd), 
              curvature = nice_curvature()) +
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(11, "Spectral")) +
  scale_size_manual(values = c(0.5, 1, 2)) +
  scale_colour_manual(values = pal) +
  guides(size = guide_legend(title = "Mantel's r",
                             order = 2,
                             keyheight = unit(0.5, "cm")),
         colour = guide_legend(title = "Mantel's p", 
                               order = 1,
                               keyheight = unit(0.5, "cm")),
         fill = guide_colorbar(title = "Pearson's r", order = 3))
