# Analysis script for Kush, Wu, Khurana: Negative Polarity Illusions Are Robust
#                                        With Both `Ever' and `Any' ....
# Includes code for plotting and analysis with brms
# Last edited: Jun 15, 2025


library(tidyverse)
library(brms)
library(tidyverse)
library(ggmcmc)
library(mcmcplots)
library(bayesplot)
library(tidybayes)
library(ggridges)


# set working directory
setwd("..")

# load data
npi.spr = read_csv("kushWuKhurana-spr.txt")
npi.q = read_csv("kushWuKhurana-questions.txt")

# calculate participant accuracy
part.acc = npi.q %>% group_by(PartNum) %>% summarize(meanAcc = signif(mean(correct),2))

# non-English dominant participants
# participants who reported another language as their dominant
# language, despite recruitment criteria
non.doms = c("98317","25771","24955","27685")

# identify participants whose accuracy < 75%
low.acc = part.acc[part.acc$meanAcc < .75,]$PartNum

# exclude non-dominant participants and low accuracy participants
data = npi %>% filter(!(npi$PartNum %in% non.doms))
data = data %>% filter(!(data$PartNum %in% low.acc))

# drop filler data
data = data %>% filter(!(startsWith(data$cond,"f")))
data = droplevels(data)

# drop item 19 because there was a typo in NPI-any-NOL and INT conditions
data = data %>% filter(item != 19)

# exclude RTs > 3000 or < 150
data = data %>% filter(RT < 3000 & RT > 150)

data$logRT = log(data$RT)


# create a key for factor labels
cond.key = data.frame(cond = c("NPI-any-INT" , "NPI-any-LIC" , "NPI-any-NoL" , 
                               "NPI-ever-INT", "NPI-ever-LIC","NPI-ever-NoL"), 
                                npi = c("any","any","any","ever","ever","ever"),
                                lic = c("Irrelevant","Licensed","Absent"))
data = merge(data,cond.key)
data$lic = ordered(data$lic, levels = c("Licensed","Irrelevant","Absent"))
data$region = as.factor(data$region)


## -----
## Plots
## -----

npimeans = data %>% group_by(cond,region,npi,lic) %>% 
  summarize(meanLogRT = mean(logRT), 
            meanRT = mean(RT), 
            log.se = sd(logRT)/sqrt(n()),
            raw.se = sd(RT)/sqrt(n()))
		
			
			

#only plot first 12 regions (critical region == 10)
plotting.regions = c("1","2","3","4","5","6","7","8","9","10","11","12")

#region labels
labels = c("No/the","authors","that","no/the","critics","recommmended","last",
           "year","showed/\nhave","any/\never","appreciation/\nshowed","...")


# plot region-by-region average logRT

ggplot(npimeans[npimeans$region %in% plotting.regions,], 
       	aes(x=region,y=meanLogRT, group=lic))+
  		geom_line(aes(lty=lic),color="darkslategrey")+
  		geom_pointrange(aes(ymin=meanLogRT - log.se, ymax=meanLogRT+log.se,shape=lic),color="darkslategrey",size = .4)+
  		facet_grid(rows = vars(npi))+
  		scale_x_discrete(breaks=c(1:12),labels = labels)+
  		labs(y="mean log RT", x = "region",shape = "Licensor", lty="Licensor")+
  		theme_light()+
  		scale_shape_manual(values = c(2,1,0))+
  		scale_linetype_manual(values=c(3,1,5))+
  		geom_label(aes(label = "NPI", x=10,y=6.3))+
  		geom_segment(aes(x=10, xend=10, y = 6.28, yend = 6.23),arrow = arrow(length=unit(0.30,"cm"), ends="last", type = "closed"))

## --------
## Analysis
## --------



# define contrasts
data.conditions <- data.frame(
  condition = unique(data$cond),  
  npi = c("any","any","any","ever","ever","ever"),
  lic = c("Irrelevant","Licensed","Absent","Irrelevant","Licensed","Absent"),
  npi.n = c(0.5, 0.5,0.5,-0.5,-0.5, -0.5),   
  gramm = c(0.25,-0.5,0.25,0.25,-0.5,0.25),
  illusion = c(-0.5,0,0.5,-0.5,0,0.5),
  ill.any = c(-0.5,0,0.5,0,0,0),        
  ill.ever = c(0,0,0,-0.5,0,0.5)
)	

data <- data %>%
  right_join(data.conditions) %>%
  droplevels()


# Set priors 
# crossed model
priors_basic <- c(set_prior("normal(0,10)", class="Intercept"),
                    set_prior("normal(0,1)", class="b", coef="npi.n"),
                    set_prior("normal(0,1)", class="b", coef="gramm"),
                    set_prior("normal(0,1)", class="b", coef="illusion"),
                    set_prior("normal(0,1)", class="b", coef="npi.n:gramm"),
                    set_prior("normal(0,1)", class="b", coef="npi.n:illusion"),
                    set_prior("normal(0,1)", class="sd"),
                    set_prior("lkj(2)", class="cor"))

# nested model
priors_nested <- c(set_prior("normal(0,10)", class="Intercept"),
                   set_prior("normal(0,1)", class="b", coef="npi.n"),
                   set_prior("normal(0,1)", class="b", coef="gramm"),
                   set_prior("normal(0,1)", class="b", coef="ill.any"),
                   set_prior("normal(0,1)", class="b", coef="ill.ever"),
                   set_prior("normal(0,1)", class="sd"),
                   set_prior("lkj(2)", class="cor"))





# Set seed for reproducibility
set.seed(2769)


# basic analysis critical region
critical.model.basic <-  brm(formula = RT ~ npi.n + gramm + illusion + npi.n:gramm + npi.n:illusion + 
                         (1+npi.n + gramm + illusion + npi.n:gramm + npi.n:illusion |PartNum) + 
                         (1+npi.n + gramm + illusion + npi.n:gramm + npi.n:illusion|item),
                         data = filter(data,region==10), 
                         family = shifted_lognormal(), 
						 prior = priors_basic,
                         iter = 6500, chains =4, 
						 control = list(adapt_delta = 0.95), cores=4)


# check posterior probability that effects > 0
critical.basic.posteriors = as_draws_df(critical.model.basic)
mean(critical.basic.posteriors$b_npi.n > 0)
mean(critical.basic.posteriors$b_gramm > 0)
mean(critical.basic.posteriors$b_illusion > 0)
mean(critical.basic.posteriors$`b_npi.n:gramm` > 0)
mean(critical.basic.posteriors$`b_npi.n:illusion` > 0)


# basic analysis spillover region
spill.model.basic <- brm(formula = RT ~ npi.n + gramm + illusion + npi.n:gramm + npi.n:illusion +
                         (1+ npi.n + gramm + illusion + npi.n:gramm + npi.n:illusion |PartNum) + 
                         (1+ npi.n + gramm + illusion + npi.n:gramm + npi.n:illusion |item),
                         data = filter(data,region==11), 
                         family = shifted_lognormal(), 
						 prior = priors_basic,
                         iter = 6500, chains =4, 
						 control = list(adapt_delta = 0.95), cores=4)
						 

# posterior probabilities
spill.basic.posteriors = as_draws_df(spill.model.basic)
mean(spill.basic.posteriors$b_npi.n > 0)
mean(spill.basic.posteriors$b_gramm > 0)
mean(spill.basic.posteriors$b_illusion > 0)
mean(spill.basic.posteriors$`b_npi.n:gramm` > 0)
mean(spill.basic.posteriors$`b_npi.n:illusion` > 0)


# nested model spillover region
spill.model.nested <- brm(formula = RT ~ npi.n + gramm + ill.any + ill.ever + 
                            (1+npi.n + gramm + ill.any + ill.ever|PartNum) + 
                            (1+npi.n + gramm + ill.any + ill.ever|item),
                            data = filter(data,region==11), 
                            family = shifted_lognormal(), 
							prior = priors_nested,
                            iter = 6500, chains = 4,
							control = list(adapt_delta = 0.95),cores=4)


spill.nested.posteriors  <- as_draws_df(spill.model.nested, pars= c("b",'ndt') )
mean(spill.nested.posteriors$b_npi.n > 0)
mean(spill.nested.posteriors$b_gramm > 0)
mean(spill.nested.posteriors$`b_npi.n:gramm` > 0)
mean(spill.nested.posteriors$b_ill.ever > 0)
mean(spill.nested.posteriors$b_ill.any > 0)
 

# backtransform estimates of illusion effect to ms
spill.nested.posteriors  <- spill.nested.posteriors %>%
  mutate(`Illusion:Ever` = (exp(b_Intercept - 0.5*b_npi.n + .25*b_gramm+0.5*b_ill.ever)+ndt)-(exp(b_Intercept - 0.5*b_npi.n + .25*b_gramm -0.5*b_ill.ever)+ndt),
         `Illusion:Any` =  (exp(b_Intercept + 0.5*b_npi.n + .25*b_gramm+0.5*b_ill.any)+ndt)-(exp(b_Intercept + 0.5*b_npi.n + .25*b_gramm-0.5*b_ill.any)+ndt),
  )

# plot marginal posterior distributions
mcmc_areas(
  spill.nested.posteriors,
  pars = c("Illusion:Ever","Illusion:Any"),
  prob = 0.95, 
  prob_outer = 0.99, 
  point_est = "mean") +
  ggplot2::scale_y_discrete(labels = c("Illusion:Ever","Illusion:Any")) +
  labs(x='',
       title = "Predicted Illusion Effects: Spillover region") +
  bayesplot::theme_default(base_family = getOption("bayesplot.base_family", "sans")) + 
  theme(plot.title = element_text(size = 14, face = "bold"),
        axis.title.x = element_text(size=12),
        axis.text =element_text(size=12)) + 
  scale_x_continuous(breaks=seq(-20,80, by=20),
                     limits = c(-20,80), 
                     labels = function(x) round(as.numeric(x), digits=1)
)

