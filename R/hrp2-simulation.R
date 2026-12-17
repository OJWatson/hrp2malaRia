
#' Individual Based Malaria Simulator
#'
#' \code{hrp2_Simulation} simulates an individual based malaria system considering
#' multiplicity of infection and infection status of individuals.
#'
#' The simulator considers individuals to progress through the Griffin 2016 model.
#'
#' The model also introduces a further acknowledgement of the hrp2 strains present in hosts, and
#' the effects of this on detection.
#'
#' The model first allocates a fixed length for all storage and proceeds in a ring like fashion allowing for delays to
#' be incorporated.
#'
#' ## Simulation parameters
#' @param years Length of Simulation (years). Default = 0.5
#' @param time.step Simulation time interval considered in days. Has to be 1.
#' @param states Vector of the compartmental states. Default = c(1, 2, 3, 4, 5, 6), which are c("S","D","A","U","T","P")
#' @param storage Number of last time steps to store. If storage = 0 (default), then all results are stored
#' @param storage_capture Number of previous time steps used to calculate mean measures for series. Default = 30
#' @param just_storage_results Boolean for keeping just the storage results.
#' ## Demographic paramaters
#' @param N Population Size. Default = 1000
#' @param max.age Maximum age (years). Default = 100
#' @param strains.0 Ratio of wild type strains to hrp2 at initialisation. Must be an integer. Default = 10
#' @param desired.freq Desired hrp2 deletion frequency to be enforced when a previous simulation is reloaded
#' @param d.death Average life expectancy (years). Deafult = 21
#' ## Epidemiological Parameters
#' @param EIR Maximum EIR / day. Default = 20/365,
#' @param a.0 Age-dependent biting parameter (days). Default = 8*365
#' @param rho Age-dependent biting parameter (days). Default = 0.85
#' @param zeta.sd sd of lognormal distribution used to generate indiviudal specific biting. Default = 1.67
#' @param omega BM age scaling parameter. Default = 0.75
#' ## Entomological parameters
#' @param mu.0 Baseline mosquito mortality. Default = 0.132
#' @param beta Birthrate in form of y = beta[1]*EIR + beta[2]. Default = c(0.0572289,0.0696121)
#' @param theta Seasonal effects. Default = 1
#' @param a.k Daily biting rate. Default = 0.30667
#' @param ss Seasonal fourier terms for rainfall. 7 needed (intercept and first 3 cos and sin terms). Default = NULL
#' @param fitness Relative fitness of hrp2 deletions. Default = 1, i.e. no fitness cost. 
#' ## Diagnostics and nmf
#' @param ft Probability of receiving assesment. One value, or one per day as for microscopy.use. Default = 0.4
#' @param rdt.det Probability of detecting malaria given mono infection of hrp2' strains. One value, or one per day
#'   as for microscopy.use. Default = 1
#' @param rdt.nonadherence Probability of non adherence to test result. One value, or one per day as for
#'   microscopy.use. Default = 0, i.e. perfect adherence
#' @param microscopy.use Probability of microscopy use. One value, or a vector with one value per day simulated in
#'   this call: 365*years + 1 rounded up to a multiple of storage, less one for a new run (whose first day is the
#'   initial state). A wrong length gives an error stating the length needed. Default = 0, i.e. no microscopy
#' @param switch.threshold Annual false-negative rate that triggers a switch to tests that do not rely on hrp2.
#'   The rate is the share of clinical cases in the last 365 days that carry only deleted strains, i.e. the annual
#'   version of Percentange_Clin_Mono. On the first day the rate over the preceding 365 days exceeds
#'   switch.threshold, the trigger time is recorded. Default = NULL, i.e. no switch
#' @param switch.delay Years from the trigger to the switch. From the switch onward microscopy.use is
#'   switch.microscopy.use, whatever was supplied, including in runs continued from this one. Default = 0
#' @param switch.microscopy.use Value of microscopy.use after the switch. Default = 1
#' @param include.nmf Boolean detailing whether to include nmf section. Default = FALSE
#' @param fever.age.breaks Age breaks for fevers
#' @param annual.nmf.per.age.bracket Annual number of non malarial fevers for each age bracket in fever.age.breaks.
#'   Treatment is sought for a fever with probability ft, whatever the infection status of the individual.
#'   Default is based on eLife 2017 Watson et al.
#' @param nmf.multiplier Multiplication for annual.nmf.per.age.bracket to introduce sensitivity. Default = 1
#' @param nmf.ft.DA Boolean. If TRUE (default) a non malarial fever in a diseased or asymptomatic individual is tested and
#'   treated only if treatment is sought (probability ft), as in 0.2.2 onwards. If FALSE every such fever is tested whatever
#'   ft, as in versions before 0.2.2. Susceptible and subpatent individuals use ft either way.
#' ## delays and durations
#' @param delay.mos Mosquito extrinsic incubation period (days). Default = 10
#' @param delay.gam Delay from emergence of blood-stage parasites to onward infectivity (days). Default = 12.5
#' @param d.E Latent period delay in pre-erythrocytic stage (days). Default = 12
#' @param d.I Patent infection duration with no immunity (including disease) (days). Default = 200
#' @param d.T Clinical disease duration with treatment (days). Default  = 5
#' @param d.D Clinical disease duration without treatment (days). Default  = 5
#' @param d.U Sub-patent infection duration (days). Default = 100
#' @param d.P Prophylaxis with SP following treatment duration (days). Default = 25
#' @param d.A Asymptomatic infection duration (days). Default = d.I - d.D
#' ## Pre-erythrocytic immunity parameters
#' @param d.1 = 0.161 Probability with maximum immunity
#' @param d.ID = 10*365 Inverse of decay rate
#' @param I.D0 Scale parameter. Default = 1.58
#' @param k.D Shape parameter. Default = 0.477
#' @param u.D Duration in which immunity is not boosted (days). Default = 9.45
#' @param a.D Scale parameter relating age to immunity (days). Default = 21.923*365
#' @param f.D0 Parameter relating age to immunity. Default = 0.0071
#' @param g.D Shape parameter relating age to immunity. Default = 4.81
#' ## Blood stage immunity parameters
#' @param b.0 Probability with no immunity. Default = 0.590
#' @param b.1 Maximum relative reduction. Default = 0.5
#' @param d.B Inverse of decay rate (days). Default = 10*365
#' @param I.B0 Scale parameter. Default = 43.9
#' @param k.B  Shape parameter. Default = 2.16
#' @param u.B Duration in which immunity is not boosted (days). Default = 7.2
#' ## Acquired and maternal immunity parameters
#' @param phi.0 Probability with no immunity. Default = 0.7916
#' @param phi.1 Maximum relative reduction. Default = 0.00074
#' @param d.CA Inverse of decay rate (days). Default = 30*365
#' @param I.C0 Scale parameter. Default = 18.0
#' @param k.C Shape parameter. Default = 2.37
#' @param u.C Duration in which immunity is not boosted (days). Default = 6.06
#' @param P.M New-born immunity relative to mother’s. Default = 0.774
#' @param d.CM Inverse of decay rate of maternal immunity (days). Default = 67.7
#' ## Severe disease parameters (malariasimulation defaults)
#' @param theta.0 Probability of severe disease per new infection with no immunity. Default = 0.0749886
#' @param theta.1 Maximum relative reduction. Default = 0.0001191
#' @param I.V0 Scale parameter. Default = 1.09629
#' @param k.V Shape parameter. Default = 2.00048
#' @param f.V0 Parameter relating age to immunity. Default = 0.141195
#' @param a.V Scale parameter relating age to immunity (days). Default = 2493.41
#' @param g.V Shape parameter relating age to immunity. Default = 2.91282
#' @param u.V Duration in which severe immunity is not boosted (days). Default = 11.4321
#' @param d.VA Inverse of decay rate of acquired severe immunity (days). Default = 10950
#' @param P.VM New-born severe immunity relative to mother's. Default = 0.195768
#' @param d.VM Inverse of decay rate of maternal severe immunity (days). Default = 76.8365
#' ## contributions to infectious reservoir by state and age
#' @param c.S Contribution from S. Default = 0
#' @param c.D Contribution from D. Default = 0.068
#' @param c.T Contribution from T. Default = 0.32 * c.D
#' @param c.U Contribution from U. Default = 0.0062
#' @param c.A Contribution from A. Default = c.U + (c.D - c.U)*q^g.1, where q is
#' the probability of detection of parasites as calculated using pre-erythrcytic immunity and age
#' @param c.P Contribution from P. Default = 0
#' @param g.1 Relates infectiousness probability of detection. Default = 1.82
#' ## Other params to do with reloading model runs
#' @param direct.input R object for old model run to be restarted. Default = NULL. Takes priority over saved.rds and ID/root
#' @param saved.rds File path for saved model run as rds. Default = NULL. Takes priority over ID/root
#' @param ID ID of model run saved object when using didehpc tools. Default = NULL
#' @param root Name of context root when using didehpc tools to submit and save model runs. Default = NULL.
#'
#' @export
#' @importFrom stats rlnorm
#' @importFrom utils head
#' 
#' @return Result a list of 81 elements including the following
#' Time - Vector of time steps considered
#' Status - Matrix of individuals' infection status by Time
#' Last_Infection_Time - Vector of individual's last infection
#' Last_Bite_Time - Vector of individual's last bite
#' Age - Vector of individual's ages
#' N.Sens - Matrix of individuals' MOI of RDT sensitive strains by Time
#' N.Dels - Matrix of individuals' MOI of RDT resistant strains by Time
#' I.B - Vector of individual's blood stage immunity
#' I.CA - Vector of individual's acquired immunity
#' I.CM - Vector of individual's maternal immunity
#' I.VA - Vector of individual's acquired severe immunity
#' I.VM - Vector of individual's maternal severe immunity
#' I.D - Vector of individual's pre-erythrocytic immunity
#' Counter - Simulation step counter
#' d.EIR - daily EIR in individuals > 18 years, as the proportion bitten at least once a day
#' dEIR.Expected - daily EIR in individuals > 18 years as the expected number of infectious bites per person per
#'   day, without the cap of one bite per person per day
#' I.Reservoir - Vector of each strains weighted contribution to the last step's I.Reservoir
#' Sv - Susceptible mosquito population
#' Ev - Exposed mosquito population
#' Iv - Infected mosquito population
#' Prev - Daily prevalence
#' N.Sens/N.Dels - sum of sensitive to diagnostic and deletion strains
#' Incidence - Clinical cases / population / per day
#' Severe - Expected severe cases / population / per day, i.e. the sum over new infections of their probability
#'   of severe disease. As in malariasimulation, these are hospitalised severe cases at the baseline treatment
#'   coverage the severe model was fitted at, before any adjustment for treatment.
#' Deaths - Expected deaths / population / per day, following postie: each new infection's expected severe
#'   cases are divided by 0.8 (to all severe cases), scaled by (0.58 x p + (1 - p)) / (0.1 x 0.58 + 0.9),
#'   where p is the probability the infection is treated (ft times the chance of RDT detection), and multiplied by
#'   0.8 x 0.065 + 0.2 x 0.60 (case fatality in hospital and in the community)
#' Incidence.05, Severe.05, Deaths.05 - As above for under 5s, per under 5 per day
#' Mono - monoinfected individual proportions
#' FOIv - Force of infection to vectorsf
#' Clin.Window - Clinical cases (row 1) and those carrying only deleted strains (row 2) on each of the last 365 days,
#'   used by the switch
#' Switch.Trigger.Time, Switch.Time - Time the switch was triggered and time it comes into force (NA if never
#'   reached). Also returned as columns when just_storage_results = TRUE
#' S. ... - Series storage of various of the above, including S.Severe, S.Severe.05, S.Deaths and S.Deaths.05,
#'   which are means over the storage_capture days before each storage time, like S.Incidence. S.PCR.210 is PCR
#'   prevalence in 2-10 year olds, alongside microscopy in S.Micro.210, and S.Microscopy.Use is the value of
#'   microscopy.use in force on each storage day. S.dEIR.Expected is the series of dEIR.Expected, averaged like S.dEIR
hrp2_Simulation <- function(
  ## simulation parameters
  ID=NULL,
  saved.rds=NULL,
  root=NULL,
  direct.input = NULL,
  years = 0.5,
  time.step = 1,
  states = c(1, 2, 3, 4, 5, 6),
  storage = 50,
  storage_capture = 30,
  just_storage_results = FALSE,
  #states = c("S","D","A","U","T","P"),
  ## demographic parameters
  N = 1000,
  max.age = 60,
  strains.0 = 10,
  desired.freq = NULL,
  d.death = 21,
  ## epidemiological parameters
  EIR = 20/365,
  a.0 = 8*365,
  rho = 0.85,
  zeta.sd = 1.67,
  omega = 0.8405912,
  ## country / diagnostic parameters
  theta = 1,
  ft = 0.4,
  rdt.det = 1,
  rdt.nonadherence = 0,
  microscopy.use = 0,
  switch.threshold = NULL,
  switch.delay = 0,
  switch.microscopy.use = 1,
  include.nmf = FALSE,
  fever.age.breaks = c(-0.1,1,2,3,4,5,7,9,11,13,15,20,25,30,101),
  annual.nmf.per.age.bracket = c(2.235,1.841,1.503,1.175,0.928,0.67,0.486,0.512,0.475,0.429,0.652,0.747,0.804,0.789),
  nmf.multiplier=1,
  nmf.ft.DA = TRUE,
  ss = NULL,
  fitness = 1,
  ## entomological parameters
  mu.0 = 0.132,
  beta = c(0.05879106,0.07108894),
  a.k = 0.30677,
  ## delays and durations
  delay.mos = 10,
  delay.gam = 12,
  d.E = 12,
  d.I = 200,
  d.T = 5,
  d.D = 5,
  d.U = 110,
  d.P = 25,
  d.A = d.I - d.D,
  ## Pre-erythrocytic immunity parameters
  d.1 = 0.160527,
  d.ID = 10*365,
  I.D0 = 1.577533,
  k.D = 0.476614,
  u.D = 9.44512,
  a.D = 8001.99,
  f.D0 = 0.007055,
  g.D = 4.8183,
  ## Blood stage immunity parameters
  b.0 = 0.590076,
  b.1 = 0.5,
  d.B = 10*365,
  I.B0 = 43.8787,
  k.B = 2.15506,
  u.B = 7.19919,
  ## Acquired and maternal immunity parameters
  phi.0 = 0.791666,
  phi.1 = 0.000737,
  d.CA = 10950,
  I.C0 = 18.02366,
  k.C = 2.36949,
  u.C = 6.06349,
  P.M = 0.774368,
  d.CM = 67.6952,
  ## Severe disease parameters
  theta.0 = 0.0749886,
  theta.1 = 0.0001191,
  I.V0 = 1.09629,
  k.V = 2.00048,
  f.V0 = 0.141195,
  a.V = 2493.41,
  g.V = 2.91282,
  u.V = 11.4321,
  d.VA = 10950,
  P.VM = 0.195768,
  d.VM = 76.8365,
  ## contributions to infectious reservoir by state and age
  g.1 = 1.82425,
  c.S = 0,
  c.D = 0.0676909,
  c.T = 0.322 * c.D,
  c.U = 0.0062,
  c.A = 0, # calculated internally
  c.P = 0)
{
  ##############################################################################################################################################################################
  ## EXTRA FUNCTIONS ##
  ##############################################################################################################################################################################

  ## function to createa annual season patterns
  seasonality <- function(ss){

    # define vector of times spanning one year
    tvec = 1:365

    # calculate Fourier series
    seasonality <- sapply(tvec,function(x) {
      raw <- (ss[1]+ss[2]*cos(2*pi*x/365)+ss[4]*cos(2*2*pi*x/365)+ss[6]*cos(3*2*pi*x/365)+ss[3]*sin(2*pi*x/365)+ss[5]*sin(2*2*pi*x/365)+ ss[7]*sin(3*2*pi*x/365))
    })
    
    seasonality <- seasonality/mean(seasonality)
    
    # ensure that scaling factor never goes below zero (this can happen in practice because we are only using the first few terms in an infinite series)
    seasonality[seasonality<0.001] <- 0.001
    
    return(seasonality)

  }

  ## function to find positions of infected individuals and randomly assign a strain type
  random_strains <- function(res) {
    infected <- which(res$Status[,res$Buffer[res$Counter]] %in% c(2,3,4,5))
    ## 2 in following exponential taken from mean MOI from Omer 2011 being roughly 2
    res$N.Sens[infected,res$Buffer[res$Counter]] <- sample(0:strains.0,size = length(infected),replace = TRUE,prob = rep(1/strains.0,strains.0+1))
    res$N.Dels[infected,res$Buffer[res$Counter]] <- sample(0:1,size = length(infected),replace = TRUE,prob = rep(1,2))
    check <- res$N.Dels[infected,res$Buffer[res$Counter]] + res$N.Sens[infected,1]
    res$N.Sens[infected[which(check==0)],res$Buffer[res$Counter]] <- 1
    return(res)
  }

  ## functon to determine new infection states of confirmed infections
  new_states <- function(prob.matrix){
    return (sample(x = c(2,5,3),size = 1,prob = prob.matrix))
  }

  ## function to update the result matrix in anticipation of next time step
  update <- function(res,i){

    #browser()
    ## initially assume new time-step has same states and strains as before
    ## find buffer position
    im1 <- which(res$Buffer==i-1)

    res$Status[,res$Counter] <- res$Status[,im1]
    res$N.Dels[,res$Counter] <- res$N.Dels[,im1]
    res$N.Sens[,res$Counter] <- res$N.Sens[,im1]

    ## Adjust immunity exponential decline
    res$I.B <- res$I.B*exp(-r.B)
    res$I.CA <- res$I.CA*exp(-r.CA)
    res$I.CM <- res$I.CM*exp(-r.CM)
    res$I.VA <- res$I.VA*exp(-r.VA)
    res$I.VM <- res$I.VM*exp(-r.VM)
    res$I.D <- res$I.D*exp(-r.ID)

    ## Calculate new individual contributions
    
    #browser()
    # individual infectivity to mosquitos contribution

    psi <- (1 - rho*exp(-res$Age/a.0))

    #psi <- psi / (mean(psi) / omega)
    psi <- psi/mean(psi)

    res$pie[,res$Counter] <- psi * zeta

    ## find buffer position
    img <- which(res$Buffer==i-rounded.delay.gam)
    imm <- which(res$Buffer==i-rounded.delay.mos)
    
    # calculate strains present in humans proportional to their individual bite rates and weighted MOI
    tots <- res$N.Dels[,img]+res$N.Sens[,img]
    tots[tots==0] <- NaN

    h.del.reservoir <- res$pie[,img]*res$N.Dels[,img]
    h.sen.reservoir <- res$pie[,img]*res$N.Sens[,img]

    # calculate contribution based on their infection status
    ## first non age dependent, i.e. non asymptomatic
    cont <- vector(mode = "numeric", length = N)
    non.A <- which(res$Status[,img] %in% c(2,4,5))
    cont[non.A] <- contribution[res$Status[non.A,img]]

    ## then asymptomatics
    A <- which(res$Status[,img] %in% 3)
    # calculate the f.D function
    f.D <- 1 - ((1 - f.D0) / (1 + ((res$Age[A] / a.D)^g.D)))

    # calculate q, which examines asymptomatics in terms of their parasetemia and thus contribution
    q <- d.1 + ( (1 - d.1) / (1 + f.D*((res$I.D[A] / I.D0)^k.D)))
    cont[A] <- c.U + (c.D - c.U)*(q^g.1)

    # those born after the lagged day hold the lagged status of the person who died in their place, so contribute
    # nothing (a death resets that day's status to susceptible, so those born on the lagged day already contribute nothing)
    cont[res$Age < rounded.delay.gam - 1] <- 0

    # multiply contribution by human reservoir
    h.del.reservoir <- (h.del.reservoir * cont)/tots
    h.sen.reservoir <- (h.sen.reservoir * cont)/tots


    # calculate human reservoir ( this is  the lagged reservoir due to gametocytogenesis and this FOIv is also the FOIv from delay_gam days earlier)
    res$I.Reservoir[,res$Counter] <- c(sum(h.del.reservoir,na.rm=TRUE)/N,sum(h.sen.reservoir,na.rm=TRUE)/N)
    res$FOIv[res$Counter] <- a.k*sum(res$I.Reservoir[,res$Counter])
    
    # mosquito dynamics
    surv.0 <- exp(-mu.0 * delay.mos)
    res$ince[res$Counter] <- res$FOIv[res$Counter]*res$Sv[im1]
    ince <- res$ince[res$Counter]
    incv <- res$ince[imm]  * surv.0

    mv <- res$Sv[im1]+res$Ev[im1]+res$Iv[im1]
    beta <- res$mv_eq * mu.0 * theta[i]

    res$Sv[res$Counter] <- max(0,res$Sv[im1] + (-ince - (mu.0*res$Sv[im1]) + beta))
    res$Ev[res$Counter] <- max(0,res$Ev[im1] + (ince - incv - (mu.0*res$Ev[im1])))
    res$Iv[res$Counter] <- max(0,res$Iv[im1] + (incv - (mu.0*res$Iv[im1])))

    if(is.na(res$Iv[res$Counter])){
      # catach <- 7
      # browser()
      stop("infectious mosquitoes (Iv) are NA on day ", i, call. = FALSE)
    }
    return(res)
  }

  ## function to delete the last column from results as the last time step is not updated
  end_curation <- function(res){
    res$Time <- head(res$Time,-1)
    res$N.Dels <- res$N.Dels[,-res$Counter]
    res$N.Sens <- res$N.Sens[,-res$Counter]
    res$Status <- res$Status[,-res$Counter]
    res$Infections <- head(res$Infections, -1)
    res$Kidz.Infections <- head(res$Kidz.Infections, -1)
    res$dEIR <- head(res$dEIR, -1)
    res$dEIR.Expected <- head(res$dEIR.Expected, -1)
    res$Sv <- head(res$Sv, -1)
    res$Ev <- head(res$Ev, -1)
    res$Iv <- head(res$Iv, -1)
    res$FOIv <- head(res$FOIv,-1)
    res$Counter <- res$Counter - 1
    return(res)
  }

  # function to reload specified result
  fetch <- function(res,ID,direct.input){

    if(!is.null(direct.input)){
      reload.res <- direct.input
    } else if (!is.null(saved.rds)){
      reload.res <- readRDS(saved.rds)
    } else {
      reload.res <- context::task_result(id = ID,db = root)
    }
    
    # runs saved before severe disease was added: start severe immunity from clinical immunity, no severe history
    if(is.null(reload.res$I.VA)){
      reload.res$I.VA <- reload.res$I.CA
      reload.res$I.VM <- reload.res$I.CM * P.VM / P.M
      reload.res$Last_Infection_Time.VA <- reload.res$Last_Infection_Time.CA
      reload.res$Severe <- reload.res$Severe.05 <- reload.res$Deaths <- reload.res$Deaths.05 <- 0 * reload.res$Incidence
      reload.res$S.Severe <- reload.res$S.Severe.05 <- reload.res$S.Deaths <- reload.res$S.Deaths.05 <- NA * reload.res$S.Incidence
    }

    # runs saved before PCR 2-10 and the switch were added: empty rolling window, not triggered, no series history
    if(is.null(reload.res$Clin.Window)){
      reload.res$Clin.Window <- matrix(NA_real_, nrow = 2, ncol = 365)
      reload.res$Switch.Trigger.Time <- reload.res$Switch.Time <- NA_real_
      reload.res$S.PCR.210 <- reload.res$S.Microscopy.Use <- NA * reload.res$S.Incidence
    }

    # runs saved before expected EIR was added: no history
    if(is.null(reload.res$dEIR.Expected)){
      reload.res$dEIR.Expected <- NA * reload.res$dEIR
      reload.res$S.dEIR.Expected <- NA * reload.res$S.dEIR
    }

    # runs saved when infected hosts could lose their last strain: give each strainless infected host one strain,
    # deleted with probability equal to the current deleted frequency
    strainless <- reload.res$Status %in% 2:5 & (reload.res$N.Dels + reload.res$N.Sens) == 0
    reload.res$N.Dels[strainless] <- rbinom(sum(strainless), 1, sum(reload.res$N.Dels) / sum(reload.res$N.Dels + reload.res$N.Sens))
    reload.res$N.Sens[strainless] <- 1 - reload.res$N.Dels[strainless]

    #browser()
    new_time <- c(reload.res$Time,c(res$Time[2:(length(res$Time))]+max(reload.res$Time)))
    res <- reload.res
    res$Time <- new_time
    
    ## series
    res$S.Times <- reload.res$S.Times
    res$S.Status <- cbind(reload.res$S.Status,matrix(0,nrow=6,ncol=length(save.times)))
    res$S.dEIR <- c(reload.res$S.dEIR,rep(0,length(save.times)))
    res$S.dEIR.Expected <- c(reload.res$S.dEIR.Expected,rep(0,length(save.times)))
    res$S.I.B <- c(reload.res$S.I.B,rep(0,length(save.times)))
    res$S.I.CA <- c(reload.res$S.I.CA,rep(0,length(save.times)))
    res$S.I.CM <- c(reload.res$S.I.CM,rep(0,length(save.times)))
    res$S.I.D <- c(reload.res$S.I.D,rep(0,length(save.times)))
    res$S.Prev.All <- c(reload.res$S.Prev.All,rep(0,length(save.times)))
    res$S.Prev.05 <- c(reload.res$S.Prev.05,rep(0,length(save.times)))
    res$S.PCR.All <- c(reload.res$S.PCR.All,rep(0,length(save.times)))
    res$S.Micro.210 <- c(reload.res$S.Micro.210,rep(0,length(save.times)))
    res$S.PCR.210 <- c(reload.res$S.PCR.210,rep(0,length(save.times)))
    res$S.Microscopy.Use <- c(reload.res$S.Microscopy.Use,rep(0,length(save.times)))
    res$S.N.Sens <- c(reload.res$S.N.Sens,rep(0,length(save.times)))
    res$S.N.Dels <- c(reload.res$S.N.Dels,rep(0,length(save.times)))
    res$S.N.Sens.05 <- c(reload.res$S.N.Sens.05,rep(0,length(save.times)))
    res$S.N.Dels.05 <- c(reload.res$S.N.Dels.05,rep(0,length(save.times)))
    res$S.Incidence <- c(reload.res$S.Incidence,rep(0,length(save.times)))
    res$S.Incidence.05 <- c(reload.res$S.Incidence.05,rep(0,length(save.times)))
    res$S.Prev.Mono.D <- c(reload.res$S.Prev.Mono.D,rep(0,length(save.times)))
    res$S.Prev.Mono.S <- c(reload.res$S.Prev.Mono.S,rep(0,length(save.times)))
    res$S.Prev.Mono.D.05 <- c(reload.res$S.Prev.Mono.D.05,rep(0,length(save.times)))
    res$S.Prev.Mono.S.05 <- c(reload.res$S.Prev.Mono.S.05,rep(0,length(save.times)))
    res$S.Clin.Mono.D <- c(reload.res$S.Clin.Mono.D,rep(0,length(save.times)))
    res$S.Clin.Mono.S <- c(reload.res$S.Clin.Mono.S,rep(0,length(save.times)))
    res$S.Clin.Mono.D.05 <- c(reload.res$S.Clin.Mono.D.05,rep(0,length(save.times)))
    res$S.Clin.Mono.S.05 <- c(reload.res$S.Clin.Mono.S.05,rep(0,length(save.times)))
    res$S.Severe <- c(reload.res$S.Severe,rep(0,length(save.times)))
    res$S.Severe.05 <- c(reload.res$S.Severe.05,rep(0,length(save.times)))
    res$S.Deaths <- c(reload.res$S.Deaths,rep(0,length(save.times)))
    res$S.Deaths.05 <- c(reload.res$S.Deaths.05,rep(0,length(save.times)))

    return(res)
  }

  # function to change which strains infected individuals posses given a desired frequency of deleted strains
  freq.adjust <- function(res,target){
    #browser()
    former.hrp2 <- colSums(res$N.Sens)
    former.hrp2d <- colSums(res$N.Dels)
    former.ratio <- former.hrp2d/colSums(rbind(former.hrp2d,former.hrp2))

    hrp2d.tot <- colSums(res$N.Dels)
    hrp2.tot <- colSums(res$N.Sens)
    tot.tot <- colSums(rbind(hrp2d.tot,hrp2.tot))

    desired.d.tot <- round(tot.tot*target)
    n.change <- hrp2d.tot -  desired.d.tot

    if(sum(n.change) > 0){

      del.pos <- which(res$N.Dels!=0)
      dels <- res$N.Dels[del.pos]


      to.be.changed <- table(sample(rep(del.pos,dels),size = sum(n.change),replace=F))

      res$N.Dels[as.numeric(names(to.be.changed))] <- res$N.Dels[as.numeric(names(to.be.changed))] - to.be.changed
      res$N.Sens[as.numeric(names(to.be.changed))] <- res$N.Sens[as.numeric(names(to.be.changed))] + to.be.changed

    } else if (sum(n.change) < 0){

      sen.pos <- which(res$N.Sens!=0)
      sens <- res$N.Sens[sen.pos]


      to.be.changed <- table(sample(rep(sen.pos,sens),size = abs(sum(n.change)),replace=F))

      res$N.Dels[as.numeric(names(to.be.changed))] <- res$N.Dels[as.numeric(names(to.be.changed))] + to.be.changed
      res$N.Sens[as.numeric(names(to.be.changed))] <- res$N.Sens[as.numeric(names(to.be.changed))] - to.be.changed

    }

    hrp2 <- colSums(res$N.Sens)
    hrp2d <- colSums(res$N.Dels)
    ratio <- hrp2d/colSums(rbind(hrp2d,hrp2))

    hrp2.multipliers <- (hrp2/former.hrp2)
    hrp2d.multipliers <- (hrp2d/former.hrp2d)
    
    if(is.element(Inf,hrp2d.multipliers)){
      temp_res <- t(cbind(res$I.Reservoir[1,],res$I.Reservoir[2,]*hrp2.multipliers))
      temp_res[1,] <- res$I.Reservoir[2,] - temp_res[2,]
      res$I.Reservoir <- temp_res
    } else if(is.element(Inf,hrp2.multipliers)){
      temp_res <- t(cbind(res$I.Reservoir[1,]*hrp2d.multipliers,res$I.Reservoir[2,]))
      temp_res[2,] <- res$I.Reservoir[1,] - temp_res[1,]
      res$I.Reservoir <- temp_res
    } else {
      res$I.Reservoir <- t(cbind(res$I.Reservoir[1,]*hrp2d.multipliers,res$I.Reservoir[2,]*hrp2.multipliers))
    }
    return(res)

  }


  ########################################################################################################################################################################################################################################
  ## HANDLE VARIABLES ##
  ########################################################################################################################################################################################################################################

  ## Handle arguments and create simulation variables
  #################################

  # variables to determine size preallocation
  max.time <- round(365 * years)
  its <- (max.time/time.step)+1

  ### res.cols <- (max.time/time.step)+1

  ## buffer set up
  res.cols <- storage
  buffer <- 1:res.cols
  ## round its up to the nearest res.cols so that result represents the last res.cols steps nicely
  its <- ceiling(its/res.cols)*res.cols
  max.time <- its*time.step
  logtenth <- floor(seq(2,its,its/10))


  # Sample of ages from given age distribution
  age <- sample(0:(365*max.age),size = N,replace = TRUE,prob = (365*max.age)*exp((0:(365*max.age))/-(d.death*365)))

  # lognormal individual biting heterogeneity
  zeta <- rlnorm(n = N,meanlog = -zeta.sd/2, sdlog = sqrt(zeta.sd))

  # beta given the roughly desired EIR
  beta <- beta[1]*(EIR*365) + beta[2]

  # group infectious state contributions for later
  contribution <- as.numeric(rbind(c.S,c.D,0,c.U,c.T,c.P))*time.step

  # seasonal effects
  theta <- rep(theta,length.out=max.time+1)

  # if alternative country parameterisation is set load from data frame
  if (!is.null(ss)){
    theta <- rep(seasonality(ss),length.out=max(max.time+1,365))
  }

  # individual ids
  ids <- 1:N


  # Rough equilibrium starting points relationship
  dat <- eq.0

  ## Create fixed variables
  #################################

  # total delay
  rounded.delay.mos <- round((delay.mos)/time.step)
  rounded.delay.gam <- round((delay.gam)/time.step)
  rounded.dE <- round((d.E)/time.step)
  # the results ring must reach back to the reservoir that seeds each day's new infections' strains
  if(storage <= rounded.dE + rounded.delay.mos) stop("storage must be more than d.E + delay.mos", call. = FALSE)
  # per time step rate for treatment
  r.T = time.step /d.T
  # per time step rate for clinincal disease clearance
  r.D = time.step /d.D
  # per time step rate for becoming newly susceptible
  r.U = time.step /d.U
  # per time step rate for prophylaxis clearance
  r.P = time.step /d.P
  # per time step rate for sub-patent infection development
  r.A = time.step / d.A
  # per time step deccrease in blood stage immunity
  r.ID = time.step / d.ID
  # per time step decrease in pre-erythrocytic immunity
  r.B = time.step / d.B
  # per time step deccrease in acquired immunity
  r.CA = time.step / d.CA
  # per time step deccrease in maternal immunity
  r.CM = time.step / d.CM
  # per time step deccrease in acquired and maternal severe immunity
  r.VA = time.step / d.VA
  r.VM = time.step / d.VM
  # deaths per severe case, following postie (Griffin et al 2016): severe cases are counted as hospitalised, which are
  # 80% of all severe cases; treating the infection averts 42% of severe cases, relative to the 10% treatment coverage
  # the severe model was fitted at; case fatality is 0.065 in hospital and 0.60 in the community
  sev.treated.rr <- 0.58
  sev.death.scaler <- (0.8*0.065 + 0.2*0.60) / 0.8 / (0.1*sev.treated.rr + 0.9)
  # per time step rate of death
  r.Death = time.step/(d.death*365)
  # per time step fever rate
  annual.nmf.per.age.bracket = (nmf.multiplier*annual.nmf.per.age.bracket) / (365/time.step)

  srs <- years*12
  save.times <- floor(seq(30,its,its/srs))


  ## Initiate Results Matrix ##
  ##########################################################
  res <- list("Buffer" = buffer,
              "Time" = seq(from=0,to=max.time,by=time.step),
              "Status" = matrix(nrow = N,ncol = res.cols,data = 0),
              "Age" = age,
              "Zeta" = zeta,
              "Counter" = 1,

              ## Immunity outputs

              "Last_Infection_Time.CA" = runif(N,0,1),
              "Last_Infection_Time.D" = runif(N,0,1),
              "Last_Bite_Time" = runif(N,0,1),
              "Last_Infection_Time.VA" = vector(mode = "numeric", length = N),
              "I.B" = vector(mode = "numeric", length = N),
              "I.CA" = vector(mode = "numeric", length = N),
              "I.CM" = vector(mode = "numeric", length = N),
              "I.VA" = vector(mode = "numeric", length = N),
              "I.VM" = vector(mode = "numeric", length = N),
              "I.D" = vector(mode = "numeric", length = N),

              ## Mosquito / infection reservoirs and contribution lags

              "I.Reservoir" = matrix(0,nrow = 2,ncol=res.cols),
              "ince" = vector(mode = "numeric", length = res.cols),
              "pie" = matrix(nrow = N,ncol = res.cols,data = 0),
              "Sv" = vector(mode = "numeric", length = res.cols),
              "Ev" = vector(mode = "numeric", length = res.cols),
              "Iv" = vector(mode = "numeric", length = res.cols),

              ## Prevalence / Incidence outputs

              "Prev.All" = vector(mode = "numeric", length = res.cols),
              "Prev.05" = vector(mode = "numeric", length = res.cols),
              "N.Sens" = matrix(nrow = N,ncol = res.cols,data = 0),
              "N.Dels" = matrix(nrow = N,ncol = res.cols,data = 0),
              "N.Sens.05" = vector(mode = "numeric", length = res.cols),
              "N.Dels.05" = vector(mode = "numeric", length = res.cols),
              "Incidence" = vector(mode = "numeric", length = res.cols),
              "Incidence.05" = vector(mode = "numeric", length = res.cols),
              "Severe" = vector(mode = "numeric", length = res.cols),
              "Severe.05" = vector(mode = "numeric", length = res.cols),
              "Deaths" = vector(mode = "numeric", length = res.cols),
              "Deaths.05" = vector(mode = "numeric", length = res.cols),
              "Prev.Mono.D" = vector(mode = "numeric", length = res.cols),
              "Prev.Mono.S" = vector(mode = "numeric", length = res.cols),
              "Prev.Mono.D.05" = vector(mode = "numeric", length = res.cols),
              "Prev.Mono.S.05" = vector(mode = "numeric", length = res.cols),
              "Clin.Mono.D" = vector(mode = "numeric", length = res.cols),
              "Clin.Mono.S" = vector(mode = "numeric", length = res.cols),
              "Clin.Mono.D.05" = vector(mode = "numeric", length = res.cols),
              "Clin.Mono.S.05" = vector(mode = "numeric", length = res.cols),
              "dEIR" = vector(mode = "numeric", length = res.cols),
              "dEIR.Expected" = vector(mode = "numeric", length = res.cols),
              "FOIv" = vector(mode = "numeric", length = res.cols),

              ## Switch to tests not relying on hrp2: clinical cases (row 1) and those with only deleted strains (row 2)
              ## over the last 365 days, and times the switch is triggered and comes into force

              "Clin.Window" = matrix(NA_real_, nrow = 2, ncol = 365),
              "Switch.Trigger.Time" = NA_real_,
              "Switch.Time" = NA_real_,

              ## Series Collection also

              "S.Times" = save.times,
              "S.Status" = matrix(nrow = 6,ncol = srs,data = 0),
              "S.I.B" = vector(mode = "numeric", length = srs),
              "S.I.CA" = vector(mode = "numeric", length = srs),
              "S.I.CM" = vector(mode = "numeric", length = srs),
              "S.I.D" = vector(mode = "numeric", length = srs),
              "S.Prev.All" = vector(mode = "numeric", length = srs),
              "S.Prev.05" = vector(mode = "numeric", length = srs),
              "S.N.Sens" = vector(mode = "numeric", length = srs),
              "S.N.Dels" = vector(mode = "numeric", length = srs),
              "S.N.Sens.05" = vector(mode = "numeric", length = srs),
              "S.N.Dels.05" = vector(mode = "numeric", length = srs),
              "S.Incidence" = vector(mode = "numeric", length = srs),
              "S.Incidence.05" = vector(mode = "numeric", length = srs),
              "S.Prev.Mono.D" = vector(mode = "numeric", length = srs),
              "S.Prev.Mono.S" = vector(mode = "numeric", length = srs),
              "S.Prev.Mono.D.05" = vector(mode = "numeric", length = srs),
              "S.Prev.Mono.S.05" = vector(mode = "numeric", length = srs),
              "S.Clin.Mono.D" = vector(mode = "numeric", length = srs),
              "S.Clin.Mono.S" = vector(mode = "numeric", length = srs),
              "S.Clin.Mono.D.05" = vector(mode = "numeric", length = srs),
              "S.Clin.Mono.S.05" = vector(mode = "numeric", length = srs),
              "S.dEIR" = vector(mode = "numeric", length = srs),
              "S.dEIR.Expected" = vector(mode = "numeric", length = srs),
              "S.PCR.All" = vector(mode = "numeric", length = srs),
              "S.Micro.210" = vector(mode = "numeric", length = srs),
              "S.Severe" = vector(mode = "numeric", length = srs),
              "S.Severe.05" = vector(mode = "numeric", length = srs),
              "S.Deaths" = vector(mode = "numeric", length = srs),
              "S.Deaths.05" = vector(mode = "numeric", length = srs),
              "S.PCR.210" = vector(mode = "numeric", length = srs),
              "S.Microscopy.Use" = vector(mode = "numeric", length = srs)

  )

  if(!is.null(ID)){

    #browser()
    
    # reload previous simulations
    res <- fetch(res,ID,direct.input)
    
    

    # adjust allele frequencies if required
    if(!is.null(desired.freq)){
      res <- freq.adjust(res,desired.freq)
      # the switch's rolling window describes the old frequencies, so start it again
      res$Clin.Window[] <- NA
    }
    # collect non stored varables and prepare results for new simulation
    zeta <- res$Zeta
    max.time <- max(res$Time)+1
    if(is.null(ss)){
      theta <- rep(1,length.out=max.time)
    } else {
      theta <- rep(theta[1:365],length.out=max.time) 
    }
    #res <- update(res,res$Buffer[1])
    start <- res$Buffer[1]
    save.times <- floor(seq(start+28,max.time-1,(its-1)/srs))
    logtenth <- floor(seq(start+1,max.time-1,its/10))
    res$S.Times <- c(res$S.Times,save.times)
    its <- max.time - 1

    true_rounded.delay.gam <- rounded.delay.gam
    true_rounded.delay.mos <- rounded.delay.mos
    true_rounded.dE <- rounded.dE

    ptm <- proc.time()

  } else {

    res$Sv[1] <- 0.4212434*(EIR*365) + 0.5143586
    res$Ev[1] <- 0.018553*(EIR*365)
    res$Iv[1] <- 0.006762714*(EIR*365)
    
    res$mv_eq <-  res$Sv[1] + res$Ev[1] + res$Iv[1]

    dat.x <- c(1,2,3,4,5,6,7,8,9,10,15,20,25,30,35,40,45,50,55,60,65,70,75,80,85,90,95,100,105,
               110,115,120,125,130,135,140,145,150,155,160,165,170,175,180,185,190,195,200)

    eq <- which.min(abs(dat.x-(EIR*365)))

    ## initialise day 1 from previous equilibriums
    res$Status[,1]<- sample(states,N,replace = TRUE,
                            prob = c(dat$Eq.States[eq,])
    )

    ## randomly assign strains to those infected
    res <- random_strains(res)
    ##########################################
    ## INITIALISATION ##
    ####################

    # individual biting heterogeneity scaled by new ages
    psi <- (1 - rho*exp(-res$Age/a.0))
    psi <- psi/mean(psi)
    res$pie[,res$Counter] <- psi * zeta
    
    ##  immunities from previous data equilibriums
    res$I.D <- 1.4*zeta * dat$Eq.I.D[eq,1]*age + dat$Eq.I.D[eq,2]
    res$I.CA <- 1.3*zeta * dat$Eq.I.CA[eq,1]*age + dat$Eq.I.CA[eq,2]
    res$I.B <- 0.9*zeta * dat$Eq.I.B[eq,1]*age + dat$Eq.I.B[eq,2]

    mum.pos <- res$Age %in% seq(from=20*365, to=21*365, by=0.5) # "mums"
    res$I.CM <- (P.M * mean(res$I.CA[mum.pos])) * exp(-res$Age*r.CM) # maternal immunity

    # biting success rate dependent on age and pre-erythocytic immunity
    b <- b.0 * ( b.1 + ( (1 - b.1) / (1 + (res$I.B / I.B0)^k.B) ) )

    # severe immunity is boosted like I.CA but with a longer refractory period, so start it from I.CA scaled by the
    # ratio of equilibrium boosting rates, foi / (1 + foi*u), at each individual's daily force of infection foi
    foi <- EIR * res$pie[,res$Counter] * b
    res$I.VA <- res$I.CA * (1 + foi*u.C) / (1 + foi*u.V)
    res$I.VM <- (P.VM * mean(res$I.VA[mum.pos])) * exp(-res$Age*r.VM) # maternal severe immunity
    res$Last_Infection_Time.VA <- res$Last_Infection_Time.CA

    # symptom success rate dependent on age and pre-erythocytic immunity
    phi <- phi.0 * ( phi.1 + ( (1 - phi.1) / (1 + ((res$I.CA +res$I.CM) / I.C0)^k.C) ) )

    ## set true delay for initialisation hack
    true_rounded.delay.gam <- rounded.delay.gam
    true_rounded.delay.mos <- rounded.delay.mos
    true_rounded.dE <- rounded.dE

    rounded.delay.gam <- 1
    rounded.delay.mos <- 1
    rounded.dE <- 1
    
    ########################
    ## END INITIALISATION ##
    ##########################################

    ## prepare next step and start simulation from there
    ## buffering

    i <- 1
    res$Counter <- res$Counter + 1
    if (res$Counter > res.cols) res$Counter <- 1
    res$Buffer[res$Counter] <- i + 1

    # fill in initial timestep with any within update res params
    res <- update(res,i+1)
    res$I.Reservoir[,1] <- res$I.Reservoir[,2]
    res$ince[1] <- res$ince[2]
    
    start <- res$Counter
    ## start timer
    ptm <- proc.time()

  }

  ## diagnostic inputs can change over time, so expand each to one value per day simulated in this call
  n.days <- its - start + 1
  daily <- function(x, name){
    if(!is.numeric(x) || !(length(x) %in% c(1, n.days)) || anyNA(x) || any(x < 0 | x > 1)){
      stop(name, " must be one probability or a vector of ", n.days, " probabilities, one per day simulated ",
           "(365*years + 1 rounded up to a multiple of storage, less one for a new run)", call. = FALSE)
    }
    rep(x, length.out = n.days)
  }
  ft <- daily(ft, "ft")
  rdt.det <- daily(rdt.det, "rdt.det")
  rdt.nonadherence <- daily(rdt.nonadherence, "rdt.nonadherence")
  microscopy.use <- daily(microscopy.use, "microscopy.use")
  stopifnot(is.null(switch.threshold) || (is.numeric(switch.threshold) && length(switch.threshold) == 1),
            length(switch.delay) == 1, switch.delay >= 0,
            length(switch.microscopy.use) == 1, switch.microscopy.use >= 0, switch.microscopy.use <= 1)

  ########################################################################################################################################################################################################################################
  ## INITIATE LOOP ##
  ########################################################################################################################################################################################################################################

  for (i in start:(its)){

    t <- res$Time[i]
    # day of this call, for the diagnostic inputs
    d <- i - start + 1

    # switch to tests not relying on hrp2: on the first day the share of clinical cases over the last 365 days that carry
    # only deleted strains exceeds switch.threshold, set microscopy.use to switch.microscopy.use switch.delay years later
    if(!is.null(switch.threshold) && is.na(res$Switch.Trigger.Time) && !anyNA(res$Clin.Window) &&
       sum(res$Clin.Window[1,]) > 0 && sum(res$Clin.Window[2,]) / sum(res$Clin.Window[1,]) > switch.threshold){
      res$Switch.Trigger.Time <- t
      res$Switch.Time <- t + round(365*switch.delay)
    }
    if(!is.na(res$Switch.Time) && t >= res$Switch.Time) microscopy.use[d] <- switch.microscopy.use

    ## initial hack to allow the first delay time steps to iterate
    if (i>storage){
     # browser()
      rounded.delay.gam <- true_rounded.delay.gam
      rounded.delay.mos <- true_rounded.delay.mos
      rounded.dE <- true_rounded.dE
    }

    ## prepare next time step ##
    ############################

    ## parameters that are needed outside the update loop ##

    # individual biting heterogeneity scaled by new ages
    # psi <- (1 - rho*exp(-res$Age/a.0))
    # 
    # #psi <- psi / (mean(psi) / omega)
    # psi <- psi/mean(psi)
    # 
    # # first calculate biting rites for today
    # pie[,res$Counter] <- psi * zeta

    ## find buffer position
    ime <- which(res$Buffer==i-rounded.dE)
    # strains come from the reservoir that infected the mosquitoes biting d.E days ago, delay.mos days before they
    # became infectious (day 1 on the first day of a new run)
    imm <- which(res$Buffer==max(1,i-rounded.dE-rounded.delay.mos))

    # biting rates from d.E days earlier, except for those born since, whose slot then held the person who died in
    # their place, so they are bitten at their own rate
    pie.e <- res$pie[,ime]
    young <- which(res$Age < rounded.dE)
    pie.e[young] <- res$pie[young,res$Counter]

    num.bites <- rbinom(n = N,1,prob = 1-exp(-(a.k * time.step * pie.e * res$Iv[ime])))
    #browser()
    pos.bites <- which(num.bites>0)

    res$dEIR[res$Counter] <- sum(num.bites[res$Age>(18*365)])/(sum(res$Age>(18*365))*time.step)
    res$dEIR.Expected[res$Counter] <- mean((a.k * res$pie[,ime] * res$Iv[ime])[res$Age>(18*365)])
    test <- sum(num.bites[res$Age>(58*365)])/(sum(res$Age>(58*365))*time.step)
    ## logging
    if(is.element(i,logtenth)) {
      print(c(as.integer(i),res$Sv[res$Counter],res$Ev[res$Counter],res$Iv[res$Counter],res$dEIR[res$Counter]*365,test*365))
    }

    # update immunity due to bites
    bite.boostables.pos <- pos.bites[which(res$Last_Bite_Time[pos.bites] < t - u.B)]
    res$I.B[bite.boostables.pos] <- res$I.B[bite.boostables.pos] + 1

    # update time of last bite
    res$Last_Bite_Time[bite.boostables.pos] <- t - (res$Last_Bite_Time[bite.boostables.pos] -
                                                      floor(res$Last_Bite_Time[bite.boostables.pos] ))

    # biting success rate dependent on age and pre-erythocytic immunity
    b <- b.0 * ( b.1 + ( (1 - b.1) / (1 + ((res$I.B / I.B0)^k.B) ) ) )

    # find the positions of individuals who were bitten and can be infected, i.e. are S, D, A or U today
    I_pos <- pos.bites[res$Status[pos.bites,res$Counter] %in% c(1,2,3,4)]

    # apply force of infection to all individuals who have been bitten and can be infected
    foni <-  (1-b[I_pos])^num.bites[I_pos]
    new.infections <- rbinom(n = length(foni),1,prob = foni)

    pos.new.infections <- I_pos[which(new.infections==0)]
    num.new.infections <- length(pos.new.infections)


    # catch if no infections
    if(num.new.infections==0) {
      no.infections <- TRUE
      pos.no.infections <- ids
      # so no severe cases or deaths today
      res$Severe[res$Counter] <- res$Severe.05[res$Counter] <- 0
      res$Deaths[res$Counter] <- res$Deaths.05[res$Counter] <- 0
    } else {
      no.infections <- FALSE
      pos.no.infections <- ids[-pos.new.infections]

      # update immunity due to inoculating bites
      I.D.boostables.pos <- pos.new.infections[which(res$Last_Infection_Time.D[pos.new.infections] < t - u.D)]
      I.CA.boostables.pos <- pos.new.infections[which(res$Last_Infection_Time.CA[pos.new.infections] < t - u.C)]
      res$I.D[I.D.boostables.pos] <- res$I.D[I.D.boostables.pos] + 1
      res$I.CA[I.CA.boostables.pos] <- res$I.CA[I.CA.boostables.pos] + 1
      I.VA.boostables.pos <- pos.new.infections[which(res$Last_Infection_Time.VA[pos.new.infections] < t - u.V)]
      res$I.VA[I.VA.boostables.pos] <- res$I.VA[I.VA.boostables.pos] + 1

      # symptom success rate dependent on age and acquired immunity
      phi <- phi.0 * ( phi.1 + ( (1 - phi.1) / (1 + ( ( (res$I.CA +res$I.CM) / I.C0 )^k.C) ) ) )

      # probability each new infection is severe, dependent on age and severe immunity (whatever its clinical outcome)
      f.V <- 1 - ((1 - f.V0) / (1 + ((res$Age[pos.new.infections] / a.V)^g.V)))
      theta.V <- theta.0 * ( theta.1 + ( (1 - theta.1) /
                  (1 + f.V*( ( (res$I.VA[pos.new.infections] + res$I.VM[pos.new.infections]) / I.V0 )^k.V) ) ) )

      # update time of last infection
      res$Last_Infection_Time.CA[I.CA.boostables.pos] <- t - (res$Last_Infection_Time.CA[I.CA.boostables.pos] -
                                                                floor(res$Last_Infection_Time.CA[I.CA.boostables.pos]))
      res$Last_Infection_Time.D[I.D.boostables.pos] <- t - (res$Last_Infection_Time.D[I.D.boostables.pos] -
                                                              floor(res$Last_Infection_Time.D[I.D.boostables.pos]))
      res$Last_Infection_Time.VA[I.VA.boostables.pos] <- t - (res$Last_Infection_Time.VA[I.VA.boostables.pos] -
                                                                floor(res$Last_Infection_Time.VA[I.VA.boostables.pos]))
    }

    if(!no.infections){

      # U are subpatenet so when considered for reinfection they are essentially gaining a monoinfection in terms of when
      # we consider them for treatment by RDT
      pos.new.infections.U <- pos.new.infections[res$Status[pos.new.infections,res$Counter] == 4]
      pos.new.infections.non.U <- setdiff(pos.new.infections,pos.new.infections.U)

      # If there are any assumed fitness effects we assume that it causes an overall effect on the deletion strain contribution to
      # the infectious reservoir
      if(fitness != 1){

        fitness.effect <- res$I.Reservoir[,imm] * c(fitness,1)

        # draw which strains are passed on
        new.strains.U <- sample(x = c(FALSE,TRUE), size = length(pos.new.infections.U),replace = TRUE, prob = fitness.effect)
        new.strains.non.U <- sample(x = c(FALSE,TRUE), size = length(pos.new.infections.non.U),replace = TRUE, fitness.effect)
      } else {

        # draw which strains are passed on
        new.strains.U <- sample(x = c(FALSE,TRUE), size = length(pos.new.infections.U),replace = TRUE, prob = res$I.Reservoir[,imm])
        new.strains.non.U <- sample(x = c(FALSE,TRUE), size = length(pos.new.infections.non.U),replace = TRUE, prob = res$I.Reservoir[,imm])

      }
      # Add strain to those who are non U previously
      res$N.Sens[pos.new.infections.non.U[new.strains.non.U],res$Counter] <- res$N.Sens[pos.new.infections.non.U[new.strains.non.U],res$Counter] + 1
      res$N.Dels[pos.new.infections.non.U[!new.strains.non.U],res$Counter] <- res$N.Dels[pos.new.infections.non.U[!new.strains.non.U],res$Counter] + 1

      # Save all strains from those who are U before assigning one strain
      U.sens <- res$N.Sens[pos.new.infections.U,res$Counter]
      U.dels <- res$N.Dels[pos.new.infections.U,res$Counter]
      res$N.Sens[pos.new.infections.U,res$Counter] <- 0
      res$N.Dels[pos.new.infections.U,res$Counter] <- 0
      res$N.Sens[pos.new.infections.U[new.strains.U],res$Counter] <-  1
      res$N.Dels[pos.new.infections.U[!new.strains.U],res$Counter] <- 1

      total.strains <- sum(res$N.Sens[,res$Counter]) + sum(res$N.Dels[,res$Counter])

      # identify any hrp2' only individuals
      rdt.det.new.infections <- rep(1,num.new.infections)

      # probability that hrp2' only individual will still be treated, 1 - chance of not being hrp3, microscopied or nonadherence
      rdt.det.new.infections[which(res$N.Sens[pos.new.infections,res$Counter] == 0)] <- 1 - ((1-rdt.det[d])*(1-rdt.nonadherence[d])*(1-microscopy.use[d]))

      # can now add in previously U strains
      res$N.Sens[pos.new.infections.U,res$Counter] <- res$N.Sens[pos.new.infections.U,res$Counter] + U.sens
      res$N.Dels[pos.new.infections.U,res$Counter] <- res$N.Dels[pos.new.infections.U,res$Counter] + U.dels

      # infection outcome

      # N -> D
      p.D <- phi[pos.new.infections] * (1 - (rdt.det.new.infections * ft[d]))
      # N -> T
      p.T <- phi[pos.new.infections] * rdt.det.new.infections * ft[d]
      # N -> A
      p.A <- 1 - phi[pos.new.infections]

      ## Need to find those who are to be infected again who are D as they should not then go to being
      ## asymptomatic trough the additonal infection. Going to T however seems plausible.
      pos.in.pos.new.infections.D <- which(res$Status[pos.new.infections,res$Counter] == 2)
      p.A[pos.in.pos.new.infections.D] <- 0

      # create infection outcome probability vector
      p.tot <- rbind(p.D,p.T,p.A)
      p.tot.col.cumsum <- apply(p.tot, 2, cumsum)
      normalised.p.tot.sum <- apply(p.tot.col.cumsum,2,function(x){return(x/x[3])})

      ## sample from cumulative distribution
      res$Status[pos.new.infections,res$Counter] <- c(2,5,3)[colSums(t(matrix(rep(runif(num.new.infections,0,1),3),ncol=3)) >(normalised.p.tot.sum))+1]



      if(sum(is.na(res$Status[,res$Counter]))>0){
        # catach = 1
        # fev <- catach * 5
        # browser()
        # im1 <- which(res$Buffer==i-1)
        stop("NA infection states after new infections on day ", i, call. = FALSE)
      }

      #####################################################################
      ## Record Prevalence / Incidence / Sensitive strain related values ##
      #####################################################################

      ## find buffer position
      im1 <- which(res$Buffer==i-1)

      ### Prevalence ########################################################################

      abs.prev <- sum(res$Status[,res$Counter] %in% c(2,3,4,5))
      res$Prev.All[res$Counter] <- abs.prev / N

      ## find location of under fives  and assign under five prevalence
      pos.05 <- which(res$Age<(365*5))
      abs.prev.05 <- sum(res$Status[pos.05,res$Counter] %in% c(2,3,4,5))
      res$Prev.05[res$Counter] <- abs.prev.05 / (length(pos.05))

      ### Incidence ########################################################################

      ## Incidence measurements, thus require locations of individuas who could be infected, i.e. S, D, A, U
      previous.y.pos <- pos.new.infections[res$Status[pos.new.infections,im1] %in% c(1,3,4)]
      incident_pos <- previous.y.pos[which(res$Status[previous.y.pos,res$Counter] %in% c(2,5))]
      
      ## Total New Infections
      res$Incidence[res$Counter] <- length(incident_pos) / N

      ## Total under 5s infection
      kids.y.pos <- previous.y.pos[res$Age[previous.y.pos] < (5*365)]
      n.kids <- length(pos.05)
      incident_kid_pos <- kids.y.pos[which(res$Status[kids.y.pos,res$Counter] %in% c(2,5))]
      
      res$Incidence.05[res$Counter] <- length(incident_kid_pos)/n.kids

      ### Severe cases and deaths ##############################################################

      ## expected values over all new infections; untreated infections (incl. hrp2' only missed by the RDT) die more
      p.treated <- rdt.det.new.infections * ft[d]
      deaths.V <- theta.V * (sev.treated.rr*p.treated + (1 - p.treated)) * sev.death.scaler
      kids.new.infections <- res$Age[pos.new.infections] < (5*365)

      res$Severe[res$Counter] <- sum(theta.V) / N
      res$Severe.05[res$Counter] <- sum(theta.V[kids.new.infections]) / n.kids
      res$Deaths[res$Counter] <- sum(deaths.V) / N
      res$Deaths.05[res$Counter] <- sum(deaths.V[kids.new.infections]) / n.kids

      ### Strain Values ########################################################################

      ## Total strains in under 5s
      total.strains.05 <- sum(res$N.Sens[pos.05,res$Counter]) + sum(res$N.Dels[pos.05,res$Counter])
      res$N.Sens.05[res$Counter] <- sum(res$N.Sens[pos.05,res$Counter]) / total.strains.05
      res$N.Dels.05[res$Counter] <- sum(res$N.Dels[pos.05,res$Counter]) / total.strains.05


      ## Monoinfection Prevalence ##
      pos.no.sens <- which(res$N.Sens[,res$Counter] == 0)
      res$Prev.Mono.D[res$Counter] <- sum((res$N.Dels[pos.no.sens,res$Counter] > 0)) / abs.prev
      pos.no.dels <- which(res$N.Dels[,res$Counter] == 0)
      res$Prev.Mono.S[res$Counter] <- sum((res$N.Sens[pos.no.dels,res$Counter] > 0)) / abs.prev

      ## Monoinfection Under 5s Prevalence ##
      pos.no.sens.05 <- pos.05[(res$N.Sens[pos.05,res$Counter] == 0)]
      res$Prev.Mono.D.05[res$Counter] <- sum((res$N.Dels[pos.no.sens.05,res$Counter] > 0))/abs.prev.05
      pos.no.dels.05 <- pos.05[(res$N.Dels[pos.05,res$Counter] == 0)]
      res$Prev.Mono.S.05[res$Counter] <- sum((res$N.Sens[pos.no.dels.05,res$Counter] > 0))/abs.prev.05

      ## Monoinfection Incidence ##
      n.Clin.Mono.D <- sum((res$N.Dels[intersect(pos.no.sens,incident_pos),res$Counter] > 0))
      res$Clin.Mono.D[res$Counter] <- n.Clin.Mono.D/(N)
      res$Clin.Mono.S[res$Counter] <- sum((res$N.Sens[intersect(pos.no.dels,incident_pos),res$Counter] > 0))/(N)

      ## Monoinfection Incidence Under 5s ##
      res$Clin.Mono.D.05[res$Counter] <- sum((res$N.Dels[intersect(pos.no.sens.05,incident_kid_pos),res$Counter] > 0))/n.kids
      res$Clin.Mono.S.05[res$Counter] <- sum((res$N.Sens[intersect(pos.no.dels.05,incident_kid_pos),res$Counter] > 0))/n.kids

      #####################################################################

    }

    # today's clinical cases and those carrying only deleted strains, into the switch's rolling 365 day window
    res$Clin.Window[,(i %% 365) + 1] <- if(no.infections) c(0,0) else c(length(incident_pos), n.Clin.Mono.D)

    ################################
    ## Non infection changes ##
    ################################

    # T -> P, i.e. 5 -> 6

    Tr.pos <- intersect(which(res$Status[,res$Counter] %in% 5),pos.no.infections)
    Tr.changes <- Tr.pos[rbinom(n = length(Tr.pos),1, prob = 1-exp(-r.T)) > 0]

    # update locations of prophylaxis
    res$Status[Tr.changes,res$Counter] <- 6
    res$N.Dels[Tr.changes,res$Counter] <- 0
    res$N.Sens[Tr.changes,res$Counter] <- 0

    # P -> S, i.e. 6 -> 1

    P.pos <- intersect(which(res$Status[,res$Counter] %in% 6),pos.no.infections)
    P.changes <- P.pos[rbinom(n = length(P.pos),1, prob = 1-exp(-r.P)) > 0]
    res$Status[P.changes,res$Counter] <- 1

    # D -> A, i.e. 2 -> 3

    D.pos <- intersect(which(res$Status[,res$Counter] %in% 2),pos.no.infections)
    D.changes <- D.pos[rbinom(n = length(D.pos),1, prob = 1-exp(-r.D)) > 0]
    res$Status[D.changes,res$Counter] <- 3

    # A -> U, i.e. 3 -> 4

    A.pos <- intersect(which(res$Status[,res$Counter] %in% 3),pos.no.infections)
    A.changes <- A.pos[rbinom(n = length(A.pos),1, prob = 1-exp(-r.A)) > 0]
    res$Status[A.changes,res$Counter] <- 4

    # U -> S, i.e. 4 -> 1

    U.pos <- intersect(which(res$Status[,res$Counter] %in% 4),pos.no.infections)
    U.changes <- U.pos[rbinom(n = length(U.pos),1, prob = 1-exp(-r.U)) > 0]

    # update locations of susceptibles

    res$Status[U.changes,res$Counter] <- 1
    res$N.Dels[U.changes,res$Counter] <- 0
    res$N.Sens[U.changes,res$Counter] <- 0

    ################################
    ## Non compartmental changes ##
    ################################

    ################################
    ## NMF changes ##
    ################################

    if(include.nmf==TRUE){

      # the top band is open ended so the oldest still get fevers
      band_ages <- cut(res$Age,c(head(fever.age.breaks,-1)*365,Inf))
      nmf.pos <- which(sapply(band_ages,function(x){return(rbinom(1,1,1-exp(-annual.nmf.per.age.bracket[x])))})==1)

      if(length(nmf.pos)>0){

        # first find those in S as the only chance that they will be treated upon seeking it for the nmf is due to nonadherence and we move them to prophylaxis
        # as they don't have any strains and should thus not be in treated
        S.pos.nmf <- nmf.pos[(res$Status[nmf.pos,res$Counter] %in% c(1))]
        S.treated.pos.nmf <- S.pos.nmf[which(rbinom(length(S.pos.nmf),size = 1,rdt.nonadherence[d]*ft[d])==1)]
        res$Status[S.treated.pos.nmf,res$Counter] <- 6

        # next find those in U as the only chance that they will be treated upon seeking it for the nmf is due to nonadherence and we move them to treated
        U.pos.nmf <- nmf.pos[(res$Status[nmf.pos,res$Counter] %in% c(4))]
        U.treated.pos.nmf <- U.pos.nmf[which(rbinom(length(U.pos.nmf),size = 1,rdt.nonadherence[d]*ft[d])==1)]
        res$Status[U.treated.pos.nmf,res$Counter] <- 5

        # next find those in D or A as they will move to treated if they seek treatment, unless they are hrp2 etc
        D.or.A.pos.nmf <- nmf.pos[(res$Status[nmf.pos,res$Counter] %in% c(2,3))]

        # identify any hrp2' only individuals
        rdt.det.D.or.A.nmf <- rep(1,length(D.or.A.pos.nmf))
        
        # probability that hrp2' only individual will still be treated, 1 - chance of not being hrp3, microscopied or nonadherence
        rdt.det.D.or.A.nmf[which(res$N.Sens[D.or.A.pos.nmf,res$Counter] == 0)] <- (1 - ((1-rdt.det[d])*(1-rdt.nonadherence[d])*(1-microscopy.use[d])))

        # ft applies here unless nmf.ft.DA is FALSE, when every fever in D or A is tested whatever ft (as before 0.2.2)
        ft.nmf.D.or.A <- if(nmf.ft.DA){ft[d]} else {1}
        D.or.A.treated.pos.nmf <- D.or.A.pos.nmf[which(rbinom(length(D.or.A.pos.nmf),size = 1,ft.nmf.D.or.A*rdt.det.D.or.A.nmf)==1)]
        res$Status[D.or.A.treated.pos.nmf,res$Counter] <- 5

      }

    }

    ## loss of individual strains
    #########################

    # only infected individuals with more than one strain can lose one, so they always keep at least one
    Strain_pos <- which(res$Status[,res$Counter] %in% c(2,3,4,5) & (res$N.Dels[,res$Counter] + res$N.Sens[,res$Counter]) > 1)

    # calculate individual probabilities of losing a strain for those with strains
    probs <- 1-(exp(-time.step *(res$N.Dels[Strain_pos,res$Counter] + res$N.Sens[Strain_pos,res$Counter]) / (d.A+d.U)))
    # Identify individuals who have been selected for strain loss
    queue_drop_pos <- Strain_pos[which(rbinom(length(probs),1,probs)==1)]
    # calculate ratio of selective strains to deletion strains for those selected
    p <- res$N.Sens[queue_drop_pos,res$Counter] / (res$N.Sens[queue_drop_pos,res$Counter]+res$N.Dels[queue_drop_pos,res$Counter])
    # Use ratios to sample strains to be lost
    sens.drop.pos <- which(rbinom(length(p),1,p)==1)
    # Apply loss of selected strain type
    res$N.Sens[queue_drop_pos[sens.drop.pos],res$Counter] <- res$N.Sens[queue_drop_pos[sens.drop.pos],res$Counter] - 1
    if(length(sens.drop.pos)==0){
      res$N.Dels[queue_drop_pos,res$Counter] <- res$N.Dels[queue_drop_pos,res$Counter] - 1
    } else {
      res$N.Dels[queue_drop_pos[-sens.drop.pos],res$Counter] <- res$N.Dels[queue_drop_pos[-sens.drop.pos],res$Counter] - 1
    }


    ## death/age update
    #########################

    # first update everyone's age
    res$Age <- res$Age + time.step

    # identify those who die
    death.pos <- unique(c(which(res$Age>max.age*365),which(rbinom(n=N,size=1,prob=1-exp(-r.Death))==1)))

    # update those individuals to appear as susceptible newborns and assign immunities
    res$Status[death.pos,res$Counter] <- 1 # susceptible status
    res$N.Sens[death.pos,res$Counter] <- 0 # no strains
    res$N.Dels[death.pos,res$Counter] <- 0
    # maternal immunities from the "mums" before any who die are reset
    mum.pos <- res$Age %in% seq(from=20*365, to=21*365, by=0.5) # "mums"
    res$I.CM[death.pos] <- P.M * mean(res$I.CA[mum.pos]) # maternal immunity
    res$I.VM[death.pos] <- P.VM * mean(res$I.VA[mum.pos]) # maternal severe immunity
    res$I.D[death.pos] <- 0 # no blood stage immunity
    res$I.CA[death.pos] <- 0 # no acquired immunity
    res$I.VA[death.pos] <- 0 # no acquired severe immunity
    res$I.B[death.pos] <- 0 # no preerythrocytic immunity
    # assume time to be current time and no boosting period is assumed within maternal immunity
    res$Last_Infection_Time.CA[death.pos] <- t - runif(n = length(death.pos),min = 0,max = 1)
    res$Last_Infection_Time.D[death.pos] <- t - runif(n = length(death.pos),min = 0,max = 1)
    res$Last_Infection_Time.VA[death.pos] <- res$Last_Infection_Time.CA[death.pos] # no new random draws
    res$Last_Bite_Time[death.pos] <- t - runif(n = length(death.pos),min = 0,max = 1)
    res$Age[death.pos] <- 0
    res$Zeta[death.pos] <- rlnorm(n = length(death.pos),meanlog = -zeta.sd/2, sdlog = sqrt(zeta.sd))
    zeta[death.pos] <- res$Zeta[death.pos]


    #######################################
    ## END DEMOGRAPHIC/GENETIC CHANGES ##
    #######################################

    # store series

    if(is.element(t,res$S.Times)) {

      ## use mean over last week for storage to help with capturing low incidence settings
      last.7 <- match((i-(storage_capture-1)) : i,res$Buffer)
      # which series column are the results going into
      pos <- match(t,res$S.Times)
      #browser()
      ### immunity storage ###

      res$S.I.B[pos] <- mean(res$I.B)
      res$S.I.CA[pos] <- mean(res$I.CA)
      res$S.I.CM[pos] <- mean(res$I.CM)
      res$S.I.D[pos] <- mean(res$I.D)

      ### status and EIR storage ###
      res$S.Status[,pos] <- table(factor(res$Status[,last.7],levels=1:6)) / (storage_capture*N)
      res$S.dEIR[pos] <- mean(res$dEIR[last.7])
      res$S.dEIR.Expected[pos] <- mean(res$dEIR.Expected[last.7])

      ### Prevalence / Incidence Storage ###
      res$S.Prev.All[pos] <- mean(res$Prev.All[last.7])
      res$S.Prev.05[pos] <- mean(res$Prev.05[last.7])
      res$S.Incidence[pos] <- mean(res$Incidence[last.7])
      res$S.Incidence.05[pos] <- mean(res$Incidence.05[last.7])
      res$S.Severe[pos] <- mean(res$Severe[last.7])
      res$S.Severe.05[pos] <- mean(res$Severe.05[last.7])
      res$S.Deaths[pos] <- mean(res$Deaths[last.7])
      res$S.Deaths.05[pos] <- mean(res$Deaths.05[last.7])

      ### Strain Storage ###
      total.last.7.strains <- sum(res$N.Sens[,last.7]) + sum(res$N.Dels[,last.7])
      res$S.N.Sens[pos] <- sum(res$N.Sens[,last.7]) / total.last.7.strains
      res$S.N.Dels[pos] <- sum(res$N.Dels[,last.7]) / total.last.7.strains
      res$S.N.Sens.05[pos] <- mean(res$N.Sens.05[last.7])
      res$S.N.Dels.05[pos] <- mean(res$N.Dels.05[last.7])

      res$S.Prev.Mono.D[pos] <- mean(res$Prev.Mono.D[last.7])
      res$S.Prev.Mono.S[pos] <- mean(res$Prev.Mono.S[last.7])
      res$S.Prev.Mono.D.05[pos] <- mean(res$Prev.Mono.D.05[last.7])
      res$S.Prev.Mono.S.05[pos] <- mean(res$Prev.Mono.S.05[last.7])
      res$S.Clin.Mono.D[pos] <- mean(res$Clin.Mono.D[last.7])
      res$S.Clin.Mono.S[pos] <- mean(res$Clin.Mono.S[last.7])
      res$S.Clin.Mono.D.05[pos] <- mean(res$Clin.Mono.D.05[last.7])
      res$S.Clin.Mono.S.05[pos] <- mean(res$Clin.Mono.S.05[last.7])
      
      # Microscopy 2-10
      pos.2.10 <- which(res$Age<(365*10) & res$Age>(365*2))
      total.2.10.over.time <- length(pos.2.10) * storage_capture
      pos.2.10_D.T <- arrayInd(which(res$Status[pos.2.10,last.7,drop=FALSE] %in% c(2,5)), dim(res$Status[pos.2.10,,drop=FALSE]))
      pos.2.10_A <- which(res$Status[pos.2.10,last.7,drop=FALSE] == 3, arr.ind = TRUE)
      pos.2.10_U <- which(res$Status[pos.2.10,last.7,drop=FALSE] == 4, arr.ind = TRUE)
      
      # total PCR detectable in D and T, i.e. all
      tot.PCR.inf.2.10.D.T <- nrow(pos.2.10_D.T)
      
      # detectability of As for microscopy
      f.D.A <- 1 - ((1 - f.D0) / (1 + ((res$Age[pos.2.10][pos.2.10_A[,1]] / a.D)^g.D)))
      q.A <- d.1 + ( (1 - d.1) / (1 + f.D.A*((res$I.D[pos.2.10][pos.2.10_A[,1]] / I.D0)^k.D)))
      
      # all A capture by PCR
      tot.PCR.inf.2.10.A <- nrow(pos.2.10_A)
      #tot.PCR.inf.2.10.A <- sum(q.A^0.757)
      
      # detectability of Us for PCR 2 - 10 (subpatent so not detected by microscopy)
      f.D.U <- 1 - ((1 - f.D0) / (1 + ((res$Age[pos.2.10][pos.2.10_U[,1]] / a.D)^g.D)))
      q.U <- d.1 + ( (1 - d.1) / (1 + f.D.U*((res$I.D[pos.2.10][pos.2.10_U[,1]] / I.D0)^k.D)))
      tot.PCR.inf.2.10.U <- sum(q.U^0.186)
      
      # Add all together to get PCR and micro 2-10
      tot.PCR.inf.2.10 <- (round(tot.PCR.inf.2.10.D.T+tot.PCR.inf.2.10.A+tot.PCR.inf.2.10.U)) / total.2.10.over.time
      tot.microscopy.inf.2.10 <- (round(tot.PCR.inf.2.10.D.T+sum(q.A))) / total.2.10.over.time
      res$S.PCR.210[pos] <- tot.PCR.inf.2.10
      res$S.Micro.210[pos] <- tot.microscopy.inf.2.10
      
      # PCR All age
      pos.allage_U <- which(res$Status[,last.7,drop=FALSE] == 4, arr.ind = TRUE)
      
      # detectability of Us for PCR all age
      f.D.U <- 1 - ((1 - f.D0) / (1 + ((res$Age[pos.allage_U[,1]] / a.D)^g.D)))
      q.U <- d.1 + ( (1 - d.1) / (1 + f.D.U*((res$I.D[pos.allage_U[,1]] / I.D0)^k.D)))
      tot.PCR.inf.allage.U <- sum(q.U^0.186)
      
      # Add all together here as we can ust use states for non U
      tot.PCR.inf.allage <- (round(sum(res$Status[,last.7] %in% c(2,3,5))+tot.PCR.inf.allage.U)) / (storage_capture * N)
      
      res$S.PCR.All[pos] <- tot.PCR.inf.allage

      # microscopy.use in force today, which the switch may have changed
      res$S.Microscopy.Use[pos] <- microscopy.use[d]

    }

    ## buffering
    res$Counter <- res$Counter + 1
    if (res$Counter > res.cols) res$Counter <- 1
    res$Buffer[res$Counter] <- i + 1



    # update results
    res <- update(res,i + 1)

  }

  ## print times
 # browser()
  print(paste(N,"individuals analysed, over a period of ",max.time, " days at ",time.step,
              " day intervals within ", ((proc.time() - ptm)[3]),"secs"))

  # res$Status <- matrix(as.integer(res$Status),nrow = N)
  # res$N.Sens <- matrix(as.integer(res$N.Sens),nrow = N)
  # res$N.Dels <- matrix(as.integer(res$N.Dels),nrow = N)

  # if we are not goign to keep the full results and just return storage series values
  srs_dat <- function(res){
    
    s_names <- grep("^S[[:punct:]]",names(res))
    dat <- as.data.frame.list(res[s_names[-2]],stringsAsFactors = FALSE)
    
    dat$Percentange_Clin_Mono <- dat$S.Clin.Mono.D / dat$S.Incidence
    dat$Percentange_Clin_Mono05 <- dat$S.Clin.Mono.D.05 / dat$S.Incidence.05
    dat$Percentange_Clin_Mono[is.na(dat$Percentange_Clin_Mono)] <- 0
    dat$Percentange_Clin_Mono05[is.na(dat$Percentange_Clin_Mono05)] <- 0
    dat$Percentange_Clin_Mono_S <- dat$S.Clin.Mono.S / dat$S.Incidence
    dat$Percentange_Clin_Mono_S05 <- dat$S.Clin.Mono.S.05 / dat$S.Incidence.05
    dat$Percentange_Clin_Mono_S[is.na(dat$Percentange_Clin_Mono_S)] <- 0
    dat$Percentange_Clin_Mono_S05[is.na(dat$Percentange_Clin_Mono_S05)] <- 0
    dat$Switch.Trigger.Time <- res$Switch.Trigger.Time
    dat$Switch.Time <- res$Switch.Time
    
    dat
  }
  
  if(just_storage_results){
    res <- srs_dat(res)
  }

  return(res)
}
