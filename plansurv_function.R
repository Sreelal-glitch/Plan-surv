#######################################################
# plansurvct.func: Sample Size Survival Clinical Trials
#######################################################
# + Input :
# 	- Survhyp: c(thyp,times,Se,Sc) 
#	- pe: Proportion patient Bras Exp?rimental
#	- alfa: Risque 1i?re esp?ce
#	- beta: Risque 2i?me esp?ce (Puissance=1-beta)
#	- design: Type d'Etude: c(1,sided) sup?riorit? [sided=1 Unilati?ral, sided=2 Bilat?ral], c(2) non inf?riorit?
#	- look : Number of planned Look [Only final Analaysis: c(1), If more than Final analyse c(nblook,timing)
#	- duraccrual: Dur?e Recrutement
#	- durstudy; Dur?e de l'?tude
#	- followup: Suivi Fix? ou pas Si Oui dur?e c(0) No fixed follow-up, c(1,durfullowup) Suivi fixe de dur?e durollowup
#       - dropout: Drop out No dropu out c(0), drop out c(1,gammae,gammac)
#######################################################
# + Output :
#	- E: Nb of Event
#	- h: Hazard Ration
#
# + Graphique :
#	- Survenue des Ev?nements Sous H0 et Sous H1
#######################################################
plansurvct.func <- function(design,Survhyp,pe,alfa,beta,duraccrual,durstudy,look,fup,dropout)
{
  
  #######################################################
  # datacheck.func: Contr?le de Coh?rence des param?tres
  #######################################################
  # + Input :
  #       - Survhyp: Hypoth?se sur la survie
  #	- pe: Proportion patient Bras Exp?rimental
  #	- alfa: Risque 1i?re esp?ce
  #	- beta: Risque 2i?me esp?ce (Puissance=1-beta)
  #	- design: Type d'Etude: c(1,sided) sup?riorit? [sided=1 Unilati?ral, sided=2 Bilat?ral], c(2) non inf?riorit?
  #	- duraccrual: Dur?e Recrutement
  #	- durstudy; Dur?e de l'?tude
  #	- followup: Suivi Fix? ou pas Si Oui dur?e c(0) No fixed follow-up, c(1,durfullowup) Suivi fixe de dur?e durollowup
  #	- dropout: 
  #######################################################
  datacheck.func <- function(design,Survhyp,pe,alfa,beta,duraccrual,durstudy,look,followup,dropout)
  {
    
    # V?rification des param?tres d'entr?e
    ## Design
    ### Non Inf?riorit? Sup?riorit?
    if (design[1]!=1 & design[1]!=2  & design[1]!=3)
    {stop("Design: c(1,sided) superiority, c(2) non inferiority, c(3) Equivalence ")}
    
    if (design[1]!=2 & design[1]!=3 & length(design)==1)
    {stop("Design: c(1,sided) superiority [sided=1 one-sided / sided=2 two-sided], c(2) non inferiority, c(3) equivalence")}
    
    if (design[1]!=1 & length(design)!=1)
    {stop("Design: c(1,sided) superiority [sided=1 one-sided / sided=2 two-sided], c(2) non inferiority, c(3) equivalence")}
    
    if (design[1]==1 & sum(design[2]==c(1,2))==0)
    {stop("Design: Superiority c(1,sided) with [sided=1 one-sided / sided=2 two-sided]")}
    
    ## Survhyp:
    ### Sup?riorit? Longueur 4
    if (design[1]==1 & length(Survhyp)!=4)
    {stop("Superiority Trial: Survival Hypothesis need to a vector of length 3: c(thyp,times,Se,Sc)")}
    
    ### Non Inf?riorit? Longueur 5
    if (design[1]==2 & length(Survhyp)!=5)
    {stop("Non Inferiority Trial: Survival Hypothesis need to a vector of length 3: c(thyp,times,Se,Sc,SeA)")}
    
    ### Equivalence: Longeur 3
    if (design[1]==3) {Survhyp <- c(2,Survhyp)}
    if (design[1]==3 & length(Survhyp)!=4)
    {stop("Equivalence Trial: Survival Hypothesis need to a vector of length 3: c(times,delta,Sc)")}
    
    ## Type d'Hypoth?se
    if (Survhyp[1]!=1 & Survhyp[1]!=2)
    {stop("Type of Survival Hypothesis (thyp): Survhyp=c(thyp,...) need to be: 1=Survival Rate, 2=Hazard Ratio")}
    
    times <- Survhyp[2]
    Sc <- Survhyp[4]
    if (Survhyp[1]==1)
    {
      Se <- Survhyp[3]
      if (design[1]!=1)
      {SeA <-  Survhyp[5]}
    }
    if (Survhyp[1]==2)
    {
      times <- Survhyp[2]
      if (design[1]==1) {Se <- exp(Survhyp[3]*log(Sc))}
      if (design[1]==3) {Se <- exp(exp(-Survhyp[3])*log(Sc))}
      if (design[1]==2)
      {SeA <- exp(Survhyp[5]*log(Sc))}
    }
    if (design[1]==1)
    {Survhyp.temp <- c(Survhyp[1],times,Se,Sc)}
    if (design[1]==2)
    {Survhyp.temp <- c(Survhyp[1],times,Se,Sc,SeA)}
    if (design[1]==3)
    {Survhyp.temp <- c(times,Se,Sc)}
    
    
    
    ## Hypoth?se Bras Controle [Compris entre 0 et 1]
    if (Sc<=0 | Sc>=1)
    {stop("Survival probability (Sc) must be number between 0 and 1")}
    
    ## Hypoth?se Bras Exp?rimental [Compris entre 0 et 1]
    if (Se<=0 | Se>=1)
    {stop("Survival probability (Se) must be number between 0 and 1")}
    
    ## Si non Inf?riorit? Experimental (SeA) [Compris entre 0 et 1]
    if (design[1]==2)
    {
      if (SeA<=0 | SeA>=1)
      {stop("Survival probability (SeA) must be number between 0 and 1")}
    }
    
    
    ## Temps ? l'Estimation Positif
    if (times<=0)
    {stop("Times of Estimation (times) need to be positive")}
    
    
    ## Essai de Sup?riorit? Mais Se<=Sc
    if (design[1]==1  & Se<=Sc)
    {stop("Superiority Trial: Surv. Experimental arm (Se) need to be > Surv. Control Arm (Sc)")}
    
    if (design[1]==2)
    {
      h.alt <- round(log(SeA)/log(Sc),2)
      h.null <- round(log(Se)/log(Sc),2)
      temp <- paste("(HRnull=",h.null,", HR Alt=",h.alt,")",sep="")
      if (h.null>1 & h.alt>=h.null)
      {
        stop(paste("Non-Inferiority Trial: if HR (Null)>1 then HR (Alt.)<HR (Null)",temp,sep=""))
      }
      
      if (h.null<1 & h.alt<=h.null)
      {
        stop(paste("Non-Inferiority Trial: if HR (Null)<1 then HR (Alt.)>HR (Null)",temp,sep=""))
      }
    }
    
    ## Proportion patient Inclu dans le Bras Exp?rimental
    if (pe<=0 | pe>=1)
    {stop("Proportion of patients included in the Experimental arm (pe) must be number between 0 and 1")}		
    
    ## Alfa
    ## Non Inf?riorit?
    if (length(alfa)!=1 & design[1]==2)
    {stop("Non inferiority Trial: Error of type I (alfa) must be number between 0 and 1")}
    
    ## Equivalence
    if (length(alfa)!=1 & design[1]==3)
    {stop("Equivalence Trial: Error of type I (alfa) must be number between 0 and 1")}
    
    ## Sup?riorit? One Sided
    if (length(alfa)!=1 & design[1]==1 & design[2]==1)
    {stop("Superiority Trial One-sided: Error of type I (alfa) must be number between 0 and 1")}
    
    ## Alfa contenu dans l'intervalle [0;1]
    if (sum(alfa<=0)!=0 | sum(alfa>=1)!=0)
    {stop("Error of type I (alfa) must be number between 0 and 1")}
    
    ## Alfa contenu dans l'intervalle [0;1]
    if (sum(sum(alfa)<=0)!=0 | sum(sum(alfa)>=1)!=0)
    {stop("Error of type I (alfa) must be number between 0 and 1")}
    
    
    ## Alfa contenu dans l'intervalle [0;1]
    if (length(alfa)!=2 & design[1]==1 & design[2]==2)
    {stop("Superiority Trial Two-sided: Error of type I alfa=c(alfa.low, alfa.upp) alfa.low and alfa.up must be number between 0 and 1")}
    
    
    ## Alfa contenu dans l'intervalle [0;1]
    if (alfa[1]!=alfa[2] & design[1]==1 & design[2]==2 & look[1]==1)
    {stop("Superiority Trial Two-sided without interim analysis: Error of type I alfa=c(alfa.low, alfa.upp) alfa.low need to be equal to alfa.up")}
    
    ## Beta
    if (beta<=0 | beta>=1)
    {stop("Error of type II (beta) must be number between 0 and 1")}
    
    ## Nb of planned Look
    if (look[1]!=1 & design[1]==3)
    {stop("Number of Planned Look : For equivalence trial, no interim analysis will be planned only a Final Analysis c(1)")}
    
    ### Si nombre d'analyse <=0
    if (look[1]<=0 & design[1]!=3)
    {stop("Number of Planned Analysis : Final Analysis c(1), Interim Analysis c(Nb Analysis,bound,timing) with Nb Analysis>0")}
    
    
    ## Longueur du Vecteur
    if (length(look)!=look[1]+2 & design[1]!=3 & look[1]!=1)
    {stop("Interim Analysis: look vector of length Nb Analysis +2 c(Nb Analysis,bound,timing)")}
    
    ## Si Sup?riorit? Two-Sided
    if (design[1]==1 & design[2]==2 & look[1]!=1 & sum(look[3]==c(1,2,3,4))!=1 & alfa[1]==alfa[2])
    {stop("Boundaries Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.low,bound.up) with bound.low and bound.up (1=Lan deMets OF/ 2= Lan deMets Pocock / 3=OF / 4=Pocock)")}
    
    if (design[1]==1 & design[2]==2 & look[1]!=1 & sum(look[3]==c(1,2))!=1 & alfa[1]!=alfa[2])
    {stop("Asymmetric Boundaries Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.low,bound.up) with bound.low and bound.up (1=Lan deMets OF/ 2= Lan deMets Pocock)")}
    
    ## Si Sup?riorit? Two-Sided
    if (design[1]==1 & design[2]==2 & look[1]!=1 & sum(look[2]==c(1,2,3,4))!=1 & alfa[1]==alfa[2])
    {stop("Boundaries Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.low,bound.up) with bound.low and bound.up (1=Lan deMets OF/ 2= Lan deMets Pocock / 3=OF / 4=Pocock)")}
    
    if (design[1]==1 & design[2]==2 & look[1]!=1 & sum(look[2]==c(1,2))!=1 & alfa[1]!=alfa[2])
    {stop("Asymmetric Boundaries Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.low,bound.up) with bound.low and bound.up (1=Lan deMets OF/ 2= Lan deMets Pocock)")}
    
    
    ## Si Sup?riorit? One Sided
    ### Borne Efficacit?
    if (design[1]==1 & design[2]==1 & look[1]!=1 & sum(look[2]==c(1,2,3,4))!=1 & look[3]==0)
    {stop("Efficacy Boundary Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.eff,bound.fut) with bound.eff (1=Lan deMets OF/ 2= Lan deMets Pocock / 3=OF / 4=Pocock)")}
    
    if (design[1]==1 & design[2]==1 & look[1]!=1 & sum(look[2]==c(1,2))!=1 & look[3]!=0)
    {stop("Efficacy Boundary Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.eff,bound.fut) with bound.eff (1=Lan deMets OF/ 2= Lan deMets Pocock)")}
    
    
    ### Borne Futilit?
    if (design[1]==1 & design[2]==1 & look[1]!=1 & sum(look[3]==c(0,1,2))!=1)
    {stop("Futility Boundary Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.eff,bound.fut) with bound.fut (0= No Futility / 1=Lan deMets OF/ 2= Lan deMets Pocock)")}
    
    ## Si Non Inf?riorit? One Sided
    ### Borne Efficacit?
    if (design[1]==2 & look[1]!=1 & sum(look[2]==c(1,2,3,4))!=1 & look[3]==0)
    {stop("Efficacy Boundary Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.eff,bound.fut) with bound.eff (1=Lan deMets OF/ 2= Lan deMets Pocock / 3=OF / 4=Pocock)")}
    
    if (design[1]==2 & look[1]!=1 & sum(look[2]==c(1,2))!=1 & look[3]!=0)
    {stop("Efficacy Boundary Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.eff,bound.fut) with bound.eff (1=Lan deMets OF/ 2= Lan deMets Pocock)")}
    
    ### Borne Futilit?
    if (design[1]==2 & look[1]!=1 & sum(look[3]==c(0,1,2))!=1)
    {stop("Futility Boundary Interim Analysis : Interim Analysis c(Nb Look,bound,timing,tinterim) with bound=c(bound.eff,bound.fut) with bound.fut (0= No Futility / 1=Lan deMets OF/ 2= Lan deMets Pocock)")}
    
    ## Si Nb Look>1 & length==1
    if (look[1]!=1 & sum(look[-c(1,2,3)]<=0)!=0)
    {stop("Timing of Interim Anbalysis : c(Nb Look,bound,timing) with 0<timing[1]<=..<=timing[nblook-1]<1")}
    
    ## Si Nb Look>1 & length==1
    if (look[1]!=1 & sum(look[-c(1,2,3)]>=1)!=0)
    {stop("Timing of Interim Anbalysis : c(Nb Look,bound,timing) with 0<timing[1]<=..<=timing[nblook-1]<1")}
    
    
    ## Follow-up
    ### Follow-up[1]==0 | 1
    if (sum(followup[1]==c(0,1))==0)
    {stop("Parameter followup: c(0) No Fixed Follow-up, c(1,durfup) Fixed follow with duration durfup (durfup>0)")}
    
    ### No Fixed Follow-up mais dur?e remplie
    if (followup[1]==0 & length(followup)!=1)
    {stop("Parameter followup: c(0) No Fixed Follow-up, c(1,durfup) Fixed follow with duration durfup (durfup>0)")}
    
    ### Fixed Follow-up sans dur?e
    if (followup[1]==1 & length(followup)!=2)
    {stop("Parameter followup: c(0) No Fixed Follow-up, c(1,durfup) Fixed follow with duration durfup (durfup>0)")}
    
    ### Fixed Follow-up Dur?e<=0
    if (followup[1]==1 & followup[2]<=0)
    {stop("Parameter followup: c(0) No Fixed Follow-up, c(1,durfup) Fixed follow with duration durfup (durfup>0)")}
    
    # Drop Out
    ## drop out[1]== 0 | 1
    if (sum(dropout[1]==c(0,1))==0)
    {stop("Parameter Drop Out: c(0) No Drop out, c(1,gammae,gammac) drop out with hazard rate")}
    
    ## Pas de Drop Out mais length>1
    if (dropout[1]==0 & length(dropout)!=1)
    {stop("Parameter Drop Out: c(0) No Drop out, c(1,gammae,gammac) drop out with hazard rate")}
    
    ## Drop Out mais length!=3
    if (dropout[1]==1 & length(dropout)!=3)
    {stop("Parameter Drop Out: c(0) No Drop out, c(1,gammae,gammac) drop out with hazard rate")}
    
    
    ## Drop Out mais Gamma<0
    if (dropout[1]==1 & sum(c(dropout[2]<0,dropout[3]<0))!=0)
    {stop("Parameter Drop Out: Hazard rate need to be positive")}
    
    # Dur?es
    ## Dur?e d'Etude >0
    if (durstudy<=0)
    {stop("Duration of the Study (durstudy) need to be strictly positive")}
    
    ## Dur?e Recrutement >0
    if (duraccrual<=0)
    {stop("Duration of the Accrual (duraccrual) need to be strictly positive")}
    
    # Dur?e de l'?tude > Dur?e Acrual
    if (duraccrual>durstudy)
    {stop("Duration of the Study (durstudy) need to be greater than duration of the accrual (duraccrual)")}
    
    # Dur?e de Accrual+Dur?e Fixe Follow-up>Dur?e Etude
    if (duraccrual+followup[2]-durstudy<0 & followup[1]==1)
    {stop("Duration of the accrual + Duration of the follow-up needs to pe greater or equal to duration of the study")}
    
    print("+ Parameters OK")
    
    # V?rification si les package sont telecharger
    if (require(digest)==F)
    {stop("Package 'digest' is required and must be installed. Write the following command: install.packages('digest')")}
    
    if (require(plyr)==F)
    {stop("Package 'plyr' is required and must be installed. Write the following command: install.packages('plyr')")}
    
    if (require(grid)==F)
    {stop("Package 'grid' is required and must be installed. Write the following command: install.packages('grid')")}
    
    if (require(proto)==F)
    {stop("Package 'proto' is required and must be installed. Write the following command: install.packages('proto')")}
    
    
    if (require(ggplot2)==F)
    {stop("Package 'ggplot2' is required and must be installed. Write the following command: install.packages('ggplot2')")}
    
    
    if (require(reshape)==F)
    {stop("Package 'reshape' is required and must be installed. Write the following command: install.packages('reshape')")}
    
    
    if (require(gsDesign)==F)
    {stop("Package 'gsDesign' is required and must be installed. Write the following command: install.packages('gsDesign')")}
    
    library(gsDesign)
    print("+ Packages OK")
  }
  
  
  #######################################################
  # nbevent.func: Nb d'Ev?nements ? Observer
  #######################################################
  # + Input :
  # 	- hyprsurv: Sup?riorit? c(Sc,Se), Non Inf?riorit? c(Sc,Se,SeA)
  #	- pe: Proportion patient Bras Exp?rimental
  #	- alfa: Risque 1i?re esp?ce
  #	- beta: Risque 2i?me esp?ce (Puissance=1-beta)
  #	- design: Type d'Etude: c(1,sided) sup?riorit? 
  #		[sided=1 Unilati?ral, sided=2 Bilat?ral], c(2) non inf?riorit?
  #######################################################
  # + Output :
  #	- E: Nombre d'?v?ments ? Observer
  #	- h: Hazard Ratio
  #######################################################
  # - R?f?rence:
  # 	- Chow, S. C., Shao, J., Wang, H. (2003). Sample Size Calculation in Clinical Research.
  #	  New York: Marcel Dekker.
  #
  # 	- Schoenfeld. Sample-size formula for the proportional-hazards regression model. Biometrics. 1983 39: 499-503.
  #######################################################
  nbevent.func <- function(hypsurv,pe,alfa,beta,design)
  {
    Sc <- hypsurv[1]
    Se <- hypsurv[2]
    if (design[1]==2)
    {SeA <- hypsurv[3]}
    
    
    # Type d'Essai / Test unilat?ral ou Bilat?ral
    if (design[1]==2)
    {sided <- 1}
    else 
    {sided <- design[2]}
    
    # Quantile Alfa et Beta	/ Hazar Ratio
    palfa <- qnorm(1-alfa/sided)
    pbeta <- qnorm(1-beta)
    h <- log(Se)/log(Sc)
    if(design[1]==2)
    {h.alt <- log(SeA)/log(Sc)}
    
    # Nombre d'Ev?nements
    ## Sup?riorit?
    if (design[1]==1)
    {
      part1 <- palfa+pbeta
      part2 <- log(h)*(pe*(1-pe))^(1/2)
      E <- (part1*1/part2)^2
    }
    
    ## Non Inf?riorit?
    else 
    {	
      part1 <- palfa+pbeta
      part2 <- pe*(1-pe)*(log(h)-log(h.alt))^2
      E <- part1^2/part2
    }
    if (design[1]==1)
    {return(list(E=E,h=h))}
    else 
    {return(list(E=E,h=h,h.alt=h.alt))}
  }
  
  
  
  
  #######################################################
  # probafix.func: Probabilit? d'?v?nement si suivi Fixe
  #######################################################
  # + Input :
  # 	- survie: Estimation Survie
  # 	- temps: D?lai de l'Estimation
  #	- duraccrual: Dur?e Recrutement
  #	- durfollow: Dur?e du suivi
  #	- delai: D?lai ou on souhaite l'estimation proba
  #######################################################
  # + Output :
  #	- probafix: Probabilit? d'?v?nement au temps d?lai
  #	- h: Hazard Ratio
  #######################################################
  probafix.func <- function(survie,temps,duraccrual,durfollow,delai,gamma)
  {
    lambda <- -log(survie)/temps
    delaistar <- delai-durfollow
    
    # Case 1: D?lai <=Dur?e Recrutement
    cond1 <- 0<=delai
    cond2 <- delai<=duraccrual
    cond3 <- delaistar<0
    cond <- cond1+cond2+cond3
    if (cond==3)
    {
      #	print("Case 1")
      part <- delai-1/(lambda+gamma)+exp(-(lambda+gamma)*delai)/(lambda+gamma)
      probafix <- part/delai
    }
    
    # Case 2: D?lai <= Dur?e du Recrutement Delai>=Dur?e du suivi & Delai <= Dur? Recrutement
    cond1 <- 0<=delai
    cond2 <- delai<=duraccrual
    cond3 <- 0<=delaistar
    cond4 <- delaistar<= (duraccrual-durfollow)
    cond <- cond1+cond2+cond3+cond4
    if (cond==4)
    {
      #	print("Case 2")
      part1 <- delai-1/(lambda+gamma)
      part2 <- delai-durfollow-1/(lambda+gamma)
      probafix <- exp(-(lambda+gamma)*durfollow)*part2
      probafix <- part1-probafix
      probafix <- probafix/delai
    }
    
    # Case 3: 
    cond1 <- duraccrual<delai
    cond2 <- delai<=(duraccrual+durfollow)
    cond3 <- delaistar<0
    cond <- cond1+cond2+cond3
    if (cond==3)
    {
      #	print("Case 3")
      part <- exp((lambda+gamma)*duraccrual)-1
      part <- exp(-(lambda+gamma)*delai)/(lambda+gamma)*part
      probafix <- duraccrual-part
      probafix <- probafix/duraccrual
    }
    
    # Case 4:
    cond1 <- duraccrual<delai
    cond2 <- delai<=(duraccrual+durfollow)
    cond3 <- 0<=delaistar
    cond4 <- delaistar<=duraccrual
    cond <- cond1+cond2+cond3+cond4
    if (cond==4) 
    {
      #	print("Case 4")
      part1 <- duraccrual-(delai-durfollow)*exp(-(lambda+gamma)*durfollow)
      part2 <- exp((lambda+gamma)*duraccrual)-exp((lambda+gamma)*(delai-durfollow))
      part2 <- exp(-(lambda+gamma)*delai)/(lambda+gamma)*part2
      probafix <- (part1-part2)/duraccrual
    }
    
    # Case 5
    cond1 <- (duraccrual+durfollow)<delai
    cond2 <- duraccrual<delaistar
    cond <- cond1+cond2
    if (cond==2)
    {
      print("Case 5")
      part <- 1-exp(-(lambda+gamma)*durfollow)
      probafix <- duraccrual*part/duraccrual
    }
    
    probafix <- probafix*lambda/(lambda+gamma)
    return(probafix)
  }
  
  
  #######################################################
  # probanofix.func: Probabilit? Ev?nement si suivi non fix?
  #######################################################
  # + Input :
  # 	- survie: Taux de survie
  # 	- temps: D?lai ou la survie est estim?e
  #	- duraccrual: Dur?e du Recrutement
  #	- delai: D?lai ou l'on souhaite la probabilit? d'?v?nement
  #######################################################
  # + Output :
  #	- probanofix: Probabilit? d'?v?nement au temps d?lai
  #######################################################
  probanofix.func <- function(survie,temps,duraccrual,delai,gamma)
  {
    lambda <- -log(survie)/temps
    # Si Temps apr?s Fin du Recrutement
    if (delai>duraccrual)
    {
      part1 <- exp(-(lambda+gamma)*delai)/(lambda+gamma)
      part2 <- exp((lambda+gamma)*duraccrual)-1
      probanofix <- 1-part1*part2/duraccrual
    }
    else
      # Si Temps avant Fin du Recrutement
    {
      part <- delai-1/(lambda+gamma)+exp(-(lambda+gamma)*delai)/(lambda+gamma)
      probanofix <- part/delai
    }
    
    probanofix <- probanofix*lambda/(lambda+gamma)
    return(probanofix)
  }
  
  
  # Ent?te 
  print("*******************************************************************")
  print("*            Computing Sample Size for clinical trials            *") 
  print("*                   with Time to Event Endpoints                  *") 
  print("*                          (T. Filleron)                          *")
  print("*******************************************************************")
  print("* Institut CLaudius Regaud                                        *")
  print("* 20-24 rue du pont Saint Pierre                                  *")
  print("* 31052 Toulouse                                                  *")
  print("* France                                                          *")
  print("*******************************************************************")
  
  
  
  
  # Contr?le de Coh?rence
  print("+--------------------+")
  print("|     Data Check     |")
  print("+--------------------+")
  datacheck.func(design,Survhyp,pe,alfa,beta,duraccrual,durstudy,look,fup,dropout)
  
  
  # D?composition de Survhyp
  if (design[1]==3) {Survhyp <- c(2,Survhyp)}
  times <- Survhyp[2]
  Sc <- Survhyp[4]
  if (Survhyp[1]==1)
  {
    Se <- Survhyp[3]
    if (design[1]!=1)
    {SeA <-  Survhyp[5]}
  }
  if (Survhyp[1]==2)
  {
    times <- Survhyp[2]
    if (design[1]==1) {Se <- exp(Survhyp[3]*log(Sc))}
    if (design[1]==3) {Se <- exp(exp(-Survhyp[3])*log(Sc))}
    if (design[1]==2)
    {SeA <- exp(Survhyp[5]*log(Sc))}
  }
  if (design[1]==1)
  {Survhyp.temp <- c(Survhyp[1],times,Se,Sc)}
  if (design[1]==2)
  {Survhyp.temp <- c(Survhyp[1],times,Se,Sc,SeA)}
  if (design[1]==3)
  {Survhyp.temp <- c(times,Se,Sc)}
  
  
  if (dropout[1]==0)
  {dropout <-rep(0,3)}
  
  # Nombre d'Ev?nement / Hazard Ratio
  if (design[1]==1)
  {
    if (design[2]==1)
    {temp <- nbevent.func(c(Sc,Se),pe,alfa,beta,design)}
    if (design[2]==2)
    {temp <- nbevent.func(c(Sc,Se),pe,alfa[2],beta,c(1,1))}
    nbevent <- temp$E
    h <- temp$h
  }
  
  # Si Non Inf?riorit?: HR Hypoth?se Alternative
  if (design[1]==2)
  {
    temp.alt <- nbevent.func(c(Sc,Se,SeA),pe,alfa,beta,design)
    h.alt <- temp.alt$h.alt
    nbevent <- temp.alt$E
    h <- temp.alt$h		
  }
  
  # Si Equivalence: HR Hypoth?se Alternative
  if (design[1]==3)
  {
    temp <- nbevent.func(c(Sc,Se),pe,alfa,beta/2,c(1,1))
    nbevent <- temp$E
    h <- temp$h		
  }
  
  if (look[1]!=1)
  {
    if (design[1]==2)
    {design <- c(design,1)}
    
    interim.bound <- matrix(0,nrow=look[1],ncol=5+design[2])
    interim.bound[,1] <- c(look[-c(1,2,3)],1)
    
    # Si Non-Inf?riorit? ou Sup?riorit? One Sided
    ## Si Only H0
    if (design[2]==1 & look[3]==0)
    {
      if (look[2]==1)
      {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu=sfLDOF,test.type=1)}
      if (look[2]==2)
      {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu=sfLDPocock,test.type=1)}
      if (look[2]==3)
      {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu="OF",test.type=1)}
      if (look[2]==4)
      {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu="Pocock",test.type=1)}
      
      nbevent <- nbevent*max(sequential$n.I)
      interim.bound[,2] <- c(look[-c(1,2,3)],1)*nbevent
      interim.bound[,3] <- pnorm(-sequential$upper$bound)*design[2]
      interim.bound[,4] <- sequential$upper$bound
      if (design[1]==2 & h<1)
      {interim.bound[,4] <- -sequential$upper$bound}
      dimnames(interim.bound) <- list(c(1:look[1]),c("Information","Events","pvalue reject H0","Boundary reject H0","Analysis Time Under H0","Analysis Time Under H1"))
    }
    
    if (design[2]==1 & look[3]!=0)
    {
      if (look[2]==1)
      {
        if (look[3]==1)
        {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu=sfLDOF,sfl=sfLDOF,test.type=4)}
        if (look[3]==2)
        {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu=sfLDOF,sfl=sfLDPocock,test.type=4)}
      }
      
      if (look[2]==2)
      {
        if (look[3]==1)
        {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu=sfLDPocock,sfl=sfLDOF,test.type=4)}
        if (look[3]==2)
        {sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa,beta=beta,sfu=sfLDPocock,sfl=sfLDPocock,test.type=4)}
      }
      nbevent <- nbevent*max(sequential$n.I)
      interim.bound[,2] <- c(look[-c(1,2,3)],1)*nbevent
      interim.bound[,3] <- sequential$upper$bound
      interim.bound[,4] <- sequential$lower$bound
      if (design[1]==2 & h<1)
      {
        interim.bound[,3] <- -sequential$upper$bound
        interim.bound[,4] <- -sequential$lower$bound
      }
      dimnames(interim.bound) <- list(c(1:look[1]),c("Information","Events","Boundary Reject H0","Boundary reject H1","Analysis Time Under H0","Analysis Time Under H1"))
    }
    
    
    if (design[2]==2)
    {
      # Inflation Parameter
      if (look[3]==1)
      {
        if (look[2]==1)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],astar=alfa[1],beta=beta,sfu=sfLDOF,sfl=sfLDOF,test.type=5)
          nbevent <- max(gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDOF,test.type=1)$n.I)*nbevent
        }
        if (look[2]==2)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],astar=alfa[1],beta=beta,sfu=sfLDOF,sfl=sfLDPocock,test.type=5)
          nbevent <- max(gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDOF,test.type=1)$n.I)*nbevent
        }
        if (look[2]==3)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDOF,sfl="OF",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==4)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDOF,sfl="Pocock",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
      }
      
      if (look[3]==2)
      {
        if (look[2]==1)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],astar=alfa[1],beta=beta,sfu=sfLDPocock,sfl=sfLDOF,test.type=5)
          nbevent <- max(gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDPocock,test.type=1)$n.I)*nbevent
        }
        if (look[2]==2)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],astar=alfa[1],beta=beta,sfu=sfLDPocock,sfl=sfLDPocock,test.type=5)
          nbevent <- max(gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDPocock,test.type=1)$n.I)*nbevent
        }
        if (look[2]==3)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDPocock,sfl="OF",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==4)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu=sfLDPocock,sfl="Pocock",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        
      }
      
      if (look[3]==3)
      {
        if (look[2]==1)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="OF",sfl=sfLDOF,test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==2)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="OF",sfl=sfLDPocock,test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==3)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="OF",sfl="OF",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==4)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="OF",sfl="Pocock",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
      }
      
      if (look[3]==4)
      {
        if (look[2]==1)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="Pocock",sfl=sfLDOF,test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==2)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="Pocock",sfl=sfLDPocock,test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==3)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="Pocock",sfl="OF",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
        if (look[2]==4)
        {
          sequential <- gsDesign(k=look[1],timing=look[-c(1,2,3)],alpha=alfa[2],beta=beta,sfu="Pocock",sfl="Pocock",test.type=2)
          nbevent <- max(sequential$n.I)*nbevent
        }
      }
      
      interim.bound[,2] <- c(look[-c(1,2,3)],1)*nbevent
      interim.bound[,4] <-  sequential$lower$bound
      interim.bound[,5] <-  sequential$upper$bound
      dimnames(interim.bound) <- list(c(1:look[1]),c("Information","Events","pvalue reject H0","Boundary reject H0-","Boundary reject H0+","Analysis Time Under H0","Analysis Time Under H1"))
      if (alfa[1]==alfa[2])
      {interim.bound[,3] <- pnorm(-sequential$upper$bound)*2}
    }
  }
  
  # Nombre de Patient ? Inclure
  ## No Fixed Follow-up
  if (fup[1]==0)
  {
    if (design[1]==1)
    {
      probae <- probanofix.func(Se,times,duraccrual,durstudy,dropout[2])
      probac <- probanofix.func(Sc,times,duraccrual,durstudy,dropout[3])
    }
    if (design[1]==2)
    {
      probae <- probanofix.func(SeA,times,duraccrual,durstudy,dropout[2])
      probac <- probanofix.func(Sc,times,duraccrual,durstudy,dropout[3])
    }
    if (design[1]==3)
    {
      probae <- probanofix.func(Se,times,duraccrual,durstudy,dropout[3])
      probac <- probanofix.func(Sc,times,duraccrual,durstudy,dropout[3])
    }
  }
  else
    ## Fixed Follow-Up
  {
    if (design[1]==1)
    {
      probae <- probafix.func(Se,times,duraccrual,fup[2],durstudy,dropout[2])
      probac <- probafix.func(Sc,times,duraccrual,fup[2],durstudy,dropout[3])
    }
    if (design[1]==2)
    {
      probae <- probafix.func(SeA,times,duraccrual,fup[2],durstudy,dropout[2])
      probac <- probafix.func(Sc,times,duraccrual,fup[2],durstudy,dropout[3])
    }
    if (design[1]==3)
    {
      probae <- probafix.func(Se,times,duraccrual,fup[2],durstudy,dropout[2])
      probac <- probafix.func(Sc,times,duraccrual,fup[2],durstudy,dropout[3])
    }
    
  }
  proba <- pe*probae+(1-pe)*probac
  ntot <- nbevent/proba
  ne.temp <- ceiling(ntot*pe)
  nc.temp <- ceiling(ntot*(1-pe))
  ntot <- ne.temp+nc.temp
  
  if (fup[1]==0)
  {delaigraph <- seq(0,durstudy,by=.01)}
  else
  {delaigraph <- seq(0,max(durstudy,duraccrual+fup[2]),by=.01)}
  
  GRAPH.H1 <- matrix(0,ncol=length(delaigraph),nrow=5)
  GRAPH.H1[1,] <- delaigraph
  GRAPH.H1[2,] <- ntot/duraccrual*delaigraph
  GRAPH.H1[2,delaigraph>duraccrual] <- ntot
  
  
  GRAPH.H0 <- matrix(0,ncol=length(delaigraph),nrow=5)
  GRAPH.H0[1,] <- delaigraph
  GRAPH.H0[2,] <- ntot/duraccrual*delaigraph
  GRAPH.H0[2,delaigraph>duraccrual] <- ntot
  
  
  if (design[1]==3)
  {
    GRAPH.H02 <- matrix(0,ncol=length(delaigraph),nrow=5)
    GRAPH.H02[1,] <- delaigraph
    GRAPH.H02[2,] <- ntot/duraccrual*delaigraph
    GRAPH.H02[2,delaigraph>duraccrual] <- ntot
  }
  
  
  # Nb Ev?nement Graphique
  for (i in 2:length(delaigraph))
  {
    # Si Suivi Non Fixe
    if (fup[1]==0)
    {
      tempc <- probanofix.func(Sc,times,duraccrual,delaigraph[i],dropout[3])
      
      if (design[1]==1)
      {
        tempe <- probanofix.func(Se,times,duraccrual,delaigraph[i],dropout[2])
        GRAPH.H1[3,i] <- tempe*GRAPH.H1[2,i]*pe
        GRAPH.H1[4,i] <- tempc*GRAPH.H1[2,i]*(1-pe)
        GRAPH.H1[5,i] <- GRAPH.H1[3,i]+GRAPH.H1[4,i]
        
        tempe <- probanofix.func(Sc,times,duraccrual,delaigraph[i],dropout[2])
        GRAPH.H0[3,i] <- tempe*GRAPH.H0[2,i]*pe
        GRAPH.H0[4,i] <- tempc*GRAPH.H0[2,i]*(1-pe)
        GRAPH.H0[5,i] <- GRAPH.H0[3,i]+GRAPH.H0[4,i]
      }
      if (design[1]==2)
      {
        tempe <- probanofix.func(SeA,times,duraccrual,delaigraph[i],dropout[2])
        GRAPH.H1[3,i] <- tempe*GRAPH.H1[2,i]*pe
        GRAPH.H1[4,i] <- tempc*GRAPH.H1[2,i]*(1-pe)
        GRAPH.H1[5,i] <- GRAPH.H1[3,i]+GRAPH.H1[4,i]
        
        tempe <- probanofix.func(Se,times,duraccrual,delaigraph[i],dropout[2])
        GRAPH.H0[3,i] <- tempe*GRAPH.H0[2,i]*pe
        GRAPH.H0[4,i] <- tempc*GRAPH.H0[2,i]*(1-pe)
        GRAPH.H0[5,i] <- GRAPH.H0[3,i]+GRAPH.H0[4,i]
      }
      
      if (design[1]==3)
      {
        tempe <- probanofix.func(Sc,times,duraccrual,delaigraph[i],dropout[2])
        GRAPH.H1[3,i] <- tempe*GRAPH.H1[2,i]*pe
        GRAPH.H1[4,i] <- tempc*GRAPH.H1[2,i]*(1-pe)
        GRAPH.H1[5,i] <- GRAPH.H1[3,i]+GRAPH.H1[4,i]
        
        tempe <- probanofix.func(Se,times,duraccrual,delaigraph[i],dropout[2])
        GRAPH.H0[3,i] <- tempe*GRAPH.H0[2,i]*pe
        GRAPH.H0[4,i] <- tempc*GRAPH.H0[2,i]*(1-pe)
        GRAPH.H0[5,i] <- GRAPH.H0[3,i]+GRAPH.H0[4,i]
        
        tempe <- probanofix.func(exp(exp(Survhyp[3])*log(Sc)),times,duraccrual,delaigraph[i],dropout[2])
        GRAPH.H02[3,i] <- tempe*GRAPH.H02[2,i]*pe
        GRAPH.H02[4,i] <- tempc*GRAPH.H02[2,i]*(1-pe)
        GRAPH.H02[5,i] <- GRAPH.H02[3,i]+GRAPH.H02[4,i]
      }
      
    }
    
    # Si Suivi Fixe
    if (fup[1]==1)
    {
      tempc <- probafix.func(Sc,times,duraccrual,fup[2],delaigraph[i],dropout[3])
      
      if (design[1]==1)
      {
        tempe <- probafix.func(Se,times,duraccrual,fup[2],delaigraph[i],dropout[2])
        GRAPH.H1[3,i] <- tempe*GRAPH.H1[2,i]*pe
        GRAPH.H1[4,i] <- tempc*GRAPH.H1[2,i]*(1-pe)
        GRAPH.H1[5,i] <- GRAPH.H1[3,i]+GRAPH.H1[4,i]
        
        tempe <- probafix.func(Sc,times,duraccrual,fup[2],delaigraph[i],dropout[2])
        GRAPH.H0[3,i] <- tempe*GRAPH.H0[2,i]*pe
        GRAPH.H0[4,i] <- tempc*GRAPH.H0[2,i]*(1-pe)
        GRAPH.H0[5,i] <- GRAPH.H0[3,i]+GRAPH.H0[4,i]
      }
      if (design[1]==2)
      {
        tempe <- probafix.func(SeA,times,duraccrual,fup[2],delaigraph[i],dropout[2])
        GRAPH.H1[3,i] <- tempe*GRAPH.H1[2,i]*pe
        GRAPH.H1[4,i] <- tempc*GRAPH.H1[2,i]*(1-pe)
        GRAPH.H1[5,i] <- GRAPH.H1[3,i]+GRAPH.H1[4,i]
        
        tempe <- probafix.func(Se,times,duraccrual,fup[2],delaigraph[i],dropout[2])
        GRAPH.H0[3,i] <- tempe*GRAPH.H0[2,i]*pe
        GRAPH.H0[4,i] <- tempc*GRAPH.H0[2,i]*(1-pe)
        GRAPH.H0[5,i] <- GRAPH.H0[3,i]+GRAPH.H0[4,i]
      }
      if (design[1]==3)
      {
        tempe <- probafix.func(Sc,times,duraccrual,fup[2],delaigraph[i],dropout[2])
        GRAPH.H1[3,i] <- tempe*GRAPH.H1[2,i]*pe
        GRAPH.H1[4,i] <- tempc*GRAPH.H1[2,i]*(1-pe)
        GRAPH.H1[5,i] <- GRAPH.H1[3,i]+GRAPH.H1[4,i]
        
        
        tempe <- probafix.func(exp(exp(Survhyp[3])*log(Sc)),times,duraccrual,fup[2],delaigraph[i],dropout[2])
        GRAPH.H02[3,i] <- tempe*GRAPH.H02[2,i]*pe
        GRAPH.H02[4,i] <- tempc*GRAPH.H02[2,i]*(1-pe)
        GRAPH.H02[5,i] <- GRAPH.H02[3,i]+GRAPH.H02[4,i]
        
        tempe <- probafix.func(Se,times,duraccrual,fup[2],delaigraph[i],dropout[2])
        GRAPH.H0[3,i] <- tempe*GRAPH.H0[2,i]*pe
        GRAPH.H0[4,i] <- tempc*GRAPH.H0[2,i]*(1-pe)
        GRAPH.H0[5,i] <- GRAPH.H0[3,i]+GRAPH.H0[4,i]
      }
    }
  }
  
  
  # Graphique
  ## Cr?ation du Titre:
  
  ## nb Analyse Interm?diaire
  if (design[1]!=3)
  {par(mfrow = c(1, 3))}
  else {par(mfrow = c(1, 4))}
  
  ## Under H1
  plot(GRAPH.H1[1,],GRAPH.H1[2,],ylab="",xlab="Time from study initiation",main="Under H1",type="l")
  mtext("Accrual",side=2,col="black",line=2)
  #	legend(0,ntot,c("Accrual","Evt Exp.","Evt Contr.","Tot. Evt"),lty=c(1),col=c(1:4),bty="n")
  par (new=T)
  matplot(GRAPH.H1[1,],t(GRAPH.H1[c(3,4,5),]),ylab="",xlab="",main="", axes=F,type="l",col=c(2,3,4),ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])))
  mtext("Events",side=4,col="black",line=2)
  axis(4, ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])), col="black",col.axis="black")
  
  ## Under H0
  if (design[1]!=3)
  {
    plot(GRAPH.H0[1,],GRAPH.H0[2,],ylab="",xlab="Time from study initiation",main="Under H0",type="l")
    par (new=T)
    matplot(GRAPH.H0[1,],t(GRAPH.H0[c(3,4,5),]),ylab="",xlab="",main="", axes=F,type="l",col=c(2,3,4),ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])))
    axis(4, ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])), col="black",col.axis="black")
  }
  else 
  {
    ## Under H01
    plot(GRAPH.H02[1,],GRAPH.H02[2,],type="l",ylab="",xlab="Time from study initiation",main="Under H01")
    par(new=T)
    matplot(GRAPH.H02[1,],t(GRAPH.H02[c(3,4,5),]),type="l",axes=F,ylab="",xlab="Time from study initiation",main="Under H01",col=c(2,3,4),ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])))
    axis(4, ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])), col="black",col.axis="black")
    
    ## Under H02
    plot(GRAPH.H0[1,],GRAPH.H0[2,],type="l",ylab="Accrual",xlab="Time from study initiation",main="Under H02")
    par(new=T)
    matplot(GRAPH.H0[1,],t(GRAPH.H0[c(3,4,5),]),type="l",ylab="",axes=F,xlab="Time from study initiation",main="Under H02",col=c(2,3,4),ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])))
    axis(4, ylim=c(0,max(GRAPH.H0[5,],GRAPH.H1[5,])), col="black",col.axis="black")
    mtext("Events",side=4,col="black",line=2)
  }
  
  plot(c(),c(),ylab="",xlab="",xlim=c(0,10),ylim=c(0,10),axes=F)
  legend(2.5,3,c("Accrual","Evt Exp.","Evt Contr.","Tot. Evt"),lty=c(1),col=c(1:4),title="Legend")
  if (design[1]==1 & design[2]==2)
  {
    title("Survival Superiority Trial: Two-Sided")
    text(5,6,paste("Hazard Ratio under Alternative Hypothesis (HR):",round(h,3)))
  }
  if (design[1]==1 & design[2]==1)
  {
    title("Survival Superiority Trial: One-Sided")
    text(5,6,paste("Hazard Ratio under Alternative Hypothesis (HR):",round(h,3)))
  }
  
  if (design[1]==3)
  {
    title("Survival Equivalence Trial")
    text(5,6,paste("H01: h>=",round(exp(Survhyp[3]),3)," vs H11: h<",round(exp(Survhyp[3]),3)))
    text(5,5.5,paste("H02: h<=",round(exp(-Survhyp[3]),3)," vs H12: h>",round(exp(-Survhyp[3]),3)))
  }
  
  if (design[1]==2)
  {
    title("Survival Non Inferiority Trial")
    text(5,6,paste("Hazard Ratio under Null Hypothesis (HR):",round(h,2)))
    text(5,5.5,paste("Hazard Ratio under Alternative Hypothesis (HR):",round(h.alt,3)))
  }
  
  text(5,10,paste("Alpha=",sum(alfa)," / Power=",1-beta,sep=""))
  text(5,9.5,paste("Accrual Duration : ",duraccrual,sep=""))
  if (fup[1]==0)
  {text(5,9,"Follow-up: No Fixed Follow-up")}
  else 
  {text(5,9,paste("Follow-up: Fixed Follow-up of duration ",fup[2]))}
  text(5,8.5,paste("Study Duration: ",durstudy,sep=""))
  text(5,8,paste("Assigned Fraction Experimental Arm: ",pe))
  if (dropout[1]==0)
  {text(5,7.5,"Drop Out: No Drop Out")}
  else
  {
    temp1 <- c("Drop Out with hazard rate (gammae,gammac)=(")
    temp2 <- paste(dropout[2],",",dropout[3],")",sep="")
    text(5,7.5,paste(temp1,temp2,sep=""))
  }
  text(5,7,paste("Number of Planned Analysis: ",look[1]))
  text(5,6.5,paste("Survival Controll (Sc):",round(Sc,3)))
  
  text(5,5,paste("Number of Events:",round(nbevent)))
  text(5,4.5,paste("Total Number of Subjects:",round(ntot)))
  
  
  
  if (look[1]>1)
  {
    if (design[2]==1)
    {temp <- 5}
    else {temp <- 6}
    
    
    for (i in 1: (look[1]))
    {
      cond <- GRAPH.H0[5,]>=interim.bound[i,2]
      if (sum(cond)!=0)
      {interim.bound[i,temp] <- min(GRAPH.H0[1,cond==T])}
      else {interim.bound[i,temp] <- NaN}
      cond <- GRAPH.H1[5,]>=interim.bound[i,2]
      if (sum(cond)!=0)
      {interim.bound[i,temp+1] <- min(GRAPH.H1[1,cond==T])}
      else {
        if (design[1]==F)
        {interim.bound[i,temp+1] <- NaN}
        else {interim.bound[i,temp+1] <- durstudy}
      }
    }
    if (design[1]==1 & design[2]==2 & alfa[1]!=alfa[2])
    {interim.bound <-  interim.bound[,-3]}
  }
  
  
  par(mfrow=c(1,1))
  if (design[1]==1)
  {
    print("+-------------------------------------------------+")
    print("| Survival Superiority Trial: Two-Sample Test     |")
    print("+-------------------------------------------------+")
  }
  if (design[1]==2)
  {
    print("+-------------------------------------------------+")
    print("| Survival Non Inferiority Trial: Two-Sample Test |")
    print("+-------------------------------------------------+")
  }
  
  if (design[1]==3)
  {
    print("+-------------------------------------------------+")
    print("| Survival Equivalence Trial: Two-Sample Test     |")
    print("+-------------------------------------------------+")
  }
  
  print("+ Test Parameters")
  if (design[1]==1 & design[2]==2)
  {print("  - 1-Sided or 2-Sided Test: 2-Sided")}
  else 
  {print("  - 1-Sided or 2-Sided Test: 1-Sided")}
  print(paste("  - Significance level alpha:", sum(alfa)))
  
  print(paste("  - Power:",1-beta))
  print("+ Study parameters")
  print(paste("  - Accrual Duration (duraccrual):",duraccrual))
  if (fup[1]==0)
  {print("  - Follow-up: No Fixed Follow-up")}
  else 
  {print(paste("  - Follow-up: Fixed Follow-up of duration",fup[2]))}
  
  print(paste("  - Study Duration (durstudy):",durstudy))
  print(paste("  - Assigned Fraction Experimental Arm:",pe))
  if (dropout[1]==0)
  {print("  - Drop Out: No Drop Out")}
  else
  {
    temp1 <- c("  - Drop Out: Drop Out with hazard rate (gammae,gammac)=(")
    temp2 <- paste(dropout[2],",",dropout[3],")",sep="")
    print(paste(temp1,temp2,sep=""))
  }
  
  print("+ Analysis")
  print(paste("  - Number of Planned Analysis:",look[1]))
  if (look[1]!=1)
  {
    print(paste("  - Spacing of analysis:", paste(c(round(look[-c(1,2,3)],3),1),collapse=" ")))
    boundary.txt <- c("Lan deMets O'Brien Fleming","Lan deMets Pocok","O'Brien Fleming","Pocok")
    if (design[2]==2)
    {
      print("  - Hypothesis to be rejected: Only H0")
      print(paste("  - Boundary to reject (H0- / H0+):",boundary.txt[look[2]],"/",boundary.txt[look[3]]),sep="")
    }
    if (design[2]==1 & look[3]==0)
    {
      print("  - Hypothesis to be rejected: Only H0")
      print(paste("  - Boundary to reject H0:",boundary.txt[look[2]]),sep="")
    }
    if (design[2]==1 & look[3]!=0)
    {
      print("  - Hypothesis to be rejected: H0 and H1")
      print(paste("  - Boundary to reject H0:",boundary.txt[look[2]]),sep="")
      print(paste("  - Boundary to reject H1:",boundary.txt[look[3]]),sep="")
    }
    if (design[2]==2 & alfa[1]==alfa[2])
    {print(paste("  - Symmetric Boundary Alpha: Lower=",alfa[1],"/ Upper=",alfa[2],sep=""))}
    if (design[2]==2 & alfa[1]!=alfa[2])
    {print(paste("  - Asymmetric Boundary Alpha: Lower=",alfa[1],"/ Upper=",alfa[2],sep=""))}
  }
  
  print("+ Survival Parameters")
  print(paste("  - Times (times):",times))
  print(paste("  - Survival Control (Sc):",Sc))
  if (design[1]==1)
  {
    print(paste("  - Survival Experimental (Se):",round(Se,3)))
    print(paste("  - Hazard Ratio under Alternative Hypothesis (HR):",round(h,3)))
  }
  if (design[1]==2)
  {
    print(paste("  - Survival Non Inferiority Margin (Se):",round(Se,3)))
    print(paste("  - Survival Experimental Arm Under Alternative Hypothesis (SeA):",round(SeA,3)))
    print(paste("  - Hazard Ratio under Null Hypothesis (HR):",round(h,2)))
    print(paste("  - Hazard Ratio under Alternative Hypothesis (HR):",round(h.alt,3)))
  }
  
  if (design[1]==3)
  {
    print(paste("  - Equivalence Margin log(Hazard Ratio):",Survhyp[3]))
    print(paste("  - One-sided hypothesis 1: H01: h>=",round(exp(Survhyp[3]),3)," vs H11: h<",round(exp(Survhyp[3]),3),sep=""))
    print(paste("  - One-sided hypothesis 2: H02: h<=",round(exp(-Survhyp[3]),3)," vs H12: h>",round(exp(-Survhyp[3]),3),sep=""))
  }
  
  print("+ Sample Size")
  print(paste("  - Number of Events:",round(nbevent)))
  print(paste("  - Total Number of Subjects:",round(ntot)))
  print(paste("  - Number of Subjects (Arm Exp., Arm Contr.): (",round(ntot*pe),",",round(ntot*(1-pe)),")",sep=""))
  if (look[1]>1)
  {
    print("+ Boundaries")
    print(round(interim.bound,3))
  }
  
  # Feedback
  print("+--------------------------------------------------------------------+")
  print("| To save the outpout of this run: File => Save to File...           |")
  print("+--------------------------------------------------------------------+")
  print("| Send feed back via e-mail:                                         |")
  print("|     - filleron.thomas@claudiusregaud.fr                            |")
  print("+--------------------------------------------------------------------+")
  
  dimnames(GRAPH.H1)[1] <- list(c("Times","Accrual","Evt Exp.","Evt Control.","Total Events"))
  if (design[1]!=3)
  {dimnames(GRAPH.H0)[1] <- list(c("Times","Accrual","Evt Exp.","Evt Control.","Total Events"))}
  else 
  {
    GRAPH.H01 <- GRAPH.H02
    GRAPH.H02 <- GRAPH.H0
    dimnames(GRAPH.H01)[1] <- list(c("Times","Accrual","Evt Exp.","Evt Control.","Total Events"))
    dimnames(GRAPH.H02)[1] <- list(c("Times","Accrual","Evt Exp.","Evt Control.","Total Events"))
  }
  
  if (design[1]==1)
  {
    h.alt <- h
    if (look[1]==1)
    {return(list(nbevent=nbevent,ntot=ntot,h.alt=h.alt,GRAPH.H0=GRAPH.H0,GRAPH.H1=GRAPH.H1))}
    else {return(list(nbevent=nbevent,ntot=ntot,h.alt=h.alt,GRAPH.H0=GRAPH.H0,GRAPH.H1=GRAPH.H1,interim.bound=interim.bound))}
  }
  
  if (design[1]==2)
  {
    h.null <- h
    if (look[1]==1)
    {return(list(nbevent=nbevent,ntot=ntot,h.null=h.null,h.alt=h.alt,GRAPH.H0=GRAPH.H0,GRAPH.H1=GRAPH.H1))}
    else {return(list(nbevent=nbevent,ntot=ntot,h.null=h.null,h.alt=h.alt,GRAPH.H0=GRAPH.H0,GRAPH.H1=GRAPH.H1,interim.bound=interim.bound))}
  }
  
  
  if (design[1]==3)
  {
    h.alt <- h
    return(list(nbevent=nbevent,ntot=ntot
                ,h.alt=h.alt,GRAPH.H1=GRAPH.H1,GRAPH.H01=GRAPH.H01,GRAPH.H02=GRAPH.H02))
  }
}
