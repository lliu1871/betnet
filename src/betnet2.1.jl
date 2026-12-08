# theta is fixed (fix_theta = true) when its range has zero width
thetaFixed() = parameters.theta_ub == parameters.theta_lb

# log density of the latent-period Gamma prior; a latent time of 0 is replaced by 1.0e-7 to avoid log(0)
latentLogPrior(latent::Float64) = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), latent == 0.0 ? 1.0e-7 : latent))

# log mass of the latent-period Gamma prior on the latent-period window allowed by the infector,
# i.e. on [max(0, onset_j - removal_i), onset_j - onset_i] for infector i and individual j.
# survival probabilities are used in the upper tail to avoid cancellation in the CDF.
function latentLogMass(infector::Int, individual::Int)
    d = Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta)
    width = parameters.InfectionPeriod[infector,individual]
    isfinite(width) && width > 0 || error("Error: nonpositive infection period!")
    lo = max(0.0, data.tempData[individual,1] - data.tempData[infector,2])
    hi = data.tempData[individual,1] - data.tempData[infector,1]
    abs((hi-lo)-width) <= 1e-10*width || error("Error: latent window does not match the infection period!")
    if cdf(d, lo) > 0.5
        a, b = logccdf(d, lo), logccdf(d, hi)
    else
        a, b = logcdf(d, hi), logcdf(d, lo)
    end
    isfinite(a) && b < a || error("Error: zero prior mass on the latent window!")
    return b == -Inf ? a : a + log(-expm1(b-a))
end

function Initialization(; genomeSize::Int64, itr_MCMC::Int64, burn_in::Int64, subsample::Int64,
                          theta_lb::Float64, theta_ub::Float64, theta_priorMean::Float64, fix_theta::Bool,
                          muRate_lb::Float64, muRate_ub::Float64, muRate_priorMean::Float64,
                          window_frac::Float64, init_infector::String)
    # initialize mcmcAlgorithm
    global mcmc = mcmcParameter()
    mcmc.numIter = itr_MCMC
    mcmc.burnIn = burn_in
    mcmc.thin = subsample
 
    # initialize the parameters
    global parameters = modelParameters(data.numCases)
 
    # genonme size 4411532 for M. tuberculosis
    parameters.genomeSize = genomeSize

    # check the user settings
    isfinite(window_frac) && 0 < window_frac <= 1 || error("Error: window_frac must be in (0, 1]!")
    init_infector in ("snp", "random") || error("Error: init_infector must be \"snp\" or \"random\"!")
    fix_theta || (0 <= theta_lb < theta_ub && theta_priorMean > 0) || error("Error: theta bounds or prior mean!")
    0 <= muRate_lb < muRate_ub && muRate_priorMean > 0 || error("Error: mutation rate bounds or prior mean!")

    # theta 
    # fix_theta = true holds theta at 0 (no within-host diversity); theta is then not updated
    # and its prior is left out of logPrior.
    # the proposal window is a fraction (window_frac) of the range [theta_lb, theta_ub]
    if fix_theta
        parameters.theta_lb = 0.0
        parameters.theta_ub = 0.0
        parameters.theta_window = 0.0
        parameters.theta = 0.0
    else
        parameters.theta_lb = theta_lb # lower bound of theta
        parameters.theta_ub = theta_ub # upper bound of theta
        parameters.theta_window = window_frac * (parameters.theta_ub - parameters.theta_lb)
        parameters.theta= rand(Uniform(parameters.theta_lb, parameters.theta_ub))
    end
    parameters.theta_priorMean = theta_priorMean
   
    # mutation rate per site per year, 
    # 1E-7 is a reasonable value for M. tuberculosis based on previous studies
    # a reasonable assumption is crucial for direct transmission inference, 
    # since the mutation rate is not identifiable from the data and 
    # it is highly correlated with theta
    parameters.muRate_lb = muRate_lb # lower bound of mu
    parameters.muRate_ub = muRate_ub # upper bound of mu
    parameters.muRate_window = window_frac * (parameters.muRate_ub - parameters.muRate_lb)
    parameters.muRate = rand(Uniform(parameters.muRate_lb, parameters.muRate_ub))
    parameters.muRate_priorMean = muRate_priorMean
    
    # infection rate
    parameters.infectionRate_lb = 0.0 # lower bound of inf
    parameters.infectionRate_ub = 20.0 # upper bound of inf
    parameters.infectionRate_window = (parameters.infectionRate_ub - parameters.infectionRate_lb)/100
    parameters.infectionRate = rand(Uniform(parameters.infectionRate_lb, parameters.infectionRate_ub))
    parameters.infectionRate_priorMean = 1.0

    # latent period prior mean
    parameters.latent_priorMean = 0.5 # mean of latent period ~ Gamma distribution.
    parameters.latent_gamma_beta = 0.5 # rate parameter of Gamma distribution and 0.5 corresponds to chisquare distribution. 

    # initial infectors: the earlier case with the minimum SNP difference (init_infector = "snp")
    # or an earlier case drawn uniformly at random (init_infector = "random")
    parameters.Net_infID[1] = 1 # the first case is the index case
    for j in 2:data.numCases
        if init_infector == "snp"
            parameters.Net_infID[j] = findmin(data.SNPData[j,1:(j-1)])[2]
        else
            parameters.Net_infID[j] = rand(1:(j-1))
        end
    end

    if DEBUG == 1
        if (minimum(parameters.Net_infID) < 1) || (maximum(parameters.Net_infID) > data.numCases)
            println("Infectors ID: ", parameters.Net_infID)
            error("Error: infectors!")
        end
    end

    # count how many children each patient has of the given transmission tree
    for j in 1:data.numCases
        parameters.Child_Vec[j] = count(i->(i==j), parameters.Net_infID[2:end])
    end

    if DEBUG == 1
        if sum(parameters.Child_Vec) != (data.numCases - 1)
            println("children vector ", parameters.Child_Vec)
            error("Error: children vector!")
        end
    end

    # the period in which i can infect j
    for j in 2:data.numCases
        for i in 1:(j-1) 
            if data.tempData[j,1] > data.tempData[i,2] #onset time of j > removal time of i
                parameters.InfectionPeriod[i,j] = data.tempData[i,2] - data.tempData[i,1] 
            else 
                parameters.InfectionPeriod[i,j] = data.tempData[j,1] - data.tempData[i,1]
            end
        end
    end

    if DEBUG == 1
        if minimum(parameters.InfectionPeriod) < 0
            println("Infection Period: ", parameters.InfectionPeriod)
            error("Error: negative latent periods!")
        end
    end
    
    # infection time
    for j in 2:data.numCases
        infector = parameters.Net_infID[j]
        parameters.InfTime[j] = data.tempData[infector,1] + parameters.InfectionPeriod[infector,j] * rand()
    end
        
    if DEBUG == 1
        if (minimum(parameters.InfTime) < 0) || (maximum(parameters.InfTime - data.tempData[:,1]) > 0)
            println("Infection Time: ", parameters.InfTime)
            error("Error: infection times!")
        end
    end

    # estimate removal rate using the average of observed removal times
    parameters.removalRate = 1/mean(data.tempData[:,2] - data.tempData[:,1])
    if DEBUG == 1
        if parameters.removalRate <= 0
            println("Removal Rate: ", parameters.removalRate)
            error("Error: removal rate!")
        end
    end
    
    # contact probability
    if maximum(data.contactData) > 0.0
        parameters.ContactProb = data.contactData
        # normalize the contact probability matrix
        for j in 2:data.numCases
            s = sum(data.contactData[j,1:(j-1)])
            for i in 1:(j-1)
                parameters.ContactProb[j,i] = parameters.ContactProb[i,j] = data.contactData[i,j]/s
            end
        end
    else
        # if no contact data, assume all cases are equally likely to infect case j
        for j in 2:data.numCases
            for i in 1:(j-1)
                parameters.ContactProb[j,i] = parameters.ContactProb[i,j] = 1.0/float(j-1)
            end
        end
    end

    if DEBUG == 1
        if (minimum(parameters.ContactProb) < 0.0) || (maximum(parameters.ContactProb) > 1.0)
            println("Contact Probability: ", parameters.ContactProb)
            error("Error: contact probabilities!")
        end
    end
    
    return NO_ERROR
end

function Loglikelihood(theta::Float64,mu::Float64,Net_infID::Vector{Int64},genomeSize::Int64,InfTime::Vector{Float64})
    loglikelihood = 0.0
    for j in 2:data.numCases
        i = Int64(Net_infID[j]) # infector of j
        snp = data.SNPData[i,j]
        time = data.tempData[j,2] + data.tempData[i,2] - 2 * InfTime[j]
        p = 3/4-3/4*exp(-mu * time)/(2 * theta + 1)
        loglikelihood += snp*log(p) + (genomeSize-snp)*log(1-p)                       
    end
    return loglikelihood
end

function LoglikelihoodSingleEvent(individual::Int64,infector::Int64,InfTime::Float64,theta::Float64,mu::Float64,genomeSize::Int64)
    j = individual
    i = infector # individual i infected individual j in the last loop
    snp = data.SNPData[i,j]
    time = data.tempData[j,2] + data.tempData[i,2] - 2 * InfTime
    p = 3/4-3/4*exp(-mu * time)/(2 * theta + 1)
    loglikelihood = snp*log(p) + (genomeSize-snp)*log(1-p)                       
    return loglikelihood
end

function moveTheta()   
    # theta is fixed (fix_theta = true) when its range has zero width
    thetaFixed() && return NO_ERROR
    ## update theta
    theta_old = parameters.theta
    theta_new = rand(Uniform(max(parameters.theta_lb, theta_old - parameters.theta_window), min(parameters.theta_ub,theta_old + parameters.theta_window)))

    # loglikelihood ratio new/old
    loglike_old = mcmc.logLikelihood
    loglike_new = Loglikelihood(theta_new, parameters.muRate, parameters.Net_infID, parameters.genomeSize,parameters.InfTime)
    diff_loglikelihood = loglike_new - loglike_old
    
    # prior ratio new/old
    diff_logprior = (theta_old - theta_new)/parameters.theta_priorMean
 
    # proposal ratio q(old|new)/q(new|old) = W(old)/W(new), where W(x) is the width of the
    # uniform proposal interval centred at x (truncated at the bounds)
    diff_logproposal = -(log(1/(min(parameters.theta_ub,theta_old + parameters.theta_window)-max(parameters.theta_lb, theta_old - parameters.theta_window))) - 
                     log(1/(min(parameters.theta_ub,theta_new + parameters.theta_window)-max(parameters.theta_lb, theta_new - parameters.theta_window))))
    
    # accept new theta
    hastingRatio = diff_loglikelihood + diff_logprior + diff_logproposal
    if rand() < exp(hastingRatio)
        # accept new theta
        parameters.theta = theta_new
        mcmc.logLikelihood += diff_loglikelihood
        mcmc.logPrior += diff_logprior
    end

    return NO_ERROR
end

function moveMutationRate()
    ## update muRate
    muRate_old = parameters.muRate
    muRate_new = rand(Uniform(max(parameters.muRate_lb, muRate_old - parameters.muRate_window), min(parameters.muRate_ub,muRate_old + parameters.muRate_window)))

    # loglikelihood ratio new/old
    loglike_old = mcmc.logLikelihood
    loglike_new = Loglikelihood(parameters.theta, muRate_new, parameters.Net_infID, parameters.genomeSize,parameters.InfTime)
    diff_loglikelihood = loglike_new - loglike_old

    # prior ratio new/old
    diff_logprior = (muRate_old - muRate_new)/parameters.muRate_priorMean
                    
    # proposal ratio q(old|new)/q(new|old) = W(old)/W(new) (see moveTheta)
    diff_logproposal = -(log(1/(min(parameters.muRate_ub,muRate_old + parameters.muRate_window)-max(parameters.muRate_lb, muRate_old - parameters.muRate_window))) - 
                     log(1/(min(parameters.muRate_ub,muRate_new + parameters.muRate_window)-max(parameters.muRate_lb, muRate_new - parameters.muRate_window))))
    
    # hastings ratio
    hastingRatio = diff_loglikelihood + diff_logprior + diff_logproposal

    # accept new muRate
    if rand() < exp(hastingRatio) 
        parameters.muRate = muRate_new
        mcmc.logLikelihood += diff_loglikelihood
        mcmc.logPrior += diff_logprior
    end

    return NO_ERROR
end

function moveInfectionRate()
    # update infectionRate
    infectionRate_old = parameters.infectionRate
    infectionRate_new = rand(Uniform(max(parameters.infectionRate_lb, infectionRate_old - parameters.infectionRate_window), min(parameters.infectionRate_ub,infectionRate_old + parameters.infectionRate_window)))

    # logprior ratio new/old
    logprior_phi_old = 0.0
    for i in 1: (data.numCases-1)
        logprior_phi_old += log(pdf(Geometric(parameters.removalRate/(infectionRate_old+parameters.removalRate)),parameters.Child_Vec[i]))
    end

    logprior_phi_new = 0.0
    for i in 1: (data.numCases-1)
        logprior_phi_new += log(pdf(Geometric(parameters.removalRate/(infectionRate_new+parameters.removalRate)),parameters.Child_Vec[i]))
    end

    diff_logprior = logprior_phi_new - logprior_phi_old 
    diff_logprior += (infectionRate_old - infectionRate_new)/parameters.infectionRate_priorMean
    
    # logproposal ratio q(old|new)/q(new|old) = W(old)/W(new) (see moveTheta)
    diff_logproposal = -(log(1/(min(parameters.infectionRate_ub,infectionRate_old + parameters.infectionRate_window)-max(parameters.infectionRate_lb, infectionRate_old - parameters.infectionRate_window))) - 
                     log(1/(min(parameters.infectionRate_ub,infectionRate_new + parameters.infectionRate_window)-max(parameters.infectionRate_lb, infectionRate_new - parameters.infectionRate_window))))
    
    # hastings ratio
    hastingRatio = diff_logprior + diff_logproposal

    # accept new infection rate
    if rand() < exp(hastingRatio)
        parameters.infectionRate = infectionRate_new
        mcmc.logPrior += diff_logprior
    end
    
    return NO_ERROR
end

#Update transmission tree
function moveInfector()     
    # select one individual to update its infector
    # no need to update the first two individuals
    probs = (3:data.numCases)/sum(3:data.numCases)
    if DEBUG == 1
        if length(probs) != (data.numCases - 2)
            error("Error: probs length!")
        end
        if sum(probs) != 1.0
            error("Error: probs sum!")
        end
    end
    individual_update = sample(3:data.numCases, Weights(probs)) 
    
    # randomly select a new infector
    infector_old = Int64(parameters.Net_infID[individual_update])
    infector_new = rand(1:(individual_update-1))

    # update InfTime for the new infector
    InfTime_old = parameters.InfTime[individual_update]
    InfTime_new = data.tempData[infector_new,1] + parameters.InfectionPeriod[infector_new,individual_update] * rand()

    # loglikelihood ratio new/old
    loglike_old = LoglikelihoodSingleEvent(individual_update, infector_old, InfTime_old, parameters.theta, parameters.muRate, parameters.genomeSize)
    loglike_new = LoglikelihoodSingleEvent(individual_update, infector_new, InfTime_new, parameters.theta, parameters.muRate, parameters.genomeSize)
    diff_loglikelihood = loglike_new - loglike_old
 
    # logprior ratio new/old
    if infector_old == infector_new
        latent_time_old = data.tempData[individual_update,1] - InfTime_old
        latent_time_new = data.tempData[individual_update,1] - InfTime_new 
        if DEBUG == 1
            if latent_time_new < 0 || latent_time_old < 0
                error("Error: negative latent time!")
            end
        end

        # check if latent time is 0, if yes, use a small value to calculate logprior to avoid log(0)
        if latent_time_new == 0.0
            logprior_new = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), 1.0e-7)) 
        else    
            logprior_new = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), latent_time_new))
        end

        if latent_time_old == 0.0
            logprior_old = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), 1.0e-7))  
        else
            logprior_old = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), latent_time_old)) 
        end 
        diff_logprior = logprior_new - logprior_old       
    else
        latent_time_old = data.tempData[individual_update,1] - InfTime_old
        latent_time_new = data.tempData[individual_update,1] - InfTime_new 
        if DEBUG == 1
            if latent_time_new < 0 || latent_time_old < 0
                error("Error: negative latent time!")
            end
        end
        # if latent time is 0, use a small value to calculate logprior to avoid log(0)
        # we use Gamma distribution with a large scale parameter to minimize the probability of long incubation period 
        if latent_time_new == 0.0
            logprior_new = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), 1.0e-7)) 
        else    
            logprior_new = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), latent_time_new)) 
        end

        if latent_time_old == 0.0
            logprior_old = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), 1.0e-7)) 
        else
            logprior_old = log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), latent_time_old)) 
        end 
        diff_logprior = logprior_new - logprior_old
     
        diff_logprior += log(parameters.ContactProb[individual_update,infector_new]) - log(parameters.ContactProb[individual_update,infector_old])   
        diff_logprior += log(pdf(Geometric(parameters.removalRate/(parameters.infectionRate+parameters.removalRate)),parameters.Child_Vec[infector_new]+1)) +
                     log(pdf(Geometric(parameters.removalRate/(parameters.infectionRate+parameters.removalRate)),parameters.Child_Vec[infector_old]-1)) -
                     log(pdf(Geometric(parameters.removalRate/(parameters.infectionRate+parameters.removalRate)),parameters.Child_Vec[infector_old])) -
                     log(pdf(Geometric(parameters.removalRate/(parameters.infectionRate+parameters.removalRate)),parameters.Child_Vec[infector_new]))  
    end

    # the latent-period prior is a Gamma density truncated to the window allowed by the infector,
    # so its normalising constant changes with the infector (zero when the infector is unchanged)
    diff_logprior += latentLogMass(infector_old, individual_update) -
                     latentLogMass(infector_new, individual_update)
    # proposal ratio: the infection time is drawn uniformly on the window of the proposed infector,
    # so q(old|new)/q(new|old) = W(new)/W(old); the selection probabilities of the
    # individual and of the infector cancel
    diff_logproposal = log(parameters.InfectionPeriod[infector_new,individual_update]) -
                       log(parameters.InfectionPeriod[infector_old,individual_update])

    # hastings ratio
    hastingRatio = diff_loglikelihood + diff_logprior + diff_logproposal

    # accept new infector
    if rand() < exp(hastingRatio)
        # update loglikelihood, logprior
        mcmc.logLikelihood += diff_loglikelihood
        mcmc.logPrior += diff_logprior
        # update Net_infID, InfTime, Child_Vec
        parameters.Net_infID[individual_update] = infector_new
        parameters.InfTime[individual_update] = InfTime_new
        parameters.Child_Vec[infector_old] -= 1
        parameters.Child_Vec[infector_new] += 1           
        if DEBUG == 1
            if sum(parameters.Child_Vec) != (data.numCases - 1)
                println("children vector ", parameters.Child_Vec)
                error("Error: children vector!")
            end

            for j in 1:data.numCases
                x = count(i->(i==j), parameters.Net_infID[2:end])
                if x != parameters.Child_Vec[j]
                    println("children vector ", parameters.Child_Vec)
                    error("Error: children vector!")
                end
            end
        end    
    end
                     
    return NO_ERROR
end

# Update the infection time of one individual with its infector held fixed
function moveInfTime()
    # select one individual with the same probabilities as in moveInfector
    probs = (3:data.numCases)/sum(3:data.numCases)
    j = sample(3:data.numCases, Weights(probs))
    i = Int64(parameters.Net_infID[j])

    # random walk on the infection time: step = scale * W * U(-1,1), where W is the width of the
    # window in which i can infect j and scale is drawn from a fixed set. W and scale do not depend
    # on the current time, so the proposal is symmetric and no proposal ratio is needed.
    # a proposal outside the window [a, a + W] is rejected.
    a = data.tempData[i,1]; w = parameters.InfectionPeriod[i,j]
    scale = (0.5, 0.05, 0.005)[rand(1:3)]
    t_old = parameters.InfTime[j]
    t_new = t_old + scale*w*(2*rand()-1)
    (t_new < a || t_new > a + w) && return NO_ERROR

    # loglikelihood ratio new/old: only the pair (i, j) depends on the infection time of j
    diff_loglikelihood = LoglikelihoodSingleEvent(j, i, t_new, parameters.theta, parameters.muRate, parameters.genomeSize) -
                         LoglikelihoodSingleEvent(j, i, t_old, parameters.theta, parameters.muRate, parameters.genomeSize)

    # logprior ratio new/old: latent-period Gamma density; the normalising constant, the contact
    # probability and the offspring-number terms cancel because the infector does not change
    diff_logprior = latentLogPrior(data.tempData[j,1] - t_new) - latentLogPrior(data.tempData[j,1] - t_old)

    # accept new infection time
    if rand() < exp(diff_loglikelihood + diff_logprior)
        mcmc.logLikelihood += diff_loglikelihood
        mcmc.logPrior += diff_logprior
        parameters.InfTime[j] = t_new
    end
    return NO_ERROR
end

function mcmcAlgorithm(outputfile::String, infTime_move_prob::Float64)
    # initial loglikelihood
    mcmc.logLikelihood = Loglikelihood(parameters.theta, parameters.muRate, parameters.Net_infID, parameters.genomeSize,parameters.InfTime)
    
    # initial logprior
    # (the theta prior is left out when theta is fixed)
    mcmc.logPrior = (thetaFixed() ? 0.0 : logpdf(Exponential(parameters.theta_priorMean), parameters.theta)) + logpdf(Exponential(parameters.muRate_priorMean), parameters.muRate) + logpdf(Exponential(parameters.infectionRate_priorMean), parameters.infectionRate)
    # offspring-number prior with the same Geometric parameter as in moveInfectionRate and moveInfector
    for k in 1:(data.numCases-1)
        mcmc.logPrior += log(pdf(Geometric(parameters.removalRate/(parameters.infectionRate+parameters.removalRate)),count(i->(i== k), parameters.Net_infID[2:end])))
    end

    for j in 2:data.numCases
        infID = parameters.Net_infID[j]
        latent_time = data.tempData[j,1] - parameters.InfTime[j]        
        if DEBUG == 1
            if latent_time < 0
                error("Error: negative latent time!")
            end
        end
        # if latent_time == 0.0, we use a small value 1.0e-7 to calculate the logprior to avoid log(0)
        # the Gamma density is normalised on the latent-period window allowed by the infector (latentLogMass)
        if(latent_time == 0.0)
            mcmc.logPrior += log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), 1.0e-7)) - latentLogMass(infID, j) + log(parameters.ContactProb[infID,j])
        else
            mcmc.logPrior += log(pdf(Gamma(parameters.latent_priorMean*parameters.latent_gamma_beta,1/parameters.latent_gamma_beta), latent_time)) - latentLogMass(infID, j) + log(parameters.ContactProb[infID,j])
        end    
    end

    for round in 1:mcmc.numIter       
        r_random = rand()    
        if r_random <= 0.1
            moveTheta()
        elseif r_random >0.1 && r_random <=0.2
            moveMutationRate()    
        elseif r_random >0.2 && r_random <=0.3
            moveInfectionRate()
        elseif infTime_move_prob > 0 && rand() < infTime_move_prob
            # a share infTime_move_prob of the remaining iterations updates one infection time only
            moveInfTime()
        else
            moveInfector()
        end  

        if round == 1 || (round > mcmc.burnIn && round%mcmc.thin == 0)
            println("...... Iteration ",round,": Loglikelihood ",trunc(mcmc.logLikelihood,digits=2),", theta ",parameters.theta,", mu ",parameters.muRate,", inf_rate ",parameters.infectionRate)
            CSV.write(outputfile,DataFrame(reshape(append!([string(round)],map(string,[mcmc.logLikelihood,mcmc.logPrior,parameters.theta,parameters.muRate,parameters.infectionRate]),data.caseID[parameters.Net_infID],string.(parameters.InfTime)), 1, :), :auto),append=true)
        end
    end

    return NO_ERROR
end

# Optional settings (defaults in brackets):
#   theta_lb, theta_ub, theta_priorMean [0.0, 1E-3, 5E-6]: range and prior mean of theta
#   fix_theta [false]: hold theta at 0 (no within-host diversity)
#   muRate_lb, muRate_ub, muRate_priorMean [3E-7, 1E-6, 5E-7]: range and prior mean of the mutation rate
#   window_frac [0.1]: proposal window of theta and the mutation rate, as a fraction of their range
#   init_infector ["snp"]: initial infectors, "snp" (minimum SNP difference) or "random"
#   infTime_move_prob [0.3]: share of the infector-move iterations that update one infection time only (0 = never)
function transNetworkInference(; tempfile::String, SNPfile::String, Contactfile::String, genomeSize::Int64, itr_MCMC::Int64, burn_in::Int64, subsample::Int64, outputfile::String="",
                               theta_lb::Float64=0.0, theta_ub::Float64=1E-3, theta_priorMean::Float64=5E-6, fix_theta::Bool=false,
                               muRate_lb::Float64=3E-7, muRate_ub::Float64=1E-6, muRate_priorMean::Float64=5E-7,
                               window_frac::Float64=0.1, init_infector::String="snp", infTime_move_prob::Float64=0.3)
    isfinite(infTime_move_prob) && 0 <= infTime_move_prob < 1 || error("Error: infTime_move_prob must be in [0, 1)!")
    # read temporal Data
    x = DataFrame(CSV.File(tempfile))    
    global data = caseData(size(x,1))  #create an instance of caseData
    data.caseID = string.(x[:,1])
    data.tempData[:,1:2] = float(Array(x[:,2:3]))
    
    if (data.numCases != length(unique(data.caseID)))
        error("duplicate ID labels!")
    end
    if issorted(data.tempData[:,1]) == false
        error("Error: temporal data not sorted by infectious date!")
    end
    if minimum(data.tempData[:,2] - data.tempData[:,1]) < 0
        error("Error: removal time earlier than infectious time!")
    end
    println("...... Reading temporal data of ",data.numCases," cases ........ completed!")

    # SNP Difference Data
    x = Array(DataFrame(CSV.File(SNPfile)))
    data.SNPData = float(x)
    if (size(data.SNPData,1) != data.numCases) || (size(data.SNPData,2) != data.numCases)
        error("Error: SNP difference matrix size incorrect!")
    end
    if issymmetric(data.SNPData) == false
        error("Error: SNP difference matrix not symmetric!")
    end
    println("...... Reading SNP difference data ............... completed!")

    # network information
    if(!isempty(Contactfile))
        data.contactData = float(Array(DataFrame(CSV.File(Contactfile))))
        println("...... Reading contact data ..................... completed!")
    else
        println("...... No contact data provided!")
    end

    Initialization(genomeSize=genomeSize, itr_MCMC=itr_MCMC, burn_in=burn_in, subsample=subsample,
                   theta_lb=theta_lb, theta_ub=theta_ub, theta_priorMean=theta_priorMean, fix_theta=fix_theta,
                   muRate_lb=muRate_lb, muRate_ub=muRate_ub, muRate_priorMean=muRate_priorMean,
                   window_frac=window_frac, init_infector=init_infector)
    # the infector of case 2 is always case 1 and no move updates its infection time, so it is set
    # to the midpoint of its window; independent chains then share the same value
    parameters.InfTime[2] = data.tempData[1,1] + parameters.InfectionPeriod[1,2] / 2
    println("...... Initialization ............................ completed!\n")

    # output File
    outputfile = isempty(outputfile) ? "parameter_bestnet.csv" : outputfile
    CSV.write(outputfile,DataFrame(reshape(append!(["iteration","logLikelihood","logPrior","theta","mutation_rate","infection_rate"],data.caseID, data.caseID .* "_InfTime"), 1, :), :auto),writeheader = false)

    # run MCMC
    mcmcAlgorithm(outputfile, infTime_move_prob)

    return "The MCMC is completed!"
end


