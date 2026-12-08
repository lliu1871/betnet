# Bayesian Estimation of Transmission NETworks (betnet v2.1)
This Julia package implements a Bayesian model for reconstructing transmission networks in infectious diseases by integrating genomic and temporal data.

## Updates
1. Infector update (`moveInfector`)
2. Proposal ratio for θ, μ and the infection rate
3. Initial `logPrior`
4. New update for one infection time (`moveInfTime`)


These updates do not change the model results, but they can improve MCMC convergence.

## Installation
### Local installation
1. Download the package from GitHub
2. In the package mode, run "dev path-to-betnet" to add the package in Julia.

### Installation from Github
In the package mode, run "add https://github.com/lliu1871/betnet" to add the package in Julia.

### Global installation (unavailable)
In the package mode, run "add betnet" to add the package in Julia.

## How to run the program
The input datasets time_real_data.csv (temporal data) and SNP_real_data.csv (SNP distances) are available in the folder "data". To analyze the datasets, run the following Julia code

1. In Julia

```{code}
    using betnet
    
    #Load the temporal and Genomic Data
    @time transNetworkInference(tempfile="./data/time_real_data.csv",SNPfile="./data/SNP_real_data.csv",Contactfile="",genomeSize=4411532, itr_MCMC=1000000, burn_in=0, subsample=1000, outputfile="parameter_betnet_69.csv")
    
    # simulation data with/without contact network
    @time transNetworkInference(tempfile="./data/TemporalData1_100.csv",SNPfile="./data/SNP1_100.csv",Contactfile="",genomeSize=1000000, itr_MCMC=1000000, burn_in=0,subsample=1000, outputfile="parameter_betnet_nonet.csv")
    
    @time transNetworkInference(tempfile="./data/TemporalData1_100.csv",SNPfile="./data/SNP1_100.csv",Contactfile="./data/ContactProb1_100.csv",genomeSize=1000000, itr_MCMC=1000000, burn_in=0,subsample=1000, outputfile="parameter_betnet_net.csv")
```

2. The binary betnet2.0.jl is in the latest release
```{code}
    chmod +x betnet2.0.jl
    julia betnet2.0.jl --help
    julia betnet2.0.jl -t TemporalData1_100.csv -s SNP1_100.csv -c ContactProb1_100.csv -g 1000000 -i 1000000 -n 1000 -o betnet_output.csv
```

## Output
In the MCMC output file, the first row contains columns called "iteration",	"logLikelihood", "logPrior", "theta", "mutation_rate", "infection_rate", and each remaining column corresponds to one individual in your dataset. Inside each column, the value = ID of the inferred infector at that MCMC iteration. Since this varies by iteration, you can compute the  posterior probability that A infected B and thereafter find the most likely infector of each case.
The MCMC output can be summarized by the function summary_betnet in the package [transNetwork](https://github.com/lliu1871/transNetwork).

## Important note
1. An accurate estimate of the mutation rate is essential for identifying direct transmissions. If an appropriate range of the mutation rate is available, it can be used to define the lower bound (parameters.muRate_lb) and upper bound (parameters.muRate_ub) of the mutation rate in betnet2.0.jl.

## Resources
- Simulation: The R package [transNetwork](https://github.com/lliu1871/transNetwork) provide a unified framework for simulating, summarizing, and visualizing infectious disease transmission networks using genomic and epidemiological data.
- Support: We use GitHub for the development of the Julia package Distributions itself. For support and questions, please use the Julia Discourse forum. Also, for casual conversation and quick questions, there are the channels #helpdesk and #statistics in the official Julia chat (https://julialang.slack.com). To get an invitation, please visit https://julialang.org/slack/.

## Contributing
### Workflow with Git and GitHub
To contribute to the package, fork the repository on GitHub, clone it and make modifications on a new branch, do not commit modifications on master. Once your changes are made, push them on your fork and create the Pull Request on the main repository.

### Citation
Xu, J., Hu, H., Ellison, G., Yu, L., Whalen, C.C., Liu, L. Bayesian estimation of transmission networks for infectious diseases. J. Math. Biol. 2025, 90(29) [DOI link](https://doi.org/10.1007/s00285-025-02193-1).

Xu, J., Kim, J., Ji, P., Yu, L., Whalen, C.C., Liu, L. A Bayesian framework for the network analysis of transmission dynamics in infectious disease. J Mol Evol 2026. https://doi.org/10.1007/s00239-026-10303-w  


