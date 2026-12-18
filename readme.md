# In vitro kinetics of E. coli and V. natriegens enzymes

This repo contains the code and raw data necessary to replicate the in vitro
kcat measurements of enolase (ENO) and glucose-6-phosphate dehydrogenase (ZWF)
that was purified from E. coli and V. natriegens. See the paper by Wilken et al.,
*Multi-omic data fusion reveals the in vivo apparent enzyme turnover
numbers of Vibrio natriegens at the genome-scale*, for more details.

Run `eno.jl` for the kinetics of ENO, and `zwf.jl` for the kinetics of ZWF. The
repo uses the Julia language, and the packages required to run the scripts are
documented in the environment file `Project.toml`. Simply activate the
environment with `] activate .` within Julia, and then the scripts will
function. Each script is self documented, and outputs the kcat values of each enzyme.
