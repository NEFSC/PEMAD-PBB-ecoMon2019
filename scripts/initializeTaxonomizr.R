"
This script will inititalize and download the 
taxonomizr database that can associate NCBI
accessions to their taxonomy
"

if (!requireNamespace("taxonomizr")){
    install.packages("taxonomizr", repos='http://cran.us.r-project.org')
}
library(taxonomizr)

prepareDatabase('resources/accessionTaxa.sql')

