rversion = gsub('R version (.*) (.*)','\\1',sessionInfo()$R.version$version.string)
lib.dir = paste0('Rlib_',rversion)

cran.packages = c('DT',
             'data.table',
             'dplyr',
             'readr',
             'ggplot2',
             'rlang',
             'crosstalk',
             'htmlwidgets',
             'tidyr',
             'tidyselect',
             'janitor',
             'plotly',
             'snakecase')

dir.create(lib.dir, showWarnings = TRUE)

print(rownames(installed.packages(lib.loc = lib.dir)))
b = !(cran.packages %in% rownames(installed.packages(lib.loc = lib.dir)))

cat('lib.path: "',lib.dir,'"\n', file = "config.yaml")
if(all(!b))
  stop('All cran.packages installed already. Exit')

cat(paste0(">> Installing packages to \'",lib.dir,"\'\n"), cran.packages[b])
install.packages(cran.packages[b], lib = lib.dir, Ncpus = 4)


# for(pkg0 in cran.packages[b])
#   cat(paste0('install.packages(\"',pkg0,'\", lib = \'./Rlib/\', Ncpus = 4)'),'\n')
