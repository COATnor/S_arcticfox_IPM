## Original vs. new setup
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("Results_Original/AF_IPM.rds", 
                                 "ArcticFoxIPM_newSetup.rds"), 
              model.names = c("Original", 
                              "New setup"), 
              model.versions = c("old", "new"),
              plotFolder = "Plots/Comp_newSetup")

## Full initialization
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup.rds",
                                 "ArcticFoxIPM_newSetup_fullInit.rds"), 
              model.names = c("Sparsely initialized", 
                              "Fully initialized"), 
              plotFolder = "Plots/Comp_fullInit")

## Full initialization
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup_fullInit.rds",
                                 "ArcticFoxIPM_newSetup_ImmT_tNormal.rds",
                                 "ArcticFoxIPM_newSetup_ImmT_logNormal.rds"), 
              model.names = c("Normal (original)", 
                              "0-truncated Normal",
                              "LogNormal"), 
              plotFolder = "Plots/Comp_ImmModel")

## Stochasticity layers in immigration model
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup_ImmT_tNormal.rds",
                                 "ArcticFoxIPM_newSetup_ImmT_tNormal2.rds"), 
              model.names = c("tNormal-Poisson (original)", 
                              "tNormal-round"), 
              plotFolder = "Plots/Comp_ImmModel2")

## Locally formatted data
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup_ImmT_tNormal2.rds",
                                 "ArcticFoxIPM_newSetup_localData.rds",
                                 "ArcticFoxIPM_newSetup_localData2.rds"), 
              model.names = c("Original input data", 
                              "Reassembled input data",
                              "Reassembled input data, CMR fix"), 
              plotFolder = "Plots/Comp_InputData")
