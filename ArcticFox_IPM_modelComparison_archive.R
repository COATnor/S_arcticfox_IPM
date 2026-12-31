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

## Updated data (COAT database)
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup_ImmT_tNormal2.rds",
                                 "ArcticFoxIPM_newSetup_localData2.rds",
                                 "ArcticFoxIPM_newSetup_COATData.rds"), 
              model.names = c("Original input data", 
                              "Reassembled input data",
                              "Updated input data (COAT)"), 
              plotFolder = "Plots/Comp_InputDataCOAT")

## Updated data (COAT database, until 2024)
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup_ImmT_tNormal2.rds",
                                 "ArcticFoxIPM_newSetup_COATData_t2019.rds",
                                 "ArcticFoxIPM_newSetup_COATData_t2024.rds"), 
              model.names = c("Original input data", 
                              "COAT data until 2019",
                              "COAT data until 2024"), 
              plotFolder = "Plots/Comp_DataCOAT2024")

## Updated data, independent models (COAT database, until 2024)
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIMs_newSetup_COATData_t2024.rds",
                                 "ArcticFoxIMs2_newSetup_COATData_t2024.rds",
                                 "ArcticFoxIPM_newSetup_COATData_t2024.rds"), 
              model.names = c("Independent, S0-rho link", 
                              "Independent",
                              "Integrated"), 
              plotFolder = "Plots/Comp_DataCOAT2024_IndepVSIntegr")

## Updated model & data (COAT database)
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("Results_Original/AF_IPM.rds",
                                 "ArcticFoxIPM_newSetup_ImmT_tNormal2.rds",
                                 "ArcticFoxIPM_newSetup_COATData_t2024.rds"), 
              model.names = c("Original fit",
                              "Revised model & original data",
                              "Revised model & updated data"), 
              model.versions = c("old", "new", "new"),
              plotFolder = "Plots/Comp_Revision")

