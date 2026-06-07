from WMCore.Configuration import Configuration
config = Configuration()

config.section_('General')
config.General.transferOutputs = True
config.General.requestName = 'Official_MC_DimuonEff_for_Rho_V2'

config.section_('JobType')
config.JobType.psetName = '../Official_MC_J_Pythia_Run3_miniAOD.py'
config.JobType.pluginName = 'Analysis'
config.JobType.outputFiles = ['mymultilep.root']
config.JobType.allowUndistributedCMSSW = True

config.section_('Data')

config.Data.inputDataset = '/Jpsito2Mu_JpsiPT8_TuneCP5_13p6TeV_pythia8/Run3Summer22EEMiniAODv3-MUO_POG_124X_mcRun3_2022_realistic_postEE_v1-v2/MINIAODSIM'
config.Data.inputDBS = 'global'
config.Data.unitsPerJob = 90
config.Data.splitting = 'LumiBased'
config.Data.outLFNDirBase = '/store/user/zhipeng/Official_MC_DimuonEff_for_Rho_V2/V2'

config.section_('User')
config.section_('Site')
config.Site.storageSite = 'T2_CN_Beijing' 

