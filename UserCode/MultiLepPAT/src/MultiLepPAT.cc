// -*- C++ -*-
//
// Package:    MultiLepPAT
// Class:      MultiLepPAT
// 

/**\class MultiLepPAT MultiLepPAT.cc myAnalyzers/MultiLepPAT/src/MultiLepPAT.cc
*/
//
// Original Author:  
//
//

// system include files
#include <memory>
#include "TLorentzVector.h"
// user include files
#include "../interface/MultiLepPAT.h"
#include "../interface/VertexReProducer.h"

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Common/interface/TriggerNames.h"

#include "CommonTools/Statistics/interface/ChiSquaredProbability.h"
#include "CommonTools/UtilAlgos/interface/TFileService.h"

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/L1GlobalTrigger/interface/L1GlobalTriggerReadoutRecord.h"
#include "DataFormats/Common/interface/TriggerResults.h"
#include "DataFormats/L1GlobalTrigger/interface/L1GtFdlWord.h"
#include "DataFormats/Candidate/interface/VertexCompositeCandidate.h"
#include "DataFormats/Common/interface/RefToBase.h"
#include "DataFormats/Candidate/interface/ShallowCloneCandidate.h"
#include "DataFormats/Candidate/interface/CandMatchMap.h"
#include "DataFormats/Math/interface/Error.h"
#include "DataFormats/Math/interface/LorentzVector.h"
#include "DataFormats/Math/interface/Point3D.h"
#include "DataFormats/Math/interface/Vector3D.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/PatCandidates/interface/GenericParticle.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/TrackReco/interface/DeDxData.h"
#include "DataFormats/Math/interface/Point3D.h"
#include "DataFormats/GeometryCommonDetAlgo/interface/DeepCopyPointer.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/CLHEP/interface/AlgebraicObjects.h"
#include "DataFormats/CLHEP/interface/Migration.h"

#include "RecoVertex/KinematicFitPrimitives/interface/MultiTrackKinematicConstraint.h"
#include "RecoVertex/KinematicFit/interface/KinematicConstrainedVertexFitter.h"
#include "RecoVertex/AdaptiveVertexFit/interface/AdaptiveVertexFitter.h"
#include "RecoVertex/KinematicFit/interface/TwoTrackMassKinematicConstraint.h"
#include "RecoVertex/VertexTools/interface/VertexDistanceXY.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"

#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"

#include "MagneticField/Engine/interface/MagneticField.h"

//////////This is necessary for lumicalc///////
#include "DataFormats/Luminosity/interface/LumiSummary.h"
#include "DataFormats/Luminosity/interface/LumiDetails.h"
#include "FWCore/Framework/interface/LuminosityBlock.h"
#include "RecoLuminosity/LumiProducer/interface/LumiCorrectionParam.h"
#include "RecoLuminosity/LumiProducer/interface/LumiCorrectionParamRcd.h"

#include "PhysicsTools/RecoUtils/interface/CheckHitPattern.h"

#include "TFile.h"
#include "TTree.h"
#include "TVector3.h"

#include <vector>
#include <utility>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>

#include "DataFormats/MuonReco/interface/MuonSelectors.h"

#include "CLHEP/Matrix/Vector.h"
#include "CLHEP/Matrix/Matrix.h"
#include "CLHEP/Matrix/SymMatrix.h"


#include "TrackingTools/IPTools/interface/IPTools.h"

//added by zhenhu for MuonID
#include "../data/TMVAClassification_BDT.class.C"

//about photon
#include "DataFormats/EgammaCandidates/interface/PhotonFwd.h"
#include "DataFormats/EgammaCandidates/interface/Photon.h"
#include "DataFormats/EgammaCandidates/interface/Conversion.h"
#include "DataFormats/PatCandidates/interface/CompositeCandidate.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidate.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include <boost/foreach.hpp>

#include "DataFormats/PatCandidates/interface/TriggerObjectStandAlone.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h" // xining MINIAOD
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"    // xining MINIAOD

//
// constants, enums and typedefs
//

typedef math::Error < 3 >::type CovarianceMatrix;
typedef ROOT::Math::SVector<double, 3> SVector3;
typedef ROOT::Math::SMatrix<double, 3, 3, ROOT::Math::MatRepSym<double, 3> > SMatrixSym3D;

// constructors and destructor
MultiLepPAT::MultiLepPAT(const edm::ParameterSet & iConfig)
	:hlTriggerResults_(iConfig.getUntrackedParameter < edm::InputTag > ("HLTriggerResults",edm::InputTag("TriggerResults::HLT"))),
	inputGEN_(iConfig.getUntrackedParameter < edm::InputTag > ("inputGEN", edm::InputTag("genParticles"))),
	magneticFieldToken_(esConsumes<MagneticField, IdealMagneticFieldRecord>()),
	theTTBuilderToken_(esConsumes<TransientTrackBuilder, TransientTrackRecord>(edm::ESInputTag("", "TransientTrackBuilder"))),
	vtxSample(iConfig.getUntrackedParameter < std::string > ("VtxSample", std::string("offlinePrimaryVertices"))),
	doMC(iConfig.getUntrackedParameter < bool > ("DoMonteCarloTree", false)),
	//doMC(iConfig.getUntrackedParameter < bool > ("DoMonteCarloTree", true)),
	MCParticle(iConfig.getUntrackedParameter < int >("MonteCarloParticleId", 20443)),   // 20443 X, 100443 Psi(2S), 9120443  // X from B
	doJPsiMassCost(iConfig.getUntrackedParameter < bool > ("DoJPsiMassConstraint")),
	MuPixHits_c(iConfig.getUntrackedParameter < int >("MinNumMuPixHits", 0)),
	MuSiHits_c(iConfig.getUntrackedParameter < int >("MinNumMuSiHits", 0)),
	MuNormChi_c(iConfig.getUntrackedParameter < double >("MaxMuNormChi2", 1000)),
	MuD0_c(iConfig.getUntrackedParameter < double >("MaxMuD0", 1000)),
	JMaxM_c(iConfig.getUntrackedParameter < double >("MaxJPsiMass", 4)),
	JMinM_c(iConfig.getUntrackedParameter < double >("MinJPsiMass", 2.2)),
	PiSiHits_c(iConfig.getUntrackedParameter < int >("MinNumTrSiHits", 0)),
	MuPt_c(iConfig.getUntrackedParameter < double >("MinMuPt", 0)),
	JPiPiDR_c(iConfig.getUntrackedParameter < double >("JPsiKKKMaxDR", 1)),
	XPiPiDR_c(iConfig.getUntrackedParameter < double >("XCandPiPiMaxDR", 1.1)),
	UseXDr_c(iConfig.getUntrackedParameter < bool > ("UseXDr", false)),
	JPiPiMax_c(iConfig.getUntrackedParameter < double >("JPsiKKKMaxMass", 50)),
	JPiPiMin_c(iConfig.getUntrackedParameter < double >("JPsiKKKMinMass", 0)),
	resolveAmbiguity_(iConfig.getUntrackedParameter < bool > ("resolvePileUpAmbiguity", true)),
	addXlessPrimaryVertex_(iConfig.getUntrackedParameter < bool > ("addXlessPrimaryVertex", true)),
	TriggersForJpsi_(iConfig.getUntrackedParameter < std::vector < std::string > >("TriggersForJpsi")),
	FiltersForJpsi_(iConfig.getUntrackedParameter < std::vector < std::string > >("FiltersForJpsi")),
	TriggersForUpsilon_(iConfig.getUntrackedParameter < std::vector < std::string > >("TriggersForUpsilon")),
	FiltersForUpsilon_(iConfig.getUntrackedParameter < std::vector < std::string > >("FiltersForUpsilon")),
	Debug_(iConfig.getUntrackedParameter < bool > ("Debug_Output", false)),
	Chi_Track_(iConfig.getUntrackedParameter < double >("Chi2NDF_Track", 10)),
	X_One_Tree_(0),

	runNum(0), evtNum(0), lumiNum(0),  nGoodPrimVtx(0),
	trigRes(0), trigNames(0), L1TT(0), MatchTriggerNames(0), 

	priVtxX(0), priVtxY(0), priVtxZ(0), priVtxXE(0), priVtxYE(0), priVtxZE(0), priVtxChiNorm(0), priVtxChi(0), priVtxCL(0), 
	PriVtxXCorrX(0), PriVtxXCorrY(0), PriVtxXCorrZ(0), 
	PriVtxXCorrEX(0), PriVtxXCorrEY(0), PriVtxXCorrEZ(0), PriVtxXCorrC2(0), PriVtxXCorrCL(0), 

	nMu(0), 
	muPx(0), muPy(0), muPz(0), muD0(0), muD0E(0), muDz(0), muChi2(0), muGlChi2(0), mufHits(0),  
	muFirstBarrel(0), muFirstEndCap(0), muDzVtx(0), muDxyVtx(0),  
	muNDF(0), muGlNDF(0), muPhits(0), muShits(0), muGlMuHits(0), muType(0), muQual(0), 
	muTrack(0), muCharge(0), muIsoratio(0), muIsGoodLooseMuon(0), muIsGoodLooseMuonNew(0), 
	muIsGoodSoftMuonNewIlse(0), muIsGoodSoftMuonNewIlseMod(0), muIsGoodTightMuon(0), muIsJpsiTrigMatch(0), muIsUpsTrigMatch(0), munMatchedSeg(0), 
	//added by yik for pat muon id
	muIsPatLooseMuon(0), muIsPatTightMuon(0), muIsPatSoftMuon(0), muIsPatMediumMuon(0),
	muUpsVrtxMatch(0), muL3TriggerMatch(0),  //for Maksat trigger match
	//added by zhenhu for MuonID
	muMVAMuonID(0), musegmentCompatibility(0), 
	//for stoyan slope pull
	mupulldXdZ_pos_noArb(0), mupulldYdZ_pos_noArb(0),
	mupulldXdZ_pos_ArbDef(0),mupulldYdZ_pos_ArbDef(0),
	mupulldXdZ_pos_ArbST(0),mupulldYdZ_pos_ArbST(0),
	mupulldXdZ_pos_noArb_any(0),mupulldYdZ_pos_noArb_any(0),

	nMyFourMuon(0), MyFourMuonTrigMatch(0), MyFourMuonMass(0), MyFourMuonMassErr(0), MyFourMuonVtxCL(0), 
	MyFourMuonVtxC2(0), MyFourMuonPx(0), MyFourMuonPy(0), MyFourMuonPz(0), MyFourMuonCTau(0), MyFourMuonCTauErr(0), 
	//////////New vars//////
	My1234Mass(0), My1324Mass(0), My1423Mass(0), 
	My1234JpsiDisXY(0), My1324JpsiDisXY(0), My1423JpsiDisXY(0), My1234JpsiDisZ(0), My1324JpsiDisZ(0), My1423JpsiDisZ(0), 
	MyHitBeforeVrtx(0), MyMissAfterVrtx(0), MyJpsi1HitsBeforeMu12(0), MyJpsi1MissAfterMu12(0), MyJpsi2HitsBeforeMu34(0), 
	MyJpsi2MissAfterMu34(0), MyJpsi3HitsBeforeMu13(0), MyJpsi3MissAfterMu13(0), MyJpsi4HitsBeforeMu24(0), MyJpsi4MissAfterMu24(0), 
	MyJpsi5HitsBeforeMu14(0), MyJpsi5MissAfterMu14(0), MyJpsi6HitsBeforeMu23(0), MyJpsi6MissAfterMu23(0), MyFourMuonChg(0), 
	MyJpsi1CTau_Mu12(0), MyJpsi1CTauErr_Mu12(0), MyJpsi1ChiProb_Mu12(0), MyJpsi2CTau_Mu34(0), MyJpsi2CTauErr_Mu34(0), 
	MyJpsi2ChiProb_Mu34(0), MyJpsi3CTau_Mu13(0), MyJpsi3CTauErr_Mu13(0), MyJpsi3ChiProb_Mu13(0), MyJpsi4CTau_Mu24(0), 
	MyJpsi4CTauErr_Mu24(0), MyJpsi4ChiProb_Mu24(0), MyJpsi5CTau_Mu14(0), MyJpsi5CTauErr_Mu14(0), MyJpsi5ChiProb_Mu14(0), 
	MyJpsi6CTau_Mu23(0), MyJpsi6CTauErr_Mu23(0), MyJpsi6ChiProb_Mu23(0), 

	MyJpsi1Mass_Mu12(0), MyJpsi2Mass_Mu34(0), MyJpsi3Mass_Mu13(0), MyJpsi4Mass_Mu24(0), MyJpsi5Mass_Mu14(0), MyJpsi6Mass_Mu23(0), 
	MyJpsi1MassErr_Mu12(0), MyJpsi2MassErr_Mu34(0), MyJpsi3MassErr_Mu13(0), MyJpsi4MassErr_Mu24(0), MyJpsi5MassErr_Mu14(0), 
	MyJpsi6MassErr_Mu23(0), 

	//added by yik, for a mupmum pair only
	nmumuonly(0), 
	mumuonlyMass(0), mumuonlyMassErr(0), mumuonlyVtxCL(0), mumuonlyPx(0), mumuonlyPy(0), mumuonlyPz(0), 
	mumuonlymu1Idx(0), mumuonlymu2Idx(0), mumuonlyctau(0), mumuonlyctauerr(0), mumuonlymuoverlapped(0), mumuonlyChg(0), 
	mumuonlynsharedSeg(0), 
	//added by yik end    
	mybxlumicorr(0), myrawbxlumi(0), 
	////////////////////////  
	MyFourMuonMu1Idx(0), MyFourMuonMu2Idx(0), MyFourMuonMu3Idx(0), MyFourMuonMu4Idx(0), 
	MyFourMuonMu4Px(0), MyFourMuonMu4Py(0), MyFourMuonMu4Pz(0), MyFourMuonMu4fChi2(0), 
	MyFourMuonMu3Px(0), MyFourMuonMu3Py(0), MyFourMuonMu3Pz(0), MyFourMuonMu3fChi2(0), 
	MyFourMuonMu2Px(0), MyFourMuonMu2Py(0), MyFourMuonMu2Pz(0), MyFourMuonMu2fChi2(0), 
	MyFourMuonMu1Px(0), MyFourMuonMu1Py(0), MyFourMuonMu1Pz(0), MyFourMuonMu1fChi2(0), 
	MyFourMuonMu4fNDF(0), MyFourMuonMu3fNDF(0), MyFourMuonMu2fNDF(0), MyFourMuonMu1fNDF(0), 
	MyFourMuonDecayVtxX(0), MyFourMuonDecayVtxY(0), MyFourMuonDecayVtxZ(0), 
	MyFourMuonDecayVtxXE(0), MyFourMuonDecayVtxYE(0), MyFourMuonDecayVtxZE(0), 
	MyFourMuoncosAlpha(0), MyFourMuonFLSig(0), MyFourMuonrVtxMag2D(0), MyFourMuonsigmaRvtxMag2D(0), 
	MyFourMuonTrkIsoOverFourMuSumpt(0), MyFourMuonTrkIsoOverFourMuVectpt(0), 
	MyFourMuonOverlap12(0), MyFourMuonOverlap13(0), MyFourMuonOverlap14(0), MyFourMuonOverlap23(0), MyFourMuonOverlap24(0), 
	MyFourMuonOverlap34(0), MyFourMuonSharedSeg12(0), MyFourMuonSharedSeg13(0), MyFourMuonSharedSeg14(0), 
	MyFourMuonSharedSeg23(0), MyFourMuonSharedSeg24(0), MyFourMuonSharedSeg34(0),
	//photon block
	//new mass contraint block  to be chekced by zhang
	mymass1234JJ(0), mymass1234YY(0), mymass1234psi2spsi2s(0), mymass1234psi2sJ(0), mymass1234YJ(0), mymass1234Ypsi2s(0), mymass1234Y12mumu(0), mymass1234Y34mumu(0), mymass1234J12mumu(0), mymass1234J34mumu(0), mymass1324JJ(0),  mymass1324YY(0),  mymass1324psi2spsi2s(0), mymass1324psi2sJ(0), mymass1324YJ(0), mymass1324Ypsi2s(0), mymass1324Y13mumu(0), mymass1324Y24mumu(0), mymass1324J13mumu(0), mymass1324J24mumu(0), mymass1423JJ(0),  mymass1423YY(0),  mymass1423psi2spsi2s(0), mymass1423psi2sJ(0), mymass1423YJ(0), mymass1423Ypsi2s(0), mymass1423Y14mumu(0), mymass1423Y23mumu(0), mymass1423J14mumu(0), mymass1423J23mumu(0),
	myX1JJChiProb(0), myX2JJChiProb(0), myX1YYChiProb(0), myX2YYChiProb(0), myX1psi2spsi2sChiProb(0), myX2psi2spsi2sChiProb(0), myX1psi2sJChiProb(0), myX2psi2sJChiProb(0), myX1YJChiProb(0), myX2YJChiProb(0), myX1Ypsi2sChiProb(0), myX2Ypsi2sChiProb(0), myX1Y12mumuChiProb(0), myX2Y12mumuChiProb(0), myX1Y34mumuChiProb(0), myX2Y34mumuChiProb(0), myX1J12mumuChiProb(0), myX2J12mumuChiProb(0), myX1J34mumuChiProb(0), myX2J34mumuChiProb(0), myX3JJChiProb(0), myX4JJChiProb(0), myX3YYChiProb(0), myX4YYChiProb(0), myX3psi2spsi2sChiProb(0), myX4psi2spsi2sChiProb(0), myX3psi2sJChiProb(0), myX4psi2sJChiProb(0), myX3YJChiProb(0), myX4YJChiProb(0), myX3Ypsi2sChiProb(0), myX4Ypsi2sChiProb(0), myX3Y13mumuChiProb(0), myX4Y13mumuChiProb(0), myX3Y24mumuChiProb(0), myX4Y24mumuChiProb(0), myX3J13mumuChiProb(0), myX4J13mumuChiProb(0), myX3J24mumuChiProb(0), myX4J24mumuChiProb(0), myX5JJChiProb(0), myX6JJChiProb(0), myX5YYChiProb(0), myX6YYChiProb(0), myX5psi2spsi2sChiProb(0), myX6psi2spsi2sChiProb(0), myX5psi2sJChiProb(0), myX6psi2sJChiProb(0), myX5YJChiProb(0), myX6YJChiProb(0), myX5Ypsi2sChiProb(0), myX6Ypsi2sChiProb(0), myX5Y14mumuChiProb(0), myX6Y14mumuChiProb(0), myX5Y23mumuChiProb(0), myX6Y23mumuChiProb(0), myX5J14mumuChiProb(0), myX6J14mumuChiProb(0), myX5J23mumuChiProb(0), myX6J23mumuChiProb(0),
   	//new mass contraint block
        //Offical_Pythia_J_MC block
        Offical_Pythia_J_MC_xPdgId(0),
        Offical_Pythia_J_MC_xPx(0), Offical_Pythia_J_MC_xPy(0),  Offical_Pythia_J_MC_xPz(0), 
        Offical_Pythia_J_MC_xM(0),  Offical_Pythia_J_MC_xChg(0), Offical_Pythia_J_MC_xPhi(0),
        //Offical_Pythia_J_MC_Muon_block
        Offical_Pythia_Muon_PdgId(0),
        Offical_Pythia_Muon_Pt(0), Offical_Pythia_Muon_Eta(0), Offical_Pythia_Muon_Px(0), Offical_Pythia_Muon_Py(0), Offical_Pythia_Muon_Pz(0), 
        Offical_Pythia_Muon_Mass(0), Offical_Pythia_Muon_Charge(0), Offical_Pythia_Muon_Phi(0),
	//JHUMC block
	nxJHUMC(0),
	JHUMC_xPdgId(0), JHUMCDau1PdgId(0), JHUMCDau2PdgId(0),
	JHUMC_xPx(0), JHUMC_xPy(0), JHUMC_xPz(0), JHUMC_xM(0), JHUMC_xChg(0),
	JHUMC_Dau1muPx(0), JHUMC_Dau1muPy(0), JHUMC_Dau1muPz(0), JHUMC_Dau1muM(0), JHUMC_Dau1muChg(0), JHUMC_Dau1muPdgId(0),
	JHUMC_Dau2muPx(0), JHUMC_Dau2muPy(0), JHUMC_Dau2muPz(0), JHUMC_Dau2muM(0), JHUMC_Dau2muChg(0), JHUMC_Dau2muPdgId(0),
	//JHUMC block
	//Jingqing Zhang added
	//JJ
	my4muVtxCL1234JJ(0),myX1Px1234JJ(0), myX1Py1234JJ(0), myX1Pz1234JJ(0), myX1M1234JJ(0),
	myX2Px1234JJ(0), myX2Py1234JJ(0), myX2Pz1234JJ(0), myX2M1234JJ(0),
	my4muVtxCL1324JJ(0),myX3Px1324JJ(0), myX3Py1324JJ(0), myX3Pz1324JJ(0), myX3M1324JJ(0),
	myX4Px1324JJ(0), myX4Py1324JJ(0), myX4Pz1324JJ(0), myX4M1324JJ(0),
	my4muVtxCL1423JJ(0),myX5Px1423JJ(0), myX5Py1423JJ(0), myX5Pz1423JJ(0), myX5M1423JJ(0),
	myX6Px1423JJ(0), myX6Py1423JJ(0), myX6Pz1423JJ(0), myX6M1423JJ(0),
	//YY
	my4muVtxCL1234YY(0),myX1Px1234YY(0), myX1Py1234YY(0), myX1Pz1234YY(0), myX1M1234YY(0),
	myX2Px1234YY(0), myX2Py1234YY(0), myX2Pz1234YY(0), myX2M1234YY(0),
	my4muVtxCL1324YY(0),myX3Px1324YY(0), myX3Py1324YY(0), myX3Pz1324YY(0), myX3M1324YY(0),
	myX4Px1324YY(0), myX4Py1324YY(0), myX4Pz1324YY(0), myX4M1324YY(0),
	my4muVtxCL1423YY(0),myX5Px1423YY(0), myX5Py1423YY(0), myX5Pz1423YY(0), myX5M1423YY(0),
	myX6Px1423YY(0), myX6Py1423YY(0), myX6Pz1423YY(0), myX6M1423YY(0),
	//psi2spsi2s
	my4muVtxCL1234psi2spsi2s(0),myX1Px1234psi2spsi2s(0), myX1Py1234psi2spsi2s(0), myX1Pz1234psi2spsi2s(0), myX1M1234psi2spsi2s(0),
	myX2Px1234psi2spsi2s(0), myX2Py1234psi2spsi2s(0), myX2Pz1234psi2spsi2s(0), myX2M1234psi2spsi2s(0),
	my4muVtxCL1324psi2spsi2s(0),myX3Px1324psi2spsi2s(0), myX3Py1324psi2spsi2s(0), myX3Pz1324psi2spsi2s(0), myX3M1324psi2spsi2s(0),
	myX4Px1324psi2spsi2s(0), myX4Py1324psi2spsi2s(0), myX4Pz1324psi2spsi2s(0), myX4M1324psi2spsi2s(0),
	my4muVtxCL1423psi2spsi2s(0),myX5Px1423psi2spsi2s(0), myX5Py1423psi2spsi2s(0), myX5Pz1423psi2spsi2s(0), myX5M1423psi2spsi2s(0),
	myX6Px1423psi2spsi2s(0), myX6Py1423psi2spsi2s(0), myX6Pz1423psi2spsi2s(0), myX6M1423psi2spsi2s(0),
	//psi2sJ
	my4muVtxCL1234psi2sJ(0),myX1Px1234psi2sJ(0), myX1Py1234psi2sJ(0), myX1Pz1234psi2sJ(0), myX1M1234psi2sJ(0),
	myX2Px1234psi2sJ(0), myX2Py1234psi2sJ(0), myX2Pz1234psi2sJ(0), myX2M1234psi2sJ(0),
	my4muVtxCL1324psi2sJ(0),myX3Px1324psi2sJ(0), myX3Py1324psi2sJ(0), myX3Pz1324psi2sJ(0), myX3M1324psi2sJ(0),
	myX4Px1324psi2sJ(0), myX4Py1324psi2sJ(0), myX4Pz1324psi2sJ(0), myX4M1324psi2sJ(0),
	my4muVtxCL1423psi2sJ(0),myX5Px1423psi2sJ(0), myX5Py1423psi2sJ(0), myX5Pz1423psi2sJ(0), myX5M1423psi2sJ(0),
	myX6Px1423psi2sJ(0), myX6Py1423psi2sJ(0), myX6Pz1423psi2sJ(0), myX6M1423psi2sJ(0),
	//YJ
	my4muVtxCL1234YJ(0),myX1Px1234YJ(0), myX1Py1234YJ(0), myX1Pz1234YJ(0), myX1M1234YJ(0),
	myX2Px1234YJ(0), myX2Py1234YJ(0), myX2Pz1234YJ(0), myX2M1234YJ(0),
	my4muVtxCL1324YJ(0),myX3Px1324YJ(0), myX3Py1324YJ(0), myX3Pz1324YJ(0), myX3M1324YJ(0),
	myX4Px1324YJ(0), myX4Py1324YJ(0), myX4Pz1324YJ(0), myX4M1324YJ(0),
	my4muVtxCL1423YJ(0),myX5Px1423YJ(0), myX5Py1423YJ(0), myX5Pz1423YJ(0), myX5M1423YJ(0),
	myX6Px1423YJ(0), myX6Py1423YJ(0), myX6Pz1423YJ(0), myX6M1423YJ(0),
	//Ypsi2s
	my4muVtxCL1234Ypsi2s(0),myX1Px1234Ypsi2s(0), myX1Py1234Ypsi2s(0), myX1Pz1234Ypsi2s(0), myX1M1234Ypsi2s(0),
	myX2Px1234Ypsi2s(0), myX2Py1234Ypsi2s(0), myX2Pz1234Ypsi2s(0), myX2M1234Ypsi2s(0),
	my4muVtxCL1324Ypsi2s(0),myX3Px1324Ypsi2s(0), myX3Py1324Ypsi2s(0), myX3Pz1324Ypsi2s(0), myX3M1324Ypsi2s(0),
	myX4Px1324Ypsi2s(0), myX4Py1324Ypsi2s(0), myX4Pz1324Ypsi2s(0), myX4M1324Ypsi2s(0),
	my4muVtxCL1423Ypsi2s(0),myX5Px1423Ypsi2s(0), myX5Py1423Ypsi2s(0), myX5Pz1423Ypsi2s(0), myX5M1423Ypsi2s(0),
	myX6Px1423Ypsi2s(0), myX6Py1423Ypsi2s(0), myX6Pz1423Ypsi2s(0), myX6M1423Ypsi2s(0),
	//Y12mumu
	my4muVtxCL1234Y12mumu(0),myX1Px1234Y12mumu(0), myX1Py1234Y12mumu(0), myX1Pz1234Y12mumu(0), myX1M1234Y12mumu(0),
	myX2Px1234Y12mumu(0), myX2Py1234Y12mumu(0), myX2Pz1234Y12mumu(0), myX2M1234Y12mumu(0),
	my4muVtxCL1324Y13mumu(0),myX3Px1324Y13mumu(0), myX3Py1324Y13mumu(0), myX3Pz1324Y13mumu(0), myX3M1324Y13mumu(0),
	myX4Px1324Y13mumu(0), myX4Py1324Y13mumu(0), myX4Pz1324Y13mumu(0), myX4M1324Y13mumu(0),
	my4muVtxCL1423Y14mumu(0),myX5Px1423Y14mumu(0), myX5Py1423Y14mumu(0), myX5Pz1423Y14mumu(0), myX5M1423Y14mumu(0),
	myX6Px1423Y14mumu(0), myX6Py1423Y14mumu(0), myX6Pz1423Y14mumu(0), myX6M1423Y14mumu(0),
	//Y34mumu
	my4muVtxCL1234Y34mumu(0),myX1Px1234Y34mumu(0), myX1Py1234Y34mumu(0), myX1Pz1234Y34mumu(0), myX1M1234Y34mumu(0),
	myX2Px1234Y34mumu(0), myX2Py1234Y34mumu(0), myX2Pz1234Y34mumu(0), myX2M1234Y34mumu(0),
	my4muVtxCL1324Y24mumu(0),myX3Px1324Y24mumu(0), myX3Py1324Y24mumu(0), myX3Pz1324Y24mumu(0), myX3M1324Y24mumu(0),
	myX4Px1324Y24mumu(0), myX4Py1324Y24mumu(0), myX4Pz1324Y24mumu(0), myX4M1324Y24mumu(0),
	my4muVtxCL1423Y23mumu(0),myX5Px1423Y23mumu(0), myX5Py1423Y23mumu(0), myX5Pz1423Y23mumu(0), myX5M1423Y23mumu(0),
	myX6Px1423Y23mumu(0), myX6Py1423Y23mumu(0), myX6Pz1423Y23mumu(0), myX6M1423Y23mumu(0),
	//J12mumu
	my4muVtxCL1234J12mumu(0),myX1Px1234J12mumu(0), myX1Py1234J12mumu(0), myX1Pz1234J12mumu(0), myX1M1234J12mumu(0),
	myX2Px1234J12mumu(0), myX2Py1234J12mumu(0), myX2Pz1234J12mumu(0), myX2M1234J12mumu(0),
	my4muVtxCL1324J13mumu(0),myX3Px1324J13mumu(0), myX3Py1324J13mumu(0), myX3Pz1324J13mumu(0), myX3M1324J13mumu(0),
	myX4Px1324J13mumu(0), myX4Py1324J13mumu(0), myX4Pz1324J13mumu(0), myX4M1324J13mumu(0),
	my4muVtxCL1423J14mumu(0),myX5Px1423J14mumu(0), myX5Py1423J14mumu(0), myX5Pz1423J14mumu(0), myX5M1423J14mumu(0),
	myX6Px1423J14mumu(0), myX6Py1423J14mumu(0), myX6Pz1423J14mumu(0), myX6M1423J14mumu(0),
	//J34mumu
	my4muVtxCL1234J34mumu(0),myX1Px1234J34mumu(0), myX1Py1234J34mumu(0), myX1Pz1234J34mumu(0), myX1M1234J34mumu(0),
	myX2Px1234J34mumu(0), myX2Py1234J34mumu(0), myX2Pz1234J34mumu(0), myX2M1234J34mumu(0),
	my4muVtxCL1324J24mumu(0),myX3Px1324J24mumu(0), myX3Py1324J24mumu(0), myX3Pz1324J24mumu(0), myX3M1324J24mumu(0),
	myX4Px1324J24mumu(0), myX4Py1324J24mumu(0), myX4Pz1324J24mumu(0), myX4M1324J24mumu(0),
	my4muVtxCL1423J23mumu(0),myX5Px1423J23mumu(0), myX5Py1423J23mumu(0), myX5Pz1423J23mumu(0), myX5M1423J23mumu(0),
	myX6Px1423J23mumu(0), myX6Py1423J23mumu(0), myX6Pz1423J23mumu(0), myX6M1423J23mumu(0)
	//Jingqing Zhang added end
{
	//get token here for four-muon;
	gtRecordToken_ = consumes<L1GlobalTriggerReadoutRecord>(edm::InputTag("gtDigis"));
	gtbeamspotToken_ = consumes<BeamSpot>(edm::InputTag("offlineBeamSpot"));
	gtprimaryVtxToken_ = consumes<VertexCollection>(edm::InputTag("offlineSlimmedPrimaryVertices"));
	gtpatmuonToken_ = consumes<edm::View<pat::Muon> >(edm::InputTag("slimmedMuons"));
	gttriggerToken_ = consumes<edm::TriggerResults>(edm::InputTag("TriggerResults::HLT"));

	genParticlesToken_ = consumes<reco::GenParticleCollection>(edm::InputTag("prunedGenParticles"));
}


MultiLepPAT::~MultiLepPAT() {
	// do anything here that needs to be done at desctruction time
	// (e.g. close files, deallocate resources etc.)

}
// member functions

//    ofstream myfile("comparison.txt");
// ------------ method called to for each event  ------------
void MultiLepPAT::analyze(const edm::Event & iEvent, const edm::EventSetup & iSetup) {
	//PDG 2020
	const double myJmass=3.0969, myJmasserr=0.00004;
	const double myYmass=9.4603, myYmasserr=0.00005;
	const double mypsi2smass=3.686097, mypsi2smasserr=0.00003;
	const double myMumass = 0.1056583745;
	const double myMumasserr = myMumass * 1e-6;
	const double myPimass = 0.13957039; 


	//if(doMC)

	edm::Handle<reco::GenParticleCollection> genParticles;
	iEvent.getByToken(genParticlesToken_, genParticles);

/*	if (genParticles.isValid()) {
	    for (const auto& particle : *(genParticles.product())) {
		// 只保留 J/psi
		if (std::abs(particle.pdgId()) != 443) continue;
		if (particle.pt() <= 20) continue;  // 你原来的 pt cut

		// ---- 不再区分 prompt / non-prompt ----

		// ---- 要求 J/psi 有两个 muon daughters ----
		if (particle.numberOfDaughters() == 2) {
		    std::vector<const reco::GenParticle*> muons;
		    for (size_t i = 0; i < particle.numberOfDaughters(); ++i) {
			const reco::GenParticle* daughter = dynamic_cast<const reco::GenParticle*>(particle.daughter(i));
			if (daughter && std::abs(daughter->pdgId()) == 13) {
			    muons.push_back(daughter);
			}
		    }

		    if (muons.size() == 2) {
			const reco::GenParticle* mu1 = muons[0];
			const reco::GenParticle* mu2 = muons[1];

			// ---- Apply muon acceptance cut ----
			auto passAcc = [](const reco::GenParticle* mu) {
			    float aeta = fabs(mu->eta());
			    float pt   = mu->pt();
			    return ((aeta < 0.3  && pt > 4.5) ||
				    (aeta > 0.3 && aeta < 1.4 && pt > 4.0));
			};

			if (!(passAcc(mu1) && passAcc(mu2))) continue;

			// ---- 保存 J/psi 信息 ----
			Offical_Pythia_J_MC_xPdgId->push_back(particle.pdgId());
			Offical_Pythia_J_MC_xPx->push_back(particle.px());
			Offical_Pythia_J_MC_xPy->push_back(particle.py());
			Offical_Pythia_J_MC_xPz->push_back(particle.pz());
			Offical_Pythia_J_MC_xM->push_back(particle.mass());
			Offical_Pythia_J_MC_xChg->push_back(particle.charge());
			Offical_Pythia_J_MC_xPhi->push_back(particle.phi());

			// ---- 保存 muon 信息 ----
			for (const auto& dau : muons) {
			    Offical_Pythia_Muon_PdgId->push_back(dau->pdgId());
			    Offical_Pythia_Muon_Pt->push_back(dau->pt());
			    Offical_Pythia_Muon_Eta->push_back(dau->eta());
			    Offical_Pythia_Muon_Px->push_back(dau->px());
			    Offical_Pythia_Muon_Py->push_back(dau->py());
			    Offical_Pythia_Muon_Pz->push_back(dau->pz());
			    Offical_Pythia_Muon_Mass->push_back(dau->mass());
			    Offical_Pythia_Muon_Charge->push_back(dau->charge());
			    Offical_Pythia_Muon_Phi->push_back(dau->phi());
			}
		    } // end if muons.size()==2
		} // end if numberOfDaughters()==2
	    } // end loop particles
	} // end if (genParticles.isValid())*/

if (genParticles.isValid()) {
    for (const auto& particle : *(genParticles.product())) {
        // 只保留 J/psi
        if (std::abs(particle.pdgId()) != 443) continue;
        
        // pt > 10 GeV
        if (particle.pt() <= 10) continue;
        
        // |y| < 2.4
        TLorentzVector jpsi_vec;
        jpsi_vec.SetXYZM(particle.px(), particle.py(), particle.pz(), particle.mass());
        if (fabs(jpsi_vec.Rapidity()) >= 2.4) continue;

        // 要求 J/psi 有两个 muon daughters
        if (particle.numberOfDaughters() == 2) {
            std::vector<const reco::GenParticle*> muons;
            for (size_t i = 0; i < particle.numberOfDaughters(); ++i) {
                const reco::GenParticle* daughter =
                    dynamic_cast<const reco::GenParticle*>(particle.daughter(i));
                if (daughter && std::abs(daughter->pdgId()) == 13) {
                    muons.push_back(daughter);
                }
            }

            if (muons.size() == 2) {
                const reco::GenParticle* mu1 = muons[0];
                const reco::GenParticle* mu2 = muons[1];

                // acceptance cut，扩展至 |η| < 2.4
                auto passAcc = [](const reco::GenParticle* mu) {
                    float aeta = fabs(mu->eta());
                    float pt   = mu->pt();
                    return ((aeta < 0.3  && pt > 4.5) ||
                            (aeta >= 0.3 && aeta < 2.4 && pt > 4.0));
                };

                if (!(passAcc(mu1) && passAcc(mu2))) continue;

                // 保存 J/psi 信息
                Offical_Pythia_J_MC_xPdgId->push_back(particle.pdgId());
                Offical_Pythia_J_MC_xPx->push_back(particle.px());
                Offical_Pythia_J_MC_xPy->push_back(particle.py());
                Offical_Pythia_J_MC_xPz->push_back(particle.pz());
                Offical_Pythia_J_MC_xM->push_back(particle.mass());
                Offical_Pythia_J_MC_xChg->push_back(particle.charge());
                Offical_Pythia_J_MC_xPhi->push_back(particle.phi());

                // 保存 muon 信息
                for (const auto& dau : muons) {
                    Offical_Pythia_Muon_PdgId->push_back(dau->pdgId());
                    Offical_Pythia_Muon_Pt->push_back(dau->pt());
                    Offical_Pythia_Muon_Eta->push_back(dau->eta());
                    Offical_Pythia_Muon_Px->push_back(dau->px());
                    Offical_Pythia_Muon_Py->push_back(dau->py());
                    Offical_Pythia_Muon_Pz->push_back(dau->pz());
                    Offical_Pythia_Muon_Mass->push_back(dau->mass());
                    Offical_Pythia_Muon_Charge->push_back(dau->charge());
                    Offical_Pythia_Muon_Phi->push_back(dau->phi());
                }
            }
        }
    }
}

       	//} // if doMC

	//if doMC



	// get event content information

	using std::vector;
	using namespace edm;
	using namespace reco;
	using namespace std;

	runNum = iEvent.id().run();
	evtNum = iEvent.id().event();
	lumiNum = iEvent.id().luminosityBlock();

	const MagneticField &bFieldHandle = iSetup.getData(magneticFieldToken_);

	// first get HLT results
	edm::Handle < edm::TriggerResults > hltresults;
	try {
		iEvent.getByToken(gttriggerToken_, hltresults);
	}
	catch(...) {
		cout << "Couldn't get handle on HLT Trigger!" << endl;
	}
	if (!hltresults.isValid()) {
		cout << "No Trigger Results!" << endl;
	} else {
		int ntrigs = hltresults->size();
		if (ntrigs == 0) {
			cout << "No trigger name given in TriggerResults of the input " << endl;
		}

		// get hold of trigger names - based on TriggerResults object!
		edm::TriggerNames triggerNames_;
		triggerNames_ = iEvent.triggerNames(*hltresults);

		int nUpstrigger = TriggersForUpsilon_.size();
		int nJpsitrigger = TriggersForJpsi_.size();

		for (int JpsiTrig = 0; JpsiTrig < nJpsitrigger; JpsiTrig++) {
			JpsiMatchTrig[JpsiTrig] = 0;
		}//jpsi trigger

		for (int UpsTrig = 0; UpsTrig < nUpstrigger; UpsTrig++) {
			UpsilonMatchTrig[UpsTrig] = 0;
		}//upsilon trig




		for (int itrig = 0; itrig < ntrigs; itrig++) {
			string trigName = triggerNames_.triggerName(itrig);
			int hltflag = (*hltresults)[itrig].accept();
			trigRes->push_back(hltflag);
			trigNames->push_back(trigName);

			for (unsigned int JpsiTrig = 0; JpsiTrig < TriggersForJpsi_.size(); JpsiTrig++) {
				//if (TriggersForJpsi_[JpsiTrig] == triggerNames_.triggerName(itrig)) {
				if (triggerNames_.triggerName(itrig).find(TriggersForJpsi_[JpsiTrig]) != string::npos) {
					JpsiMatchTrig[JpsiTrig] = hltflag;
					break;
				}

			}//Jpsi Trigger

			for (unsigned int UpsTrig = 0; UpsTrig < TriggersForUpsilon_.size(); UpsTrig++) {
				//if (TriggersForUpsilon_[UpsTrig] == triggerNames_.triggerName(itrig)) {
				if (triggerNames_.triggerName(itrig).find(TriggersForUpsilon_[UpsTrig]) != string::npos) {
					UpsilonMatchTrig[UpsTrig] = hltflag;
					break;
				}
			}//Upsilon Trigger


		}

		for (int MatchTrig = 0; MatchTrig < nJpsitrigger; MatchTrig++) {
			MatchTriggerNames->push_back(TriggersForJpsi_[MatchTrig]);

		}

	} // end of HLT trigger info

	edm::ESHandle<TransientTrackBuilder> theB = iSetup.getHandle(theTTBuilderToken_);

	Vertex thePrimaryV;
	Vertex theRecoVtx;
	Vertex theBeamSpotV;
	BeamSpot beamSpot;
	math::XYZPoint RefVtx;

	// get BeamSplot
	edm::Handle < reco::BeamSpot > beamSpotHandle;
	iEvent.getByToken(gtbeamspotToken_, beamSpotHandle);
	if (beamSpotHandle.isValid()) {
		beamSpot = *beamSpotHandle;
		theBeamSpotV = Vertex(beamSpot.position(), beamSpot.covariance3D());
	} else cout << "No beam spot available from EventSetup" << endl;


	Handle < VertexCollection > recVtxs;
	iEvent.getByToken(gtprimaryVtxToken_, recVtxs);
	//iEvent.getByLabel(vtxSample, recVtxs);
	unsigned int nVtxTrks = 0;


	///////////////////////////////////////////////////////////////////////
	////////////////Check Lines below for Primary Vertex///////////////////
	///////////////////////////////////////////////////////////////////////

	int mynGoodPrimVtx=0;
	//int mygoodprimvtxz[100];
	for(unsigned myi=0;myi<recVtxs->size();myi++) {
		if( (*recVtxs)[myi].ndof()>=5
				&& fabs((*recVtxs)[myi].z())<=24
				&& fabs( (*recVtxs)[myi].position().rho())<=2.0
		  ) {
			mynGoodPrimVtx++;
		}//if( (*vertices_h)[myi].ndof()>=5
	}
	nGoodPrimVtx = mynGoodPrimVtx;

	///////////////////////////////////////////////////////////////////////
	///////////////////////////////////////////////////////////////////////

	if (recVtxs->begin() != recVtxs->end()) {
		if (addXlessPrimaryVertex_ || resolveAmbiguity_) {
			thePrimaryV = Vertex(*(recVtxs->begin()));
		} else {
			for (reco::VertexCollection::const_iterator vtx = recVtxs->begin(); vtx != recVtxs->end(); ++vtx) {
				if (nVtxTrks < vtx->tracksSize()) {
					nVtxTrks = vtx->tracksSize();
					thePrimaryV = Vertex(*vtx);
				}
			}
		}
	} else {
		thePrimaryV = Vertex(beamSpot.position(), beamSpot.covariance3D());
	}

	RefVtx = thePrimaryV.position();
	priVtxX = (thePrimaryV.position().x());
	priVtxY = (thePrimaryV.position().y());
	priVtxZ = (thePrimaryV.position().z());
	priVtxXE = (thePrimaryV.xError());
	priVtxYE = (thePrimaryV.yError());
	priVtxZE = (thePrimaryV.zError());
	priVtxChiNorm = (thePrimaryV.normalizedChi2());
	priVtxChi = thePrimaryV.chi2();
	priVtxCL = ChiSquaredProbability((double) (thePrimaryV.chi2()), (double) (thePrimaryV.ndof()));


	// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	// try reconstruction without fitting modules
	// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

	edm::Handle < edm::View < pat::Muon > > thePATMuonHandle;
	iEvent.getByToken(gtpatmuonToken_, thePATMuonHandle );


	if ( thePATMuonHandle->size()<2 ) return;

	if ( thePATMuonHandle->size()>=2 ) {

		//added by zhenhu for MuonID
		vector<std::string> theInputVariables;
		theInputVariables.push_back("validFrac");
		theInputVariables.push_back("globalChi2");
		theInputVariables.push_back("pt");
		theInputVariables.push_back("eta");
		theInputVariables.push_back("segComp");
		theInputVariables.push_back("chi2LocMom");
		theInputVariables.push_back("chi2LocPos");
		theInputVariables.push_back("glbTrackProb");
		theInputVariables.push_back("NTrkVHits");
		theInputVariables.push_back("NTrkEHitsOut");
		ReadBDT muonID(theInputVariables);
		vector<double> inputValues;
		inputValues.resize(10, 0.);

		//fill muon track block
		for (edm::View<pat::Muon>::const_iterator iMuonP = thePATMuonHandle->begin();
				iMuonP != thePATMuonHandle->end(); ++iMuonP) {
			// push back all muon information
			++nMu;

			muIsPatLooseMuon->push_back( iMuonP->isLooseMuon()  );
			muIsPatTightMuon->push_back( iMuonP->isTightMuon(thePrimaryV) );
			muIsPatSoftMuon->push_back( iMuonP->isSoftMuon(thePrimaryV) );
			muIsPatMediumMuon->push_back( iMuonP->isMediumMuon()  );

			muPx->push_back(iMuonP->px());
			muPy->push_back(iMuonP->py());
			muPz->push_back(iMuonP->pz());
			muCharge->push_back(iMuonP->charge());
                        //cout<<"cuizhipeng1:"<<iMuonP->px()<<"cuizhipeng2:"<<iMuonP->py()<<endl;
			int goodSoftMuonNewIlseMod=0;
			int goodSoftMuonNewIlse=0;
			int goodLooseMuonNew=0;
			int goodLooseMuon=0;
			int goodTightMuon=0;

			float mymuMVABs=-1;

			bool JpsiTrigger = false;

			for (unsigned int JpsiTrig = 0; JpsiTrig < TriggersForJpsi_.size(); JpsiTrig++) {
				if (JpsiMatchTrig[JpsiTrig] != 0) {

					pat::TriggerObjectStandAloneCollection muJpsiHLTMatches;

					for(unsigned int muObj = 0; muObj<iMuonP->triggerObjectMatches().size(); muObj++)
					{
						pat::TriggerObjectStandAlone* Obj = (pat::TriggerObjectStandAlone*) iMuonP->triggerObjectMatch(muObj);
						if(Obj != 0)
						{
							Obj->unpackFilterLabels(iEvent,*hltresults);
							if (Obj->hasFilterLabel(FiltersForJpsi_[JpsiTrig])) muJpsiHLTMatches.push_back(*Obj);;
						}
					}
					bool pass1 = muJpsiHLTMatches.size() > 0;
					if(pass1) JpsiTrigger = true;
				}
			}


			muIsJpsiTrigMatch->push_back(JpsiTrigger);

			bool UpsTrigger = false;

			for (unsigned int UpsTrig = 0; UpsTrig < TriggersForUpsilon_.size(); UpsTrig++) {
				if (UpsilonMatchTrig[UpsTrig] != 0) {

					pat::TriggerObjectStandAloneCollection muUpsHLTMatches;

					for(unsigned int muObj = 0; muObj<iMuonP->triggerObjectMatches().size(); muObj++)
					{
						pat::TriggerObjectStandAlone* Obj = (pat::TriggerObjectStandAlone*) iMuonP->triggerObjectMatch(muObj);
						if(Obj != 0)
						{
							Obj->unpackFilterLabels(iEvent,*hltresults);
							if (Obj->hasFilterLabel(FiltersForUpsilon_[UpsTrig])) muUpsHLTMatches.push_back(*Obj);;
						}
					}
					bool pass1 = muUpsHLTMatches.size() > 0;
					if(pass1) UpsTrigger = true;
				}
			}

			muIsUpsTrigMatch->push_back(UpsTrigger);

			munMatchedSeg->push_back(iMuonP->numberOfMatches(reco::Muon::SegmentArbitration));

		}
	}

	//fill muon track block end


	//get the four moun fit, but first also fit dimuon
	if ( /*thePATTrackHandle->size()>=2 &&*/ thePATMuonHandle->size()>=2 ) {
                 //cout<< "This is first test This is first test This is first test This is first test This is first test "<<endl;
		// get X and MyFourMuon cands
		for (edm::View < pat::Muon >::const_iterator iMuon1 = thePATMuonHandle->begin();
				iMuon1 != thePATMuonHandle->end(); ++iMuon1) {

			// check for mu1
			TrackRef muTrack1 = iMuon1->track();
			if (muTrack1.isNull()) {
				continue;
			}
			reco::Track recoMu1 = *iMuon1->track();
			// next check for mu2
			for (edm::View < pat::Muon >::const_iterator iMuon2 = iMuon1 + 1;
					iMuon2 != thePATMuonHandle->end(); ++iMuon2) {
				TrackRef muTrack2 = iMuon2->track();
				if (muTrack2.isNull()) {
					continue;
				}

				reco::Track recoMu2 = *iMuon2->track();	   
				//added by yik for mumuonly block
				//requested by ARC to remove charge requirement
				if ( (iMuon1->charge()+iMuon2->charge() ) == 0 ) 
				{

					// Get The mumu information 
					TransientTrack muonPTT(muTrack1, &(bFieldHandle));
					TransientTrack muonMTT(muTrack2, &(bFieldHandle));	    
					KinematicParticleFactoryFromTransientTrack pmumuFactory;
					// The mass of a muon and the insignificant mass sigma 
					// to avoid singularities in the covariance matrix.
					ParticleMass muon_mass = myMumass;    // pdg mass
					float muon_sigma = myMumasserr;
					// initial chi2 and ndf before kinematic fits.
					float chi = 0.;
					float ndf = 0.;
					vector < RefCountedKinematicParticle > muonParticles;
					muonParticles.push_back(pmumuFactory.particle(muonPTT, muon_mass, chi, ndf, muon_sigma));
					muonParticles.push_back(pmumuFactory.particle(muonMTT, muon_mass, chi, ndf, muon_sigma));
					KinematicParticleVertexFitter fitter;
					RefCountedKinematicTree psiVertexFitTree;
					psiVertexFitTree = fitter.fit(muonParticles);
					if (psiVertexFitTree->isValid()) 
					{  //cout<<"alsoWork alsoWork alsoWork alsoWork alsoWork alsoWork alsoWork alsoWork alsoWork alsoWork "<<endl; 
						psiVertexFitTree->movePointerToTheTop();	    
						RefCountedKinematicParticle psi_vFit_noMC = psiVertexFitTree->currentParticle();		
						RefCountedKinematicVertex psi_vFit_vertex_noMC = psiVertexFitTree->currentDecayVertex();
						KinematicParameters mymumupara=  psi_vFit_noMC->currentState().kinematicParameters();

						float mymumuonlyctau=GetcTau(psi_vFit_vertex_noMC,psi_vFit_noMC,theBeamSpotV);
						float mymumuonlyctauerr=GetcTauErr(psi_vFit_vertex_noMC,psi_vFit_noMC,theBeamSpotV);

						mumuonlyChg->push_back( (iMuon1->charge() + iMuon2->charge() ) );
						mumuonlyctau->push_back(mymumuonlyctau);
						mumuonlyctauerr->push_back(mymumuonlyctauerr);
						mumuonlyVtxCL->push_back( ChiSquaredProbability((double)(psi_vFit_vertex_noMC->chiSquared()),(double)(psi_vFit_vertex_noMC->degreesOfFreedom())));
						mumuonlyMass->push_back(psi_vFit_noMC->currentState().mass());
                                                //cout<<"cuizhipeng:" <<mumuonlyMass<<endl;
						if(  psi_vFit_noMC->currentState().kinematicParametersError().matrix()(6,6)>0)
						{
							mumuonlyMassErr->push_back( sqrt(psi_vFit_noMC->currentState().kinematicParametersError().matrix()(6,6)) );
						} else
						{
							mumuonlyMassErr->push_back( -9);
						}
						mumuonlyPx->push_back( mymumupara.momentum().x() );
						mumuonlyPy->push_back( mymumupara.momentum().y() );
						mumuonlyPz->push_back( mymumupara.momentum().z() );
						mumuonlymu1Idx->push_back( std::distance(thePATMuonHandle->begin(), iMuon1));
						mumuonlymu2Idx->push_back( std::distance(thePATMuonHandle->begin(), iMuon2));
						++nmumuonly;
                                          }
				}
				//added by yik end

				if ( /*thePATTrackHandle->size()>=4 &&*/ thePATMuonHandle->size()>=4 ) {
					// next check for mu3
					for (edm::View < pat::Muon >::const_iterator iMuon3 = iMuon2 + 1;
							iMuon3 != thePATMuonHandle->end(); ++iMuon3) { 
						TrackRef muTrack3 = iMuon3->track();
						if (muTrack3.isNull()) {
							continue;
						}

						reco::Track recoMu3 = *iMuon3->track();
						// next check for mu4
						for (edm::View < pat::Muon >::const_iterator iMuon4 = iMuon3 + 1;
								iMuon4 != thePATMuonHandle->end(); ++iMuon4) { 
							TrackRef muTrack4 = iMuon4->track();
							if (muTrack4.isNull()) {
								continue;
							}

							reco::Track recoMu4 = *iMuon4->track();
							//check that the charge of the four muons to be zero
							//requested by ARC to remove charge requirement

							if ( (iMuon1->charge()+iMuon2->charge()+iMuon3->charge()+iMuon4->charge() ) != 0 )  continue;  //to reduce storage space, kee this cut;  to see same charg control smaple, comment it.


							// Get The four-muon information 
							TransientTrack muon1TT(muTrack1, &(bFieldHandle));
							TransientTrack muon2TT(muTrack2, &(bFieldHandle));
							TransientTrack muon3TT(muTrack3, &(bFieldHandle));
							TransientTrack muon4TT(muTrack4, &(bFieldHandle));


							KinematicParticleFactoryFromTransientTrack pFactory;

							// The mass of a muon and the insignificant mass sigma 
							// to avoid singularities in the covariance matrix.
							ParticleMass muon_mass = myMumass;    // pdg mass
							float muon_sigma = myMumasserr;

							// initial chi2 and ndf before kinematic fits.
							float chi = 0.;
							float ndf = 0.;
							vector < RefCountedKinematicParticle > muonParticles;
							muonParticles.push_back(pFactory.particle(muon1TT, muon_mass, chi, ndf, muon_sigma));
							muonParticles.push_back(pFactory.particle(muon2TT, muon_mass, chi, ndf, muon_sigma));
							muonParticles.push_back(pFactory.particle(muon3TT, muon_mass, chi, ndf, muon_sigma));
							muonParticles.push_back(pFactory.particle(muon4TT, muon_mass, chi, ndf, muon_sigma));

							KinematicParticleVertexFitter fitter;
							RefCountedKinematicTree myFourMuonVertexFitTree;
							myFourMuonVertexFitTree = fitter.fit(muonParticles);



							/////// assign tmp values/////
							double MyFourMuonrVtxMag2DD = -999., MyFourMuonsigmaRvtxMag2DDtmp = -999.;
							float cosAlphatmp = -9, MyFourMuonFLSigtmp = -999;

							float myFourMuontmp = -9., myFourMuontmpErr = -9., myFourMuonVtxXtmp = -999., myFourMuonVtxYtmp = -999., myFourMuonVtxZtmp = -999., myFourMuonVtxXEtmp = -9., myFourMuonVtxYEtmp = -9., myFourMuonVtxZEtmp = -9.,myFourMuonVtxCLtmp = -999., myFourMuonVtxCL2tmp = -999., myFourMuonPxtmp = -999., myFourMuonPytmp = -999, myFourMuonPztmp = -999., tmpCTauFourMuon =-999, tmpCTauErrFourMuon =-9;

							int myMu4NDFtmp = -99, myMu3NDFtmp = -99, myMu2NDFtmp = -99, myMu1NDFtmp = -99, 
								myHitBeforetmp = -9,myMissAftertmp=-9;
							float myMu4Pxtmp = -999., myMu4Pytmp = -999.,myMu4Pztmp = -999., myMu4Chi2tmp = -999., myMu3Pxtmp = -999., myMu3Pytmp = -999., myMu3Pztmp = -999., myMu3Chi2tmp = -999., myMu2Pxtmp = -999.,  myMu2Pytmp = -999., myMu2Pztmp = -999., myMu2Chi2tmp = -999., myMu1Pxtmp = -999., myMu1Pytmp = -999., myMu1Pztmp =-999., myMu1Chi2tmp = -999.;

							double myTrkIsoOverFourMuSumpttmp = 0.0,  myTrkIsoOverFourMuVectpttmp= 0.0;




							if (myFourMuonVertexFitTree->isValid()) {
								myFourMuonVertexFitTree->movePointerToTheTop();

								///Get hit pattern of tracks after and before vrtx Reco.///
								vector<reco::Track> tmptracks;
								tmptracks.push_back(recoMu1);
								tmptracks.push_back(recoMu2);
								tmptracks.push_back(recoMu3);
								tmptracks.push_back(recoMu4);
								myHitBeforetmp = GetHitsBefore(iSetup,tmptracks,myFourMuonVertexFitTree);
								myMissAftertmp = GetMissesAfter(iSetup,tmptracks,myFourMuonVertexFitTree);

								RefCountedKinematicParticle myFourMuon_vFit_noMC = myFourMuonVertexFitTree->currentParticle();
								RefCountedKinematicVertex myFourMuon_vFit_vertex_noMC = myFourMuonVertexFitTree->currentDecayVertex();
								myFourMuontmp=myFourMuon_vFit_noMC->currentState().mass();
								if(myFourMuon_vFit_noMC->currentState().kinematicParametersError().matrix()(6,6)>=0.0 ) {
									myFourMuontmpErr=sqrt(myFourMuon_vFit_noMC->currentState().kinematicParametersError().matrix()(6,6));
								}


								tmpCTauFourMuon = GetcTau(myFourMuon_vFit_vertex_noMC,myFourMuon_vFit_noMC,theBeamSpotV);
								tmpCTauErrFourMuon = GetcTauErr(myFourMuon_vFit_vertex_noMC,myFourMuon_vFit_noMC,theBeamSpotV);

								// added by asli
								std::vector<double> MyFourMuonVtxEVec;
								MyFourMuonVtxEVec.push_back( myFourMuon_vFit_vertex_noMC->error().cxx() );
								MyFourMuonVtxEVec.push_back( myFourMuon_vFit_vertex_noMC->error().cyx() );
								MyFourMuonVtxEVec.push_back( myFourMuon_vFit_vertex_noMC->error().cyy() );
								MyFourMuonVtxEVec.push_back( myFourMuon_vFit_vertex_noMC->error().czx() );
								MyFourMuonVtxEVec.push_back( myFourMuon_vFit_vertex_noMC->error().czy() );
								MyFourMuonVtxEVec.push_back( myFourMuon_vFit_vertex_noMC->error().czz() );

								SMatrixSym3D MyFourMuonVtxCov(MyFourMuonVtxEVec.begin(), MyFourMuonVtxEVec.end());
								SMatrixSym3D totalCovMyFourMuon = MyFourMuonVtxCov + beamSpot.covariance3D();
								SVector3 MyFourMuondistanceVector2DD( myFourMuon_vFit_vertex_noMC->position().x() - beamSpot.x0(), myFourMuon_vFit_vertex_noMC->position().y() - beamSpot.y0(), 0. );

								MyFourMuonrVtxMag2DD = ROOT::Math::Mag(MyFourMuondistanceVector2DD);

								MyFourMuonsigmaRvtxMag2DDtmp = sqrt(ROOT::Math::Similarity(totalCovMyFourMuon, MyFourMuondistanceVector2DD)) / MyFourMuonrVtxMag2DD;

								MyFourMuonFLSigtmp = (MyFourMuonrVtxMag2DD/MyFourMuonsigmaRvtxMag2DDtmp);
								// finish added by asli

								myFourMuonVertexFitTree->movePointerToTheFirstChild();
								RefCountedKinematicParticle mu1CandMC = myFourMuonVertexFitTree->currentParticle();
								myFourMuonVertexFitTree->movePointerToTheNextChild();
								RefCountedKinematicParticle mu2CandMC = myFourMuonVertexFitTree->currentParticle();
								myFourMuonVertexFitTree->movePointerToTheNextChild();
								RefCountedKinematicParticle mu3CandMC = myFourMuonVertexFitTree->currentParticle();
								myFourMuonVertexFitTree->movePointerToTheNextChild();
								RefCountedKinematicParticle mu4CandMC = myFourMuonVertexFitTree->currentParticle();

								KinematicParameters myFourMuonMu1KP = mu1CandMC->currentState().kinematicParameters();
								KinematicParameters myFourMuonMu2KP = mu2CandMC->currentState().kinematicParameters();
								KinematicParameters myFourMuonMu3KP = mu3CandMC->currentState().kinematicParameters();
								KinematicParameters myFourMuonMu4KP = mu4CandMC->currentState().kinematicParameters();

								// added by asli
								math::XYZVector pperp(myFourMuonMu4KP.momentum().x() + myFourMuonMu3KP.momentum().x() + myFourMuonMu2KP.momentum().x() + myFourMuonMu1KP.momentum().x(),
										myFourMuonMu4KP.momentum().y() + myFourMuonMu3KP.momentum().y() + myFourMuonMu2KP.momentum().y() + myFourMuonMu1KP.momentum().y(),
										0.);

								//vertex direction
								GlobalPoint displacementFromBeamspot( -1*((beamSpot.x0() - myFourMuon_vFit_vertex_noMC->position().x()) +(myFourMuon_vFit_vertex_noMC->position().z() - beamSpot.z0()) * beamSpot.dxdz()),
										-1*((beamSpot.y0() - myFourMuon_vFit_vertex_noMC->position().y()) +(myFourMuon_vFit_vertex_noMC->position().z() - beamSpot.z0()) * beamSpot.dydz()),
										0);

								Vertex::Point vperp(displacementFromBeamspot.x(),displacementFromBeamspot.y(),0.);
								cosAlphatmp = vperp.Dot(pperp)/(vperp.R()*pperp.R());

								//////////////Fill tmp variables ///////////////
								myFourMuonVtxXtmp = myFourMuon_vFit_vertex_noMC->position().x();
								myFourMuonVtxYtmp = myFourMuon_vFit_vertex_noMC->position().y();
								myFourMuonVtxZtmp = myFourMuon_vFit_vertex_noMC->position().z();
								myFourMuonVtxXEtmp = sqrt(myFourMuon_vFit_vertex_noMC->error().cxx());
								myFourMuonVtxYEtmp = sqrt(myFourMuon_vFit_vertex_noMC->error().cyy());
								myFourMuonVtxZEtmp = sqrt(myFourMuon_vFit_vertex_noMC->error().czz());
								myFourMuonVtxCLtmp = ChiSquaredProbability((double) (myFourMuon_vFit_vertex_noMC->chiSquared()), (double) (myFourMuon_vFit_vertex_noMC->degreesOfFreedom()));
								myFourMuonVtxCL2tmp = myFourMuon_vFit_vertex_noMC->chiSquared();
								myFourMuonPxtmp = myFourMuonMu4KP.momentum().x() + myFourMuonMu3KP.momentum().x() + myFourMuonMu2KP.momentum().x() + myFourMuonMu1KP.momentum().x();
								myFourMuonPytmp = myFourMuonMu4KP.momentum().y() + myFourMuonMu3KP.momentum().y() + myFourMuonMu2KP.momentum().y() + myFourMuonMu1KP.momentum().y();
								myFourMuonPztmp = myFourMuonMu4KP.momentum().z() + myFourMuonMu3KP.momentum().z() + myFourMuonMu2KP.momentum().z() + myFourMuonMu1KP.momentum().z();


								myMu4Pxtmp = myFourMuonMu4KP.momentum().x();
								myMu4Pytmp = myFourMuonMu4KP.momentum().y();
								myMu4Pztmp = myFourMuonMu4KP.momentum().z();
								myMu4Chi2tmp = mu4CandMC->chiSquared();
								myMu4NDFtmp = mu4CandMC->degreesOfFreedom();

								myMu3Pxtmp = myFourMuonMu3KP.momentum().x();
								myMu3Pytmp = myFourMuonMu3KP.momentum().y();
								myMu3Pztmp = myFourMuonMu3KP.momentum().z();
								myMu3Chi2tmp = mu3CandMC->chiSquared();
								myMu3NDFtmp = mu3CandMC->degreesOfFreedom();

								myMu2Pxtmp = myFourMuonMu2KP.momentum().x();
								myMu2Pytmp = myFourMuonMu2KP.momentum().y();
								myMu2Pztmp = myFourMuonMu2KP.momentum().z();
								myMu2Chi2tmp = mu2CandMC->chiSquared();
								myMu2NDFtmp = mu2CandMC->degreesOfFreedom();

								myMu1Pxtmp = myFourMuonMu1KP.momentum().x();
								myMu1Pytmp = myFourMuonMu1KP.momentum().y();
								myMu1Pztmp = myFourMuonMu1KP.momentum().z();
								myMu1Chi2tmp = mu1CandMC->chiSquared();
								myMu1NDFtmp = mu1CandMC->degreesOfFreedom();

								//get trk isolation around the four muon object
								reco::Vertex closestPV2;
								KinematicState theCurrentXKinematicState = myFourMuon_vFit_noMC->currentState();
								FreeTrajectoryState theXFTS = theCurrentXKinematicState.freeTrajectoryState();
								TransientTrack XTT = (*theB).build(theXFTS);
								double  minDist2 = 99999.;
								for (reco::VertexCollection::const_iterator iVtx = recVtxs->begin(); iVtx != recVtxs->end(); ++iVtx) {
									pair<bool,Measurement1D> the3DIpPairX = IPTools::absoluteImpactParameter3D(XTT,Vertex(*iVtx));	    
									if( iVtx->ndof()>=5 && fabs(iVtx->z())<=24
											&& fabs(iVtx->position().rho())<=2.0
											&& the3DIpPairX.first && minDist2 > the3DIpPairX.second.value()){
										minDist2 = the3DIpPairX.second.value();
										closestPV2 = Vertex(*iVtx);
									}//if( iVtx->ndof()>=5 && fabs(iVtx->z())<=24	    
								}//loop Vrtx end 
							}

							////////////////////////////////////////////////////////////////////////////////////////////////////////////
							////////////////////////Mass constraint fit starts here; by Maksat////////////////////////////////////////////
							////////////////////////////////////////////////////////////////////////////////////////////////////////////
							float myJpsi1massmasstmp=-9, myJpsi1massmasserrtmp=-1,myJpsi2massmasstmp=-9, myJpsi2massmasserrtmp=-1;
							float myJpsi3massmasstmp=-9, myJpsi3massmasserrtmp=-1,myJpsi4massmasstmp=-9, myJpsi4massmasserrtmp=-1;
							float myJpsi5massmasstmp=-9, myJpsi5massmasserrtmp=-1,myJpsi6massmasstmp=-9, myJpsi6massmasserrtmp=-1;

							float mymass1234=-9,mymass1324=-9, mymass1423=-9;
							double myJpsi1Jpsi2DisXYtmp=-9, myJpsi3Jpsi4DisXYtmp=-9, myJpsi5Jpsi6DisXYtmp=-9;
							double myJpsi1Jpsi2DisZtmp=-9, myJpsi3Jpsi4DisZtmp=-9, myJpsi5Jpsi6DisZtmp=-9;
							double tmpCTauJpsi1=-999,tmpCTauErrJpsi1=-9,tmpCTauJpsi2=-999,tmpCTauErrJpsi2=-9,tmpCTauJpsi3=-999,tmpCTauErrJpsi3=-9,tmpCTauJpsi4=-999,tmpCTauErrJpsi4=-9,tmpCTauJpsi5=-999,tmpCTauErrJpsi5=-9,tmpCTauJpsi6=-999,tmpCTauErrJpsi6=-9 ; 
							double tmpJpsi1ChiProb=-1, tmpJpsi2ChiProb=-1, tmpJpsi3ChiProb=-1,tmpJpsi4ChiProb=-1,
								   tmpJpsi5ChiProb=-1,tmpJpsi6ChiProb=-1;
							int tmpJpsi1hitVrtx=-9,tmpJpsi2hitVrtx=-9,tmpJpsi3hitVrtx=-9,tmpJpsi4hitVrtx=-9,tmpJpsi5hitVrtx=-9,
								tmpJpsi6hitVrtx=-9,tmpJpsi1missVrtx=-9,tmpJpsi2missVrtx=-9,tmpJpsi3missVrtx=-9,tmpJpsi4missVrtx=-9,tmpJpsi5missVrtx=-9,tmpJpsi6missVrtx=-9;

							vector<RefCountedKinematicParticle> muonP12, muonP34, muonP13, muonP24, muonP14, muonP23;
							vector<RefCountedKinematicParticle> Chi_1, Chi_2,  Chi_3;
							vector<reco::Track> trackJpsi1,trackJpsi2,trackJpsi3,trackJpsi4,trackJpsi5,trackJpsi6;

							/////creating the vertex fitter
							KinematicParticleVertexFitter kpvFitter;
							/////creating the particle fitter
							KinematicParticleFitter csFitter;

							//modified by yik  to be chekced by zhang
							ParticleMass jp1, jp2; 
							float jp_m_sigma1, jp_m_sigma2;
							KinematicConstraint * jpsi_c1;
							KinematicConstraint * jpsi_c2;

							float mymass1234JJtmp=-9, mymass1234YYtmp=-9, mymass1234psi2spsi2stmp=-9,mymass1234psi2sJtmp=-9,mymass1234YJtmp=-9,mymass1234Ypsi2stmp=-9,mymass1234Y12mumutmp=-9,mymass1234Y34mumutmp=-9,mymass1234J12mumutmp=-9,mymass1234J34mumutmp=-9;
							float myX1JJChiProbtmp=-9, myX2JJChiProbtmp=-9, myX1YYChiProbtmp=-9, myX2YYChiProbtmp=-9, myX1psi2spsi2sChiProbtmp=-9, myX2psi2spsi2sChiProbtmp=-9, myX1psi2sJChiProbtmp=-9, myX2psi2sJChiProbtmp=-9,myX1YJChiProbtmp=-9, myX2YJChiProbtmp=-9,myX1Ypsi2sChiProbtmp=-9, myX2Ypsi2sChiProbtmp=-9,myX1Y12mumuChiProbtmp=-9,myX2Y12mumuChiProbtmp=-9,myX1Y34mumuChiProbtmp=-9,myX2Y34mumuChiProbtmp=-9,myX1J12mumuChiProbtmp=-9,myX2J12mumuChiProbtmp=-9,myX1J34mumuChiProbtmp=-9,myX2J34mumuChiProbtmp=-9;

							float mymass1324JJtmp=-9, mymass1324YYtmp=-9, mymass1324psi2spsi2stmp=-9,mymass1324psi2sJtmp=-9,mymass1324YJtmp=-9,mymass1324Ypsi2stmp=-9,mymass1324Y13mumutmp=-9,mymass1324Y24mumutmp=-9,mymass1324J13mumutmp=-9,mymass1324J24mumutmp=-9;
							float myX3JJChiProbtmp=-9, myX4JJChiProbtmp=-9, myX3YYChiProbtmp=-9, myX4YYChiProbtmp=-9, myX3psi2spsi2sChiProbtmp=-9, myX4psi2spsi2sChiProbtmp=-9, myX3psi2sJChiProbtmp=-9, myX4psi2sJChiProbtmp=-9,myX3YJChiProbtmp=-9, myX4YJChiProbtmp=-9,myX3Ypsi2sChiProbtmp=-9, myX4Ypsi2sChiProbtmp=-9,myX3Y13mumuChiProbtmp=-9,myX4Y13mumuChiProbtmp=-9,myX3Y24mumuChiProbtmp=-9,myX4Y24mumuChiProbtmp=-9,myX3J13mumuChiProbtmp=-9,myX4J13mumuChiProbtmp=-9,myX3J24mumuChiProbtmp=-9,myX4J24mumuChiProbtmp=-9;

							float mymass1423JJtmp=-9, mymass1423YYtmp=-9, mymass1423psi2spsi2stmp=-9,mymass1423psi2sJtmp=-9,mymass1423YJtmp=-9,mymass1423Ypsi2stmp=-9,mymass1423Y14mumutmp=-9,mymass1423Y23mumutmp=-9,mymass1423J14mumutmp=-9,mymass1423J23mumutmp=-9;
							float myX5JJChiProbtmp=-9, myX6JJChiProbtmp=-9, myX5YYChiProbtmp=-9, myX6YYChiProbtmp=-9, myX5psi2spsi2sChiProbtmp=-9, myX6psi2spsi2sChiProbtmp=-9, myX5psi2sJChiProbtmp=-9, myX6psi2sJChiProbtmp=-9,myX5YJChiProbtmp=-9, myX6YJChiProbtmp=-9,myX5Ypsi2sChiProbtmp=-9, myX6Ypsi2sChiProbtmp=-9,myX5Y14mumuChiProbtmp=-9,myX6Y14mumuChiProbtmp=-9,myX5Y23mumuChiProbtmp=-9,myX6Y23mumuChiProbtmp=-9,myX5J14mumuChiProbtmp=-9,myX6J14mumuChiProbtmp=-9,myX5J23mumuChiProbtmp=-9,myX6J23mumuChiProbtmp=-9;	
							//end modified by yik

							//Jingqing Zhang added, modified by yik later, mainly changed the variable names
							//JJ
							float my4muVtxCL1234JJTmp = -9, myX1Px1234JJTmp = -9, myX1Py1234JJTmp = -9, myX1Pz1234JJTmp = -9, myX1M1234JJTmp = -9, myX2Px1234JJTmp = -9, myX2Py1234JJTmp = -9, myX2Pz1234JJTmp = -9, myX2M1234JJTmp = -9, my4muVtxCL1324JJTmp = -9, myX3Px1324JJTmp = -9, myX3Py1324JJTmp = -9, myX3Pz1324JJTmp = -9, myX3M1324JJTmp = -9, myX4Px1324JJTmp = -9, myX4Py1324JJTmp = -9, myX4Pz1324JJTmp = -9, myX4M1324JJTmp = -9, my4muVtxCL1423JJTmp = -9, myX5Px1423JJTmp = -9, myX5Py1423JJTmp = -9, myX5Pz1423JJTmp = -9, myX5M1423JJTmp = -9, myX6Px1423JJTmp = -9, myX6Py1423JJTmp = -9, myX6Pz1423JJTmp = -9, myX6M1423JJTmp = -9;
							//YY
							float my4muVtxCL1234YYTmp = -9, myX1Px1234YYTmp = -9, myX1Py1234YYTmp = -9, myX1Pz1234YYTmp = -9, myX1M1234YYTmp = -9, myX2Px1234YYTmp = -9, myX2Py1234YYTmp = -9, myX2Pz1234YYTmp = -9, myX2M1234YYTmp = -9, my4muVtxCL1324YYTmp = -9, myX3Px1324YYTmp = -9, myX3Py1324YYTmp = -9, myX3Pz1324YYTmp = -9, myX3M1324YYTmp = -9, myX4Px1324YYTmp = -9, myX4Py1324YYTmp = -9, myX4Pz1324YYTmp = -9, myX4M1324YYTmp = -9, my4muVtxCL1423YYTmp = -9, myX5Px1423YYTmp = -9, myX5Py1423YYTmp = -9, myX5Pz1423YYTmp = -9, myX5M1423YYTmp = -9, myX6Px1423YYTmp = -9, myX6Py1423YYTmp = -9, myX6Pz1423YYTmp = -9, myX6M1423YYTmp = -9;
							//psi2spsi2s
							float my4muVtxCL1234psi2spsi2sTmp = -9, myX1Px1234psi2spsi2sTmp = -9, myX1Py1234psi2spsi2sTmp = -9, myX1Pz1234psi2spsi2sTmp = -9, myX1M1234psi2spsi2sTmp = -9, myX2Px1234psi2spsi2sTmp = -9, myX2Py1234psi2spsi2sTmp = -9, myX2Pz1234psi2spsi2sTmp = -9, myX2M1234psi2spsi2sTmp = -9, my4muVtxCL1324psi2spsi2sTmp = -9, myX3Px1324psi2spsi2sTmp = -9, myX3Py1324psi2spsi2sTmp = -9, myX3Pz1324psi2spsi2sTmp = -9, myX3M1324psi2spsi2sTmp = -9, myX4Px1324psi2spsi2sTmp = -9, myX4Py1324psi2spsi2sTmp = -9, myX4Pz1324psi2spsi2sTmp = -9, myX4M1324psi2spsi2sTmp = -9, my4muVtxCL1423psi2spsi2sTmp = -9, myX5Px1423psi2spsi2sTmp = -9, myX5Py1423psi2spsi2sTmp = -9, myX5Pz1423psi2spsi2sTmp = -9, myX5M1423psi2spsi2sTmp = -9, myX6Px1423psi2spsi2sTmp = -9, myX6Py1423psi2spsi2sTmp = -9, myX6Pz1423psi2spsi2sTmp = -9, myX6M1423psi2spsi2sTmp = -9;
							//psi2sJ
							float my4muVtxCL1234psi2sJTmp = -9, myX1Px1234psi2sJTmp = -9, myX1Py1234psi2sJTmp = -9, myX1Pz1234psi2sJTmp = -9, myX1M1234psi2sJTmp = -9, myX2Px1234psi2sJTmp = -9, myX2Py1234psi2sJTmp = -9, myX2Pz1234psi2sJTmp = -9, myX2M1234psi2sJTmp = -9, my4muVtxCL1324psi2sJTmp = -9, myX3Px1324psi2sJTmp = -9, myX3Py1324psi2sJTmp = -9, myX3Pz1324psi2sJTmp = -9, myX3M1324psi2sJTmp = -9, myX4Px1324psi2sJTmp = -9, myX4Py1324psi2sJTmp = -9, myX4Pz1324psi2sJTmp = -9, myX4M1324psi2sJTmp = -9, my4muVtxCL1423psi2sJTmp = -9, myX5Px1423psi2sJTmp = -9, myX5Py1423psi2sJTmp = -9, myX5Pz1423psi2sJTmp = -9, myX5M1423psi2sJTmp = -9, myX6Px1423psi2sJTmp = -9, myX6Py1423psi2sJTmp = -9, myX6Pz1423psi2sJTmp = -9, myX6M1423psi2sJTmp = -9;
							//YJ
							float my4muVtxCL1234YJTmp = -9, myX1Px1234YJTmp = -9, myX1Py1234YJTmp = -9, myX1Pz1234YJTmp = -9, myX1M1234YJTmp = -9, myX2Px1234YJTmp = -9, myX2Py1234YJTmp = -9, myX2Pz1234YJTmp = -9, myX2M1234YJTmp = -9, my4muVtxCL1324YJTmp = -9, myX3Px1324YJTmp = -9, myX3Py1324YJTmp = -9, myX3Pz1324YJTmp = -9, myX3M1324YJTmp = -9, myX4Px1324YJTmp = -9, myX4Py1324YJTmp = -9, myX4Pz1324YJTmp = -9, myX4M1324YJTmp = -9, my4muVtxCL1423YJTmp = -9, myX5Px1423YJTmp = -9, myX5Py1423YJTmp = -9, myX5Pz1423YJTmp = -9, myX5M1423YJTmp = -9, myX6Px1423YJTmp = -9, myX6Py1423YJTmp = -9, myX6Pz1423YJTmp = -9, myX6M1423YJTmp = -9;
							//Ypsi2s
							float my4muVtxCL1234Ypsi2sTmp = -9, myX1Px1234Ypsi2sTmp = -9, myX1Py1234Ypsi2sTmp = -9, myX1Pz1234Ypsi2sTmp = -9, myX1M1234Ypsi2sTmp = -9, myX2Px1234Ypsi2sTmp = -9, myX2Py1234Ypsi2sTmp = -9, myX2Pz1234Ypsi2sTmp = -9, myX2M1234Ypsi2sTmp = -9, my4muVtxCL1324Ypsi2sTmp = -9, myX3Px1324Ypsi2sTmp = -9, myX3Py1324Ypsi2sTmp = -9, myX3Pz1324Ypsi2sTmp = -9, myX3M1324Ypsi2sTmp = -9, myX4Px1324Ypsi2sTmp = -9, myX4Py1324Ypsi2sTmp = -9, myX4Pz1324Ypsi2sTmp = -9, myX4M1324Ypsi2sTmp = -9, my4muVtxCL1423Ypsi2sTmp = -9, myX5Px1423Ypsi2sTmp = -9, myX5Py1423Ypsi2sTmp = -9, myX5Pz1423Ypsi2sTmp = -9, myX5M1423Ypsi2sTmp = -9, myX6Px1423Ypsi2sTmp = -9, myX6Py1423Ypsi2sTmp = -9, myX6Pz1423Ypsi2sTmp = -9, myX6M1423Ypsi2sTmp = -9;
							//Y12mumu
							float my4muVtxCL1234Y12mumuTmp = -9, myX1Px1234Y12mumuTmp = -9, myX1Py1234Y12mumuTmp = -9, myX1Pz1234Y12mumuTmp = -9, myX1M1234Y12mumuTmp = -9, myX2Px1234Y12mumuTmp = -9, myX2Py1234Y12mumuTmp = -9, myX2Pz1234Y12mumuTmp = -9, myX2M1234Y12mumuTmp = -9, my4muVtxCL1324Y13mumuTmp = -9, myX3Px1324Y13mumuTmp = -9, myX3Py1324Y13mumuTmp = -9, myX3Pz1324Y13mumuTmp = -9, myX3M1324Y13mumuTmp = -9, myX4Px1324Y13mumuTmp = -9, myX4Py1324Y13mumuTmp = -9, myX4Pz1324Y13mumuTmp = -9, myX4M1324Y13mumuTmp = -9, my4muVtxCL1423Y14mumuTmp = -9, myX5Px1423Y14mumuTmp = -9, myX5Py1423Y14mumuTmp = -9, myX5Pz1423Y14mumuTmp = -9, myX5M1423Y14mumuTmp = -9, myX6Px1423Y14mumuTmp = -9, myX6Py1423Y14mumuTmp = -9, myX6Pz1423Y14mumuTmp = -9, myX6M1423Y14mumuTmp = -9;
							//Y34mumu
							float my4muVtxCL1234Y34mumuTmp = -9, myX1Px1234Y34mumuTmp = -9, myX1Py1234Y34mumuTmp = -9, myX1Pz1234Y34mumuTmp = -9, myX1M1234Y34mumuTmp = -9, myX2Px1234Y34mumuTmp = -9, myX2Py1234Y34mumuTmp = -9, myX2Pz1234Y34mumuTmp = -9, myX2M1234Y34mumuTmp = -9, my4muVtxCL1324Y24mumuTmp = -9, myX3Px1324Y24mumuTmp = -9, myX3Py1324Y24mumuTmp = -9, myX3Pz1324Y24mumuTmp = -9, myX3M1324Y24mumuTmp = -9, myX4Px1324Y24mumuTmp = -9, myX4Py1324Y24mumuTmp = -9, myX4Pz1324Y24mumuTmp = -9, myX4M1324Y24mumuTmp = -9, my4muVtxCL1423Y23mumuTmp = -9, myX5Px1423Y23mumuTmp = -9, myX5Py1423Y23mumuTmp = -9, myX5Pz1423Y23mumuTmp = -9, myX5M1423Y23mumuTmp = -9, myX6Px1423Y23mumuTmp = -9, myX6Py1423Y23mumuTmp = -9, myX6Pz1423Y23mumuTmp = -9, myX6M1423Y23mumuTmp = -9;
							//J12mumu
							float my4muVtxCL1234J12mumuTmp = -9, myX1Px1234J12mumuTmp = -9, myX1Py1234J12mumuTmp = -9, myX1Pz1234J12mumuTmp = -9, myX1M1234J12mumuTmp = -9, myX2Px1234J12mumuTmp = -9, myX2Py1234J12mumuTmp = -9, myX2Pz1234J12mumuTmp = -9, myX2M1234J12mumuTmp = -9, my4muVtxCL1324J13mumuTmp = -9, myX3Px1324J13mumuTmp = -9, myX3Py1324J13mumuTmp = -9, myX3Pz1324J13mumuTmp = -9, myX3M1324J13mumuTmp = -9, myX4Px1324J13mumuTmp = -9, myX4Py1324J13mumuTmp = -9, myX4Pz1324J13mumuTmp = -9, myX4M1324J13mumuTmp = -9, my4muVtxCL1423J14mumuTmp = -9, myX5Px1423J14mumuTmp = -9, myX5Py1423J14mumuTmp = -9, myX5Pz1423J14mumuTmp = -9, myX5M1423J14mumuTmp = -9, myX6Px1423J14mumuTmp = -9, myX6Py1423J14mumuTmp = -9, myX6Pz1423J14mumuTmp = -9, myX6M1423J14mumuTmp = -9;
							//J34mumu
							float my4muVtxCL1234J34mumuTmp = -9, myX1Px1234J34mumuTmp = -9, myX1Py1234J34mumuTmp = -9, myX1Pz1234J34mumuTmp = -9, myX1M1234J34mumuTmp = -9, myX2Px1234J34mumuTmp = -9, myX2Py1234J34mumuTmp = -9, myX2Pz1234J34mumuTmp = -9, myX2M1234J34mumuTmp = -9, my4muVtxCL1324J24mumuTmp = -9, myX3Px1324J24mumuTmp = -9, myX3Py1324J24mumuTmp = -9, myX3Pz1324J24mumuTmp = -9, myX3M1324J24mumuTmp = -9, myX4Px1324J24mumuTmp = -9, myX4Py1324J24mumuTmp = -9, myX4Pz1324J24mumuTmp = -9, myX4M1324J24mumuTmp = -9, my4muVtxCL1423J23mumuTmp = -9, myX5Px1423J23mumuTmp = -9, myX5Py1423J23mumuTmp = -9, myX5Pz1423J23mumuTmp = -9, myX5M1423J23mumuTmp = -9, myX6Px1423J23mumuTmp = -9, myX6Py1423J23mumuTmp = -9, myX6Pz1423J23mumuTmp = -9, myX6M1423J23mumuTmp = -9;
							//Jingqing Zhang added end


							if(muon1TT.charge()+muon2TT.charge()==0)  {

								muonP12.push_back(pFactory.particle(muon1TT, muon_mass, chi, ndf, muon_sigma));
								muonP12.push_back(pFactory.particle(muon2TT, muon_mass, chi, ndf, muon_sigma));
								muonP34.push_back(pFactory.particle(muon3TT, muon_mass, chi, ndf, muon_sigma));
								muonP34.push_back(pFactory.particle(muon4TT, muon_mass, chi, ndf, muon_sigma));

								///Reconstruct J/Psi decay///
								RefCountedKinematicTree Jpsi1 = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2 = kpvFitter.fit(muonP34);

								RefCountedKinematicTree Jpsi1noMCJJ = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCJJ = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCYY = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCYY = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCpsi2spsi2s = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCpsi2spsi2s = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCpsi2sJ = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCpsi2sJ = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCYJ = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCYJ = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCYpsi2s = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCYpsi2s = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCY12mumu = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCY12mumu = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCY34mumu = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCY34mumu = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCJ12mumu = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCJ12mumu = kpvFitter.fit(muonP34);
								RefCountedKinematicTree Jpsi1noMCJ34mumu = kpvFitter.fit(muonP12);
								RefCountedKinematicTree Jpsi2noMCJ34mumu = kpvFitter.fit(muonP34);

								////Start robust check if hypothetical vrtx is compatible with particles  
								if (Jpsi1->isValid() && Jpsi2->isValid()) //continue;
								{
									trackJpsi1.push_back(recoMu1); trackJpsi1.push_back(recoMu2);
									tmpJpsi1hitVrtx = GetHitsBefore(iSetup,trackJpsi1,Jpsi1);
									tmpJpsi1missVrtx = GetMissesAfter(iSetup,trackJpsi1,Jpsi1);

									trackJpsi2.push_back(recoMu3); trackJpsi2.push_back(recoMu4);
									tmpJpsi2hitVrtx = GetHitsBefore(iSetup,trackJpsi2,Jpsi2);
									tmpJpsi2missVrtx = GetMissesAfter(iSetup,trackJpsi2,Jpsi2);

									////the Not constrained J/psi fit
									Jpsi1->movePointerToTheTop();
									Jpsi2->movePointerToTheTop();
									RefCountedKinematicParticle Jpsi1_part = Jpsi1->currentParticle();
									RefCountedKinematicParticle Jpsi2_part = Jpsi2->currentParticle();	
									RefCountedKinematicVertex myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
									RefCountedKinematicVertex myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
									SVector3 myJpsi1Jpsi2distanceVector2DDXY( myJpsi1DecayVtx->position().x() -myJpsi2DecayVtx->position().x(), myJpsi1DecayVtx->position().y() -myJpsi2DecayVtx->position().y(), 0 );
									myJpsi1Jpsi2DisXYtmp = ROOT::Math::Mag(myJpsi1Jpsi2distanceVector2DDXY);
									SVector3 myJpsi1Jpsi2distanceVector2DDZ( 0, 0, myJpsi1DecayVtx->position().z() -myJpsi2DecayVtx->position().z() );
									myJpsi1Jpsi2DisZtmp = ROOT::Math::Mag(myJpsi1Jpsi2distanceVector2DDZ);

									tmpCTauJpsi1 = GetcTau(myJpsi1DecayVtx,Jpsi1_part,theBeamSpotV);
									tmpCTauErrJpsi1 = GetcTauErr(myJpsi1DecayVtx,Jpsi1_part,theBeamSpotV);
									tmpCTauJpsi2 = GetcTau(myJpsi2DecayVtx,Jpsi2_part,theBeamSpotV);
									tmpCTauErrJpsi2 = GetcTauErr(myJpsi2DecayVtx,Jpsi2_part,theBeamSpotV);

									myJpsi1massmasstmp=Jpsi1_part->currentState().mass();
									myJpsi2massmasstmp=Jpsi2_part->currentState().mass();
									if(Jpsi1_part->currentState().kinematicParametersError().matrix()(6,6)>=0) 
									{myJpsi1massmasserrtmp=sqrt(Jpsi1_part->currentState().kinematicParametersError().matrix()(6,6));}
									if(Jpsi2_part->currentState().kinematicParametersError().matrix()(6,6)>=0) 
									{myJpsi2massmasserrtmp=sqrt(Jpsi2_part->currentState().kinematicParametersError().matrix()(6,6));}

									tmpJpsi1ChiProb = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
									tmpJpsi2ChiProb = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));		

									//added by yik for various mass constraint
									if(doJPsiMassCost) {
										RefCountedKinematicTree Chi1_bTree;
										RefCountedKinematicParticle MyChi1_part;

										//JJ assumption
										jp1 = myJmass;  jp_m_sigma1 = myJmasserr;
										jp2 = myJmass;  jp_m_sigma2 = myJmasserr;
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCJJ);} catch (VertexException const& x) {  cout<<"mu12 vertex exception with mass constrainted to J!"<<endl; }
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCJJ);} catch (VertexException const& x) {  cout<<"mu34 vertex exception with mass constrainted to J!"<<endl; }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi1->movePointerToTheTop();
											Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);				 
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); } catch (VertexException const& x) {isagoodfit=false;   cout<<"mu12 and mu34 vertex exception with mu12 and mu34 constrained to JJ"<<endl;}
											if(Chi1_bTree->isValid() &&  isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234JJTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234JJTmp = jpsi1KP.momentum().x();
												myX1Py1234JJTmp = jpsi1KP.momentum().y();
												myX1Pz1234JJTmp = jpsi1KP.momentum().z();
												myX1M1234JJTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234JJTmp = jpsi2KP.momentum().x();
												myX2Py1234JJTmp = jpsi2KP.momentum().y();
												myX2Pz1234JJTmp = jpsi2KP.momentum().z();
												myX2M1234JJTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												RefCountedKinematicVertex myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												RefCountedKinematicVertex myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234JJtmp=MyChi1_part->currentState().mass();	
												myX1JJChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2JJChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));
											}//if(Chi1_bTree->isValid()) 
										}//if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) 
										delete jpsi_c1; delete jpsi_c2;
										//end JJ assuption
										//YY assumption
										jp1 = myYmass;  jp_m_sigma1 = myYmasserr;
										jp2 = myYmass;  jp_m_sigma2 = myYmasserr;	
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCYY);} catch (VertexException const& x) {   cout<<"mu12 vertex exception with mass constrainted to Y!"<<endl; }
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCYY);} catch (VertexException const& x) {   cout<<"mu34 vertex exception with mass constrainted to Y!"<<endl; }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi1->movePointerToTheTop();
											Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{ Chi1_bTree = kpvFitter.fit(Chi_1); } catch (VertexException const& x) {isagoodfit=false; cout<<"mu12 and mu34 vertex exception with mu12 and mu34 constrained to YY"<<endl;}
											if(Chi1_bTree->isValid() && isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234YYTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234YYTmp = jpsi1KP.momentum().x();
												myX1Py1234YYTmp = jpsi1KP.momentum().y();
												myX1Pz1234YYTmp = jpsi1KP.momentum().z();
												myX1M1234YYTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234YYTmp = jpsi2KP.momentum().x();
												myX2Py1234YYTmp = jpsi2KP.momentum().y();
												myX2Pz1234YYTmp = jpsi2KP.momentum().z();
												myX2M1234YYTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234YYtmp=MyChi1_part->currentState().mass();	
												myX1YYChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2YYChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
											}//if(Chi1_bTree->isValid()) 
										}//if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) 
										delete jpsi_c1; delete jpsi_c2;
										//end YY assuption
										//psi2spsi2s assumption
										jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;
										jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;	
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCpsi2spsi2s);}
										catch (VertexException const& x) {   }
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCpsi2spsi2s); }
										catch (VertexException const& x) {    }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi1->movePointerToTheTop();
											Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false; 	 }
											if(Chi1_bTree->isValid() && isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234psi2spsi2sTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234psi2spsi2sTmp = jpsi1KP.momentum().x();
												myX1Py1234psi2spsi2sTmp = jpsi1KP.momentum().y();
												myX1Pz1234psi2spsi2sTmp = jpsi1KP.momentum().z();
												myX1M1234psi2spsi2sTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234psi2spsi2sTmp = jpsi2KP.momentum().x();
												myX2Py1234psi2spsi2sTmp = jpsi2KP.momentum().y();
												myX2Pz1234psi2spsi2sTmp = jpsi2KP.momentum().z();
												myX2M1234psi2spsi2sTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234psi2spsi2stmp=MyChi1_part->currentState().mass();	
												myX1psi2spsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2psi2spsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end psi2spsi2s assumption
										//psi2sJ assumption
										if(myJpsi1massmasstmp>myJpsi2massmasstmp)
										{
											jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;
											jp2 = myJmass;   jp_m_sigma2 = myJmasserr;			    
										}
										else
										{
											jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;
											jp1 = myJmass;   jp_m_sigma1 = myJmasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCpsi2sJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCpsi2sJ); }
										catch (VertexException const& x) {    }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi1->movePointerToTheTop();
											Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false;  }
											if(Chi1_bTree->isValid() && isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234psi2sJTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234psi2sJTmp = jpsi1KP.momentum().x();
												myX1Py1234psi2sJTmp = jpsi1KP.momentum().y();
												myX1Pz1234psi2sJTmp = jpsi1KP.momentum().z();
												myX1M1234psi2sJTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234psi2sJTmp = jpsi2KP.momentum().x();
												myX2Py1234psi2sJTmp = jpsi2KP.momentum().y();
												myX2Pz1234psi2sJTmp = jpsi2KP.momentum().z();
												myX2M1234psi2sJTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234psi2sJtmp=MyChi1_part->currentState().mass();	
												myX1psi2sJChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2psi2sJChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end psi2sJ assuption
										//YJ assumption
										if(myJpsi1massmasstmp>myJpsi2massmasstmp)
										{
											jp1 = myYmass;      jp_m_sigma1 = myYmasserr;
											jp2 = myJmass;   jp_m_sigma2 = myJmasserr;			    
										}
										else
										{
											jp2 = myYmass;      jp_m_sigma2 = myYmasserr;
											jp1 = myJmass;   jp_m_sigma1 = myJmasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCYJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCYJ); }
										catch (VertexException const& x) {    }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi1->movePointerToTheTop();
											Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false;    }
											if(Chi1_bTree->isValid() && isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234YJTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234YJTmp = jpsi1KP.momentum().x();
												myX1Py1234YJTmp = jpsi1KP.momentum().y();
												myX1Pz1234YJTmp = jpsi1KP.momentum().z();
												myX1M1234YJTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234YJTmp = jpsi2KP.momentum().x();
												myX2Py1234YJTmp = jpsi2KP.momentum().y();
												myX2Pz1234YJTmp = jpsi2KP.momentum().z();
												myX2M1234YJTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234YJtmp=MyChi1_part->currentState().mass();	
												myX1YJChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2YJChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end YJ assuption
										//Ypsi2s assumption
										if(myJpsi1massmasstmp>myJpsi2massmasstmp)
										{
											jp1 = myYmass;      jp_m_sigma1 = myYmasserr;
											jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;			    
										}
										else
										{
											jp2 = myYmass;      jp_m_sigma2 = myYmasserr;
											jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCYpsi2s);}
										catch (VertexException const& x) {   }
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCYpsi2s); }
										catch (VertexException const& x) {   }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi1->movePointerToTheTop();
											Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false;   }
											if(Chi1_bTree->isValid() && isagoodfit ) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234Ypsi2sTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234Ypsi2sTmp = jpsi1KP.momentum().x();
												myX1Py1234Ypsi2sTmp = jpsi1KP.momentum().y();
												myX1Pz1234Ypsi2sTmp = jpsi1KP.momentum().z();
												myX1M1234Ypsi2sTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234Ypsi2sTmp = jpsi2KP.momentum().x();
												myX2Py1234Ypsi2sTmp = jpsi2KP.momentum().y();
												myX2Pz1234Ypsi2sTmp = jpsi2KP.momentum().z();
												myX2M1234Ypsi2sTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234Ypsi2stmp=MyChi1_part->currentState().mass();	
												myX1Ypsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2Ypsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;		
										//end Ypsi2s assuption
										//Ymumu assumption
										//Y12mumu		 
										jp1 = myYmass;      jp_m_sigma1 = myYmasserr;		
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCY12mumu);}
										catch (VertexException const& x) {  }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {		
											Jpsi1->movePointerToTheTop();
											Jpsi2 = Jpsi2noMCY12mumu; Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false;  	 }
											if(Chi1_bTree->isValid() && isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234Y12mumuTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234Y12mumuTmp = jpsi1KP.momentum().x();
												myX1Py1234Y12mumuTmp = jpsi1KP.momentum().y();
												myX1Pz1234Y12mumuTmp = jpsi1KP.momentum().z();
												myX1M1234Y12mumuTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234Y12mumuTmp = jpsi2KP.momentum().x();
												myX2Py1234Y12mumuTmp = jpsi2KP.momentum().y();
												myX2Pz1234Y12mumuTmp = jpsi2KP.momentum().z();
												myX2M1234Y12mumuTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234Y12mumutmp=MyChi1_part->currentState().mass();	
												myX1Y12mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2Y12mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; 
										//delete jpsi_c1; delete jpsi_c2;
										//Y34mumu		 
										jp2 = myYmass;      jp_m_sigma2 = myYmasserr;		
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCY34mumu); }
										catch (VertexException const& x) {  }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi2->movePointerToTheTop();
											Jpsi1 = Jpsi1noMCY34mumu; Jpsi1->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false; }
											if(Chi1_bTree->isValid() && isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234Y34mumuTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234Y34mumuTmp = jpsi1KP.momentum().x();
												myX1Py1234Y34mumuTmp = jpsi1KP.momentum().y();
												myX1Pz1234Y34mumuTmp = jpsi1KP.momentum().z();
												myX1M1234Y34mumuTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234Y34mumuTmp = jpsi2KP.momentum().x();
												myX2Py1234Y34mumuTmp = jpsi2KP.momentum().y();
												myX2Pz1234Y34mumuTmp = jpsi2KP.momentum().z();
												myX2M1234Y34mumuTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234Y34mumutmp=MyChi1_part->currentState().mass();	
												myX1Y34mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2Y34mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c2;
										//end Ymumu assuption
										//Jmumu assumption
										//J12mumu		 
										jp1 = myJmass;      jp_m_sigma1 = myJmasserr;		
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										try{ Jpsi1 = csFitter.fit(jpsi_c1,Jpsi1noMCJ12mumu);}
										catch (VertexException const& x) {  }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi1->movePointerToTheTop();
											Jpsi2 = Jpsi2noMCJ12mumu; Jpsi2->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false; }
											if(Chi1_bTree->isValid() && isagoodfit) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234J12mumuTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234J12mumuTmp = jpsi1KP.momentum().x();
												myX1Py1234J12mumuTmp = jpsi1KP.momentum().y();
												myX1Pz1234J12mumuTmp = jpsi1KP.momentum().z();
												myX1M1234J12mumuTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234J12mumuTmp = jpsi2KP.momentum().x();
												myX2Py1234J12mumuTmp = jpsi2KP.momentum().y();
												myX2Pz1234J12mumuTmp = jpsi2KP.momentum().z();
												myX2M1234J12mumuTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234J12mumutmp=MyChi1_part->currentState().mass();	
												myX1J12mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2J12mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1;
										//J34mumu
										jp2 = myJmass;      jp_m_sigma2 = myJmasserr;		
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi2 = csFitter.fit(jpsi_c2,Jpsi2noMCJ34mumu); }
										catch (VertexException const& x) {   }
										if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) {
											Jpsi2->movePointerToTheTop();
											Jpsi1 = Jpsi1noMCJ34mumu; Jpsi1->movePointerToTheTop();		
											Jpsi1_part = Jpsi1->currentParticle();
											Jpsi2_part = Jpsi2->currentParticle();
											if( Chi_1.size()>0 ) { Chi_1.clear(); } 
											Chi_1.push_back(Jpsi1_part);
											Chi_1.push_back(Jpsi2_part);		
											bool isagoodfit=true;
											try{  Chi1_bTree = kpvFitter.fit(Chi_1); }
											catch (VertexException const& x) { isagoodfit=false;  	 }
											if( isagoodfit && Chi1_bTree->isValid() ) {
												//Jingqing Zhang added
												Chi1_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi1Jpsi2Vertex = Chi1_bTree->currentDecayVertex();
												my4muVtxCL1234J34mumuTmp = ChiSquaredProbability((double)myJpsi1Jpsi2Vertex->chiSquared(), (double)myJpsi1Jpsi2Vertex->degreesOfFreedom());
												Chi1_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi1In2JpsiVertex = Chi1_bTree->currentParticle();
												Chi1_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi2In2JpsiVertex = Chi1_bTree->currentParticle();
												KinematicParameters jpsi1KP = jpsi1In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi2KP = jpsi2In2JpsiVertex->currentState().kinematicParameters();
												myX1Px1234J34mumuTmp = jpsi1KP.momentum().x();
												myX1Py1234J34mumuTmp = jpsi1KP.momentum().y();
												myX1Pz1234J34mumuTmp = jpsi1KP.momentum().z();
												myX1M1234J34mumuTmp = jpsi1In2JpsiVertex->currentState().mass();
												myX2Px1234J34mumuTmp = jpsi2KP.momentum().x();
												myX2Py1234J34mumuTmp = jpsi2KP.momentum().y();
												myX2Pz1234J34mumuTmp = jpsi2KP.momentum().z();
												myX2M1234J34mumuTmp = jpsi2In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi1DecayVtx = Jpsi1->currentDecayVertex();
												myJpsi2DecayVtx = Jpsi2->currentDecayVertex();
												Chi1_bTree->movePointerToTheTop();
												MyChi1_part = Chi1_bTree->currentParticle();
												mymass1234J34mumutmp=MyChi1_part->currentState().mass();	
												myX1J34mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi1DecayVtx->chiSquared()), (double) (myJpsi1DecayVtx->degreesOfFreedom()));
												myX2J34mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi2DecayVtx->chiSquared()), (double) (myJpsi2DecayVtx->degreesOfFreedom()));	     
												//end Jmumu assuption
											}//if(Chi1_bTree->isValid()) 
										}//if(Jpsi1->isEmpty()!=true && Jpsi2->isEmpty()!=true) 		
										delete jpsi_c2;		
									}//if(doJPsiMassCost)
									//end added by yik for various mass constraint
								}//if Jpsi1 and Jpsi2 valid		  
							} /// end if(track1+track2=0)

							if(muon1TT.charge()+muon3TT.charge()==0)  {
								muonP13.push_back(pFactory.particle(muon1TT, muon_mass, chi, ndf, muon_sigma));
								muonP13.push_back(pFactory.particle(muon3TT, muon_mass, chi, ndf, muon_sigma));
								muonP24.push_back(pFactory.particle(muon2TT, muon_mass, chi, ndf, muon_sigma));
								muonP24.push_back(pFactory.particle(muon4TT, muon_mass, chi, ndf, muon_sigma));

								///Reconstruct J/Psi decay///
								RefCountedKinematicTree Jpsi3 = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4 = kpvFitter.fit(muonP24);

								RefCountedKinematicTree Jpsi3noMCJJ = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCJJ = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCYY = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCYY = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCpsi2spsi2s = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCpsi2spsi2s = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCpsi2sJ = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCpsi2sJ = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCYJ = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCYJ = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCYpsi2s = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCYpsi2s = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCY13mumu = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCY13mumu = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCY24mumu = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCY24mumu = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCJ13mumu = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCJ13mumu = kpvFitter.fit(muonP24);
								RefCountedKinematicTree Jpsi3noMCJ24mumu = kpvFitter.fit(muonP13);
								RefCountedKinematicTree Jpsi4noMCJ24mumu = kpvFitter.fit(muonP24);


								if (Jpsi3->isValid() && Jpsi4->isValid()) //continue;
								{
									///Start robust check if hypothetical vrtx is compatible with particles  
									trackJpsi3.push_back(recoMu1); trackJpsi3.push_back(recoMu3);
									tmpJpsi3hitVrtx = GetHitsBefore(iSetup,trackJpsi3,Jpsi3);
									tmpJpsi3missVrtx = GetMissesAfter(iSetup,trackJpsi3,Jpsi3);

									trackJpsi4.push_back(recoMu2); trackJpsi4.push_back(recoMu4);
									tmpJpsi4hitVrtx = GetHitsBefore(iSetup,trackJpsi4,Jpsi4);
									tmpJpsi4missVrtx = GetMissesAfter(iSetup,trackJpsi4,Jpsi4);

									Jpsi3->movePointerToTheTop();
									Jpsi4->movePointerToTheTop();
									RefCountedKinematicParticle Jpsi3_part = Jpsi3->currentParticle();
									RefCountedKinematicParticle Jpsi4_part = Jpsi4->currentParticle();
									RefCountedKinematicVertex myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
									RefCountedKinematicVertex myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
									SVector3 myJpsi3Jpsi4distanceVector2DDXY( myJpsi3DecayVtx->position().x() -myJpsi4DecayVtx->position().x() , myJpsi3DecayVtx->position().y() -myJpsi4DecayVtx->position().y() , 0 );
									myJpsi3Jpsi4DisXYtmp = ROOT::Math::Mag(myJpsi3Jpsi4distanceVector2DDXY);
									SVector3 myJpsi3Jpsi4distanceVector2DDZ( 0, 0, myJpsi3DecayVtx->position().z() -myJpsi4DecayVtx->position().z() );
									myJpsi3Jpsi4DisZtmp = ROOT::Math::Mag(myJpsi3Jpsi4distanceVector2DDZ);
									tmpCTauJpsi3 = GetcTau(myJpsi3DecayVtx,Jpsi3_part,theBeamSpotV);
									tmpCTauErrJpsi3 = GetcTauErr(myJpsi3DecayVtx,Jpsi3_part,theBeamSpotV);
									tmpCTauJpsi4 = GetcTau(myJpsi4DecayVtx,Jpsi4_part,theBeamSpotV);
									tmpCTauErrJpsi4 = GetcTauErr(myJpsi4DecayVtx,Jpsi4_part,theBeamSpotV);

									myJpsi3massmasstmp=Jpsi3_part->currentState().mass();
									myJpsi4massmasstmp=Jpsi4_part->currentState().mass();
									if(Jpsi3_part->currentState().kinematicParametersError().matrix()(6,6)>=0) 
									{myJpsi3massmasserrtmp=sqrt(Jpsi3_part->currentState().kinematicParametersError().matrix()(6,6));}
									if(Jpsi4_part->currentState().kinematicParametersError().matrix()(6,6)>=0) 
									{myJpsi4massmasserrtmp=sqrt(Jpsi4_part->currentState().kinematicParametersError().matrix()(6,6));}

									tmpJpsi3ChiProb = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
									tmpJpsi4ChiProb = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));

									//added by yik for various mass constraint
									if(doJPsiMassCost) {
										RefCountedKinematicTree Chi2_bTree;
										RefCountedKinematicParticle MyChi2_part; 
										//JJ assumption
										jp1 = myJmass;  jp_m_sigma1 = myJmasserr;
										jp2 = myJmass;  jp_m_sigma2 = myJmasserr;
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCJJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCJJ); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4->movePointerToTheTop();
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(  isagoodfit && Chi2_bTree->isValid()  ) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324JJTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324JJTmp = jpsi3KP.momentum().x();
												myX3Py1324JJTmp = jpsi3KP.momentum().y();
												myX3Pz1324JJTmp = jpsi3KP.momentum().z();
												myX3M1324JJTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324JJTmp = jpsi4KP.momentum().x();
												myX4Py1324JJTmp = jpsi4KP.momentum().y();
												myX4Pz1324JJTmp = jpsi4KP.momentum().z();
												myX4M1324JJTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												RefCountedKinematicVertex myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												RefCountedKinematicVertex myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324JJtmp=MyChi2_part->currentState().mass();	
												myX3JJChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4JJChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end JJ assuption

										//YY assumption
										jp1 = myYmass;  jp_m_sigma1 = myYmasserr;
										jp2 = myYmass;  jp_m_sigma2 = myYmasserr;	
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCYY);}
										catch (VertexException const& x) {   }
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCYY); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324YYTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324YYTmp = jpsi3KP.momentum().x();
												myX3Py1324YYTmp = jpsi3KP.momentum().y();
												myX3Pz1324YYTmp = jpsi3KP.momentum().z();
												myX3M1324YYTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324YYTmp = jpsi4KP.momentum().x();
												myX4Py1324YYTmp = jpsi4KP.momentum().y();
												myX4Pz1324YYTmp = jpsi4KP.momentum().z();
												myX4M1324YYTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324YYtmp=MyChi2_part->currentState().mass();	
												myX3YYChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4YYChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end YY assuption
										//psi2spsi2s assumption
										jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;
										jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;	
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCpsi2spsi2s);}
										catch (VertexException const& x) {   }
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCpsi2spsi2s); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324psi2spsi2sTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324psi2spsi2sTmp = jpsi3KP.momentum().x();
												myX3Py1324psi2spsi2sTmp = jpsi3KP.momentum().y();
												myX3Pz1324psi2spsi2sTmp = jpsi3KP.momentum().z();
												myX3M1324psi2spsi2sTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324psi2spsi2sTmp = jpsi4KP.momentum().x();
												myX4Py1324psi2spsi2sTmp = jpsi4KP.momentum().y();
												myX4Pz1324psi2spsi2sTmp = jpsi4KP.momentum().z();
												myX4M1324psi2spsi2sTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324psi2spsi2stmp=MyChi2_part->currentState().mass();	
												myX3psi2spsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4psi2spsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										//end psi2spsi2s assumption
										delete jpsi_c1; delete jpsi_c2;
										//psi2sJ assumption		
										if(myJpsi3massmasstmp>myJpsi4massmasstmp)
										{
											jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;
											jp2 = myJmass;   jp_m_sigma2 = myJmasserr;			    
										}
										else
										{
											jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;
											jp1 = myJmass;   jp_m_sigma1 = myJmasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCpsi2sJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCpsi2sJ); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324psi2sJTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324psi2sJTmp = jpsi3KP.momentum().x();
												myX3Py1324psi2sJTmp = jpsi3KP.momentum().y();
												myX3Pz1324psi2sJTmp = jpsi3KP.momentum().z();
												myX3M1324psi2sJTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324psi2sJTmp = jpsi4KP.momentum().x();
												myX4Py1324psi2sJTmp = jpsi4KP.momentum().y();
												myX4Pz1324psi2sJTmp = jpsi4KP.momentum().z();
												myX4M1324psi2sJTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324psi2sJtmp=MyChi2_part->currentState().mass();	
												myX3psi2sJChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4psi2sJChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
												//end psi2sJ assuption
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//YJ assumption
										if(myJpsi3massmasstmp>myJpsi4massmasstmp)
										{
											jp1 = myYmass;      jp_m_sigma1 = myYmasserr;
											jp2 = myJmass;   jp_m_sigma2 = myJmasserr;			    
										}
										else
										{
											jp2 = myYmass;      jp_m_sigma2 = myYmasserr;
											jp1 = myJmass;   jp_m_sigma1 = myJmasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCYJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCYJ); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324YJTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324YJTmp = jpsi3KP.momentum().x();
												myX3Py1324YJTmp = jpsi3KP.momentum().y();
												myX3Pz1324YJTmp = jpsi3KP.momentum().z();
												myX3M1324YJTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324YJTmp = jpsi4KP.momentum().x();
												myX4Py1324YJTmp = jpsi4KP.momentum().y();
												myX4Pz1324YJTmp = jpsi4KP.momentum().z();
												myX4M1324YJTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324YJtmp=MyChi2_part->currentState().mass();	
												myX3YJChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4YJChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end YJ assuption
										//Ypsi2s assumption
										if(myJpsi3massmasstmp>myJpsi4massmasstmp)
										{
											jp1 = myYmass;      jp_m_sigma1 = myYmasserr;
											jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;			    
										}
										else
										{
											jp2 = myYmass;      jp_m_sigma2 = myYmasserr;
											jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCYpsi2s);}
										catch (VertexException const& x) {   }
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCYpsi2s); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324Ypsi2sTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324Ypsi2sTmp = jpsi3KP.momentum().x();
												myX3Py1324Ypsi2sTmp = jpsi3KP.momentum().y();
												myX3Pz1324Ypsi2sTmp = jpsi3KP.momentum().z();
												myX3M1324Ypsi2sTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324Ypsi2sTmp = jpsi4KP.momentum().x();
												myX4Py1324Ypsi2sTmp = jpsi4KP.momentum().y();
												myX4Pz1324Ypsi2sTmp = jpsi4KP.momentum().z();
												myX4M1324Ypsi2sTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324Ypsi2stmp=MyChi2_part->currentState().mass();	
												myX3Ypsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4Ypsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end Ypsi2s assuption
										//Ymumu assumption
										//Y13mumu		 
										jp1 = myYmass;      jp_m_sigma1 = myYmasserr;		
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCY13mumu);}
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4 = Jpsi4noMCY13mumu; Jpsi4->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324Y13mumuTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324Y13mumuTmp = jpsi3KP.momentum().x();
												myX3Py1324Y13mumuTmp = jpsi3KP.momentum().y();
												myX3Pz1324Y13mumuTmp = jpsi3KP.momentum().z();
												myX3M1324Y13mumuTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324Y13mumuTmp = jpsi4KP.momentum().x();
												myX4Py1324Y13mumuTmp = jpsi4KP.momentum().y();
												myX4Pz1324Y13mumuTmp = jpsi4KP.momentum().z();
												myX4M1324Y13mumuTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324Y13mumutmp=MyChi2_part->currentState().mass();	
												myX3Y13mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4Y13mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; 
										//Y24mumu		 
										jp2 = myYmass;      jp_m_sigma2 = myYmasserr;		
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCY24mumu); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {		
											Jpsi4->movePointerToTheTop();
											Jpsi3 = Jpsi3noMCY24mumu; Jpsi3->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324Y24mumuTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324Y24mumuTmp = jpsi3KP.momentum().x();
												myX3Py1324Y24mumuTmp = jpsi3KP.momentum().y();
												myX3Pz1324Y24mumuTmp = jpsi3KP.momentum().z();
												myX3M1324Y24mumuTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324Y24mumuTmp = jpsi4KP.momentum().x();
												myX4Py1324Y24mumuTmp = jpsi4KP.momentum().y();
												myX4Pz1324Y24mumuTmp = jpsi4KP.momentum().z();
												myX4M1324Y24mumuTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324Y24mumutmp=MyChi2_part->currentState().mass();	
												myX3Y24mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4Y24mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c2;
										//end Ymumu assuption
										//Jmumu assumption
										//J13mumu		 
										jp1 = myJmass;      jp_m_sigma1 = myJmasserr;		
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										try{ Jpsi3 = csFitter.fit(jpsi_c1,Jpsi3noMCJ13mumu);}
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi3->movePointerToTheTop();
											Jpsi4 = Jpsi4noMCJ13mumu; Jpsi4->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324J13mumuTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324J13mumuTmp = jpsi3KP.momentum().x();
												myX3Py1324J13mumuTmp = jpsi3KP.momentum().y();
												myX3Pz1324J13mumuTmp = jpsi3KP.momentum().z();
												myX3M1324J13mumuTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324J13mumuTmp = jpsi4KP.momentum().x();
												myX4Py1324J13mumuTmp = jpsi4KP.momentum().y();
												myX4Pz1324J13mumuTmp = jpsi4KP.momentum().z();
												myX4M1324J13mumuTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324J13mumutmp=MyChi2_part->currentState().mass();	
												myX3J13mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4J13mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; 
										//J24mumu		 
										jp2 = myJmass;      jp_m_sigma2 = myJmasserr;		
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi4 = csFitter.fit(jpsi_c2,Jpsi4noMCJ24mumu); }
										catch (VertexException const& x) {   }
										if(Jpsi3->isEmpty()!=true && Jpsi4->isEmpty()!=true) {
											Jpsi4->movePointerToTheTop();
											Jpsi3 = Jpsi3noMCJ24mumu; Jpsi3->movePointerToTheTop();		
											Jpsi3_part = Jpsi3->currentParticle();
											Jpsi4_part = Jpsi4->currentParticle();
											if( Chi_2.size()>0 ) { Chi_2.clear(); } 
											Chi_2.push_back(Jpsi3_part);
											Chi_2.push_back(Jpsi4_part);		
											bool isagoodfit=true;
											try{  Chi2_bTree = kpvFitter.fit(Chi_2); }
											catch (VertexException const& x) {  isagoodfit=false;  }
											if(isagoodfit && Chi2_bTree->isValid()) {
												//Jingqing Zhang added
												Chi2_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi3Jpsi4Vertex = Chi2_bTree->currentDecayVertex();
												my4muVtxCL1324J24mumuTmp = ChiSquaredProbability((double)myJpsi3Jpsi4Vertex->chiSquared(), (double)myJpsi3Jpsi4Vertex->degreesOfFreedom());
												Chi2_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi3In2JpsiVertex = Chi2_bTree->currentParticle();
												Chi2_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi4In2JpsiVertex = Chi2_bTree->currentParticle();
												KinematicParameters jpsi3KP = jpsi3In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi4KP = jpsi4In2JpsiVertex->currentState().kinematicParameters();
												myX3Px1324J24mumuTmp = jpsi3KP.momentum().x();
												myX3Py1324J24mumuTmp = jpsi3KP.momentum().y();
												myX3Pz1324J24mumuTmp = jpsi3KP.momentum().z();
												myX3M1324J24mumuTmp = jpsi3In2JpsiVertex->currentState().mass();
												myX4Px1324J24mumuTmp = jpsi4KP.momentum().x();
												myX4Py1324J24mumuTmp = jpsi4KP.momentum().y();
												myX4Pz1324J24mumuTmp = jpsi4KP.momentum().z();
												myX4M1324J24mumuTmp = jpsi4In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi3DecayVtx = Jpsi3->currentDecayVertex();
												myJpsi4DecayVtx = Jpsi4->currentDecayVertex();
												Chi2_bTree->movePointerToTheTop();
												MyChi2_part = Chi2_bTree->currentParticle();
												mymass1324J24mumutmp=MyChi2_part->currentState().mass();	
												myX3J24mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi3DecayVtx->chiSquared()), (double) (myJpsi3DecayVtx->degreesOfFreedom()));
												myX4J24mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi4DecayVtx->chiSquared()), (double) (myJpsi4DecayVtx->degreesOfFreedom()));	     
											}
										}
										//end Jmumu assuption
										delete jpsi_c2;
									}
									//end added by yik for various mass constraint

								} //if Jpsi3 Jpsi4 valid

							}/// if track1+track3 =0 


							if(muon1TT.charge()+muon4TT.charge()==0)  {
								muonP14.push_back(pFactory.particle(muon1TT, muon_mass, chi, ndf, muon_sigma));
								muonP14.push_back(pFactory.particle(muon4TT, muon_mass, chi, ndf, muon_sigma));
								muonP23.push_back(pFactory.particle(muon2TT, muon_mass, chi, ndf, muon_sigma));
								muonP23.push_back(pFactory.particle(muon3TT, muon_mass, chi, ndf, muon_sigma));

								///Reconstruct J/Psi decay///
								RefCountedKinematicTree Jpsi5 = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6 = kpvFitter.fit(muonP23);

								RefCountedKinematicTree Jpsi5noMCJJ = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCJJ = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCYY = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCYY = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCpsi2spsi2s = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCpsi2spsi2s = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCpsi2sJ = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCpsi2sJ = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCYJ = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCYJ = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCYpsi2s = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCYpsi2s = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCY14mumu = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCY14mumu = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCY23mumu = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCY23mumu = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCJ14mumu = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCJ14mumu = kpvFitter.fit(muonP23);
								RefCountedKinematicTree Jpsi5noMCJ23mumu = kpvFitter.fit(muonP14);
								RefCountedKinematicTree Jpsi6noMCJ23mumu = kpvFitter.fit(muonP23);

								if (Jpsi5->isValid() && Jpsi6->isValid()) //continue;
								{
									///Start robust check if hypothetical vrtx is compatible with particles  
									trackJpsi5.push_back(recoMu1); trackJpsi5.push_back(recoMu4);
									tmpJpsi5hitVrtx = GetHitsBefore(iSetup,trackJpsi5,Jpsi5);
									tmpJpsi5missVrtx = GetMissesAfter(iSetup,trackJpsi5,Jpsi5);

									trackJpsi6.push_back(recoMu2); trackJpsi6.push_back(recoMu3);
									tmpJpsi6hitVrtx = GetHitsBefore(iSetup,trackJpsi6,Jpsi6);
									tmpJpsi6missVrtx = GetMissesAfter(iSetup,trackJpsi6,Jpsi6);

									Jpsi5->movePointerToTheTop();
									Jpsi6->movePointerToTheTop();
									RefCountedKinematicParticle Jpsi5_part = Jpsi5->currentParticle();
									RefCountedKinematicParticle Jpsi6_part = Jpsi6->currentParticle();
									RefCountedKinematicVertex myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
									RefCountedKinematicVertex myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
									SVector3 myJpsi5Jpsi6distanceVector2DDXY( myJpsi5DecayVtx->position().x() -myJpsi6DecayVtx->position().x() , myJpsi5DecayVtx->position().y() -myJpsi6DecayVtx->position().y() , 0 );
									myJpsi5Jpsi6DisXYtmp = ROOT::Math::Mag(myJpsi5Jpsi6distanceVector2DDXY);
									SVector3 myJpsi5Jpsi6distanceVector2DDZ( 0, 0, myJpsi5DecayVtx->position().z() -myJpsi6DecayVtx->position().z()  );
									myJpsi5Jpsi6DisZtmp = ROOT::Math::Mag(myJpsi5Jpsi6distanceVector2DDZ);
									tmpCTauJpsi5 = GetcTau(myJpsi5DecayVtx,Jpsi5_part,theBeamSpotV);
									tmpCTauErrJpsi5 = GetcTauErr(myJpsi5DecayVtx,Jpsi5_part,theBeamSpotV);
									tmpCTauJpsi6 = GetcTau(myJpsi6DecayVtx,Jpsi6_part,theBeamSpotV);
									tmpCTauErrJpsi6 = GetcTauErr(myJpsi6DecayVtx,Jpsi6_part,theBeamSpotV);

									myJpsi5massmasstmp=Jpsi5_part->currentState().mass();
									myJpsi6massmasstmp=Jpsi6_part->currentState().mass();
									if(Jpsi5_part->currentState().kinematicParametersError().matrix()(6,6)>=0) 
									{myJpsi5massmasserrtmp=sqrt(Jpsi5_part->currentState().kinematicParametersError().matrix()(6,6));}
									if(Jpsi6_part->currentState().kinematicParametersError().matrix()(6,6)>=0) 
									{myJpsi6massmasserrtmp=sqrt(Jpsi6_part->currentState().kinematicParametersError().matrix()(6,6));}

									tmpJpsi5ChiProb = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
									tmpJpsi6ChiProb = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));

									//added by yik for various mass constraint
									if(doJPsiMassCost) {
										RefCountedKinematicTree Chi3_bTree;
										RefCountedKinematicParticle MyChi3_part; 
										//JJ assumption
										jp1 = myJmass;  jp_m_sigma1 = myJmasserr;
										jp2 = myJmass;  jp_m_sigma2 = myJmasserr;
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCJJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCJJ); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi5->movePointerToTheTop();
											Jpsi6->movePointerToTheTop();		
											RefCountedKinematicParticle Jpsi5_part = Jpsi5->currentParticle();
											RefCountedKinematicParticle Jpsi6_part = Jpsi6->currentParticle();
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423JJTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423JJTmp = jpsi5KP.momentum().x();
												myX5Py1423JJTmp = jpsi5KP.momentum().y();
												myX5Pz1423JJTmp = jpsi5KP.momentum().z();
												myX5M1423JJTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423JJTmp = jpsi6KP.momentum().x();
												myX6Py1423JJTmp = jpsi6KP.momentum().y();
												myX6Pz1423JJTmp = jpsi6KP.momentum().z();
												myX6M1423JJTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423JJtmp=MyChi3_part->currentState().mass();	
												myX5JJChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6JJChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end JJ assuption		
										//YY assumption
										jp1 = myYmass;  jp_m_sigma1 = myYmasserr;
										jp2 = myYmass;  jp_m_sigma2 = myYmasserr;	
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCYY);}
										catch (VertexException const& x) {   }
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCYY); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi5->movePointerToTheTop();
											Jpsi6->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423YYTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423YYTmp = jpsi5KP.momentum().x();
												myX5Py1423YYTmp = jpsi5KP.momentum().y();
												myX5Pz1423YYTmp = jpsi5KP.momentum().z();
												myX5M1423YYTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423YYTmp = jpsi6KP.momentum().x();
												myX6Py1423YYTmp = jpsi6KP.momentum().y();
												myX6Pz1423YYTmp = jpsi6KP.momentum().z();
												myX6M1423YYTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423YYtmp=MyChi3_part->currentState().mass();	
												myX5YYChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6YYChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end YY assuption
										//psi2spsi2s assumption
										jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;
										jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;	
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCpsi2spsi2s);}
										catch (VertexException const& x) {   }
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCpsi2spsi2s); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi5->movePointerToTheTop();
											Jpsi6->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423psi2spsi2sTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423psi2spsi2sTmp = jpsi5KP.momentum().x();
												myX5Py1423psi2spsi2sTmp = jpsi5KP.momentum().y();
												myX5Pz1423psi2spsi2sTmp = jpsi5KP.momentum().z();
												myX5M1423psi2spsi2sTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423psi2spsi2sTmp = jpsi6KP.momentum().x();
												myX6Py1423psi2spsi2sTmp = jpsi6KP.momentum().y();
												myX6Pz1423psi2spsi2sTmp = jpsi6KP.momentum().z();
												myX6M1423psi2spsi2sTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423psi2spsi2stmp=MyChi3_part->currentState().mass();	
												myX5psi2spsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6psi2spsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end psi2spsi2s assumption
										//psi2sJ assumption		
										if(myJpsi5massmasstmp>myJpsi6massmasstmp)
										{
											jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;
											jp2 = myJmass;   jp_m_sigma2 = myJmasserr;			    
										}
										else
										{
											jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;
											jp1 = myJmass;   jp_m_sigma1 = myJmasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCpsi2sJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCpsi2sJ); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {		
											Jpsi5->movePointerToTheTop();
											Jpsi6->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423psi2sJTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423psi2sJTmp = jpsi5KP.momentum().x();
												myX5Py1423psi2sJTmp = jpsi5KP.momentum().y();
												myX5Pz1423psi2sJTmp = jpsi5KP.momentum().z();
												myX5M1423psi2sJTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423psi2sJTmp = jpsi6KP.momentum().x();
												myX6Py1423psi2sJTmp = jpsi6KP.momentum().y();
												myX6Pz1423psi2sJTmp = jpsi6KP.momentum().z();
												myX6M1423psi2sJTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423psi2sJtmp=MyChi3_part->currentState().mass();	
												myX5psi2sJChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6psi2sJChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end psi2sJ assuption
										//YJ assumption
										if(myJpsi5massmasstmp>myJpsi6massmasstmp)
										{
											jp1 = myYmass;      jp_m_sigma1 = myYmasserr;
											jp2 = myJmass;   jp_m_sigma2 = myJmasserr;			    
										}
										else
										{
											jp2 = myYmass;      jp_m_sigma2 = myYmasserr;
											jp1 = myJmass;   jp_m_sigma1 = myJmasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCYJ);}
										catch (VertexException const& x) {   }
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCYJ); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi5->movePointerToTheTop();
											Jpsi6->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {		
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423YJTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423YJTmp = jpsi5KP.momentum().x();
												myX5Py1423YJTmp = jpsi5KP.momentum().y();
												myX5Pz1423YJTmp = jpsi5KP.momentum().z();
												myX5M1423YJTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423YJTmp = jpsi6KP.momentum().x();
												myX6Py1423YJTmp = jpsi6KP.momentum().y();
												myX6Pz1423YJTmp = jpsi6KP.momentum().z();
												myX6M1423YJTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423YJtmp=MyChi3_part->currentState().mass();	
												myX5YJChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6YJChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end YJ assuption
										//Ypsi2s assumption
										if(myJpsi5massmasstmp>myJpsi6massmasstmp)
										{
											jp1 = myYmass;      jp_m_sigma1 = myYmasserr;
											jp2 = mypsi2smass;  jp_m_sigma2 = mypsi2smasserr;			    
										}
										else
										{
											jp2 = myYmass;      jp_m_sigma2 = myYmasserr;
											jp1 = mypsi2smass;  jp_m_sigma1 = mypsi2smasserr;		
										}
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCYpsi2s);}
										catch (VertexException const& x) {   }
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCYpsi2s); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi5->movePointerToTheTop();
											Jpsi6->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423Ypsi2sTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423Ypsi2sTmp = jpsi5KP.momentum().x();
												myX5Py1423Ypsi2sTmp = jpsi5KP.momentum().y();
												myX5Pz1423Ypsi2sTmp = jpsi5KP.momentum().z();
												myX5M1423Ypsi2sTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423Ypsi2sTmp = jpsi6KP.momentum().x();
												myX6Py1423Ypsi2sTmp = jpsi6KP.momentum().y();
												myX6Pz1423Ypsi2sTmp = jpsi6KP.momentum().z();
												myX6M1423Ypsi2sTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423Ypsi2stmp=MyChi3_part->currentState().mass();	
												myX5Ypsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6Ypsi2sChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; delete jpsi_c2;
										//end Ypsi2s assuption
										//Ymumu assumption
										//Y14mumu		 
										jp1 = myYmass;      jp_m_sigma1 = myYmasserr;		
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCY14mumu);}
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi5->movePointerToTheTop();
											Jpsi6 = Jpsi6noMCY14mumu; Jpsi6->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423Y14mumuTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423Y14mumuTmp = jpsi5KP.momentum().x();
												myX5Py1423Y14mumuTmp = jpsi5KP.momentum().y();
												myX5Pz1423Y14mumuTmp = jpsi5KP.momentum().z();
												myX5M1423Y14mumuTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423Y14mumuTmp = jpsi6KP.momentum().x();
												myX6Py1423Y14mumuTmp = jpsi6KP.momentum().y();
												myX6Pz1423Y14mumuTmp = jpsi6KP.momentum().z();
												myX6M1423Y14mumuTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423Y14mumutmp=MyChi3_part->currentState().mass();	
												myX5Y14mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6Y14mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; 
										//Y23mumu		 
										jp2 = myYmass;      jp_m_sigma2 = myYmasserr;		
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCY23mumu); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi6->movePointerToTheTop();
											Jpsi5 = Jpsi5noMCY23mumu; Jpsi5->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423Y23mumuTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423Y23mumuTmp = jpsi5KP.momentum().x();
												myX5Py1423Y23mumuTmp = jpsi5KP.momentum().y();
												myX5Pz1423Y23mumuTmp = jpsi5KP.momentum().z();
												myX5M1423Y23mumuTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423Y23mumuTmp = jpsi6KP.momentum().x();
												myX6Py1423Y23mumuTmp = jpsi6KP.momentum().y();
												myX6Pz1423Y23mumuTmp = jpsi6KP.momentum().z();
												myX6M1423Y23mumuTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423Y23mumutmp=MyChi3_part->currentState().mass();	
												myX5Y23mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6Y23mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c2;
										//end Ymumu assuption		    
										//Jmumu assumption
										//J14mumu		 
										jp1 = myJmass;      jp_m_sigma1 = myJmasserr;		
										jpsi_c1 = new MassKinematicConstraint(jp1,jp_m_sigma1);
										try{ Jpsi5 = csFitter.fit(jpsi_c1,Jpsi5noMCJ14mumu);}
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi5->movePointerToTheTop();
											Jpsi6 = Jpsi6noMCJ14mumu; Jpsi6->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423J14mumuTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423J14mumuTmp = jpsi5KP.momentum().x();
												myX5Py1423J14mumuTmp = jpsi5KP.momentum().y();
												myX5Pz1423J14mumuTmp = jpsi5KP.momentum().z();
												myX5M1423J14mumuTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423J14mumuTmp = jpsi6KP.momentum().x();
												myX6Py1423J14mumuTmp = jpsi6KP.momentum().y();
												myX6Pz1423J14mumuTmp = jpsi6KP.momentum().z();
												myX6M1423J14mumuTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423J14mumutmp=MyChi3_part->currentState().mass();	
												myX5J14mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6J14mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c1; 
										//J23mumu		 
										jp2 = myJmass;      jp_m_sigma2 = myJmasserr;		
										jpsi_c2 = new MassKinematicConstraint(jp2,jp_m_sigma2);
										try{ Jpsi6 = csFitter.fit(jpsi_c2,Jpsi6noMCJ23mumu); }
										catch (VertexException const& x) {   }
										if(Jpsi5->isEmpty()!=true && Jpsi6->isEmpty()!=true) {
											Jpsi6->movePointerToTheTop();
											Jpsi5 = Jpsi5noMCJ23mumu; Jpsi5->movePointerToTheTop();		
											Jpsi5_part = Jpsi5->currentParticle();
											Jpsi6_part = Jpsi6->currentParticle();
											if( Chi_3.size()>0 ) { Chi_3.clear(); } 
											Chi_3.push_back(Jpsi5_part);
											Chi_3.push_back(Jpsi6_part);		
											bool isagoodfit = true;
											try{  Chi3_bTree = kpvFitter.fit(Chi_3); }
											catch (VertexException const& x) {  isagoodfit = false; }
											if(isagoodfit && Chi3_bTree->isValid()) {
												//Jingqing Zhang added
												Chi3_bTree->movePointerToTheTop();
												RefCountedKinematicVertex myJpsi5Jpsi6Vertex = Chi3_bTree->currentDecayVertex();
												my4muVtxCL1423J23mumuTmp = ChiSquaredProbability((double)myJpsi5Jpsi6Vertex->chiSquared(), (double)myJpsi5Jpsi6Vertex->degreesOfFreedom());
												Chi3_bTree->movePointerToTheFirstChild();
												RefCountedKinematicParticle jpsi5In2JpsiVertex = Chi3_bTree->currentParticle();
												Chi3_bTree->movePointerToTheNextChild();
												RefCountedKinematicParticle jpsi6In2JpsiVertex = Chi3_bTree->currentParticle();
												KinematicParameters jpsi5KP = jpsi5In2JpsiVertex->currentState().kinematicParameters();
												KinematicParameters jpsi6KP = jpsi6In2JpsiVertex->currentState().kinematicParameters();
												myX5Px1423J23mumuTmp = jpsi5KP.momentum().x();
												myX5Py1423J23mumuTmp = jpsi5KP.momentum().y();
												myX5Pz1423J23mumuTmp = jpsi5KP.momentum().z();
												myX5M1423J23mumuTmp = jpsi5In2JpsiVertex->currentState().mass();
												myX6Px1423J23mumuTmp = jpsi6KP.momentum().x();
												myX6Py1423J23mumuTmp = jpsi6KP.momentum().y();
												myX6Pz1423J23mumuTmp = jpsi6KP.momentum().z();
												myX6M1423J23mumuTmp = jpsi6In2JpsiVertex->currentState().mass();
												//Jingqing Zhang added end		    
												myJpsi5DecayVtx = Jpsi5->currentDecayVertex();
												myJpsi6DecayVtx = Jpsi6->currentDecayVertex();
												Chi3_bTree->movePointerToTheTop();
												MyChi3_part = Chi3_bTree->currentParticle();
												mymass1423J23mumutmp=MyChi3_part->currentState().mass();	
												myX5J23mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi5DecayVtx->chiSquared()), (double) (myJpsi5DecayVtx->degreesOfFreedom()));
												myX6J23mumuChiProbtmp = ChiSquaredProbability((double) (myJpsi6DecayVtx->chiSquared()), (double) (myJpsi6DecayVtx->degreesOfFreedom()));	     
											}
										}
										delete jpsi_c2;
										//end Jmumu assuption


									}
									//end added by yik for various mass constraint  to be chekced by zhang



								}//if Jpsi5 and Jpsi6 valid
							} /// track1+track4


							////////////////////////////////////////////////////////////////////////////////////////////////////////////
							////////////////////////Mass constraint fit ends here/////////////////////////////////////////////////////
							////////////////////////////////////////////////////////////////////////////////////////////////////////////

							/////////////////////////////////////////
							// Fill the jtree vectors

							My1234Mass->push_back( mymass1234);
							My1324Mass->push_back( mymass1324 );
							My1423Mass->push_back( mymass1423 );

							My1234JpsiDisXY->push_back(myJpsi1Jpsi2DisXYtmp);
							My1324JpsiDisXY->push_back(myJpsi3Jpsi4DisXYtmp);
							My1423JpsiDisXY->push_back(myJpsi5Jpsi6DisXYtmp);
							My1234JpsiDisZ->push_back(myJpsi1Jpsi2DisZtmp);
							My1324JpsiDisZ->push_back(myJpsi3Jpsi4DisZtmp);   
							My1423JpsiDisZ->push_back(myJpsi5Jpsi6DisZtmp);   

							MyJpsi1CTau_Mu12->push_back(tmpCTauJpsi1);
							MyJpsi1CTauErr_Mu12->push_back(tmpCTauErrJpsi1);
							MyJpsi1ChiProb_Mu12->push_back(tmpJpsi1ChiProb);
							MyJpsi1HitsBeforeMu12->push_back(tmpJpsi1hitVrtx);
							MyJpsi1MissAfterMu12->push_back(tmpJpsi1missVrtx);

							MyJpsi2CTau_Mu34->push_back(tmpCTauJpsi2);
							MyJpsi2CTauErr_Mu34->push_back(tmpCTauErrJpsi2);
							MyJpsi2ChiProb_Mu34->push_back(tmpJpsi2ChiProb);
							MyJpsi2HitsBeforeMu34->push_back(tmpJpsi2hitVrtx);
							MyJpsi2MissAfterMu34->push_back(tmpJpsi2missVrtx);

							MyJpsi3CTau_Mu13->push_back(tmpCTauJpsi3);
							MyJpsi3CTauErr_Mu13->push_back(tmpCTauErrJpsi3);
							MyJpsi3ChiProb_Mu13->push_back(tmpJpsi3ChiProb);
							MyJpsi3HitsBeforeMu13->push_back(tmpJpsi3hitVrtx);
							MyJpsi3MissAfterMu13->push_back(tmpJpsi3missVrtx);

							MyJpsi4CTau_Mu24->push_back(tmpCTauJpsi4);
							MyJpsi4CTauErr_Mu24->push_back(tmpCTauErrJpsi4);
							MyJpsi4ChiProb_Mu24->push_back(tmpJpsi4ChiProb);
							MyJpsi4HitsBeforeMu24->push_back(tmpJpsi4hitVrtx);
							MyJpsi4MissAfterMu24->push_back(tmpJpsi4missVrtx);

							MyJpsi5CTau_Mu14->push_back(tmpCTauJpsi5);
							MyJpsi5CTauErr_Mu14->push_back(tmpCTauErrJpsi5);
							MyJpsi5ChiProb_Mu14->push_back(tmpJpsi5ChiProb);
							MyJpsi5HitsBeforeMu14->push_back(tmpJpsi5hitVrtx);
							MyJpsi5MissAfterMu14->push_back(tmpJpsi5missVrtx);

							MyJpsi6CTau_Mu23->push_back(tmpCTauJpsi6);
							MyJpsi6CTauErr_Mu23->push_back(tmpCTauErrJpsi6);
							MyJpsi6ChiProb_Mu23->push_back(tmpJpsi6ChiProb);
							MyJpsi6HitsBeforeMu23->push_back(tmpJpsi6hitVrtx);
							MyJpsi6MissAfterMu23->push_back(tmpJpsi6missVrtx);

							MyHitBeforeVrtx->push_back(myHitBeforetmp);
							MyMissAfterVrtx->push_back(myMissAftertmp);
							MyFourMuonCTau->push_back(tmpCTauFourMuon);
							MyFourMuonCTauErr->push_back(tmpCTauErrFourMuon);

							MyFourMuonMass->push_back(myFourMuontmp);
							MyFourMuonMassErr->push_back(myFourMuontmpErr);

							MyJpsi1Mass_Mu12->push_back( myJpsi1massmasstmp );
							MyJpsi1MassErr_Mu12->push_back( myJpsi1massmasserrtmp );
							MyJpsi2Mass_Mu34->push_back( myJpsi2massmasstmp );
							MyJpsi2MassErr_Mu34->push_back( myJpsi2massmasserrtmp );
							MyJpsi3Mass_Mu13->push_back( myJpsi3massmasstmp );
							MyJpsi3MassErr_Mu13->push_back( myJpsi3massmasserrtmp );
							MyJpsi4Mass_Mu24->push_back( myJpsi4massmasstmp );
							MyJpsi4MassErr_Mu24->push_back( myJpsi4massmasserrtmp );
							MyJpsi5Mass_Mu14->push_back( myJpsi5massmasstmp );
							MyJpsi5MassErr_Mu14->push_back( myJpsi5massmasserrtmp );
							MyJpsi6Mass_Mu23->push_back( myJpsi6massmasstmp );
							MyJpsi6MassErr_Mu23->push_back( myJpsi6massmasserrtmp );

							MyFourMuonsigmaRvtxMag2D->push_back(MyFourMuonsigmaRvtxMag2DDtmp);
							MyFourMuonFLSig->push_back( MyFourMuonFLSigtmp);
							MyFourMuoncosAlpha->push_back( cosAlphatmp );
							MyFourMuonrVtxMag2D->push_back(MyFourMuonrVtxMag2DD);
							MyFourMuonTrkIsoOverFourMuSumpt->push_back(myTrkIsoOverFourMuSumpttmp);
							MyFourMuonTrkIsoOverFourMuVectpt->push_back(myTrkIsoOverFourMuVectpttmp);

							MyFourMuonDecayVtxX->push_back(myFourMuonVtxXtmp);
							MyFourMuonDecayVtxY->push_back(myFourMuonVtxYtmp);
							MyFourMuonDecayVtxZ->push_back(myFourMuonVtxZtmp);

							MyFourMuonDecayVtxXE->push_back(myFourMuonVtxXEtmp);
							MyFourMuonDecayVtxYE->push_back(myFourMuonVtxYEtmp);
							MyFourMuonDecayVtxZE->push_back(myFourMuonVtxZEtmp);
							MyFourMuonVtxCL->push_back(myFourMuonVtxCLtmp);

							MyFourMuonVtxC2->push_back(myFourMuonVtxCL2tmp);

							MyFourMuonPx->push_back(myFourMuonPxtmp);
							MyFourMuonPy->push_back(myFourMuonPytmp);
							MyFourMuonPz->push_back(myFourMuonPztmp);
							MyFourMuonMu1Idx->push_back(std::distance(thePATMuonHandle->begin(), iMuon1));
							MyFourMuonMu2Idx->push_back(std::distance(thePATMuonHandle->begin(), iMuon2));
							MyFourMuonMu3Idx->push_back(std::distance(thePATMuonHandle->begin(), iMuon3));
							MyFourMuonMu4Idx->push_back(std::distance(thePATMuonHandle->begin(), iMuon4));

							MyFourMuonMu4Px->push_back(myMu4Pxtmp);
							MyFourMuonMu4Py->push_back(myMu4Pytmp);
							MyFourMuonMu4Pz->push_back(myMu4Pztmp);
							MyFourMuonMu4fChi2->push_back(myMu4Chi2tmp);
							MyFourMuonMu4fNDF->push_back(myMu4NDFtmp);

							MyFourMuonMu3Px->push_back(myMu3Pxtmp);
							MyFourMuonMu3Py->push_back(myMu3Pytmp);
							MyFourMuonMu3Pz->push_back(myMu3Pztmp);
							MyFourMuonMu3fChi2->push_back(myMu3Chi2tmp);
							MyFourMuonMu3fNDF->push_back(myMu3NDFtmp);

							MyFourMuonMu2Px->push_back(myMu2Pxtmp);
							MyFourMuonMu2Py->push_back(myMu2Pytmp);
							MyFourMuonMu2Pz->push_back(myMu2Pztmp);
							MyFourMuonMu2fChi2->push_back(myMu2Chi2tmp);
							MyFourMuonMu2fNDF->push_back(myMu2NDFtmp);

							MyFourMuonMu1Px->push_back(myMu1Pxtmp);
							MyFourMuonMu1Py->push_back(myMu1Pytmp);
							MyFourMuonMu1Pz->push_back(myMu1Pztmp);	    
							MyFourMuonMu1fChi2->push_back(myMu1Chi2tmp);
							MyFourMuonMu1fNDF->push_back(myMu1NDFtmp);

							//new mass constraint variables to be chekced by zhang
							mymass1234JJ->push_back(mymass1234JJtmp); 
							mymass1234YY->push_back(mymass1234YYtmp); 
							mymass1234psi2spsi2s->push_back(mymass1234psi2spsi2stmp); 
							mymass1234psi2sJ->push_back(mymass1234psi2sJtmp); 
							mymass1234YJ->push_back(mymass1234YJtmp); 
							mymass1234Ypsi2s->push_back(mymass1234Ypsi2stmp); 
							mymass1234Y12mumu->push_back(mymass1234Y12mumutmp); 
							mymass1234Y34mumu->push_back(mymass1234Y34mumutmp); 
							mymass1234J12mumu->push_back(mymass1234J12mumutmp); 
							mymass1234J34mumu->push_back(mymass1234J34mumutmp); 
							mymass1324JJ->push_back(mymass1324JJtmp);  
							mymass1324YY->push_back(mymass1324YYtmp);  
							mymass1324psi2spsi2s->push_back(mymass1324psi2spsi2stmp); 
							mymass1324psi2sJ->push_back(mymass1324psi2sJtmp); 
							mymass1324YJ->push_back(mymass1324YJtmp); 
							mymass1324Ypsi2s->push_back(mymass1324Ypsi2stmp); 
							mymass1324Y13mumu->push_back(mymass1324Y13mumutmp); 
							mymass1324Y24mumu->push_back(mymass1324Y24mumutmp); 
							mymass1324J13mumu->push_back(mymass1324J13mumutmp); 
							mymass1324J24mumu->push_back(mymass1324J24mumutmp); 
							mymass1423JJ->push_back(mymass1423JJtmp);  
							mymass1423YY->push_back(mymass1423YYtmp);  
							mymass1423psi2spsi2s->push_back(mymass1423psi2spsi2stmp); 
							mymass1423psi2sJ->push_back(mymass1423psi2sJtmp); 
							mymass1423YJ->push_back(mymass1423YJtmp); 
							mymass1423Ypsi2s->push_back(mymass1423Ypsi2stmp); 
							mymass1423Y14mumu->push_back(mymass1423Y14mumutmp); 
							mymass1423Y23mumu->push_back(mymass1423Y23mumutmp); 
							mymass1423J14mumu->push_back(mymass1423J14mumutmp); 
							mymass1423J23mumu->push_back(mymass1423J23mumutmp);
							myX1JJChiProb->push_back(myX1JJChiProbtmp); 
							myX2JJChiProb->push_back(myX2JJChiProbtmp); 
							myX1YYChiProb->push_back(myX1YYChiProbtmp); 
							myX2YYChiProb->push_back(myX2YYChiProbtmp); 
							myX1psi2spsi2sChiProb->push_back(myX1psi2spsi2sChiProbtmp); 
							myX2psi2spsi2sChiProb->push_back(myX2psi2spsi2sChiProbtmp); 
							myX1psi2sJChiProb->push_back(myX1psi2sJChiProbtmp); 
							myX2psi2sJChiProb->push_back(myX2psi2sJChiProbtmp); 
							myX1YJChiProb->push_back(myX1YJChiProbtmp); 
							myX2YJChiProb->push_back(myX2YJChiProbtmp); 
							myX1Ypsi2sChiProb->push_back(myX1Ypsi2sChiProbtmp); 
							myX2Ypsi2sChiProb->push_back(myX2Ypsi2sChiProbtmp); 
							myX1Y12mumuChiProb->push_back(myX1Y12mumuChiProbtmp); 
							myX2Y12mumuChiProb->push_back(myX2Y12mumuChiProbtmp); 
							myX1Y34mumuChiProb->push_back(myX1Y34mumuChiProbtmp); 
							myX2Y34mumuChiProb->push_back(myX2Y34mumuChiProbtmp); 
							myX1J12mumuChiProb->push_back(myX1J12mumuChiProbtmp); 
							myX2J12mumuChiProb->push_back(myX2J12mumuChiProbtmp); 
							myX1J34mumuChiProb->push_back(myX1J34mumuChiProbtmp); 
							myX2J34mumuChiProb->push_back(myX2J34mumuChiProbtmp); 
							myX3JJChiProb->push_back(myX3JJChiProbtmp); 
							myX4JJChiProb->push_back(myX4JJChiProbtmp); 
							myX3YYChiProb->push_back(myX3YYChiProbtmp); 
							myX4YYChiProb->push_back(myX4YYChiProbtmp); 
							myX3psi2spsi2sChiProb->push_back(myX3psi2spsi2sChiProbtmp); 
							myX4psi2spsi2sChiProb->push_back(myX4psi2spsi2sChiProbtmp); 
							myX3psi2sJChiProb->push_back(myX3psi2sJChiProbtmp); 
							myX4psi2sJChiProb->push_back(myX4psi2sJChiProbtmp); 
							myX3YJChiProb->push_back(myX3YJChiProbtmp); 
							myX4YJChiProb->push_back(myX4YJChiProbtmp); 
							myX3Ypsi2sChiProb->push_back(myX3Ypsi2sChiProbtmp); 
							myX4Ypsi2sChiProb->push_back(myX4Ypsi2sChiProbtmp); 
							myX3Y13mumuChiProb->push_back(myX3Y13mumuChiProbtmp); 
							myX4Y13mumuChiProb->push_back(myX4Y13mumuChiProbtmp); 
							myX3Y24mumuChiProb->push_back(myX3Y24mumuChiProbtmp); 
							myX4Y24mumuChiProb->push_back(myX4Y24mumuChiProbtmp); 
							myX3J13mumuChiProb->push_back(myX3J13mumuChiProbtmp); 
							myX4J13mumuChiProb->push_back(myX4J13mumuChiProbtmp); 
							myX3J24mumuChiProb->push_back(myX3J24mumuChiProbtmp); 
							myX4J24mumuChiProb->push_back(myX4J24mumuChiProbtmp); 
							myX5JJChiProb->push_back(myX5JJChiProbtmp); 
							myX6JJChiProb->push_back(myX6JJChiProbtmp); 
							myX5YYChiProb->push_back(myX5YYChiProbtmp); 
							myX6YYChiProb->push_back(myX6YYChiProbtmp); 
							myX5psi2spsi2sChiProb->push_back(myX5psi2spsi2sChiProbtmp); 
							myX6psi2spsi2sChiProb->push_back(myX6psi2spsi2sChiProbtmp); 
							myX5psi2sJChiProb->push_back(myX5psi2sJChiProbtmp); 
							myX6psi2sJChiProb->push_back(myX6psi2sJChiProbtmp); 
							myX5YJChiProb->push_back(myX5YJChiProbtmp); 
							myX6YJChiProb->push_back(myX6YJChiProbtmp); 
							myX5Ypsi2sChiProb->push_back(myX5Ypsi2sChiProbtmp); 
							myX6Ypsi2sChiProb->push_back(myX6Ypsi2sChiProbtmp); 
							myX5Y14mumuChiProb->push_back(myX5Y14mumuChiProbtmp); 
							myX6Y14mumuChiProb->push_back(myX6Y14mumuChiProbtmp); 
							myX5Y23mumuChiProb->push_back(myX5Y23mumuChiProbtmp); 
							myX6Y23mumuChiProb->push_back(myX6Y23mumuChiProbtmp); 
							myX5J14mumuChiProb->push_back(myX5J14mumuChiProbtmp); 
							myX6J14mumuChiProb->push_back(myX6J14mumuChiProbtmp); 
							myX5J23mumuChiProb->push_back(myX5J23mumuChiProbtmp); 
							myX6J23mumuChiProb->push_back(myX6J23mumuChiProbtmp);
							//new mass constraint variables
							//Jingqing Zhang added
							//JJ
							my4muVtxCL1234JJ->push_back(my4muVtxCL1234JJTmp);
							myX1Px1234JJ->push_back(myX1Px1234JJTmp);
							myX1Py1234JJ->push_back(myX1Py1234JJTmp);
							myX1Pz1234JJ->push_back(myX1Pz1234JJTmp);
							myX1M1234JJ->push_back(myX1M1234JJTmp);
							myX2Px1234JJ->push_back(myX2Px1234JJTmp);
							myX2Py1234JJ->push_back(myX2Py1234JJTmp);
							myX2Pz1234JJ->push_back(myX2Pz1234JJTmp);
							myX2M1234JJ->push_back(myX2M1234JJTmp);
							my4muVtxCL1324JJ->push_back(my4muVtxCL1324JJTmp);
							myX3Px1324JJ->push_back(myX3Px1324JJTmp);
							myX3Py1324JJ->push_back(myX3Py1324JJTmp);
							myX3Pz1324JJ->push_back(myX3Pz1324JJTmp);
							myX3M1324JJ->push_back(myX3M1324JJTmp);
							myX4Px1324JJ->push_back(myX4Px1324JJTmp);
							myX4Py1324JJ->push_back(myX4Py1324JJTmp);
							myX4Pz1324JJ->push_back(myX4Pz1324JJTmp);
							myX4M1324JJ->push_back(myX4M1324JJTmp);
							my4muVtxCL1423JJ->push_back(my4muVtxCL1423JJTmp);
							myX5Px1423JJ->push_back(myX5Px1423JJTmp);
							myX5Py1423JJ->push_back(myX5Py1423JJTmp);
							myX5Pz1423JJ->push_back(myX5Pz1423JJTmp);
							myX5M1423JJ->push_back(myX5M1423JJTmp);
							myX6Px1423JJ->push_back(myX6Px1423JJTmp);
							myX6Py1423JJ->push_back(myX6Py1423JJTmp);
							myX6Pz1423JJ->push_back(myX6Pz1423JJTmp);
							myX6M1423JJ->push_back(myX6M1423JJTmp);
							//YY
							my4muVtxCL1234YY->push_back(my4muVtxCL1234YYTmp);
							myX1Px1234YY->push_back(myX1Px1234YYTmp);
							myX1Py1234YY->push_back(myX1Py1234YYTmp);
							myX1Pz1234YY->push_back(myX1Pz1234YYTmp);
							myX1M1234YY->push_back(myX1M1234YYTmp);
							myX2Px1234YY->push_back(myX2Px1234YYTmp);
							myX2Py1234YY->push_back(myX2Py1234YYTmp);
							myX2Pz1234YY->push_back(myX2Pz1234YYTmp);
							myX2M1234YY->push_back(myX2M1234YYTmp);
							my4muVtxCL1324YY->push_back(my4muVtxCL1324YYTmp);
							myX3Px1324YY->push_back(myX3Px1324YYTmp);
							myX3Py1324YY->push_back(myX3Py1324YYTmp);
							myX3Pz1324YY->push_back(myX3Pz1324YYTmp);
							myX3M1324YY->push_back(myX3M1324YYTmp);
							myX4Px1324YY->push_back(myX4Px1324YYTmp);
							myX4Py1324YY->push_back(myX4Py1324YYTmp);
							myX4Pz1324YY->push_back(myX4Pz1324YYTmp);
							myX4M1324YY->push_back(myX4M1324YYTmp);
							my4muVtxCL1423YY->push_back(my4muVtxCL1423YYTmp);
							myX5Px1423YY->push_back(myX5Px1423YYTmp);
							myX5Py1423YY->push_back(myX5Py1423YYTmp);
							myX5Pz1423YY->push_back(myX5Pz1423YYTmp);
							myX5M1423YY->push_back(myX5M1423YYTmp);
							myX6Px1423YY->push_back(myX6Px1423YYTmp);
							myX6Py1423YY->push_back(myX6Py1423YYTmp);
							myX6Pz1423YY->push_back(myX6Pz1423YYTmp);
							myX6M1423YY->push_back(myX6M1423YYTmp);
							//psi2spsi2s
							my4muVtxCL1234psi2spsi2s->push_back(my4muVtxCL1234psi2spsi2sTmp);
							myX1Px1234psi2spsi2s->push_back(myX1Px1234psi2spsi2sTmp);
							myX1Py1234psi2spsi2s->push_back(myX1Py1234psi2spsi2sTmp);
							myX1Pz1234psi2spsi2s->push_back(myX1Pz1234psi2spsi2sTmp);
							myX1M1234psi2spsi2s->push_back(myX1M1234psi2spsi2sTmp);
							myX2Px1234psi2spsi2s->push_back(myX2Px1234psi2spsi2sTmp);
							myX2Py1234psi2spsi2s->push_back(myX2Py1234psi2spsi2sTmp);
							myX2Pz1234psi2spsi2s->push_back(myX2Pz1234psi2spsi2sTmp);
							myX2M1234psi2spsi2s->push_back(myX2M1234psi2spsi2sTmp);
							my4muVtxCL1324psi2spsi2s->push_back(my4muVtxCL1324psi2spsi2sTmp);
							myX3Px1324psi2spsi2s->push_back(myX3Px1324psi2spsi2sTmp);
							myX3Py1324psi2spsi2s->push_back(myX3Py1324psi2spsi2sTmp);
							myX3Pz1324psi2spsi2s->push_back(myX3Pz1324psi2spsi2sTmp);
							myX3M1324psi2spsi2s->push_back(myX3M1324psi2spsi2sTmp);
							myX4Px1324psi2spsi2s->push_back(myX4Px1324psi2spsi2sTmp);
							myX4Py1324psi2spsi2s->push_back(myX4Py1324psi2spsi2sTmp);
							myX4Pz1324psi2spsi2s->push_back(myX4Pz1324psi2spsi2sTmp);
							myX4M1324psi2spsi2s->push_back(myX4M1324psi2spsi2sTmp);
							my4muVtxCL1423psi2spsi2s->push_back(my4muVtxCL1423psi2spsi2sTmp);
							myX5Px1423psi2spsi2s->push_back(myX5Px1423psi2spsi2sTmp);
							myX5Py1423psi2spsi2s->push_back(myX5Py1423psi2spsi2sTmp);
							myX5Pz1423psi2spsi2s->push_back(myX5Pz1423psi2spsi2sTmp);
							myX5M1423psi2spsi2s->push_back(myX5M1423psi2spsi2sTmp);
							myX6Px1423psi2spsi2s->push_back(myX6Px1423psi2spsi2sTmp);
							myX6Py1423psi2spsi2s->push_back(myX6Py1423psi2spsi2sTmp);
							myX6Pz1423psi2spsi2s->push_back(myX6Pz1423psi2spsi2sTmp);
							myX6M1423psi2spsi2s->push_back(myX6M1423psi2spsi2sTmp);
							//psi2sJ
							my4muVtxCL1234psi2sJ->push_back(my4muVtxCL1234psi2sJTmp);
							myX1Px1234psi2sJ->push_back(myX1Px1234psi2sJTmp);
							myX1Py1234psi2sJ->push_back(myX1Py1234psi2sJTmp);
							myX1Pz1234psi2sJ->push_back(myX1Pz1234psi2sJTmp);
							myX1M1234psi2sJ->push_back(myX1M1234psi2sJTmp);
							myX2Px1234psi2sJ->push_back(myX2Px1234psi2sJTmp);
							myX2Py1234psi2sJ->push_back(myX2Py1234psi2sJTmp);
							myX2Pz1234psi2sJ->push_back(myX2Pz1234psi2sJTmp);
							myX2M1234psi2sJ->push_back(myX2M1234psi2sJTmp);
							my4muVtxCL1324psi2sJ->push_back(my4muVtxCL1324psi2sJTmp);
							myX3Px1324psi2sJ->push_back(myX3Px1324psi2sJTmp);
							myX3Py1324psi2sJ->push_back(myX3Py1324psi2sJTmp);
							myX3Pz1324psi2sJ->push_back(myX3Pz1324psi2sJTmp);
							myX3M1324psi2sJ->push_back(myX3M1324psi2sJTmp);
							myX4Px1324psi2sJ->push_back(myX4Px1324psi2sJTmp);
							myX4Py1324psi2sJ->push_back(myX4Py1324psi2sJTmp);
							myX4Pz1324psi2sJ->push_back(myX4Pz1324psi2sJTmp);
							myX4M1324psi2sJ->push_back(myX4M1324psi2sJTmp);
							my4muVtxCL1423psi2sJ->push_back(my4muVtxCL1423psi2sJTmp);
							myX5Px1423psi2sJ->push_back(myX5Px1423psi2sJTmp);
							myX5Py1423psi2sJ->push_back(myX5Py1423psi2sJTmp);
							myX5Pz1423psi2sJ->push_back(myX5Pz1423psi2sJTmp);
							myX5M1423psi2sJ->push_back(myX5M1423psi2sJTmp);
							myX6Px1423psi2sJ->push_back(myX6Px1423psi2sJTmp);
							myX6Py1423psi2sJ->push_back(myX6Py1423psi2sJTmp);
							myX6Pz1423psi2sJ->push_back(myX6Pz1423psi2sJTmp);
							myX6M1423psi2sJ->push_back(myX6M1423psi2sJTmp);
							//YJ
							my4muVtxCL1234YJ->push_back(my4muVtxCL1234YJTmp);
							myX1Px1234YJ->push_back(myX1Px1234YJTmp);
							myX1Py1234YJ->push_back(myX1Py1234YJTmp);
							myX1Pz1234YJ->push_back(myX1Pz1234YJTmp);
							myX1M1234YJ->push_back(myX1M1234YJTmp);
							myX2Px1234YJ->push_back(myX2Px1234YJTmp);
							myX2Py1234YJ->push_back(myX2Py1234YJTmp);
							myX2Pz1234YJ->push_back(myX2Pz1234YJTmp);
							myX2M1234YJ->push_back(myX2M1234YJTmp);
							my4muVtxCL1324YJ->push_back(my4muVtxCL1324YJTmp);
							myX3Px1324YJ->push_back(myX3Px1324YJTmp);
							myX3Py1324YJ->push_back(myX3Py1324YJTmp);
							myX3Pz1324YJ->push_back(myX3Pz1324YJTmp);
							myX3M1324YJ->push_back(myX3M1324YJTmp);
							myX4Px1324YJ->push_back(myX4Px1324YJTmp);
							myX4Py1324YJ->push_back(myX4Py1324YJTmp);
							myX4Pz1324YJ->push_back(myX4Pz1324YJTmp);
							myX4M1324YJ->push_back(myX4M1324YJTmp);
							my4muVtxCL1423YJ->push_back(my4muVtxCL1423YJTmp);
							myX5Px1423YJ->push_back(myX5Px1423YJTmp);
							myX5Py1423YJ->push_back(myX5Py1423YJTmp);
							myX5Pz1423YJ->push_back(myX5Pz1423YJTmp);
							myX5M1423YJ->push_back(myX5M1423YJTmp);
							myX6Px1423YJ->push_back(myX6Px1423YJTmp);
							myX6Py1423YJ->push_back(myX6Py1423YJTmp);
							myX6Pz1423YJ->push_back(myX6Pz1423YJTmp);
							myX6M1423YJ->push_back(myX6M1423YJTmp);
							//Ypsi2s
							my4muVtxCL1234Ypsi2s->push_back(my4muVtxCL1234Ypsi2sTmp);
							myX1Px1234Ypsi2s->push_back(myX1Px1234Ypsi2sTmp);
							myX1Py1234Ypsi2s->push_back(myX1Py1234Ypsi2sTmp);
							myX1Pz1234Ypsi2s->push_back(myX1Pz1234Ypsi2sTmp);
							myX1M1234Ypsi2s->push_back(myX1M1234Ypsi2sTmp);
							myX2Px1234Ypsi2s->push_back(myX2Px1234Ypsi2sTmp);
							myX2Py1234Ypsi2s->push_back(myX2Py1234Ypsi2sTmp);
							myX2Pz1234Ypsi2s->push_back(myX2Pz1234Ypsi2sTmp);
							myX2M1234Ypsi2s->push_back(myX2M1234Ypsi2sTmp);
							my4muVtxCL1324Ypsi2s->push_back(my4muVtxCL1324Ypsi2sTmp);
							myX3Px1324Ypsi2s->push_back(myX3Px1324Ypsi2sTmp);
							myX3Py1324Ypsi2s->push_back(myX3Py1324Ypsi2sTmp);
							myX3Pz1324Ypsi2s->push_back(myX3Pz1324Ypsi2sTmp);
							myX3M1324Ypsi2s->push_back(myX3M1324Ypsi2sTmp);
							myX4Px1324Ypsi2s->push_back(myX4Px1324Ypsi2sTmp);
							myX4Py1324Ypsi2s->push_back(myX4Py1324Ypsi2sTmp);
							myX4Pz1324Ypsi2s->push_back(myX4Pz1324Ypsi2sTmp);
							myX4M1324Ypsi2s->push_back(myX4M1324Ypsi2sTmp);
							my4muVtxCL1423Ypsi2s->push_back(my4muVtxCL1423Ypsi2sTmp);
							myX5Px1423Ypsi2s->push_back(myX5Px1423Ypsi2sTmp);
							myX5Py1423Ypsi2s->push_back(myX5Py1423Ypsi2sTmp);
							myX5Pz1423Ypsi2s->push_back(myX5Pz1423Ypsi2sTmp);
							myX5M1423Ypsi2s->push_back(myX5M1423Ypsi2sTmp);
							myX6Px1423Ypsi2s->push_back(myX6Px1423Ypsi2sTmp);
							myX6Py1423Ypsi2s->push_back(myX6Py1423Ypsi2sTmp);
							myX6Pz1423Ypsi2s->push_back(myX6Pz1423Ypsi2sTmp);
							myX6M1423Ypsi2s->push_back(myX6M1423Ypsi2sTmp);
							//Y12mumu
							my4muVtxCL1234Y12mumu->push_back(my4muVtxCL1234Y12mumuTmp);
							myX1Px1234Y12mumu->push_back(myX1Px1234Y12mumuTmp);
							myX1Py1234Y12mumu->push_back(myX1Py1234Y12mumuTmp);
							myX1Pz1234Y12mumu->push_back(myX1Pz1234Y12mumuTmp);
							myX1M1234Y12mumu->push_back(myX1M1234Y12mumuTmp);
							myX2Px1234Y12mumu->push_back(myX2Px1234Y12mumuTmp);
							myX2Py1234Y12mumu->push_back(myX2Py1234Y12mumuTmp);
							myX2Pz1234Y12mumu->push_back(myX2Pz1234Y12mumuTmp);
							myX2M1234Y12mumu->push_back(myX2M1234Y12mumuTmp);
							my4muVtxCL1324Y13mumu->push_back(my4muVtxCL1324Y13mumuTmp);
							myX3Px1324Y13mumu->push_back(myX3Px1324Y13mumuTmp);
							myX3Py1324Y13mumu->push_back(myX3Py1324Y13mumuTmp);
							myX3Pz1324Y13mumu->push_back(myX3Pz1324Y13mumuTmp);
							myX3M1324Y13mumu->push_back(myX3M1324Y13mumuTmp);
							myX4Px1324Y13mumu->push_back(myX4Px1324Y13mumuTmp);
							myX4Py1324Y13mumu->push_back(myX4Py1324Y13mumuTmp);
							myX4Pz1324Y13mumu->push_back(myX4Pz1324Y13mumuTmp);
							myX4M1324Y13mumu->push_back(myX4M1324Y13mumuTmp);
							my4muVtxCL1423Y14mumu->push_back(my4muVtxCL1423Y14mumuTmp);
							myX5Px1423Y14mumu->push_back(myX5Px1423Y14mumuTmp);
							myX5Py1423Y14mumu->push_back(myX5Py1423Y14mumuTmp);
							myX5Pz1423Y14mumu->push_back(myX5Pz1423Y14mumuTmp);
							myX5M1423Y14mumu->push_back(myX5M1423Y14mumuTmp);
							myX6Px1423Y14mumu->push_back(myX6Px1423Y14mumuTmp);
							myX6Py1423Y14mumu->push_back(myX6Py1423Y14mumuTmp);
							myX6Pz1423Y14mumu->push_back(myX6Pz1423Y14mumuTmp);
							myX6M1423Y14mumu->push_back(myX6M1423Y14mumuTmp);
							//Y34mumu
							my4muVtxCL1234Y34mumu->push_back(my4muVtxCL1234Y34mumuTmp);
							myX1Px1234Y34mumu->push_back(myX1Px1234Y34mumuTmp);
							myX1Py1234Y34mumu->push_back(myX1Py1234Y34mumuTmp);
							myX1Pz1234Y34mumu->push_back(myX1Pz1234Y34mumuTmp);
							myX1M1234Y34mumu->push_back(myX1M1234Y34mumuTmp);
							myX2Px1234Y34mumu->push_back(myX2Px1234Y34mumuTmp);
							myX2Py1234Y34mumu->push_back(myX2Py1234Y34mumuTmp);
							myX2Pz1234Y34mumu->push_back(myX2Pz1234Y34mumuTmp);
							myX2M1234Y34mumu->push_back(myX2M1234Y34mumuTmp);
							my4muVtxCL1324Y24mumu->push_back(my4muVtxCL1324Y24mumuTmp);
							myX3Px1324Y24mumu->push_back(myX3Px1324Y24mumuTmp);
							myX3Py1324Y24mumu->push_back(myX3Py1324Y24mumuTmp);
							myX3Pz1324Y24mumu->push_back(myX3Pz1324Y24mumuTmp);
							myX3M1324Y24mumu->push_back(myX3M1324Y24mumuTmp);
							myX4Px1324Y24mumu->push_back(myX4Px1324Y24mumuTmp);
							myX4Py1324Y24mumu->push_back(myX4Py1324Y24mumuTmp);
							myX4Pz1324Y24mumu->push_back(myX4Pz1324Y24mumuTmp);
							myX4M1324Y24mumu->push_back(myX4M1324Y24mumuTmp);
							my4muVtxCL1423Y23mumu->push_back(my4muVtxCL1423Y23mumuTmp);
							myX5Px1423Y23mumu->push_back(myX5Px1423Y23mumuTmp);
							myX5Py1423Y23mumu->push_back(myX5Py1423Y23mumuTmp);
							myX5Pz1423Y23mumu->push_back(myX5Pz1423Y23mumuTmp);
							myX5M1423Y23mumu->push_back(myX5M1423Y23mumuTmp);
							myX6Px1423Y23mumu->push_back(myX6Px1423Y23mumuTmp);
							myX6Py1423Y23mumu->push_back(myX6Py1423Y23mumuTmp);
							myX6Pz1423Y23mumu->push_back(myX6Pz1423Y23mumuTmp);
							myX6M1423Y23mumu->push_back(myX6M1423Y23mumuTmp);
							//J12mumu
							my4muVtxCL1234J12mumu->push_back(my4muVtxCL1234J12mumuTmp);
							myX1Px1234J12mumu->push_back(myX1Px1234J12mumuTmp);
							myX1Py1234J12mumu->push_back(myX1Py1234J12mumuTmp);
							myX1Pz1234J12mumu->push_back(myX1Pz1234J12mumuTmp);
							myX1M1234J12mumu->push_back(myX1M1234J12mumuTmp);
							myX2Px1234J12mumu->push_back(myX2Px1234J12mumuTmp);
							myX2Py1234J12mumu->push_back(myX2Py1234J12mumuTmp);
							myX2Pz1234J12mumu->push_back(myX2Pz1234J12mumuTmp);
							myX2M1234J12mumu->push_back(myX2M1234J12mumuTmp);
							my4muVtxCL1324J13mumu->push_back(my4muVtxCL1324J13mumuTmp);
							myX3Px1324J13mumu->push_back(myX3Px1324J13mumuTmp);
							myX3Py1324J13mumu->push_back(myX3Py1324J13mumuTmp);
							myX3Pz1324J13mumu->push_back(myX3Pz1324J13mumuTmp);
							myX3M1324J13mumu->push_back(myX3M1324J13mumuTmp);
							myX4Px1324J13mumu->push_back(myX4Px1324J13mumuTmp);
							myX4Py1324J13mumu->push_back(myX4Py1324J13mumuTmp);
							myX4Pz1324J13mumu->push_back(myX4Pz1324J13mumuTmp);
							myX4M1324J13mumu->push_back(myX4M1324J13mumuTmp);
							my4muVtxCL1423J14mumu->push_back(my4muVtxCL1423J14mumuTmp);
							myX5Px1423J14mumu->push_back(myX5Px1423J14mumuTmp);
							myX5Py1423J14mumu->push_back(myX5Py1423J14mumuTmp);
							myX5Pz1423J14mumu->push_back(myX5Pz1423J14mumuTmp);
							myX5M1423J14mumu->push_back(myX5M1423J14mumuTmp);
							myX6Px1423J14mumu->push_back(myX6Px1423J14mumuTmp);
							myX6Py1423J14mumu->push_back(myX6Py1423J14mumuTmp);
							myX6Pz1423J14mumu->push_back(myX6Pz1423J14mumuTmp);
							myX6M1423J14mumu->push_back(myX6M1423J14mumuTmp);
							//J34mumu
							my4muVtxCL1234J34mumu->push_back(my4muVtxCL1234J34mumuTmp);
							myX1Px1234J34mumu->push_back(myX1Px1234J34mumuTmp);
							myX1Py1234J34mumu->push_back(myX1Py1234J34mumuTmp);
							myX1Pz1234J34mumu->push_back(myX1Pz1234J34mumuTmp);
							myX1M1234J34mumu->push_back(myX1M1234J34mumuTmp);
							myX2Px1234J34mumu->push_back(myX2Px1234J34mumuTmp);
							myX2Py1234J34mumu->push_back(myX2Py1234J34mumuTmp);
							myX2Pz1234J34mumu->push_back(myX2Pz1234J34mumuTmp);
							myX2M1234J34mumu->push_back(myX2M1234J34mumuTmp);
							my4muVtxCL1324J24mumu->push_back(my4muVtxCL1324J24mumuTmp);
							myX3Px1324J24mumu->push_back(myX3Px1324J24mumuTmp);
							myX3Py1324J24mumu->push_back(myX3Py1324J24mumuTmp);
							myX3Pz1324J24mumu->push_back(myX3Pz1324J24mumuTmp);
							myX3M1324J24mumu->push_back(myX3M1324J24mumuTmp);
							myX4Px1324J24mumu->push_back(myX4Px1324J24mumuTmp);
							myX4Py1324J24mumu->push_back(myX4Py1324J24mumuTmp);
							myX4Pz1324J24mumu->push_back(myX4Pz1324J24mumuTmp);
							myX4M1324J24mumu->push_back(myX4M1324J24mumuTmp);
							my4muVtxCL1423J23mumu->push_back(my4muVtxCL1423J23mumuTmp);
							myX5Px1423J23mumu->push_back(myX5Px1423J23mumuTmp);
							myX5Py1423J23mumu->push_back(myX5Py1423J23mumuTmp);
							myX5Pz1423J23mumu->push_back(myX5Pz1423J23mumuTmp);
							myX5M1423J23mumu->push_back(myX5M1423J23mumuTmp);
							myX6Px1423J23mumu->push_back(myX6Px1423J23mumuTmp);
							myX6Py1423J23mumu->push_back(myX6Py1423J23mumuTmp);
							myX6Pz1423J23mumu->push_back(myX6Pz1423J23mumuTmp);
							myX6M1423J23mumu->push_back(myX6M1423J23mumuTmp);	    
							//Jingqing Zhang added end


							++nMyFourMuon;
							muonParticles.clear();
						}// 4th loop over muons (look for mu-)
					}// 3rd loop over muons (look for mu-)
				}// 2nd loop over muons (look for mu-)
			}                       // first loop over muons (look for mu+)
		}                           // if four muons
	} //if two muons    

	// fill the tree and clear the vectors

	{
		X_One_Tree_->Fill();
	}

	if (Debug_) {
	}

	trigRes->clear(); trigNames->clear(); L1TT->clear(); MatchTriggerNames->clear(); 
	muIsJpsiTrigMatch->clear(); muIsUpsTrigMatch->clear(); 
	runNum = 0; evtNum = 0; lumiNum = 0; nGoodPrimVtx = 0;
	priVtxX = 0; priVtxY = 0; priVtxZ = 0; priVtxXE = 0;  priVtxYE = 0; priVtxZE = 0; priVtxChiNorm = 0; priVtxChi = 0; priVtxCL = 0; mybxlumicorr =0; myrawbxlumi=0;
	PriVtxXCorrX->clear();PriVtxXCorrY->clear();PriVtxXCorrZ->clear();PriVtxXCorrEX->clear();PriVtxXCorrEY->clear();
	PriVtxXCorrEZ->clear();PriVtxXCorrC2->clear();PriVtxXCorrCL->clear();

	nMu = 0;muPx->clear();muPy->clear();muPz->clear();muD0->clear();muD0E->clear();muDz->clear();muChi2->clear();muGlChi2->clear();
	mufHits->clear();muFirstBarrel->clear();muFirstEndCap->clear();muDzVtx->clear();muDxyVtx->clear();muNDF->clear();muGlNDF->clear();
	muPhits->clear();muShits->clear();muGlMuHits->clear();muType->clear();muQual->clear();muTrack->clear();muCharge->clear();muIsoratio->clear();
	muIsGoodLooseMuon->clear(); muIsGoodLooseMuonNew->clear();  muIsGoodSoftMuonNewIlse->clear(); muIsGoodSoftMuonNewIlseMod->clear(); muIsGoodTightMuon->clear(); munMatchedSeg->clear();
	muMVAMuonID->clear();   musegmentCompatibility->clear();
	//test stoyan
	mupulldXdZ_pos_noArb->clear();  mupulldYdZ_pos_noArb->clear(); 
	mupulldXdZ_pos_ArbDef->clear();
	mupulldYdZ_pos_ArbDef->clear();
	mupulldXdZ_pos_ArbST->clear();
	mupulldYdZ_pos_ArbST->clear();
	mupulldXdZ_pos_noArb_any->clear();
	mupulldYdZ_pos_noArb_any->clear();


	muIsPatLooseMuon->clear();  muIsPatTightMuon->clear();  muIsPatSoftMuon->clear();  muIsPatMediumMuon->clear();
	muUpsVrtxMatch->clear(); muL3TriggerMatch->clear(); 

	nMyFourMuon = 0;MyFourMuonTrigMatch->clear(); MyFourMuonChg->clear(); MyFourMuonMass->clear(); MyFourMuonMassErr->clear(); MyFourMuonVtxCL->clear();MyFourMuonVtxC2->clear();
	////New Variables////
	My1234Mass->clear();My1324Mass->clear(); My1423Mass->clear();
	My1234JpsiDisXY->clear(); My1324JpsiDisXY->clear(); My1423JpsiDisXY->clear();
	My1234JpsiDisZ->clear(); My1324JpsiDisZ->clear(); My1423JpsiDisZ->clear();
	MyHitBeforeVrtx->clear(); MyMissAfterVrtx->clear();
	MyJpsi1CTau_Mu12->clear();MyJpsi1CTauErr_Mu12->clear();MyJpsi1ChiProb_Mu12->clear();
	MyJpsi2CTau_Mu34->clear();MyJpsi2CTauErr_Mu34->clear();MyJpsi2ChiProb_Mu34->clear();
	MyJpsi3CTau_Mu13->clear();MyJpsi3CTauErr_Mu13->clear();MyJpsi3ChiProb_Mu13->clear();
	MyJpsi4CTau_Mu24->clear();MyJpsi4CTauErr_Mu24->clear();MyJpsi4ChiProb_Mu24->clear();
	MyJpsi5CTau_Mu14->clear();MyJpsi5CTauErr_Mu14->clear();MyJpsi5ChiProb_Mu14->clear();
	MyJpsi6CTau_Mu23->clear();MyJpsi6CTauErr_Mu23->clear();MyJpsi6ChiProb_Mu23->clear();
	MyJpsi1HitsBeforeMu12->clear();MyJpsi1MissAfterMu12->clear();
	MyJpsi2HitsBeforeMu34->clear();MyJpsi2MissAfterMu34->clear();
	MyJpsi3HitsBeforeMu13->clear();MyJpsi3MissAfterMu13->clear();
	MyJpsi4HitsBeforeMu24->clear();MyJpsi4MissAfterMu24->clear();
	MyJpsi5HitsBeforeMu14->clear();MyJpsi5MissAfterMu14->clear();
	MyJpsi6HitsBeforeMu23->clear();MyJpsi6MissAfterMu23->clear();
	MyFourMuonCTau->clear(); MyFourMuonCTauErr->clear();
	MyJpsi1Mass_Mu12->clear(); MyJpsi2Mass_Mu34->clear(); MyJpsi3Mass_Mu13->clear(); MyJpsi4Mass_Mu24->clear(); MyJpsi5Mass_Mu14->clear(); 
	MyJpsi6Mass_Mu23->clear();MyJpsi1MassErr_Mu12->clear(); MyJpsi2MassErr_Mu34->clear(); MyJpsi3MassErr_Mu13->clear();
	MyJpsi4MassErr_Mu24->clear(); MyJpsi5MassErr_Mu14->clear(); MyJpsi6MassErr_Mu23->clear();
	//////////////
	MyFourMuonPx->clear();MyFourMuonPy->clear();MyFourMuonPz->clear();MyFourMuonDecayVtxX->clear();MyFourMuonDecayVtxY->clear();
	MyFourMuonDecayVtxZ->clear();MyFourMuonDecayVtxXE->clear();MyFourMuonDecayVtxYE->clear();MyFourMuonDecayVtxZE->clear();
	MyFourMuonMu1Idx->clear();MyFourMuonMu2Idx->clear();MyFourMuonMu2Px->clear();MyFourMuonMu2Py->clear();MyFourMuonMu2Pz->clear();
	MyFourMuonMu1Px->clear();MyFourMuonMu1Py->clear();MyFourMuonMu1Pz->clear();MyFourMuonMu2fChi2->clear();MyFourMuonMu2fNDF->clear();
	MyFourMuonMu1fChi2->clear();MyFourMuonMu1fNDF->clear();MyFourMuoncosAlpha->clear(); MyFourMuonFLSig->clear();
	MyFourMuonrVtxMag2D->clear();MyFourMuonsigmaRvtxMag2D->clear(); MyFourMuonTrkIsoOverFourMuSumpt->clear(); MyFourMuonTrkIsoOverFourMuVectpt->clear();
	MyFourMuonMu3Idx->clear();MyFourMuonMu3Px->clear();MyFourMuonMu3Py->clear();MyFourMuonMu3Pz->clear();MyFourMuonMu3fChi2->clear();MyFourMuonMu3fNDF->clear();
	MyFourMuonMu4Idx->clear();MyFourMuonMu4Px->clear();MyFourMuonMu4Py->clear();MyFourMuonMu4Pz->clear();MyFourMuonMu4fChi2->clear();MyFourMuonMu4fNDF->clear();
	MyFourMuonOverlap12->clear();MyFourMuonOverlap13->clear(); MyFourMuonOverlap14->clear();
	MyFourMuonOverlap23->clear();MyFourMuonOverlap24->clear();MyFourMuonOverlap34->clear();
	MyFourMuonSharedSeg12->clear();MyFourMuonSharedSeg13->clear(); MyFourMuonSharedSeg14->clear();
	MyFourMuonSharedSeg23->clear();MyFourMuonSharedSeg24->clear();MyFourMuonSharedSeg34->clear();	
	//added by yik
	nmumuonly=0;mumuonlyMass->clear();mumuonlyMassErr->clear();mumuonlyVtxCL->clear();mumuonlyPx->clear();mumuonlyPy->clear();mumuonlyPz->clear();
	mumuonlymu1Idx->clear();mumuonlymu2Idx->clear();mumuonlyctau->clear();mumuonlyctauerr->clear();mumuonlymuoverlapped->clear();mumuonlyChg->clear();
	mumuonlynsharedSeg->clear();

	//new mass constraint to be chekced by zhang
	mymass1234JJ->clear(); 
	mymass1234YY->clear(); 
	mymass1234psi2spsi2s->clear(); 
	mymass1234psi2sJ->clear(); 
	mymass1234YJ->clear(); 
	mymass1234Ypsi2s->clear(); 
	mymass1234Y12mumu->clear(); 
	mymass1234Y34mumu->clear(); 
	mymass1234J12mumu->clear(); 
	mymass1234J34mumu->clear(); 
	mymass1324JJ->clear();  
	mymass1324YY->clear();  
	mymass1324psi2spsi2s->clear(); 
	mymass1324psi2sJ->clear(); 
	mymass1324YJ->clear(); 
	mymass1324Ypsi2s->clear(); 
	mymass1324Y13mumu->clear(); 
	mymass1324Y24mumu->clear(); 
	mymass1324J13mumu->clear(); 
	mymass1324J24mumu->clear(); 
	mymass1423JJ->clear();  
	mymass1423YY->clear();  
	mymass1423psi2spsi2s->clear(); 
	mymass1423psi2sJ->clear(); 
	mymass1423YJ->clear(); 
	mymass1423Ypsi2s->clear(); 
	mymass1423Y14mumu->clear(); 
	mymass1423Y23mumu->clear(); 
	mymass1423J14mumu->clear(); 
	mymass1423J23mumu->clear();
	myX1JJChiProb->clear(); 
	myX2JJChiProb->clear(); 
	myX1YYChiProb->clear(); 
	myX2YYChiProb->clear(); 
	myX1psi2spsi2sChiProb->clear(); 
	myX2psi2spsi2sChiProb->clear(); 
	myX1psi2sJChiProb->clear(); 
	myX2psi2sJChiProb->clear(); 
	myX1YJChiProb->clear(); 
	myX2YJChiProb->clear(); 
	myX1Ypsi2sChiProb->clear(); 
	myX2Ypsi2sChiProb->clear(); 
	myX1Y12mumuChiProb->clear(); 
	myX2Y12mumuChiProb->clear(); 
	myX1Y34mumuChiProb->clear(); 
	myX2Y34mumuChiProb->clear(); 
	myX1J12mumuChiProb->clear(); 
	myX2J12mumuChiProb->clear(); 
	myX1J34mumuChiProb->clear(); 
	myX2J34mumuChiProb->clear(); 
	myX3JJChiProb->clear(); 
	myX4JJChiProb->clear(); 
	myX3YYChiProb->clear(); 
	myX4YYChiProb->clear(); 
	myX3psi2spsi2sChiProb->clear(); 
	myX4psi2spsi2sChiProb->clear(); 
	myX3psi2sJChiProb->clear(); 
	myX4psi2sJChiProb->clear(); 
	myX3YJChiProb->clear(); 
	myX4YJChiProb->clear(); 
	myX3Ypsi2sChiProb->clear(); 
	myX4Ypsi2sChiProb->clear(); 
	myX3Y13mumuChiProb->clear(); 
	myX4Y13mumuChiProb->clear(); 
	myX3Y24mumuChiProb->clear(); 
	myX4Y24mumuChiProb->clear(); 
	myX3J13mumuChiProb->clear(); 
	myX4J13mumuChiProb->clear(); 
	myX3J24mumuChiProb->clear(); 
	myX4J24mumuChiProb->clear(); 
	myX5JJChiProb->clear(); 
	myX6JJChiProb->clear(); 
	myX5YYChiProb->clear(); 
	myX6YYChiProb->clear(); 
	myX5psi2spsi2sChiProb->clear(); 
	myX6psi2spsi2sChiProb->clear(); 
	myX5psi2sJChiProb->clear(); 
	myX6psi2sJChiProb->clear(); 
	myX5YJChiProb->clear(); 
	myX6YJChiProb->clear(); 
	myX5Ypsi2sChiProb->clear(); 
	myX6Ypsi2sChiProb->clear(); 
	myX5Y14mumuChiProb->clear(); 
	myX6Y14mumuChiProb->clear(); 
	myX5Y23mumuChiProb->clear(); 
	myX6Y23mumuChiProb->clear(); 
	myX5J14mumuChiProb->clear(); 
	myX6J14mumuChiProb->clear(); 
	myX5J23mumuChiProb->clear(); 
	myX6J23mumuChiProb->clear();
	//

	//added by Jingqing Zhang, 2020.12.16
	//JJ
	my4muVtxCL1234JJ->clear();myX1Px1234JJ->clear();myX1Py1234JJ->clear();myX1Pz1234JJ->clear();myX1M1234JJ->clear();myX2Px1234JJ->clear();myX2Py1234JJ->clear();myX2Pz1234JJ->clear();myX2M1234JJ->clear();
	my4muVtxCL1324JJ->clear();myX3Px1324JJ->clear();myX3Py1324JJ->clear();myX3Pz1324JJ->clear();myX3M1324JJ->clear();myX4Px1324JJ->clear();myX4Py1324JJ->clear();myX4Pz1324JJ->clear();myX4M1324JJ->clear();
	my4muVtxCL1423JJ->clear();myX5Px1423JJ->clear();myX5Py1423JJ->clear();myX5Pz1423JJ->clear();myX5M1423JJ->clear();myX6Px1423JJ->clear();myX6Py1423JJ->clear();myX6Pz1423JJ->clear();myX6M1423JJ->clear();
	//YY
	my4muVtxCL1234YY->clear();myX1Px1234YY->clear();myX1Py1234YY->clear();myX1Pz1234YY->clear();myX1M1234YY->clear();myX2Px1234YY->clear();myX2Py1234YY->clear();myX2Pz1234YY->clear();myX2M1234YY->clear();
	my4muVtxCL1324YY->clear();myX3Px1324YY->clear();myX3Py1324YY->clear();myX3Pz1324YY->clear();myX3M1324YY->clear();myX4Px1324YY->clear();myX4Py1324YY->clear();myX4Pz1324YY->clear();myX4M1324YY->clear();
	my4muVtxCL1423YY->clear();myX5Px1423YY->clear();myX5Py1423YY->clear();myX5Pz1423YY->clear();myX5M1423YY->clear();myX6Px1423YY->clear();myX6Py1423YY->clear();myX6Pz1423YY->clear();myX6M1423YY->clear();
	//psi2spsi2s
	my4muVtxCL1234psi2spsi2s->clear();myX1Px1234psi2spsi2s->clear();myX1Py1234psi2spsi2s->clear();myX1Pz1234psi2spsi2s->clear();myX1M1234psi2spsi2s->clear();myX2Px1234psi2spsi2s->clear();myX2Py1234psi2spsi2s->clear();myX2Pz1234psi2spsi2s->clear();myX2M1234psi2spsi2s->clear();
	my4muVtxCL1324psi2spsi2s->clear();myX3Px1324psi2spsi2s->clear();myX3Py1324psi2spsi2s->clear();myX3Pz1324psi2spsi2s->clear();myX3M1324psi2spsi2s->clear();myX4Px1324psi2spsi2s->clear();myX4Py1324psi2spsi2s->clear();myX4Pz1324psi2spsi2s->clear();myX4M1324psi2spsi2s->clear();
	my4muVtxCL1423psi2spsi2s->clear();myX5Px1423psi2spsi2s->clear();myX5Py1423psi2spsi2s->clear();myX5Pz1423psi2spsi2s->clear();myX5M1423psi2spsi2s->clear();myX6Px1423psi2spsi2s->clear();myX6Py1423psi2spsi2s->clear();myX6Pz1423psi2spsi2s->clear();myX6M1423psi2spsi2s->clear();	
	//psi2sJ
	my4muVtxCL1234psi2sJ->clear();myX1Px1234psi2sJ->clear();myX1Py1234psi2sJ->clear();myX1Pz1234psi2sJ->clear();myX1M1234psi2sJ->clear();myX2Px1234psi2sJ->clear();myX2Py1234psi2sJ->clear();myX2Pz1234psi2sJ->clear();myX2M1234psi2sJ->clear();
	my4muVtxCL1324psi2sJ->clear();myX3Px1324psi2sJ->clear();myX3Py1324psi2sJ->clear();myX3Pz1324psi2sJ->clear();myX3M1324psi2sJ->clear();myX4Px1324psi2sJ->clear();myX4Py1324psi2sJ->clear();myX4Pz1324psi2sJ->clear();myX4M1324psi2sJ->clear();
	my4muVtxCL1423psi2sJ->clear();myX5Px1423psi2sJ->clear();myX5Py1423psi2sJ->clear();myX5Pz1423psi2sJ->clear();myX5M1423psi2sJ->clear();myX6Px1423psi2sJ->clear();myX6Py1423psi2sJ->clear();myX6Pz1423psi2sJ->clear();myX6M1423psi2sJ->clear();
	//YJ
	my4muVtxCL1234YJ->clear();myX1Px1234YJ->clear();myX1Py1234YJ->clear();myX1Pz1234YJ->clear();myX1M1234YJ->clear();myX2Px1234YJ->clear();myX2Py1234YJ->clear();myX2Pz1234YJ->clear();myX2M1234YJ->clear();
	my4muVtxCL1324YJ->clear();myX3Px1324YJ->clear();myX3Py1324YJ->clear();myX3Pz1324YJ->clear();myX3M1324YJ->clear();myX4Px1324YJ->clear();myX4Py1324YJ->clear();myX4Pz1324YJ->clear();myX4M1324YJ->clear();
	my4muVtxCL1423YJ->clear();myX5Px1423YJ->clear();myX5Py1423YJ->clear();myX5Pz1423YJ->clear();myX5M1423YJ->clear();myX6Px1423YJ->clear();myX6Py1423YJ->clear();myX6Pz1423YJ->clear();myX6M1423YJ->clear();
	//Ypsi2s
	my4muVtxCL1234Ypsi2s->clear();myX1Px1234Ypsi2s->clear();myX1Py1234Ypsi2s->clear();myX1Pz1234Ypsi2s->clear();myX1M1234Ypsi2s->clear();myX2Px1234Ypsi2s->clear();myX2Py1234Ypsi2s->clear();myX2Pz1234Ypsi2s->clear();myX2M1234Ypsi2s->clear();
	my4muVtxCL1324Ypsi2s->clear();myX3Px1324Ypsi2s->clear();myX3Py1324Ypsi2s->clear();myX3Pz1324Ypsi2s->clear();myX3M1324Ypsi2s->clear();myX4Px1324Ypsi2s->clear();myX4Py1324Ypsi2s->clear();myX4Pz1324Ypsi2s->clear();myX4M1324Ypsi2s->clear();
	my4muVtxCL1423Ypsi2s->clear();myX5Px1423Ypsi2s->clear();myX5Py1423Ypsi2s->clear();myX5Pz1423Ypsi2s->clear();myX5M1423Ypsi2s->clear();myX6Px1423Ypsi2s->clear();myX6Py1423Ypsi2s->clear();myX6Pz1423Ypsi2s->clear();myX6M1423Ypsi2s->clear();
	//Y12mumu
	my4muVtxCL1234Y12mumu->clear();myX1Px1234Y12mumu->clear();myX1Py1234Y12mumu->clear();myX1Pz1234Y12mumu->clear();myX1M1234Y12mumu->clear();myX2Px1234Y12mumu->clear();myX2Py1234Y12mumu->clear();myX2Pz1234Y12mumu->clear();myX2M1234Y12mumu->clear();
	my4muVtxCL1324Y13mumu->clear();myX3Px1324Y13mumu->clear();myX3Py1324Y13mumu->clear();myX3Pz1324Y13mumu->clear();myX3M1324Y13mumu->clear();myX4Px1324Y13mumu->clear();myX4Py1324Y13mumu->clear();myX4Pz1324Y13mumu->clear();myX4M1324Y13mumu->clear();
	my4muVtxCL1423Y14mumu->clear();myX5Px1423Y14mumu->clear();myX5Py1423Y14mumu->clear();myX5Pz1423Y14mumu->clear();myX5M1423Y14mumu->clear();myX6Px1423Y14mumu->clear();myX6Py1423Y14mumu->clear();myX6Pz1423Y14mumu->clear();myX6M1423Y14mumu->clear();
	//Y34mumu
	my4muVtxCL1234Y34mumu->clear();myX1Px1234Y34mumu->clear();myX1Py1234Y34mumu->clear();myX1Pz1234Y34mumu->clear();myX1M1234Y34mumu->clear();myX2Px1234Y34mumu->clear();myX2Py1234Y34mumu->clear();myX2Pz1234Y34mumu->clear();myX2M1234Y34mumu->clear();
	my4muVtxCL1324Y24mumu->clear();myX3Px1324Y24mumu->clear();myX3Py1324Y24mumu->clear();myX3Pz1324Y24mumu->clear();myX3M1324Y24mumu->clear();myX4Px1324Y24mumu->clear();myX4Py1324Y24mumu->clear();myX4Pz1324Y24mumu->clear();myX4M1324Y24mumu->clear();
	my4muVtxCL1423Y23mumu->clear();myX5Px1423Y23mumu->clear();myX5Py1423Y23mumu->clear();myX5Pz1423Y23mumu->clear();myX5M1423Y23mumu->clear();myX6Px1423Y23mumu->clear();myX6Py1423Y23mumu->clear();myX6Pz1423Y23mumu->clear();myX6M1423Y23mumu->clear();
	//J12mumu
	my4muVtxCL1234J12mumu->clear();myX1Px1234J12mumu->clear();myX1Py1234J12mumu->clear();myX1Pz1234J12mumu->clear();myX1M1234J12mumu->clear();myX2Px1234J12mumu->clear();myX2Py1234J12mumu->clear();myX2Pz1234J12mumu->clear();myX2M1234J12mumu->clear();
	my4muVtxCL1324J13mumu->clear();myX3Px1324J13mumu->clear();myX3Py1324J13mumu->clear();myX3Pz1324J13mumu->clear();myX3M1324J13mumu->clear();myX4Px1324J13mumu->clear();myX4Py1324J13mumu->clear();myX4Pz1324J13mumu->clear();myX4M1324J13mumu->clear();
	my4muVtxCL1423J14mumu->clear();myX5Px1423J14mumu->clear();myX5Py1423J14mumu->clear();myX5Pz1423J14mumu->clear();myX5M1423J14mumu->clear();myX6Px1423J14mumu->clear();myX6Py1423J14mumu->clear();myX6Pz1423J14mumu->clear();myX6M1423J14mumu->clear();
	//J34mumu
	my4muVtxCL1234J34mumu->clear();myX1Px1234J34mumu->clear();myX1Py1234J34mumu->clear();myX1Pz1234J34mumu->clear();myX1M1234J34mumu->clear();myX2Px1234J34mumu->clear();myX2Py1234J34mumu->clear();myX2Pz1234J34mumu->clear();myX2M1234J34mumu->clear();
	my4muVtxCL1324J24mumu->clear();myX3Px1324J24mumu->clear();myX3Py1324J24mumu->clear();myX3Pz1324J24mumu->clear();myX3M1324J24mumu->clear();myX4Px1324J24mumu->clear();myX4Py1324J24mumu->clear();myX4Pz1324J24mumu->clear();myX4M1324J24mumu->clear();
	my4muVtxCL1423J23mumu->clear();myX5Px1423J23mumu->clear();myX5Py1423J23mumu->clear();myX5Pz1423J23mumu->clear();myX5M1423J23mumu->clear();myX6Px1423J23mumu->clear();myX6Py1423J23mumu->clear();myX6Pz1423J23mumu->clear();myX6M1423J23mumu->clear();
	//added by Jingqing Zhang end, 2020.12.16


//	if(doMC)
//	{
                Offical_Pythia_J_MC_xPdgId->clear();
                Offical_Pythia_J_MC_xPx->clear(); Offical_Pythia_J_MC_xPy->clear(); Offical_Pythia_J_MC_xPz->clear();
                Offical_Pythia_J_MC_xM->clear(); Offical_Pythia_J_MC_xChg->clear(); Offical_Pythia_J_MC_xPhi->clear();
                Offical_Pythia_Muon_PdgId->clear();
                Offical_Pythia_Muon_Pt->clear();Offical_Pythia_Muon_Eta->clear();Offical_Pythia_Muon_Px->clear();Offical_Pythia_Muon_Py->clear();Offical_Pythia_Muon_Pz->clear();
                Offical_Pythia_Muon_Mass->clear(); Offical_Pythia_Muon_Charge->clear();Offical_Pythia_Muon_Phi->clear();
		nxJHUMC=0;
		JHUMC_xPdgId->clear(); JHUMCDau1PdgId->clear(); JHUMCDau2PdgId->clear();
		JHUMC_xPx->clear(); JHUMC_xPy->clear(); JHUMC_xPz->clear(); JHUMC_xM->clear(); JHUMC_xChg->clear();
		JHUMC_Dau1muPx->clear(); JHUMC_Dau1muPy->clear(); JHUMC_Dau1muPz->clear(); JHUMC_Dau1muM->clear(); JHUMC_Dau1muChg->clear();JHUMC_Dau1muPdgId->clear();
		JHUMC_Dau2muPx->clear(); JHUMC_Dau2muPy->clear(); JHUMC_Dau2muPz->clear(); JHUMC_Dau2muM->clear(); JHUMC_Dau2muChg->clear();JHUMC_Dau2muPdgId->clear();
//	}




}                               // analyze


// ------------ method called once each job just before starting event loop  ------------
void MultiLepPAT::beginRun(edm::Run const &iRun, edm::EventSetup const &iSetup) {
}


void MultiLepPAT::beginJob() {
	edm::Service < TFileService > fs;

	X_One_Tree_ = fs->make < TTree > ("X_data", "X(3872) Data");

	X_One_Tree_->Branch("TrigRes", &trigRes);
	X_One_Tree_->Branch("TrigNames", &trigNames);
	X_One_Tree_->Branch("MatchTriggerNames", &MatchTriggerNames);
	X_One_Tree_->Branch("L1TrigRes", &L1TT);

	X_One_Tree_->Branch("evtNum", &evtNum, "evtNum/i");
	X_One_Tree_->Branch("runNum", &runNum, "runNum/i");
	X_One_Tree_->Branch("lumiNum", &lumiNum, "lumiNum/i");
	X_One_Tree_->Branch("nGoodPrimVtx", &nGoodPrimVtx, "nGoodPrimVtx/i");

	// inst. lumi is here 
	X_One_Tree_->Branch("mybxlumicorr",&mybxlumicorr,"mybxlumicorr/f");
	X_One_Tree_->Branch("myrawbxlumi",&myrawbxlumi,"myrawbxlumi/f");

	X_One_Tree_->Branch("priVtxX", &priVtxX, "priVtxX/f");
	X_One_Tree_->Branch("priVtxY", &priVtxY, "priVtxY/f");
	X_One_Tree_->Branch("priVtxZ", &priVtxZ, "priVtxZ/f");
	X_One_Tree_->Branch("priVtxXE", &priVtxXE, "priVtxXE/f");
	X_One_Tree_->Branch("priVtxYE", &priVtxYE, "priVtxYE/f");
	X_One_Tree_->Branch("priVtxZE", &priVtxZE, "priVtxZE/f");
	X_One_Tree_->Branch("priVtxChiNorm", &priVtxChiNorm, "priVtxChiNorm/f");
	X_One_Tree_->Branch("priVtxChi", &priVtxChi, "priVtxChi/f");
	X_One_Tree_->Branch("priVtxCL", &priVtxCL, "priVtxCL/f");

	X_One_Tree_->Branch("PriVtxXCorrX", &PriVtxXCorrX);
	X_One_Tree_->Branch("PriVtxXCorrY", &PriVtxXCorrY);
	X_One_Tree_->Branch("PriVtxXCorrZ", &PriVtxXCorrZ);
	X_One_Tree_->Branch("PriVtxXCorrEX", &PriVtxXCorrEX);
	X_One_Tree_->Branch("PriVtxXCorrEY", &PriVtxXCorrEY);
	X_One_Tree_->Branch("PriVtxXCorrEZ", &PriVtxXCorrEZ);
	X_One_Tree_->Branch("PriVtxXCorrC2", &PriVtxXCorrC2);
	X_One_Tree_->Branch("PriVtxXCorrCL", &PriVtxXCorrCL);


	X_One_Tree_->Branch("nMu", &nMu, "nMu/i");
	X_One_Tree_->Branch("muPx", &muPx);
	X_One_Tree_->Branch("muPy", &muPy);
	X_One_Tree_->Branch("muPz", &muPz);
	X_One_Tree_->Branch("muD0", &muD0);
	X_One_Tree_->Branch("muD0E", &muD0E);
	X_One_Tree_->Branch("muDz", &muDz);
	X_One_Tree_->Branch("muChi2", &muChi2);
	X_One_Tree_->Branch("muGlChi2", &muGlChi2);
	X_One_Tree_->Branch("mufHits", &mufHits);
	X_One_Tree_->Branch("muFirstBarrel", &muFirstBarrel);
	X_One_Tree_->Branch("muFirstEndCap", &muFirstEndCap);
	X_One_Tree_->Branch("muDzVtx", &muDzVtx);
	X_One_Tree_->Branch("muDxyVtx", &muDxyVtx);
	X_One_Tree_->Branch("muNDF", &muNDF);
	X_One_Tree_->Branch("muGlNDF", &muGlNDF);
	X_One_Tree_->Branch("muPhits", &muPhits);
	X_One_Tree_->Branch("muShits", &muShits);
	X_One_Tree_->Branch("muGlMuHits", &muGlMuHits);
	X_One_Tree_->Branch("muType", &muType);
	X_One_Tree_->Branch("muQual", &muQual);
	X_One_Tree_->Branch("muTrack", &muTrack);
	X_One_Tree_->Branch("muCharge", &muCharge);
	X_One_Tree_->Branch("muIsoratio", &muIsoratio);
	X_One_Tree_->Branch("munMatchedSeg",&munMatchedSeg);
	X_One_Tree_->Branch("muIsGoodSoftMuonNewIlseMod",&muIsGoodSoftMuonNewIlseMod);
	X_One_Tree_->Branch("muIsGoodSoftMuonNewIlse",&muIsGoodSoftMuonNewIlse);
	X_One_Tree_->Branch("muIsGoodLooseMuonNew", &muIsGoodLooseMuonNew);
	X_One_Tree_->Branch("muIsGoodLooseMuon", &muIsGoodLooseMuon);
	X_One_Tree_->Branch("muIsGoodTightMuon", &muIsGoodTightMuon);  
	//patmuonid
	X_One_Tree_->Branch("muIsPatLooseMuon",&muIsPatLooseMuon);
	X_One_Tree_->Branch("muIsPatTightMuon",&muIsPatTightMuon);
	X_One_Tree_->Branch("muIsPatSoftMuon",&muIsPatSoftMuon);
	X_One_Tree_->Branch("muIsPatMediumMuon",&muIsPatMediumMuon);

	X_One_Tree_->Branch("muIsJpsiTrigMatch", &muIsJpsiTrigMatch);
	X_One_Tree_->Branch("muIsUpsTrigMatch", &muIsUpsTrigMatch);
	X_One_Tree_->Branch("muMVAMuonID", &muMVAMuonID);
	X_One_Tree_->Branch("musegmentCompatibility",&musegmentCompatibility);
	//test Stoyan
	X_One_Tree_->Branch("mupulldXdZ_pos_noArb", &mupulldXdZ_pos_noArb);
	X_One_Tree_->Branch("mupulldYdZ_pos_noArb", &mupulldYdZ_pos_noArb);
	X_One_Tree_->Branch("mupulldXdZ_pos_ArbDef", &mupulldXdZ_pos_ArbDef);
	X_One_Tree_->Branch("mupulldYdZ_pos_ArbDef", &mupulldYdZ_pos_ArbDef);
	X_One_Tree_->Branch("mupulldXdZ_pos_ArbST", &mupulldXdZ_pos_ArbST);
	X_One_Tree_->Branch("mupulldYdZ_pos_ArbST", &mupulldYdZ_pos_ArbST);
	X_One_Tree_->Branch("mupulldXdZ_pos_noArb_any", &mupulldXdZ_pos_noArb_any);
	X_One_Tree_->Branch("mupulldYdZ_pos_noArb_any", &mupulldYdZ_pos_noArb_any);


	X_One_Tree_->Branch("muUpsVrtxMatch", &muUpsVrtxMatch);
	X_One_Tree_->Branch("muL3TriggerMatch", &muL3TriggerMatch);

	X_One_Tree_->Branch("nMyFourMuon", &nMyFourMuon, "nMyFourMuon/i");
	X_One_Tree_->Branch("MyFourMuonTrigMatch", &MyFourMuonTrigMatch);
	X_One_Tree_->Branch("MyFourMuonChg", &MyFourMuonChg);

	X_One_Tree_->Branch("MyFourMuonMass", &MyFourMuonMass);
	X_One_Tree_->Branch("MyFourMuonMassErr", &MyFourMuonMassErr);

	X_One_Tree_->Branch("MyFourMuonCTau", &MyFourMuonCTau); 
	X_One_Tree_->Branch("MyFourMuonCTauErr", &MyFourMuonCTauErr);
	//////////////// Vrtx Hit Pattern/////////////
	X_One_Tree_->Branch("MyHitBeforeVrtx", &MyHitBeforeVrtx);
	X_One_Tree_->Branch("MyMissAfterVrtx", &MyMissAfterVrtx);
	//////////////New Branches////////////////////
	X_One_Tree_->Branch("My1234Mass",&My1234Mass);
	X_One_Tree_->Branch("My1324Mass",&My1324Mass);
	X_One_Tree_->Branch("My1423Mass",&My1423Mass);

	X_One_Tree_->Branch("My1234JpsiDisXY",&My1234JpsiDisXY);
	X_One_Tree_->Branch("My1324JpsiDisXY",&My1324JpsiDisXY);
	X_One_Tree_->Branch("My1423JpsiDisXY",&My1423JpsiDisXY);
	X_One_Tree_->Branch("My1234JpsiDisZ",&My1234JpsiDisZ);
	X_One_Tree_->Branch("My1324JpsiDisZ",&My1324JpsiDisZ);
	X_One_Tree_->Branch("My1423JpsiDisZ",&My1423JpsiDisZ);

	X_One_Tree_->Branch("MyJpsi1CTau_Mu12",&MyJpsi1CTau_Mu12);
	X_One_Tree_->Branch("MyJpsi1CTauErr_Mu12",&MyJpsi1CTauErr_Mu12);
	X_One_Tree_->Branch("MyJpsi1ChiProb_Mu12",&MyJpsi1ChiProb_Mu12);
	X_One_Tree_->Branch("MyJpsi1HitsBeforeMu12",&MyJpsi1HitsBeforeMu12);
	X_One_Tree_->Branch("MyJpsi1MissAfterMu12",&MyJpsi1MissAfterMu12);

	X_One_Tree_->Branch("MyJpsi2CTau_Mu34",&MyJpsi2CTau_Mu34);
	X_One_Tree_->Branch("MyJpsi2CTauErr_Mu34",&MyJpsi2CTauErr_Mu34);
	X_One_Tree_->Branch("MyJpsi2ChiProb_Mu34",&MyJpsi2ChiProb_Mu34);
	X_One_Tree_->Branch("MyJpsi2HitsBeforeMu34",&MyJpsi2HitsBeforeMu34);
	X_One_Tree_->Branch("MyJpsi2MissAfterMu34",&MyJpsi2MissAfterMu34);

	X_One_Tree_->Branch("MyJpsi3CTau_Mu13",&MyJpsi3CTau_Mu13);
	X_One_Tree_->Branch("MyJpsi3CTauErr_Mu13",&MyJpsi3CTauErr_Mu13);
	X_One_Tree_->Branch("MyJpsi3ChiProb_Mu13",&MyJpsi3ChiProb_Mu13);
	X_One_Tree_->Branch("MyJpsi3HitsBeforeMu13",&MyJpsi3HitsBeforeMu13);
	X_One_Tree_->Branch("MyJpsi3MissAfterMu13",&MyJpsi3MissAfterMu13);

	X_One_Tree_->Branch("MyJpsi4CTau_Mu24",&MyJpsi4CTau_Mu24);
	X_One_Tree_->Branch("MyJpsi4CTauErr_Mu24",&MyJpsi4CTauErr_Mu24);
	X_One_Tree_->Branch("MyJpsi4ChiProb_Mu24",&MyJpsi4ChiProb_Mu24);
	X_One_Tree_->Branch("MyJpsi4HitsBeforeMu24",&MyJpsi4HitsBeforeMu24);
	X_One_Tree_->Branch("MyJpsi4MissAfterMu24",&MyJpsi4MissAfterMu24);


	X_One_Tree_->Branch("MyJpsi5CTau_Mu14",&MyJpsi5CTau_Mu14);
	X_One_Tree_->Branch("MyJpsi5CTauErr_Mu14",&MyJpsi5CTauErr_Mu14);
	X_One_Tree_->Branch("MyJpsi5ChiProb_Mu14",&MyJpsi5ChiProb_Mu14);
	X_One_Tree_->Branch("MyJpsi5HitsBeforeMu14",&MyJpsi5HitsBeforeMu14);
	X_One_Tree_->Branch("MyJpsi5MissAfterMu14",&MyJpsi5MissAfterMu14);


	X_One_Tree_->Branch("MyJpsi6CTau_Mu23",&MyJpsi6CTau_Mu23);
	X_One_Tree_->Branch("MyJpsi6CTauErr_Mu23",&MyJpsi6CTauErr_Mu23);
	X_One_Tree_->Branch("MyJpsi6ChiProb_Mu23",&MyJpsi6ChiProb_Mu23);
	X_One_Tree_->Branch("MyJpsi6HitsBeforeMu23",&MyJpsi6HitsBeforeMu23);
	X_One_Tree_->Branch("MyJpsi6MissAfterMu23",&MyJpsi6MissAfterMu23);

	X_One_Tree_->Branch("MyJpsi1Mass_Mu12",&MyJpsi1Mass_Mu12);
	X_One_Tree_->Branch("MyJpsi1MassErr_Mu12",&MyJpsi1MassErr_Mu12);
	X_One_Tree_->Branch("MyJpsi2Mass_Mu34",&MyJpsi2Mass_Mu34);
	X_One_Tree_->Branch("MyJpsi2MassErr_Mu34",&MyJpsi2MassErr_Mu34);
	X_One_Tree_->Branch("MyJpsi3Mass_Mu13",&MyJpsi3Mass_Mu13);
	X_One_Tree_->Branch("MyJpsi3MassErr_Mu13",&MyJpsi3MassErr_Mu13);
	X_One_Tree_->Branch("MyJpsi4Mass_Mu24",&MyJpsi4Mass_Mu24);
	X_One_Tree_->Branch("MyJpsi4MassErr_Mu24",&MyJpsi4MassErr_Mu24);
	X_One_Tree_->Branch("MyJpsi5Mass_Mu14",&MyJpsi5Mass_Mu14);
	X_One_Tree_->Branch("MyJpsi5MassErr_Mu14",&MyJpsi5MassErr_Mu14);
	X_One_Tree_->Branch("MyJpsi6Mass_Mu23",&MyJpsi6Mass_Mu23);
	X_One_Tree_->Branch("MyJpsi6MassErr_Mu23",&MyJpsi6MassErr_Mu23);


	X_One_Tree_->Branch("MyFourMuonOverlap12", &MyFourMuonOverlap12);
	X_One_Tree_->Branch("MyFourMuonOverlap13", &MyFourMuonOverlap13);
	X_One_Tree_->Branch("MyFourMuonOverlap14", &MyFourMuonOverlap14);
	X_One_Tree_->Branch("MyFourMuonOverlap23", &MyFourMuonOverlap23);
	X_One_Tree_->Branch("MyFourMuonOverlap24", &MyFourMuonOverlap24);
	X_One_Tree_->Branch("MyFourMuonOverlap34", &MyFourMuonOverlap34);
	X_One_Tree_->Branch("MyFourMuonSharedSeg12", &MyFourMuonSharedSeg12);
	X_One_Tree_->Branch("MyFourMuonSharedSeg13", &MyFourMuonSharedSeg13);
	X_One_Tree_->Branch("MyFourMuonSharedSeg14", &MyFourMuonSharedSeg14);
	X_One_Tree_->Branch("MyFourMuonSharedSeg23", &MyFourMuonSharedSeg23);
	X_One_Tree_->Branch("MyFourMuonSharedSeg24", &MyFourMuonSharedSeg24);
	X_One_Tree_->Branch("MyFourMuonSharedSeg34", &MyFourMuonSharedSeg34);


	X_One_Tree_->Branch("MyFourMuonVtxCL", &MyFourMuonVtxCL);
	X_One_Tree_->Branch("MyFourMuonVtxC2", &MyFourMuonVtxC2);
	X_One_Tree_->Branch("MyFourMuonPx", &MyFourMuonPx);
	X_One_Tree_->Branch("MyFourMuonPy", &MyFourMuonPy);
	X_One_Tree_->Branch("MyFourMuonPz", &MyFourMuonPz);    
	X_One_Tree_->Branch("MyFourMuonDecayVtxX", &MyFourMuonDecayVtxX);
	X_One_Tree_->Branch("MyFourMuonDecayVtxY", &MyFourMuonDecayVtxY);
	X_One_Tree_->Branch("MyFourMuonDecayVtxZ", &MyFourMuonDecayVtxZ);    
	X_One_Tree_->Branch("MyFourMuonDecayVtxXE", &MyFourMuonDecayVtxXE);
	X_One_Tree_->Branch("MyFourMuonDecayVtxYE", &MyFourMuonDecayVtxYE);
	X_One_Tree_->Branch("MyFourMuonDecayVtxZE", &MyFourMuonDecayVtxZE);    
	X_One_Tree_->Branch("MyFourMuonMu1Idx", &MyFourMuonMu1Idx);
	X_One_Tree_->Branch("MyFourMuonMu2Idx", &MyFourMuonMu2Idx);
	X_One_Tree_->Branch("MyFourMuonMu2Px", &MyFourMuonMu2Px);
	X_One_Tree_->Branch("MyFourMuonMu2Py", &MyFourMuonMu2Py);
	X_One_Tree_->Branch("MyFourMuonMu2Pz", &MyFourMuonMu2Pz);
	X_One_Tree_->Branch("MyFourMuonMu1Px", &MyFourMuonMu1Px);
	X_One_Tree_->Branch("MyFourMuonMu1Py", &MyFourMuonMu1Py);
	X_One_Tree_->Branch("MyFourMuonMu1Pz", &MyFourMuonMu1Pz);
	X_One_Tree_->Branch("MyFourMuonMu2fChi2", &MyFourMuonMu2fChi2);
	X_One_Tree_->Branch("MyFourMuonMu2fNDF", &MyFourMuonMu2fNDF);
	X_One_Tree_->Branch("MyFourMuonMu1fChi2", &MyFourMuonMu1fChi2);
	X_One_Tree_->Branch("MyFourMuonMu1fNDF", &MyFourMuonMu1fNDF);

	X_One_Tree_->Branch("MyFourMuoncosAlpha",&MyFourMuoncosAlpha);
	X_One_Tree_->Branch("MyFourMuonFLSig",&MyFourMuonFLSig);
	X_One_Tree_->Branch("MyFourMuonrVtxMag2D",&MyFourMuonrVtxMag2D);
	X_One_Tree_->Branch("MyFourMuonsigmaRvtxMag2D",&MyFourMuonsigmaRvtxMag2D);
	X_One_Tree_->Branch("MyFourMuonTrkIsoOverFourMuSumpt",&MyFourMuonTrkIsoOverFourMuSumpt);
	X_One_Tree_->Branch("MyFourMuonTrkIsoOverFourMuVectpt",&MyFourMuonTrkIsoOverFourMuVectpt);

	X_One_Tree_->Branch("MyFourMuonMu3fNDF", &MyFourMuonMu3fNDF);
	X_One_Tree_->Branch("MyFourMuonMu3Idx",&MyFourMuonMu3Idx);
	X_One_Tree_->Branch("MyFourMuonMu3Px",&MyFourMuonMu3Px);
	X_One_Tree_->Branch("MyFourMuonMu3Py",&MyFourMuonMu3Py);
	X_One_Tree_->Branch("MyFourMuonMu3Pz",&MyFourMuonMu3Pz);
	X_One_Tree_->Branch("MyFourMuonMu3fChi2",&MyFourMuonMu3fChi2);

	X_One_Tree_->Branch("MyFourMuonMu4fNDF", &MyFourMuonMu4fNDF);
	X_One_Tree_->Branch("MyFourMuonMu4Idx",&MyFourMuonMu4Idx);
	X_One_Tree_->Branch("MyFourMuonMu4Px",&MyFourMuonMu4Px);
	X_One_Tree_->Branch("MyFourMuonMu4Py",&MyFourMuonMu4Py);
	X_One_Tree_->Branch("MyFourMuonMu4Pz",&MyFourMuonMu4Pz);
	X_One_Tree_->Branch("MyFourMuonMu4fChi2",&MyFourMuonMu4fChi2);


	//added by yik
	X_One_Tree_->Branch("nmumuonly",&nmumuonly);
	X_One_Tree_->Branch("mumuonlyMass",&mumuonlyMass);
	X_One_Tree_->Branch("mumuonlyMassErr",&mumuonlyMassErr);
	X_One_Tree_->Branch("mumuonlyVtxCL",&mumuonlyVtxCL);
	X_One_Tree_->Branch("mumuonlyPx",&mumuonlyPx);
	X_One_Tree_->Branch("mumuonlyPy",&mumuonlyPy);
	X_One_Tree_->Branch("mumuonlyPz",&mumuonlyPz);
	X_One_Tree_->Branch("mumuonlymu1Idx",&mumuonlymu1Idx);
	X_One_Tree_->Branch("mumuonlymu2Idx",&mumuonlymu2Idx);
	X_One_Tree_->Branch("mumuonlyctau",&mumuonlyctau);
	X_One_Tree_->Branch("mumuonlyctauerr",&mumuonlyctauerr);
	X_One_Tree_->Branch("mumuonlymuoverlapped",&mumuonlymuoverlapped);
	X_One_Tree_->Branch("mumuonlyChg",&mumuonlyChg);
	X_One_Tree_->Branch("mumuonlynsharedSeg",&mumuonlynsharedSeg);

	//new mass constraint variables to be chekced by zhang
	X_One_Tree_->Branch("mymass1234JJ",&mymass1234JJ); 
	X_One_Tree_->Branch("mymass1234YY",&mymass1234YY); 
	X_One_Tree_->Branch("mymass1234psi2spsi2s",&mymass1234psi2spsi2s); 
	X_One_Tree_->Branch("mymass1234psi2sJ",&mymass1234psi2sJ); 
	X_One_Tree_->Branch("mymass1234YJ",&mymass1234YJ); 
	X_One_Tree_->Branch("mymass1234Ypsi2s",&mymass1234Ypsi2s); 
	X_One_Tree_->Branch("mymass1234Y12mumu",&mymass1234Y12mumu); 
	X_One_Tree_->Branch("mymass1234Y34mumu",&mymass1234Y34mumu); 
	X_One_Tree_->Branch("mymass1234J12mumu",&mymass1234J12mumu); 
	X_One_Tree_->Branch("mymass1234J34mumu",&mymass1234J34mumu); 
	X_One_Tree_->Branch("mymass1324JJ",&mymass1324JJ);  
	X_One_Tree_->Branch("mymass1324YY",&mymass1324YY);  
	X_One_Tree_->Branch("mymass1324psi2spsi2s",&mymass1324psi2spsi2s); 
	X_One_Tree_->Branch("mymass1324psi2sJ",&mymass1324psi2sJ); 
	X_One_Tree_->Branch("mymass1324YJ",&mymass1324YJ); 
	X_One_Tree_->Branch("mymass1324Ypsi2s",&mymass1324Ypsi2s); 
	X_One_Tree_->Branch("mymass1324Y13mumu",&mymass1324Y13mumu); 
	X_One_Tree_->Branch("mymass1324Y24mumu",&mymass1324Y24mumu); 
	X_One_Tree_->Branch("mymass1324J13mumu",&mymass1324J13mumu); 
	X_One_Tree_->Branch("mymass1324J24mumu",&mymass1324J24mumu); 
	X_One_Tree_->Branch("mymass1423JJ",&mymass1423JJ);  
	X_One_Tree_->Branch("mymass1423YY",&mymass1423YY);  
	X_One_Tree_->Branch("mymass1423psi2spsi2s",&mymass1423psi2spsi2s); 
	X_One_Tree_->Branch("mymass1423psi2sJ",&mymass1423psi2sJ); 
	X_One_Tree_->Branch("mymass1423YJ",&mymass1423YJ); 
	X_One_Tree_->Branch("mymass1423Ypsi2s",&mymass1423Ypsi2s); 
	X_One_Tree_->Branch("mymass1423Y14mumu",&mymass1423Y14mumu); 
	X_One_Tree_->Branch("mymass1423Y23mumu",&mymass1423Y23mumu); 
	X_One_Tree_->Branch("mymass1423J14mumu",&mymass1423J14mumu); 
	X_One_Tree_->Branch("mymass1423J23mumu",&mymass1423J23mumu);
	X_One_Tree_->Branch("myX1JJChiProb",&myX1JJChiProb); 
	X_One_Tree_->Branch("myX2JJChiProb",&myX2JJChiProb); 
	X_One_Tree_->Branch("myX1YYChiProb",&myX1YYChiProb); 
	X_One_Tree_->Branch("myX2YYChiProb",&myX2YYChiProb); 
	X_One_Tree_->Branch("myX1psi2spsi2sChiProb",&myX1psi2spsi2sChiProb); 
	X_One_Tree_->Branch("myX2psi2spsi2sChiProb",&myX2psi2spsi2sChiProb); 
	X_One_Tree_->Branch("myX1psi2sJChiProb",&myX1psi2sJChiProb); 
	X_One_Tree_->Branch("myX2psi2sJChiProb",&myX2psi2sJChiProb); 
	X_One_Tree_->Branch("myX1YJChiProb",&myX1YJChiProb); 
	X_One_Tree_->Branch("myX2YJChiProb",&myX2YJChiProb); 
	X_One_Tree_->Branch("myX1Ypsi2sChiProb",&myX1Ypsi2sChiProb); 
	X_One_Tree_->Branch("myX2Ypsi2sChiProb",&myX2Ypsi2sChiProb); 
	X_One_Tree_->Branch("myX1Y12mumuChiProb",&myX1Y12mumuChiProb); 
	X_One_Tree_->Branch("myX2Y12mumuChiProb",&myX2Y12mumuChiProb); 
	X_One_Tree_->Branch("myX1Y34mumuChiProb",&myX1Y34mumuChiProb); 
	X_One_Tree_->Branch("myX2Y34mumuChiProb",&myX2Y34mumuChiProb); 
	X_One_Tree_->Branch("myX1J12mumuChiProb",&myX1J12mumuChiProb); 
	X_One_Tree_->Branch("myX2J12mumuChiProb",&myX2J12mumuChiProb); 
	X_One_Tree_->Branch("myX1J34mumuChiProb",&myX1J34mumuChiProb); 
	X_One_Tree_->Branch("myX2J34mumuChiProb",&myX2J34mumuChiProb); 
	X_One_Tree_->Branch("myX3JJChiProb",&myX3JJChiProb); 
	X_One_Tree_->Branch("myX4JJChiProb",&myX4JJChiProb); 
	X_One_Tree_->Branch("myX3YYChiProb",&myX3YYChiProb); 
	X_One_Tree_->Branch("myX4YYChiProb",&myX4YYChiProb); 
	X_One_Tree_->Branch("myX3psi2spsi2sChiProb",&myX3psi2spsi2sChiProb); 
	X_One_Tree_->Branch("myX4psi2spsi2sChiProb",&myX4psi2spsi2sChiProb); 
	X_One_Tree_->Branch("myX3psi2sJChiProb",&myX3psi2sJChiProb); 
	X_One_Tree_->Branch("myX4psi2sJChiProb",&myX4psi2sJChiProb); 
	X_One_Tree_->Branch("myX3YJChiProb",&myX3YJChiProb); 
	X_One_Tree_->Branch("myX4YJChiProb",&myX4YJChiProb); 
	X_One_Tree_->Branch("myX3Ypsi2sChiProb",&myX3Ypsi2sChiProb); 
	X_One_Tree_->Branch("myX4Ypsi2sChiProb",&myX4Ypsi2sChiProb); 
	X_One_Tree_->Branch("myX3Y13mumuChiProb",&myX3Y13mumuChiProb); 
	X_One_Tree_->Branch("myX4Y13mumuChiProb",&myX4Y13mumuChiProb); 
	X_One_Tree_->Branch("myX3Y24mumuChiProb",&myX3Y24mumuChiProb); 
	X_One_Tree_->Branch("myX4Y24mumuChiProb",&myX4Y24mumuChiProb); 
	X_One_Tree_->Branch("myX3J13mumuChiProb",&myX3J13mumuChiProb); 
	X_One_Tree_->Branch("myX4J13mumuChiProb",&myX4J13mumuChiProb); 
	X_One_Tree_->Branch("myX3J24mumuChiProb",&myX3J24mumuChiProb); 
	X_One_Tree_->Branch("myX4J24mumuChiProb",&myX4J24mumuChiProb); 
	X_One_Tree_->Branch("myX5JJChiProb",&myX5JJChiProb); 
	X_One_Tree_->Branch("myX6JJChiProb",&myX6JJChiProb); 
	X_One_Tree_->Branch("myX5YYChiProb",&myX5YYChiProb); 
	X_One_Tree_->Branch("myX6YYChiProb",&myX6YYChiProb); 
	X_One_Tree_->Branch("myX5psi2spsi2sChiProb",&myX5psi2spsi2sChiProb); 
	X_One_Tree_->Branch("myX6psi2spsi2sChiProb",&myX6psi2spsi2sChiProb); 
	X_One_Tree_->Branch("myX5psi2sJChiProb",&myX5psi2sJChiProb); 
	X_One_Tree_->Branch("myX6psi2sJChiProb",&myX6psi2sJChiProb); 
	X_One_Tree_->Branch("myX5YJChiProb",&myX5YJChiProb); 
	X_One_Tree_->Branch("myX6YJChiProb",&myX6YJChiProb); 
	X_One_Tree_->Branch("myX5Ypsi2sChiProb",&myX5Ypsi2sChiProb); 
	X_One_Tree_->Branch("myX6Ypsi2sChiProb",&myX6Ypsi2sChiProb); 
	X_One_Tree_->Branch("myX5Y14mumuChiProb",&myX5Y14mumuChiProb); 
	X_One_Tree_->Branch("myX6Y14mumuChiProb",&myX6Y14mumuChiProb); 
	X_One_Tree_->Branch("myX5Y23mumuChiProb",&myX5Y23mumuChiProb); 
	X_One_Tree_->Branch("myX6Y23mumuChiProb",&myX6Y23mumuChiProb); 
	X_One_Tree_->Branch("myX5J14mumuChiProb",&myX5J14mumuChiProb); 
	X_One_Tree_->Branch("myX6J14mumuChiProb",&myX6J14mumuChiProb); 
	X_One_Tree_->Branch("myX5J23mumuChiProb",&myX5J23mumuChiProb); 
	X_One_Tree_->Branch("myX6J23mumuChiProb",&myX6J23mumuChiProb);
	//new mass constraint variables
	//new mass constraint variables
	//Jingqing Zhang added
	//JJ
	X_One_Tree_->Branch("my4muVtxCL1234JJ", &my4muVtxCL1234JJ);
	X_One_Tree_->Branch("myX1Px1234JJ", &myX1Px1234JJ);
	X_One_Tree_->Branch("myX1Py1234JJ", &myX1Py1234JJ);
	X_One_Tree_->Branch("myX1Pz1234JJ", &myX1Pz1234JJ);
	X_One_Tree_->Branch("myX1M1234JJ", &myX1M1234JJ);
	X_One_Tree_->Branch("myX2Px1234JJ", &myX2Px1234JJ);
	X_One_Tree_->Branch("myX2Py1234JJ", &myX2Py1234JJ);
	X_One_Tree_->Branch("myX2Pz1234JJ", &myX2Pz1234JJ);
	X_One_Tree_->Branch("myX2M1234JJ", &myX2M1234JJ);
	X_One_Tree_->Branch("my4muVtxCL1324JJ", &my4muVtxCL1324JJ);
	X_One_Tree_->Branch("myX3Px1324JJ", &myX3Px1324JJ);
	X_One_Tree_->Branch("myX3Py1324JJ", &myX3Py1324JJ);
	X_One_Tree_->Branch("myX3Pz1324JJ", &myX3Pz1324JJ);
	X_One_Tree_->Branch("myX3M1324JJ", &myX3M1324JJ);
	X_One_Tree_->Branch("myX4Px1324JJ", &myX4Px1324JJ);
	X_One_Tree_->Branch("myX4Py1324JJ", &myX4Py1324JJ);
	X_One_Tree_->Branch("myX4Pz1324JJ", &myX4Pz1324JJ);
	X_One_Tree_->Branch("myX4M1324JJ", &myX4M1324JJ);
	X_One_Tree_->Branch("my4muVtxCL1423JJ", &my4muVtxCL1423JJ);
	X_One_Tree_->Branch("myX5Px1423JJ", &myX5Px1423JJ);
	X_One_Tree_->Branch("myX5Py1423JJ", &myX5Py1423JJ);
	X_One_Tree_->Branch("myX5Pz1423JJ", &myX5Pz1423JJ);
	X_One_Tree_->Branch("myX5M1423JJ", &myX5M1423JJ);
	X_One_Tree_->Branch("myX6Px1423JJ", &myX6Px1423JJ);
	X_One_Tree_->Branch("myX6Py1423JJ", &myX6Py1423JJ);
	X_One_Tree_->Branch("myX6Pz1423JJ", &myX6Pz1423JJ);
	X_One_Tree_->Branch("myX6M1423JJ", &myX6M1423JJ);
	//YY
	X_One_Tree_->Branch("my4muVtxCL1234YY", &my4muVtxCL1234YY);
	X_One_Tree_->Branch("myX1Px1234YY", &myX1Px1234YY);
	X_One_Tree_->Branch("myX1Py1234YY", &myX1Py1234YY);
	X_One_Tree_->Branch("myX1Pz1234YY", &myX1Pz1234YY);
	X_One_Tree_->Branch("myX1M1234YY", &myX1M1234YY);
	X_One_Tree_->Branch("myX2Px1234YY", &myX2Px1234YY);
	X_One_Tree_->Branch("myX2Py1234YY", &myX2Py1234YY);
	X_One_Tree_->Branch("myX2Pz1234YY", &myX2Pz1234YY);
	X_One_Tree_->Branch("myX2M1234YY", &myX2M1234YY);
	X_One_Tree_->Branch("my4muVtxCL1324YY", &my4muVtxCL1324YY);
	X_One_Tree_->Branch("myX3Px1324YY", &myX3Px1324YY);
	X_One_Tree_->Branch("myX3Py1324YY", &myX3Py1324YY);
	X_One_Tree_->Branch("myX3Pz1324YY", &myX3Pz1324YY);
	X_One_Tree_->Branch("myX3M1324YY", &myX3M1324YY);
	X_One_Tree_->Branch("myX4Px1324YY", &myX4Px1324YY);
	X_One_Tree_->Branch("myX4Py1324YY", &myX4Py1324YY);
	X_One_Tree_->Branch("myX4Pz1324YY", &myX4Pz1324YY);
	X_One_Tree_->Branch("myX4M1324YY", &myX4M1324YY);
	X_One_Tree_->Branch("my4muVtxCL1423YY", &my4muVtxCL1423YY);
	X_One_Tree_->Branch("myX5Px1423YY", &myX5Px1423YY);
	X_One_Tree_->Branch("myX5Py1423YY", &myX5Py1423YY);
	X_One_Tree_->Branch("myX5Pz1423YY", &myX5Pz1423YY);
	X_One_Tree_->Branch("myX5M1423YY", &myX5M1423YY);
	X_One_Tree_->Branch("myX6Px1423YY", &myX6Px1423YY);
	X_One_Tree_->Branch("myX6Py1423YY", &myX6Py1423YY);
	X_One_Tree_->Branch("myX6Pz1423YY", &myX6Pz1423YY);
	X_One_Tree_->Branch("myX6M1423YY", &myX6M1423YY);
	//psi2spsi2s
	X_One_Tree_->Branch("my4muVtxCL1234psi2spsi2s", &my4muVtxCL1234psi2spsi2s);
	X_One_Tree_->Branch("myX1Px1234psi2spsi2s", &myX1Px1234psi2spsi2s);
	X_One_Tree_->Branch("myX1Py1234psi2spsi2s", &myX1Py1234psi2spsi2s);
	X_One_Tree_->Branch("myX1Pz1234psi2spsi2s", &myX1Pz1234psi2spsi2s);
	X_One_Tree_->Branch("myX1M1234psi2spsi2s", &myX1M1234psi2spsi2s);
	X_One_Tree_->Branch("myX2Px1234psi2spsi2s", &myX2Px1234psi2spsi2s);
	X_One_Tree_->Branch("myX2Py1234psi2spsi2s", &myX2Py1234psi2spsi2s);
	X_One_Tree_->Branch("myX2Pz1234psi2spsi2s", &myX2Pz1234psi2spsi2s);
	X_One_Tree_->Branch("myX2M1234psi2spsi2s", &myX2M1234psi2spsi2s);
	X_One_Tree_->Branch("my4muVtxCL1324psi2spsi2s", &my4muVtxCL1324psi2spsi2s);
	X_One_Tree_->Branch("myX3Px1324psi2spsi2s", &myX3Px1324psi2spsi2s);
	X_One_Tree_->Branch("myX3Py1324psi2spsi2s", &myX3Py1324psi2spsi2s);
	X_One_Tree_->Branch("myX3Pz1324psi2spsi2s", &myX3Pz1324psi2spsi2s);
	X_One_Tree_->Branch("myX3M1324psi2spsi2s", &myX3M1324psi2spsi2s);
	X_One_Tree_->Branch("myX4Px1324psi2spsi2s", &myX4Px1324psi2spsi2s);
	X_One_Tree_->Branch("myX4Py1324psi2spsi2s", &myX4Py1324psi2spsi2s);
	X_One_Tree_->Branch("myX4Pz1324psi2spsi2s", &myX4Pz1324psi2spsi2s);
	X_One_Tree_->Branch("myX4M1324psi2spsi2s", &myX4M1324psi2spsi2s);
	X_One_Tree_->Branch("my4muVtxCL1423psi2spsi2s", &my4muVtxCL1423psi2spsi2s);
	X_One_Tree_->Branch("myX5Px1423psi2spsi2s", &myX5Px1423psi2spsi2s);
	X_One_Tree_->Branch("myX5Py1423psi2spsi2s", &myX5Py1423psi2spsi2s);
	X_One_Tree_->Branch("myX5Pz1423psi2spsi2s", &myX5Pz1423psi2spsi2s);
	X_One_Tree_->Branch("myX5M1423psi2spsi2s", &myX5M1423psi2spsi2s);
	X_One_Tree_->Branch("myX6Px1423psi2spsi2s", &myX6Px1423psi2spsi2s);
	X_One_Tree_->Branch("myX6Py1423psi2spsi2s", &myX6Py1423psi2spsi2s);
	X_One_Tree_->Branch("myX6Pz1423psi2spsi2s", &myX6Pz1423psi2spsi2s);
	X_One_Tree_->Branch("myX6M1423psi2spsi2s", &myX6M1423psi2spsi2s);
	//psi2sJ
	X_One_Tree_->Branch("my4muVtxCL1234psi2sJ", &my4muVtxCL1234psi2sJ);
	X_One_Tree_->Branch("myX1Px1234psi2sJ", &myX1Px1234psi2sJ);
	X_One_Tree_->Branch("myX1Py1234psi2sJ", &myX1Py1234psi2sJ);
	X_One_Tree_->Branch("myX1Pz1234psi2sJ", &myX1Pz1234psi2sJ);
	X_One_Tree_->Branch("myX1M1234psi2sJ", &myX1M1234psi2sJ);
	X_One_Tree_->Branch("myX2Px1234psi2sJ", &myX2Px1234psi2sJ);
	X_One_Tree_->Branch("myX2Py1234psi2sJ", &myX2Py1234psi2sJ);
	X_One_Tree_->Branch("myX2Pz1234psi2sJ", &myX2Pz1234psi2sJ);
	X_One_Tree_->Branch("myX2M1234psi2sJ", &myX2M1234psi2sJ);
	X_One_Tree_->Branch("my4muVtxCL1324psi2sJ", &my4muVtxCL1324psi2sJ);
	X_One_Tree_->Branch("myX3Px1324psi2sJ", &myX3Px1324psi2sJ);
	X_One_Tree_->Branch("myX3Py1324psi2sJ", &myX3Py1324psi2sJ);
	X_One_Tree_->Branch("myX3Pz1324psi2sJ", &myX3Pz1324psi2sJ);
	X_One_Tree_->Branch("myX3M1324psi2sJ", &myX3M1324psi2sJ);
	X_One_Tree_->Branch("myX4Px1324psi2sJ", &myX4Px1324psi2sJ);
	X_One_Tree_->Branch("myX4Py1324psi2sJ", &myX4Py1324psi2sJ);
	X_One_Tree_->Branch("myX4Pz1324psi2sJ", &myX4Pz1324psi2sJ);
	X_One_Tree_->Branch("myX4M1324psi2sJ", &myX4M1324psi2sJ);
	X_One_Tree_->Branch("my4muVtxCL1423psi2sJ", &my4muVtxCL1423psi2sJ);
	X_One_Tree_->Branch("myX5Px1423psi2sJ", &myX5Px1423psi2sJ);
	X_One_Tree_->Branch("myX5Py1423psi2sJ", &myX5Py1423psi2sJ);
	X_One_Tree_->Branch("myX5Pz1423psi2sJ", &myX5Pz1423psi2sJ);
	X_One_Tree_->Branch("myX5M1423psi2sJ", &myX5M1423psi2sJ);
	X_One_Tree_->Branch("myX6Px1423psi2sJ", &myX6Px1423psi2sJ);
	X_One_Tree_->Branch("myX6Py1423psi2sJ", &myX6Py1423psi2sJ);
	X_One_Tree_->Branch("myX6Pz1423psi2sJ", &myX6Pz1423psi2sJ);
	X_One_Tree_->Branch("myX6M1423psi2sJ", &myX6M1423psi2sJ);
	//YJ
	X_One_Tree_->Branch("my4muVtxCL1234YJ", &my4muVtxCL1234YJ);
	X_One_Tree_->Branch("myX1Px1234YJ", &myX1Px1234YJ);
	X_One_Tree_->Branch("myX1Py1234YJ", &myX1Py1234YJ);
	X_One_Tree_->Branch("myX1Pz1234YJ", &myX1Pz1234YJ);
	X_One_Tree_->Branch("myX1M1234YJ", &myX1M1234YJ);
	X_One_Tree_->Branch("myX2Px1234YJ", &myX2Px1234YJ);
	X_One_Tree_->Branch("myX2Py1234YJ", &myX2Py1234YJ);
	X_One_Tree_->Branch("myX2Pz1234YJ", &myX2Pz1234YJ);
	X_One_Tree_->Branch("myX2M1234YJ", &myX2M1234YJ);
	X_One_Tree_->Branch("my4muVtxCL1324YJ", &my4muVtxCL1324YJ);
	X_One_Tree_->Branch("myX3Px1324YJ", &myX3Px1324YJ);
	X_One_Tree_->Branch("myX3Py1324YJ", &myX3Py1324YJ);
	X_One_Tree_->Branch("myX3Pz1324YJ", &myX3Pz1324YJ);
	X_One_Tree_->Branch("myX3M1324YJ", &myX3M1324YJ);
	X_One_Tree_->Branch("myX4Px1324YJ", &myX4Px1324YJ);
	X_One_Tree_->Branch("myX4Py1324YJ", &myX4Py1324YJ);
	X_One_Tree_->Branch("myX4Pz1324YJ", &myX4Pz1324YJ);
	X_One_Tree_->Branch("myX4M1324YJ", &myX4M1324YJ);
	X_One_Tree_->Branch("my4muVtxCL1423YJ", &my4muVtxCL1423YJ);
	X_One_Tree_->Branch("myX5Px1423YJ", &myX5Px1423YJ);
	X_One_Tree_->Branch("myX5Py1423YJ", &myX5Py1423YJ);
	X_One_Tree_->Branch("myX5Pz1423YJ", &myX5Pz1423YJ);
	X_One_Tree_->Branch("myX5M1423YJ", &myX5M1423YJ);
	X_One_Tree_->Branch("myX6Px1423YJ", &myX6Px1423YJ);
	X_One_Tree_->Branch("myX6Py1423YJ", &myX6Py1423YJ);
	X_One_Tree_->Branch("myX6Pz1423YJ", &myX6Pz1423YJ);
	X_One_Tree_->Branch("myX6M1423YJ", &myX6M1423YJ);
	//Ypsi2s
	X_One_Tree_->Branch("my4muVtxCL1234Ypsi2s", &my4muVtxCL1234Ypsi2s);
	X_One_Tree_->Branch("myX1Px1234Ypsi2s", &myX1Px1234Ypsi2s);
	X_One_Tree_->Branch("myX1Py1234Ypsi2s", &myX1Py1234Ypsi2s);
	X_One_Tree_->Branch("myX1Pz1234Ypsi2s", &myX1Pz1234Ypsi2s);
	X_One_Tree_->Branch("myX1M1234Ypsi2s", &myX1M1234Ypsi2s);
	X_One_Tree_->Branch("myX2Px1234Ypsi2s", &myX2Px1234Ypsi2s);
	X_One_Tree_->Branch("myX2Py1234Ypsi2s", &myX2Py1234Ypsi2s);
	X_One_Tree_->Branch("myX2Pz1234Ypsi2s", &myX2Pz1234Ypsi2s);
	X_One_Tree_->Branch("myX2M1234Ypsi2s", &myX2M1234Ypsi2s);
	X_One_Tree_->Branch("my4muVtxCL1324Ypsi2s", &my4muVtxCL1324Ypsi2s);
	X_One_Tree_->Branch("myX3Px1324Ypsi2s", &myX3Px1324Ypsi2s);
	X_One_Tree_->Branch("myX3Py1324Ypsi2s", &myX3Py1324Ypsi2s);
	X_One_Tree_->Branch("myX3Pz1324Ypsi2s", &myX3Pz1324Ypsi2s);
	X_One_Tree_->Branch("myX3M1324Ypsi2s", &myX3M1324Ypsi2s);
	X_One_Tree_->Branch("myX4Px1324Ypsi2s", &myX4Px1324Ypsi2s);
	X_One_Tree_->Branch("myX4Py1324Ypsi2s", &myX4Py1324Ypsi2s);
	X_One_Tree_->Branch("myX4Pz1324Ypsi2s", &myX4Pz1324Ypsi2s);
	X_One_Tree_->Branch("myX4M1324Ypsi2s", &myX4M1324Ypsi2s);
	X_One_Tree_->Branch("my4muVtxCL1423Ypsi2s", &my4muVtxCL1423Ypsi2s);
	X_One_Tree_->Branch("myX5Px1423Ypsi2s", &myX5Px1423Ypsi2s);
	X_One_Tree_->Branch("myX5Py1423Ypsi2s", &myX5Py1423Ypsi2s);
	X_One_Tree_->Branch("myX5Pz1423Ypsi2s", &myX5Pz1423Ypsi2s);
	X_One_Tree_->Branch("myX5M1423Ypsi2s", &myX5M1423Ypsi2s);
	X_One_Tree_->Branch("myX6Px1423Ypsi2s", &myX6Px1423Ypsi2s);
	X_One_Tree_->Branch("myX6Py1423Ypsi2s", &myX6Py1423Ypsi2s);
	X_One_Tree_->Branch("myX6Pz1423Ypsi2s", &myX6Pz1423Ypsi2s);
	X_One_Tree_->Branch("myX6M1423Ypsi2s", &myX6M1423Ypsi2s);
	//Y12mumu
	X_One_Tree_->Branch("my4muVtxCL1234Y12mumu", &my4muVtxCL1234Y12mumu);
	X_One_Tree_->Branch("myX1Px1234Y12mumu", &myX1Px1234Y12mumu);
	X_One_Tree_->Branch("myX1Py1234Y12mumu", &myX1Py1234Y12mumu);
	X_One_Tree_->Branch("myX1Pz1234Y12mumu", &myX1Pz1234Y12mumu);
	X_One_Tree_->Branch("myX1M1234Y12mumu", &myX1M1234Y12mumu);
	X_One_Tree_->Branch("myX2Px1234Y12mumu", &myX2Px1234Y12mumu);
	X_One_Tree_->Branch("myX2Py1234Y12mumu", &myX2Py1234Y12mumu);
	X_One_Tree_->Branch("myX2Pz1234Y12mumu", &myX2Pz1234Y12mumu);
	X_One_Tree_->Branch("myX2M1234Y12mumu", &myX2M1234Y12mumu);
	X_One_Tree_->Branch("my4muVtxCL1324Y13mumu", &my4muVtxCL1324Y13mumu);
	X_One_Tree_->Branch("myX3Px1324Y13mumu", &myX3Px1324Y13mumu);
	X_One_Tree_->Branch("myX3Py1324Y13mumu", &myX3Py1324Y13mumu);
	X_One_Tree_->Branch("myX3Pz1324Y13mumu", &myX3Pz1324Y13mumu);
	X_One_Tree_->Branch("myX3M1324Y13mumu", &myX3M1324Y13mumu);
	X_One_Tree_->Branch("myX4Px1324Y13mumu", &myX4Px1324Y13mumu);
	X_One_Tree_->Branch("myX4Py1324Y13mumu", &myX4Py1324Y13mumu);
	X_One_Tree_->Branch("myX4Pz1324Y13mumu", &myX4Pz1324Y13mumu);
	X_One_Tree_->Branch("myX4M1324Y13mumu", &myX4M1324Y13mumu);
	X_One_Tree_->Branch("my4muVtxCL1423Y14mumu", &my4muVtxCL1423Y14mumu);
	X_One_Tree_->Branch("myX5Px1423Y14mumu", &myX5Px1423Y14mumu);
	X_One_Tree_->Branch("myX5Py1423Y14mumu", &myX5Py1423Y14mumu);
	X_One_Tree_->Branch("myX5Pz1423Y14mumu", &myX5Pz1423Y14mumu);
	X_One_Tree_->Branch("myX5M1423Y14mumu", &myX5M1423Y14mumu);
	X_One_Tree_->Branch("myX6Px1423Y14mumu", &myX6Px1423Y14mumu);
	X_One_Tree_->Branch("myX6Py1423Y14mumu", &myX6Py1423Y14mumu);
	X_One_Tree_->Branch("myX6Pz1423Y14mumu", &myX6Pz1423Y14mumu);
	X_One_Tree_->Branch("myX6M1423Y14mumu", &myX6M1423Y14mumu);
	//Y34mumu
	X_One_Tree_->Branch("my4muVtxCL1234Y34mumu", &my4muVtxCL1234Y34mumu);
	X_One_Tree_->Branch("myX1Px1234Y34mumu", &myX1Px1234Y34mumu);
	X_One_Tree_->Branch("myX1Py1234Y34mumu", &myX1Py1234Y34mumu);
	X_One_Tree_->Branch("myX1Pz1234Y34mumu", &myX1Pz1234Y34mumu);
	X_One_Tree_->Branch("myX1M1234Y34mumu", &myX1M1234Y34mumu);
	X_One_Tree_->Branch("myX2Px1234Y34mumu", &myX2Px1234Y34mumu);
	X_One_Tree_->Branch("myX2Py1234Y34mumu", &myX2Py1234Y34mumu);
	X_One_Tree_->Branch("myX2Pz1234Y34mumu", &myX2Pz1234Y34mumu);
	X_One_Tree_->Branch("myX2M1234Y34mumu", &myX2M1234Y34mumu);
	X_One_Tree_->Branch("my4muVtxCL1324Y24mumu", &my4muVtxCL1324Y24mumu);
	X_One_Tree_->Branch("myX3Px1324Y24mumu", &myX3Px1324Y24mumu);
	X_One_Tree_->Branch("myX3Py1324Y24mumu", &myX3Py1324Y24mumu);
	X_One_Tree_->Branch("myX3Pz1324Y24mumu", &myX3Pz1324Y24mumu);
	X_One_Tree_->Branch("myX3M1324Y24mumu", &myX3M1324Y24mumu);
	X_One_Tree_->Branch("myX4Px1324Y24mumu", &myX4Px1324Y24mumu);
	X_One_Tree_->Branch("myX4Py1324Y24mumu", &myX4Py1324Y24mumu);
	X_One_Tree_->Branch("myX4Pz1324Y24mumu", &myX4Pz1324Y24mumu);
	X_One_Tree_->Branch("myX4M1324Y24mumu", &myX4M1324Y24mumu);
	X_One_Tree_->Branch("my4muVtxCL1423Y23mumu", &my4muVtxCL1423Y23mumu);
	X_One_Tree_->Branch("myX5Px1423Y23mumu", &myX5Px1423Y23mumu);
	X_One_Tree_->Branch("myX5Py1423Y23mumu", &myX5Py1423Y23mumu);
	X_One_Tree_->Branch("myX5Pz1423Y23mumu", &myX5Pz1423Y23mumu);
	X_One_Tree_->Branch("myX5M1423Y23mumu", &myX5M1423Y23mumu);
	X_One_Tree_->Branch("myX6Px1423Y23mumu", &myX6Px1423Y23mumu);
	X_One_Tree_->Branch("myX6Py1423Y23mumu", &myX6Py1423Y23mumu);
	X_One_Tree_->Branch("myX6Pz1423Y23mumu", &myX6Pz1423Y23mumu);
	X_One_Tree_->Branch("myX6M1423Y23mumu", &myX6M1423Y23mumu);
	//J12mumu
	X_One_Tree_->Branch("my4muVtxCL1234J12mumu", &my4muVtxCL1234J12mumu);
	X_One_Tree_->Branch("myX1Px1234J12mumu", &myX1Px1234J12mumu);
	X_One_Tree_->Branch("myX1Py1234J12mumu", &myX1Py1234J12mumu);
	X_One_Tree_->Branch("myX1Pz1234J12mumu", &myX1Pz1234J12mumu);
	X_One_Tree_->Branch("myX1M1234J12mumu", &myX1M1234J12mumu);
	X_One_Tree_->Branch("myX2Px1234J12mumu", &myX2Px1234J12mumu);
	X_One_Tree_->Branch("myX2Py1234J12mumu", &myX2Py1234J12mumu);
	X_One_Tree_->Branch("myX2Pz1234J12mumu", &myX2Pz1234J12mumu);
	X_One_Tree_->Branch("myX2M1234J12mumu", &myX2M1234J12mumu);
	X_One_Tree_->Branch("my4muVtxCL1324J13mumu", &my4muVtxCL1324J13mumu);
	X_One_Tree_->Branch("myX3Px1324J13mumu", &myX3Px1324J13mumu);
	X_One_Tree_->Branch("myX3Py1324J13mumu", &myX3Py1324J13mumu);
	X_One_Tree_->Branch("myX3Pz1324J13mumu", &myX3Pz1324J13mumu);
	X_One_Tree_->Branch("myX3M1324J13mumu", &myX3M1324J13mumu);
	X_One_Tree_->Branch("myX4Px1324J13mumu", &myX4Px1324J13mumu);
	X_One_Tree_->Branch("myX4Py1324J13mumu", &myX4Py1324J13mumu);
	X_One_Tree_->Branch("myX4Pz1324J13mumu", &myX4Pz1324J13mumu);
	X_One_Tree_->Branch("myX4M1324J13mumu", &myX4M1324J13mumu);
	X_One_Tree_->Branch("my4muVtxCL1423J14mumu", &my4muVtxCL1423J14mumu);
	X_One_Tree_->Branch("myX5Px1423J14mumu", &myX5Px1423J14mumu);
	X_One_Tree_->Branch("myX5Py1423J14mumu", &myX5Py1423J14mumu);
	X_One_Tree_->Branch("myX5Pz1423J14mumu", &myX5Pz1423J14mumu);
	X_One_Tree_->Branch("myX5M1423J14mumu", &myX5M1423J14mumu);
	X_One_Tree_->Branch("myX6Px1423J14mumu", &myX6Px1423J14mumu);
	X_One_Tree_->Branch("myX6Py1423J14mumu", &myX6Py1423J14mumu);
	X_One_Tree_->Branch("myX6Pz1423J14mumu", &myX6Pz1423J14mumu);
	X_One_Tree_->Branch("myX6M1423J14mumu", &myX6M1423J14mumu);
	//J34mumu
	X_One_Tree_->Branch("my4muVtxCL1234J34mumu", &my4muVtxCL1234J34mumu);
	X_One_Tree_->Branch("myX1Px1234J34mumu", &myX1Px1234J34mumu);
	X_One_Tree_->Branch("myX1Py1234J34mumu", &myX1Py1234J34mumu);
	X_One_Tree_->Branch("myX1Pz1234J34mumu", &myX1Pz1234J34mumu);
	X_One_Tree_->Branch("myX1M1234J34mumu", &myX1M1234J34mumu);
	X_One_Tree_->Branch("myX2Px1234J34mumu", &myX2Px1234J34mumu);
	X_One_Tree_->Branch("myX2Py1234J34mumu", &myX2Py1234J34mumu);
	X_One_Tree_->Branch("myX2Pz1234J34mumu", &myX2Pz1234J34mumu);
	X_One_Tree_->Branch("myX2M1234J34mumu", &myX2M1234J34mumu);
	X_One_Tree_->Branch("my4muVtxCL1324J24mumu", &my4muVtxCL1324J24mumu);
	X_One_Tree_->Branch("myX3Px1324J24mumu", &myX3Px1324J24mumu);
	X_One_Tree_->Branch("myX3Py1324J24mumu", &myX3Py1324J24mumu);
	X_One_Tree_->Branch("myX3Pz1324J24mumu", &myX3Pz1324J24mumu);
	X_One_Tree_->Branch("myX3M1324J24mumu", &myX3M1324J24mumu);
	X_One_Tree_->Branch("myX4Px1324J24mumu", &myX4Px1324J24mumu);
	X_One_Tree_->Branch("myX4Py1324J24mumu", &myX4Py1324J24mumu);
	X_One_Tree_->Branch("myX4Pz1324J24mumu", &myX4Pz1324J24mumu);
	X_One_Tree_->Branch("myX4M1324J24mumu", &myX4M1324J24mumu);
	X_One_Tree_->Branch("my4muVtxCL1423J23mumu", &my4muVtxCL1423J23mumu);
	X_One_Tree_->Branch("myX5Px1423J23mumu", &myX5Px1423J23mumu);
	X_One_Tree_->Branch("myX5Py1423J23mumu", &myX5Py1423J23mumu);
	X_One_Tree_->Branch("myX5Pz1423J23mumu", &myX5Pz1423J23mumu);
	X_One_Tree_->Branch("myX5M1423J23mumu", &myX5M1423J23mumu);
	X_One_Tree_->Branch("myX6Px1423J23mumu", &myX6Px1423J23mumu);
	X_One_Tree_->Branch("myX6Py1423J23mumu", &myX6Py1423J23mumu);
	X_One_Tree_->Branch("myX6Pz1423J23mumu", &myX6Pz1423J23mumu);
	X_One_Tree_->Branch("myX6M1423J23mumu", &myX6M1423J23mumu);
	//Jingqing Zhang added end



	//if(doMC)
//	{
		X_One_Tree_->Branch("Offical_Pythia_J_MC_xPdgId",&Offical_Pythia_J_MC_xPdgId);
		X_One_Tree_->Branch("Offical_Pythia_J_MC_xPx",&Offical_Pythia_J_MC_xPx);
		X_One_Tree_->Branch("Offical_Pythia_J_MC_xPy",&Offical_Pythia_J_MC_xPy);
		X_One_Tree_->Branch("Offical_Pythia_J_MC_xPz",&Offical_Pythia_J_MC_xPz);
		X_One_Tree_->Branch("Offical_Pythia_J_MC_xM",&Offical_Pythia_J_MC_xM);
		X_One_Tree_->Branch("Offical_Pythia_J_MC_xChg",&Offical_Pythia_J_MC_xChg);
		X_One_Tree_->Branch("Offical_Pythia_J_MC_xPhi",&Offical_Pythia_J_MC_xPhi);
		X_One_Tree_->Branch("Offical_Pythia_Muon_PdgId",&Offical_Pythia_Muon_PdgId);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Pt",&Offical_Pythia_Muon_Pt);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Eta",&Offical_Pythia_Muon_Eta);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Px",&Offical_Pythia_Muon_Px);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Py",&Offical_Pythia_Muon_Py);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Pz",&Offical_Pythia_Muon_Pz);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Mass",&Offical_Pythia_Muon_Mass);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Charge",&Offical_Pythia_Muon_Charge);
		X_One_Tree_->Branch("Offical_Pythia_Muon_Phi",&Offical_Pythia_Muon_Phi);
		X_One_Tree_->Branch("nxJHUMC",&nxJHUMC);
		X_One_Tree_->Branch("JHUMC_xPdgId",&JHUMC_xPdgId);
		X_One_Tree_->Branch("JHUMCDau1PdgId",&JHUMCDau1PdgId);
		X_One_Tree_->Branch("JHUMCDau2PdgId",&JHUMCDau2PdgId);
		X_One_Tree_->Branch("JHUMC_xPx",&JHUMC_xPx);
		X_One_Tree_->Branch("JHUMC_xPy",&JHUMC_xPy);
		X_One_Tree_->Branch("JHUMC_xPz",&JHUMC_xPz);
		X_One_Tree_->Branch("JHUMC_xM",&JHUMC_xM);
		X_One_Tree_->Branch("JHUMC_xChg",&JHUMC_xChg);
		X_One_Tree_->Branch("JHUMC_Dau1muPx",&JHUMC_Dau1muPx);
		X_One_Tree_->Branch("JHUMC_Dau1muPy",&JHUMC_Dau1muPy);
		X_One_Tree_->Branch("JHUMC_Dau1muPz",&JHUMC_Dau1muPz);
		X_One_Tree_->Branch("JHUMC_Dau1muM",&JHUMC_Dau1muM);
		X_One_Tree_->Branch("JHUMC_Dau1muChg",&JHUMC_Dau1muChg);
		X_One_Tree_->Branch("JHUMC_Dau1muPdgId",&JHUMC_Dau1muPdgId);
		X_One_Tree_->Branch("JHUMC_Dau2muPx",&JHUMC_Dau2muPx);
		X_One_Tree_->Branch("JHUMC_Dau2muPy",&JHUMC_Dau2muPy);
		X_One_Tree_->Branch("JHUMC_Dau2muPz",&JHUMC_Dau2muPz);
		X_One_Tree_->Branch("JHUMC_Dau2muM",&JHUMC_Dau2muM);
		X_One_Tree_->Branch("JHUMC_Dau2muChg",&JHUMC_Dau2muChg);
		X_One_Tree_->Branch("JHUMC_Dau2muPdgId",&JHUMC_Dau2muPdgId); 
//	}


}                               // begin Job

// ------------ method called once each job just after ending the event loop  ------------
void MultiLepPAT::endJob() {
	X_One_Tree_->GetDirectory()->cd();
	X_One_Tree_->Write();
}                               // endjob


//define this as a plug-in
DEFINE_FWK_MODULE(MultiLepPAT);
