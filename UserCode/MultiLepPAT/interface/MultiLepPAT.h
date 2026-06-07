// -*- C++ -*-
//
// Package:    MultiLepPAT
// Class:      MultiLepPAT
// 
/**\class MultiLepPAT MultiLepPAT.cc myAnalyzers/MultiLepPAT/src/MultiLepPAT.cc

 Description: <one line class summary>
Make rootTuple for JPsiKKK reconstruction

 Implementation:
     <Notes on implementation>
*/
//
// Original Author:  
//
//

#ifndef _MultiLepPAT_h
#define _MultiLepPAT_h

// system include files
#include <memory>
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"

// user include files
#include "../interface/VertexReProducer.h"

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Math/interface/Error.h"
#include "DataFormats/Math/interface/LorentzVector.h"
#include "DataFormats/Math/interface/Point3D.h"
#include "DataFormats/Math/interface/Vector3D.h"


#include "SimDataFormats/GeneratorProducts/interface/HepMCProduct.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "RecoVertex/KinematicFit/interface/KinematicParticleVertexFitter.h"
#include "RecoVertex/KinematicFit/interface/KinematicParticleFitter.h"
#include "RecoVertex/KinematicFit/interface/MassKinematicConstraint.h"
#include "RecoVertex/KinematicFitPrimitives/interface/KinematicParticle.h"
#include "RecoVertex/KinematicFitPrimitives/interface/RefCountedKinematicParticle.h"
#include "RecoVertex/KinematicFitPrimitives/interface/TransientTrackKinematicParticle.h"
#include "RecoVertex/KinematicFitPrimitives/interface/KinematicParticleFactoryFromTransientTrack.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackFromFTSFactory.h"

#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/Candidate/interface/Candidate.h"
#include "DataFormats/Candidate/interface/CompositeCandidate.h"
#include "DataFormats/Candidate/interface/VertexCompositeCandidate.h"
#include "DataFormats/V0Candidate/interface/V0Candidate.h"
#include "DataFormats/RecoCandidate/interface/RecoChargedCandidate.h"
//#include "RecoVertex/V0Producer/interface/V0Producer.h"
#include "RecoVertex/VertexTools/interface/VertexDistanceXY.h"

#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"

#include "CondFormats/L1TObjects/interface/L1GtTriggerMenu.h"
#include "CondFormats/DataRecord/interface/L1GtTriggerMenuRcd.h"
#include "DataFormats/L1GlobalTrigger/interface/L1GlobalTriggerReadoutSetupFwd.h"
#include "DataFormats/L1GlobalTrigger/interface/L1GlobalTriggerObjectMapRecord.h"
#include "DataFormats/L1GlobalTrigger/interface/L1GlobalTriggerReadoutSetup.h"
#include "DataFormats/L1GlobalTrigger/interface/L1GlobalTriggerReadoutRecord.h"

#include "DataFormats/MuonReco/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonFwd.h"

#include "HLTrigger/HLTcore/interface/HLTConfigProvider.h"

#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/TrackReco/interface/DeDxData.h"

#include "DataFormats/Luminosity/interface/LumiSummary.h"
#include "DataFormats/Luminosity/interface/LumiDetails.h"
#include "PhysicsTools/RecoUtils/interface/CheckHitPattern.h"

#include "TFile.h"
#include "TTree.h"
#include "TVector3.h"

#include <vector>
#include <utility>

#include "CLHEP/Matrix/Vector.h"
#include "CLHEP/Matrix/Matrix.h"
#include "CLHEP/Matrix/SymMatrix.h"

#include "DataFormats/MuonReco/interface/MuonSelectors.h"

//
// class decleration
//

using std::vector;
using namespace edm;
using namespace reco;
using namespace std;

class MultiLepPAT : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit MultiLepPAT(const ParameterSet&);
  ~MultiLepPAT();

  
private:
  virtual void beginJob() ;
  virtual void beginRun(Run const & iRun, EventSetup const& iSetup);
  virtual void analyze(const Event&, const EventSetup&);
  virtual void endJob() ;

 
//add token here
  edm::EDGetTokenT<L1GlobalTriggerReadoutRecord> gtRecordToken_;
  edm::EDGetTokenT<BeamSpot> gtbeamspotToken_;
  edm::EDGetTokenT<VertexCollection> gtprimaryVtxToken_;
  //edm::EDGetTokenT<vector <pat::Muon> > gtpatmuonToken_;
  edm::EDGetTokenT<edm::View<pat::Muon> > gtpatmuonToken_;
  edm::EDGetTokenT<edm::TriggerResults> gttriggerToken_;


  edm::EDGetTokenT<reco::GenParticleCollection> genParticlesToken_;

  // ----------member data ---------------------------



 virtual int GetHitsBefore(const EventSetup& setup, const vector<reco::Track>& trks, RefCountedKinematicTree& fitTr)
        {
/*
        static CheckHitPattern checkHitPattern;
	VertexState Vrtx;
        Vrtx=fitTr->currentDecayVertex()->vertexState();
	int totalhit=0;
	for(unsigned int i=0; i<trks.size(); i++)
	{
	CheckHitPattern::Result hitMu1info = checkHitPattern.analyze(setup,trks[i],Vrtx, true);
	totalhit = totalhit+(int)hitMu1info.hitsInFrontOfVert;
	}

	return totalhit; 
*/
        return -1;
        }

virtual int GetMissesAfter(const EventSetup& setup, const vector<reco::Track>& trks, RefCountedKinematicTree& VrtxTree)
        {
/*
        static CheckHitPattern checkHitPattern;
	VertexState Vrtx;
        Vrtx=VrtxTree->currentDecayVertex()->vertexState();
        int totalmiss=0;
	for(unsigned int j=0; j<trks.size(); j++){
        CheckHitPattern::Result hitMu1info = checkHitPattern.analyze(setup,trks[j],Vrtx, true);
	totalmiss = totalmiss+(int)hitMu1info.missHitsAfterVert;
	}
*/
//        return totalmiss;
        return -1;
        }

  //get ctau from primary vertex
  /*
virtual double GetcTau(RefCountedKinematicVertex& decayVrtx, RefCountedKinematicParticle& kinePart, Vertex& primVrtx, BeamSpot& bs)
	{	TVector3 vtx;
		TVector3 pvtx;
                vtx.SetXYZ((*decayVrtx).position().x(), (*decayVrtx).position().y(), 0);
                pvtx.SetXYZ(bs.x0(), bs.y0(), 0);
                VertexDistanceXY vdistXY;
		TVector3 pperp(kinePart->currentState().globalMomentum().x(),
                           kinePart->currentState().globalMomentum().y(), 0);

                TVector3 vdiff = vtx - pvtx;
         	double cosAlpha = vdiff.Dot(pperp) / (vdiff.Perp() * pperp.Perp());
         	Measurement1D distXY = vdistXY.distance(Vertex(*decayVrtx), Vertex(primVrtx));
       double ctauPV = distXY.value() * cosAlpha * kinePart->currentState().mass() / pperp.Perp();
	return ctauPV;

	}

virtual double GetcTauErr(RefCountedKinematicVertex& decayVrtx, RefCountedKinematicParticle& kinePart, Vertex& primVrtx, BeamSpot& bs)
        {       
                TVector3 pperp(kinePart->currentState().globalMomentum().x(),
                           kinePart->currentState().globalMomentum().y(), 0);
		AlgebraicVector vpperp(3);
                            vpperp[0] = pperp.x();
                            vpperp[1] = pperp.y();
                            vpperp[2] = 0.;

		GlobalError v1e = (Vertex(*decayVrtx)).error();
        	GlobalError v2e = primVrtx.error();
        	AlgebraicSymMatrix vXYe = asHepMatrix(v1e.matrix()) + asHepMatrix(v2e.matrix());
       		double ctauErrPV = sqrt(vXYe.similarity(vpperp)) * kinePart->currentState().mass() / (pperp.Perp2());

        return ctauErrPV;

        }
  */
  //get ctau from beamspot
  virtual double GetcTau(RefCountedKinematicVertex& decayVrtx, RefCountedKinematicParticle& kinePart, Vertex& bs)
  {	TVector3 vtx;
    TVector3 pvtx;
    vtx.SetXYZ((*decayVrtx).position().x(), (*decayVrtx).position().y(), 0);
    pvtx.SetXYZ(bs.position().x(), bs.position().y(), 0);
    VertexDistanceXY vdistXY;
    TVector3 pperp(kinePart->currentState().globalMomentum().x(),
		   kinePart->currentState().globalMomentum().y(), 0);
    
    TVector3 vdiff = vtx - pvtx;
    double cosAlpha = vdiff.Dot(pperp) / (vdiff.Perp() * pperp.Perp());
    Measurement1D distXY = vdistXY.distance(Vertex(*decayVrtx), Vertex(bs));
    double ctauPV = distXY.value() * cosAlpha * kinePart->currentState().mass() / pperp.Perp();
    return ctauPV;    
  }
  
  virtual double GetcTauErr(RefCountedKinematicVertex& decayVrtx, RefCountedKinematicParticle& kinePart, Vertex& bs)
  {       
    TVector3 pperp(kinePart->currentState().globalMomentum().x(),
		   kinePart->currentState().globalMomentum().y(), 0);
    AlgebraicVector vpperp(3);
    vpperp[0] = pperp.x();
    vpperp[1] = pperp.y();
    vpperp[2] = 0.;
    
    GlobalError v1e = (Vertex(*decayVrtx)).error();
    GlobalError v2e = bs.error();
    AlgebraicSymMatrix vXYe = asHepMatrix(v1e.matrix()) + asHepMatrix(v2e.matrix());
    double ctauErrPV = sqrt(vXYe.similarity(vpperp)) * kinePart->currentState().mass() / (pperp.Perp2());
    
    return ctauErrPV;    
  }
  


  double deltaR(double eta1, double phi1, double eta2, double phi2) {
    double deta = eta1 - eta2;
    double dphi = phi1 - phi2;
    while (dphi >   M_PI) dphi -= 2*M_PI;
    while (dphi <= -M_PI) dphi += 2*M_PI;
    return sqrt(deta*deta + dphi*dphi);
  }
  


/*	
  const reco::DeDxDataValueMap * energyLoss;
  Int_t iexception_dedx;

  virtual double getSigmaOfLogdEdx(double logde);
  virtual float getEnergyLoss(const reco::TrackRef & track);
  virtual double nsigmaofdedx(const reco::TrackRef & track, double & theo, double & sigma);
  virtual double getLogdEdx(double bg);
  virtual double GetMass(const reco::TrackRef & track);
  */

  // ----------member data ---------------------------
  string proccessName_;
  HLTConfigProvider hltConfig_;

  InputTag hlTriggerResults_;
  InputTag inputGEN_;
  edm::ESGetToken<MagneticField, IdealMagneticFieldRecord>  magneticFieldToken_;
  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord>  theTTBuilderToken_;
  string vtxSample;
  bool doMC;
  int MCParticle;
  bool doJPsiMassCost;
  int MuPixHits_c;
  int MuSiHits_c;
  double MuNormChi_c;
  double MuD0_c;

  double JMaxM_c;
  double JMinM_c;
  int PiSiHits_c;
  double MuPt_c;
  double JPiPiDR_c;
  double XPiPiDR_c;
  bool UseXDr_c;	
  double JPiPiMax_c;
  double JPiPiMin_c;
	
  bool resolveAmbiguity_; 
  bool addXlessPrimaryVertex_;
  vector<string>      TriggersForJpsi_;
  vector<string>      FiltersForJpsi_;
  vector<string>      TriggersForUpsilon_;
  vector<string>      FiltersForUpsilon_;

  int JpsiMatchTrig[50], UpsilonMatchTrig[50];

  vector<string>      TriggersForMatching_;
  vector<string>      FiltersForMatching_;
  int  MatchingTriggerResult[50];
  bool Debug_;
  double Chi_Track_;

  TTree* X_One_Tree_;

  unsigned int        runNum, evtNum, lumiNum;
  unsigned int        nGoodPrimVtx;
  
  vector<unsigned int>* trigRes;
  vector<std::string>* trigNames;
  vector<unsigned int>* L1TT;
  vector<std::string>* MatchTriggerNames;

  float               priVtxX, priVtxY, priVtxZ, priVtxXE, priVtxYE, priVtxZE, priVtxChiNorm, priVtxChi, priVtxCL;
  vector<float>       *PriVtxXCorrX, *PriVtxXCorrY, *PriVtxXCorrZ;
  vector<double>      *PriVtxXCorrEX, *PriVtxXCorrEY, *PriVtxXCorrEZ;
  vector<float>	      *PriVtxXCorrC2, *PriVtxXCorrCL;

  unsigned int         nMu;
  vector<float>       *muPx, *muPy, *muPz, *muD0, *muD0E, *muDz, *muChi2, *muGlChi2,  *mufHits;   
  vector<bool>        *muFirstBarrel, *muFirstEndCap;
  vector<float>       *muDzVtx, *muDxyVtx;   
  vector<int>         *muNDF, *muGlNDF, *muPhits, *muShits, *muGlMuHits, *muType, *muQual;
  vector<int>         *muTrack;
  vector<float>       *muCharge;
  vector<float>       *muIsoratio;
  vector<int>         *muIsGoodLooseMuon, *muIsGoodLooseMuonNew, *muIsGoodSoftMuonNewIlse,*muIsGoodSoftMuonNewIlseMod, *muIsGoodTightMuon,*muIsJpsiTrigMatch, *muIsUpsTrigMatch, *munMatchedSeg;
  vector<int>         *muIsPatLooseMuon, *muIsPatTightMuon, *muIsPatSoftMuon, *muIsPatMediumMuon;

  //for Maksat trigger match
  vector<int> *muUpsVrtxMatch, *muL3TriggerMatch;

  //added by zhenhu for MuonID
  vector<float>       *muMVAMuonID, *musegmentCompatibility; 
  //for Stoyan slope pull
  vector<float>  *mupulldXdZ_pos_noArb, *mupulldYdZ_pos_noArb;
  //addition 3,4,5
  vector<float>  *mupulldXdZ_pos_ArbDef, *mupulldYdZ_pos_ArbDef;
  vector<float>  *mupulldXdZ_pos_ArbST, *mupulldYdZ_pos_ArbST;
  vector<float>  *mupulldXdZ_pos_noArb_any, *mupulldYdZ_pos_noArb_any;
 
  unsigned int        nMyFourMuon;
  vector<bool>        *MyFourMuonTrigMatch;
  vector<float>       *MyFourMuonMass, *MyFourMuonMassErr, *MyFourMuonVtxCL, *MyFourMuonVtxC2, *MyFourMuonPx, *MyFourMuonPy, *MyFourMuonPz,*MyFourMuonCTau,*MyFourMuonCTauErr;
  //////////New vars//////
  vector<float> *My1234Mass, *My1324Mass, *My1423Mass;
  vector<double> *My1234JpsiDisXY, *My1324JpsiDisXY, *My1423JpsiDisXY, *My1234JpsiDisZ, *My1324JpsiDisZ, *My1423JpsiDisZ;
  vector<int> *MyHitBeforeVrtx, *MyMissAfterVrtx,*MyJpsi1HitsBeforeMu12,*MyJpsi1MissAfterMu12,*MyJpsi2HitsBeforeMu34,*MyJpsi2MissAfterMu34,*MyJpsi3HitsBeforeMu13,*MyJpsi3MissAfterMu13,*MyJpsi4HitsBeforeMu24,*MyJpsi4MissAfterMu24,*MyJpsi5HitsBeforeMu14,*MyJpsi5MissAfterMu14,*MyJpsi6HitsBeforeMu23,*MyJpsi6MissAfterMu23, *MyFourMuonChg;
  vector<double> *MyJpsi1CTau_Mu12,*MyJpsi1CTauErr_Mu12,*MyJpsi1ChiProb_Mu12,*MyJpsi2CTau_Mu34,*MyJpsi2CTauErr_Mu34,*MyJpsi2ChiProb_Mu34,*MyJpsi3CTau_Mu13,*MyJpsi3CTauErr_Mu13,*MyJpsi3ChiProb_Mu13,*MyJpsi4CTau_Mu24,*MyJpsi4CTauErr_Mu24,*MyJpsi4ChiProb_Mu24,*MyJpsi5CTau_Mu14,*MyJpsi5CTauErr_Mu14,*MyJpsi5ChiProb_Mu14,*MyJpsi6CTau_Mu23,*MyJpsi6CTauErr_Mu23,*MyJpsi6ChiProb_Mu23;

  vector<float> *MyJpsi1Mass_Mu12, *MyJpsi2Mass_Mu34, *MyJpsi3Mass_Mu13, *MyJpsi4Mass_Mu24, *MyJpsi5Mass_Mu14, *MyJpsi6Mass_Mu23;
  vector<float> *MyJpsi1MassErr_Mu12, *MyJpsi2MassErr_Mu34, *MyJpsi3MassErr_Mu13, *MyJpsi4MassErr_Mu24, *MyJpsi5MassErr_Mu14, *MyJpsi6MassErr_Mu23;
  
  //added by yik, for a mupmum pair only
  unsigned int         nmumuonly;
  vector<float> *mumuonlyMass,*mumuonlyMassErr, *mumuonlyVtxCL, *mumuonlyPx, *mumuonlyPy, *mumuonlyPz,  *mumuonlymu1Idx, *mumuonlymu2Idx, 
    *mumuonlyctau, *mumuonlyctauerr;
  vector<int> *mumuonlymuoverlapped, *mumuonlyChg, *mumuonlynsharedSeg;
  //added by yik end
  
  
  float mybxlumicorr,myrawbxlumi;
  ////////////////////////  
  vector<int>         *MyFourMuonMu1Idx, *MyFourMuonMu2Idx, *MyFourMuonMu3Idx, *MyFourMuonMu4Idx;
  vector<float>       *MyFourMuonMu4Px, *MyFourMuonMu4Py, *MyFourMuonMu4Pz, *MyFourMuonMu4fChi2;
  vector<float>       *MyFourMuonMu3Px, *MyFourMuonMu3Py, *MyFourMuonMu3Pz, *MyFourMuonMu3fChi2;
  vector<float>       *MyFourMuonMu2Px, *MyFourMuonMu2Py, *MyFourMuonMu2Pz, *MyFourMuonMu2fChi2;
  vector<float>       *MyFourMuonMu1Px, *MyFourMuonMu1Py, *MyFourMuonMu1Pz, *MyFourMuonMu1fChi2;
  vector<int>         *MyFourMuonMu4fNDF,*MyFourMuonMu3fNDF,*MyFourMuonMu2fNDF, *MyFourMuonMu1fNDF;
  vector<float>       *MyFourMuonDecayVtxX, *MyFourMuonDecayVtxY, *MyFourMuonDecayVtxZ;
  vector<float>       *MyFourMuonDecayVtxXE, *MyFourMuonDecayVtxYE, *MyFourMuonDecayVtxZE;
  vector<float>       *MyFourMuoncosAlpha, *MyFourMuonFLSig,  *MyFourMuonrVtxMag2D, *MyFourMuonsigmaRvtxMag2D;
  vector<float>       *MyFourMuonTrkIsoOverFourMuSumpt, *MyFourMuonTrkIsoOverFourMuVectpt;
  vector<int>         *MyFourMuonOverlap12,*MyFourMuonOverlap13, *MyFourMuonOverlap14,*MyFourMuonOverlap23,*MyFourMuonOverlap24,*MyFourMuonOverlap34;
  vector<int>         *MyFourMuonSharedSeg12,*MyFourMuonSharedSeg13, *MyFourMuonSharedSeg14,*MyFourMuonSharedSeg23,*MyFourMuonSharedSeg24,*MyFourMuonSharedSeg34;

  //added by yik for new mass contraint  
  vector<float>  *mymass1234JJ, *mymass1234YY, *mymass1234psi2spsi2s, *mymass1234psi2sJ, *mymass1234YJ, *mymass1234Ypsi2s, *mymass1234Y12mumu, *mymass1234Y34mumu, *mymass1234J12mumu, *mymass1234J34mumu, *mymass1324JJ,  *mymass1324YY,  *mymass1324psi2spsi2s, *mymass1324psi2sJ, *mymass1324YJ, *mymass1324Ypsi2s, *mymass1324Y13mumu, *mymass1324Y24mumu, *mymass1324J13mumu, *mymass1324J24mumu, *mymass1423JJ,  *mymass1423YY,  *mymass1423psi2spsi2s, *mymass1423psi2sJ, *mymass1423YJ, *mymass1423Ypsi2s, *mymass1423Y14mumu, *mymass1423Y23mumu, *mymass1423J14mumu, *mymass1423J23mumu;  
  vector<float> *myX1JJChiProb, *myX2JJChiProb, *myX1YYChiProb, *myX2YYChiProb, *myX1psi2spsi2sChiProb, *myX2psi2spsi2sChiProb, *myX1psi2sJChiProb, *myX2psi2sJChiProb, *myX1YJChiProb, *myX2YJChiProb, *myX1Ypsi2sChiProb, *myX2Ypsi2sChiProb, *myX1Y12mumuChiProb, *myX2Y12mumuChiProb, *myX1Y34mumuChiProb, *myX2Y34mumuChiProb, *myX1J12mumuChiProb, *myX2J12mumuChiProb, *myX1J34mumuChiProb, *myX2J34mumuChiProb, *myX3JJChiProb, *myX4JJChiProb, *myX3YYChiProb, *myX4YYChiProb, *myX3psi2spsi2sChiProb, *myX4psi2spsi2sChiProb, *myX3psi2sJChiProb, *myX4psi2sJChiProb, *myX3YJChiProb, *myX4YJChiProb, *myX3Ypsi2sChiProb, *myX4Ypsi2sChiProb, *myX3Y13mumuChiProb, *myX4Y13mumuChiProb, *myX3Y24mumuChiProb, *myX4Y24mumuChiProb, *myX3J13mumuChiProb, *myX4J13mumuChiProb, *myX3J24mumuChiProb, *myX4J24mumuChiProb, *myX5JJChiProb, *myX6JJChiProb, *myX5YYChiProb, *myX6YYChiProb, *myX5psi2spsi2sChiProb, *myX6psi2spsi2sChiProb, *myX5psi2sJChiProb, *myX6psi2sJChiProb, *myX5YJChiProb, *myX6YJChiProb, *myX5Ypsi2sChiProb, *myX6Ypsi2sChiProb, *myX5Y14mumuChiProb, *myX6Y14mumuChiProb, *myX5Y23mumuChiProb, *myX6Y23mumuChiProb, *myX5J14mumuChiProb, *myX6J14mumuChiProb, *myX5J23mumuChiProb, *myX6J23mumuChiProb;
  //end /added by yik for new mass contraint
  
  //Offical_Pythia_J_MC
  vector<int>          *Offical_Pythia_J_MC_xPdgId;
  vector<float>        *Offical_Pythia_J_MC_xPx, *Offical_Pythia_J_MC_xPy,  *Offical_Pythia_J_MC_xPz;
  vector<float>        *Offical_Pythia_J_MC_xM,  *Offical_Pythia_J_MC_xChg, *Offical_Pythia_J_MC_xPhi;
  //Official_Pythia_J_MC_Muon
  vector<int>          *Offical_Pythia_Muon_PdgId;
  vector<float>        *Offical_Pythia_Muon_Pt,   *Offical_Pythia_Muon_Eta,    *Offical_Pythia_Muon_Px, *Offical_Pythia_Muon_Py, *Offical_Pythia_Muon_Pz;
  vector<float>        *Offical_Pythia_Muon_Mass, *Offical_Pythia_Muon_Charge, *Offical_Pythia_Muon_Phi;
  //Do_JHUMC
  unsigned int         nxJHUMC;
  vector<int>          *JHUMC_xPdgId, *JHUMCDau1PdgId, *JHUMCDau2PdgId;
  vector<float>        *JHUMC_xPx, *JHUMC_xPy, *JHUMC_xPz, *JHUMC_xM, *JHUMC_xChg;
  vector<float>        *JHUMC_Dau1muPx, *JHUMC_Dau1muPy, *JHUMC_Dau1muPz, *JHUMC_Dau1muM, *JHUMC_Dau1muChg, *JHUMC_Dau1muPdgId;
  vector<float>        *JHUMC_Dau2muPx, *JHUMC_Dau2muPy, *JHUMC_Dau2muPz, *JHUMC_Dau2muM, *JHUMC_Dau2muChg, *JHUMC_Dau2muPdgId;
  //Do_JHUMC end


  //Jingqing Zhang added
  //JJ
  std::vector<float> *my4muVtxCL1234JJ,*myX1Px1234JJ,*myX1Py1234JJ,*myX1Pz1234JJ,*myX1M1234JJ,*myX2Px1234JJ,*myX2Py1234JJ,*myX2Pz1234JJ,*myX2M1234JJ,*my4muVtxCL1324JJ,*myX3Px1324JJ,*myX3Py1324JJ,*myX3Pz1324JJ,*myX3M1324JJ,*myX4Px1324JJ,*myX4Py1324JJ,*myX4Pz1324JJ,*myX4M1324JJ,*my4muVtxCL1423JJ,*myX5Px1423JJ,*myX5Py1423JJ,*myX5Pz1423JJ,*myX5M1423JJ,*myX6Px1423JJ,*myX6Py1423JJ,*myX6Pz1423JJ,*myX6M1423JJ;
  //YY
  std::vector<float> *my4muVtxCL1234YY,*myX1Px1234YY,*myX1Py1234YY,*myX1Pz1234YY,*myX1M1234YY,*myX2Px1234YY,*myX2Py1234YY,*myX2Pz1234YY,*myX2M1234YY,*my4muVtxCL1324YY,*myX3Px1324YY,*myX3Py1324YY,*myX3Pz1324YY,*myX3M1324YY,*myX4Px1324YY,*myX4Py1324YY,*myX4Pz1324YY,*myX4M1324YY,*my4muVtxCL1423YY,*myX5Px1423YY,*myX5Py1423YY,*myX5Pz1423YY,*myX5M1423YY,*myX6Px1423YY,*myX6Py1423YY,*myX6Pz1423YY,*myX6M1423YY;
  //psi2spsi2s
  std::vector<float> *my4muVtxCL1234psi2spsi2s,*myX1Px1234psi2spsi2s,*myX1Py1234psi2spsi2s,*myX1Pz1234psi2spsi2s,*myX1M1234psi2spsi2s,*myX2Px1234psi2spsi2s,*myX2Py1234psi2spsi2s,*myX2Pz1234psi2spsi2s,*myX2M1234psi2spsi2s,*my4muVtxCL1324psi2spsi2s,*myX3Px1324psi2spsi2s,*myX3Py1324psi2spsi2s,*myX3Pz1324psi2spsi2s,*myX3M1324psi2spsi2s,*myX4Px1324psi2spsi2s,*myX4Py1324psi2spsi2s,*myX4Pz1324psi2spsi2s,*myX4M1324psi2spsi2s,*my4muVtxCL1423psi2spsi2s,*myX5Px1423psi2spsi2s,*myX5Py1423psi2spsi2s,*myX5Pz1423psi2spsi2s,*myX5M1423psi2spsi2s,*myX6Px1423psi2spsi2s,*myX6Py1423psi2spsi2s,*myX6Pz1423psi2spsi2s,*myX6M1423psi2spsi2s;
  //psi2sJ
  std::vector<float> *my4muVtxCL1234psi2sJ,*myX1Px1234psi2sJ,*myX1Py1234psi2sJ,*myX1Pz1234psi2sJ,*myX1M1234psi2sJ,*myX2Px1234psi2sJ,*myX2Py1234psi2sJ,*myX2Pz1234psi2sJ,*myX2M1234psi2sJ,*my4muVtxCL1324psi2sJ,*myX3Px1324psi2sJ,*myX3Py1324psi2sJ,*myX3Pz1324psi2sJ,*myX3M1324psi2sJ,*myX4Px1324psi2sJ,*myX4Py1324psi2sJ,*myX4Pz1324psi2sJ,*myX4M1324psi2sJ,*my4muVtxCL1423psi2sJ,*myX5Px1423psi2sJ,*myX5Py1423psi2sJ,*myX5Pz1423psi2sJ,*myX5M1423psi2sJ,*myX6Px1423psi2sJ,*myX6Py1423psi2sJ,*myX6Pz1423psi2sJ,*myX6M1423psi2sJ;
  //YJ
  std::vector<float> *my4muVtxCL1234YJ,*myX1Px1234YJ,*myX1Py1234YJ,*myX1Pz1234YJ,*myX1M1234YJ,*myX2Px1234YJ,*myX2Py1234YJ,*myX2Pz1234YJ,*myX2M1234YJ,*my4muVtxCL1324YJ,*myX3Px1324YJ,*myX3Py1324YJ,*myX3Pz1324YJ,*myX3M1324YJ,*myX4Px1324YJ,*myX4Py1324YJ,*myX4Pz1324YJ,*myX4M1324YJ,*my4muVtxCL1423YJ,*myX5Px1423YJ,*myX5Py1423YJ,*myX5Pz1423YJ,*myX5M1423YJ,*myX6Px1423YJ,*myX6Py1423YJ,*myX6Pz1423YJ,*myX6M1423YJ;
  //Ypsi2s
  std::vector<float> *my4muVtxCL1234Ypsi2s,*myX1Px1234Ypsi2s,*myX1Py1234Ypsi2s,*myX1Pz1234Ypsi2s,*myX1M1234Ypsi2s,*myX2Px1234Ypsi2s,*myX2Py1234Ypsi2s,*myX2Pz1234Ypsi2s,*myX2M1234Ypsi2s,*my4muVtxCL1324Ypsi2s,*myX3Px1324Ypsi2s,*myX3Py1324Ypsi2s,*myX3Pz1324Ypsi2s,*myX3M1324Ypsi2s,*myX4Px1324Ypsi2s,*myX4Py1324Ypsi2s,*myX4Pz1324Ypsi2s,*myX4M1324Ypsi2s,*my4muVtxCL1423Ypsi2s,*myX5Px1423Ypsi2s,*myX5Py1423Ypsi2s,*myX5Pz1423Ypsi2s,*myX5M1423Ypsi2s,*myX6Px1423Ypsi2s,*myX6Py1423Ypsi2s,*myX6Pz1423Ypsi2s,*myX6M1423Ypsi2s;
  //Y12mumu
  std::vector<float> *my4muVtxCL1234Y12mumu,*myX1Px1234Y12mumu,*myX1Py1234Y12mumu,*myX1Pz1234Y12mumu,*myX1M1234Y12mumu,*myX2Px1234Y12mumu,*myX2Py1234Y12mumu,*myX2Pz1234Y12mumu,*myX2M1234Y12mumu,*my4muVtxCL1324Y13mumu,*myX3Px1324Y13mumu,*myX3Py1324Y13mumu,*myX3Pz1324Y13mumu,*myX3M1324Y13mumu,*myX4Px1324Y13mumu,*myX4Py1324Y13mumu,*myX4Pz1324Y13mumu,*myX4M1324Y13mumu,*my4muVtxCL1423Y14mumu,*myX5Px1423Y14mumu,*myX5Py1423Y14mumu,*myX5Pz1423Y14mumu,*myX5M1423Y14mumu,*myX6Px1423Y14mumu,*myX6Py1423Y14mumu,*myX6Pz1423Y14mumu,*myX6M1423Y14mumu;
  //Y34mumu
  std::vector<float> *my4muVtxCL1234Y34mumu,*myX1Px1234Y34mumu,*myX1Py1234Y34mumu,*myX1Pz1234Y34mumu,*myX1M1234Y34mumu,*myX2Px1234Y34mumu,*myX2Py1234Y34mumu,*myX2Pz1234Y34mumu,*myX2M1234Y34mumu,*my4muVtxCL1324Y24mumu,*myX3Px1324Y24mumu,*myX3Py1324Y24mumu,*myX3Pz1324Y24mumu,*myX3M1324Y24mumu,*myX4Px1324Y24mumu,*myX4Py1324Y24mumu,*myX4Pz1324Y24mumu,*myX4M1324Y24mumu,*my4muVtxCL1423Y23mumu,*myX5Px1423Y23mumu,*myX5Py1423Y23mumu,*myX5Pz1423Y23mumu,*myX5M1423Y23mumu,*myX6Px1423Y23mumu,*myX6Py1423Y23mumu,*myX6Pz1423Y23mumu,*myX6M1423Y23mumu;
  //J12mumu
  std::vector<float> *my4muVtxCL1234J12mumu,*myX1Px1234J12mumu,*myX1Py1234J12mumu,*myX1Pz1234J12mumu,*myX1M1234J12mumu,*myX2Px1234J12mumu,*myX2Py1234J12mumu,*myX2Pz1234J12mumu,*myX2M1234J12mumu,*my4muVtxCL1324J13mumu,*myX3Px1324J13mumu,*myX3Py1324J13mumu,*myX3Pz1324J13mumu,*myX3M1324J13mumu,*myX4Px1324J13mumu,*myX4Py1324J13mumu,*myX4Pz1324J13mumu,*myX4M1324J13mumu,*my4muVtxCL1423J14mumu,*myX5Px1423J14mumu,*myX5Py1423J14mumu,*myX5Pz1423J14mumu,*myX5M1423J14mumu,*myX6Px1423J14mumu,*myX6Py1423J14mumu,*myX6Pz1423J14mumu,*myX6M1423J14mumu;
  //J34mumu
  std::vector<float> *my4muVtxCL1234J34mumu,*myX1Px1234J34mumu,*myX1Py1234J34mumu,*myX1Pz1234J34mumu,*myX1M1234J34mumu,*myX2Px1234J34mumu,*myX2Py1234J34mumu,*myX2Pz1234J34mumu,*myX2M1234J34mumu,*my4muVtxCL1324J24mumu,*myX3Px1324J24mumu,*myX3Py1324J24mumu,*myX3Pz1324J24mumu,*myX3M1324J24mumu,*myX4Px1324J24mumu,*myX4Py1324J24mumu,*myX4Pz1324J24mumu,*myX4M1324J24mumu,*my4muVtxCL1423J23mumu,*myX5Px1423J23mumu,*myX5Py1423J23mumu,*myX5Pz1423J23mumu,*myX5M1423J23mumu,*myX6Px1423J23mumu,*myX6Py1423J23mumu,*myX6Pz1423J23mumu,*myX6M1423J23mumu;
  //Jingqing Zhang added end


  
};

#endif
