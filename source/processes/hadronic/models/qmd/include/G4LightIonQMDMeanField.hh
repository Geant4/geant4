//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
// -------------------------------------------------------------------
//      GEANT4 Class file
//
//
//      File name:    G4LightIonQMDMeanField.hh
//
//      Author: Koi, Tatsumi (tkoi@slac.stanford.edu)
//
//      Creation date: 29 March 2007
// -----------------------------------------------------------------------------
// 081120 Add Update

#ifndef G4LIGHTIONQMDMEANFIELD_HH
#define G4LIGHTIONQMDMEANFIELD_HH

#include "G4LightIonQMDNucleus.hh"
#include "G4QMDSystem.hh"

class G4LightIonQMDMeanField
{
  public:

    G4LightIonQMDMeanField();
    ~G4LightIonQMDMeanField() = default;

    void RefreshParameters();  // Initialize coefficients from current parameters.

    void SetSystem(G4QMDSystem* aSystem);
    void SetNucleus(G4LightIonQMDNucleus* aSystem);
    G4QMDSystem* GetSystem() { return system; }

    void Cal2BodyQuantities();
    void Cal2BodyQuantities(G4int);

    void CalGraduate();

    G4bool IsPauliBlocked(G4int);

    G4double GetTotalPotential();
    G4double GetPotential(G4int);

    G4double GetSelfPotential(G4int);  // RMF
    G4double GetScalarPotential(G4int);  // RMF
    G4LorentzVector GetVectorPotential(G4int);  // RMF
    G4double GetCoulombPotential(G4int);  // RMF
    G4double GetRhoMesonPotential(G4int);  // RMF

    void DoPropagation(G4double);

    std::vector<G4LightIonQMDNucleus*> DoClusterJudgment();

    G4double GetRR2(G4int i, G4int j) { return rr2[i][j]; }

    G4double GetRHA(G4int i, G4int j) { return rha[i][j]; }
    G4double GetRHE(G4int i, G4int j) { return rhe[i][j]; }
    G4ThreeVector GetFFr(G4int i) { return ffr[i]; }
    G4ThreeVector GetFFp(G4int i) { return ffp[i]; }

    std::vector<G4double> GetLocalDensity();
    std::vector<G4double> GetDepthOfPotential();

    void Update();
    G4double CalDensityProfile();  // added by A.H.
    G4double CalChargeDensityProfile();  // added by A.H.

    G4double GetTotalEnergy();
    G4double GetSingleEnergy(G4int);

  private:

    G4double calPauliBlockingFactor(G4int);

    G4QMDSystem* system;

    G4double ep_s, ep_v, ep_r, ep;  // RMF
    G4double rclds;

    G4double hbc, rho0;
    G4double epsx, epscl;

    G4double cpc;
    G4double cdp;

    // G4int icoul, irelcr;
    G4int irelcr;
    G4double gamm, c0, c3, cs, cl, wl;
    G4double g0, g0iso, gtau0, eta, kappas;  // Skyrme-QMD
    // G4double c0w, c3w, clw, c0sw;
    G4double c0w, clw, c0sw, c0w2;

    G4double c0g, c3g, csg, pag;
    G4double cg0, cgtau0, pag_tau;  // Skyrme-QMD

    // as a sensitive parameter
    // yoshi isoR ver 20230105
    // G4double cluster_radius;
    G4double cluster_radius_pn;
    G4double cluster_radius_pp;
    G4double cluster_radius_nn;

    G4double cpw, cph;

    // RMF model
    G4double cutoff_s, g_sigma, g_sigma2, g_sigma3, g_sigma_bar, m_sigma, cutoff_v, g_omega,
      g_omega_bar, m_omega, cutoff_r, g_rho, g_rho_bar, m_rho;

    G4bool RMF;

    // 2 Body Quantities
    std::vector<std::vector<G4double>> rr2;
    std::vector<std::vector<G4double>> pp2;
    std::vector<std::vector<G4double>> rbij;

    // Gauss
    std::vector<std::vector<G4double>> rha;
    std::vector<std::vector<G4double>> rha2;

    // Coulomb
    std::vector<std::vector<G4double>> rhe;
    std::vector<std::vector<G4double>> rhc;

    std::vector<G4ThreeVector> ffr;
    std::vector<G4ThreeVector> ffp;
    std::vector<G4double> rh3d;
    std::vector<G4double> rh3d_tau;  // Skyrme-QMD

    std::vector<G4double> sigma;  // RMF-QMD
    std::vector<G4double> scalar_potential;  // RMF-QMD
    std::vector<G4LorentzVector> vector_potential;  // RMF-QMD
    std::vector<G4double> coulomb_potential;  // RMF-QMD
};

#endif
