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
// 081120 Add Update by T. Koi
// 211215 Add Skyrme and RMF models by A.Haga.
// 240620 openmp parallelization (A. Haga)

// #include <omp.h>
#include "G4LightIonQMDMeanField.hh"

#include "G4Exp.hh"
#include "G4IonTable.hh"
#include "G4LightIonQMDParameters.hh"
#include "G4PhysicalConstants.hh"
#include "G4Pow.hh"
#include "Randomize.hh"

#include <CLHEP/Random/Stat.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

G4LightIonQMDMeanField::G4LightIonQMDMeanField()
  : rclds(4.0)  // distance for cluster judgement // do not use (A.H.)
    ,
    epsx(-20.0)  // gauss term
    ,
    epscl(0.0001)  // coulomb term
    ,
    irelcr(1)
//, ep_s ( 0.0 )    // factor for derivative term (A.H.)
//, ep_v ( 0.0 )    // factor for derivative term (A.H.)
//, ep_r ( 0.0 )    // factor for derivative term (A.H.)
//, ep ( 0.0 )    // factor for derivative term (A.H.)
{
  RefreshParameters();  // Initialize coefficients from current parameters.
  system = nullptr;  // will be set through SetSystem method
}

void G4LightIonQMDMeanField::SetSystem(G4QMDSystem* aSystem)
{
  // std::cout << "QMDMeanField SetSystem" << std::endl;

  system = aSystem;

  G4int n = system->GetTotalNumberOfParticipant();

  rr2.assign(n, std::vector<G4double>(n));
  pp2.assign(n, std::vector<G4double>(n));
  rbij.assign(n, std::vector<G4double>(n));
  rha.assign(n, std::vector<G4double>(n));
  rhe.assign(n, std::vector<G4double>(n));
  rhc.assign(n, std::vector<G4double>(n));
  rha2.assign(n, std::vector<G4double>(n));

  ffr.assign(n, G4ThreeVector());
  ffp.assign(n, G4ThreeVector());
  rh3d.assign(n, 0.0);
  rh3d_tau.assign(n, 0.0);  // Skyrme-QMD
  // sigma.clear(); //RMF-QMD
  // scalar_potential.clear(); //RMF-QMD
  // vector_potential.clear(); //RMF-QMD
  // coulomb_potential.clear();

  // sigma.resize( n ); //RMF-QMD
  // scalar_potential.resize( n ); //RMF-QMD
  // vector_potential.resize( n ); //RMF-QMD
  // coulomb_potential.resize(n);

  // 2026.01.05 by A.H. (move to SetNucleus, Update)
  // Cal2BodyQuantities();
}

void G4LightIonQMDMeanField::SetNucleus(G4LightIonQMDNucleus* aNucleus)
{
  // std::cout << "QMDMeanField SetNucleus" << std::endl;

  SetSystem(aNucleus);
  // 2026.01.05 by A.H.
  Cal2BodyQuantities();

  G4double totalPotential = GetTotalPotential();
  aNucleus->SetTotalPotential(totalPotential);

  aNucleus->CalEnergyAndAngularMomentumInCM();
}

void G4LightIonQMDMeanField::Cal2BodyQuantities()
{
  G4int n = system->GetTotalNumberOfParticipant();
  if (n < 2) return;
  G4int istart = 1;
  // if(RMF) istart = 0;
  for (G4int j = istart; j < n; ++j)
  {
    G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
    G4int jbry = system->GetParticipant(j)->GetBaryonNumber();

    G4ThreeVector rj = system->GetParticipant(j)->GetPosition();
    G4LorentzVector p4j = system->GetParticipant(j)->Get4Momentum();

    // if(p4j.m() < 0.000000001) continue; //new mf yoshi.
    G4int iend = j;
    // if(RMF) iend = n;
    for (G4int i = 0; i < iend; ++i)
    {
      // if (i == j) continue;
      G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
      G4int ibry = system->GetParticipant(i)->GetBaryonNumber();

      G4ThreeVector ri = system->GetParticipant(i)->GetPosition();
      G4LorentzVector p4i = system->GetParticipant(i)->Get4Momentum();

      // if(p4i.m() < 0.000000001) continue; //new mf yoshi.
      G4ThreeVector rij = ri - rj;
      G4ThreeVector pij = (p4i - p4j).v();

      G4ThreeVector bij = (p4i + p4j).boostVector();
      G4double gammaij = (p4i + p4j).gamma();

      G4double eij = (p4i + p4j).e();

      G4double rbrb = rij * bij;
      //         G4double bij2 = bij*bij;
      G4double rij2 = rij * rij;
      G4double pij2 = pij * pij;

      rbrb = irelcr * rbrb;
      G4double gamma2_ij = gammaij * gammaij;

      rr2[i][j] = rij2 + gamma2_ij * rbrb * rbrb;
      rr2[j][i] = rr2[i][j];

      rbij[i][j] = gamma2_ij * rbrb;
      rbij[j][i] = -rbij[i][j];

      // pp2[i][j] = pij2
      //        + irelcr * ( - G4Pow::GetInstance()->powN ( p4i.e() - p4j.e() , 2 )
      //        + gamma2_ij * G4Pow::GetInstance()->powN ( ( ( p4i.m2() - p4j.m2() ) / eij ) , 2 )
      //        );
      pp2[i][j] = pij2 + irelcr * (-(p4i.e() - p4j.e()) * (p4i.e() - p4j.e()))
                  + gamma2_ij * (p4i.m2() - p4j.m2()) * (p4i.m2() - p4j.m2()) / (eij * eij);

      pp2[j][i] = pp2[i][j];

      //       Gauss term
      G4double expa1 = -rr2[i][j] * c0w;
      G4double expa2 = -rr2[i][j] * c0w2;

      G4double rh1;
      G4double rh2;
      if (expa1 > epsx)
      {
        rh1 = G4Exp(expa1);
        rh2 = G4Exp(expa2);
      }
      else
      {
        rh1 = 0.0;
        rh2 = 0.0;
      }

      rha[i][j] = gammaij * ibry * jbry * rh1;
      rha[j][i] = rha[i][j];
      rha2[i][j] = gammaij * ibry * jbry * rh2;
      rha2[j][i] = rha2[i][j];
      //       Coulomb terms

      G4double rrs2 = rr2[i][j] + epscl;
      G4double rrs = std::sqrt(rrs2);

      G4double xerf = 0.0;
      // T. K. add this protection. 5.8 is good enough for double
      if (rrs * c0sw < 5.8)
      {
        // erf = G4RandStat::erf ( rrs*c0sw );
        // Restore to CLHEP for avoiding compilation error in MT
        // erf = CLHEP::HepStat::erf ( rrs*c0sw );
        // Use cmath
        // #if defined WIN32-VC
        //                 xerf = CLHEP::HepStat::erf ( rrs*c0sw );
        // #else
        xerf = erf(rrs * c0sw);
        // #endif
      }
      else
      {
        xerf = 1.0;
      }

      G4double erfij = xerf / rrs;

      rhe[i][j] =
        gammaij * icharge * jcharge * erfij;  // RMF-QMD, gammaij is multiplied, new MF yoshi.

      rhe[j][i] = rhe[i][j];

      rhc[i][j] = gammaij * icharge * jcharge * (-erfij + clw * rh1)
                  / rrs2;  // RMF-QMD, gammaij is multiplied, new MF yoshi.

      rhc[j][i] = rhc[i][j];
    }  // i
  }  // j
  // G4cout << "totalenergy " << totale*1000/n <<G4endl;
}

void G4LightIonQMDMeanField::Cal2BodyQuantities(G4int i)
{
  // std::cout << "Cal2BodyQuantities " << i << std::endl;

  G4ThreeVector ri = system->GetParticipant(i)->GetPosition();
  G4LorentzVector p4i = system->GetParticipant(i)->Get4Momentum();
  G4int n = system->GetTotalNumberOfParticipant();

  // if(p4i.m()<0.000000001) return; //new MF yoshi.
  for (G4int j = 0; j < n; ++j)
  {
    if (j == i) continue;

    G4ThreeVector rj = system->GetParticipant(j)->GetPosition();
    G4LorentzVector p4j = system->GetParticipant(j)->Get4Momentum();

    // if(p4j.m()<0.000000001) continue; // new MF yoshi.
    G4ThreeVector rij = ri - rj;
    G4ThreeVector pij = (p4i - p4j).v();
    G4LorentzVector p4ij = p4i - p4j;
    G4ThreeVector bij = (p4i + p4j).boostVector();
    G4double gammaij = (p4i + p4j).gamma();

    G4double eij = (p4i + p4j).e();

    G4double rbrb = rij * bij;
    //         G4double bij2 = bij*bij;
    G4double rij2 = rij * rij;
    G4double pij2 = pij * pij;

    rbrb = irelcr * rbrb;
    G4double gamma2_ij = gammaij * gammaij;

    /*
          G4double rbrb = 0.0;
          G4double beta2_ij = 0.0;
          G4double rij2 = 0.0;
          G4double pij2 = 0.0;

    //
          G4LorentzVector p4ip4j = p4i + p4j;
          G4double eij = p4ip4j.e();

          G4ThreeVector r = ri - rj;
          G4LorentzVector p4 = p4i - p4j;

          rbrb = r.x()*p4ip4j.x()/eij
               +  r.y()*p4ip4j.y()/eij
               +  r.z()*p4ip4j.z()/eij;

          beta2_ij = ( p4ip4j.x()*p4ip4j.x() + p4ip4j.y()*p4ip4j.y() + p4ip4j.z()*p4ip4j.z() ) / (
    eij*eij ); rij2 = r*r; pij2 = p4.v()*p4.v();

          rbrb = irelcr * rbrb;

          G4double gamma2_ij = 1 / ( 1 - beta2_ij );
    */

    rr2[i][j] = rij2 + gamma2_ij * rbrb * rbrb;
    rr2[j][i] = rr2[i][j];

    rbij[i][j] = gamma2_ij * rbrb;
    rbij[j][i] = -rbij[i][j];

    pp2[i][j] = pij2
                + irelcr
                    * (-G4Pow::GetInstance()->powN(p4i.e() - p4j.e(), 2)
                       + gamma2_ij * G4Pow::GetInstance()->powN(((p4i.m2() - p4j.m2()) / eij), 2));

    pp2[j][i] = pp2[i][j];

    //    Gauss term

    G4double expa1 = -rr2[i][j] * c0w;

    G4double rh1;
    if (expa1 > epsx)
    {
      rh1 = G4Exp(expa1);
    }
    else
    {
      rh1 = 0.0;
    }

    G4int ibry = system->GetParticipant(i)->GetBaryonNumber();
    G4int jbry = system->GetParticipant(j)->GetBaryonNumber();

    // rha[i][j] = ibry*jbry*rh1;
    rha[i][j] = gammaij * ibry * jbry * rh1;  // new MF yoshi
    // if(RMF) rha[i][j] = gammaij*ibry*jbry*rh1; //RMF-QMD
    rha[j][i] = rha[i][j];

    //    Coulomb terms

    G4double rrs2 = rr2[i][j] + epscl;
    G4double rrs = std::sqrt(rrs2);

    G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
    G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();

    G4double xerf = 0.0;
    // T. K. add this protection. 5.8 is good enough for double
    if (rrs * c0sw < 5.8)
    {
      // xerf = G4RandStat::erf ( rrs*c0sw );
      // Use cmath
      // #if defined WIN32-VC
      //  xerf = CLHEP::HepStat::erf ( rrs*c0sw );
      // #else
      xerf = erf(rrs * c0sw);
      // #endif
    }
    else
    {
      xerf = 1.0;
    }

    G4double erfij = xerf / rrs;

    // rhe[i][j] = icharge*jcharge * erfij;
    rhe[i][j] = gammaij * icharge * jcharge * erfij;  // new MF yoshi

    rhe[j][i] = rhe[i][j];

    //    G4double clw;

    // rhc[i][j] = icharge*jcharge * ( - erfij + clw * rh1 ) / rrs2;
    rhc[i][j] = gammaij * icharge * jcharge * (-erfij + clw * rh1) / rrs2;  // new MF yoshi

    rhc[j][i] = rhc[i][j];
  }
}

void G4LightIonQMDMeanField::CalGraduate()
{
  G4int n = system->GetTotalNumberOfParticipant();
  ffr.resize(n);
  ffp.resize(n);

  rh3d.resize(n);
  rh3d_tau.resize(n);  // Skyrme-QMD

  for (G4int i = 0; i < n; ++i)
  {
    G4double rho3 = 0.0;
    for (G4int j = 0; j < n; ++j)
    {
      rho3 += rha[j][i];
    }
    rh3d[i] = G4Pow::GetInstance()->powA(rho3, pag);
    rh3d_tau[i] = G4Pow::GetInstance()->powA(rho3, pag_tau);  // Skyrme-QMD
  }

  std::vector<G4double> potentials(n);
  for (G4int k = 0; k < n; ++k)
  {
    potentials[k] = GetPotential(k);
  }
  for (G4int i = 0; i < n; ++i)
  {
    G4ThreeVector ri = system->GetParticipant(i)->GetPosition();
    G4LorentzVector p4i = system->GetParticipant(i)->Get4Momentum();
    if (system->GetParticipant(i)->GetDefinition()->GetParticleName() == "gamma") continue;
    // if(p4i.m()<0.000000001) continue; //new MF yoshi

    G4ThreeVector betai = p4i.v() / p4i.e();

    //    R-JQMD
    G4double Vi = potentials[i];
    G4double p_zero = std::sqrt(p4i.e() * p4i.e() + 2 * p4i.m() * Vi);
    G4ThreeVector betai_R = p4i.v() / p_zero;
    G4double mi_R = p4i.m() / p_zero;
    //
    ffr[i] = betai_R;
    ffp[i] = G4ThreeVector(0.0);
    // std::cout << "ffr[i] " << ffr[i] << "betai " << betai << std::endl;

    for (G4int j = 0; j < n; ++j)
    {
      // std::cout << "rr2:" << rr2[j][i] << std::endl;
      // if(rr2[j][i]>25.0) continue;
      G4ThreeVector rj = system->GetParticipant(j)->GetPosition();
      G4LorentzVector p4j = system->GetParticipant(j)->Get4Momentum();
      if (system->GetParticipant(j)->GetDefinition()->GetParticleName() == "gamma") continue;
      // if(p4j.m()<0.000000001) continue; //new MF yoshi

      G4double eij = p4i.e() + p4j.e();

      G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
      G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();

      G4int inuc = system->GetParticipant(i)->GetNuc();
      G4int jnuc = system->GetParticipant(j)->GetNuc();

      G4double fsij = 3.0 / (2 * wl) - rr2[j][i] / (2 * wl) / (2 * wl);  // Add for Skyrme-QMD

      // new MF yoshi
      G4double gammaij = (p4i + p4j).gamma();  // Should add in R-JQMD
      G4double gamma2ij = gammaij * gammaij;  // Should add in R-JQMD
      G4double Vj = potentials[j];  // Should add in R-JQMD
      G4double p_zero_j = std::sqrt(p4j.e() * p4j.e() + 2 * p4j.m() * Vj);  // Should add in R-JQMD
      G4double mj_R = p4j.m() / p_zero_j;  // Should add in R-JQMD

      G4double ccpp =
        (c0g + cg0 / wl + cg0 * fsij
         + csg * (1. - 2. * std::abs(jcharge - icharge)) * (1. - kappas * fsij - kappas / wl))
        * rha[j][i] * (mi_R + mj_R) / 2;
      ccpp += c3g * rha[j][i] * (rh3d[j] * mj_R + rh3d[i] * mi_R)
              + cgtau0 * rha[j][i] * (rh3d_tau[j] * mj_R + rh3d_tau[i] * mi_R);
      ccpp *= 1 / (-c0w) * jnuc * inuc;

      G4double grbb = -rbij[j][i];
      // G4double ccrr = grbb * ccpp / eij;
      G4double ccrr_c = cl * rhc[j][i] * (mi_R + mj_R) / 2;  // new MF yoshi
      G4double ccrr_cc = cl * rhe[j][i] * (mi_R + mj_R);  // new MF yoshi
      G4ThreeVector rij = ri - rj;
      G4ThreeVector betaij = (p4i + p4j).v() / eij;

      G4ThreeVector cij = betaij - betai;
      // new MF yoshi
      G4double dbp = betaij * betaij;  // Should add in R-JQMD
      G4ThreeVector dij = (betaij - dbp * betai) / eij;  // Should add in R-JQMD
      G4ThreeVector D_1 = gamma2ij * dij;
      G4ThreeVector D_2 = c0w * (2 * grbb / eij) * (rij + grbb * cij);
      G4ThreeVector D_3 = c0w * 2 * (rij + grbb * betaij);
      G4ThreeVector dp_rhoij = (D_1 - D_2);  // GeV^-1 // Should add in R-JQMD
      G4ThreeVector dr_rhoij = -c0w * 2 * (rij + grbb * betaij);  // fm^-1 // Should add in R-JQMD
      ffr[i] =
        ffr[i] + (ccpp * dp_rhoij + ccrr_c * D_2 / c0w + ccrr_cc * D_1);  // Should add in R-JQMD
      ffp[i] = ffp[i] - (ccpp * dr_rhoij + ccrr_c * D_3 / c0w);  // Should add in R-JQMD
    }
  }
}

G4double G4LightIonQMDMeanField::GetPotential(G4int i)
{
  G4int n = system->GetTotalNumberOfParticipant();

  G4double rhoa = 0.0;
  G4double rho3 = 0.0;
  G4double fsij_rhoa = 0.0;  // Skyrme-QMD
  //    G4double fsij_rhos = 0.0; // Skyrme-QMD
  G4double rho3_tau = 0.0;  // Skyrme-QMD
  G4double rhos = 0.0;
  G4double rhoc = 0.0;

  G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
  G4int inuc = system->GetParticipant(i)->GetNuc();

  for (G4int j = 0; j < n; ++j)
  {
    // std::cout << "rr2:" << rr2[j][i] << std::endl;
    // if(rr2[j][i] > 16.1) continue;
    G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
    G4int jnuc = system->GetParticipant(j)->GetNuc();

    G4double fsij = 3.0 / (2 * wl) - rr2[j][i] / (2 * wl) / (2 * wl);  // Add for Skyrme-QMD

    rhoa += rha[j][i] * jnuc * inuc;
    fsij_rhoa += fsij * rha[j][i];  // Skyrme-QMD
    rhoc += rhe[j][i];
    rhos += rha[j][i] * (1. - 2. * std::abs(jcharge - icharge))  // Skyrme-QMD
            * (1. - kappas * fsij);  // Skyrme-QMD
    //       fsij_rhos += fsij * rha[j][i] * jnuc * inuc
    //       * ( 1. - 2. * std::abs( jcharge - icharge ) )  // Skyrme-QMD
    //       * (1. - kappas * fsij);  // Skyrme-QMD
  }

  rho3 = G4Pow::GetInstance()->powA(rhoa, gamm);
  rho3_tau = G4Pow::GetInstance()->powA(rhoa, eta);

  G4double potential = c0 * rhoa + c3 * rho3
                       + g0 * fsij_rhoa  // Skyrme-QMD
                       //                      + g0iso * fsij_rhos  // Skyrme-QMD
                       + gtau0 * rho3_tau  // Skyrme-QMD
                       + cs * rhos + cl * rhoc;

  return potential;
}

G4double G4LightIonQMDMeanField::GetTotalPotential()
{
  G4int n = system->GetTotalNumberOfParticipant();

  std::vector<G4double> rhoa(n, 0.0);
  std::vector<G4double> rho3(n, 0.0);
  std::vector<G4double> rho3_tau(n, 0.0);  // Skyrme-QMD
  //    std::vector < G4double > fsij_rhos ( n , 0.0 ); // Skyrme-QMD
  std::vector<G4double> fsij_rhoa(n, 0.0);  // Skyrme-QMD
  std::vector<G4double> rhos(n, 0.0);
  std::vector<G4double> rhoc(n, 0.0);

  for (G4int i = 0; i < n; ++i)
  {
    G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
    G4int inuc = system->GetParticipant(i)->GetNuc();

    for (G4int j = 0; j < n; ++j)
    {
      // if(rr2[i][j] > 16.1) continue;
      G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
      G4int jnuc = system->GetParticipant(j)->GetNuc();

      G4double fsij = 3.0 / (2 * wl) - rr2[j][i] / (2 * wl) / (2 * wl);  // Add for Skyrme-QMD

      rhoa[i] += rha[j][i] * jnuc * inuc;
      fsij_rhoa[i] += fsij * rha[j][i];  // Skyrme-QMD
      rhoc[i] += rhe[j][i];
      rhos[i] += rha[j][i]
                 //                   * ( 1 - 2 * std::abs ( jcharge - icharge ) );
                 * (1. - 2. * std::abs(jcharge - icharge))  // Skyrme-QMD
                 * (1. - kappas * fsij);  // Skyrme-QMD
      //          fsij_rhos[i] += fsij * rha[j][i] * jnuc * inuc
      //          * ( 1. - 2. * std::abs( jcharge - icharge ) )  // Skyrme-QMD
      //          * (1. - kappas * fsij);  // Skyrme-QMD
    }

    rho3[i] = G4Pow::GetInstance()->powA(rhoa[i], gamm);
    rho3_tau[i] = G4Pow::GetInstance()->powA(rhoa[i], eta);
  }

  G4double potential =
    c0 * std::accumulate(rhoa.begin(), rhoa.end(), 0.0)
    + c3 * std::accumulate(rho3.begin(), rho3.end(), 0.0)
    + g0 * std::accumulate(fsij_rhoa.begin(), fsij_rhoa.end(), 0.0)
    //                    + g0iso * std::accumulate( fsij_rhos.begin() , fsij_rhos.end() , 0.0 )
    + gtau0 * std::accumulate(rho3_tau.begin(), rho3_tau.end(), 0.0)
    + cs * std::accumulate(rhos.begin(), rhos.end(), 0.0)
    + cl * std::accumulate(rhoc.begin(), rhoc.end(), 0.0);

  // std::cout << "g0 " << g0 * std::accumulate( fsij_rhoa.begin() , fsij_rhoa.end() , 0.0 ) << "
  // gtau0 " << std::accumulate( rho3_tau.begin() , rho3_tau.end() , 0.0 ) << std::endl;
  return potential;
}

G4double G4LightIonQMDMeanField::GetSingleEnergy(G4int i)
{
  G4LorentzVector p4i = system->GetParticipant(i)->Get4Momentum();
  G4double emass = p4i.m();
  G4double ekinal2 = p4i.e() * p4i.e();
  G4double esingle = std::sqrt(ekinal2 + 2 * emass * GetPotential(i));
  return esingle;
}

G4double G4LightIonQMDMeanField::GetTotalEnergy()
{
  G4int n = system->GetTotalNumberOfParticipant();
  G4double etotal = 0.0;
  for (int j = 0; j < n; ++j)
  {
    G4LorentzVector p4j = system->GetParticipant(j)->Get4Momentum();
    G4double emass = p4j.m();
    G4double ekinal2 = p4j.e() * p4j.e();
    etotal += std::sqrt(ekinal2 + 2 * emass * GetPotential(j));
  }
  return etotal;
}

G4double G4LightIonQMDMeanField::calPauliBlockingFactor(G4int i)
{
  G4double pf = 0.0;
  G4int n = system->GetTotalNumberOfParticipant();
  // i is supposed beyond total number of Participant()
  G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();

  for (G4int j = 0; j < n; ++j)
  {
    G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
    G4int jnuc = system->GetParticipant(j)->GetNuc();

    if (jcharge == icharge && jnuc == 1)
    {
      /*
         G4cout << "Pauli i j " << i << " " << j << G4endl;
         G4cout << "Pauli icharge " << icharge << G4endl;
         G4cout << "Pauli jcharge " << jcharge << G4endl;
      */
      G4double expa = -rr2[i][j] * cpw;

      if (expa > epsx)
      {
        expa = expa - pp2[i][j] * cph;

        if (expa > epsx)
        {
          //   std::cout << "Pauli phase " <<  pf  << std::endl;
          pf = pf + G4Exp(expa);
        }
      }
    }
  }

  pf = (pf - 1.0) * cpc;

  // std::cout << "Pauli pf " << pf << std::endl;

  return pf;
}

G4bool G4LightIonQMDMeanField::IsPauliBlocked(G4int i)
{
  G4bool result = false;

  if (system->GetParticipant(i)->GetNuc() == 1)
  {
    G4double pf = calPauliBlockingFactor(i);
    G4double rand = G4UniformRand();
    if (pf > rand) result = true;
  }

  return result;
}

void G4LightIonQMDMeanField::DoPropagation(G4double dt)
{
  G4double cc2 = 1.0;
  G4double cc1 = 1.0 - cc2;
  G4double cc3 = 1.0 / 2.0 / cc2;

  G4double dt3 = dt * cc3;
  G4double dt1 = dt * (cc1 - cc3);
  G4double dt2 = dt * cc2;

  CalGraduate();

  G4int n = system->GetTotalNumberOfParticipant();

  // 1st Step

  std::vector<G4ThreeVector> f0r, f0p;
  f0r.resize(n);
  f0p.resize(n);

  for (G4int i = 0; i < n; ++i)
  {
    G4ThreeVector ri = system->GetParticipant(i)->GetPosition();
    G4ThreeVector p3i = system->GetParticipant(i)->GetMomentum();

    ri += dt3 * ffr[i];
    p3i += dt3 * ffp[i];

    f0r[i] = ffr[i];
    f0p[i] = ffp[i];

    system->GetParticipant(i)->SetPosition(ri);
    system->GetParticipant(i)->SetMomentum(p3i);

    //    we do not need set total momentum by ourselvs
  }

  // 2nd Step
  Cal2BodyQuantities();
  CalGraduate();

  for (G4int i = 0; i < n; ++i)
  {
    G4ThreeVector ri = system->GetParticipant(i)->GetPosition();
    G4ThreeVector p3i = system->GetParticipant(i)->GetMomentum();

    ri += dt1 * f0r[i] + dt2 * ffr[i];
    p3i += dt1 * f0p[i] + dt2 * ffp[i];

    system->GetParticipant(i)->SetPosition(ri);
    system->GetParticipant(i)->SetMomentum(p3i);

    //    we do not need set total momentum by ourselvs
  }

  Cal2BodyQuantities();
}

/* Runge-Kutta 4th order
void G4LightIonQMDMeanField::DoPropagation( G4double dt )
{

   G4double cc2 = 1.0;
   G4double cc1 = 1.0 - cc2;
   G4double cc3 = 1.0 / 2.0 / cc2;

   G4double dt3 = dt * cc3;
   G4double dt1 = dt * ( cc1 - cc3 );
   G4double dt2 = dt * cc2;

   CalGraduate();

   G4int n = system->GetTotalNumberOfParticipant();

// 1st Step

   std::vector< G4ThreeVector > rkr0, rkp0;
   rkr0.resize( n );
   rkp0.resize( n );
   std::vector< G4ThreeVector > f0r, f0p;
   f0r.resize( n );
   f0p.resize( n );
   std::vector< G4ThreeVector > k1r, k1p;
   k1r.resize( n );
   k1p.resize( n );
   std::vector< G4ThreeVector > k2r, k2p;
   k2r.resize( n );
   k2p.resize( n );
   std::vector< G4ThreeVector > k3r, k3p;
   k3r.resize( n );
   k3p.resize( n );
   std::vector< G4ThreeVector > k4r, k4p;
   k4r.resize( n );
   k4p.resize( n );

   for ( G4int i = 0 ; i < n ; i++ )
   {
      G4ThreeVector ri = system->GetParticipant( i )->GetPosition();
      G4ThreeVector p3i = system->GetParticipant( i )->GetMomentum();
      rkr0[i] = ri;
      rkp0[i] = p3i;

      ri += dt* ffr[i]/2;
      p3i += dt* ffp[i]/2;

      k1r[i] = dt* ffr[i];
      k1p[i] = dt* ffp[i];

      f0r[i] = ffr[i];
      f0p[i] = ffp[i];

      system->GetParticipant( i )->SetPosition( ri );
      system->GetParticipant( i )->SetMomentum( p3i );

//    we do not need set total momentum by ourselvs
   }

// 2nd Step
   Cal2BodyQuantities();
   CalGraduate();

   for ( G4int i = 0 ; i < n ; i++ )
   {
      G4ThreeVector ri = system->GetParticipant( i )->GetPosition();
      G4ThreeVector p3i = system->GetParticipant( i )->GetMomentum();

      ri += dt1* f0r[i] + dt* ffr[i]/2;
      p3i += dt1* f0p[i] + dt* ffp[i]/2;

      k2r[i] = dt* ffr[i];
      k2p[i] = dt* ffp[i];

      system->GetParticipant( i )->SetPosition( ri );
      system->GetParticipant( i )->SetMomentum( p3i );

//    we do not need set total momentum by ourselvs
   }

// 3rd Step
   Cal2BodyQuantities();
   CalGraduate();

   for ( G4int i = 0 ; i < n ; i++ )
   {
      G4ThreeVector ri = system->GetParticipant( i )->GetPosition();
      G4ThreeVector p3i = system->GetParticipant( i )->GetMomentum();

      ri = rkr0[i] + dt* ffr[i];
      p3i = rkp0[i] + dt* ffp[i];

      k3r[i] = dt* ffr[i];
      k3p[i] = dt* ffp[i];

      system->GetParticipant( i )->SetPosition( ri );
      system->GetParticipant( i )->SetMomentum( p3i );

//    we do not need set total momentum by ourselvs
   }

// 4th Step
   Cal2BodyQuantities();
   CalGraduate();

   for ( G4int i = 0 ; i < n ; i++ )
   {
      G4ThreeVector ri = system->GetParticipant( i )->GetPosition();
      G4ThreeVector p3i = system->GetParticipant( i )->GetMomentum();

      k4r[i] = dt* ffr[i];
      k4p[i] = dt* ffp[i];

      ri = rkr0[i] + (k1r[i] + 2*k2r[i] + 2*k3r[i] + k4r[i])/6;
      p3i = rkp0[i] +(k1p[i] + 2*k2p[i] + 2*k3p[i] + k4p[i])/6;

      system->GetParticipant( i )->SetPosition( ri );
      system->GetParticipant( i )->SetMomentum( p3i );

//    we do not need set total momentum by ourselvs
   }

   Cal2BodyQuantities();

}
*/

std::vector<G4LightIonQMDNucleus*> G4LightIonQMDMeanField::DoClusterJudgment()
{
  // std::cout << "MeanField DoClusterJudgemnt" << std::endl;

  Cal2BodyQuantities();

  G4double cpf2 =
    G4Pow::GetInstance()->A23(1.5 * pi * pi * G4Pow::GetInstance()->powA(4.0 * pi * wl, -1.5)) * hbc
    * hbc;

  // isoR ver. yoshi 20230103
  // G4double rcc2 = cluster_radius*cluster_radius;
  G4double rcc2_pn = cluster_radius_pn * cluster_radius_pn;
  G4double rcc2_pp = cluster_radius_pp * cluster_radius_pp;
  G4double rcc2_nn = cluster_radius_nn * cluster_radius_nn;
  // G4double rcc2 = rclds*rclds;

  G4int n = system->GetTotalNumberOfParticipant();
  std::vector<G4double> rhoa;
  rhoa.resize(n);

  for (G4int i = 0; i < n; ++i)
  {
    rhoa[i] = 0.0;

    if (system->GetParticipant(i)->GetBaryonNumber() == 1)
    {
      for (G4int j = 0; j < n; ++j)
      {
        if (system->GetParticipant(j)->GetBaryonNumber() == 1) rhoa[i] += rha[i][j];
      }
    }

    rhoa[i] = G4Pow::GetInstance()->A13(rhoa[i] + 1);
  }

  // identification of the cluster

  std::vector<G4bool> is_already_belong_some_cluster;

  //         cluster_id   participant_id
  std::multimap<G4int, G4int> comb_map;
  std::multimap<G4int, G4int> assign_map;
  assign_map.clear();

  std::vector<G4int> mascl;
  std::vector<G4int> num;
  mascl.resize(n);
  num.resize(n);
  is_already_belong_some_cluster.resize(n);

  std::vector<G4int> is_assigned_to(n, -1);
  std::multimap<G4int, G4int> clusters;

  for (G4int i = 0; i < n; ++i)
  {
    mascl[i] = 1;
    num[i] = 1;

    is_already_belong_some_cluster[i] = false;
  }

  // G4int nclst = 1;
  G4int ichek = 1;

  G4int id = 0;
  G4int cluster_id = -1;
  for (G4int i = 0; i < n - 1; ++i)
  {
    G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
    G4bool hasThisCompany = false;
    // Check only for bryons?
    // std::cout << "Check Baryon " << i << std::endl;
    if (system->GetParticipant(i)->GetBaryonNumber() == 1)
    {
      // if ( is_already_belong_some_cluster[i] != true )
      //       {
      // G4int j1 = ichek + 1;
      G4int j1 = i + 1;
      for (G4int j = j1; j < n; ++j)
      {
        G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
        if (system->GetParticipant(j)->GetBaryonNumber() == 1)
        {
          G4double rdist2 = rr2[i][j];
          G4double pdist2 = pp2[i][j];
          // G4double rdist2 = rr2[ num[i] ][ num[j] ];
          // G4double pdist2 = pp2[ num[i] ][ num[j] ];
          G4double pcc2 = cpf2 * (rhoa[i] + rhoa[j]) * (rhoa[i] + rhoa[j]);
          // G4cout << "G4LightIonQMDRESULT "
          //<< i << " " << j << " n " << n << std::endl;
          //        Check phase space: close enough?

          // isoR ver. yoshi 20230103
          // G4cout << "ic:" << icharge << "," << "jc:" << jcharge << G4endl;
          G4double rcluster2 = rcc2_pn;
          // G4cout << "pn" << G4endl;
          if (icharge == jcharge)
          {
            if (icharge == 0)
            {
              rcluster2 = rcc2_nn;
              // G4cout << "nn" << G4endl;
            }
            if (icharge == 1)
            {
              rcluster2 = rcc2_pp;
              // G4cout << "pp" << G4endl;
            }
          }

          if (rdist2 < rcluster2 && pdist2 < pcc2 * 2.0)
          {
            /*
             G4cout << "G4LightIonQMDRESULT "
             << i << " " << j << " " << id << " "
             << is_assigned_to [ i ] << " " << is_assigned_to [ j ]
             << G4endl;
             */

            if (is_assigned_to[j] == -1)
            {
              if (is_assigned_to[i] == -1)
              {
                if (clusters.size() != 0)
                {
                  id = clusters.rbegin()->first + 1;
                  // std::cout << "id is increare " << id << std::endl;
                }
                else
                {
                  id = 0;
                }
                clusters.insert(std::multimap<G4int, G4int>::value_type(id, i));
                is_assigned_to[i] = id;
                clusters.insert(std::multimap<G4int, G4int>::value_type(id, j));
                is_assigned_to[j] = id;
              }
              else
              {
                clusters.insert(std::multimap<G4int, G4int>::value_type(is_assigned_to[i], j));
                is_assigned_to[j] = is_assigned_to[i];
              }
            }
            else
            {
              // j is already belong to some cluester
              if (is_assigned_to[i] == -1)
              {
                clusters.insert(std::multimap<G4int, G4int>::value_type(is_assigned_to[j], i));
                is_assigned_to[i] = is_assigned_to[j];
              }
              else
              {
                // i has companion
                if (is_assigned_to[i] != is_assigned_to[j])
                {
                  // move companions to the cluster
                  //
                  // std::cout <<  "combine " << is_assigned_to [ i ] << " to " << is_assigned_to [
                  // j ] << std::endl;
                  std::multimap<G4int, G4int> clusters_tmp;
                  G4int target_cluster_id;
                  if (is_assigned_to[i] > is_assigned_to[j])
                    target_cluster_id = is_assigned_to[i];
                  else
                    target_cluster_id = is_assigned_to[j];

                  for (std::multimap<G4int, G4int>::iterator it = clusters.begin();
                       it != clusters.end(); ++it)
                  {
                    // std::cout << it->first << " " << it->second  << " " << target_cluster_id <<
                    // std::endl;
                    if (it->first == target_cluster_id)
                    {
                      // std::cout << "move " <<  it->first << " " << it->second << std::endl;
                      is_assigned_to[it->second] = is_assigned_to[j];
                      clusters_tmp.insert(
                        std::multimap<G4int, G4int>::value_type(is_assigned_to[j], it->second));
                    }
                    else
                    {
                      clusters_tmp.insert(
                        std::multimap<G4int, G4int>::value_type(it->first, it->second));
                    }
                  }

                  clusters = clusters_tmp;
                  // id = clusters.rbegin()->first;
                  // id = target_cluster_id;
                  // std::cout <<  "id " << id << std::endl;
                }
              }
            }

            // std::cout << "combination " << i << " " << j << std::endl;
            comb_map.insert(std::multimap<G4int, G4int>::value_type(i, j));
            if (assign_map.find(cluster_id) == assign_map.end())
            {
              is_already_belong_some_cluster[i] = true;
              assign_map.insert(std::multimap<G4int, G4int>::value_type(cluster_id, i));
              hasThisCompany = true;
            }
            assign_map.insert(std::multimap<G4int, G4int>::value_type(cluster_id, j));
            is_already_belong_some_cluster[j] = true;
          }

          if (ichek == i)
          {
            //++nclst;
            ++ichek;
          }
        }  // j is baryon

      }  // j
      //      }
    }  // i is baryon
    if (hasThisCompany == true) ++cluster_id;
  }  // i

  // std::cout << " id " << id << std::endl;

  // sort
  // Heavy cluster comes first
  //                size    cluster_id
  std::multimap<G4int, G4int> sorted_cluster_map;
  for (G4int i = 0; i <= id; ++i)  // << "<=" because id is highest cluster nubmer.
  {
    // std::cout << i << " cluster has " << clusters.count( i )  << " nucleons." << std::endl;
    sorted_cluster_map.insert(std::multimap<G4int, G4int>::value_type((G4int)clusters.count(i), i));
  }

  // create nucleus from devided clusters
  // original
  /*
  std::vector < G4LightIonQMDNucleus* > result;
  for ( std::multimap < G4int , G4int >::reverse_iterator it
      = sorted_cluster_map.rbegin() ; it != sorted_cluster_map.rend()  ; ++it)
  {

     //G4cout << "Add Participants to cluseter " << it->second << G4endl;

     if ( it->first != 0 )
     {
        G4LightIonQMDNucleus* nucleus = new G4LightIonQMDNucleus();
        for ( std::multimap < G4int , G4int >::iterator itt
            = clusters.begin() ; itt != clusters.end()  ; ++itt)
        {

           if ( it->second == itt->first )
           {
              nucleus->SetParticipant( system->GetParticipant ( itt->second ) );
              //G4cout << "Add Participants " << itt->second << " "  << system->GetParticipant (
  itt->second )->GetPosition() << G4endl;
            }

        }
        result.push_back( nucleus );
     }

  }
  */
  // original -- end

  std::vector<G4int> cluster_id_system;
  cluster_id_system.resize(n);
  std::vector<G4LightIonQMDNucleus*> result;
  for (std::multimap<G4int, G4int>::reverse_iterator it = sorted_cluster_map.rbegin();
       it != sorted_cluster_map.rend(); ++it)
  {
    // G4cout << "Add Participants to cluseter first " << it->first << " second " << it->second <<
    // G4endl;

    if (it->first != 0)  // means a nucleus (not meson/nucleon)
    {
      // Remove neutron cluster and proton cluster added by A. H.
      G4int p_clus = 0;
      G4int n_clus = 0;
      G4ThreeVector ic(0.0, 0.0, 0.0);
      for (std::multimap<G4int, G4int>::iterator itt = clusters.begin(); itt != clusters.end();
           ++itt)
      {
        // G4cout << "check " << itt->first << " itt second " << itt->second << G4endl;
        if (it->second == itt->first)  // Extracting same cluster id
        {
          // G4cout << "check " << itt->first-it->second << " itt second " << itt->second << G4endl;
          G4String pname = system->GetParticipant(itt->second)->GetDefinition()->GetParticleName();
          if (pname == "proton")
            p_clus += 1;
          else if (pname == "neutron")
            n_clus += 1;
          ic += system->GetParticipant(itt->second)->GetPosition();
          cluster_id_system[itt->second] = itt->first;
        }
        // else
        //{
        //     G4cout << "check " << itt->first-it->second << " itt second " << itt->second <<
        //     G4endl;
        // }
      }
      ic = ic / (p_clus + n_clus);
      if (p_clus == 0 || n_clus == 0) continue;
      // Remove neutron cluster and proton cluster added by A. H. -- end

      // Remove shortlived nucleus added by A. H.
      // G4cout << p_clus << " " << n_clus << " position " << ic << G4endl;  /////////////////
      // 2022.03.22
      G4double excitEnergy = 0.0;
      G4ParticleDefinition* particle0 =
        G4IonTable::GetIonTable()->GetIon(p_clus, p_clus + n_clus, excitEnergy);
      G4double lifetime0 = particle0->GetPDGLifeTime();
      G4String cname = particle0->GetParticleName();

      G4int n_rem = 0;
      G4int max_id[4] = {-1};
      if ((lifetime0 < 0.001 && lifetime0 > -0.1) && (cname != "Be8"))
      {
        // G4cout << cname << " Decay time: " << lifetime0 << G4endl;  ///////////////// 2022.03.22
        G4int nn_clus = n_clus;
        G4int pp_clus = p_clus;
        G4double max_diff1 = 0.0;
        G4int max_id1 = 0;
        G4double max_diff2 = 0.0;
        G4int max_id2 = 0;
        G4double max_diff3 = 0.0;
        G4int max_id3 = 0;
        G4double max_diff4 = 0.0;
        G4int max_id4 = 0;

        G4int n_extra = 0;
        if (p_clus > 50) n_extra = 10 + (p_clus - 50);
        if (p_clus < n_clus - n_extra)
        {
          for (G4int ii = 1; ii < 5; ++ii)
          {
            nn_clus = n_clus - ii;
            G4ParticleDefinition* particle00 =
              G4IonTable::GetIonTable()->GetIon(p_clus, nn_clus + p_clus, excitEnergy);
            G4double lifetime00 = particle00->GetPDGLifeTime();
            G4String cname0 = particle00->GetParticleName();
            // G4cout << cname0 << " Decay timeN: " << lifetime00 << G4endl; /////////////////
            // 2022.03.22
            if ((lifetime00 >= 0.001 || lifetime00 < -0.1) || (cname0 == "Be8")) break;
          }
          n_rem = n_clus - nn_clus;
          for (std::multimap<G4int, G4int>::iterator itt = clusters.begin(); itt != clusters.end();
               ++itt)
          {
            G4String pname0 =
              system->GetParticipant(itt->second)->GetDefinition()->GetParticleName();
            if (it->second == itt->first && pname0 == "neutron")
            {
              G4ThreeVector ipos(system->GetParticipant(itt->second)->GetPosition());
              G4double diff = (ipos - ic) * (ipos - ic);
              if (max_diff1 < diff)
              {
                max_diff4 = max_diff3;
                max_id4 = max_id3;
                max_diff3 = max_diff2;
                max_id3 = max_id2;
                max_diff2 = max_diff1;
                max_id2 = max_id1;
                max_diff1 = diff;
                max_id1 = itt->second;
              }
              else if (max_diff1 > diff && max_diff2 < diff)
              {
                max_diff4 = max_diff3;
                max_id4 = max_id3;
                max_diff3 = max_diff2;
                max_id3 = max_id2;
                max_diff2 = diff;
                max_id2 = itt->second;
              }
              else if (max_diff2 > diff && max_diff3 < diff)
              {
                max_diff4 = max_diff3;
                max_id4 = max_id3;
                max_diff3 = diff;
                max_id3 = itt->second;
              }
              else if (max_diff3 > diff && max_diff4 < diff)
              {
                max_diff4 = diff;
                max_id4 = itt->second;
              }
              // G4cout << "Add Participants " << itt->second << " "  << diff << G4endl;
              // ///////////////// 2022.03.22
            }
          }
          max_id[0] = max_id1;
          max_id[1] = max_id2;
          max_id[2] = max_id3;
          max_id[3] = max_id4;

          // for ( std::multimap < G4int , G4int >::iterator itt
          //      = clusters.begin() ; itt != clusters.end()  ; ++itt)
          //{
          //     for (G4int ii2 = 0; ii2 < n_clus-nn_clus; ++ii2)
          //     {
          //         if(itt->second == max_id[ii2])
          //         {
          //             G4cout << "remove id " << max_id[ii2] << " diff " << max_diff[ii2] <<
          //             G4endl;
          //             //itt->first = 0;
          //         }
          //     }
          // }
        }
        else
        {
          for (G4int ii = 1; ii < 5; ++ii)
          {
            pp_clus = p_clus - ii;
            G4ParticleDefinition* particle00 =
              G4IonTable::GetIonTable()->GetIon(pp_clus, n_clus + pp_clus, excitEnergy);
            G4double lifetime00 = particle00->GetPDGLifeTime();
            G4String cname0 = particle00->GetParticleName();
            // G4cout << cname0 << " Decay timeP: " << lifetime00 << G4endl; /////////////////
            // 2022.03.22
            if ((lifetime00 >= 0.001 || lifetime00 < -0.1) || (cname0 == "Be8")) break;
          }
          n_rem = p_clus - pp_clus;
          for (std::multimap<G4int, G4int>::iterator itt = clusters.begin(); itt != clusters.end();
               ++itt)
          {
            G4String pname0 =
              system->GetParticipant(itt->second)->GetDefinition()->GetParticleName();
            if (it->second == itt->first && pname0 == "proton")
            {
              G4ThreeVector ipos(system->GetParticipant(itt->second)->GetPosition());
              G4double diff = (ipos - ic) * (ipos - ic);
              if (max_diff1 < diff)
              {
                max_diff4 = max_diff3;
                max_id4 = max_id3;
                max_diff3 = max_diff2;
                max_id3 = max_id2;
                max_diff2 = max_diff1;
                max_id2 = max_id1;
                max_diff1 = diff;
                max_id1 = itt->second;
              }
              else if (max_diff1 > diff && max_diff2 < diff)
              {
                max_diff4 = max_diff3;
                max_id4 = max_id3;
                max_diff3 = max_diff2;
                max_id3 = max_id2;
                max_diff2 = diff;
                max_id2 = itt->second;
              }
              else if (max_diff2 > diff && max_diff3 < diff)
              {
                max_diff4 = max_diff3;
                max_id4 = max_id3;
                max_diff3 = diff;
                max_id3 = itt->second;
              }
              else if (max_diff3 > diff && max_diff4 < diff)
              {
                max_diff4 = diff;
                max_id4 = itt->second;
              }
              // G4cout << "Add Participants " << itt->second << " "  << diff << G4endl;
              // ///////////////// 2022.03.22
            }
          }
          max_id[0] = max_id1;
          max_id[1] = max_id2;
          max_id[2] = max_id3;
          max_id[3] = max_id4;

          // for ( std::multimap < G4int , G4int >::iterator itt
          //      = clusters.begin() ; itt != clusters.end()  ; ++itt)
          //{
          //     for (G4int ii2 = 0; ii2 < p_clus-pp_clus; ++ii2)
          //     {
          //         if(itt->second == max_id[ii2])
          //         {
          //             G4cout << "remove id " << max_id[ii2] << " diff " << max_diff[ii2] <<
          //             G4endl;
          //             //it->first = 0;
          //         }
          //     }
          // }
        }
        // G4cout << "diff pn " << p_clus-pp_clus << " "  << n_clus-nn_clus << G4endl;
        // G4cout << "Max diff id " << max_id1 << " "  << max_diff1 << G4endl;
        // G4cout << "Max diff id " << max_id2 << " "  << max_diff2 << G4endl;
        // G4cout << "Max diff id " << max_id3 << " "  << max_diff3 << G4endl;
      }
      G4LightIonQMDNucleus* nucleus = new G4LightIonQMDNucleus();
      for (std::multimap<G4int, G4int>::iterator itt = clusters.begin(); itt != clusters.end();
           ++itt)
      {
        if (it->second == itt->first)
        {
          G4int id_remove = 0;
          for (G4int ii2 = 0; ii2 < n_rem; ++ii2)
          {
            if (itt->second == max_id[ii2])
            {
              // G4cout << "remove id " << max_id[ii2] << " diff " << max_diff[ii2] << G4endl;
              // ///////////////// 2022.03.22
              id_remove = -1;
            }
          }
          if (id_remove == -1) continue;

          nucleus->SetParticipant(system->GetParticipant(itt->second));
          // G4cout << "Add Participants " << itt->second << " "  << max_id[0] << " "  << max_id[1]
          // << G4endl;

          // G4cout << "Add Participants " << itt->second << " "  << system->GetParticipant (
          // itt->second )->GetDefinition()->GetParticleName() << G4endl;
        }
      }
      result.push_back(nucleus);
    }  // For a nucleus (not meson/nucleon)

  }  // map

  // exit(0);
  /*
  for (G4int i = 0; i<n;++i)
  {
      G4cout << "cluster id: " << cluster_id_system[i] << G4endl;
  }
  exit(0);
   */
  // delete participants from current system

  for (std::vector<G4LightIonQMDNucleus*>::iterator it = result.begin(); it != result.end(); ++it)
  {
    system->SubtractSystem(*it);
  }

  return result;
}

void G4LightIonQMDMeanField::Update()
{
  SetSystem(system);
  // 2026.01.05 by A.H.
  Cal2BodyQuantities();
}

G4double G4LightIonQMDMeanField::CalDensityProfile()
{
  G4int A = system->GetTotalNumberOfParticipant();
  if (A == 0) return 0.0;

  G4double rsquare_gauss = 0.0;
  for (G4int j = 0; j < A; ++j)
  {
    G4ThreeVector rj = system->GetParticipant(j)->GetPosition();
    rsquare_gauss += rj * rj + 3 * wl;
  }
  return rsquare_gauss / A;
  // return rsquare*dd/3*dd/3*dd/3/A;
}

G4double G4LightIonQMDMeanField::CalChargeDensityProfile()
{
  G4int A = system->GetTotalNumberOfParticipant();
  G4int Z = 0;
  G4double rsquare_gauss = 0.0;
  for (G4int j = 0; j < A; ++j)
  {
    G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
    G4ThreeVector rj = system->GetParticipant(j)->GetPosition();
    if (jcharge == 1)
    {
      rsquare_gauss += rj * rj + 3 * wl;
      Z += 1;
    }
  }
  return Z == 0 ? 0.0 : rsquare_gauss / Z;
}

G4double G4LightIonQMDMeanField::GetSelfPotential(G4int)
{
  return 0.0;
}

G4double G4LightIonQMDMeanField::GetScalarPotential(G4int)  // 20240125 modified
{
  return 0.0;
}

G4double G4LightIonQMDMeanField::GetCoulombPotential(G4int i)
{
  /*
  G4int n = system->GetTotalNumberOfParticipant();
  G4LorentzVector p4i = system->GetParticipant( i )->Get4Momentum();

  G4LorentzVector rhoA( G4ThreeVector(0,0,0) , 0 );
  G4LorentzVector rhorho( G4ThreeVector(0,0,0) , 0 );

  G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
  G4int inuc = system->GetParticipant(i)->GetNuc();

  for ( G4int j = 0 ; j < n ; j ++ )
  {
      G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
      G4int jnuc = system->GetParticipant(j)->GetNuc();

      G4LorentzVector p4j = system->GetParticipant( j )->Get4Momentum();

      //G4ThreeVector pij = (p4i - p4j).v();
      G4ThreeVector pji = p4j.v() - p4i.v();
      G4double ej = std::sqrt( pji*pji + p4j.m()*p4j.m());
      G4LorentzVector p4ji( pji, ej );
      //rhoA += rhe[j][i] * p4j/p4j.e();
      //rhorho += rha[j][i] * p4j/p4j.e() * cdp * jnuc * inuc
      // * (2.* jcharge - 1) * (2.* icharge - 1);
      rhoA += rhe[j][i] * p4ji/p4ji.e();
      rhorho += rha[j][i] * p4ji/p4ji.e() * cdp * jnuc * inuc
      * (2.* jcharge - 1) * (2.* icharge - 1);
      //exit(0);
  }
   */
  G4LorentzVector p4i = system->GetParticipant(i)->Get4Momentum();
  G4int n = system->GetTotalNumberOfParticipant();
  G4LorentzVector rhoA(G4ThreeVector(0, 0, 0), 0);
  for (G4int j = 0; j < n; ++j)
  {
    G4LorentzVector p4j = system->GetParticipant(j)->Get4Momentum();
    G4ThreeVector pji = p4j.v() - p4i.v();
    G4double ej = std::sqrt(pji * pji + p4j.m() * p4j.m());
    G4LorentzVector p4ji(pji, ej);
    rhoA += rhe[j][i] * p4ji / p4ji.e();
  }
  G4LorentzVector potential = +cl * rhoA * 2 / hbc;
  //+ (g_rho/2 * g_rho/2 /(m_rho * m_rho)) * rhorho;
  //+ cs * rhorho * 2/cdp/hbc;
  // G4cout << "rhov " << rhov << " pote " << potential*hbc*cdp <<G4endl;
  // exit(0);
  return potential.e() * hbc;
}

G4double G4LightIonQMDMeanField::GetRhoMesonPotential(G4int i)
{
  G4int n = system->GetTotalNumberOfParticipant();
  G4LorentzVector p4i = system->GetParticipant(i)->Get4Momentum();

  G4LorentzVector rhoA(G4ThreeVector(0, 0, 0), 0);
  G4LorentzVector rhorho(G4ThreeVector(0, 0, 0), 0);

  G4int icharge = system->GetParticipant(i)->GetChargeInUnitOfEplus();
  G4int inuc = system->GetParticipant(i)->GetNuc();

  for (G4int j = 0; j < n; ++j)
  {
    G4int jcharge = system->GetParticipant(j)->GetChargeInUnitOfEplus();
    G4int jnuc = system->GetParticipant(j)->GetNuc();

    G4LorentzVector p4j = system->GetParticipant(j)->Get4Momentum();

    // G4ThreeVector pij = (p4i - p4j).v();
    G4ThreeVector pji = p4j.v() - p4i.v();
    G4double e = std::sqrt(pji * pji + p4j.m() * p4j.m());
    G4LorentzVector p4ji(pji, e);

    // rhoA += rhe[j][i] * p4j/p4j.e();
    // rhorho += rha[j][i] * p4j/p4j.e() * cdp * jnuc * inuc
    //* (2.* jcharge - 1) * (2.* icharge - 1);
    rhoA += rhe[j][i] * p4ji / p4ji.e();
    rhorho +=
      rha[j][i] * p4ji / p4ji.e() * cdp * jnuc * inuc * (2. * jcharge - 1) * (2. * icharge - 1);
    // exit(0);
  }
  G4LorentzVector potential =
    //+ cl * rhoA * 2;
    +(g_rho / 2 * g_rho / 2 / (m_rho * m_rho)) * rhorho;
  //+ cs * rhorho * 2/cdp/hbc;
  // G4cout << "rhov " << rhov << " pote " << potential*hbc*cdp <<G4endl;
  // exit(0);
  return potential.e() * hbc;
}

G4LorentzVector G4LightIonQMDMeanField::GetVectorPotential(G4int)
{
  return G4LorentzVector(G4ThreeVector(0.0), 0.0);
}

void G4LightIonQMDMeanField::RefreshParameters()
{
  G4LightIonQMDParameters* parameters = G4LightIonQMDParameters::GetInstance();

  wl = parameters->Get_wl();
  cl = parameters->Get_cl();
  rho0 = parameters->Get_rho0();
  hbc = parameters->Get_hbc();
  gamm = parameters->Get_gamm();
  eta = parameters->Get_eta();
  kappas = parameters->Get_kappas();

  cpw = parameters->Get_cpw();
  cph = parameters->Get_cph();
  cpc = parameters->Get_cpc();

  c0 = parameters->Get_c0();
  c3 = parameters->Get_c3();
  cs = parameters->Get_cs();
  g0 = parameters->Get_g0();
  g0iso = parameters->Get_g0iso();
  gtau0 = parameters->Get_gtau0();

  // RMF parameters
  cutoff_s = parameters->Get_cutoff_s();
  g_sigma = parameters->Get_g_sigma();
  g_sigma2 = parameters->Get_g_sigma2();
  g_sigma3 = parameters->Get_g_sigma3();
  g_sigma_bar = parameters->Get_g_sigma_bar();
  m_sigma = parameters->Get_m_sigma();

  cutoff_v = parameters->Get_cutoff_v();
  g_omega = parameters->Get_g_omega();
  g_omega_bar = parameters->Get_g_omega_bar();
  m_omega = parameters->Get_m_omega();

  cutoff_r = parameters->Get_cutoff_r();
  g_rho = parameters->Get_g_rho();
  g_rho_bar = parameters->Get_g_rho_bar();
  m_rho = parameters->Get_m_rho();

  cdp = parameters->Get_cdp();
  RMF = parameters->Get_RMF();

  cluster_radius_pp = parameters->Get_cluster_radius_pp();
  cluster_radius_pn = parameters->Get_cluster_radius_pn();
  cluster_radius_nn = parameters->Get_cluster_radius_nn();

  // Distance-dependent factors
  c0w = 1.0 / (4.0 * wl);
  c0w2 = 1.0 / (2.0 * wl);
  c0sw = std::sqrt(c0w);
  clw = 2.0 / std::sqrt(4.0 * pi * wl);

  // Gradient factors
  c0g = -c0 / (2.0 * wl);
  c3g = -c3 / (4.0 * wl) * gamm;
  csg = -cs / (2.0 * wl);
  pag = gamm - 1.0;
  pag_tau = eta - 1.0;
  cg0 = -g0 / (2.0 * wl);
  cgtau0 = -gtau0 / (4.0 * wl) * eta;
}
