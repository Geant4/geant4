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
// 2026.08.14. A. Haga
//  Update in Nuclear interaction; SkM* => SLy4
//  L, benv, and maxT are parametrized as a function of kinetic energy and mass
//  (SetMassDependentParameters)

// References
// Parameters comes from JQMD :
// Niita et al., JAERI-Data/Code 99-042
// Skyrme-QMD :
// Ref. Y. Zhang and Z. Li, Elliptic flow and system size dependence of transition energies at
// intermediate energies, Phys.Rev. C74 (2006) 014602. RMF-QMD : Ref. Y. Nara, T. Maruyama, H.
// Stoecker, Momentum-dependent potential and collective flows within the relativistic quantum
// molecular dynamics approach based on relativistic mean-field theory, PRC.

#include "G4LightIonQMDParameters.hh"

#include "G4Exp.hh"
#include "G4PhysicalConstants.hh"
#include "G4Pow.hh"

#include <algorithm>

G4ThreadLocal G4LightIonQMDParameters* G4LightIonQMDParameters::parameters = nullptr;

G4LightIonQMDParameters::G4LightIonQMDParameters()
{
  G4Pow* pow = G4Pow::GetInstance();
  hbc = 0.19732857;  //   h-bar c in GeVfm

  // FILE    *fp;
  // isoR ver. yoshi 20230103
  // G4double RR;
  /*
  if((fp=fopen("QMD_parameter.csv","r")) == NULL) {
    printf("OPEN FAILED QMD_parameter.csv. Use following values. \n");
    wl = 2.0;
    //isoR ver. yoshi 20230103
    //RR = 4.0;
    RRpn = 4.0;
    RRpp = 4.0;
    RRnn = 4.0;
    alpha_cluster_parameter_a = 0.0;
    alpha_cluster_parameter_b = 0.0;
    maxT_parameter = 5.0;
    delT_parameter = 1.0;
    env_parameter = 1.05;
  }
  else
  */
  //  {
  // isoR ver. yoshi 20230103
  // fscanf(fp,"%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",&wl,&RR,&RRpn,&alpha_cluster_parameter_a,&alpha_cluster_parameter_b,&maxT_parameter,&delT_parameter,&env_parameter);
  // // square width of wave packet [fm^2]
  //    fscanf(fp,"%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",&wl,&RRpn,&RRpp,&RRnn,&alpha_cluster_parameter_a,&alpha_cluster_parameter_b,&maxT_parameter,&delT_parameter,&env_parameter);
  //    // square width of wave packet [fm^2]
  //  }
  // fclose(fp);
  // isoR ver. yoshi 20230103
  // cluster_radius = RR;

  wl = 1.1;  // Mass dependent
  cluster_radius_pn = 4.0;
  cluster_radius_pp = 4.0;
  cluster_radius_nn = 4.0;
  alpha_cluster_parameter_a = 0.7;
  alpha_cluster_parameter_b = 3.0;
  maxT_parameter = 3.0;  // Mass and energy dependent
  delT_parameter = 3.0;  // energy dependent
  env_parameter = 1.05;  // Mass and energy dependent

  // G4double aaa;
  // G4double bbb;
  G4double cscs;
  // G4double gsur;
  // G4double gsuriso;
  // G4double gtau;
  // G4double esymm;
  /*
    if((fp=fopen("QMD_nuclpara.csv","r")) == NULL) {
    printf("OPEN FAILED QMD_nuclpara.csv. Use JQMD model. \n");

    // Skyrme-JQMD model
    rho0 = 0.168;     // satulation density
    G4double rpot = 1.0/3.0;

    G4double ebinm = -16.0; // bounding energy [MeV]
    G4double ebin = ebinm * 0.001;

    G4double pfer  = hbc * pow->A13 ( 3./2. *pi*pi * rho0 );

    G4double rmass = 0.938;

    G4double efer  = pfer*pfer / 2. / rmass;

    G4double t3 = 8. / 3. / rpot / pow->powA( rho0 , ( 1.+rpot ) ) * ( efer / 5. - ebin );

    G4double t0 = -16./15. * efer / rho0 - ( 1.+rpot ) * t3 * pow->powA( rho0 , rpot );


    aaa = 3./4. * t0 * rho0;
    bbb = 3./8. * t3 * ( 2.+rpot ) * pow->powA( rho0 , ( 1.+rpot ) );
    esymm = 25 * 0.001; // symetric potential 25 [MeV] -> GeV

    gamm = rpot + 1.0;

    g0 = 0.0;
    g0iso = 0.0;
    gtau0 = 0.0;

    }
  */
  // else
  //{
  //  Skyrme-QMD
  //  Ref. Y. Zhang and Z. Li, Elliptic flow and system size dependence of transition energies at
  //  intermediate energies, Phys.Rev. C74 (2006) 014602. RMF-QMD Ref. Y. Nara, T. Maruyama, H.
  //  Stoecker, Momentum-dependent potential and collective flows within the relativistic quantum
  //  molecular dynamics approach based on relativistic mean-field theory, PRC.

  // G4int iRMF;
  // fscanf(fp,"%d",&iRMF);
  // G4cout << iRMF << G4endl;
  // RMF = false;
  // if (iRMF == 1) RMF = true;
  // char discard[128];
  // fscanf(fp,"%s",discard);
  // G4cout << discard << G4endl;
  /*
    if (RMF)
        {
  fscanf(fp,"%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",&g_sigma,&g_sigma2,&g_sigma3,&m_sigma,&g_omega,&disnum,&m_omega,&disnum,&g_rho,&m_rho,&disnum,&disnum,&g_sigma_bar,&g_omega_bar,&cutoff_s,&cutoff_v,&rho0);
  g_sigma2 = g_sigma2/2.0;
  g_sigma3 = g_sigma3/6.0;
  m_sigma = m_sigma*0.001/hbc;
  m_omega = m_omega*0.001/hbc;
  m_rho = m_rho*0.001/hbc;
  cutoff_s = cutoff_s*0.001;
  cutoff_v = cutoff_v*0.001;

  g_rho_bar = 0.0;
  cutoff_r = cutoff_v;
        }
        else
  */
  //{
  // fscanf(fp,"%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",&disnum,&disnum,&aaa,&bbb,&gamm,&rho0,&cscs,&gsur,&gsuriso,&gtau,&eta,&disnum,&disnum,&disnum);
  // exit(0);

  // SLy4 //
  aaa = -297.8220851;
  bbb = 219.2099946;
  gamm = 1.166666667;
  rho0 = 0.159546;
  cscs = 32;
  gsur = 24.56887245;
  gsuriso = 4.557326788;
  gtau = 9.699351551;
  eta = 1.666666667;
  // SLy4 //

  aaa = aaa * 0.001;
  bbb = bbb * 0.001;
  esymm = cscs * 0.001;
  g0 = gsur / (2 * rho0 * pow->powA(4 * pi * wl, 1.5)) * 0.001;
  g0iso = gsuriso / (rho0 * pow->powA(4 * pi * wl, 1.5)) * 0.001;
  gtau0 = gtau / (pow->powA(rho0, eta) * pow->powA((4.0 * pi * wl), (1.5 * eta))) * 0.001;
  kappas = 0.08;
  //}
  //}
  // fclose(fp);

  /*
    if (RMF)
    {
        G4cout << "-- RMF QMD model parameters --" << G4endl;
        //G4cout << "L width: " << wl << " Cluster radius: " << cluster_radius << " alpha:
    "<<alpha_cluster_parameter_a << ", "<< alpha_cluster_parameter_b <<G4endl; G4cout << "L width: "
    << wl << " alpha: "<<alpha_cluster_parameter_a << ", "<< alpha_cluster_parameter_b <<G4endl;
        G4cout << "gs: " << g_sigma << " gs2: " << g_sigma2 << " gs3: " << g_sigma3 << " m_s: " <<
    m_sigma*hbc << G4endl; G4cout << "gw: " << g_omega << " m_w: " << m_omega*hbc << " gr: " <<
    g_rho << " m_r: " << m_rho*hbc << G4endl; G4cout << "gs_bar: " << g_sigma_bar << " gw_bar: " <<
    g_omega_bar << " cutoff_s: " << cutoff_s << " cutoff_v: " << cutoff_v << G4endl; G4cout <<
    "rho0: " << rho0 << G4endl;
    }
    else
    */
  //{
  // Pauli
  cpw = 1.0 / 2.0 / wl;

  cph = 2.0 * wl / (hbc * hbc);

  cpc = 4.0;

  epsx = -20.0;

  // Local Potenials
  c0 = aaa / (rho0 * pow->powA(4 * pi * wl, 1.5) * 2.0);

  c3 = bbb / (pow->powA(rho0, gamm) * pow->powA((4.0 * pi * wl), (1.5 * gamm)) * (gamm + 1.0));
  // std::cout << c3 << " c3 " << gtau0 << std::endl;
  // gtau0 = 0;
  cs = esymm / (rho0 * pow->powA((4.0 * pi * wl), 1.5) * 2.0);

  G4double ccoul = 0.001439767;
  cl = ccoul / 2.0 * 1;  // Include Coulomb interaction
  // cl = ccoul/2.0 * 0;  // Not Include Coulomb interaction

  // GroundStateNucleus
  cdp = 1.0 / pow->powA((4.0 * pi * wl), 1.5);
  c0p = c0 * 2.0;
  c3p = c3 * (gamm + 1.0);
  csp = cs * 2.0;
  clp = cl * 2.0;

  g0p = g0 * 2.0;
  g0isop = g0iso * 2.0;
  gtau0p = gtau0 * (eta + 1.0);
}

void G4LightIonQMDParameters::SetMassDependentParameters(G4int proj_A, G4int targ_A, G4double Ek)
{
  G4Pow* pow = G4Pow::GetInstance();

  if (proj_A <= 0 || targ_A <= 0) return;
  const G4int totalA = proj_A + targ_A;

  G4double L_targ = 0.037956923701846945 * pow->powA(targ_A, 0.66666667) + 0.8942586065122018;
  G4double L_proj = 0.037956923701846945 * pow->powA(proj_A, 0.66666667) + 0.8942586065122018;
  wl = (targ_A * L_targ + proj_A * L_proj) / totalA;

  G4double mp = 938.2;
  G4double beta150 = pow->powA((2 * mp * 150 + 150 * 150) / ((mp + 150) * (mp + 150)), 0.5);
  if (Ek <= 0.0)
  {
    delT_parameter = 3.0;
  }
  else
  {
    G4double beta = pow->powA((2 * mp * Ek + Ek * Ek) / ((mp + Ek) * (mp + Ek)), 0.5);
    delT_parameter = std::min(beta150 / beta * 2.0, 3.0);
  }

  G4double abar = 0.5 * (targ_A + proj_A);
  G4double a = abar / 44.0;
  G4double e = Ek / 100.0;

  // G4double z = -16.0591256138 - 3.28400732961*a + 32.1246043843*e + 6.56992372872*a*e;
  G4double z =
    -6.271196618842922 - 2.323104394237461 * a + 18.385957075703434 * e + 7.743682415062344 * a * e;
  G4double s = 1.0 / (1.0 + G4Exp(-z));
  maxT_parameter = 1.5 + (3.0642413953979464 - 1.5) * s;

  z = -0.8659042974995534 + 0.8942729766856607 * a + 0.04318927508299091 * e
      - 0.22356823918747623 * a * e;
  s = 1.0 / (1.0 + G4Exp(-z));
  env_parameter = 1.0 + (1.3 - 1.0) * s;

  // wl dependent parameters
  g0 = gsur / (2 * rho0 * pow->powA(4 * pi * wl, 1.5)) * 0.001;
  g0iso = gsuriso / (rho0 * pow->powA(4 * pi * wl, 1.5)) * 0.001;
  gtau0 = gtau / (pow->powA(rho0, eta) * pow->powA(4.0 * pi * wl, 1.5 * eta)) * 0.001;

  cpw = 1.0 / (2.0 * wl);
  cph = 2.0 * wl / (hbc * hbc);

  c0 = aaa / (rho0 * pow->powA(4 * pi * wl, 1.5) * 2.0);
  c3 = bbb / (pow->powA(rho0, gamm) * pow->powA(4.0 * pi * wl, 1.5 * gamm) * (gamm + 1.0));
  cs = esymm / (rho0 * pow->powA(4.0 * pi * wl, 1.5) * 2.0);

  cdp = 1.0 / pow->powA(4.0 * pi * wl, 1.5);
  c0p = c0 * 2.0;
  c3p = c3 * (gamm + 1.0);
  csp = cs * 2.0;
  clp = cl * 2.0;

  g0p = g0 * 2.0;
  g0isop = g0iso * 2.0;
  gtau0p = gtau0 * (eta + 1.0);
}
