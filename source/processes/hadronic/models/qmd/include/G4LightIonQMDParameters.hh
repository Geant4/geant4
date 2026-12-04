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
//      File name:    G4LightIonQMDParameters.hh
//      Author: Koi, Tatsumi (tkoi@slac.stanford.edu)
//      Creation date: 12 May 2007
//      Modification
//      Author: Akihiro Haga
//      Jan. 2 2022
// -----------------------------------------------------------------------------

#ifndef G4LIGHTIONQMDPARAMETERS_HH
#define G4LIGHTIONQMDPARAMETERS_HH

#include "globals.hh"

class G4LightIonQMDParameters
{
    static G4ThreadLocal G4LightIonQMDParameters* parameters;

    G4LightIonQMDParameters();

  public:

    ~G4LightIonQMDParameters() = default;
    static G4LightIonQMDParameters* GetInstance()
    {
      if (parameters == nullptr) parameters = new G4LightIonQMDParameters();
      return parameters;
    }

    void SetMassDependentParameters(G4int proj_A, G4int targ_A, G4double Ek);  // A.H. 20260415

    // GroundStateNucleus
    G4double Get_wl() const { return wl; }
    G4double Get_cl() const { return cl; }
    G4double Get_hbc() const { return hbc; }
    G4double Get_rho0() const { return rho0; }
    G4double Get_gamm() const { return gamm; }
    G4double Get_cpw() const { return cpw; }
    G4double Get_cph() const { return cph; }
    G4double Get_epsx() const { return epsx; }
    G4double Get_cpc() const { return cpc; }
    G4double Get_cs() const { return cs; }
    G4double Get_c0() const { return c0; }
    G4double Get_c0p() const { return c0p; }
    G4double Get_clp() const { return clp; }
    G4double Get_c3() const { return c3; }
    G4double Get_c3p() const { return c3p; }
    G4double Get_csp() const { return csp; }
    G4double Get_cdp() const { return cdp; }

    G4double Get_g0p() const { return g0p; }
    G4double Get_g0isop() const { return g0isop; }
    G4double Get_gtau0p() const { return gtau0p; }

    G4double Get_eta() const { return eta; }
    G4double Get_kappas() const { return kappas; }
    G4double Get_g0() const { return g0; }
    G4double Get_g0iso() const { return g0iso; }
    G4double Get_gtau0() const { return gtau0; }

    // as a sensitive parameter
    // isoR ver. yoshi 20230103
    // G4double Get_cluster_radius() { return cluster_radius; };
    G4double Get_cluster_radius_pn() const { return cluster_radius_pn; }
    G4double Get_cluster_radius_pp() const { return cluster_radius_pp; }
    G4double Get_cluster_radius_nn() const { return cluster_radius_nn; }
    G4double Get_alpha_cluster_parameter_a() const { return alpha_cluster_parameter_a; }
    G4double Get_alpha_cluster_parameter_b() const { return alpha_cluster_parameter_b; }
    G4double Get_maxT_parameter() const { return maxT_parameter; }
    G4double Get_delT_parameter() const { return delT_parameter; }
    G4double Get_env_parameter() const { return env_parameter; }
    // RMF model
    G4double Get_cutoff_s() const { return cutoff_s; }
    G4double Get_g_sigma() const { return g_sigma; }
    G4double Get_g_sigma2() const { return g_sigma2; }
    G4double Get_g_sigma3() const { return g_sigma3; }
    G4double Get_g_sigma_bar() const { return g_sigma_bar; }
    G4double Get_m_sigma() const { return m_sigma; }
    G4double Get_cutoff_v() const { return cutoff_v; }
    G4double Get_g_omega() const { return g_omega; }
    G4double Get_g_omega_bar() const { return g_omega_bar; }
    G4double Get_m_omega() const { return m_omega; }

    G4double Get_cutoff_r() const { return cutoff_r; }
    G4double Get_g_rho() const { return g_rho; }
    G4double Get_g_rho_bar() const { return g_rho_bar; }
    G4double Get_m_rho() const { return m_rho; }

    G4bool Get_RMF() const { return RMF; }

  protected:

    G4double wl;
    G4double cl;
    G4double hbc;
    G4double rho0;
    G4double gamm;

    // as a sensitive parameter
    // isoR ver. yoshi 20230103
    // G4double cluster_radius;
    G4double cluster_radius_pn;
    G4double cluster_radius_pp;
    G4double cluster_radius_nn;
    G4double alpha_cluster_parameter_a;
    G4double alpha_cluster_parameter_b;
    G4double maxT_parameter;
    G4double delT_parameter;
    G4double env_parameter;
    /*
          G4double rho0;
          G4double t0;

          G4double aaa;

    */
    // Skyrme-QMD
    G4double gtau0;
    G4double g0;
    G4double g0iso;
    G4double eta;
    G4double kappas;

    G4double g0p;
    G4double g0isop;
    G4double gtau0p;
    // MeanField
    G4double c0, c3, cs;

    // GroundStateNucleus
    G4double cpw;
    G4double cph;
    G4double epsx;
    G4double cpc;
    G4double c0p, clp, c3p, csp, cdp;

    G4bool RMF{false};
    // RMF-QMD
    G4double cutoff_s{0.0};
    G4double g_sigma{0.0};
    G4double g_sigma2{0.0};
    G4double g_sigma3{0.0};
    G4double g_sigma_bar{0.0};
    G4double m_sigma{0.0};
    G4double cutoff_v{0.0};
    G4double g_omega{0.0};
    G4double g_omega_bar{0.0};
    G4double m_omega{0.0};

    G4double cutoff_r{0.0};
    G4double g_rho{0.0};
    G4double g_rho_bar{0.0};
    G4double m_rho{0.0};

  private:

    // void UpdateWlDependentParameters();

    G4double aaa;
    G4double bbb;
    G4double gsur;
    G4double gsuriso;
    G4double gtau;
    G4double esymm;
};

#endif
