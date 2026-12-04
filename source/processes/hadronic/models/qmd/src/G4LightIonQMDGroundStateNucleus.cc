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
// 081024 G4NucleiPropertiesTable:: to G4NucleiProperties::
//
#include "G4LightIonQMDGroundStateNucleus.hh"

#include "G4Exp.hh"
#include "G4Neutron.hh"
#include "G4NucleiProperties.hh"
#include "G4PhysicalConstants.hh"
#include "G4Pow.hh"
#include "G4Proton.hh"
#include "Randomize.hh"

#include <cmath>

G4LightIonQMDGroundStateNucleus::G4LightIonQMDGroundStateNucleus(G4int z, G4int a)
  : maxTrial(1000),
    r00(1.124)  // radius parameter for Woods-Saxon [fm]
    ,
    r01(0.5)  // radius parameter for Woods-Saxon
    ,
    saa(0.2)  // diffuse parameter for initial Woods-Saxon shape
    ,
    rada(0.9)  // cutoff parameter
    ,
    radb(0.3)  // cutoff parameter
    ,
    dsam(1.5)  // minimum distance for same particle [fm]
    ,
    ddif(1.0)  // minimum distance for different particle
    ,
    edepth(0.0),
    epse(0.00001)  // torelance for energy in [GeV]
    ,
    meanfield(nullptr)
{
  // clock_t start0 = clock();
  // std::cout << " G4LightIonQMDGroundStateNucleus( G4int z , G4int a ) Begin " << z << " " << a <<
  // std::endl;
  dsam2 = dsam * dsam;
  ddif2 = ddif * ddif;

  G4LightIonQMDParameters* parameters = G4LightIonQMDParameters::GetInstance();

  hbc = parameters->Get_hbc();
  gamm = parameters->Get_gamm();
  cpw = parameters->Get_cpw();
  // cpw = 1.0 / 2.0 / wl;
  cph = parameters->Get_cph();
  // cph = 2.0 * wl / (hbc*hbc);
  epsx = parameters->Get_epsx();
  cpc = parameters->Get_cpc();

  cdp = parameters->Get_cdp();
  // cdp = 1.0 / pow->powA ( ( 4.0 * pi * wl ) , 1.5 );
  c0p = parameters->Get_c0p();
  // c0p = c0 * 2.0;
  // c3p = parameters->Get_c3p();
  // csp = parameters->Get_csp();
  clp = parameters->Get_clp();

  alpha_cluster_parameter_a = parameters->Get_alpha_cluster_parameter_a();
  alpha_cluster_parameter_b = parameters->Get_alpha_cluster_parameter_b();

  // Following 10 lines should be here, right before the line 90.
  // Otherwise, mass number cannot be conserved if the projectile or
  // the target are nucleons.
  // Nucleon primary or target case;
  if (z == 1 && a == 1)
  {  // Hydrogen  Case or proton primary
    SetParticipant(
      new G4QMDParticipant(G4Proton::Proton(), G4ThreeVector(0.0), G4ThreeVector(0.0)));
    ebini = 0.0;
    return;
  }
  else if (z == 0 && a == 1)
  {  // Neutron primary
    SetParticipant(
      new G4QMDParticipant(G4Neutron::Neutron(), G4ThreeVector(0.0), G4ThreeVector(0.0)));
    ebini = 0.0;
    return;
  }

  // edepth = 0.0;
  for (int i = 0; i < a; ++i)
  {
    G4ParticleDefinition* pd;

    if (i < z)
    {
      pd = G4Proton::Proton();
    }
    else
    {
      pd = G4Neutron::Neutron();
    }

    G4ThreeVector p(0.0);
    G4ThreeVector r(0.0);
    G4QMDParticipant* aParticipant = new G4QMDParticipant(pd, p, r);
    SetParticipant(aParticipant);
    // G4cout << "GNucl " << i << G4endl;
  }

  G4double radious = r00 * G4Pow::GetInstance()->A13(double(GetMassNumber()));

  rt00 = radious - r01;
  // radm = radious - rada * ( gamm - 1.0 ) + radb;
  radm = radious;  // JQMD, Skyrme, RMF
  rmax = 1.0 / (1.0 + G4Exp(-rt00 / saa));
  // G4cout << "GNucl " << radm << " rmax " << rmax << " radious " << radious << G4endl;
  // exit(0);
  // maxTrial = 1000;

  meanfield = new G4LightIonQMDMeanField();

  // clock_t mid0 = clock();
  // std::cout << "packNucleonsMid:" << (double)(mid0-start0) / CLOCKS_PER_SEC << "sec. " <<
  // std::endl;
  meanfield->SetSystem(this);
  // clock_t mid1 = clock();
  // std::cout << "packNucleonsMean:" << (double)(mid1-mid0) / CLOCKS_PER_SEC << "sec. " <<
  // std::endl; std::cout << "G4LightIonQMDGroundStateNucleus( G4int z , G4int a ) packNucleons
  // Begin ( z , a ) ( " << z << ", " << a << " )" << std::endl; clock_t start = clock();
  packNucleons();
  // clock_t end = clock();
  // std::cout << "packNucleons:" << (double)(end-start) / CLOCKS_PER_SEC << "sec. " << std::endl;

  // std::cout << "G4LightIonQMDGroundStateNucleus( G4int z , G4int a ) packNucleons End" <<
  // std::endl;

  delete meanfield;
}

void G4LightIonQMDGroundStateNucleus::packNucleons()
{
  // clock_t start = clock();
  // std::cout << "G4LightIonQMDGroundStateNucleus::packNucleons" << std::endl;
  G4double energy_QMD = 0.0;  // A.H.
  G4int Nucle_Z = GetAtomicNumber();  // A.H.
  G4int Nucle_A = GetMassNumber();  // A.H.

  ebini = -G4NucleiProperties::GetBindingEnergy(Nucle_A, Nucle_Z) / Nucle_A;

  G4double ebin00 = ebini * 0.001;

  G4double ebin0 = 0.0;
  G4double ebin1 = 0.0;

  if (GetMassNumber() != 4)
  {
    ebin0 = (ebini - 1.5) * 0.001;
    ebin1 = (ebini + 1.5) * 0.001;
  }
  else
  {
    ebin0 = (ebini - 1.5) * 0.001;
    ebin1 = (ebini + 1.5) * 0.001;
  }

  G4int n0Try = 0;
  G4bool isThisOK = false;
  while (n0Try < maxTrial)  // Loop checking, 11.03.2015, T. Koi
  {
    ++n0Try;

    //    Sampling Position

    // std::cout << "TKDB Sampling Nucleus " << n0Try << std::endl;

    G4bool areThesePsOK = false;
    G4int npTry = 0;
    while (npTry < maxTrial)  // Loop checking, 11.03.2015, T. Koi
    {
      // std::cout << "TKDB Sampling Position npTry " << npTry << std::endl;
      // if( (alpha_cluster_parameter_a > 0.2) && ((Nucle_Z == 6 && Nucle_A == 12) || (Nucle_Z == 8
      // && Nucle_A == 16))) if( alpha_cluster_parameter_a > 0.2 && Nucle_A < 21 )
      if (alpha_cluster_parameter_a > 0.2 && (Nucle_A - Nucle_Z) < 31 && Nucle_Z < 31)
      // if( alpha_cluster_parameter_a < 0.0 )
      {
        // std::cout << "alpha cluster " << Nucle_Z << " ," << Nucle_A <<std::endl;
        // npTry++;
        // G4int i = 0;
        if (samplingPosition_cluster(Nucle_Z, Nucle_A))
        {
          // G4double rsquare = meanfield->CalDensityProfile();
          // G4cout << "R-square " << std::sqrt(rsquare) << G4endl;
          areThesePsOK = true;
          break;
          // exit(0);
          /*
          //std::cout << "packNucleons samplingPosition 0 succeed " << std::endl;
          for ( i = 1 ; i < GetMassNumber() ; i++ )
          {
          //std::cout << "packNucleons samplingPosition " << i  << " trying " << std::endl;
          if ( !( samplingPosition_cluster( Nucle_Z, Nucle_A ) ) )
          {
          //std::cout << "packNucleons samplingPosition " << i << " failed" << std::endl;
          break;
          }
          }
          if ( i == GetMassNumber() )
          {
          //std::cout << "packNucleons samplingPosition all scucceed " << std::endl;
          areThesePsOK = true;
          break;
          }
          */
        }
      }
      else
      {
        ++npTry;
        G4int i = 0;
        if (samplingPosition(i))
        {
          // std::cout << "packNucleons samplingPosition 0 succeed " << std::endl;
          for (i = 1; i < Nucle_A; ++i)
          {
            // std::cout << "packNucleons samplingPosition " << i  << " trying " << std::endl;
            if (!(samplingPosition(i)))
            {
              // std::cout << "packNucleons samplingPosition " << i << " failed" << std::endl;
              break;
            }
          }
          if (i == Nucle_A)
          {
            // std::cout << "packNucleons samplingPosition all scucceed " << std::endl;
            areThesePsOK = true;
            break;
          }
        }
      }
    }
    if (areThesePsOK == false) continue;

    // for (G4int ji = 0 ; ji < Nucle_A ; ++ji )
    //  {
    //      G4ThreeVector p0 = GetParticipant( ji )->GetMomentum();
    //      G4ThreeVector r0 = GetParticipant( ji )->GetPosition();
    //      G4String particlename = GetParticipant( ji )->GetDefinition()->GetParticleName();
    //      //ofs << ccount << "," << ji << "," << particlename << "," << r0.x() << "," << r0.y() <<
    //      "," << r0.z() << "," << p0.x() << "," << p0.y() << "," << p0.z() << endl;
    //  }
    // std::cout << "TKDB Sampling Position End" << std::endl;

    //    Calculate Two-body quantities
    // clock_t mid000 = clock();
    // std::cout << "Nucleus sampling mid000 " << (double)(mid000-start) / CLOCKS_PER_SEC << "sec. "
    // << std::endl;
    meanfield->Cal2BodyQuantities();
    // clock_t mid00 = clock();
    // std::cout << "Nucleus sampling mid00 " << (double)(mid00-mid000) / CLOCKS_PER_SEC << "sec. "
    // << std::endl;
    std::vector<G4double> rho_a(Nucle_A, 0.0);
    rho_l.resize(Nucle_A, 0.0);
    d_pot.resize(Nucle_A, 0.0);
    G4int j;
    for (G4int i = 0; i < Nucle_A; ++i)
    {
      G4double rhoa = 0.0;
      for (j = 0; j < Nucle_A; ++j)
      {
        // rho_a[ i ] += meanfield->GetRHA( j , i );
        rhoa += meanfield->GetRHA(j, i);
        // G4int k = 0;
        // if ( participants[j]->GetDefinition() != participants[i]->GetDefinition() )
        //{
        //    k = 1;
        // }

        // rho_s[ i ] += meanfield->GetRHA( j , i )*( 1.0 - 2.0 * k ); // OK?
        // rho_c[ i ] += meanfield->GetRHE( j , i );
      }
      rho_l[i] = cdp * (rhoa + 1.0);
    }

    // for ( G4int i = 0 ; i < Nucle_A ; ++i )
    //{
    // rho_l[i] = cdp * ( rho_a[i] + 1.0 );
    // }

    // Sampling Momentum

    // std::cout << "TKDB Sampling Momentum " << std::endl;

    phase_g.clear();
    phase_g.resize(Nucle_A, 0.0);

    // std::cout << "TKDB Sampling Momentum 1st " << std::endl;
    G4bool isThis1stMOK = false;
    G4int nmTry = 0;
    while (nmTry < maxTrial)  // Loop checking, 11.03.2015, T. Koi
    {
      ++nmTry;
      // std::cout << "TKDB Sampling Momentum 1st " << nmTry << std::endl;
      G4int i = 0;
      if (samplingMomentum(i))
      {
        isThis1stMOK = true;
        break;
      }
    }
    if (isThis1stMOK == false) continue;

    // std::cout << "TKDB Sampling Momentum 2nd so on" << std::endl;

    G4bool areTheseMsOK = true;
    nmTry = 0;
    while (nmTry < maxTrial)  // Loop checking, 11.03.2015, T. Koi
    {
      ++nmTry;
      // std::cout << "TKDB Sampling Momentum 2nd so on" << nmTry << std::endl;
      G4int i = 0;
      for (i = 1; i < Nucle_A; ++i)
      {
        // std::cout << "TKDB packNucleons samplingMomentum try " << i << std::endl;
        if (!(samplingMomentum(i)))
        {
          // std::cout << "TKDB packNucleons samplingMomentum " << i << " failed" << std::endl;
          areTheseMsOK = false;
          break;
        }
        // std::cout << "TKDB packNucleons samplingMomentum try " << i << std::endl;
      }
      if (i == Nucle_A)
      {
        areTheseMsOK = true;
      }

      break;
    }
    if (areTheseMsOK == false) continue;

    // Kill Angluar Momentum

    // std::cout << "TKDB Sampling Kill Angluar Momentum " << std::endl;
    killCMMotionAndAngularM();

    // Check Binding Energy

    // clock_t mid0 = clock();
    // std::cout << "Nucleus sampling mid" << (double)(mid0-start) / CLOCKS_PER_SEC << "sec. " <<
    // std::endl; std::cout << "packNucleons Check Binding Energy Begin " << std::endl; G4cout <<
    // "*****" << G4endl;
    meanfield->Cal2BodyQuantities();
    G4double etotal = meanfield->GetTotalEnergy();
    G4double totalmass = Nucle_Z * 0.938272 + (Nucle_A - Nucle_Z) * 0.939565;
    // G4cout << "*****" << G4endl;

    G4double ebinal = (etotal - totalmass) / double(GetMassNumber());
    // std::cout << "TKDB Sampling Nucleus " << n0Try << " egap " << (ebinal*1000-ebini) <<
    // std::endl;
    if (ebinal < ebin0 || ebinal > ebin1)
    {
      // std::cout << "packNucleons Check Binding Energy End = False " << ebinal << std::endl;
      continue;
    }

    // std::cout << "packNucleons Check Binding Energy End = OK " << std::endl;

    // clock_t mid = clock();
    // std::cout << "Nucleus sampling mid" << (double)(mid-start) / CLOCKS_PER_SEC << "sec. " <<
    // std::endl;
    // Energy Adujstment
    const G4double energyDifference = ebinal * 1000 - ebini;
    const G4double fas = energyDifference >= 0.0 ? 1.0 : -1.0;
    G4double dtc = 0.5;
    G4double frg = 0.1 * fas;
    G4double rdf0 = 0.5;

    G4double edif0 = ebinal - ebin00;
    G4double cfrc = 0.0;
    if (0 < edif0)
    {
      cfrc = frg;
    }
    else
    {
      cfrc = -frg;
    }

    G4int ifrc = 1;

    G4int neaTry = 0;

    G4bool isThisEAOK = false;
    while (neaTry < maxTrial)  // Loop checking, 11.03.2015, T. Koi
    {
      ++neaTry;

      G4double edif = ebinal - ebin00;
      // std::cout << "TKDB edif " << edif << " " << neaTry  << std::endl;
      // std::cout << "TKDB edif " << edif << " " << ebinal << " " << ebin00 << std::endl;
      if (std::abs(edif) < epse)
      {
        isThisEAOK = true;
        // std::cout << "isThisEAOK " << isThisEAOK << std::endl;
        break;
      }

      G4int jfrc = 0;
      if (edif < 0.0)
      {
        jfrc = 1;
      }
      else
      {
        jfrc = -1;
      }

      if (jfrc != ifrc)
      {
        cfrc = -rdf0 * cfrc;
        dtc = rdf0 * dtc;
      }

      if (jfrc == ifrc && std::abs(edif0) < std::abs(edif))
      {
        cfrc = -rdf0 * cfrc;
        dtc = rdf0 * dtc;
      }

      ifrc = jfrc;
      edif0 = edif;

      meanfield->CalGraduate();

      for (int i = 0; i < Nucle_A; ++i)
      {
        G4ThreeVector ri = participants[i]->GetPosition();
        G4ThreeVector p_i = participants[i]->GetMomentum();

        ri += dtc * (meanfield->GetFFr(i) - cfrc * (meanfield->GetFFp(i)));
        p_i += dtc * (meanfield->GetFFp(i) + cfrc * (meanfield->GetFFr(i)));

        participants[i]->SetPosition(ri);
        participants[i]->SetMomentum(p_i);
      }

      // ekinal = 0.0;
      etotal = 0.0;

      meanfield->Cal2BodyQuantities();
      etotal = meanfield->GetTotalEnergy();

      // ebinal = ( totalPotentialE + ekinal ) / double ( GetMassNumber() );
      energy_QMD = (etotal - totalmass) / double(GetMassNumber());
      ebinal = energy_QMD;
      // energy_QMD = ebinal;
      // std::cout << "dtc: " << dtc << " ebini = "<< ebinal << " energy_QMD = "<< energy_QMD*1000
      // << std::endl;
    }
    // std::cout << "isThisEAOK " << isThisEAOK << std::endl;
    if (isThisEAOK == false) continue;

    isThisOK = true;
    // std::cout << "try: " << n0Try << " ebini = "<< ebini << " energy_QMD = "<< energy_QMD*1000 <<
    // std::endl;
    // std::cout << "isThisOK " << isThisOK << std::endl;

    // clock_t end0 = clock();
    // std::cout << "Nucleus energy tune " << (double)(end0-mid) / CLOCKS_PER_SEC << "sec. " <<
    // std::endl;
    break;
  }

  if (isThisOK == false)
  {
    // std::cout << "try: " << n0Try << " ebini = "<< ebini << " energy_QMD = "<< energy_QMD*1000 <<
    // std::endl;
    G4cout << "GroundStateNucleus state cannot be created. Try again with another parameters."
           << G4endl;
  }
  /*
          G4double rsquare = meanfield->CalDensityProfile();
          G4cout << "try " << n0Try <<" R-square " << std::sqrt(rsquare) << G4endl;
          ofs << n0Try << "," << std::sqrt(rsquare) << "," << checkBE << endl;
      } // ncheck
      exit(0); // ncheck
  */
  // clock_t end = clock();
  // std::cout << "packNucleons End" << (double)(end-start) / CLOCKS_PER_SEC << "sec. " <<
  // std::endl;
  return;
}

G4bool G4LightIonQMDGroundStateNucleus::samplingPosition(G4int i)
{
  G4bool result = false;

  G4int nTry = 0;

  while (nTry < maxTrial)  // Loop checking, 11.03.2015, T. Koi
  {
    // std::cout << "samplingPosition i th particle, nTtry " << i << " " << nTry << std::endl;

    G4double rwod = -1.0;
    G4double rrr = 0.0;

    G4double rx = 0.0;
    G4double ry = 0.0;
    G4double rz = 0.0;

    G4int icounter = 0;
    G4int icounter_max = 1024;
    while (G4UniformRand() * rmax > rwod)  // Loop checking, 11.03.2015, T. Koi
    {
      ++icounter;
      if (icounter > icounter_max)
      {
        G4cout << "Loop-counter exceeded the threshold value at " << __LINE__ << "th line of "
               << __FILE__ << "." << G4endl;
        break;
      }

      G4double rsqr = 10.0;
      G4int jcounter = 0;
      G4int jcounter_max = 1024;
      while (rsqr > 1.0)  // Loop checking, 11.03.2015, T. Koi
      {
        ++jcounter;
        if (jcounter > jcounter_max)
        {
          G4cout << "Loop-counter exceeded the threshold value at " << __LINE__ << "th line of "
                 << __FILE__ << "." << G4endl;
          break;
        }
        rx = 1.0 - 2.0 * G4UniformRand();
        ry = 1.0 - 2.0 * G4UniformRand();
        rz = 1.0 - 2.0 * G4UniformRand();
        rsqr = rx * rx + ry * ry + rz * rz;
      }
      rrr = radm * std::sqrt(rsqr);
      rwod = 1.0 / (1.0 + G4Exp((rrr - rt00) / saa));
    }

    participants[i]->SetPosition(G4ThreeVector(rx, ry, rz) * radm);

    if (i == 0)
    {
      result = true;
      return result;
    }

    //    i > 1 ( Second Particle or later )
    //    Check Distance to others

    G4bool isThisOK = true;
    for (G4int j = 0; j < i; ++j)
    {
      G4double r2 = participants[j]->GetPosition().diff2(participants[i]->GetPosition());
      G4double dmin2 = 0.0;

      if (participants[j]->GetDefinition() == participants[i]->GetDefinition())
      {
        dmin2 = dsam2;
      }
      else
      {
        dmin2 = ddif2;
      }

      // std::cout << "distance between j and i " << j << " " << i << " " << r2 << " " << dmin2 <<
      // std::endl;
      if (r2 < dmin2)
      {
        isThisOK = false;
        break;
      }
    }

    if (isThisOK == true)
    {
      result = true;
      return result;
    }

    ++nTry;
  }

  // Here return "false"
  return result;
}

G4bool G4LightIonQMDGroundStateNucleus::samplingMomentum(G4int i)
{
  // std::cout << "TKDB samplingMomentum for " << i << " " << rho_l[i] << std::endl;

  G4bool result = false;

  G4double pfm = hbc * G4Pow::GetInstance()->A13((3.0 / 2.0 * pi * pi * rho_l[i]));

  if (10 < GetMassNumber() && -5.5 < ebini)
  {
    pfm = pfm * (1.0 + 0.2 * std::sqrt(std::abs(8.0 + ebini) / 8.0));
  }

  // std::cout << "TKDB samplingMomentum pfm " << pfm << std::endl;

  std::vector<G4double> phase;
  phase.resize(i + 1);  // i start from 0
                        // std::cout << "TKDB samplingMomentum pfm " << pfm << std::endl;
  G4int ntry = 0;
  // 710
  while (ntry < maxTrial)  // Loop checking, 11.03.2015, T. Koi
  {
    // std::cout << " TKDB ntry " << ntry << std::endl;
    ++ntry;

    G4int tkdb_i = 0;
    // 700
    // while ( ke + d_pot [i] > edepth ) // Loop checking, 11.03.2015, T. Koi

    // while ( ke  > edepth ) // Loop checking, 11.03.2015, T. Koi
    //{
    //    icounter++;
    //    if ( icounter > icounter_max ) {
    //  G4cout << "Loop-counter exceeded the threshold value at " << __LINE__ << "th line of " <<
    //  __FILE__ << "." << G4endl;
    //      break;
    //   }

    G4double psqr = 10.0;
    G4double px = 0.0;
    G4double py = 0.0;
    G4double pz = 0.0;

    G4int jcounter = 0;
    G4int jcounter_max = 1024;
    while (psqr > 1.0)  // Loop checking, 11.03.2015, T. Koi
    {
      ++jcounter;
      if (jcounter > jcounter_max)
      {
        G4cout << "Loop-counter exceeded the threshold value at " << __LINE__ << "th line of "
               << __FILE__ << "." << G4endl;
        break;
      }
      px = 1.0 - 2.0 * G4UniformRand();
      py = 1.0 - 2.0 * G4UniformRand();
      pz = 1.0 - 2.0 * G4UniformRand();

      psqr = px * px + py * py + pz * pz;
    }

    G4ThreeVector p(px, py, pz);
    p = pfm * p;
    participants[i]->SetMomentum(p);
    G4LorentzVector p4 = participants[i]->Get4Momentum();
    // ke = p4.e() - p4.restMass();
    // ke = participants[i]->GetKineticEnergy();
    // ke = participants[i]->GetKineticEnergy()+participants[i]->GetMass();
    // ke = ke*ke + 2.0*participants[i]->GetMass()*d_pot[i];
    // ke = std::sqrt( ke ) - participants[i]->GetMass();
    // std::cout << "TKDB ke " << ke << " " << meanfield->GetSingleEnergy(i) -
    // participants[i]->GetMass() << std::endl; ke = meanfield->GetSingleEnergy(i);
    ++tkdb_i;
    if (tkdb_i > maxTrial) return result;  // return false

    //}

    // std::cout << "TKDB ke d_pot[i] " << ke << " " << d_pot[i] << std::endl;

    if (i == 0)
    {
      result = true;
      return result;
    }

    G4bool isThisOK = true;

    // Check Pauli principle

    phase[i] = 0.0;

    // std::cout << "TKDB Check Pauli Principle " << i << std::endl;

    for (G4int j = 0; j < i; ++j)
    {
      phase[j] = 0.0;
      // std::cout << "TKDB Check Pauli Principle  i , j " << i << " , " << j << std::endl;
      G4double expa = 0.0;
      if (participants[j]->GetDefinition() == participants[i]->GetDefinition())
      {
        expa = -meanfield->GetRR2(i, j) * cpw;

        if (expa > epsx)
        {
          G4ThreeVector p_i = participants[i]->GetMomentum();
          G4ThreeVector pj = participants[j]->GetMomentum();
          G4double dist2_p = p_i.diff2(pj);

          dist2_p = dist2_p * cph;
          expa = expa - dist2_p;

          if (expa > epsx)
          {
            phase[j] = G4Exp(expa);

            if (phase[j] * cpc > 0.2)
            {
              /*
                       G4cout << "TKDB Check Pauli Principle A i , j " << i << " , " << j << G4endl;
                       G4cout << "TKDB Check Pauli Principle phase[j] " << phase[j] << G4endl;
                       G4cout << "TKDB Check Pauli Principle phase[j]*cpc > 0.2 " << phase[j]*cpc <<
                 G4endl;
              */
              isThisOK = false;
              break;
            }
            if ((phase_g[j] + phase[j]) * cpc > 0.5)
            {
              /*
                       G4cout << "TKDB Check Pauli Principle B i , j " << i << " , " << j << G4endl;
                       G4cout << "TKDB Check Pauli Principle B phase_g[j] " << phase_g[j] << G4endl;
                       G4cout << "TKDB Check Pauli Principle B phase[j] " << phase[j] << G4endl;
                       G4cout << "TKDB Check Pauli Principle B phase_g[j] + phase[j] ) * cpc > 0.5
                 " <<  ( phase_g[j] + phase[j] ) * cpc << G4endl;
              */
              isThisOK = false;
              break;
            }

            phase[i] += phase[j];
            if (phase[i] * cpc > 0.3)
            {
              /*
                       G4cout << "TKDB Check Pauli Principle C i , j " << i << " , " << j << G4endl;
                       G4cout << "TKDB Check Pauli Principle C phase[i] " << phase[i] << G4endl;
                       G4cout << "TKDB Check Pauli Principle C phase[i] * cpc > 0.3 " <<  phase[i] *
                 cpc << G4endl;
              */
              isThisOK = false;
              break;
            }

            // std::cout << "TKDB Check Pauli Principle OK i , j " << i << " , " << j << std::endl;
          }
          else
          {
            // std::cout << "TKDB Check Pauli Principle OK i , j " << i << " , " << j << std::endl;
          }
        }
        else
        {
          // std::cout << "TKDB Check Pauli Principle OK i , j " << i << " , " << j << std::endl;
        }
      }
      else
      {
        // std::cout << "TKDB Check Pauli Principle OK i , j " << i << " , " << j << std::endl;
      }
    }

    if (isThisOK == true)
    {
      phase_g[i] = phase[i];

      for (int j = 0; j < i; ++j)
      {
        phase_g[j] += phase[j];
      }

      result = true;
      return result;
    }
  }

  return result;
}

void G4LightIonQMDGroundStateNucleus::killCMMotionAndAngularM()
{
  //   CalEnergyAndAngularMomentumInCM();

  // std::vector< G4ThreeVector > p ( GetMassNumber() , 0.0 );
  // std::vector< G4ThreeVector > r ( GetMassNumber() , 0.0 );

  // Move to cm system

  G4ThreeVector pcm_tmp(0.0);
  G4ThreeVector rcm_tmp(0.0);
  G4double sumMass = 0.0;

  for (G4int i = 0; i < GetMassNumber(); ++i)
  {
    pcm_tmp += participants[i]->GetMomentum();
    rcm_tmp += participants[i]->GetPosition() * participants[i]->GetMass();
    sumMass += participants[i]->GetMass();
  }

  pcm_tmp = pcm_tmp / GetMassNumber();
  rcm_tmp = rcm_tmp / sumMass;

  for (G4int i = 0; i < GetMassNumber(); ++i)
  {
    participants[i]->SetMomentum(participants[i]->GetMomentum() - pcm_tmp);
    participants[i]->SetPosition(participants[i]->GetPosition() - rcm_tmp);
  }

  // kill the angular momentum

  G4ThreeVector ll(0.0);
  for (G4int i = 0; i < GetMassNumber(); ++i)
  {
    ll += participants[i]->GetPosition().cross(participants[i]->GetMomentum());
  }

  G4double rr[3][3];
  G4double ss[3][3];
  for (G4int i = 0; i < 3; ++i)
  {
    for (G4int j = 0; j < 3; ++j)
    {
      rr[i][j] = 0.0;

      if (i == j)
      {
        ss[i][j] = 1.0;
      }
      else
      {
        ss[i][j] = 0.0;
      }
    }
  }

  for (G4int i = 0; i < GetMassNumber(); ++i)
  {
    G4ThreeVector r = participants[i]->GetPosition();
    rr[0][0] += r.y() * r.y() + r.z() * r.z();
    rr[1][0] += -r.y() * r.x();
    rr[2][0] += -r.z() * r.x();
    rr[0][1] += -r.x() * r.y();
    rr[1][1] += r.z() * r.z() + r.x() * r.x();
    rr[2][1] += -r.z() * r.y();
    rr[2][0] += -r.x() * r.z();
    rr[2][1] += -r.y() * r.z();
    rr[2][2] += r.x() * r.x() + r.y() * r.y();
  }

  for (G4int i = 0; i < 3; ++i)
  {
    G4double x = rr[i][i];
    for (G4int j = 0; j < 3; ++j)
    {
      rr[i][j] = rr[i][j] / x;
      ss[i][j] = ss[i][j] / x;
    }
    for (G4int j = 0; j < 3; ++j)
    {
      if (j != i)
      {
        G4double y = rr[j][i];
        for (G4int k = 0; k < 3; ++k)
        {
          rr[j][k] += -y * rr[i][k];
          ss[j][k] += -y * ss[i][k];
        }
      }
    }
  }

  G4double opl[3];
  G4double rll[3];

  rll[0] = ll.x();
  rll[1] = ll.y();
  rll[2] = ll.z();

  for (G4int i = 0; i < 3; ++i)
  {
    opl[i] = 0.0;

    for (G4int j = 0; j < 3; ++j)
    {
      opl[i] += ss[i][j] * rll[j];
    }
  }

  for (G4int i = 0; i < GetMassNumber(); ++i)
  {
    G4ThreeVector p_i = participants[i]->GetMomentum();
    G4ThreeVector ri = participants[i]->GetPosition();
    G4ThreeVector opl_v(opl[0], opl[1], opl[2]);

    p_i += ri.cross(opl_v);

    participants[i]->SetMomentum(p_i);
  }
}

G4bool G4LightIonQMDGroundStateNucleus::samplingPosition_cluster(G4int z, G4int a)
{
  constexpr G4int maxcluster = 20;
  std::vector<G4ThreeVector> sub_x(maxcluster);
  // G4cout << "Loop-counter " << G4UniformRand() << " " << G4UniformRand() <<G4endl;
  // exit(0);

  // G4double sbfac = alpha_cluster_parameter_b - 0.1 + 0.2*G4UniformRand();
  G4double sbfac = alpha_cluster_parameter_b;

  sub_x[0] = sbfac * G4ThreeVector(1.0, 1.0, 1.0) / std::sqrt(8.0);
  sub_x[1] = sbfac * G4ThreeVector(-1.0, -1.0, 1.0) / std::sqrt(8.0);
  sub_x[2] = sbfac * G4ThreeVector(1.0, -1.0, -1.0) / std::sqrt(8.0);
  sub_x[3] = sbfac * G4ThreeVector(-1.0, 1.0, -1.0) / std::sqrt(8.0);

  sub_x[4] = (sub_x[0] + sub_x[1] + sub_x[2]) * 5 / 3.0;
  sub_x[5] = (sub_x[0] + sub_x[1] + sub_x[3]) * 5 / 3.0;
  sub_x[6] = (sub_x[0] + sub_x[2] + sub_x[3]) * 5 / 3.0;
  sub_x[7] = (sub_x[1] + sub_x[2] + sub_x[3]) * 5 / 3.0;

  G4ThreeVector vc4 = (sub_x[0] + sub_x[1] + sub_x[2] + sub_x[4]) / 4.0;
  G4ThreeVector vc5 = (sub_x[0] + sub_x[1] + sub_x[3] + sub_x[5]) / 4.0;
  G4ThreeVector vc6 = (sub_x[0] + sub_x[2] + sub_x[3] + sub_x[6]) / 4.0;
  G4ThreeVector vc7 = (sub_x[1] + sub_x[2] + sub_x[3] + sub_x[7]) / 4.0;

  sub_x[8] = ((sub_x[4] + sub_x[0] + sub_x[1]) / 3.0 - vc4) * 5 + vc4;
  sub_x[9] = ((sub_x[6] + sub_x[2] + sub_x[3]) / 3.0 - vc6) * 5 + vc6;
  sub_x[10] = ((sub_x[5] + sub_x[0] + sub_x[1]) / 3.0 - vc5) * 5 + vc5;
  sub_x[11] = ((sub_x[7] + sub_x[2] + sub_x[3]) / 3.0 - vc7) * 5 + vc7;
  sub_x[12] = ((sub_x[4] + sub_x[0] + sub_x[2]) / 3.0 - vc4) * 5 + vc4;
  sub_x[13] = ((sub_x[5] + sub_x[1] + sub_x[3]) / 3.0 - vc5) * 5 + vc5;
  sub_x[14] = ((sub_x[6] + sub_x[0] + sub_x[2]) / 3.0 - vc6) * 5 + vc6;
  sub_x[15] = ((sub_x[7] + sub_x[1] + sub_x[3]) / 3.0 - vc7) * 5 + vc7;
  sub_x[16] = ((sub_x[4] + sub_x[1] + sub_x[2]) / 3.0 - vc4) * 5 + vc4;
  sub_x[17] = ((sub_x[5] + sub_x[0] + sub_x[3]) / 3.0 - vc5) * 5 + vc5;
  // yoshi 20230103
  // sub_x[18] = ((sub_x[6] + sub_x[0] + sub_x[3])/3.0 - vc6)*5 + vc6;
  // sub_x[19] = ((sub_x[7] + sub_x[1] + sub_x[2])/3.0 - vc7)*5 + vc7;
  sub_x[18] = ((sub_x[7] + sub_x[1] + sub_x[2]) / 3.0 - vc7) * 5 + vc7;
  sub_x[19] = ((sub_x[6] + sub_x[0] + sub_x[3]) / 3.0 - vc6) * 5 + vc6;

  G4double safac = alpha_cluster_parameter_a;

  G4int nn = a - z;
  // n_particle: number of alpha-clusters
  G4int n_particle = z / 2;

  if (z == nn && a % 4 == 0)
  {
    n_particle = a / 4;
  }
  else if ((z + 1 == nn && (a + 1) % 4 == 0) || (z == nn + 1 && (a + 1) % 4 == 0))
  {
    n_particle = (a + 1) / 4;
  }
  else if (z >= nn)
  {
    n_particle = nn / 2;
  }
  if (n_particle >= 8) n_particle = 8;

  // G4int Res_A = a-4*n_particle;
  G4int Res_Z = z - 2 * n_particle;
  G4int Res_N = nn - 2 * n_particle;
  G4int Res_max = Res_N;
  if (Res_Z > Res_max) Res_max = Res_Z;

  // std::cout << "n-alpha " << n_particle << " Res_Z " << Res_Z << " Res_N " << Res_N << " Res_max
  // " << Res_max <<std::endl; exit(0);
  std::vector<G4ThreeVector> base_x(4);

  base_x[0] = safac * G4ThreeVector(1.0, 1.0, 1.0) / std::sqrt(8.0);
  base_x[1] = safac * G4ThreeVector(-1.0, -1.0, 1.0) / std::sqrt(8.0);
  base_x[2] = safac * G4ThreeVector(1.0, -1.0, -1.0) / std::sqrt(8.0);
  base_x[3] = safac * G4ThreeVector(-1.0, 1.0, -1.0) / std::sqrt(8.0);

  G4double al = 2 * pi * G4UniformRand();
  G4double be = 2 * pi * G4UniformRand();
  G4double ga = 2 * pi * G4UniformRand();
  G4double sca = std::cos(al);
  G4double ssa = std::sin(al);
  G4double scb = std::cos(be);
  G4double ssb = std::sin(be);
  G4double scg = std::cos(ga);
  G4double ssg = std::sin(ga);

  for (G4int j = 0; j < n_particle; ++j)
  {
    G4double xx = (sca * scb * scg - ssa * ssg) * sub_x[j].x()
                  + (-sca * scb * ssg - ssa * scg) * sub_x[j].y() + sca * ssb * sub_x[j].z();
    G4double yy = (ssa * scb * scg + sca * ssg) * sub_x[j].x()
                  + (-ssa * scb * ssg + sca * scg) * sub_x[j].y() + ssa * ssb * sub_x[j].z();
    G4double zz = (-ssb * scg) * sub_x[j].x() + (ssb * ssg) * sub_x[j].y() + scb * sub_x[j].z();
    G4ThreeVector sprime = G4ThreeVector(xx, yy, zz);
    // std::cout << "n-alpha " << j << " position " << sprime << std::endl;

    al = 2 * pi * G4UniformRand();
    be = 2 * pi * G4UniformRand();
    ga = 2 * pi * G4UniformRand();
    G4double ca = std::cos(al);
    G4double sa = std::sin(al);
    G4double cb = std::cos(be);
    G4double sb = std::sin(be);
    G4double cg = std::cos(ga);
    G4double sg = std::sin(ga);

    G4int ni = 4;
    if (j == n_particle - 1 && (Res_N < 0 || Res_Z < 0)) ni = 3;
    for (G4int i = 0; i < ni; ++i)
    {
      xx = (ca * cb * cg - sa * sg) * base_x[i].x() + (-ca * cb * sg - sa * cg) * base_x[i].y()
           + ca * sb * base_x[i].z();
      yy = (sa * cb * cg + ca * sg) * base_x[i].x() + (-sa * cb * sg + ca * cg) * base_x[i].y()
           + sa * sb * base_x[i].z();
      zz = (-sb * cg) * base_x[i].x() + (sb * sg) * base_x[i].y() + cb * base_x[i].z();
      G4ThreeVector rprime = G4ThreeVector(xx, yy, zz);
      // std::cout << "r base " << rprime << " r2 " << rprime*rprime << std::endl;
      // std::cout << "s base " << sprime << " s2 " << sprime*sprime << std::endl;
      G4ThreeVector pos = rprime + sprime;
      G4int k = n_particle * i + j + Res_Z;
      if (Res_Z < 0) k = n_particle * i + j;
      // std::cout << Res_Z << " " <<std::endl;
      // std::cout << j << " k " << k << " " << GetParticipant(k)->GetChargeInUnitOfEplus() << "
      // samplingPosition " << pos << std::endl;
      participants[k]->SetPosition(pos);
    }
  }

  std::vector<G4double> cosal(maxcluster);
  std::vector<G4double> sinal(maxcluster);
  std::vector<G4double> cosbe(maxcluster);
  std::vector<G4double> sinbe(maxcluster);
  std::vector<G4double> cosga(maxcluster);
  std::vector<G4double> singa(maxcluster);
  G4int k = 0;
  G4int i = 0;
  for (G4int j = n_particle; j < n_particle + Res_max; ++j)
  {
    G4int j0 = j;
    i = 0;
    if (j >= maxcluster)
    {
      j0 = j - maxcluster + n_particle;
      i = 1;
    }
    G4double xx = (sca * scb * scg - ssa * ssg) * sub_x[j0].x()
                  + (-sca * scb * ssg - ssa * scg) * sub_x[j0].y() + sca * ssb * sub_x[j0].z();
    G4double yy = (ssa * scb * scg + sca * ssg) * sub_x[j0].x()
                  + (-ssa * scb * ssg + sca * scg) * sub_x[j0].y() + ssa * ssb * sub_x[j0].z();
    G4double zz = (-ssb * scg) * sub_x[j0].x() + (ssb * ssg) * sub_x[j0].y() + scb * sub_x[j0].z();
    G4ThreeVector sprime = G4ThreeVector(xx, yy, zz);
    // std::cout << "n-alpha " << j0 << " position " << sprime << " sub_x[j0].x() " << sub_x[j0].x()
    // <<std::endl;

    al = 2 * pi * G4UniformRand();
    be = 2 * pi * G4UniformRand();
    ga = 2 * pi * G4UniformRand();

    G4double ca = std::cos(al);
    G4double sa = std::sin(al);
    G4double cb = std::cos(be);
    G4double sb = std::sin(be);
    G4double cg = std::cos(ga);
    G4double sg = std::sin(ga);

    if (j >= maxcluster)
    {
      ca = cosal[j0];
      sa = sinal[j0];
      cb = cosbe[j0];
      sb = sinbe[j0];
      cg = cosga[j0];
      sg = singa[j0];
    }
    else
    {
      cosal[j0] = ca;
      sinal[j0] = sa;
      cosbe[j0] = cb;
      sinbe[j0] = sb;
      cosga[j0] = cg;
      singa[j0] = sg;
    }

    // i = 0;
    xx = (ca * cb * cg - sa * sg) * base_x[i].x() + (-ca * cb * sg - sa * cg) * base_x[i].y()
         + ca * sb * base_x[i].z();
    yy = (sa * cb * cg + ca * sg) * base_x[i].x() + (-sa * cb * sg + ca * cg) * base_x[i].y()
         + sa * sb * base_x[i].z();
    zz = (-sb * cg) * base_x[i].x() + (sb * sg) * base_x[i].y() + cb * base_x[i].z();
    G4ThreeVector rprime = G4ThreeVector(xx, yy, zz);
    // std::cout << "r base " << rprime << " r2 " << rprime*rprime << std::endl;
    // std::cout << "s base " << sprime << " s2 " << sprime*sprime << std::endl;
    G4ThreeVector pos = rprime + sprime;
    if (Res_Z > k)
    {
      // std::cout << j0 << " k " << k << " " << GetParticipant(k)->GetChargeInUnitOfEplus() << "
      // samplingPosition " << pos << std::endl;
      participants[k]->SetPosition(pos);
    }
    i += 2;
    xx = (ca * cb * cg - sa * sg) * base_x[i].x() + (-ca * cb * sg - sa * cg) * base_x[i].y()
         + ca * sb * base_x[i].z();
    yy = (sa * cb * cg + ca * sg) * base_x[i].x() + (-sa * cb * sg + ca * cg) * base_x[i].y()
         + sa * sb * base_x[i].z();
    zz = (-sb * cg) * base_x[i].x() + (sb * sg) * base_x[i].y() + cb * base_x[i].z();
    rprime = G4ThreeVector(xx, yy, zz);
    // std::cout << "r base " << rprime << " r2 " << rprime*rprime << std::endl;
    // std::cout << "s base " << sprime << " s2 " << sprime*sprime << std::endl;
    pos = rprime + sprime;
    if (Res_N > k)
    {
      // std::cout << j0 << " k " << a-k-1 << " " << GetParticipant(a-k-1)->GetChargeInUnitOfEplus()
      // << " samplingPosition " << pos << std::endl;
      participants[a - k - 1]->SetPosition(pos);
    }
    ++k;
  }

  // exit(0);

  bool result = true;
  return result;
}
