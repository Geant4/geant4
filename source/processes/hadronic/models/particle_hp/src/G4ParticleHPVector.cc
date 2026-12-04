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
// neutron_hp -- source file
// J.P. Wellisch, Nov-1996
// A prototype of the low energy neutron transport model.
//
// 070523 bug fix for G4FPE_DEBUG on by A. Howard ( and T. Koi)
// 080808 bug fix in Sample() and GetXsec() by T. Koi
//
// P. Arce, June-2014 Conversion neutron_hp to particle_hp
//
#include "G4ParticleHPVector.hh"

#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"

#include <charconv>
#include <system_error>

void G4ParticleHPVector::ReadNumber(std::istream& aDataFile, std::string& token, G4double& value)
{
  // Where std::from_chars supports double, use it: reading a number with
  // operator>> makes a heap allocation for each number with libstdc++.
  // std::from_chars does not depend on the locale.
#if defined(__cpp_lib_to_chars)
  if (!(aDataFile >> token)) return;

  G4double result = 0.;
  const char* last = token.data() + token.size();
  auto [ptr, ec] = std::from_chars(token.data(), last, result);
  if (ec == std::errc() && ptr == last && std::isfinite(result))
  {
    value = result;
    return;
  }

  // Anything else is read again by the stream, so the behaviour does not change
  aDataFile.seekg(-static_cast<std::streamoff>(token.size()), std::ios::cur);
#else
  (void)token;
#endif
  aDataFile >> value;
}

// if the ranges do not match, constant extrapolation is used.
G4ParticleHPVector& operator+(G4ParticleHPVector& left, G4ParticleHPVector& right)
{
  auto result = new G4ParticleHPVector;
  G4int j = 0;
  G4double x;
  G4double y;
  G4int running = 0;
  for (G4int i = 0; i < left.GetVectorLength(); i++)
  {
    while (j < right.GetVectorLength())  // Loop checking, 11.05.2015, T. Koi
    {
      if (right.GetX(j) < left.GetX(i) * 1.001)
      {
        x = right.GetX(j);
        y = right.GetY(j) + left.GetY(x);
        result->SetData(running++, x, y);
        j++;
      }
      // else if(std::abs((right.GetX(j)-left.GetX(i))/(left.GetX(i)+right.GetX(j)))>0.001)
      else if (left.GetX(i) + right.GetX(j) == 0
               || std::abs((right.GetX(j) - left.GetX(i)) / (left.GetX(i) + right.GetX(j))) > 0.001)
      {
        x = left.GetX(i);
        y = left.GetY(i) + right.GetY(x);
        result->SetData(running++, x, y);
        break;
      }
      else
      {
        break;
      }
    }
    if (j == right.GetVectorLength())
    {
      x = left.GetX(i);
      y = left.GetY(i) + right.GetY(x);
      result->SetData(running++, x, y);
    }
  }
  result->ThinOut(0.02);
  return *result;
}

G4ParticleHPVector::G4ParticleHPVector()
{
  theData = new G4ParticleHPDataPoint[20];
  nPoints = 20;
  nEntries = 0;
  Verbose = 0;
  theIntegral = nullptr;
  totalIntegral = -1;
  isFreed = 0;
  maxValue = -DBL_MAX;
  the15percentBorderCash = -DBL_MAX;
  the50percentBorderCash = -DBL_MAX;
  label = -DBL_MAX;
}

G4ParticleHPVector::G4ParticleHPVector(G4int n)
{
  nPoints = std::max(n, 20);
  theData = new G4ParticleHPDataPoint[nPoints];
  nEntries = 0;
  Verbose = 0;
  theIntegral = nullptr;
  totalIntegral = -1;
  isFreed = 0;
  maxValue = -DBL_MAX;
  the15percentBorderCash = -DBL_MAX;
  the50percentBorderCash = -DBL_MAX;
  label = -DBL_MAX;
}

G4ParticleHPVector::~G4ParticleHPVector()
{
  //    if(Verbose==1)G4cout <<"G4ParticleHPVector::~G4ParticleHPVector"<<G4endl;
  delete[] theData;
  //    if(Verbose==1)G4cout <<"Vector: delete theData"<<G4endl;
  delete[] theIntegral;
  //    if(Verbose==1)G4cout <<"Vector: delete theIntegral"<<G4endl;
  theHash.Clear();
  isFreed = 1;
}

G4ParticleHPVector& G4ParticleHPVector::operator=(const G4ParticleHPVector& right)
{
  if (&right == this) return *this;

  G4int i;

  totalIntegral = right.totalIntegral;
  if (right.theIntegral != nullptr) theIntegral = new G4double[right.nEntries];
  for (i = 0; i < right.nEntries; i++)
  {
    SetPoint(i, right.GetPoint(i));  // copy theData
    if (right.theIntegral != nullptr) theIntegral[i] = right.theIntegral[i];
  }
  theManager = right.theManager;
  label = right.label;

  Verbose = right.Verbose;
  the15percentBorderCash = right.the15percentBorderCash;
  the50percentBorderCash = right.the50percentBorderCash;
  theHash = right.theHash;
  return *this;
}

G4double G4ParticleHPVector::GetXsec(G4double e)
{
  if (nEntries == 0) return 0;
  // if(!theHash.Prepared()) Hash();
  if (!theHash.Prepared())
  {
    if (G4Threading::IsWorkerThread())
    {
      ;
    }
    else
    {
      Hash();
    }
  }
  G4int min = theHash.GetMinIndex(e);
  G4int i;
  for (i = min; i < nEntries; i++)
  {
    // if(theData[i].GetX()>e) break;
    if (theData[i].GetX() >= e) break;
  }
  G4int low = i - 1;
  G4int high = i;
  if (i == 0)
  {
    low = 0;
    high = 1;
  }
  else if (i == nEntries)
  {
    low = nEntries - 2;
    high = nEntries - 1;
  }
  G4double y;
  if (e < theData[nEntries - 1].GetX())
  {
    // Protect against doubled-up x values
    // if( (theData[high].GetX()-theData[low].GetX())/theData[high].GetX() < 0.000001)
    if (theData[high].GetX() != 0
        // 080808 TKDB
        //&&( theData[high].GetX()-theData[low].GetX())/theData[high].GetX() < 0.000001)
        && (std::abs((theData[high].GetX() - theData[low].GetX()) / theData[high].GetX())
            < 0.000001))
    {
      y = theData[low].GetY();
    }
    else
    {
      y = theInt.Interpolate(theManager.GetScheme(high), e, theData[low].GetX(),
                             theData[high].GetX(), theData[low].GetY(), theData[high].GetY());
    }
  }
  else
  {
    y = theData[nEntries - 1].GetY();
  }
  return y;
}

G4int G4ParticleHPVector::GetEnergyIndex(G4double& e)
{
  // returns energy index of the bin in which ekin is lower then emax and higher than emin for
  // CALENDF returns energy index of emax for NJOY
  if (nEntries == 0) return 0;
  if ((!theHash.Prepared()) && (!G4Threading::IsWorkerThread())) Hash();
  G4int min = theHash.GetMinIndex(e);
  G4int i = 0;
  for (i = min; i < nEntries; i++)
    if (theData[i].GetX() >= e) break;
  return i;
}

void G4ParticleHPVector::Dump()
{
  G4cout << nEntries << G4endl;
  for (G4int i = 0; i < nEntries; i++)
  {
    G4cout << theData[i].GetX() << " ";
    G4cout << theData[i].GetY() << " ";
    //      if (i!=1&&i==5*(i/5)) G4cout << G4endl;
    G4cout << G4endl;
  }
  G4cout << G4endl;
}

void G4ParticleHPVector::Check(G4int i)
{
  if (i > nEntries)
    throw G4HadronicException(__FILE__, __LINE__,
                              "Skipped some index numbers in G4ParticleHPVector");
  if (i == nPoints)
  {
    nPoints = static_cast<G4int>(1.2 * nPoints);
    auto buff = new G4ParticleHPDataPoint[nPoints];
    for (G4int j = 0; j < nEntries; j++)
      buff[j] = theData[j];
    delete[] theData;
    theData = buff;
  }
  if (i == nEntries) nEntries = i + 1;
}

void G4ParticleHPVector::Merge(G4InterpolationScheme aScheme, G4double aValue,
                               G4ParticleHPVector* active, G4ParticleHPVector* passive)
{
  // interpolate between labels according to aScheme, cut at aValue,
  // continue in unknown areas by substraction of the last difference.

  CleanUp();
  G4int s_tmp = 0, n = 0, m_tmp = 0;
  G4ParticleHPVector* tmp;
  G4int a = s_tmp, p = n, t;
  while (a < active->GetVectorLength())  // Loop checking, 11.05.2015, T. Koi
  {
    if (active->GetEnergy(a) <= passive->GetEnergy(p))
    {
      G4double xa = active->GetEnergy(a);
      G4double yy = theInt.Interpolate(aScheme, aValue, active->GetLabel(), passive->GetLabel(),
                                       active->GetXsec(a), passive->GetXsec(xa));
      SetData(m_tmp, xa, yy);
      theManager.AppendScheme(m_tmp, active->GetScheme(a));
      m_tmp++;
      a++;
      G4double xp = passive->GetEnergy(p);
      // if( std::abs(std::abs(xp-xa)/xa)<0.0000001&&a<active->GetVectorLength() )
      if (xa != 0 && std::abs(std::abs(xp - xa) / xa) < 0.0000001 && a < active->GetVectorLength())
      {
        p++;
        tmp = active;
        t = a;
        active = passive;
        a = p;
        passive = tmp;
        p = t;
      }
    }
    else
    {
      tmp = active;
      t = a;
      active = passive;
      a = p;
      passive = tmp;
      p = t;
    }
  }

  G4double deltaX = passive->GetXsec(GetEnergy(m_tmp - 1)) - GetXsec(m_tmp - 1);
  while (p != passive->GetVectorLength()
         && passive->GetEnergy(p) <= aValue)  // Loop checking, 11.05.2015, T. Koi
  {
    G4double anX;
    anX = passive->GetXsec(p) - deltaX;
    if (anX > 0)
    {
      // if(std::abs(GetEnergy(m-1)-passive->GetEnergy(p))/passive->GetEnergy(p)>0.0000001)
      if (passive->GetEnergy(p) == 0
          || std::abs(GetEnergy(m_tmp - 1) - passive->GetEnergy(p)) / passive->GetEnergy(p)
               > 0.0000001)
      {
        SetData(m_tmp, passive->GetEnergy(p), anX);
        theManager.AppendScheme(m_tmp++, passive->GetScheme(p));
      }
    }
    p++;
  }
  // Rebuild the Hash;
  if (theHash.Prepared())
  {
    ReHash();
  }
}

void G4ParticleHPVector::ThinOut(G4double precision)
{
  // anything in there?
  if (GetVectorLength() == 0) return;
  // make the new vector
  auto aBuff = new G4ParticleHPDataPoint[nPoints];
  G4double x, x1, x2, y, y1, y2;
  G4int count = 0, current = 2, start = 1;

  // First element always goes and is never tested.
  aBuff[0] = theData[0];

  // Find the rest
  while (current < GetVectorLength())  // Loop checking, 11.05.2015, T. Koi
  {
    x1 = aBuff[count].GetX();
    y1 = aBuff[count].GetY();
    x2 = theData[current].GetX();
    y2 = theData[current].GetY();

    if (x1 - x2 == 0)
    {
      // Following block added for avoiding div 0 error on Release + G4FPE_DEBUG
      for (G4int j = start; j < current; j++)
      {
        y = (y2 + y1) / 2.;
        if (std::abs(y - theData[j].GetY()) > precision * y)
        {
          aBuff[++count] = theData[current - 1];  // for this one, everything was fine
          start = current;  // the next candidate
          break;
        }
      }
    }
    else
    {
      for (G4int j = start; j < current; j++)
      {
        x = theData[j].GetX();
        if (x1 - x2 == 0)
          y = (y2 + y1) / 2.;
        else
          y = theInt.Lin(x, x1, x2, y1, y2);
        if (std::abs(y - theData[j].GetY()) > precision * y)
        {
          aBuff[++count] = theData[current - 1];  // for this one, everything was fine
          start = current;  // the next candidate
          break;
        }
      }
    }
    current++;
  }
  // The last one also always goes, and is never tested.
  aBuff[++count] = theData[GetVectorLength() - 1];
  delete[] theData;
  theData = aBuff;
  nEntries = count + 1;

  // Rebuild the Hash;
  if (theHash.Prepared())
  {
    ReHash();
  }
}

G4bool G4ParticleHPVector::IsBlocked(G4double aX)
{
  G4bool result = false;
  std::vector<G4double>::iterator i;
  for (i = theBlocked.begin(); i != theBlocked.end(); i++)
  {
    G4double aBlock = *i;
    if (std::abs(aX - aBlock) < 0.1 * MeV)
    {
      result = true;
      theBlocked.erase(i);
      break;
    }
  }
  return result;
}

G4double G4ParticleHPVector::Sample()  // Samples X according to distribution Y
{
  G4double result = 0.;
  G4int j;
  for (j = 0; j < GetVectorLength(); j++)
  {
    if (GetY(j) < 0) SetY(j, 0);
  }

  if (!theBuffered.empty() && G4UniformRand() < 0.5)
  {
    result = theBuffered[0];
    theBuffered.erase(theBuffered.begin());
    if (result < GetX(GetVectorLength() - 1)) return result;
  }
  if (GetVectorLength() == 1)
  {
    result = theData[0].GetX();
  }
  else
  {
    if (theIntegral == nullptr)
    {
      IntegrateAndNormalise();
    }
    G4int icounter = 0;
    G4int icounter_max = 1024;
    do
    {
      icounter++;
      if (icounter > icounter_max)
      {
        G4cout << "Loop-counter exceeded the threshold value at " << __LINE__ << "th line of "
               << __FILE__ << "." << G4endl;
        break;
      }
      // 080808
      /*
              G4double rand;
              G4double value, test, baseline;
              baseline = theData[GetVectorLength()-1].GetX()-theData[0].GetX();
              do
              {
                value = baseline*G4UniformRand();
                value += theData[0].GetX();
                test = GetY(value)/maxValue;
                rand = G4UniformRand();
              }
              //while(test<rand);
              while( test < rand && test > 0 );
              result = value;
      */
      G4double rand;
      G4double value = 0., test;
      G4int jcounter = 0;
      G4int jcounter_max = 1024;
      do
      {
        jcounter++;
        if (jcounter > jcounter_max)
        {
          G4cout << "Loop-counter exceeded the threshold value at " << __LINE__ << "th line of "
                 << __FILE__ << "." << G4endl;
          break;
        }
        rand = G4UniformRand();
        G4int ibin = -1;
        for (G4int i = 0; i < GetVectorLength(); i++)
        {
          if (rand < theIntegral[i])
          {
            ibin = i;
            break;
          }
        }
        if (ibin < 0) G4cout << "TKDB 080807 " << rand << G4endl;
        // result
        rand = G4UniformRand();
        G4double x1, x2;
        if (ibin == 0)
        {
          x1 = theData[ibin].GetX();
          value = x1;
          break;
        }
        x1 = theData[ibin - 1].GetX();

        x2 = theData[ibin].GetX();
        value = rand * (x2 - x1) + x1;
        //***********************************************************************
        /*
              test = GetY ( value ) / std::max ( GetY( ibin-1 ) , GetY ( ibin ) );
        */
        //***********************************************************************
        // EMendoza - Always linear interpolation:
        G4double y1 = theData[ibin - 1].GetY();
        G4double y2 = theData[ibin].GetY();
        G4double mval = (y2 - y1) / (x2 - x1);
        G4double bval = y1 - mval * x1;
        test = (mval * value + bval) / std::max(GetY(ibin - 1), GetY(ibin));
        //***********************************************************************
      } while (G4UniformRand() > test);  // Loop checking, 11.05.2015, T. Koi
      result = value;
      // 080807
    } while (IsBlocked(result));  // Loop checking, 11.05.2015, T. Koi
  }
  return result;
}

G4double G4ParticleHPVector::Get15percentBorder()
{
  if (the15percentBorderCash > -DBL_MAX / 2.) return the15percentBorderCash;
  G4double result;
  if (GetVectorLength() == 1)
  {
    result = theData[0].GetX();
    the15percentBorderCash = result;
  }
  else
  {
    if (theIntegral == nullptr)
    {
      IntegrateAndNormalise();
    }
    G4int i;
    result = theData[GetVectorLength() - 1].GetX();
    for (i = 0; i < GetVectorLength(); i++)
    {
      if (theIntegral[i] / theIntegral[GetVectorLength() - 1] > 0.15)
      {
        result = theData[std::min(i + 1, GetVectorLength() - 1)].GetX();
        the15percentBorderCash = result;
        break;
      }
    }
    the15percentBorderCash = result;
  }
  return result;
}

G4double G4ParticleHPVector::Get50percentBorder()
{
  if (the50percentBorderCash > -DBL_MAX / 2.) return the50percentBorderCash;
  G4double result;
  if (GetVectorLength() == 1)
  {
    result = theData[0].GetX();
    the50percentBorderCash = result;
  }
  else
  {
    if (theIntegral == nullptr)
    {
      IntegrateAndNormalise();
    }
    G4int i;
    G4double x = 0.5;
    result = theData[GetVectorLength() - 1].GetX();
    for (i = 0; i < GetVectorLength(); i++)
    {
      if (theIntegral[i] / theIntegral[GetVectorLength() - 1] > x)
      {
        G4int it;
        it = i;
        if (it == GetVectorLength() - 1)
        {
          result = theData[GetVectorLength() - 1].GetX();
        }
        else
        {
          G4double x1, x2, y1, y2;
          x1 = theIntegral[i - 1] / theIntegral[GetVectorLength() - 1];
          x2 = theIntegral[i] / theIntegral[GetVectorLength() - 1];
          y1 = theData[i - 1].GetX();
          y2 = theData[i].GetX();
          result = theLin.Lin(x, x1, x2, y1, y2);
        }
        the50percentBorderCash = result;
        break;
      }
    }
    the50percentBorderCash = result;
  }
  return result;
}

G4double G4ParticleHPVector::GetMaxY(G4double emin, G4double emax)
{
  G4double xsmax = 0.;
  if (emin > emax || nEntries == 0) return xsmax;
  if (emin >= theData[nEntries - 1].GetX())
  {
    xsmax = theData[nEntries - 1].GetY();
    return xsmax;
  }
  if (emax <= theData[0].GetX())
  {
    xsmax = theData[0].GetY();
    return xsmax;
  }
  if (!theHash.Prepared() && !G4Threading::IsWorkerThread()) Hash();
  // Find the lowest index, low, where x(energy) is higher than emin
  G4int i = theHash.GetMinIndex(emin);
  for (; i < nEntries; ++i)
  {
    if (theData[i].GetX() >= emin) break;
  }
  G4int low = i;
  // Find the lowest index, high, where x(energy) is higher than emax
  i = theHash.GetMinIndex(emax);
  for (; i < nEntries; ++i)
  {
    if (theData[i].GetX() >= emax) break;
  }
  G4int high = i;
  xsmax = GetXsec(emin);  // Set xsmax as low border
  // Find the highest cross-section
  for (i = low; i < high; ++i)
  {
    if (xsmax < theData[i].GetY()) xsmax = theData[i].GetY();
  }
  // Check if it is smaller than the high border (e.g. as for a monotonic increasing cross-section)
  G4double highborder = GetXsec(emax);
  if (xsmax < highborder) xsmax = highborder;

  if (xsmax == 0.)
  {
    throw G4HadronicException(__FILE__, __LINE__,
                              "G4ParticleHPVector::GetMaxY : called "
                              "G4Nucleus::GetBiasedThermalNucleus for DBRC, xsmax==0.");
  }

  return xsmax;
}
