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
// check_output.cc : validation of the ML_LWFA output ROOT file (used by CTest)
// Usage: ML_LWFA_check <file.root>

#include "TFile.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace
{

int nFailures = 0;

void Check(bool condition, const std::string& message)
{
  std::cout << (condition ? "OK:   " : "FAIL: ") << message << '\n';
  if (!condition) ++nFailures;
}

std::string Fmt(double v)
{
  std::ostringstream s;
  s.precision(6);
  s << v;
  return s.str();
}

template<typename T>
std::vector<T> ReadBranch(TTree* tree, const char* branch)
{
  std::vector<T> values;
  T v{};
  if (tree->SetBranchAddress(branch, &v) != 0) return values;
  const Long64_t n = tree->GetEntries();
  values.reserve(static_cast<std::size_t>(n));
  for (Long64_t i = 0; i < n; ++i)
  {
    tree->GetEntry(i);
    values.push_back(v);
  }
  tree->ResetBranchAddresses();
  return values;
}

template<typename T>
std::vector<T> ReadVectorBranch(TTree* tree, const char* branch)
{
  std::vector<T> flat;
  std::vector<T>* v = nullptr;
  if (tree->SetBranchAddress(branch, &v) != 0) return flat;
  const Long64_t n = tree->GetEntries();
  for (Long64_t i = 0; i < n; ++i)
  {
    tree->GetEntry(i);
    if (v != nullptr) flat.insert(flat.end(), v->begin(), v->end());
  }
  tree->ResetBranchAddresses();
  return flat;
}

bool AllFinite(const std::vector<float>& v)
{
  return std::all_of(v.begin(), v.end(), [](float x) { return std::isfinite(x); });
}

struct Stats
{
    double mean;
    double sigma;
};

Stats ComputeStats(const std::vector<float>& v)
{
  if (v.size() < 2) return {0.0, 0.0};
  double sum = 0.0;
  for (float x : v)
    sum += x;
  const double mean = sum / static_cast<double>(v.size());
  double sq = 0.0;
  for (float x : v)
    sq += (x - mean) * (x - mean);
  return {mean, std::sqrt(sq / static_cast<double>(v.size() - 1))};
}

// Mean and sigma must agree with the expected Gaussian within k statistical sigmas
void CheckGaussian(const std::string& name, const std::vector<float>& v, double expMean,
                   double expSigma, double k = 5.0)
{
  const double n = static_cast<double>(v.size());
  if (n < 100)
  {
    Check(false, name + ": enough entries (got " + std::to_string(v.size()) + ")");
    return;
  }
  const Stats s = ComputeStats(v);
  const double tolMean = k * expSigma / std::sqrt(n);
  const double tolSigma = k * expSigma / std::sqrt(2.0 * n);
  Check(std::fabs(s.mean - expMean) < tolMean,
        name + ": mean " + Fmt(s.mean) + " vs " + Fmt(expMean) + " (tol " + Fmt(tolMean) + ")");
  Check(std::fabs(s.sigma - expSigma) < tolSigma,
        name + ": sigma " + Fmt(s.sigma) + " vs " + Fmt(expSigma) + " (tol " + Fmt(tolSigma) + ")");
}

}  // namespace

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::cerr << "Usage: ML_LWFA_check <file.root>\n";
    return 2;
  }

  std::unique_ptr<TFile> file(TFile::Open(argv[1], "READ"));
  Check(file != nullptr && !file->IsZombie(), "output file can be opened");
  if (!file || file->IsZombie()) return 1;

  // 1. Structure of the file
  for (const char* name : {"GlobalInput", "Input", "QuadrupolesTracking", "Horizontal_Coll",
                           "Vertical_Coll", "BSYAG", "BSPECYAG"})
  {
    Check(file->Get<TTree>(name) != nullptr, std::string("tree ") + name + " exists");
  }

  // 2. Number of events simulated, read from the file itself
  long nEvents = -1;
  if (auto* global = file->Get<TTree>("GlobalInput"))
  {
    const auto n = ReadBranch<int>(global, "NEvents");
    Check(!n.empty(), "GlobalInput contains NEvents");
    if (!n.empty()) nEvents = n.front();
  }
  Check(nEvents > 0, "NEvents is positive (got " + std::to_string(nEvents) + ")");
  if (nEvents <= 0) return 1;

  // 3. Input beam: entries, finiteness, and agreement with the GPS parameters
  //    (the ones that the ONNX model would give with Ekin = 211.63 MeV,
  //     dEkin = 0.053, epsb = 5.38e-6; see macro_high_charge_divergence.mac)
  Long64_t nIn = 0;
  std::vector<float> energyIn;
  if (auto* input = file->Get<TTree>("Input"))
  {
    nIn = input->GetEntries();
    Check(nIn >= static_cast<Long64_t>(0.99 * nEvents) && nIn <= nEvents,
          "Input entries in [0.99*NEvents, NEvents] (got " + std::to_string(nIn) + ")");

    energyIn = ReadBranch<float>(input, "energy");
    const auto x = ReadBranch<float>(input, "x");
    const auto z = ReadBranch<float>(input, "z");
    const auto xp = ReadBranch<float>(input, "xp");
    const auto zp = ReadBranch<float>(input, "zp");

    Check(AllFinite(energyIn) && AllFinite(x) && AllFinite(z) && AllFinite(xp) && AllFinite(zp),
          "Input values are finite");

    CheckGaussian("Input.energy", energyIn, 211.63, 11.22);  // MeV
    CheckGaussian("Input.x", x, 0.0, 0.001467);  // mm
    CheckGaussian("Input.z", z, 0.0, 0.002320);  // mm
    CheckGaussian("Input.xp", xp, 0.0, 1.467e-3);  // rad
    CheckGaussian("Input.zp", zp, 0.0, 2.320e-3);  // rad
  }

  // 4. Collimators: percentage of simulated events stopped, within a range
  struct FracRange
  {
      const char* tree;
      double minPct;
      double maxPct;
  };
  const FracRange collRanges[] = {
    {"Horizontal_Coll", 39.3, 44.3},  // TO ADJUST after measurement
    {"Vertical_Coll", 20.6, 24.8},  // TO ADJUST after measurement
  };
  for (const auto& r : collRanges)
  {
    auto* coll = file->Get<TTree>(r.tree);
    if (coll == nullptr) continue;
    const double pct =
      100.0 * static_cast<double>(coll->GetEntries()) / static_cast<double>(nEvents);
    Check(pct >= r.minPct && pct <= r.maxPct, std::string(r.tree) + ": " + Fmt(pct)
                                                + "% of events stopped, expected in ["
                                                + Fmt(r.minPct) + ", " + Fmt(r.maxPct) + "]");
  }

  // 5. Quadrupoles: all tracking branches are readable and finite
  if (auto* quads = file->Get<TTree>("QuadrupolesTracking"))
  {
    const Long64_t nQ = quads->GetEntries();
    bool ok = true;
    for (const char* q : {"Q1", "Q2", "Q3", "Q4"})
      for (const char* stage : {"Begin", "End"})
        for (const char* type : {"Pos", "Mom"})
          for (const char* c : {"x", "y", "z"})
          {
            const std::string b = std::string(q) + stage + type + "_" + c;
            const auto v = ReadBranch<float>(quads, b.c_str());
            if (v.size() != static_cast<std::size_t>(nQ) || !AllFinite(v))
            {
              std::cout << "      problem with branch " << b << '\n';
              ok = false;
            }
          }
    Check(ok, "QuadrupolesTracking: 24 branches are readable and finite");
  }

  // 6. YAG detectors: consistency of the per-particle vectors
  for (const char* name : {"BSYAG", "BSPECYAG"})
  {
    auto* yag = file->Get<TTree>(name);
    if (yag == nullptr) continue;
    const std::string n = std::string(name) + ": ";

    const auto e = ReadVectorBranch<float>(yag, "energy");
    const auto x = ReadVectorBranch<float>(yag, "x_exit");
    const auto y = ReadVectorBranch<float>(yag, "y_exit");
    const auto z = ReadVectorBranch<float>(yag, "z_exit");
    const auto pid = ReadVectorBranch<int>(yag, "particleID");
    const auto parent = ReadVectorBranch<int>(yag, "parentID");

    Check(e.size() == x.size() && x.size() == y.size() && y.size() == z.size()
            && z.size() == pid.size() && pid.size() == parent.size(),
          n + "per-particle vectors have the same size");
    Check(AllFinite(e) && AllFinite(x) && AllFinite(y) && AllFinite(z), n + "values are finite");

    if (!e.empty() && !energyIn.empty())
    {
      const float eMaxYag = *std::max_element(e.begin(), e.end());
      const float eMaxIn = *std::max_element(energyIn.begin(), energyIn.end());
      Check(eMaxYag <= eMaxIn * 1.001f, n + "max energy does not exceed input max energy");
    }
  }

  std::cout << (nFailures == 0 ? "ALL CHECKS PASSED\n" : "SOME CHECKS FAILED\n");
  return nFailures == 0 ? 0 : 1;
}
