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

// -------------------------------------------------------------------
//
// GEANT4 Class header file
//
// File name:     G4NistManager
//
// Author:        Vladimir Ivanchenko
//
// Creation date: 23.12.2004
//
// Modifications:
// 27.02.06 V.Ivanchneko add GetAtomicMassAmu and ConstructNewGasMaterial
// 11.05.06 V.Ivanchneko add warning flag to FindMaterial method
// 17.10.06 V.Ivanchneko add methods: GetAtomicMass, GetNistElementNames,
//                       GetNistMaterialNames
// 02.05.07 V.Ivanchneko add GetNistFirstIsotopeN and GetNumberOfNistIsotopes
// 28.07.07 V.Ivanchneko make simple methods inline
// 28.10.07 V.Ivanchneko add state, T, P to maetrial build
// 29.04.10 V.Ivanchneko add GetMeanIonisationEnergy method
// 01.11.10 V.Ivanchneko add G4Pow for fast computations
// 09.02.12 P.Gumplinger add ConstructNewIdealGasMaterial
//
// Class Description:
//
// A utility static class
//
// Element data from the NIST DB on Atomic Weights and Isotope Compositions
// http://physics.nist.gov/PhysRefData/Compositions/index.html
//
// -------------------------------------------------------------------

#ifndef G4NISTMANAGER_HH
#define G4NISTMANAGER_HH

#include "G4Element.hh"
#include "G4ICRU90StoppingData.hh"
#include "G4Isotope.hh"
#include "G4Material.hh"
#include "G4NistElementBuilder.hh"
#include "G4NistMaterialBuilder.hh"
#include "G4Pow.hh"
#include "globals.hh"

#include <CLHEP/Units/PhysicalConstants.h>

#include <vector>

class G4NistMessenger;

class G4NistManager
{
  public:

    /**
     * Get the singleton instance of G4NistManager
     * @return Pointer to the G4NistManager instance
     */
    static G4NistManager* Instance();
    /** Destructor */
    ~G4NistManager();

    /** Deleted copy constructor */
    G4NistManager(const G4NistManager&) = delete;
    /** Deleted assignment operator */
    G4NistManager& operator=(const G4NistManager&) = delete;

    /**
     * Get an element by its index in the element table
     * @param index Index in the element table
     * @return Pointer to the element, or nullptr if index is out of bounds
     */
    inline G4Element* GetElement(std::size_t index) const;

    /**
     * Find an element by atomic number
     * @param Z Atomic number
     * @return Pointer to the element, or nullptr if not found
     */
    inline G4Element* FindElement(G4int Z) const;
    /**
     * Find or build an element by atomic number
     * @param Z Atomic number
     * @param isotopes If true, use isotope composition
     * @return Pointer to the element
     */
    inline G4Element* FindOrBuildElement(G4int Z, G4bool isotopes = true);

    /**
     * Find or build an element by symbol
     * @param symb Element symbol
     * @param isotopes If true, use isotope composition
     * @return Pointer to the element
     */
    inline G4Element* FindOrBuildElement(const G4String& symb, G4bool isotopes = true);

    /**
     * Get the number of defined elements
     * @return Number of elements
     */
    inline std::size_t GetNumberOfElements() const;

    /**
     * Get the atomic number from element symbol
     * @param symb Element symbol
     * @return Atomic number
     */
    inline G4int GetZ(const G4String& symb) const;

    /**
     * Get the atomic mass in atomic mass units by element symbol
     * Mean mass of an atom with electron shell for natural isotope composition
     * @param symb Element symbol
     * @return Atomic mass in AMU
     */
    inline G4double GetAtomicMassAmu(const G4String& symb) const;

    /**
     * Get the atomic mass in atomic mass units by atomic number
     * Mean mass of an atom with electron shell for natural isotope composition
     * @param Z Atomic number
     * @return Atomic mass in AMU
     */
    inline G4double GetAtomicMassAmu(G4int Z) const;

    /**
     * Get the mass of an isotope without electron shell in Geant4 energy units
     * @param Z Atomic number
     * @param N Number of nucleons
     * @return Isotope mass
     */
    inline G4double GetIsotopeMass(G4int Z, G4int N) const;

    /**
     * Get the atomic mass in Geant4 energy units with electron shell
     * @param Z Atomic number
     * @param N Number of nucleons
     * @return Atomic mass
     */
    inline G4double GetAtomicMass(G4int Z, G4int N) const;

    /**
     * Get the total ionisation energy of an atom
     * @param Z Atomic number
     * @return Total electron binding energy
     */
    inline G4double GetTotalElectronBindingEnergy(G4int Z) const;

    /**
     * Get the neutron number (N) for the first natural isotope
     * @param Z Atomic number
     * @return Number of neutrons
     */
    inline G4int GetNistFirstIsotopeN(G4int Z) const;

    /**
     * Get the number of natural isotopes for an element
     * @param Z Atomic number
     * @return Number of isotopes
     */
    inline G4int GetNumberOfNistIsotopes(G4int Z) const;

    /**
     * Get the natural isotope abundance
     * @param Z Atomic number
     * @param N Number of nucleons
     * @return Isotope abundance fraction
     */
    inline G4double GetIsotopeAbundance(G4int Z, G4int N) const;

    /**
     * Print element information by atomic number
     * @param Z Atomic number
     */
    inline void PrintElement(G4int Z) const;

    /**
     * Print element information from internal database by symbol
     * @param name Element symbol, or "all" to print all elements
     */
    void PrintElement(const G4String& name) const;

    /**
     * Print G4Element information by name
     * @param name Element name, or "all" to print all G4Elements
     */
    void PrintG4Element(const G4String& name) const;

    /**
     * Get the vector of Geant4 predefined element names
     * @return Reference to the vector of element names
     */
    inline const std::vector<G4String>& GetNistElementNames() const;

    /**
     * Get the mean ionisation energy for an atom by atomic number
     * @param Z Atomic number (Z <= 98)
     * @return Mean ionisation energy
     */
    inline G4double GetMeanIonisationEnergy(G4int Z) const;

    /** Get the nominal density
     *
     * Uses atomic number for simple materials and the index for other NIST materials
     * @param Z Atomic number
     * @return Nominal density
     */
    inline G4double GetNominalDensity(G4int Z) const;

    /**
     * Get a material by its index in the material table
     * @param index Index in the material table
     * @return Pointer to the material, or nullptr if index is out of bounds
     */
    inline G4Material* GetMaterial(std::size_t index) const;

    /**
     * Find a material by name in the Geant4 database
     * @param name Material name
     * @return Pointer to the material, or nullptr if not found
     */
    inline G4Material* FindMaterial(const G4String& name) const;
    /**
     * Find or build a material by name from the Geant4 database
     * @param name Material name
     * @param isotopes If true, use isotope composition
     * @param warning If true, print warning if material not found
     * @return Pointer to the material
     */
    inline G4Material* FindOrBuildMaterial(const G4String& name, G4bool isotopes = true,
                                           G4bool warning = false);

    /**
     * Find a simple material by atomic number
     * @param Z Atomic number
     * @return Pointer to the simple material, or nullptr if not found
     */
    inline G4Material* FindSimpleMaterial(G4int Z) const;
    /**
     * Find or build a simple material by atomic number
     * @param Z Atomic number
     * @param warning If true, print warning if material not found
     * @return Pointer to the simple material
     */
    inline G4Material* FindOrBuildSimpleMaterial(G4int Z, G4bool warning = false);

    /** Build a material with user defined name and density
     *
     * Uses database entry as base and builds user-defined element onto this
     *
     * @param name New material name
     * @param basename Base material name from database
     * @param density New material density
     * @param temp Temperature (default NTP temperature)
     * @param pres Pressure (default STP pressure)
     * @return Pointer to the new material
     */
    G4Material* BuildMaterialWithNewDensity(const G4String& name, const G4String& basename,
                                            G4double density = 0.0, G4double temp = NTP_Temperature,
                                            G4double pres = CLHEP::STP_Pressure);

    /**
     * Construct a material from scratch by atom count
     * Temperature and pressure should be consistent with the density
     * @param name Material name
     * @param elm Vector of element symbols
     * @param nbAtoms Vector of number of atoms for each element
     * @param dens Material density
     * @param isotopes If true, use isotope composition
     * @param state Material state
     * @param temp Temperature
     * @param pressure Pressure
     * @return Pointer to the new material
     */
    inline G4Material* ConstructNewMaterial(const G4String& name, const std::vector<G4String>& elm,
                                            const std::vector<G4int>& nbAtoms, G4double dens,
                                            G4bool isotopes = true, G4State state = kStateSolid,
                                            G4double temp = NTP_Temperature,
                                            G4double pressure = CLHEP::STP_Pressure);

    /**
     * Construct a material from scratch by fraction mass
     * Temperature and pressure should be consistent with the density
     * @param name Material name
     * @param elm Vector of element symbols
     * @param weight Vector of mass fractions for each element
     * @param dens Material density
     * @param isotopes If true, use isotope composition
     * @param state Material state
     * @param temp Temperature
     * @param pressure Pressure
     * @return Pointer to the new material
     */
    inline G4Material* ConstructNewMaterial(const G4String& name, const std::vector<G4String>& elm,
                                            const std::vector<G4double>& weight, G4double dens,
                                            G4bool isotopes = true, G4State state = kStateSolid,
                                            G4double temp = NTP_Temperature,
                                            G4double pressure = CLHEP::STP_Pressure);

    /**
     * Construct a gas material from scratch by atom count
     * @param name Material name
     * @param nameNist Name of NIST material as base
     * @param temp Temperature
     * @param pres Pressure
     * @param isotopes If true, use isotope composition
     * @return Pointer to the new gas material
     */
    inline G4Material* ConstructNewGasMaterial(const G4String& name, const G4String& nameNist,
                                               G4double temp, G4double pres,
                                               G4bool isotopes = true);

    /**
     * Construct an ideal gas material from scratch by atom count
     * @param name Material name
     * @param elm Vector of element symbols
     * @param nbAtoms Vector of number of atoms for each element
     * @param isotopes If true, use isotope composition
     * @param temp Temperature
     * @param pressure Pressure
     * @return Pointer to the new ideal gas material
     */
    inline G4Material* ConstructNewIdealGasMaterial(const G4String& name,
                                                    const std::vector<G4String>& elm,
                                                    const std::vector<G4int>& nbAtoms,
                                                    G4bool isotopes = true,
                                                    G4double temp = NTP_Temperature,
                                                    G4double pressure = CLHEP::STP_Pressure);

    /**
     * Enable or disable density effect calculator by material name
     * @param name Material name
     * @param flag If true, enable density effect calculation
     */
    void SetDensityEffectCalculatorFlag(const G4String& name, G4bool flag);

    /**
     * Enable or disable density effect calculator by material pointer
     * @param material Pointer to the material
     * @param flag If true, enable density effect calculation
     */
    void SetDensityEffectCalculatorFlag(G4Material* material, G4bool flag);

    /**
     * Get the number of defined materials
     * @return Number of materials
     */
    inline std::size_t GetNumberOfMaterials() const;

    /**
     * Get the verbosity level
     * @return Verbosity level
     */
    inline G4int GetVerbose() const;

    /**
     * Set the verbosity level
     * @param verb Verbosity level
     */
    void SetVerbose(G4int verb);

    /**
     * Print material information by name
     * @param name Material name
     */
    void PrintG4Material(const G4String& name) const;

    /** Print predefined Geant4 materials by category
     *
     * Options:
     * "simple" - only pure materials in basic state (Z = 1, ..., 98)
     * "compound" - NIST compounds
     * "hep" - HEP materials and compounds
     * "bio" - bio-medical materials and compounds
     * "all" - all
     * @param list Material category to print
     */
    inline void ListMaterials(const G4String&) const;

    /**
     * Get the vector of Geant4 predefined material names
     * @return Reference to the vector of material names
     */
    inline const std::vector<G4String>& GetNistMaterialNames() const;

    /**
     * Fast computation of Z^(1/3)
     * @param Z Value to compute
     * @return Z^(1/3)
     */
    inline G4double GetZ13(G4double Z) const;
    /**
     * Fast computation of Z^(1/3)
     * @param Z Atomic number
     * @return Z^(1/3)
     */
    inline G4double GetZ13(G4int Z) const;

    /**
     * Fast computation of A^0.27 for natural abundances
     * @param Z Atomic number
     * @return A^0.27
     */
    inline G4double GetA27(G4int Z) const;

    /**
     * Fast computation of log(Z)
     * @param Z Atomic number
     * @return log(Z)
     */
    inline G4double GetLOGZ(G4int Z) const;
    /**
     * Fast computation of log(A) for natural abundances
     * @param Z Atomic number
     * @return log(A)
     */
    inline G4double GetLOGAMU(G4int Z) const;

    /**
     * Get the ICRU90 stopping power data
     * @return Pointer to ICRU90 stopping data
     */
    G4ICRU90StoppingData* GetICRU90StoppingData();

  private:

    G4NistManager();

    G4ICRU90StoppingData* fICRU90;
    G4NistElementBuilder* elmBuilder;
    G4NistMaterialBuilder* matBuilder;
    G4NistMessenger* messenger;
    G4Pow* g4pow;
    const G4MaterialTable* theMaterialTable;
    const G4ElementTable* theElementTable;
    const G4IsotopeTable* theIsotopeTable;

    G4double POWERA27[101];
    G4double LOGAZ[101];

    std::size_t nElements;
    std::size_t nMaterials;
    G4int verbose;
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline std::size_t G4NistManager::GetNumberOfMaterials() const
{
  return nMaterials;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Element* G4NistManager::GetElement(std::size_t index) const
{
  return (index < theElementTable->size()) ? (*theElementTable)[index] : nullptr;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Element* G4NistManager::FindElement(G4int Z) const
{
  return elmBuilder->FindElement(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Element* G4NistManager::FindOrBuildElement(G4int Z, G4bool isotopes)
{
  return elmBuilder->FindOrBuildElement(Z, isotopes);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Element* G4NistManager::FindOrBuildElement(const G4String& symb, G4bool isotopes)
{
  return elmBuilder->FindOrBuildElement(symb, isotopes);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline std::size_t G4NistManager::GetNumberOfElements() const
{
  return nElements;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4int G4NistManager::GetZ(const G4String& symb) const
{
  return elmBuilder->GetZ(symb);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetAtomicMassAmu(const G4String& symb) const
{
  return elmBuilder->GetAtomicMassAmu(symb);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetAtomicMassAmu(G4int Z) const
{
  return elmBuilder->GetAtomicMassAmu(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetIsotopeMass(G4int Z, G4int N) const
{
  return elmBuilder->GetIsotopeMass(Z, N);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetAtomicMass(G4int Z, G4int N) const
{
  return elmBuilder->GetAtomicMass(Z, N);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetTotalElectronBindingEnergy(G4int Z) const
{
  return elmBuilder->GetTotalElectronBindingEnergy(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetIsotopeAbundance(G4int Z, G4int N) const
{
  return elmBuilder->GetIsotopeAbundance(Z, N);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4int G4NistManager::GetNistFirstIsotopeN(G4int Z) const
{
  return elmBuilder->GetNistFirstIsotopeN(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4int G4NistManager::GetNumberOfNistIsotopes(G4int Z) const
{
  return elmBuilder->GetNumberOfNistIsotopes(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline const std::vector<G4String>& G4NistManager::GetNistElementNames() const
{
  return elmBuilder->GetElementNames();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetMeanIonisationEnergy(G4int Z) const
{
  return matBuilder->GetMeanIonisationEnergy(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetNominalDensity(G4int Z) const
{
  return matBuilder->GetNominalDensity(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline void G4NistManager::PrintElement(G4int Z) const
{
  elmBuilder->PrintElement(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::GetMaterial(std::size_t index) const
{
  return (index < theMaterialTable->size()) ? (*theMaterialTable)[index] : nullptr;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4int G4NistManager::GetVerbose() const
{
  return verbose;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::FindMaterial(const G4String& name) const
{
  return matBuilder->FindMaterial(name);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::FindOrBuildMaterial(const G4String& name, G4bool, G4bool warning)
{
  return matBuilder->FindOrBuildMaterial(name, warning);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::FindSimpleMaterial(G4int Z) const
{
  return matBuilder->FindSimpleMaterial(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::FindOrBuildSimpleMaterial(G4int Z, G4bool warning)
{
  return matBuilder->FindOrBuildSimpleMaterial(Z, warning);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::ConstructNewMaterial(const G4String& name,
                                                       const std::vector<G4String>& elm,
                                                       const std::vector<G4int>& nbAtoms,
                                                       G4double dens, G4bool, G4State state,
                                                       G4double T, G4double P)

{
  return matBuilder->ConstructNewMaterial(name, elm, nbAtoms, dens, state, T, P);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::ConstructNewMaterial(const G4String& name,
                                                       const std::vector<G4String>& elm,
                                                       const std::vector<G4double>& w,
                                                       G4double dens, G4bool, G4State state,
                                                       G4double T, G4double P)
{
  return matBuilder->ConstructNewMaterial(name, elm, w, dens, state, T, P);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::ConstructNewGasMaterial(const G4String& name,
                                                          const G4String& nameNist, G4double temp,
                                                          G4double pres, G4bool)
{
  return matBuilder->ConstructNewGasMaterial(name, nameNist, temp, pres);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4Material* G4NistManager::ConstructNewIdealGasMaterial(const G4String& name,
                                                               const std::vector<G4String>& elm,
                                                               const std::vector<G4int>& nbAtoms,
                                                               G4bool, G4double T, G4double P)
{
  return matBuilder->ConstructNewIdealGasMaterial(name, elm, nbAtoms, T, P);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline void G4NistManager::ListMaterials(const G4String& list) const
{
  matBuilder->ListMaterials(list);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline const std::vector<G4String>& G4NistManager::GetNistMaterialNames() const
{
  return matBuilder->GetMaterialNames();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetZ13(G4double A) const
{
  return g4pow->A13(A);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetZ13(G4int Z) const
{
  return g4pow->Z13(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetA27(G4int Z) const
{
  return (0 <= Z && Z < 101) ? POWERA27[Z] : g4pow->powZ(Z, 0.27);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetLOGZ(G4int Z) const
{
  return g4pow->logZ(Z);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

inline G4double G4NistManager::GetLOGAMU(G4int Z) const
{
  return (0 <= Z && Z < 101) ? LOGAZ[Z] : 0.0;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#endif
