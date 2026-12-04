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
//
//
// Author: Arnaud Huber (huber@lp2ib.in2p3.fr)
//
// History:
// -----------
// end of 2026 A. Huber     Created
//
// -------------------------------------------------------------------

/**
 * @file ML_LWFA.cc
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 * @brief Main program for the ML_LWFA simulation using Geant4.
 */

/** Include necessary Geant4 headers and project-specific headers */
#include "ActionInitialization.hh"
#include "Physics.hh"
#include "PrimaryGeneratorAction.hh"
#include "SteppingAction.hh"
#include "TFileMerger.h"

#include "G4Filesystem.hh"
#include "G4MTRunManager.hh"
#include "G4UIExecutive.hh"
#include "G4VisExecutive.hh"

#include <string>
#include <system_error>
#include <thread>
#include <vector>

/**
 * @brief Main function of the ML_LWFA program.
 * @param argc Number of command-line arguments
 * @param argv Array of command-line arguments
 * @return Exit code (0 = success, 1 = failure)
 *
 * This program can run in 3 modes:
 * 1. Visualization mode: `./ML_LWFA`
 * 2. Batch mode ST : `./ML_LWFA [outputFile] [nEvents] [macro] `
 * 3. Batch mode MT : `./ML_LWFA [outputFile] [nEvents] [macro] [nThread]`
 */
G4int main(G4int argc, char** argv)
{
  /** Output file name */
  G4String outputFile;

  /** Total number of particles to simulate (for batch mode) */
  size_t TotalNParticles = 0;

  /** Number of CPU cores available */
  size_t Ncores = std::thread::hardware_concurrency();

  /** Pointer to the Geant4 run manager (single or multi-threaded) */
  G4RunManager* runManager = nullptr;

  /** Determine execution mode */
  if (argc == 1)  // VISUALIZATION MODE
  {
    outputFile = "visu";
    runManager = new G4RunManager();
    Ncores = 1;
  }
  else if (argc == 4)  // BATCH MODE ST
  {
    outputFile = argv[1];
    TotalNParticles = std::stoul(argv[2]);
    Ncores = 1;

    runManager = new G4RunManager();
  }
  else if (argc == 5)  // BATCH MODE MT
  {
    outputFile = argv[1];
    TotalNParticles = std::stoul(argv[2]);
    Ncores = std::stoul(argv[4]);

    /** Multi-threaded mode */
    if (Ncores > 0)
    {
      runManager = new G4MTRunManager();
      runManager->SetNumberOfThreads(Ncores);
    }
    else
    {
      G4Exception("Main", "main0001", FatalException,
                  "Number of thread [5th parameter] must be >0.");
    }
  }
  else
  {
    G4Exception("Main", "main0002", FatalException,
                "Problem with input arguments. Usage: ./ML_LWFA [ROOT file name] [events] "
                "[macro] ST MODE\n"
                "Problem with input arguments. Usage: ./ML_LWFA [ROOT file name] [events] "
                "[macro] [Number of threads] MT MODE");
    return 1;
  }

  /** Setup geometry */
  auto* GeomCons = new DetectorConstruction;
  runManager->SetUserInitialization(GeomCons);

  /** Initialize physics */
  runManager->SetUserInitialization(new Physics);

  /** Initialize user actions */
  runManager->SetUserInitialization(
    new ActionInitialization(outputFile.c_str(), TotalNParticles, GeomCons));

  /** Initialize visualization manager */
  auto* visManager = new G4VisExecutive;
  visManager->Initialize();

  /** Initialize Geant4 kernel */
  runManager->Initialize();

  /** Get UI manager pointer */
  G4UImanager* UI = G4UImanager::GetUIpointer();

  /** Visualization mode: launch interactive session */
  if (argc == 1)
  {
    G4UIExecutive* ui = new G4UIExecutive(argc, argv);
    UI->ApplyCommand("/control/execute vis.mac");
    ui->SessionStart();
    delete ui;
  }
  /** Batch mode: execute macro and run simulation */
  else
  {
    G4String command = "/control/execute ";
    G4String macro = argv[3];
    UI->ApplyCommand(command + macro);

    G4String runCommand = "/run/beamOn " + G4String(argv[2]);
    UI->ApplyCommand(runCommand);
  }

  /** Collect the output: merge in MT mode, rename the single file otherwise */
  const std::string baseName = std::string(outputFile);
  const std::string mergedName = baseName + ".root";

  if (argc == 5)
  {
    std::vector<std::string> tmpFiles;
    for (size_t i = 0; i <= Ncores; ++i)
    {
      tmpFiles.push_back(baseName + "_" + std::to_string(i) + ".root");
    }

    TFileMerger merger(false);
    merger.OutputFile(mergedName.c_str(), "RECREATE");
    for (const auto& f : tmpFiles)
    {
      if (G4fs::exists(f)) merger.AddFile(f.c_str());
    }

    if (merger.Merge())
    {
      /** Clean up temporary files only if the merge succeeded */
      for (const auto& f : tmpFiles)
      {
        std::error_code ec;
        G4fs::remove(f, ec);
      }
    }
    else
    {
      G4cerr << "ERROR: merging of ROOT files failed, temporary files kept" << G4endl;
    }
  }
  else
  {
    /** Sequential mode: a single file is written, no merge needed.
        The thread id used in the file name depends on how Geant4 was built
        (SEQUENTIAL_ID or MASTER_ID), so all candidates are tested. */
    bool found = false;
    for (int i = -1; i <= 1 && !found; ++i)
    {
      const std::string name = baseName + "_" + std::to_string(i) + ".root";
      if (G4fs::exists(name))
      {
        std::error_code ec;
        G4fs::rename(name, mergedName, ec);
        if (ec)
        {
          G4cerr << "ERROR: cannot rename " << name << ": " << ec.message() << G4endl;
        }
        found = true;
      }
    }
    if (!found)
    {
      G4cerr << "ERROR: no output ROOT file found for " << baseName << G4endl;
    }
  }

  /** Final cleanup */
  delete visManager;
  delete runManager;

  return 0;
}
