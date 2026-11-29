/* ---------------------------------- */
/*    Frascati, March 17th, 2016.     */
/*                                    */
/*       author: Silvia Pisano        */
/*        pisanos@jlab.org            */
/*    silvia.pisano@lnf.infn.it       */
/* ---------------------------------- */

// root -b -q generate_lund_events.C

#pragma cling add_include_path(".")

#include "DisFunctions.C"
#include "GenFunctions.C"
#include "InclusiveRateAnalysis.C"   // <-- pulls in the method bodies

#include <iostream>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <TSystem.h>


void generate_lund_events(Int_t job = -1) {


  const Double_t beamE = 6.395;
  Double_t theta_min, theta_max, theta_step;
  Double_t p_min, p_max, p_step;
  const Int_t jobCount = 20;
  const Int_t eventsPerFile = 5000;
  const Int_t fullRunEvents = 50000000;
  const Int_t eventsPerJob = fullRunEvents / jobCount;
  static_assert(fullRunEvents % (jobCount * eventsPerFile) == 0,
                "Each parallel job must write a whole number of LUND files");
  if (job < -1 || job >= jobCount) {
    throw std::invalid_argument("LUND job index must be in the range 0 to 19");
  }
  const Int_t totalEvents = job < 0 ? fullRunEvents : eventsPerJob;
  const Int_t start_number = job < 0 ? 0 : job * (eventsPerJob / eventsPerFile);
  const Double_t vz_min = -5.5;  // cm
  const Double_t vz_max = -0.5;  // cm

  const char* outputDirectory = "/home/bulgakov/volat/lund_files/inclusive_EG_lund/rgk_6_395GeV";
  const char* monitorPath = nullptr;
  if (job >= 0) {
    outputDirectory = gSystem->Getenv("LUND_OUTPUT_DIR");
    if (!outputDirectory || !*outputDirectory || gSystem->AccessPathName(outputDirectory, kWritePermission)) {
      throw std::runtime_error("LUND_OUTPUT_DIR must name a writable run directory");
    }
    monitorPath = gSystem->Getenv("LUND_MONITOR_PATH");
    if (!monitorPath || !*monitorPath) {
      throw std::runtime_error("LUND_MONITOR_PATH must name the worker's ROOT monitoring file");
    }
    gRandom->SetSeed(10000 + job);
  }
  theta_min = 5.00;
  theta_max = 40.00;
  theta_step = 0.050;
  p_min = 1.000;
  p_max = 6.350;
  p_step = 0.002;
  const char* filename = "cross_section_data/my_rgk_6.395GeV_table.dat";
  Int_t nLines = 0;
  {
    std::ifstream table(filename);
    if (!table) {
      throw std::runtime_error(std::string("Cannot open cross-section table: ") + filename);
    }

    std::string line;
    std::size_t lineNumber = 0;
    while (std::getline(table, line)) {
      ++lineNumber;
      if (line.find_first_not_of(" \t\r") == std::string::npos) continue;

      std::istringstream row(line);
      for (int column = 0; column < 8; ++column) {
        double value;
        if (!(row >> value) || !std::isfinite(value)) {
          throw std::runtime_error(std::string(filename) + ": invalid number on line " +
                                   std::to_string(lineNumber));
        }
      }
      std::string extra;
      if (row >> extra) {
        throw std::runtime_error(std::string(filename) + ": extra data on line " +
                                 std::to_string(lineNumber));
      }
      ++nLines;
    }
    if (table.bad() || nLines == 0) {
      throw std::runtime_error(std::string("Cannot read cross-section table: ") + filename);
    }
  }

  auto t = new InclusiveRateAnalysis();
  t->SetKinematicLimits(theta_min, theta_max, theta_step, p_min, p_max, p_step, nLines, beamE);
  t->SetFile(filename);
  std::cout << "Cross-section table: " << filename << " (" << nLines << " rows)\n";

  t->PrepareOutput("", monitorPath);
  t->BookHistos();
  t->SetLuminosity( pow( 10, 35 ) );
  t->ReadDataFile();
  t->PlotCrossSectionDependences();
  t->GeneratePseudoData(totalEvents, eventsPerFile, outputDirectory,
                        start_number, theta_min, theta_max, p_min, p_max, vz_min, vz_max);
  t->CompareGenEventsToOriginal();
  t->SaveOutput();
  delete t;
  if (job >= 0) std::cout << "LUND job " << job << " complete.\n";
  
}
