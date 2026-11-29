/* ---------------------------------- */
/*    Frascati, March 17th, 2016.     */
/*                                    */
/*       author: Silvia Pisano        */
/*        pisanos@jlab.org            */
/*    silvia.pisano@lnf.infn.it       */
/* ---------------------------------- */

#pragma cling add_include_path("/w/hallb-scshelf2102/clas12/bulgakov/projects/rga_valera/IncEG_upl")

#include "DisFunctions.C"
#include "GenFunctions.C"
#include "InclusiveRateAnalysis.C"   // <-- pulls in the method bodies

#include <iostream>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>


void generate_lund_events() {


  const Double_t beamE = 6.395;
  Double_t theta_min, theta_max, theta_step;
  Double_t p_min, p_max, p_step;
  Int_t start_number;
  Int_t totalEvents = 2000000;
  Int_t eventsPerFile = 20000;
  const Double_t vz_min = -5.5;  // cm
  const Double_t vz_max = -0.5;  // cm

  start_number = 0;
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

  t->PrepareOutput("");
  t->BookHistos();
  t->SetLuminosity( pow( 10, 35 ) );
  t->ReadDataFile();
  t->PlotCrossSectionDependences();
  t->GeneratePseudoData(totalEvents, eventsPerFile,
                        "/lustre24/expphy/volatile/clas12/bulgakov/lund_files/inclusive_EG_lund/rgk_6_395GeV",
                        start_number, theta_min, theta_max, p_min, p_max, vz_min, vz_max);
  t->CompareGenEventsToOriginal();
  t->SaveOutput();
  delete t;
  
}
