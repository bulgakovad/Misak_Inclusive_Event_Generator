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


void generate_lund_events() {


  auto t = new InclusiveRateAnalysis();

  float beamE = 6.600;
  Double_t theta_min, theta_max, theta_step;
  Double_t p_min, p_max, p_step;
  Int_t nLines;
  Int_t start_number;
  Int_t totalEvents = 2000000;
  Int_t eventsPerFile = 20000;
  const Double_t vz_min = -5.5;  // cm
  const Double_t vz_max = -0.5;  // cm

  start_number = 0;
  theta_min = 5.00;
  theta_max = 40.00;
  theta_step = 0.040;
  p_min = 1.500;
  p_max = 6.260;
  p_step = 0.002;
  nLines = 1261990;


    //6.6 GeV
  t->SetKinematicLimits(theta_min, theta_max, theta_step, p_min, p_max, p_step, nLines, beamE);
  const char* filename = Form("cross_section_data/data_%.1fGeV_%0.1f_%0.1f_%0.1f_%0.2f.dat", beamE, theta_min, theta_max, p_min, p_max);
  t->SetFile(filename);
  cout << "File name: " << filename << endl;
      
  
  
  t->PrepareOutput("");
  t->BookHistos();
  t->SetLuminosity( pow( 10, 35 ) );
  t->ReadDataFile();
  t->PlotCrossSectionDependences();
  t->GeneratePseudoData(totalEvents, eventsPerFile,
                        "/lustre24/expphy/volatile/clas12/bulgakov/lund_files/inclusive_EG_lund/rgk_6_6GeV",
                        start_number, theta_min, theta_max, p_min, p_max, vz_min, vz_max);
  t->CompareGenEventsToOriginal();
  t->SaveOutput();
  delete t;
  
}
