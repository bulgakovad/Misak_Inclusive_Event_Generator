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

  float beamE = 6.500;
  Double_t theta_min, theta_max;
  Double_t p_min, p_max;
  Int_t start_number;
  Int_t totalEvents = 40000;
  Int_t eventsPerFile = 5000;

    //6.5 GeV
    t->SetKinematicLimits(7., 38., 0.05, 1.0, 6.500, 0.05, 41652, 6.500);
    t->SetFile("cross_section_data/data_7_38_6.500GeV.dat");
      
      
    // before elas peak and param upd
    //t->SetKinematicLimits(5., 40., 0.05, 1.4, 10.602, 0.002, 1631623, 10.604);
    //t->SetFile("cross_section_data/data_5_35_0.05_1.4_10.6_0.002IncParamAdj_iter2.dat");


  //cout << beamE <<endl;
  //cout <<  Form("/w/hallb-scifs17exp/clas12/markov/LUND/lustre/expphy/%3.1fGeV/InclusiveElastic/", beamE) << endl;
  
  t->PrepareOutput("");
  t->BookHistos();
  t->SetLuminosity( pow( 10, 35 ) );
  t->ReadDataFile();
  t->PlotCrossSectionDependences();
  start_number = 0;
  theta_min = 7.;
  theta_max = 38;
  p_min = 1.0;
  p_max = 6.500;
  t->GeneratePseudoData(totalEvents, eventsPerFile, Form("l"), start_number, theta_min, theta_max, p_min, p_max);

  t->CompareGenEventsToOriginal();
  t->SaveOutput();
  delete t;
  
}
