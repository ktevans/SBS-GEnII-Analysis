#include <TMath.h>
#include <TF1.h>
#include <TSystem.h>
#include <TChain.h>
#include <TString.h>
#include <TNtuple.h>
#include <iostream>
#include <sstream>
#include <fstream>
#include <TH2.h>
#include <TStyle.h>
#include <TGraph.h>
#include <TROOT.h>
#include <TMath.h>
#include <TLegend.h>
#include <TPaveLabel.h>
#include <TProfile.h>
#include <TPolyLine.h>
#include <TObjArray.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <math.h>
#include <stack>

void CS_HCalMin_QE_comp(const char *kinematic, int kin)
{

  gErrorIgnoreLevel = kError; // Ignores all ROOT warnings

  TString inputfile = Form("/volatile/halla/sbs/ktevans/pass3/QE_data_%s_sbs100p_nucleon_np_model2.root",kinematic);
  //TString inputfile = Form("outfiles/QE_data_%s_sbs100p_nucleon_np_model2.root",kinematic);

  std::vector<double> hcal_range = {0.1,0.12,0.14,0.16,0.18,0.2,0.22,0.24,0.26,0.28,0.3,0.32,0.34,0.36};
  int Ncuts = hcal_range.size() -1;

  double dx_out, dy_out, W2_out;
  int helicity_out;
  TString outFiles[Ncuts];
  TString outfile;

  for (int i = 0; i < Ncuts; i++)
  {
    outFiles[i] = Form("outfiles/parsed_GEn_%s_HCalMin%d_He3_dxdy.root",kinematic,i);
  }

  TChain* T = new TChain("Tout");
  T->Add(inputfile);

  double bb_tr_r_x;         T->SetBranchAddress("bb.tr.r_x", &bb_tr_r_x);
  double bb_tr_r_th;        T->SetBranchAddress("bb.tr.r_th", &bb_tr_r_th);
  double e_kine_W2;         T->SetBranchAddress("e.kine.W2", &e_kine_W2);
  double adc_coin;          T->SetBranchAddress("adc.coin", &adc_coin);
  int helicity;             T->SetBranchAddress("helicity", &helicity);
  double bb_ps_e;           T->SetBranchAddress("bb.ps.e", &bb_ps_e);
  double bb_sh_e;           T->SetBranchAddress("bb.sh.e", &bb_sh_e);
  double sbs_hcal_e;        T->SetBranchAddress("sbs.hcal.e", &sbs_hcal_e);
  double bb_tr_p;           T->SetBranchAddress("bb.tr.p", &bb_tr_p);
  double bb_tr_vz;          T->SetBranchAddress("bb.tr.vz", &bb_tr_vz);
  double bb_gr_clus_track;  T->SetBranchAddress("bb.grinch_tdc.clus.trackindex", &bb_gr_clus_track);
  double bb_gr_clus_size;   T->SetBranchAddress("bb.grinch_tdc.clus.size", &bb_gr_clus_size);
  //int pass_global;        T->SetBranchAddress("passGlobal", &pass_global);
  double dx_hcal;           T->SetBranchAddress("dx", &dx_hcal);
  double dy_hcal;           T->SetBranchAddress("dy", &dy_hcal);
  int IHWP;                 T->SetBranchAddress("IHWP", &IHWP);
  double he3pol;            T->SetBranchAddress("He3Pol", &he3pol);

  double optics_valid_min;
  double optics_valid_max;
  double coin_mean;
  double coin_sigma;
  double hcal_e_min;
  double he3pol_min;
  double dy_hcal_min;
  double dy_hcal_max;
  double W2_min;
  double W2_max;
  double EovP_bound;
  double hcal_min;

  int IHWP_flip;

  if(kin==2)
  {
    optics_valid_min = -0.35;
    optics_valid_max = 0.34;
    coin_mean = -0.47385;
    coin_sigma = 1.18;
    hcal_e_min = 0.05;
    he3pol_min = 15.0;
    dy_hcal_min = -1.2;
    dy_hcal_max = 0.9;
    W2_min = 0.4;
    W2_max = 1.6;
    EovP_bound = 0.3;
    hcal_min = 0.025;
    IHWP_flip = 1;
    std::cout << "\nYou are replaying GEN2!\n";
  }
  else if(kin==3)
  {
    optics_valid_min = -0.35;
    optics_valid_max = 0.33;
    coin_mean = -0.0115;
    coin_sigma = 1.298;
    hcal_e_min = 0.05;
    he3pol_min = 15.0;
    dy_hcal_min = -0.6;
    dy_hcal_max = 0.7;
    W2_min = -0.2;
    W2_max = 1.3;
    EovP_bound = 0.3;
    hcal_min = 0.025;
    IHWP_flip = -1;
    std::cout << "\nYou are replaying GEN3!\n";
  }
  else if(kin==4)
  {
    optics_valid_min = -0.36;
    optics_valid_max = 0.30;
    coin_mean = -0.3645;
    coin_sigma = 1.218;
    hcal_e_min = 0.05;
    he3pol_min = 25.0;
    dy_hcal_min = -0.5;
    dy_hcal_max = 0.5;
    W2_min = 0.4;
    W2_max = 1.3;
    EovP_bound = 0.2;
    hcal_min = 0.025;
    IHWP_flip = -1;
    std::cout << "\nYou are replaying GEN4a!\n";
  }
  else if(kin==5)
  {
    optics_valid_min = -0.37;
    optics_valid_max = 0.32;
    coin_mean = -0.3216;
    coin_sigma = 1.1938;
    hcal_e_min = 0.05;
    he3pol_min = 25.0;
    dy_hcal_min = -0.45;
    dy_hcal_max = 0.5;
    W2_min = 0.55;
    W2_max = 1.6;
    EovP_bound = 0.2;
    hcal_min = 0.025;
    IHWP_flip = -1;
    std::cout << "\nYou are replaying GEN4b!\n";
  }
  else
  {
    optics_valid_min = -2.0;
    optics_valid_max = 2.0;
    coin_mean = 0.0;
    coin_sigma = 400.0;
    hcal_e_min = 0.05;
    he3pol_min = 15.0;
    dy_hcal_min = -2.0;
    dy_hcal_max = 2.0;
    W2_min = -2.0;
    W2_max = 4.0;
    EovP_bound = 0.3;
    hcal_min = 0.025;
    IHWP_flip = 1;
    std::cout << "\nWhatever you are replaying does not have the proper cuts applied...\n";
  }

  //Scan through all the entries in the TChain T
  //If the rootfiles are empty or don't exist, there will be 0 entries
  //If there are entries, then print out how many
  if(T->GetEntries()==0)
  {
    std::cerr << "\n --- No ROOT file found!! --- \n\n";
    throw;
  }
  else std::cout << "\nFound " << T->GetEntries() << " events. Starting analysis.. \n";

  for (int j=0; j<Ncuts; j++)
  {
    outfile = outFiles[j];
    TFile *fout = new TFile(outfile,"RECREATE");
    TTree *T_data = new TTree("T_data", "Analysis Data Tree");
    T_data->Branch("dx", &dx_out, "dx/D");
    T_data->Branch("dy", &dy_out, "dy/D");
    T_data->Branch("W2", &W2_out, "W2/D");
    T_data->Branch("helicity", &helicity_out, "helicity/I");

    //Loop over all events to fill the histogram
    for (size_t iev = 0; iev < T->GetEntries(); iev++)
    {
      T->GetEntry(iev);

      if(sbs_hcal_e>hcal_range[j] && he3pol>=he3pol_min && abs(helicity)==1 && dy_hcal>dy_hcal_min && dy_hcal<dy_hcal_max && bb_gr_clus_track==0 && e_kine_W2>W2_min && e_kine_W2<W2_max && bb_gr_clus_size>=3.0 && (bb_tr_r_x-0.9*bb_tr_r_th)>optics_valid_min && (bb_tr_r_x-0.9*bb_tr_r_th)<optics_valid_max && abs(adc_coin-coin_mean)<(3*coin_sigma) && bb_ps_e>0.2 && abs(((bb_ps_e+bb_sh_e)/bb_tr_p)-1.0)<EovP_bound)
      {

          dx_out = dx_hcal;
          dy_out = dy_hcal;

          W2_out = e_kine_W2;
          helicity_out = helicity * (IHWP * IHWP_flip);
          T_data->Fill();
      }


    }//end event loop

    fout->Write();
    delete T_data;
    delete fout;

    std::cout << "\n Root file created for HCal energy minimum cut at e = "<< hcal_range[j] <<" GeV. \n";

  }//end loop through cut list

}
