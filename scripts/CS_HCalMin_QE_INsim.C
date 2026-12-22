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
#include <vector>

void CS_HCalMin_QE_INsim(const char *kinematic)
{

  gErrorIgnoreLevel = kError; // Ignores all ROOT warnings

  TString inputfile = Form("/volatile/halla/sbs/ktevans/2026SIM/QE_sim_%s_sbs100p_nucleon_np_model2_inelastic.root",kinematic);

  TChain* T = new TChain("Tout");
  T->Add(inputfile);

  double e_kine_W2;         T->SetBranchAddress("W2", &e_kine_W2);
  double bb_ps_e;           T->SetBranchAddress("ePS", &bb_ps_e);
  double bb_sh_e;           T->SetBranchAddress("eSH", &bb_sh_e);
  double bb_tr_p;           T->SetBranchAddress("trP", &bb_tr_p);
  double bb_tr_vz;          T->SetBranchAddress("vz", &bb_tr_vz);
  double sbs_hcal_e;        T->SetBranchAddress("eHCAL", &sbs_hcal_e);
  double dx_hcal;           T->SetBranchAddress("dx", &dx_hcal);
  double dy_hcal;           T->SetBranchAddress("dy", &dy_hcal);
  double fnucl_hcal;        T->SetBranchAddress("fnucl", &fnucl_hcal);
  double weight_hcal;       T->SetBranchAddress("weight", &weight_hcal);

  if(T->GetEntries()==0)
  {
    std::cerr << "\n --- No ROOT file found!! --- \n\n";
    throw;
  }
  else std::cout << "\nFound " << T->GetEntries() << " events. Starting analysis.. \n";

  std::vector<double> hcal_range = {0.1,0.12,0.14,0.16,0.18,0.2,0.22,0.24,0.26,0.28,0.3,0.32,0.34,0.36};
  int Ncuts = hcal_range.size() -1;

  TString outFiles[Ncuts];

  for (int i = 0; i < Ncuts; i++)
  {
    outFiles[i] = Form("outfiles/parsed_SIM_IN_GEn_%s_HCalMin%d_He3_dxdy.root",kinematic,i);
  }

  TString outfile;
  double dx_out, dy_out, fnucl_out, weight_out, epx_out, epy_out, epz_out, npx_out, npy_out, npz_out, W2_out;

  for (int j = 0; j<Ncuts; j++)
  {
    outfile = outFiles[j];
    TFile *fout = new TFile(outfile,"RECREATE");
    TTree *T_sim = new TTree("T_sim", "Analysis Data Tree");

    T_sim->Branch("dx", &dx_out, "dx/D");
    T_sim->Branch("dy", &dy_out, "dy/D");
    T_sim->Branch("fnucl", &fnucl_out, "fnucl/D");
    T_sim->Branch("weight", &weight_out, "weight/D");
    T_sim->Branch("W2", &W2_out, "W2/D");

    for (size_t iev = 0; iev < T->GetEntries(); iev++)
    {
      T->GetEntry(iev);

      //GEN2
      //if(e_kine_W2<1.6 && e_kine_W2>0.4 && bb_ps_e>0.2 && abs(((bb_ps_e+bb_sh_e)/bb_tr_p)-1.0)<0.3 && abs(bb_tr_vz)<0.27 && sbs_hcal_e>0.025 && abs(dy_hcal)<0.88)
      //GEN3
      //if(e_kine_W2>-0.2 && e_kine_W2<1.3 && bb_ps_e>0.2 && abs(((bb_ps_e+bb_sh_e)/bb_tr_p)-1)<0.3 && abs(bb_tr_vz)<0.27 && sbs_hcal_e>0.025 && dy_hcal>-0.8 && dy_hcal<1.8)
      //GEN4a
      if(e_kine_W2>0.4 && e_kine_W2<1.3 && bb_ps_e>0.2 && abs(((bb_ps_e+bb_sh_e)/bb_tr_p)-1)<0.2 && abs(bb_tr_vz)<0.27 && sbs_hcal_e>0.025 && dy_hcal>-0.5 && dy_hcal<0.5 && sbs_hcal_e>hcal_range[j])
      {

        dx_out = dx_hcal;
        dy_out = dy_hcal;
        fnucl_out = fnucl_hcal;
        weight_out = weight_hcal;
        W2_out = e_kine_W2;

        T_sim->Fill();
      }
    }//end event loop

    fout->Write();
    delete T_sim;
    delete fout;

    std::cout << "\n Root file created for HCal Energy maximum cut at e = "<< hcal_range[j] <<" GeV. \n";

  }//end loop through cut list

}
