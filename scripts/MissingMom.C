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

void MissingMom(const char *kinematic, int kin)
{

  gErrorIgnoreLevel = kError; // Ignores all ROOT warnings

  TString inputfile = Form("outfiles/parsed_SIM_GEn_%s_He3_dxdy.root",kinematic);
  TString outputfile = Form("plots/parsed_GEn_pass3_%s_simulation.pdf",kinematic);
  TString outfile = Form("outfiles/parsed_GEn_pass3_%s_simulation.root",kinematic);
  TFile *fout = new TFile(outfile,"RECREATE");

  TTree *T_out = new TTree("Tout", "Simulation Data Tree");

  double dx_out, dy_out, epx_out, epy_out, epz_out, fnucl_out, npx_out, npy_out, npz_out, weight_out;
  T_out->Branch("dx",     &dx_out,     "dx/D");
  T_out->Branch("dy",     &dy_out,     "dy/D");
  //T_out->Branch("W2",     &W2_out,     "W2/D");

  double missing_mom, pol_p, pol_n, pol_p_w, pol_n_w;
  T_out->Branch("missing_mom",   &missing_mom,   "missing_mom/D");
  T_out->Branch("pol_p",         &pol_p,         "pol_p/D");
  T_out->Branch("pol_n",         &pol_n,         "pol_n/D");
  T_out->Branch("pol_p_w",       &pol_p_w,       "pol_p_w/D");
  T_out->Branch("pol_n_w",       &pol_n_w,       "pol_n_w/D");

  TChain* T = new TChain("T_sim");
  T->Add(inputfile);

  double dx;         T->SetBranchAddress("dx", &dx);
  double dy;         T->SetBranchAddress("dy", &dy);
  double W2;         T->SetBranchAddress("W2", &W2);
  //double ePS;        T->SetBranchAddress("ePS", &ePS);
  double epx;        T->SetBranchAddress("epx", &epx);
  double epy;        T->SetBranchAddress("epy", &epy);
  double epz;        T->SetBranchAddress("epz", &epz);
  double fnucl;      T->SetBranchAddress("fnucl", &fnucl);
  double npx;        T->SetBranchAddress("npx", &npx);
  double npy;        T->SetBranchAddress("npy", &npy);
  double npz;        T->SetBranchAddress("npz", &npz);
  double weight;     T->SetBranchAddress("weight", &weight);

  double dx_p_shift;
  double dx_n_shift;
  double beam_e;
  double n_min;
  double n_max;
  double dx_p_cut;
  double dx_n_cut;
  double dx_n_lim1;
  double dx_n_lim2;
  double dx_p_lim1;
  double dx_min;

  if (kin == 2)
  {
    dx_p_shift = 0.08;//0.475;
    dx_n_shift = -0.01;//0.112;
    beam_e = 4.291;
    n_min = -0.95;
    n_max = 0.95;
    dx_p_cut = -0.9;
    dx_n_cut = -1.2;
    dx_n_lim1 = -2.0;
    dx_n_lim2 = 2.0;
    dx_p_lim1 = 0.2;
    dx_min = -4.0;
  }

  if (kin == 3)
  {
    dx_p_shift = 0.034;
    dx_n_shift = 0.0007;
    beam_e = 6.373;
    n_min = -0.5;
    n_max = 0.5;
    dx_p_cut = 0.0;
    dx_n_cut = -1.0;
    dx_n_lim1 = -1.0;
    dx_n_lim2 = 1.4;
    dx_p_lim1 = -0.2;
    dx_min = -4.0;
  }

  if (kin == 4)
  {
    dx_p_shift = 0.0;
    dx_n_shift = 0.7;
    beam_e = 8.448;
    n_min = -0.3;
    n_max = 0.3;
    dx_p_cut = 0.0;
    dx_n_cut = -1.0;
    dx_n_lim1 = -1.0;
    dx_n_lim2 = 1.4;
    dx_p_lim1 = 0.0;
    dx_min = -3.0;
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

  TH1D* h_missMom_p = new TH1D("h_missMom_p", ";h_missMom_p", 85, 0.0, 0.85);
  h_missMom_p->GetXaxis()->SetTitle("Proton Initial Momentum [GeV]");
  h_missMom_p->SetTitle("Proton Initial Momentum");

  TH1D* h_missMom_n = new TH1D("h_missMom_n", ";h_missMom_n", 85, 0.0, 0.85);
  h_missMom_n->GetXaxis()->SetTitle("Neutron Initial Momentum [GeV]");
  h_missMom_n->SetTitle("Neutron Initial Momentum");
  
  TH1D* h_dx_p = new TH1D("h_dx_p", ";dx_p", 140.0, dx_min, 3.0);
  h_dx_p->GetXaxis()->SetTitle("dx [m]");
  h_dx_p->SetTitle("dx for Protons");

  TH1D* h_dx_n = new TH1D("h_dx_n", ";dx_n", 140.0, dx_min, 3.0);
  h_dx_n->GetXaxis()->SetTitle("dx [m]");
  h_dx_n->SetTitle("dx for Neutrons");

  TH2D* h_dx_missing_mom_p = new TH2D("h_dx_missing_mom_p", ";h_dx_missing_mom_p", 140.0, dx_min, 3.0, 80.0, 0.0, 0.4);
  h_dx_missing_mom_p->GetXaxis()->SetTitle("dx [m]");
  h_dx_missing_mom_p->GetYaxis()->SetTitle("Missing Momentum [GeV]");
  h_dx_missing_mom_p->SetTitle("dx for Protons");

  TH2D* h_dx_missing_mom_n = new TH2D("h_dx_missing_mom_n", ";h_dx_missing_mom_n", 140.0, dx_min, 3.0, 80.0, 0.0, 0.4);
  h_dx_missing_mom_n->GetXaxis()->SetTitle("dx [m]");
  h_dx_missing_mom_n->GetYaxis()->SetTitle("Missing Momentum [GeV]");
  h_dx_missing_mom_n->SetTitle("dx for Neutrons");

  TH2D* h_dy_missing_mom_p = new TH2D("h_dy_missing_mom_p", ";h_dy_missing_mom_p", 140.0, -2.0, 2.0, 80.0, 0.0, 0.4);
  h_dy_missing_mom_p->GetXaxis()->SetTitle("dy [m]");
  h_dy_missing_mom_p->GetYaxis()->SetTitle("Missing Momentum [GeV]");
  h_dy_missing_mom_p->SetTitle("dy for Protons");

  TH2D* h_dy_missing_mom_n = new TH2D("h_dy_missing_mom_n", ";h_dy_missing_mom_n", 140.0, -2.0, 2.0, 80.0, 0.0, 0.4);
  h_dy_missing_mom_n->GetXaxis()->SetTitle("dy [m]");
  h_dy_missing_mom_n->GetYaxis()->SetTitle("Missing Momentum [GeV]");
  h_dy_missing_mom_n->SetTitle("dy for Neutrons");

  TH2D* h_dx_pol_p = new TH2D("h_dx_pol_p", ";h_dx_pol_p", 140.0, dx_min, 3.0, 80.0, -0.5, 1.5);
  h_dx_pol_p->GetXaxis()->SetTitle("dx [m]");
  h_dx_pol_p->GetYaxis()->SetTitle("Nucleon Effective Polarization");
  h_dx_pol_p->SetTitle("dx for Protons");

  TH2D* h_dx_pol_p_low = new TH2D("h_dx_pol_p_low", ";h_dx_pol_p_low", 140.0, -4.0, 3.0, 80.0, -0.5, 1.5);
  TH2D* h_dx_pol_p_high = new TH2D("h_dx_pol_p_high", ";h_dx_pol_p_high", 140.0, -4.0, 3.0, 80.0, -0.5, 1.5);
  TProfile* h_prof_pol_p_low = new TProfile("h_prof_pol_p_low", "pol_prof_p_low", 70.0, -4.0, 3.0, -0.5, 1.5);
  TProfile* h_prof_pol_p_high = new TProfile("h_prof_pol_p_high", "pol_prof_p_high", 70.0, -4.0, 3.0, -0.5, 1.5);

  TH2D* h_dx_pol_n = new TH2D("h_dx_pol_n", ";h_dx_pol_n", 140.0, -4.0, 3.0, 80.0, -0.5, 1.5);
  h_dx_pol_n->GetXaxis()->SetTitle("dx [m]");
  h_dx_pol_n->GetYaxis()->SetTitle("Nucleon Effective Polarization");
  h_dx_pol_n->SetTitle("dx for Neutrons");

  TH2D* h_dx_pol_n_low = new TH2D("h_dx_pol_n_low", ";h_dx_pol_n_low", 140.0, dx_min, 3.0, 80.0, -0.5, 1.5);
  TH2D* h_dx_pol_n_high = new TH2D("h_dx_pol_n_high", ";h_dx_pol_n_high", 140.0, dx_min, 3.0, 80.0, -0.5, 1.5);
  TProfile* h_prof_pol_n_low = new TProfile("h_prof_pol_n_low", "pol_prof_n_low", 70.0, dx_min, 3.0, -0.5, 1.5);
  h_prof_pol_n_low->Approximate(kTRUE);
  //"I" Errors are as in default case (standard errors of the bin contents) The only difference is for the case when the spread in Y is zero. In this case for N > 0 the error is 1./SQRT(12.*N)
  TProfile* h_prof_pol_n_high = new TProfile("h_prof_pol_n_high", "pol_prof_n_high", 70.0, dx_min, 3.0, -0.5, 1.5);

  TProfile* h_prof_pol_p = new TProfile("h_prof_pol_p", "pol_prof_p", 70.0, dx_min, 3.0, -0.5, 1.5);
  h_prof_pol_p->SetMarkerColor(kRed);
  h_prof_pol_p->SetMarkerStyle(20);
  TProfile* h_prof_pol_n = new TProfile("h_prof_pol_n", "pol_prof_n", 70.0, dx_min, 3.0, -0.5, 1.5);
  h_prof_pol_n->SetMarkerColor(kRed);
  h_prof_pol_n->SetMarkerStyle(20);

  TH2D* h_dx_pol_p_inWindow = new TH2D("h_dx_pol_p_inWindow", ";h_dx_pol_p_inWindow", 200.0, n_min-0.05, n_max+0.05, 200.0, -0.5, 1.5);
  h_dx_pol_p_inWindow->GetXaxis()->SetTitle("dx [m]");
  h_dx_pol_p_inWindow->GetYaxis()->SetTitle("Nucleon Effective Polarization");
  h_dx_pol_p_inWindow->SetTitle("Proton Effective Polarization in the Neutron Window");

  TH2D* h_dx_pol_n_inWindow = new TH2D("h_dx_pol_n_inWindow", ";h_dx_pol_n_inWindow", 200.0, n_min-0.05, n_max+0.05, 200.0, -0.5, 1.5);
  h_dx_pol_n_inWindow->GetXaxis()->SetTitle("dx [m]");
  h_dx_pol_n_inWindow->GetYaxis()->SetTitle("Nucleon Effective Polarization");
  h_dx_pol_n_inWindow->SetTitle("Neutron Effective Polarization in the Neutron Window");

  TH2D* h_W2_pol_p = new TH2D("h_W2_pol_p", ";h_W2_pol_p", 70.0, -0.5, 3.0, 80.0, -0.5, 1.5);
  h_W2_pol_p->GetXaxis()->SetTitle("W^2 [GeV^2]");
  h_W2_pol_p->GetYaxis()->SetTitle("Nucleon Effective Polarization");
  h_W2_pol_p->SetTitle("Effective Proton Polarization vs Invariant Mass Squared");

  TH2D* h_W2_pol_n = new TH2D("h_W2_pol_n", ";h_W2_pol_n", 70.0, -0.5, 3.0, 80.0, -0.5, 1.5);
  h_W2_pol_n->GetXaxis()->SetTitle("W^2 [GeV^2]");
  h_W2_pol_n->GetYaxis()->SetTitle("Nucleon Effective Polarization");
  h_W2_pol_n->SetTitle("Effective Neutron Polarization vs Invariant Mass Squared");

  TProfile* h_prof_W2_pol_p = new TProfile("h_prof_W2_pol_p", "h_prof_W2_pol_p", 70.0, -0.5, 3.0, -0.5, 1.5);
  h_prof_W2_pol_p->SetMarkerColor(kRed);
  h_prof_W2_pol_p->SetMarkerStyle(20);
  TProfile* h_prof_W2_pol_n = new TProfile("h_prof_W2_pol_n", "h_prof_W2_pol_n", 70.0, -0.5, 3.0, -0.5, 1.5);
  h_prof_W2_pol_n->SetMarkerColor(kRed);
  h_prof_W2_pol_n->SetMarkerStyle(20);

  double a, a_err, b, b_err, c, c_err, d, d_err, e, e_err, sigma;

  //Loop over all events to fill the histogram
  for (size_t iev = 0; iev < T->GetEntries(); iev++)
  {
    T->GetEntry(iev);

    missing_mom = TMath::Sqrt(TMath::Power((-beam_e)+(npz)+(epz),2)+TMath::Power((npx)+(epx),2)+TMath::Power((npy)+(epy),2));
    sigma = 1.0/weight;

      if (fnucl==1.0)
      {
        h_dx_p->Fill(dx-dx_p_shift,weight);
        h_missMom_p->Fill(missing_mom,weight);
        h_dx_missing_mom_p->Fill(dx-dx_p_shift,missing_mom,weight);
        h_dy_missing_mom_p->Fill(dy,missing_mom,weight);
        if (missing_mom<0.2)
        {
          a =  198.53995712204684 ;
          a_err =  TMath::Power(24.594485711656095,2) ;
          b =  -112.1798011587985 ;
          b_err =  TMath::Power(10.642529332523253,2) ;
          c =  18.35846646718483 ;
          c_err =  TMath::Power(1.6103041867447094,2) ;
          d =  -0.09501747239412166 ;
          d_err =  TMath::Power(0.1018222797267054,2) ;
          e =  -0.0946833878842563 ;
          e_err =  TMath::Power(0.002402729508830831,2) ;
        }
        if (missing_mom>=0.2)
        {
          a =  408.547770052618 ;
          a_err =  TMath::Power(36.453926608120966,2) ;
          b =  -426.06473793939705 ;
          b_err =  TMath::Power(37.76476287606027,2) ;
          c =  152.68913846154405 ;
          c_err =  TMath::Power(14.507465096982482,2) ;
          d =  -23.07351286601611 ;
          d_err =  TMath::Power(2.450405880413825,2) ;
          e =  1.3017802399082927 ;
          e_err =  TMath::Power(0.15359726205698873,2) ;
        }
        pol_p = (a * TMath::Power(missing_mom,4)) + (b * TMath::Power(missing_mom,3)) + (c * TMath::Power(missing_mom,2)) + (d * missing_mom) + e;

        pol_p_w = 1.0/((TMath::Power(missing_mom,8)*a_err) + (TMath::Power(missing_mom,6)*b_err) + (TMath::Power(missing_mom,4)*c_err) + (TMath::Power(missing_mom,2)*d_err) + e_err + (16*a*a*TMath::Power(missing_mom,6)*sigma) + (24*a*b*TMath::Power(missing_mom,5)*sigma) + ((16*a*c + 9*b*b)*TMath::Power(missing_mom,4)*sigma) + ((8*a*d + 12*b*c)*TMath::Power(missing_mom,3)*sigma) + ((6*b*d + 4*c*c)*TMath::Power(missing_mom,2)*sigma) + (4*c*d*missing_mom*sigma) + (d*d*sigma));

        // ^^ This weight is wrong. I need to incorperate the cross terms. However, the fit is good enough that the fit error is much smaller than the error simply due to the simulation, so I am going to ignore the fit error and just use the simulation weight.

        h_dx_pol_p->Fill(dx-dx_p_shift,pol_p,weight);
        h_W2_pol_p->Fill(W2,pol_p,weight);
        h_prof_pol_p->Fill(dx-dx_p_shift,pol_p,weight);
        h_prof_W2_pol_p->Fill(W2,pol_p,weight);
        if (dx-dx_p_shift<n_max&&dx-dx_p_shift>n_min)
        {
          h_dx_pol_p_inWindow->Fill(dx-dx_p_shift,pol_p,weight);
        }
        if (dx-dx_p_shift<dx_p_cut)
        {
          h_dx_pol_p_low->Fill(dx-dx_p_shift,pol_p,weight);
          h_prof_pol_p_low->Fill(dx-dx_p_shift,pol_p,weight);
        }
        if (dx-dx_p_shift>=dx_p_cut)
        {
          h_dx_pol_p_high->Fill(dx-dx_p_shift,pol_p,weight);
          h_prof_pol_p_high->Fill(dx-dx_p_shift,pol_p,weight);
        }
      }

      if (fnucl==0.0)
      {
        h_dx_n->Fill(dx-dx_n_shift,weight);
        h_missMom_n->Fill(missing_mom,weight);
        h_dx_missing_mom_n->Fill(dx-dx_n_shift,missing_mom,weight);
        h_dy_missing_mom_n->Fill(dy,missing_mom,weight);
        if (missing_mom<0.2)
        {
          a =  -206.6702353176982 ;
          a_err =  TMath::Power(5.515059269519871,2) ;
          b =  54.385593370006745 ;
          b_err =  TMath::Power(2.922097091242897,2) ;
          c =  -7.751073896982325 ;
          c_err =  TMath::Power(0.5568231435537595,2) ;
          d =  0.37912363572302266 ;
          d_err =  TMath::Power(0.04496132325371255,2) ;
          e =  0.9928502121808195 ;
          e_err =  TMath::Power(0.0012929231472295886,2) ;
        }
        if (missing_mom>=0.2)
        {
          a =  883.3727552389017 ;
          a_err =  TMath::Power(130.37671654356538,2) ;
          b =  -792.0583539603548 ;
          b_err =  TMath::Power(151.20956516982548,2) ;
          c =  230.03074404947085 ;
          c_err =  TMath::Power(64.81973223961523,2) ;
          d =  -27.750236381289398 ;
          d_err =  TMath::Power(12.155125256774213,2) ;
          e =  2.1343364619401908 ;
          e_err =  TMath::Power(0.8406721498772978,2) ;
        }
        pol_n = (a * TMath::Power(missing_mom,4)) + (b * TMath::Power(missing_mom,3)) + (c * TMath::Power(missing_mom,2)) + (d * missing_mom) + e;

        pol_n_w = 1.0/((TMath::Power(missing_mom,8)*a_err) + (TMath::Power(missing_mom,6)*b_err) + (TMath::Power(missing_mom,4)*c_err) + (TMath::Power(missing_mom,2)*d_err) + e_err + (16*a*a*TMath::Power(missing_mom,6)*sigma) + (24*a*b*TMath::Power(missing_mom,5)*sigma) + ((16*a*c + 9*b*b)*TMath::Power(missing_mom,4)*sigma) + ((8*a*d + 12*b*c)*TMath::Power(missing_mom,3)*sigma) + ((6*b*d + 4*c*c)*TMath::Power(missing_mom,2)*sigma) + (4*c*d*missing_mom*sigma) + (d*d*sigma));

        h_dx_pol_n->Fill(dx-dx_n_shift,pol_n,weight);
        h_W2_pol_n->Fill(W2,pol_n,weight);
        h_prof_pol_n->Fill(dx-dx_n_shift,pol_n,weight);
        h_prof_W2_pol_n->Fill(W2,pol_n,weight);
        if (dx-dx_n_shift<n_max&&dx-dx_n_shift>n_min)
        {
          h_dx_pol_n_inWindow->Fill(dx-dx_n_shift,pol_n,weight);
        }
        if (dx-dx_n_shift<dx_n_cut)
        {
          h_dx_pol_n_low->Fill(dx-dx_n_shift,pol_n,weight);
          h_prof_pol_n_low->Fill(dx-dx_n_shift,pol_n,weight);
        }
        if (dx-dx_n_shift>=dx_n_cut)
        {
          h_dx_pol_n_high->Fill(dx-dx_n_shift,pol_n,weight);
          h_prof_pol_n_high->Fill(dx-dx_n_shift,pol_n,weight);
        }
      }

      dx_out = dx-dx_n_shift;
      dy_out = dy;
      T_out->Fill();

  }//end event loop

  for (size_t iev = 0; iev < T->GetEntries(); iev++)
  {
    T->GetEntry(iev);

    missing_mom = TMath::Sqrt(TMath::Power((-beam_e)+(npz)+(epz),2)+TMath::Power((npx)+(epx),2)+TMath::Power((npy)+(epy),2));



  }// end second event loop

  double mean_p = 0.0;
  double mean_n = 0.0;

  mean_p = h_dx_pol_p_inWindow->GetMean(2);
  mean_n = h_dx_pol_n_inWindow->GetMean(2);

  TCanvas *c1 = new TCanvas("c1","Missing Momentum and Polarization 2D Plots",100,100,700,700);
  c1->Divide(1,2);
  c1->cd(1);
  h_dx_missing_mom_p->Draw();
  h_dx_missing_mom_n->Draw("SAMES");
  c1->cd(2);
  h_dx_pol_p->Draw();
  h_dx_pol_n->Draw("SAMES");

  TCanvas *c1y = new TCanvas("c1y","Missing Momentum and Polarization 2D Plots",100,100,700,700);
  c1y->Divide(1,2);
  c1y->cd(1);
  h_dy_missing_mom_p->Draw();
  c1y->cd(2);
  h_dy_missing_mom_n->Draw();

  TCanvas *c2 = new TCanvas("c2","Effective Polarization with Prof",100,100,700,700);
  c2->Divide(1,2);
  c2->cd(1);
  h_dx_pol_p->Draw();
  h_prof_pol_p->Draw("SAMES");
  c2->cd(2);
  h_dx_pol_n->Draw();
  h_prof_pol_n->Draw("SAMES");

  TCanvas *cW2 = new TCanvas("cW2","Effective Polarization vs W2",100,100,700,700);
  cW2->Divide(1,2);
  cW2->cd(1);
  gStyle->SetOptStat(0);
  h_W2_pol_p->Draw();
  h_prof_W2_pol_p->Draw("SAMES");
  cW2->cd(2);
  gStyle->SetOptStat(0);
  h_W2_pol_n->Draw();
  h_prof_W2_pol_n->Draw("SAMES");

  printf("Mean Proton Effective Polarization in Neutron Window = %f \n", mean_p);
  printf("Mean Neutron Effective Polarization in Neutron Window = %f \n", mean_n);
  printf("You've completed the script!\n");

  c2->Print(outputfile);

  TCanvas *c3 = new TCanvas("c3", "Neutron Profile Fitting", 100,100,700,700);
  c3->cd();

  h_prof_pol_n->Draw();

  //if (kin == 2)
    //TF1 *fitn = new TF1("fitn", "(x>-1.0 && x<=1.4)*([0]*x*x + [1]*x + [2] + [5]*x*x*x + [6]*x*x*x*x) + (x<=-1.0)*([3]) + (x>1.4)*([4])", dx_min, 3.0);
    //fitn->SetParameters(1.0,2.0,3.0,1.0,1.0,6.0,7.0);

  //if (kin == 3)
    //TF1 *fitn = new TF1("fitn", "(x>-1.5 && x<=1.2)*([0]*x*x + [1]*x + [2] + [5]*x*x*x + [6]*x*x*x*x) + (x<=-1.5)*([3]) + (x>1.2)*([4])", dx_min, 3.0);
    //fitn->SetParameters(1.0,2.0,3.0,1.0,1.0,6.0,7.0);

  //if (kin == 4)
    TF1 *fitn = new TF1("fitn", "(x>-0.8 && x<=1.0)*([0]*x*x + [1]*x + [2] + [5]*x*x*x + [6]*x*x*x*x) + (x<=-0.8 && x>-1.2)*([3]) + (x>1.0)*([4]) + (x<=-1.2)*([7])", dx_min, 3.0);
    fitn->SetParameters(1.0,2.0,3.0,1.0,1.0,6.0,7.0,8.0);

  h_prof_pol_n->Fit("fitn");
  fitn->Draw("SAMES");

  TCanvas *c4 = new TCanvas("c4", "Proton Profile Fitting", 100,100,700,700);
  c4->cd();

  h_prof_pol_p->Draw();
  
  //if (kin == 2)
    //TF1 *fitp = new TF1("fitp", "(x<-0.2)*([0] + [1]*cos(x) + [2]*sin(x) + [3]*cos(2*x) + [4]*sin(2*x)+ [5]*cos(3*x) + [6]*sin(3*x)) + (x>=-0.2)*([7])", dx_min, 3.0);
    //fitp->SetParameters(1.0,2.0,3.0,4.0,5.0,6.0,7.0,1.0);

  //if (kin == 3)
    //TF1 *fitp = new TF1("fitp", "(x<0.5)*([0] + [1]*cos(x) + [2]*sin(x) + [3]*cos(2*x) + [4]*sin(2*x)+ [5]*cos(3*x) + [6]*sin(3*x) + [8]*cos(4*x) + [9]*sin(4*x)) + (x>=0.5)*([7])", dx_min, 3.0);
    //fitp->SetParameters(1.0,2.0,3.0,4.0,5.0,6.0,7.0,1.0,8.0,9.0);

  //if (kin == 4)
    TF1 *fitp = new TF1("fitp", "(x<0.7 && x>=-1.6)*([0] + [1]*cos(x) + [2]*sin(x) + [3]*cos(2*x) + [4]*sin(2*x)+ [5]*cos(3*x) + [6]*sin(3*x) + [8]*cos(4*x) + [9]*sin(4*x)) + (x>=0.7)*([7]) + (x<-1.6)*([10])", dx_min, 3.0);
    fitp->SetParameters(1.0,2.0,3.0,4.0,5.0,6.0,7.0,1.0,1.0,1.0,1.0);

  h_prof_pol_p->Fit("fitp");
  fitp->Draw("SAMES");


  fitn->Write();
  fitp->Write();
  fout->Write();

  TCanvas *cRes = new TCanvas("cRes", "Results", 100,100,900,700);
  cRes->cd();
  h_dx_pol_n->Draw();
  cRes->SaveAs("outfiles/ToddResults_n_dx.pdf");

  TCanvas *cRes_p = new TCanvas("cRes_p", "Momentum", 100,100,700,700);
  cRes_p->Divide(1,2);
  cRes_p->cd(1);
  h_missMom_p->Draw("HIST");
  cRes_p->cd(2);
  h_missMom_n->Draw("HIST");
  cRes_p->SaveAs("outfiles/ToddResults_mom.pdf");
}
