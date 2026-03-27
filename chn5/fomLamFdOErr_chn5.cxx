#include "/gpfs/home/belle/lilongke/plotstyle/bes3plotstyle.C"

void fomLamFdOErr_chn5()  
{
  SetStyle();
  SetPrelimStyle();
  TGaxis::SetMaxDigits(3);
  gStyle->SetPadRightMargin(0.08);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetOptStat(0);
  gStyle->SetFillStyle(0);
 
  #include "cutTable.cxx"
  TCut cutLam_Omg = "abs(HypLam_Morg-1.115683)<0.0035&&HypLamPrtn_pIDk>0.6&&HypLamPrtn_pIDpi>0.6";
  TCut cutopt_Omg = cutLam_Omg&&cutM_FR;
  TCut cutOpt = cutopt_Omg ;
  double scaleSIG = scaleSIG_chn5; 
  TString ntup = "hOmg";
 
  TChain *gmcTree= new TChain( ntup );
  gmcTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_gMC_*.root");
  TChain *datTree= new TChain( ntup );
  datTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_data_*.root");
  TChain *sigTree= new TChain( ntup );
  //sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToLamKsPip_PHSP.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToOmgKpPip_sigMC16rd.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicmToOmgKmPim_sigMC16rd.root");

  TH1D* hmSBdat = new TH1D("hmSBdat","HypLam_Fd/HypLam_FdErr", 450, -20, 880 );
  TH1D* hmSBgmc = new TH1D("hmSBgmc","HypLam_Fd/HypLam_FdErr", 450, -20, 880 );
  TH1D* hmSBdatTail = new TH1D("hmSBdatTail","HypLam_Fd/HypLam_FdErr", 450, -20, 2000 );
  TH1D* hmSBgmcTail = new TH1D("hmSBgmcTail","HypLam_Fd/HypLam_FdErr", 450, -20, 2000 );
  datTree->Project("hmSBdat", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr<880"&&cutOpt&&cutM_SB_Omg );
  gmcTree->Project("hmSBgmc", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr<880"&&cutOpt&&cutM_SB_Omg&&"Xic_mcErrors!=512" );
  datTree->Project("hmSBdatTail", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr>880"&&cutOpt&&cutM_SB_Omg );
  gmcTree->Project("hmSBgmcTail", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr>880"&&cutOpt&&cutM_SB_Omg&&"Xic_mcErrors!=512" );

  double NSB_gMC = hmSBgmc->GetEntries() + hmSBgmcTail->GetEntries();
  double scaleBKG = (hmSBdat->GetEntries() + hmSBdatTail->GetEntries())*1.0/NSB_gMC; 
  std::cout<<"The corrected factor of background: Ndata/Nbkg(SB)= "<< scaleBKG <<" (vs. 0.25)"<<std::endl;

  TH1D* hmsig = new TH1D("hmsig","HypLam_Fd/HypLam_FdErr", 450, -20, 880 );
  TH1D* hmbkg = new TH1D("hmbkg","HypLam_Fd/HypLam_FdErr", 450, -20, 880 );
  TH1D* hmsigTail = new TH1D("hmsigTail","HypLam_Fd/HypLam_FdErr", 450, -20, 2000 );
  TH1D* hmbkgTail = new TH1D("hmbkgTail","HypLam_Fd/HypLam_FdErr", 450, -20, 2000 );
  sigTree->Project("hmsig", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr<880"&&cutOpt&&cutM_SR_Omg&&cutSig );
  gmcTree->Project("hmbkg", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr<880"&&cutOpt&&cutM_SR_Omg&&cutBkg );
  sigTree->Project("hmsigTail", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr>880"&&cutOpt&&cutM_SR_Omg&&cutSig );
  gmcTree->Project("hmbkgTail", "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr>880"&&cutOpt&&cutM_SR_Omg&&cutBkg );

  TH1D* hmsigCutEff = new TH1D("hmsigCutEff","HypLam_Fd/HypLam_FdErr", 450, -20, 880 );
  sigTree->Project("hmsigCutEff",  "HypLam_Fd/HypLam_FdErr", "HypLam_Fd/HypLam_FdErr<10"&&cutOpt&&cutM_SR_Omg&&cutSig );
  double effLoss = hmsigCutEff->GetEntries()*1.0/(hmsig->GetEntries()+hmsigTail->GetEntries());
  cout<<"Signal efficiency loss by HypLam_Fd/HypLam_FdErr<10: "<< effLoss <<" i.e. eff= "<< 1-effLoss <<endl;

  hmsig->Scale( scaleSIG ); 
  cout<<"scaling signal: scaleSIG= "<< scaleSIG <<endl; 

  TH1D* fomXic = new TH1D("fomXic", "Kp FOM for HypLam_Fd/HypLam_FdErr", 50, -20, 80 );
  double nsigPip(0), nsigKp(0), nbkgPip(0), nbkgKp(0);
  double nSBdat(0), nSBgmc(0), nSBr(1); 
  double vmaxPip(0), vmaxKp(0);
  int imaxPip(0), imaxKp(0);
  nSBdat = hmSBdatTail->GetEntries(); 
  nSBgmc = hmSBgmcTail->GetEntries();
  nsigKp = hmsigTail->GetEntries()*scaleSIG; 
  nbkgKp = hmbkgTail->GetEntries();  
  for( int i=450; i>0; i-- ) {
    nSBdat += hmSBdat->GetBinContent(i); 
    nSBgmc += hmSBgmc->GetBinContent(i);
    nsigKp += hmsig->GetBinContent(i);
    nbkgKp += hmbkg->GetBinContent(i); 
    double nbkgKpNew = nbkgKp*nSBdat*1.0/nSBgmc ; 
    double fomKp(0.0), efomKp(0.0);
    double a = 1.0;
    if( nbkgKpNew>0 ) {
      fomKp = nsigKp/sqrt( nsigKp+nbkgKpNew );
      efomKp = (a/(2*(a*nsigKp+nbkgKpNew)))*TMath::Sqrt( ((nsigKp*(a*nsigKp+2*nbkgKpNew)*(a*nsigKp+2*nbkgKpNew))+(nsigKp*nsigKp*nbkgKpNew))/(a*nsigKp+nbkgKpNew) );
    }
    if( vmaxKp < fomKp ) { imaxKp = i; vmaxKp = fomKp; }
    if( i>50 ) continue; 
    fomXic->SetBinContent(i, fomKp );
    fomXic->SetBinError(i, efomKp );
    if( i==15 ) cout<<"chosen FOMmax= "<< fomKp <<endl;
  }
  cout<<"cut HypLam_Fd/HypLam_FdErr ["<< (imaxKp-1)*2-20 <<"] = "<< vmaxKp <<endl;
  double cutVal = 10; 

  const char * xname = (char *)"Fd/FdErr(#Lambda)"; 
  const char * yname = (char *)"Events / [2]"; 
  const char * yname2 = (char *)"FOM / [2]"; 
  NameAxes( fomXic,  xname, yname2 );
  NameAxes( hmsig,  xname, yname );
  NameAxes( hmbkg, xname, yname );

  TCanvas *cav1 = new TCanvas("cav1", "lifetime error", 600, 480 );
  FormatMC1( hmsig );
  hmsig->SetLineColor(2);
  hmsig->SetLineWidth(2);
  double ymin = 0; 
  double ymax =  hmsig->GetMaximum();                         
  hmsig->GetYaxis()->SetRangeUser( ymin, ymax*1.2 );
  hmsig->GetXaxis()->SetNdivisions(505);
  hmsig->Draw("hist");  
  FormatData( hmbkg );
  hmbkg->SetMarkerColor(4);
  hmbkg->SetLineColor(1);
  hmbkg->Scale( ymax/(double)hmbkg->GetMaximum() );
  hmbkg->Draw("EPsame");
  hmSBdat->Scale( ymax/(double)hmSBdat->GetMaximum() );
  hmSBgmc->Scale( ymax/(double)hmSBgmc->GetMaximum() );
  hmSBdat->SetLineColor(6);
  hmSBgmc->SetLineColor(8);
  hmSBdat->SetLineWidth(2);
  hmSBgmc->SetLineWidth(2);
  hmSBdat->SetLineStyle(2);
  hmSBgmc->SetLineStyle(2);
  hmSBdat->Draw("hist same");
  hmSBgmc->Draw("hist same");

  TArrow *arrr = new TArrow( cutVal, ymax*1.2, cutVal, ymin, 0.02, ">" );
  arrr->SetLineColor(6);
  arrr->SetLineWidth(2);
  arrr->Draw();

  TLegend * leg1 = new TLegend(0.55, 0.65, 0.9, 0.9);
  leg1->AddEntry( hmsig, "#Xi_{c}^{+}#rightarrow#Omega^{-}K^{+}#pi^{+} Sig", "L");
  leg1->AddEntry( hmbkg, "#Xi_{c}^{+}#rightarrow#Omega^{-}K^{+}#pi^{+} Bkg", "EP" );
  leg1->AddEntry( hmSBdat, "Data SB", "L"); 
  leg1->AddEntry( hmSBgmc, "MC SB", "L");
  leg1->SetFillColor(0);
  leg1->SetFillStyle(0);
  leg1->SetTextFont(42);
  leg1->Draw();
 
  cav1->cd();
  cav1->Print("./plot/draw_LamFdOErr_chn5.pdf");
    
  TCanvas *cav1s = new TCanvas("cav1s", "lifetime error", 600, 480 );
  hmsig->GetXaxis()->SetRangeUser( -20, 80); 
  hmsig->GetYaxis()->SetRangeUser( ymin, ymax*1.6 );
  hmsig->Draw("hist");
  hmbkg->Draw("EPsame");
  hmSBdat->Draw("hist same");
  hmSBgmc->Draw("hist same");
  TArrow *arrL = new TArrow( cutVal, ymax*1.6, cutVal, ymin, 0.02, ">" );
  arrL->SetLineColor(6);
  arrL->SetLineWidth(2);
  arrL->Draw();
  leg1->Draw();
  cav1s->cd();  
  cav1s->Print("./plot/draw_LamFdOErr_chn5_Large.pdf");
      
  TCanvas *cav2 = new TCanvas("cav2", "FOM for lifetime error",  600, 480 );
  cav2->cd();
  FormatData( fomXic );
  fomXic->GetYaxis()->SetRangeUser( 0, 50 );
  fomXic->SetMarkerStyle(23);
  fomXic->SetMarkerColor(2);
  fomXic->Draw("EP");

  TArrow *arrr2 = new TArrow( cutVal, 50, cutVal, 42, 0.02, ">" );
  arrr2->SetLineColor(6);
  arrr2->SetLineWidth(2);
  arrr2->Draw();
  
  TLegend * leg2 = new TLegend(0.55, 0.8, 0.9, 0.88 );
  leg2->AddEntry( fomXic, "#Xi_{c}^{+}#rightarrow#Omega^{-}K^{+}#pi^{+} FOM", "EP");
  leg2->SetFillStyle(0);
  leg2->SetTextFont(42);
  leg2->Draw();

  cav2->Print("./plot/fom_LamFdOErr_chn5.pdf");

}  
