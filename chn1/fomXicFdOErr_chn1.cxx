#include "/gpfs/home/belle/lilongke/plotstyle/bes3plotstyle.C"

void fomXicFdOErr_chn1()   
{
  SetStyle();
  SetPrelimStyle();
  TGaxis::SetMaxDigits(3);
  gStyle->SetPadRightMargin(0.08);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetOptStat(0);
  gStyle->SetFillStyle(0);
 
  #include "cutTable.cxx"
  cutxp_Ref = "Xic_xp>0.5&&Xic_chisq<200"; 
 cutopt_Ref = cutLam_Ref&&cutXimPim_Ref&&cutXim_Ref&&cutHp2_Ref&&cutHp3_Ref&&cutxp_Ref&&cutM_FR_Ref; 
  TCut cutOpt = cutopt_Ref;
  double scaleSIG = scaleSIG_chn1 ;
  TString ntup = "hXim";
 
  TChain *gmcTree= new TChain( ntup );
  gmcTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_gMC_*.root");
  TChain *datTree= new TChain( ntup );
  datTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_data_*.root");
  TChain *sigTree= new TChain( ntup );
  //sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToXimPipPip_PHSP.root"); 
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToXimPipPip_sigMC16rd.root"); 
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicmToXipPimPim_sigMC16rd.root");

  TH1D* hmSBdat = new TH1D("hmSBdat","Xic_Fd/Xic_FdErr", 100, -5, 20 );
  TH1D* hmSBgmc = new TH1D("hmSBgmc","Xic_Fd/Xic_FdErr", 100, -5, 20 );
  TH1D* hmSBdatTail = new TH1D("hmSBdatTail","Xic_Fd/Xic_FdErr", 100, -5, 100 );
  TH1D* hmSBgmcTail = new TH1D("hmSBgmcTail","Xic_Fd/Xic_FdErr", 100, -5, 100 );
  datTree->Project("hmSBdat", "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr<20"&&cutOpt&&cutM_SB_Ref );
  gmcTree->Project("hmSBgmc", "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr<20"&&cutOpt&&cutM_SB_Ref&&"Xic_mcErrors!=512" );
  datTree->Project("hmSBdatTail", "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr>20"&&cutOpt&&cutM_SB_Ref );
  gmcTree->Project("hmSBgmcTail", "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr>20"&&cutOpt&&cutM_SB_Ref&&"Xic_mcErrors!=512" );

  double NSB_gMC = hmSBgmc->GetEntries() + hmSBgmcTail->GetEntries();
  double scaleBKG = (hmSBdat->GetEntries() + hmSBdatTail->GetEntries())*1.0/NSB_gMC; 
  std::cout<<"The corrected factor of background: Ndata/Nbkg(SB)= "<< scaleBKG <<" (vs. 0.25)"<<std::endl;

  TH1D* hmsig = new TH1D("hmsig","Xic_Fd/Xic_FdErr", 100, -5, 20 );
  TH1D* hmbkg = new TH1D("hmbkg","Xic_Fd/Xic_FdErr", 100, -5, 20 );
  TH1D* hmsigTail = new TH1D("hmsigTail","Xic_Fd/Xic_FdErr", 100, -5, 100 );
  TH1D* hmbkgTail = new TH1D("hmbkgTail","Xic_Fd/Xic_FdErr", 100, -5, 100 );
  sigTree->Project("hmsig",  "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr<20"&&cutOpt&&cutM_SR_Ref&&cutSig );
  gmcTree->Project("hmbkg",  "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr<20"&&cutOpt&&cutM_SR_Ref&&cutBkg );
  sigTree->Project("hmsigTail",  "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr>20"&&cutOpt&&cutM_SR_Ref&&cutSig );
  gmcTree->Project("hmbkgTail",  "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr>20"&&cutOpt&&cutM_SR_Ref&&cutBkg );

  TH1D* hmsigCutEff = new TH1D("hmsigCutEff","Xic_Fd/Xic_FdErr", 100, -5, 20 );
  TH1D* hmbkgCutEff = new TH1D("hmbkgCutEff","Xic_Fd/Xic_FdErr", 100, -5, 20 );
  sigTree->Project("hmsigCutEff",  "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr<1"&&cutOpt&&cutM_SR_Ref&&cutSig );
  gmcTree->Project("hmbkgCutEff",  "Xic_Fd/Xic_FdErr", "Xic_Fd/Xic_FdErr<1"&&cutOpt&&cutM_SR_Ref&&cutBkg );
  double effLoss = hmsigCutEff->GetEntries()*1.0/(hmsig->GetEntries()+hmsigTail->GetEntries());
  double effBkgSupp = hmbkgCutEff->GetEntries()*1.0/NSB_gMC; 
  cout<<"Signal efficiency loss by Xic_Fd/Xic_FdErr>1: "<< effLoss <<" i.e. eff= "<< 1-effLoss <<endl;
  cout<<"Background suppression by Xic_Fd/Xic_FdErr>1: "<< effBkgSupp <<" are removed." <<endl;


  hmsig->Scale( scaleSIG ); 
  cout<<"scaling signal: scaleSIG= "<< scaleSIG <<endl; 

  TH1D* fomXic = new TH1D("fomXic", "Kp FOM for Xic_Fd/Xic_FdErr", 100, -5, 20 );
  double nsigPip(0), nsigKp(0), nbkgPip(0), nbkgKp(0);
  double nSBdat(0), nSBgmc(0), nSBr(1); 
  double vmaxPip(0), vmaxKp(0);
  int imaxPip(0), imaxKp(0);
  nSBdat = hmSBdatTail->GetEntries(); 
  nSBgmc = hmSBgmcTail->GetEntries();
  nsigKp = hmsigTail->GetEntries()*scaleSIG; 
  nbkgKp = hmbkgTail->GetEntries();  
  for( int i=100; i>0; i-- ) {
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
    if( i>100 ) continue; 
    fomXic->SetBinContent(i, fomKp );
    fomXic->SetBinError(i, efomKp );
    if( i==24 )  cout<<"chosen maxFOM= "<< fomKp <<endl; 

  }
  cout<<"cut Xic_Fd/Xic_FdErr ["<< (imaxKp-1)*0.25-5 <<"] = "<< vmaxKp <<endl;
  double cutVal = 1; 

  const char * xname = (char *)"Fd/FdErr(#Xi_{c}^{#plus})"; 
  const char * yname = (char *)"Events / [0.25]"; 
  const char * yname2 = (char *)"FOM / [0.25]"; 
  NameAxes( fomXic,  xname, yname2 );
  NameAxes( hmsig,  xname, yname );
  NameAxes( hmbkg, xname, yname );

  TCanvas *cav1 = new TCanvas("cav1", "lifetime error", 600, 480 );
  FormatMC1( hmsig );
  hmsig->SetLineColor(2);
  hmsig->SetLineWidth(2);
  double ymin = 0; 
  double ymax =  hmsig->GetMaximum();                         
  hmsig->GetYaxis()->SetRangeUser( ymin, ymax*1.15 );
  hmsig->GetXaxis()->SetNdivisions(505);
  hmsig->Draw("hist");  
  FormatData( hmbkg );
  hmbkg->SetMarkerColor(4);
  hmbkg->SetLineColor(1);
  hmbkg->Scale( ymax/(double)hmbkg->GetMaximum() );
  hmbkg->Draw("EPsame");
  hmSBdat->Scale( ymax/(double)hmSBdat->GetMaximum() );
  hmSBgmc->Scale( ymax/(double)hmSBgmc->GetMaximum() );
  hmSBdat->SetLineColor(4);
  hmSBgmc->SetLineColor(8);
  hmSBdat->SetLineWidth(2);
  hmSBgmc->SetLineWidth(2);
  hmSBdat->SetLineStyle(2);
  hmSBgmc->SetLineStyle(2);
  hmSBdat->Draw("hist same");
  hmSBgmc->Draw("hist same");

  TArrow *arrr = new TArrow( cutVal, ymax*1.15, cutVal, ymin, 0.02, ">" );
  arrr->SetLineColor(6);
  arrr->SetLineWidth(2);
//  arrr->Draw();

  TLegend * leg1 = new TLegend(0.55, 0.65, 0.9, 0.9);
  leg1->AddEntry( hmsig, "#Xi_{c}^{+}#rightarrow#Xi^{#minus}#pi^{+}#pi^{+} Sig", "L");
  leg1->AddEntry( hmbkg, "#Xi_{c}^{+}#rightarrow#Xi^{#minus}#pi^{+}#pi^{+} Bkg", "EP" );
  leg1->AddEntry( hmSBdat, "Data SB", "L"); 
  leg1->AddEntry( hmSBgmc, "MC SB", "L");
  leg1->SetFillColor(0);
  leg1->SetFillStyle(0);
  leg1->SetTextFont(42);
  leg1->Draw();
 
  cav1->cd();
  cav1->Print("./plot/draw_XicFdOErr_chn1.pdf");
    
  TCanvas *cav2 = new TCanvas("cav2", "FOM for lifetime error",  600, 480 );
  cav2->cd();
  FormatData( fomXic );
  fomXic->GetYaxis()->SetRangeUser( 0, 150 );
  fomXic->SetMarkerStyle(23);
  fomXic->SetMarkerColor(2);
  fomXic->Draw("EP");

  TArrow *arrr2 = new TArrow( cutVal, 150, cutVal, 0, 0.02, ">" );
  arrr2->SetLineColor(6);
  arrr2->SetLineWidth(2);
//  arrr2->Draw();
  
  TLegend * leg2 = new TLegend(0.55, 0.8, 0.9, 0.88 );
  leg2->AddEntry( fomXic, "#Xi_{c}^{+}#rightarrow#Xi^{#minus}#pi^{+}#pi^{+} FOM", "EP");
  leg2->SetFillStyle(0);
  leg2->SetTextFont(42);
  leg2->Draw();

  cav2->Print("./plot/fom_XicFdOErr_chn1.pdf");

  
}
