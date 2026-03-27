#include "/gpfs/home/belle/lilongke/plotstyle/bes3plotstyle.C"

void fomkID_chn2(const int flag=1)  
{
  if( flag!=1 && flag!=2 ) { cout<<"Wrong arguement"<<endl; return; } 
  SetStyle();
  SetPrelimStyle();
  TGaxis::SetMaxDigits(3);
  gStyle->SetPadRightMargin(0.08);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetOptStat(0);
  gStyle->SetFillStyle(0);
 
  #include "cutTable.cxx"
  cutHp2 = "abs(H2_dr)<0.5&&abs(H2_dz)<2.0&&H2_kID>0.4";
  cutHp3 = "abs(H3_dr)<0.5&&abs(H3_dz)<2.0&&H3_kID<0.4"; 
  if( flag==1 ) cutHp2 = "abs(H2_dr)<0.5&&abs(H2_dz)<2.0&&H2_kID>0.6"; 
  else if( flag==2 ) cutHp3 = "abs(H3_dr)<0.5&&abs(H3_dz)<2.0&&H3_kID<0.6"; 
  cutopt_SCSXim = cutLam_SCSXim&&cutXim_SCSXim&&cutHp3&&cutXimPim&&cutM_FR_SCSXim&&cutxp_SCSXim;
  TCut cutOpt = cutopt_SCSXim ;
  double scaleSIG = scaleSIG_chn2;
  TString ntup = "hSCSXim";

  TChain *sigTree= new TChain( ntup );
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToXimKpPip_sigMC16rd.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicmToXipKmPim_sigMC16rd.root");

  TCut cutHp = "abs(H2_dr)<0.5&&abs(H2_dz)<2.0&&abs(H3_dr)<0.5&&abs(H3_dz)<2.0"; 
  TCut cutTest =cutLam_SCSXim&&cutXim_SCSXim&&cutHp3&&cutXimPim&&cutM_FR_SCSXim&&cutxp_SCSXim; 
  TH1D* hmsigCutEff0 = new TH1D("hmsigCutEff0", "Xic_M", 100, 2.425, 2.52 );
  sigTree->Project("hmsigCutEff0",  "Xic_M", cutTest&&cutM_SR&&cutSig );
  TH1D* hmsigCutEff = new TH1D("hmsigCutEff", "Xic_M", 100, 2.425, 2.52 );
  sigTree->Project("hmsigCutEff",  "Xic_M", "H3_kID<0.4&&H2_kID>0.4"&&cutTest&&cutM_SR&&cutSig );
  double effLoss = hmsigCutEff->GetEntries()*1.0/hmsigCutEff0->GetEntries();
  cout<<"Signal efficiency loss by (H3_kID<0.4&&H2_kID>0.4): "<< effLoss <<" i.e. eff= "<< 1-effLoss <<endl;

  
  TChain *gmcTree= new TChain( ntup );
  gmcTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_gMC_*.root");
  TChain *datTree= new TChain( ntup );
  datTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_data_*.root");

  TString varPID = "H2_kID"; 
  if( flag==1 ) varPID = "H2_kID"; 
  if( flag==2 ) varPID = "H3_kID"; 

  TH1D* hmSBdat = new TH1D("hmSBdat", varPID, 60, 0.0, 0.6 );
  TH1D* hmSBgmc = new TH1D("hmSBgmc", varPID, 60, 0.0, 0.6 );
  datTree->Project("hmSBdat", varPID, cutOpt&&cutM_SB );
  gmcTree->Project("hmSBgmc", varPID, cutOpt&&cutM_SB&&"Xic_mcErrors!=512" );
  double NSB_gMC = hmSBgmc->GetEntries(); 
  double scaleBKG = hmSBdat->GetEntries()*1.0/NSB_gMC; 
  std::cout<<"The corrected factor of background: Ndata/Nbkg(SB)= "<< scaleBKG <<" (vs. 0.25)"<<std::endl;

  TH1D* hmsig = new TH1D("hmsig", varPID, 60, 0.0, 0.6 );
  TH1D* hmbkg = new TH1D("hmbkg", varPID, 60, 0.0, 0.6 );
  sigTree->Project("hmsig", varPID, cutOpt&&cutM_SR&&cutSig );
  gmcTree->Project("hmbkg", varPID, cutOpt&&cutM_SR&&cutBkg );
  hmsig->Scale( scaleSIG ); 
  cout<<"scaling signal: scaleSIG= "<< scaleSIG <<endl;
  
  TH1D* fomXic = new TH1D("fomXic", "prtn_pIDk FOM", 60, 0.0, 0.6  );
  double nsigKp(0), nbkgKp(0), nSBdat(0), nSBgmc(0), nSBr(1); 
  double vmaxKp(0);
  int imaxPip(0), imaxKp(0);
  for( int i=0; i<60; i++ ) {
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
    fomXic->SetBinContent(i, fomKp );
    fomXic->SetBinError(i, efomKp );
    if( i==40) cout<<"chosen FOM= "<< fomKp <<endl; 
  }
  cout<< varPID <<" cut["<< (imaxKp-1)*0.01+0.0 <<"] = "<< vmaxKp <<endl;
  double cutVal = 0.4; 

  char * xname = (char *)"PID(pi|K)";
  if( flag==2 ) xname = (char *)"PID(K|pi)"; 
  const char * yname = (char *)"Events / [0.01]"; 
  const char * yname2 = (char *)"FOM / [0.01]"; 
  NameAxes( fomXic,  xname, yname2 );
  NameAxes( hmsig,  xname, yname );
  NameAxes( hmbkg, xname, yname );

  TCanvas *cav1 = new TCanvas("cav1", "lifetime error", 600, 480 );
  gPad->SetLogy(1); 
  FormatMC1( hmsig );
  hmsig->SetLineColor(2);
  hmsig->SetLineWidth(2);
  double ymin = 30; 
  if( flag==2 )  ymin = 10; 
  double ymax =  hmsig->GetMaximum();                         
  hmsig->GetYaxis()->SetRangeUser( ymin, ymax*1.5 );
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

  TArrow *arrr = new TArrow( cutVal, ymax*1.45, cutVal, ymin, 0.02, ">" );
  arrr->SetLineColor(6);
  arrr->SetLineWidth(2);
  arrr->Draw();

  TLegend * leg1 = new TLegend(0.52, 0.65, 0.9, 0.9);
  leg1->AddEntry( hmsig, "#Xi_{c}^{#plus}#rightarrow#Xi^{#minus}K^{#plus}#pi^{#plus} Sig", "L");
  leg1->AddEntry( hmbkg, "#Xi_{c}^{#plus}#rightarrow#Xi^{#minus}K^{#plus}#pi^{#plus} Bkg", "EP" );
  leg1->AddEntry( hmSBdat, "Data SB", "L"); 
  leg1->AddEntry( hmSBgmc, "MC SB", "L");
  leg1->SetFillColor(0);
  leg1->SetFillStyle(0);
  leg1->SetTextFont(42);
  leg1->Draw();
 
  cav1->cd();
  cav1->Print(Form("./plot/draw_Xic_pionPID%d_chn2.pdf", flag));
 
 
  TCanvas *cav2 = new TCanvas("cav2", "FOM for lifetime error",  600, 480 );
  cav2->cd();
  gPad->SetLogy(0); 
  FormatData( fomXic );
  fomXic->GetYaxis()->SetRangeUser( 0., 159);
  fomXic->SetMarkerStyle(23);
  fomXic->SetMarkerColor(2);
  fomXic->Draw("EP");

  TArrow *arrr2 = new TArrow( cutVal, 159, cutVal, 0., 0.02, ">" );
  arrr2->SetLineColor(6);
  arrr2->SetLineWidth(2);
  arrr2->Draw();
  
  TLegend * leg2 = new TLegend(0.55, 0.8, 0.9, 0.88 );
  leg2->AddEntry( fomXic, "#Xi_{c}^{#plus}#rightarrow#Xi^{#minus}K^{#plus}#pi^{#plus} FOM", "EP");
  leg2->SetFillStyle(0);
  leg2->SetTextFont(42);
  leg2->Draw();

  cav2->Print(Form("./plot/fom_Xic_pionPID%d_chn2.pdf", flag));

  

}  
