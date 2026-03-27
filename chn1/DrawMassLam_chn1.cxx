#include "/gpfs/home/belle/lilongke/plotstyle/bes3plotstyle.C" 

void DrawMassLam_chn1()
{
  SetStyle();
  SetPrelimStyle();
  TGaxis::SetMaxDigits(3);
  gStyle->SetPadRightMargin(0.08);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetOptStat(0);
  gStyle->SetFillStyle(0);
 
  #include "./cutTable.cxx"
  cutLam_Ref = "HypLamPrtn_pIDk>0.6&&HypLamPrtn_pIDpi>0.6";
  cutopt_Ref = cutLam_Ref&&cutXimPim_Ref&&cutXim_Ref&&cutHp2_Ref&&cutHp3_Ref&&cutxp_Ref&&cutM_FR_Ref;
  TCut cutOpt = cutopt_Ref; 
  double scaleSIG = scaleSIG_chn1; 
  TString ntup = "hXim";
 
  int nbin(100);
  double mMean(1.115683), mFitMin(1.1), mFitMax(1.13);
  double mSR_width(0.0035); 
  char * xname = (char *)"#it{M}(#it{p}#it{#pi}^{#minus}) [GeV/#it{c}^{2}]";
  char * yname = (char *)"Events / [0.2 MeV/#it{c}^{2}]";

  TChain *gmcTree= new TChain( ntup );
  gmcTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_gMC_*.root");
  TChain *datTree= new TChain( ntup );
  datTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_data_*.root");
  TChain *sigTree= new TChain( ntup );
  //sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToXimPipPip_PHSP.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToXimPipPip_sigMC16rd.root"); 
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicmToXipPimPim_sigMC16rd.root"); 

  //to get the scale factor for cmb bkg 
  TH1D* hSBdat = new TH1D("hSBdat","", nbin, mFitMin, mFitMax  );
  TH1D* hSBgmc = new TH1D("hSBgmc","", nbin, mFitMin, mFitMax  );
  datTree->Project("hSBdat", "HypLam_Morg", cutOpt&&cutM_SB_Ref ); 
  gmcTree->Project("hSBgmc", "HypLam_Morg", cutOpt&&cutM_SB_Ref&&"Xic_mcErrors!=512" );
  double NSB_gMC = hSBgmc->GetEntries(); 
  double scaleBKG = hSBdat->GetEntries()*1.0/NSB_gMC; 
  std::cout<<"The corrected factor of background: Ndata/Nbkg(SB)= "<< scaleBKG <<" (vs. 0.25)"<<std::endl;

  TH1D* hmdat = new TH1D("hmdat","", nbin, mFitMin, mFitMax  );
  TH1D* hmall = new TH1D("hmall","", nbin, mFitMin, mFitMax  );
  TH1D* hmsig = new TH1D("hmsig","", nbin, mFitMin, mFitMax  );
  TH1D* hmbkg_Lam = new TH1D("hmbkg_Lam","", nbin, mFitMin, mFitMax  );
  TH1D* hmbkg_nonLam = new TH1D("hmbkg_nonLam","", nbin, mFitMin, mFitMax  );
  TH1D* hmsigCutEff = new TH1D("hmsigCutEff","", nbin, mFitMin, mFitMax  );
   
  datTree->Project("hmdat", "HypLam_Morg", cutOpt&&cutM_SR_Ref ); 
  int NdatAll = hmdat->GetEntries();
  std::cout<<"real data: N= "<< std::setprecision(8) << hmdat->GetEntries()  <<std::endl;

  sigTree->Project("hmsig", "HypLam_Morg", cutOpt&&cutM_SR_Ref&&cutSig );
  sigTree->Project("hmsigCutEff", "HypLam_Morg", cutOpt&&cutM_SR_Ref&&cutSig&&"abs(HypLam_Morg-1.115683)<0.0035");
  int NsigInput = hmsig->GetEntries(); 
  double NsigInputCut = hmsigCutEff->GetEntries();
  double ratio_sig = NsigInputCut*1.0/NsigInput ;
  cout<<"Lam SR eff= "<< NsigInputCut <<" / "<< NsigInput <<" = "<< ratio_sig <<endl;
  hmsig->Scale( scaleSIG ); 

  gmcTree->Project("hmbkg_Lam", "HypLam_Morg", cutOpt&&cutM_SR_Ref&&cutBkg&&"HypLam_isSignal==1");
  gmcTree->Project("hmbkg_nonLam", "HypLam_Morg", cutOpt&&cutM_SR_Ref&&cutBkg&&"HypLam_isSignal!=1" );
  int Nbkg0 = hmbkg_Lam->GetEntries()+hmbkg_nonLam->GetEntries() ; 
  hmbkg_Lam->Scale( scaleBKG );                       
  hmbkg_nonLam->Scale( scaleBKG );                       
  hmsig->Sumw2(); hmbkg_Lam->Sumw2(); hmbkg_nonLam->Sumw2(); 
  hmsig->Add( hmbkg_Lam ); 
  hmall->Add( hmsig, hmbkg_nonLam, 1, 1 ); 

  std::cout<<"observed signal N_S = "<< NsigInput <<" from signal MC (Norg= "<<std::setprecision(8) << hmsig->GetEntries() <<") scaled by factor= "<< scaleSIG << std::endl; 
  std::cout<<"expected bkg N_B = "<< Nbkg0*scaleBKG <<" from generic MC (Norg= "<< Nbkg0 <<") scaled by factor= "<< scaleBKG <<" ... "<<std::endl; 

  NameAxes( hmdat, xname, yname );
  NameAxes( hmall, xname, yname );
  NameAxes( hmsig, xname, yname );
  NameAxes( hmbkg_nonLam, xname, yname );
  
  THStack *hstLcMass = new THStack("hstLcMass", "Stacked M(Lc) histograms" );
  hstLcMass->Add( hmbkg_nonLam );
  hstLcMass->Add( hmsig );
  hmsig->SetFillColor(5);
  hmsig->SetLineColor(5); 
  hmsig->SetLineWidth(1); 
  hmbkg_nonLam->SetFillColor(8);
  hmbkg_nonLam->SetLineColor(8);
  hmbkg_nonLam->SetLineWidth(1);

  TCanvas* cav2 = new TCanvas("cav2","D mass distribution", 600, 480 );
  myFormatAxis( hstLcMass, xname, yname ); 
  double ymax = hmall->GetMaximum() > hmdat->GetMaximum() ? hmall->GetMaximum() : hmdat->GetMaximum() ; 
  hstLcMass->SetMaximum( ymax*1.10 );
  hstLcMass->Draw("hist");
  FormatData( hmall );
  hmall->SetMarkerColor(4);
  hmall->SetLineColor(4);
  hmall->SetMarkerSize(0.8);
  hmall->SetMarkerStyle(4);
  hmall->Draw("EPsame");
  hmdat->SetMarkerColor(2);
  hmdat->SetLineColor(2);
  hmdat->SetMarkerSize(0.8);
  hmdat->SetMarkerStyle(4);
  hmdat->Draw("EPsame");

  TArrow *arrl = new TArrow( mMean-mSR_width, ymax*0.3, mMean-mSR_width, 0, 0.02, ">" );
  TArrow *arrr = new TArrow( mMean+mSR_width, ymax*0.3, mMean+mSR_width, 0, 0.02, ">" );
  arrl->SetLineColor(6);
  arrl->SetLineWidth(2);
  arrl->Draw();
  arrr->SetLineColor(6);
  arrr->SetLineWidth(2);
  arrr->Draw();
  
  TLegend * leg0 = new TLegend(0.60, 0.65, 0.90, 0.88 );
  leg0->AddEntry( hmdat, "Real data", "EP" );
  leg0->AddEntry( hmall, "Generic MC", "EP" );
  leg0->AddEntry( hmsig, "Signal #Lambda", "F");
  leg0->AddEntry( hmbkg_nonLam, "Background non-#Lambda", "F");
  leg0->SetFillStyle(0);
  leg0->SetTextFont(42);
  leg0->Draw();

  cav2->Print("plot/DrawMassLam_chn1.pdf");

}
