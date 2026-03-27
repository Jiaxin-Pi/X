#include "/gpfs/home/belle/lilongke/plotstyle/bes3plotstyle.C" 

void DrawMassXic_orig_chn4(const int Blind=1)
{ 
  SetStyle();
  SetPrelimStyle();
  TGaxis::SetMaxDigits(3);
  gStyle->SetPadRightMargin(0.08);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetOptStat(0);
  gStyle->SetFillStyle(0);
 
  #include "./cutTable.cxx" 
  cutM_FR_SCSLam = "Xic_M>2.425&&Xic_M<2.52";
  TCut cutOpt = cutM_FR_SCSLam; 
  TString ntup = "hSCSLam";
  double scaleSIG = scaleSIG_chn4;  
 
  int nbin(95);
  double mMean(2.46771), mFitMin(2.425), mFitMax(2.52);
  double mSR_width = 0.012; 
  double mSB_widthSmall = 0.018; 
  double mSB_widthLarge = 0.030; 
  char * xname = (char *)"#it{M}(#it{#Lambda}#it{K}_{S}^{0}#it{K}^{#plus}) [GeV/#it{c}^{2}]"; 
  char * yname = (char *)"Events / [1 MeV/#it{c}^{2}]"; 

  TChain *gmcTree= new TChain( ntup );
  gmcTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_gMC_*.root");
  TChain *datTree= new TChain( ntup );
  datTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_data_*.root"); 
  TChain *sigTree= new TChain( ntup );
  //sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToLamKsPip_PHSP.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToLamKsKp_sigMC16rd.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicmToLamKsKm_sigMC16rd.root");
    
  //to get the scale factor for cmb bkg 
  TH1D* hSBdat = new TH1D("hSBdat","", nbin, mFitMin, mFitMax  );
  TH1D* hSBgmc = new TH1D("hSBgmc","", nbin, mFitMin, mFitMax  );
  datTree->Project("hSBdat", "Xic_M", cutOpt&&cutM_SB); 
  gmcTree->Project("hSBgmc", "Xic_M", cutOpt&&cutM_SB&&"Xic_mcErrors!=512" );
  double NSB_gMC = hSBgmc->GetEntries(); 
  double scaleBKG = hSBdat->GetEntries()*1.0/NSB_gMC; 
  std::cout<<"The corrected factor of background: Ndata/Nbkg(SB)= "<< scaleBKG <<" (vs 0.25)"<<std::endl; 
    
  TH1D* hmdat = new TH1D("hmdat","", nbin, mFitMin, mFitMax  );
  TH1D* hmall = new TH1D("hmall","", nbin, mFitMin, mFitMax  );
  TH1D* hmsig = new TH1D("hmsig","", nbin, mFitMin, mFitMax  );
  TH1D* hmsig0 = new TH1D("hmsig0","", nbin, mFitMin, mFitMax  );
  TH1D* hmsigEff = new TH1D("hmsigEff","", nbin, mFitMin, mFitMax  );
  TH1D* hmbkg = new TH1D("hmbkg","", nbin, mFitMin, mFitMax  );
  //blinded data or not
  if( Blind==1 ) datTree->Project("hmdat", "Xic_M", cutOpt&&!cutM_SR ); 
  else datTree->Project("hmdat", "Xic_M", cutOpt );
  std::cout<<"real data: N= "<< std::setprecision(8) << hmdat->GetEntries()  <<std::endl;
 
  //using signal MC
  sigTree->Project("hmsig", "Xic_M", cutOpt&&cutSig );
  sigTree->Project("hmsig0", "Xic_M", cutOpt&&cutSig );
  sigTree->Project("hmsigEff", "Xic_M", cutOpt&&cutSig&&cutM_SR );
  double MSReff = hmsigEff->GetEntries()*1.0/hmsig->GetEntries();
  cout<<"M-S.R. has signal eff: "<< MSReff <<endl; 

  double NsigInput = hmsig->GetEntries()*scaleSIG; 
  hmsig->Scale( scaleSIG ); 
  hmsig0->Scale( scaleSIG*20.0 ); 
  std::cout<<"observed signal N_S = "<< NsigInput <<" from signal MC ("<<std::setprecision(8) << hmsig->GetEntries() <<") scaled by factor= "<< scaleSIG <<" ... "<<std::endl; 

  // background from generic MC
  gmcTree->Project("hmbkg", "Xic_M", cutOpt&&cutBkg );
  double Nbkg0 = hmbkg->GetEntries()*scaleBKG; 
  hmbkg->Scale( scaleBKG );
  std::cout<<"expected bkg N_bkg= "<< Nbkg0 <<" from generic MC ("<<std::setprecision(8) << hmbkg->GetEntries() <<") scaled by factor= "<< scaleBKG <<" ... "<<endl; 

  // total expected generic MC: signal+background
  hmsig->Sumw2(); hmbkg->Sumw2(); 
  hmall->Add( hmsig, hmbkg, 1, 1 );

  //--------------------------
  //------- draw plots -------
  NameAxes( hmdat, xname, yname );
  NameAxes( hmall, xname, yname );
  NameAxes( hmsig, xname, yname );
  NameAxes( hmbkg, xname, yname );
  
  THStack *hstXicMass = new THStack("hstXicMass", "Stacked M(Xic) histograms" );
  hstXicMass->Add( hmbkg );
  hstXicMass->Add( hmsig );
  hmsig->SetFillColor(5);
  hmsig->SetLineColor(5); 
  hmsig->SetLineWidth(1); 
  hmbkg->SetFillColor(8);
  hmbkg->SetLineColor(8);
  hmbkg->SetLineWidth(1);

  TCanvas* cav2 = new TCanvas("cav2","D mass distribution", 600, 480 );
  myFormatAxis( hstXicMass, xname, yname ); 
  double ymax = hmall->GetMaximum() > hmdat->GetMaximum() ? hmall->GetMaximum() : hmdat->GetMaximum() ; 
  hstXicMass->SetMaximum( ymax*1.8 );
  hstXicMass->Draw("hist");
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
  //seperate signalx20
  hmsig0->SetLineColor(2); 
  hmsig0->SetLineWidth(2); 
  hmsig0->Draw("hist same"); 
  
  double arr_max(20000), arr_min(0); 
  //signal region
  TArrow *arrl = new TArrow( mMean-mSR_width, arr_max, mMean-mSR_width, arr_min, 0.02, ">" ); 
  TArrow *arrr = new TArrow( mMean+mSR_width, arr_max, mMean+mSR_width, arr_min, 0.02, ">" ); 
  arrr->SetLineColor(6);
  arrr->SetLineWidth(2);
  arrr->Draw();
  arrl->SetLineColor(6);
  arrl->SetLineWidth(2);
  arrl->Draw();
  
  //sideband region
  TArrow *arrl1 = new TArrow( mMean-mSB_widthSmall, arr_max, mMean-mSB_widthSmall, arr_min, 0.02, ">" );
  TArrow *arrr1 = new TArrow( mMean+mSB_widthSmall, arr_max, mMean+mSB_widthSmall, arr_min, 0.02, ">" );
  TArrow *arrr2 = new TArrow( mMean-mSB_widthLarge, arr_max, mMean-mSB_widthLarge, arr_min, 0.02, ">" );
  TArrow *arrl2 = new TArrow( mMean+mSB_widthLarge, arr_max, mMean+mSB_widthLarge, arr_min, 0.02, ">" );
  arrr1->SetLineColor(kBlue);
  arrr1->SetLineWidth(2);
  arrr1->Draw();
  arrl1->SetLineColor(kBlue);
  arrl1->SetLineWidth(2);
  arrl1->Draw();
  arrr2->SetLineColor(kBlue);
  arrr2->SetLineWidth(2);
  arrr2->Draw();
  arrl2->SetLineColor(kBlue);
  arrl2->SetLineWidth(2);
  arrl2->Draw();

  //Legend box
  TLegend * leg0 = new TLegend(0.20, 0.62, 0.50, 0.88 ); //box of xmin, ymin, xmax, ymax
  if( Blind==1 ) leg0->AddEntry( hmdat, "Blinded data", "EP" );
  else leg0->AddEntry( hmdat, "Real data", "EP" );
  leg0->AddEntry( hmall, "Generic MC", "EP" );
  leg0->AddEntry( hmsig, "Signal", "F");
  leg0->AddEntry( hmbkg, "Background", "F");
  leg0->AddEntry( hmsig0, "Signal x20", "L");
  leg0->SetFillStyle(0);
  leg0->SetTextFont(42);
  leg0->Draw();

  if( Blind==1 ) cav2->SaveAs("plot/DrawMassXic_chn4_orig_blind.pdf");
  else cav2->Print("plot/DrawMassXic_chn4_orig.pdf");

 
}
