#include "/gpfs/home/belle/lilongke/plotstyle/bes3plotstyle.C" 

void DrawMassKs_chn4()
{
  SetStyle();
  SetPrelimStyle();
  TGaxis::SetMaxDigits(3);
  gStyle->SetPadRightMargin(0.08);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetOptStat(0);
  gStyle->SetFillStyle(0);
 
  #include "./cutTable.cxx"
  cutKs_SCSLam = "(Ks_Fd*1.0/Ks_FdErr)>10.0";
  cutopt_SCSLam = cutLam_SCSLam&&cutKs_SCSLam&&cutHp3_SCSLam&&cutxp_SCSLam&&cutM_FR_SCSLam;
  TCut cutOpt = cutopt_SCSLam; 
  double scaleSIG = scaleSIG_chn4 ; 
 
  int nbin(100);
  double mMean(0.497611), mFitMin(0.46), mFitMax(0.54);
  double mSR_width(0.010); 
  const char * xname = (char *)"#it{M}(#it{#pi}^{#plus}#it{#pi}^{#minus}) [GeV/#it{c}^{2}]";
  const char * yname = (char *)"Events / [0.8 MeV/#it{c}^{2}]";

  TString ntup = "hSCSLam";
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
  datTree->Project("hSBdat", "Ks_Morg", cutOpt&&cutM_SB ); 
  gmcTree->Project("hSBgmc", "Ks_Morg", cutOpt&&cutM_SB&&"Xic_mcErrors!=512" );
  double NSB_gMC = hSBgmc->GetEntries(); 
  double scaleBKG = hSBdat->GetEntries()*1.0/NSB_gMC; 
  std::cout<<"The corrected factor of background: Ndata/Nbkg(SB)= "<< scaleBKG <<" (vs. 0.25)"<<std::endl;

  TH1D* hmdat = new TH1D("hmdat","", nbin, mFitMin, mFitMax  );
  TH1D* hmall = new TH1D("hmall","", nbin, mFitMin, mFitMax  );
  TH1D* hmsig = new TH1D("hmsig","", nbin, mFitMin, mFitMax  );
  TH1D* hmsigCutEff = new TH1D("hmsigCutEff","", nbin, mFitMin, mFitMax  );
  TH1D* hmbkg_Ks = new TH1D("hmbkg_Ks","", nbin, mFitMin, mFitMax  );
  TH1D* hmbkg_nonKs = new TH1D("hmbkg_nonKs","", nbin, mFitMin, mFitMax  );

  datTree->Project("hmdat", "Ks_Morg", cutOpt&&cutM_SR ); 
  int NdatAll = hmdat->GetEntries(); 
  std::cout<<"real data: N= "<< std::setprecision(8) << hmdat->GetEntries()  <<std::endl;

  sigTree->Project("hmsig", "Ks_Morg", cutOpt&&cutM_SR&&cutSig);
  sigTree->Project("hmsigCutEff", "Ks_Morg", cutOpt&&cutM_SR&&cutSig&&"abs(Ks_Morg-0.497611)<0.01"); 
  double NsigInput = hmsig->GetEntries(); 
  double NsigInputCut = hmsigCutEff->GetEntries(); 
  double ratio_sig = NsigInputCut*1.0/NsigInput ; 
  cout<<"Ks SR eff= "<< NsigInputCut <<" / "<< NsigInput <<" = "<< ratio_sig <<endl;
  hmsig->Scale( scaleSIG ); 

  //bkg = non-Ks bkg + others bkg
  gmcTree->Project("hmbkg_Ks", "Ks_Morg", cutOpt&&cutM_SR&&cutBkg&&"Ks_isSignal==1");
  gmcTree->Project("hmbkg_nonKs", "Ks_Morg", cutOpt&&cutM_SR&&cutBkg&&"Ks_isSignal!=1");
  int Nbkg0 = hmbkg_nonKs->GetEntries()+hmbkg_Ks->GetEntries(); 
  hmbkg_nonKs->Scale( scaleBKG );                       
  hmbkg_Ks->Scale( scaleBKG );                       
  hmbkg_Ks->Sumw2(); hmsig->Sumw2(); hmbkg_nonKs->Sumw2(); 
  hmsig->Add( hmbkg_Ks ); 
  hmall->Add( hmsig, hmbkg_nonKs, 1, 1 ); 

  std::cout<<"observed signal N_S = "<< NsigInput <<" from signal MC (Norg= "<<std::setprecision(8) << hmsig->GetEntries() <<") scaled by factor= "<< scaleSIG << std::endl; 
  std::cout<<"expected bkg N_B = "<< Nbkg0*scaleBKG <<" from generic MC (Norg= "<< Nbkg0 <<") scaled by factor= "<< scaleBKG <<" ... "<<std::endl; 

  NameAxes( hmdat, xname, yname );
  NameAxes( hmall, xname, yname );
  NameAxes( hmsig, xname, yname );
  NameAxes( hmbkg_nonKs, xname, yname );
  
  THStack *hstLcMass = new THStack("hstLcMass", "Stacked M(xic) histograms" );
  hstLcMass->Add( hmbkg_nonKs );
  hstLcMass->Add( hmsig );
  hmsig->SetFillColor(5);
  hmsig->SetLineColor(5); 
  hmsig->SetLineWidth(1); 
  hmbkg_nonKs->SetFillColor(8);
  hmbkg_nonKs->SetLineColor(8);
  hmbkg_nonKs->SetLineWidth(1);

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
  leg0->AddEntry( hmsig, "Signal K_{S}^{0}", "F");
  leg0->AddEntry( hmbkg_nonKs, "Background non-K_{S}^{0}", "F");
  leg0->SetFillStyle(0);
  leg0->SetTextFont(42);
  leg0->Draw();

  cav2->Print("plot/DrawMassKs_chn4.pdf");
}


