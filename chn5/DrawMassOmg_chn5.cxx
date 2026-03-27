#include "/gpfs/home/belle/lilongke/plotstyle/bes3plotstyle.C" 

void DrawMassOmg_chn5()
{
  
  SetStyle();
  SetPrelimStyle();
  TGaxis::SetMaxDigits(3);
  gStyle->SetPadRightMargin(0.08);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetOptStat(0);
  gStyle->SetFillStyle(0);
 
  #include "./cutTable.cxx"
  cutOmg_Omg = "(Hyp_Fd/Hyp_FdErr)>10.0&&Hyp_chisqv<100";
  cutopt_Omg = cutLam_Omg&&cutOmg_Omg&&cutHp2_Omg&&cutHp3_Omg&&cutxp_Omg&&cutM_FR_Omg;
  TCut cutOpt = cutopt_Omg; 
  double scaleSIG = scaleSIG_chn5 ;
  TString ntup = "hOmg";

  int nbin(100);
  double mMean(1.67245), mFitMin(1.66), mFitMax(1.685);
  double mSR_width(0.0035); 
  const char * xname = (char *)"#it{M}(#it{#Lambda}#it{K}^{#minus}) [GeV/#it{c}^{2}]";
  const char * yname = (char *)"Events / [0.25 MeV/#it{c}^{2}]";

  TChain *gmcTree= new TChain( ntup );
  gmcTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_gMC_*.root");
  TChain *datTree= new TChain( ntup );
  datTree->Add("/group/belle/users/pijx24/workarea/works/rootFiles/Xic*_data_*.root");
  TChain *sigTree= new TChain( ntup );
  //sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToOmgPipPip_PHSP.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicpToOmgKpPip_sigMC16rd.root");
  sigTree->Add("/home/belle/lilongke/XicpToLamKsPip/belle2/src_Run2/rootFiles/XicmToOmgKmPim_sigMC16rd.root");

  //to get the scale factor for cmb bkg 
  TH1D* hSBdat = new TH1D("hSBdat","", nbin, mFitMin, mFitMax  );
  TH1D* hSBgmc = new TH1D("hSBgmc","", nbin, mFitMin, mFitMax  );
  datTree->Project("hSBdat", "Hyp_Morg", cutOpt&&cutM_SB_Omg); 
  gmcTree->Project("hSBgmc", "Hyp_Morg", cutOpt&&cutM_SB_Omg&&"Xic_mcErrors!=512" );
  double NSB_gMC = hSBgmc->GetEntries(); 
  double scaleBKG = hSBdat->GetEntries()*1.0/NSB_gMC ; 
  std::cout<<"The corrected factor of background: Ndata/Nbkg(SB)= "<< scaleBKG <<" (vs. 0.25)"<<std::endl;

  TH1D* hmdat = new TH1D("hmdat","", nbin, mFitMin, mFitMax  );
  TH1D* hmall = new TH1D("hmall","", nbin, mFitMin, mFitMax  );
  TH1D* hmsig = new TH1D("hmsig","", nbin, mFitMin, mFitMax  );
  TH1D* hmbkg_Omg = new TH1D("hmbkg_Omg","", nbin, mFitMin, mFitMax  );
  TH1D* hmbkg_nonOmg = new TH1D("hmbkg_nonOmg","", nbin, mFitMin, mFitMax  );
  TH1D* hmsigCutEff = new TH1D("hmsigCutEff","", nbin, mFitMin, mFitMax  );

  datTree->Project("hmdat", "Hyp_Morg", cutOpt&&cutM_SR_Omg ); 
  int NdatAll = hmdat->GetEntries(); 
  std::cout<<"real data: N= "<< std::setprecision(8) << hmdat->GetEntries()  <<std::endl;

  sigTree->Project("hmsig", "Hyp_Morg", cutOpt&&cutM_SR_Omg&&cutSig );
  sigTree->Project("hmsigCutEff", "Hyp_Morg", cutOpt&&cutM_SR_Omg&&cutSig&&"abs(Hyp_Morg-1.67245)<0.0035");
  int NsigInput = hmsig->GetEntries(); 
  double NsigInputCut = hmsigCutEff->GetEntries(); 
  double ratio_sig = NsigInputCut*1.0/NsigInput ; 
  cout<<"Omg SR eff= "<< NsigInputCut <<" / "<< NsigInput <<" = "<< ratio_sig <<endl;
  hmsig->Scale( scaleSIG ); 
  
  gmcTree->Project("hmbkg_nonOmg", "Hyp_Morg", cutOpt&&cutM_SR_Omg&&cutBkg&&"Hyp_isSignal!=1"); 
  gmcTree->Project("hmbkg_Omg", "Hyp_Morg", cutOpt&&cutM_SR_Omg&&cutBkg&&"Hyp_isSignal==1");
  int Nbkg0 = hmbkg_nonOmg->GetEntries()+hmbkg_Omg->GetEntries(); 
  hmbkg_nonOmg->Scale( scaleBKG ); 
  hmbkg_Omg->Scale( scaleBKG );
  hmsig->Sumw2(); hmbkg_Omg->Sumw2(); hmbkg_nonOmg->Sumw2(); 
  hmsig->Add( hmbkg_Omg ); 
  hmall->Add( hmsig, hmbkg_nonOmg, 1, 1 ); 

  std::cout<<"observed signal N_S = "<< NsigInput <<" from signal MC (Norg= "<<std::setprecision(8) << hmsig->GetEntries() <<") scaled by factor= "<< scaleSIG << std::endl; 
  std::cout<<"expected bkg N_B = "<< Nbkg0*scaleBKG <<" from generic MC (Norg= "<< Nbkg0 <<") scaled by factor= "<< scaleBKG <<" ... "<<std::endl; 

  NameAxes( hmdat, xname, yname );
  NameAxes( hmall, xname, yname );
  NameAxes( hmsig, xname, yname );
  NameAxes( hmbkg_nonOmg, xname, yname );
  
  THStack *hstLcMass = new THStack("hstLcMass", "Stacked M histograms" );
  hstLcMass->Add( hmbkg_nonOmg );
  hstLcMass->Add( hmsig );
  hmsig->SetFillColor(5);
  hmsig->SetLineColor(5); 
  hmsig->SetLineWidth(1); 
  hmbkg_nonOmg->SetFillColor(8);
  hmbkg_nonOmg->SetLineColor(8);
  hmbkg_nonOmg->SetLineWidth(1);

  TCanvas* cav2 = new TCanvas("cav2","mass distribution", 600, 480 );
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
  leg0->AddEntry( hmsig, "Signal #Omega^{#minus}", "F");
  leg0->AddEntry( hmbkg_nonOmg, "Background non-#Omega^{#minus}", "F");
  leg0->SetFillStyle(0);
  leg0->SetTextFont(42);
  leg0->Draw();

  cav2->Print("plot/DrawMassOmg_chn5.pdf");

}
