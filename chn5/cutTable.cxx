//#######################################################
//# ccbar -> Xi_c+ anything
//#           |->(chn1) Xi- pi+ pi+ (Ref)
//#           |->(chn3) Lambda0 Ks pi+ (CF)
//#           \->(chn6) p Ks Ks (CF)      
//######################################################
// ----------- chn3: Xi_c+ -> [Lambda0 -> p pi-] Ks pi+  -----------------------
TCut cutLam = "abs(Hyp_Morg-1.115683)<0.0035&&LamPrtn_pIDk>0.6&&LamPrtn_pIDpi>0.6&&(Hyp_Fd/Hyp_FdErr)>10.0";
TCut cutKs = "abs(Ks_Morg-0.497611)<0.01&&(Ks_Fd*1.0/Ks_FdErr)>10";
TCut cutHp3 = "abs(H3_dr)<0.5&&abs(H3_dz)<2.0&&H3_kID<0.4";
TCut cutxp_Lam = "Xic_xp>0.54&&Xic_chisq<40&&(Xic_Fd/Xic_FdErr)>1.0";
TCut cutM_FR = "Xic_M>2.425&&Xic_M<2.52";  //Fit region
TCut cutopt_Lam = cutLam&&cutKs&&cutHp3&&cutxp_Lam&&cutM_FR;

// ----------- chn2: Xi_c+ -> [Xi- -> [Lambda -> p pi-] pi-] K+ pi+ -----------
/*TCut cutLam_SCSXim = "abs(HypLam_Morg-1.115683)<0.0035&&HypLamPrtn_pIDk>0.6&&HypLamPrtn_pIDpi>0.6";
TCut cutXim_SCSXim = "abs(Hyp_Morg-1.32171)<0.006&&(Hyp_Fd/Hyp_FdErr)>200&&Hyp_chisqv<100";
TCut cutxp_SCSXim = "Xic_xp>0.6&&Xic_chisq<48&&Xic_Fd/Xic_FdErr)>2.25";
TCut cutM_FR_SCSXim = "Xic_M>2.425&&Xic_M<2.52";
TCut cutopt_SCSXim = cutLam_SCSXim&&cutXim_SCSXim&&cutHp3&&cutxp_SCSXim&&cutM_FR_SCSXim&&&&cutXimPim;
*/
// ----------- chn4: Xi_c+ -> [Lambda0 -> p pi-] Ks K+  -----------------------
/*TCut cutLam_SCSLam = "abs(Hyp_Morg-1.115683)<0.0035&&LamPrtn_pIDk>0.6&&LamPrtn_pIDpi>0.6&&(Hyp_Fd/Hyp_FdErr)>10.0";
TCut cutKs_SCSLam = "abs(Ks_Morg-0.497611)<0.01&&(Ks_Fd*1.0/Ks_FdErr)>10";
TCut cutxp_SCSLam = "Xic_xp>0.54&&Xic_chisq<40&&(Xic_Fd/Xic_FdErr)>1.0";
TCut cutM_FR_SCSLam = "Xic_M>2.425&&Xic_M<2.52";  //Fit region
TCut cutopt_SCSLam = cutLam_SCSLam&&cutKs_SCSLam&&cutxp_SCSLam&&cutM_FR_SCSLam;
*/
// ----------- chn5: Xi_c+ -> [Omega- -> [Lambda -> p pi-] K-] K+ pi+ -----------
TCut cutLam_Omg = "abs(HypLam_Morg-1.115683)<0.0035&&HypLamPrtn_pIDk>0.6&&HypLamPrtn_pIDpi>0.6";
TCut cutOmg_Omg = "abs(Hyp_Morg-1.67245)<0.0035&&(Hyp_Fd/Hyp_FdErr)>10.0&&Hyp_chisqv<100";
TCut cutxp_Omg = "Xic_xp>0.5&&Xic_chisq<200";
TCut cutM_FR_Omg = "Xic_M>2.425&&Xic_M<2.52";
TCut cutHp2_Omg = "abs(H2_dr)<0.5&&abs(H2_dz)<2.0&&H2_kID>0.6";
TCut cutHp3_Omg = "abs(H3_dr)<0.5&&abs(H3_dz)<2.0&&H3_kID<0.4";
TCut cutopt_Omg = cutLam_Omg&&cutOmg_Omg&&cutHp2_Omg&&cutHp3_Omg&&cutxp_Omg&&cutM_FR_Omg;

// ----------- chn6: Xi_c+ -> p Ks Ks ------------------------------------------
TCut cutHp_prtn = "abs(prtn_dr)<0.5&&abs(prtn_dz)<2.0&&prtn_pIDk>0.6&&prtn_pIDpi>0.6"; 
// TCut cutKs (same as above)
TCut cutKs2 = "abs(Ks2_Morg-0.497611)<0.01&&(Ks2_Fd*1.0/Ks2_FdErr)>10";
TCut cutxp_prtn = "Xic_xp>0.54&&Xic_chisq<40&&(Xic_Fd/Xic_FdErr)>1.0";
// TCut cutM_FR (same as above)
TCut cutopt_prtn = cutHp_prtn&&cutKs&&cutKs2&&cutxp_prtn&&cutM_FR;

// ----------- chn1: Xi_c+ -> [Xi- -> [Lambda -> p pi-] pi-] pi+ pi+ -----------
TCut cutLam_Ref = "abs(HypLam_Morg-1.115683)<0.0035&&HypLamPrtn_pIDk>0.6&&HypLamPrtn_pIDpi>0.6";
TCut cutXimPim = "HypHm_kID<1.0";  //no PID requirement
TCut cutXim = "abs(Hyp_Morg-1.32171)<0.006&&(Hyp_Fd/Hyp_FdErr)>10";
TCut cutHp2 = "abs(H2_dr)<0.5&&abs(H2_dz)<2.0&&H2_kID<0.4";
// TCut cutHp3 (same as above)
TCut cutxp_Ref = "Xic_xp>0.54&&Xic_chisq<200";
TCut cutM_FR_Ref = "Xic_M>2.41&&Xic_M<2.53";  //Fit region
TCut cutopt_Ref = cutLam_Ref&&cutXimPim&&cutXim&&cutHp2&&cutHp3&&cutxp_Ref&&cutM_FR_Ref; 


// M(Xic) signal region for optimization
TCut cutM_SR = "abs(Xic_M-2.46771)<0.017"; 
// M(Xic) sideband region for background estimation 
TCut cutM_SB = "abs(Xic_M-2.46771)>0.025&&abs(Xic_M-2.46771)<0.042"; 
TCut cutM_SR_Ref = "abs(Xic_M-2.46771)<0.020"; 
TCut cutM_SB_Ref = "abs(Xic_M-2.46771)>0.030&&abs(Xic_M-2.46771)<0.050"; 
TCut cutM_SR_Omg = "abs(Xic_M-2.46771)<0.009";
TCut cutM_SB_Omg = "abs(Xic_M-2.46771)>0.015&&abs(Xic_M-2.46771)<0.033";

//MC truth-matching info
TCut cutGen = "abs(genXic_mcPDG)==4232"; 

TCut cutXicp = "Xic_chg>0"; 
TCut cutXicm = "Xic_chg<0"; 

//---Truth matching-------------------------------------------
TCut cutSig0 = "Xic_isSignal==1";
TCut cutSig1 = "Xic_mcErrors==132&&abs(Xic_mcPDG)==4122";
TCut cutSig2 = "Xic_mcErrors==4&&abs(Xic_mcPDG)==4122"; 
TCut cutSig = (cutSig0||cutSig1||cutSig2);
TCut cutBkg = !cutSig&&"Xic_mcErrors!=512";


// in Xic+ -> Lambda Ks pi+ (SCS)
TCut cutNonKs = "Xic_mcErrors==256&&Ks_isSignal!=1&&Lam_isSignal==1";  
TCut cutNonLam = "Xic_mcErrors==256&&Ks_isSignal==1&&Lam_isSignal!=1";   
// feeddown bkg: Xic+ -> Sigma0 Ks pi+, Sigma0 -> Lambda gamma_missing 
TCut cutSig0Feed = "Xic_mcErrors==16&&abs(Hyp_genMotherPDG)==3212"; 
TCut cutCmb = !cutSig0Feed&&cutBkg;

// expected produced signal sample for individual channel
// Total Xi_c+ product yield N_prod = 5.6x10^6 
// expected produced signals in real data (before detection): 
//    chn1: N_prod*BR = 2.4x10^5 
//    chn3: N_prod*BR = 5.3x10^4 (theoretical in PRD 99, 073003 (2019))
//    chn6: N_prod*BR = 2.9x10^4 (theoretical) vs 1.6x10^4 (PDG) ==> I prefer the PDG info
// produced signal yield of signal MC at generator level (by gXXX->GetEntries())
//    chn1: N_gen = 725177  -> MC16rd
//    chn1: N_gen = 731205  -> MC16rd
//    chn1: N_gen = 742816  -> MC16rd
double scaleSIG_chn1 = 2.4*1.0/(35.36686+34.90862);
double scaleSIG_chn2 = 2734.04/(706226.0+697127.0);
double scaleSIG_chn3 = 5.3*1.0/(70.7999+70.0975);
double scaleSIG_chn4 = 5356.75/(709253.0+702097.0);
double scaleSIG_chn5 = 4394.23/(710379.0+701683.0);
double scaleSIG_chn6 = 1.6*1.0/(71.4928+71.5319);

