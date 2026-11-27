#include "/afs/ihep.ac.cn/users/j/jixiangpan/header.icc"
#include "/afs/ihep.ac.cn/users/j/jixiangpan/draw.icc"

/////////////////////////////////////////////////////////////////////////
///////////////////////////////// MAIN //////////////////////////////////
/////////////////////////////////////////////////////////////////////////

void read_ue_()
{
  cout<<endl;
  cout<<" ---> cls map"<<endl;
  cout<<endl;

  TString roostr = "";

  ///////
  
  TString filein = "";
  
  ///////
  
  int ntoys_median   = 1002;
  
  double cut_dm2_low = 0.02;
  
  const int NUM_dm2  = 80*3;// used for scan dm2 to draw the graph
  TH1D *h1d_dm2 = new TH1D("h1d_dm2", "h1d_dm2", NUM_dm2, -2, 2);

  /////////////////////////////////////////////////////////// Draw style

  gStyle->SetOptStat(0);
  //gStyle->SetPalette(kBird);

  double snWidth = 2;

  // use medium bold lines and thick markers
  gStyle->SetLineWidth(snWidth);
  gStyle->SetFrameLineWidth(snWidth);
  gStyle->SetHistLineWidth(snWidth);
  gStyle->SetFuncWidth(snWidth);
  gStyle->SetGridWidth(snWidth);
  gStyle->SetLineStyleString(2,"[12 12]"); // postscript dashes
  gStyle->SetMarkerStyle(20);
  gStyle->SetMarkerSize(1.2);
  gStyle->SetEndErrorSize(4);
  gStyle->SetEndErrorSize(0);

  /////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////

  map<int, int>map_flag;
  
  // map_flag[] = 1;
  // map_flag[] = 1;
  // map_flag[] = 1;
  // map_flag[] = 1;
  // map_flag[] = 1;
 
  // map_flag[] = 1;
  // map_flag[] = 1;
  // map_flag[] = 1;
  // map_flag[] = 1;
  // map_flag[] = 1;
 
  ///////////////////////////////////////////////////////////////////////// read and calculate the CLs results
  ///////////////////////////////////////////////////////////////////////// read and calculate the CLs results
  
  double array_dm2_log[NUM_dm2+1] = {0};
  double array_dm2_normal[NUM_dm2+1] = {0};
  for(int idx=1; idx<=NUM_dm2; idx++) {
    array_dm2_log[idx]    = h1d_dm2->GetBinCenter(idx);
    array_dm2_normal[idx] = pow(10, array_dm2_log[idx]);
  }
  
  ///////

  map<int, TGraph*>map_toydata_gh_cls_invert;
  map<int, vector<double>>map_index_vec_values;

  ///////

  roostr = "../"+filein+"/dir_step_4_calculation/zz_results_pvalue_map.root";
  TFile *inputfile = new TFile(roostr, "read");
  
  for(int idx=1; idx<=ntoys_median; idx++) {
    if( map_flag.find(idx)!=map_flag.end() ) continue;

    roostr = TString::Format("map_toydata_gh_cls_invert_%05d", idx);
    map_toydata_gh_cls_invert[idx] = (TGraph*)inputfile->Get(roostr);    
  }// for(int idx=1; idx<=ntoys_median; idx++)
  
  ///////

  TGraph *gh_CLs_meas = new TGraph();
  
  {
    int nn = map_toydata_gh_cls_invert[1]->GetN();
    for(int idx=0; idx<nn; idx++) {
      double val_dm2, val_ttt;
      map_toydata_gh_cls_invert[1]->GetPoint(idx, val_dm2, val_ttt);
      gh_CLs_meas->SetPoint(gh_CLs_meas->GetN(), pow(10, val_ttt), pow(10, val_dm2));
    }
  }
  
  ///////
  
  for(auto it=map_toydata_gh_cls_invert.begin(); it!=map_toydata_gh_cls_invert.end(); it++) {
    int toydata_index = it->first;

    if( toydata_index==1 ) continue;// for meas
    if( toydata_index==2 ) continue;// for asimov
    
    for(int idx=1; idx<=NUM_dm2; idx++) {      
      double val_dm2 = h1d_dm2->GetBinCenter(idx);
      double val_ttt = map_toydata_gh_cls_invert[toydata_index]->Eval( val_dm2 ); 
      map_index_vec_values[idx].push_back( val_ttt );
      
    }// for(int idx=1; idx<=NUM_dm2; idx++)
  }// for(auto it=map_toydata_gh_cls_invert.begin(); it!=map_toydata_gh_cls_invert.end(); it++)
  
  ///////

  for(int idx=1; idx<=NUM_dm2; idx++) {
    sort( map_index_vec_values[idx].begin(), map_index_vec_values[idx].end() );// from small to large
  }
  
  ///////

  double array_tuu_median_val[NUM_dm2+1]              = {0};
  double array_tuu_median_1sigma_left_val[NUM_dm2+1]  = {0};
  double array_tuu_median_1sigma_right_val[NUM_dm2+1] = {0};
  double array_tuu_median_2sigma_left_val[NUM_dm2+1]  = {0};
  double array_tuu_median_2sigma_right_val[NUM_dm2+1] = {0};

  TGraph *gh_median_cv           = new TGraph();
  TGraph *gh_median_1sigma_left  = new TGraph();
  TGraph *gh_median_1sigma_right = new TGraph();
  TGraph *gh_median_2sigma_left  = new TGraph();
  TGraph *gh_median_2sigma_right = new TGraph();

  ///////
  
  double val_1sigma = 0.68268949;
  double val_2sigma = 0.95449974;
  
  for(int idx=1; idx<=NUM_dm2; idx++) {
    int num_results = map_index_vec_values[idx].size();

    array_tuu_median_val[idx]               = map_index_vec_values[idx].at( (int)(num_results*0.5) );;
    
    array_tuu_median_1sigma_left_val[idx]   = map_index_vec_values[idx].at( (int)(num_results*(0.5-val_1sigma/2)) );
    array_tuu_median_1sigma_right_val[idx]  = map_index_vec_values[idx].at( (int)(num_results*(0.5+val_1sigma/2)) );
    
    array_tuu_median_2sigma_left_val[idx]   = map_index_vec_values[idx].at( (int)(num_results*(0.5-val_2sigma/2)) );
    array_tuu_median_2sigma_right_val[idx]  = map_index_vec_values[idx].at( (int)(num_results*(0.5+val_2sigma/2)) );
    
    //////

    array_tuu_median_val[idx]               = pow( 10, array_tuu_median_val[idx] );
    
    array_tuu_median_1sigma_left_val[idx]   = pow( 10, array_tuu_median_1sigma_left_val[idx] );
    array_tuu_median_1sigma_right_val[idx]  = pow( 10, array_tuu_median_1sigma_right_val[idx] );

    array_tuu_median_2sigma_left_val[idx]   = pow( 10, array_tuu_median_2sigma_left_val[idx] );
    array_tuu_median_2sigma_right_val[idx]  = pow( 10, array_tuu_median_2sigma_right_val[idx] );

    //////

    double val_ttt_meas = map_toydata_gh_cls_invert[1]->Eval(array_dm2_log[idx]);
    val_ttt_meas = pow(10, val_ttt_meas);

    if( 0 ) {
      cout<<TString::Format(" ---> %4d, dm2 (eV2): %6.2f, meas %6.4f, median: %6.4f, 1sigma: %6.4f %6.4f, 2sigma: %6.4f %6.4f",
			    idx,
			    array_dm2_normal[idx],
			    val_ttt_meas,
			    array_tuu_median_val[idx],
			    array_tuu_median_1sigma_left_val[idx], array_tuu_median_1sigma_right_val[idx],
			    array_tuu_median_2sigma_left_val[idx], array_tuu_median_2sigma_right_val[idx]
			    )<<endl;
    }
    
    ///////

    if( array_dm2_normal[idx]<cut_dm2_low ) continue;

    gh_median_cv->SetPoint( gh_median_cv->GetN(), array_tuu_median_val[idx], array_dm2_normal[idx] );
    gh_median_1sigma_left->SetPoint(  gh_median_1sigma_left->GetN(),  array_tuu_median_1sigma_left_val[idx],  array_dm2_normal[idx] );
    gh_median_1sigma_right->SetPoint( gh_median_1sigma_right->GetN(), array_tuu_median_1sigma_right_val[idx], array_dm2_normal[idx] );
    gh_median_2sigma_left->SetPoint(  gh_median_2sigma_left->GetN(),  array_tuu_median_2sigma_left_val[idx],  array_dm2_normal[idx] );
    gh_median_2sigma_right->SetPoint( gh_median_2sigma_right->GetN(), array_tuu_median_2sigma_right_val[idx], array_dm2_normal[idx] );
    
  }

  ///////

  TGraph *gh_bands_2sigma = new TGraph();
  int nn_2sigma_left = gh_median_2sigma_left->GetN();
  for(int idx=0; idx<nn_2sigma_left; idx++) {
    double val_dm2, val_ttt;
    gh_median_2sigma_left->GetPoint(idx, val_ttt, val_dm2);
    gh_bands_2sigma->SetPoint(gh_bands_2sigma->GetN(), val_ttt, val_dm2);
  }
  int nn_2sigma_right = gh_median_2sigma_right->GetN();
  for(int idx=nn_2sigma_right-1; idx>=0; idx--) {
    double val_dm2, val_ttt;
    gh_median_2sigma_right->GetPoint(idx, val_ttt, val_dm2);
    gh_bands_2sigma->SetPoint(gh_bands_2sigma->GetN(), val_ttt, val_dm2);
  }
  
  TGraph *gh_bands_1sigma = new TGraph();
  int nn_1sigma_left = gh_median_1sigma_left->GetN();
  for(int idx=0; idx<nn_1sigma_left; idx++) {
    double val_dm2, val_ttt;
    gh_median_1sigma_left->GetPoint(idx, val_ttt, val_dm2);
    gh_bands_1sigma->SetPoint(gh_bands_1sigma->GetN(), val_ttt, val_dm2);
  }
  int nn_1sigma_right = gh_median_1sigma_right->GetN();
  for(int idx=nn_1sigma_right-1; idx>=0; idx--) {
    double val_dm2, val_ttt;
    gh_median_1sigma_right->GetPoint(idx, val_ttt, val_dm2);
    gh_bands_1sigma->SetPoint(gh_bands_1sigma->GetN(), val_ttt, val_dm2);
  }
  
  ////////////////////////////////////////////////////////////////////////////// Plotting
  ////////////////////////////////////////////////////////////////////////////// Plotting

  if( 1 ) {
    
    TCanvas *canv_basic = new TCanvas("canv_basic", "canv_basic", 900, 700);
    canv_basic->SetLogx();
    canv_basic->SetLogy();
    func_canv_margin(canv_basic, 0.15, 0.05, 0.05, 0.15);// left, right, top, bot
    
    TH2D *h2d_basic_space = new TH2D("h2d_basic_space", "", 10, 0.0001, 1, 10, 0.01, 100);    
    h2d_basic_space->Draw();
    func_xy_title(h2d_basic_space, "sin^{2}2#theta_{#mue}", "#Deltam^{2}_{41} (eV^{2})");
    func_title_size(h2d_basic_space, 0.05, 0.05, 0.05, 0.05);
    func_center_title(h2d_basic_space);
    func_title_offset_xy(h2d_basic_space, 1.3, 1.2);

    int color_CLs_meas  = kBlack;
    int color_median_cv = kBlack;

    int color_2sigma    = kYellow;
    int color_1sigma    = kGreen;
    
    gh_bands_2sigma->Draw("same f");
    gh_bands_2sigma->SetFillColor(color_2sigma);
    gh_bands_2sigma->SetLineColor(color_2sigma);

    gh_bands_1sigma->Draw("same f");
    gh_bands_1sigma->SetFillColor(color_1sigma);
    gh_bands_1sigma->SetLineColor(color_1sigma);
   
    gh_median_cv->Draw("same l");
    gh_median_cv->SetLineColor(color_median_cv);
    gh_median_cv->SetLineWidth(3);
    gh_median_cv->SetLineStyle(7);

    gh_CLs_meas->Draw("same l");
    gh_CLs_meas->SetLineColor(color_CLs_meas);
    gh_CLs_meas->SetLineWidth(3);
    gh_CLs_meas->SetLineStyle(1);
    
    h2d_basic_space->Draw("same axis");
    
    ///////
    
    double yy = 0.36-0.06;// bottom
    double xx = -0.02 + 0.4;

    yy = 0.7;// top
  
    TLegend *lg_cmp = new TLegend(0.2+xx, 0.2+yy-0.06*5, 0.45+xx, 0.2+yy);

    lg_cmp->SetHeader("###: 95% CL_{s}");

    lg_cmp->AddEntry(gh_median_cv, "Median sensitivity", "l");
    lg_cmp->AddEntry(gh_bands_1sigma, "1#sigma", "f"); 
    lg_cmp->AddEntry(gh_bands_2sigma, "2#sigma", "f"); 
    lg_cmp->AddEntry(gh_CLs_meas, "Data exclusion", "l");
    
    lg_cmp->Draw();
    lg_cmp->SetBorderSize(0);
    lg_cmp->SetFillStyle(0);
    lg_cmp->SetTextSize(0.05);

    roostr = "canv_"+filein+".png";
    canv_basic->SaveAs(roostr);
    
  }

  
  ///////////////////////////////////

  if( 1 ) {

    TFile *outfile = new TFile("file_"+filein+".root", "recreate");
    
    gh_CLs_meas->SetName("gh_CLs_meas_");
    gh_median_cv->SetName("gh_median_cv_");
    gh_median_1sigma_left->SetName("gh_median_1sigma_left_");
    gh_median_1sigma_right->SetName("gh_median_1sigma_right_");
    gh_median_2sigma_left->SetName("gh_median_2sigma_left_");
    gh_median_2sigma_right->SetName("gh_median_2sigma_right_");

    gh_CLs_meas->Write();
    gh_median_cv->Write();
    gh_median_1sigma_left->Write();
    gh_median_1sigma_right->Write();
    gh_median_2sigma_left->Write();
    gh_median_2sigma_right->Write();

    outfile->Close();
      
  }

  
}
