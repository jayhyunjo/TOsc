#include "/afs/ihep.ac.cn/users/j/jixiangpan/header.icc"
#include "/afs/ihep.ac.cn/users/j/jixiangpan/draw.icc"

//#include "/afs/ihep.ac.cn/users/j/jixp/header.icc"
//#include "/afs/ihep.ac.cn/users/j/jixp/draw.icc"

////////////////////////////////// SUB /////////////////////////////////////////////

void get_CL_curve(TH2 *h2_CL_input, TGraph *gh_CL_curve, int flag_index);

/////////////////////////////////////////////////////////////////////////
///////////////////////////////// MAIN //////////////////////////////////
/////////////////////////////////////////////////////////////////////////

int main(int argc, char** argv)
{
  cout<<endl;
  cout<<" ---> cls map"<<endl;
  cout<<endl;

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

  int display = 0;
  int file    = 0;

  int idm2 = -1;
  int ituu = -1;
  
  for(int i=1; i<argc; i++) {
    if( strcmp(argv[i],"-d")==0 ) {
      stringstream convert( argv[i+1] );
      if(  !( convert>>display ) ) { cerr<<" ---> Error display !"<<endl; exit(1); }
    }
    
    if( strcmp(argv[i],"-f")==0 ) {
      stringstream convert( argv[i+1] );
      if(  !( convert>>file ) ) { cerr<<" ---> Error file !"<<endl; exit(1); }
    }
    
    if( strcmp(argv[i],"-idm2")==0 ) {
      stringstream convert( argv[i+1] );
      if(  !( convert>>idm2 ) ) { cerr<<" ---> Error idm2 !"<<endl; exit(1); }
    }
    
    if( strcmp(argv[i],"-it14")==0 ) {
      stringstream convert( argv[i+1] );
      if(  !( convert>>ituu ) ) { cerr<<" ---> Error ituu !"<<endl; exit(1); }
    }
    
  }

  if( !display ) {
    gROOT->SetBatch( 1 );
  }
  
  TApplication theApp("theApp",&argc,argv);
  
  /////////////////////////////////////////////////////////////////////////

  TString roostr = "";

  ///////
  
  const int NUM_dm2 = 80;
  const int NUM_ttt = 60;

  double low_dm2_log = -2;
  double hgh_dm2_log = 2;

  double low_ttt_log = -4;
  double hgh_ttt_log = 0;
  
  /////////////////////////////////////////////////////////////////////////

  roostr = "zz_results_plines_total.root";
  
  TFile *inputfile = new TFile(roostr, "read");
  TTree *tree = (TTree*)inputfile->Get("tree_cls");
  int entries = tree->GetEntries();
  cout<<endl;
  cout<<" ---> entries "<<entries<<endl;
  cout<<endl;

  ///////
  
  // Declaration of leaf types
  Int_t           grid_idx_dm2;
  Int_t           grid_idx_ttt;
  Int_t           toydata_index;
  Int_t           pline_4vToy;
  Int_t           pline_3vToy;

  // List of branches
  TBranch        *b_grid_idx_dm2;   //!
  TBranch        *b_grid_idx_ttt;   //!
  TBranch        *b_toydata_index;   //!
  TBranch        *b_pline_4vToy;   //!
  TBranch        *b_pline_3vToy;   //!

  // Set branch addresses and branch pointers
  tree->SetBranchAddress("grid_idx_dm2", &grid_idx_dm2, &b_grid_idx_dm2);
  tree->SetBranchAddress("grid_idx_ttt", &grid_idx_ttt, &b_grid_idx_ttt);
  tree->SetBranchAddress("toydata_index", &toydata_index, &b_toydata_index);
  tree->SetBranchAddress("pline_4vToy", &pline_4vToy, &b_pline_4vToy);
  tree->SetBranchAddress("pline_3vToy", &pline_3vToy, &b_pline_3vToy);

  ///////

  map<int, int>map_toydata_index;
  for(int ientry=0; ientry<entries; ientry++) {
    tree->GetEntry(ientry);
    map_toydata_index[toydata_index] = toydata_index;
  }

  map<int, TH2D*>map_toydata_h2_space_basic;
  map<int, TH2D*>map_toydata_h2_space_basic_back;
  map<int, TGraph*>map_toydata_gh_cls;
  map<int, TGraph*>map_toydata_gh_cls_invert;
  
  for(auto it=map_toydata_index.begin(); it!=map_toydata_index.end(); it++) {
    toydata_index = it->first;
    roostr = TString::Format("map_toydata_h2_space_basic_%05d", toydata_index);
    map_toydata_h2_space_basic[toydata_index] = new TH2D(roostr, roostr, NUM_ttt, low_ttt_log, hgh_ttt_log, NUM_dm2, low_dm2_log, hgh_dm2_log);
    
    roostr = TString::Format("map_toydata_h2_space_basic_back_%05d", toydata_index);
    map_toydata_h2_space_basic_back[toydata_index] = new TH2D(roostr, roostr, NUM_ttt, low_ttt_log, hgh_ttt_log, NUM_dm2, low_dm2_log, hgh_dm2_log);

    roostr = TString::Format("map_toydata_gh_cls_%05d", toydata_index);
    map_toydata_gh_cls[toydata_index] = new TGraph();
    map_toydata_gh_cls[toydata_index]->SetName(roostr);
    
    roostr = TString::Format("map_toydata_gh_cls_invert_%05d", toydata_index);
    map_toydata_gh_cls_invert[toydata_index] = new TGraph();
    map_toydata_gh_cls_invert[toydata_index]->SetName(roostr);
    
  }
  
  /////////////////////////////////////////////////////////////////

  cout<<endl;

  map<int, map<int, map<int, int> > >map_toydata_dm2_ttt_pline_3vToy;
  map<int, map<int, map<int, int> > >map_toydata_dm2_ttt_pline_4vToy;
  
  for(int ientry=0; ientry<entries; ientry++) {
    if( ientry%(entries/20)==0 ) cout<<TString::Format(" ---> processing %6.4f", ientry*1./entries)<<endl;
    
    tree->GetEntry(ientry);

    map_toydata_dm2_ttt_pline_3vToy[toydata_index][grid_idx_dm2][grid_idx_ttt] += pline_3vToy;
    map_toydata_dm2_ttt_pline_4vToy[toydata_index][grid_idx_dm2][grid_idx_ttt] += pline_4vToy;
  }

  for(auto it_toydata=map_toydata_dm2_ttt_pline_3vToy.begin(); it_toydata!=map_toydata_dm2_ttt_pline_3vToy.end(); it_toydata++) {

    toydata_index = it_toydata->first;  

    if( toydata_index%100==0 ) cout<<TString::Format(" ---> processing %6d", toydata_index)<<endl;

    for(auto it_dm2=it_toydata->second.begin(); it_dm2!=it_toydata->second.end(); it_dm2++) {

      for(auto it_ttt=it_dm2->second.begin(); it_ttt!=it_dm2->second.end(); it_ttt++) {

	grid_idx_dm2 = it_dm2->first;
	grid_idx_ttt = it_ttt->first;	
	
	int lines_3vToy = map_toydata_dm2_ttt_pline_3vToy[toydata_index][grid_idx_dm2][grid_idx_ttt];
	int lines_4vToy = map_toydata_dm2_ttt_pline_4vToy[toydata_index][grid_idx_dm2][grid_idx_ttt];

	double CLs_value = 0;
	if( lines_3vToy==0 ) {
	  if( lines_4vToy==0 ) CLs_value = 0;
	  else CLs_value = 1;
	}
	else CLs_value = lines_4vToy*1./lines_3vToy;
	if( lines_4vToy>=lines_3vToy ) CLs_value = 1;

	double confidence_value = 1 - CLs_value;

	map_toydata_h2_space_basic[toydata_index]->SetBinContent(grid_idx_ttt, grid_idx_dm2, confidence_value);
	map_toydata_h2_space_basic_back[toydata_index]->SetBinContent(grid_idx_ttt, grid_idx_dm2, confidence_value);

      }
    }
  }

  /////////////////////////////////////////////////////////////////

  // cout<<endl;
  
  // for(int ientry=0; ientry<entries; ientry++) {
  //   if( ientry%(entries/20)==0 ) cout<<TString::Format(" ---> processing %6.4f", ientry*1./entries)<<endl;
    
  //   tree->GetEntry(ientry);

  //   ///////
    
  //   int lines_3vToy = pline_3vToy;
  //   int lines_4vToy = pline_4vToy;

  //   double CLs_value = 0;
  //   if( lines_3vToy==0 ) {
  //     if( lines_4vToy==0 ) CLs_value = 0;
  //     else CLs_value = 1;
  //   }
  //   else CLs_value = lines_4vToy*1./lines_3vToy;
  //   if( lines_4vToy>=lines_3vToy ) CLs_value = 1;

  //   double confidence_value = 1 - CLs_value;

  //   map_toydata_h2_space_basic[toydata_index]->SetBinContent(grid_idx_ttt, grid_idx_dm2, confidence_value);
  //   map_toydata_h2_space_basic_back[toydata_index]->SetBinContent(grid_idx_ttt, grid_idx_dm2, confidence_value);
    
  // }

  /////////////////////////////////////////////////////////////////

  cout<<endl;

  for(auto it=map_toydata_index.begin(); it!=map_toydata_index.end(); it++) {
    toydata_index = it->first;
    get_CL_curve(map_toydata_h2_space_basic_back[toydata_index], map_toydata_gh_cls[toydata_index], toydata_index);

    int size = map_toydata_gh_cls[toydata_index]->GetN();
    for(int idx=0; idx<size; idx++) {
      double xx, yy;
      map_toydata_gh_cls[toydata_index]->GetPoint(idx, xx, yy);
      map_toydata_gh_cls_invert[toydata_index]->SetPoint(idx, yy, xx);
    }
    
  }  

  ///////

  TFile *outfile = new TFile("zz_results_pvalue_map.root", "recreate");
  for(auto it=map_toydata_index.begin(); it!=map_toydata_index.end(); it++) {
    toydata_index = it->first;
    map_toydata_h2_space_basic[toydata_index]->Write();
    map_toydata_gh_cls[toydata_index]->Write();
    map_toydata_gh_cls_invert[toydata_index]->Write();
  }
  outfile->Close();
  
  ///////

  if( !display ) {
    gROOT->SetBatch( 1 );
  }


  if( 1 ) {
    for(auto it=map_toydata_index.begin(); it!=map_toydata_index.end(); it++) {
      toydata_index = it->first;

      roostr = TString::Format("canv_temp_%04d", toydata_index );
      TCanvas *canv_temp = new TCanvas(roostr, roostr, 800, 600);
      canv_temp->SetRightMargin(0.1);
      map_toydata_h2_space_basic[toydata_index]->GetZaxis()->SetRangeUser(0.6, 1);
      map_toydata_h2_space_basic[toydata_index]->SetContour(100);
      map_toydata_h2_space_basic[toydata_index]->Draw("colz");
      map_toydata_gh_cls[toydata_index]->Draw("same l");
      roostr = TString::Format("canv_temp_%04d.png", toydata_index );
      canv_temp->SaveAs(roostr);
    }
  }

  /////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////

  cout<<endl;
  if( display ) {
    cout<<" Enter Ctrl+c to end the program"<<endl;
    cout<<" Enter Ctrl+c to end the program"<<endl;
    cout<<endl;
    theApp.Run();
  }

  cout<<endl<<" ---> Finished"<<endl<<endl;

  return 0;
}


////////////////////////
////////////////////////
////////////////////////

void get_CL_curve(TH2 *h2_CL_input, TGraph *gh_CL_curve, int flag_index)
{
  gROOT->SetBatch( 1 );
  
  TString roostr = "";
  
  roostr = TString::Format("canv_list_95_%04d", flag_index);
  TCanvas *canv_list_95 = new TCanvas(roostr, roostr, 800, 600);
  cout<<endl<<" ---> "<<roostr<<endl;

  double user_contours_95[1] = {0.95};
  //double user_contours_95[1] = {0.683};    
  h2_CL_input->SetContour(1, user_contours_95);

  // Draw contours as filled regions, and Save points
  h2_CL_input->Draw("CONT Z LIST");
  canv_list_95->Update();

  // Get Contours
  TObjArray *conts = (TObjArray*)gROOT->GetListOfSpecials()->FindObject("contours");
 
  if (!conts){
    printf("*** No Contours Were Extracted!\n");
  }
 
  TList* contLevel = nullptr;
  TGraph* curv     = nullptr;
 
  Int_t TotalConts = conts->GetSize();
 
  printf("TotalConts = %d\n", TotalConts);
 
  for(int i = 0; i < TotalConts; i++){
    contLevel = (TList*)conts->At(i);
    printf("Contour %d has %d Graphs\n", i, contLevel->GetSize());
  }

  ///////

  int j_maxsize_index = 0;
  int j_maxsize = -1;

  int num_graphs = contLevel->GetSize();
    
  for(int i = 0; i < TotalConts; i++) {
    contLevel = (TList*)conts->At(i);

    if(i!=0) continue;// only use the one having the most points

    for(int j = 0; j < contLevel->GetSize(); j++) {
      curv = (TGraph*)contLevel->At(j);
      int Npoints = curv->GetN();
      printf(" ---> graph %2d, size %3d\n", j+1, Npoints);

      if( Npoints >=j_maxsize  ) {
	j_maxsize = Npoints;
	j_maxsize_index = j;
      }      
      
    }// for(int j = 0; j < contLevel->GetSize(); j++)
  }// for(int i = 0; i < TotalConts; i++)

  ///////

  for(int i = 0; i < TotalConts; i++) {
    contLevel = (TList*)conts->At(i);

    if(i!=0) continue;// only use the one having the most points

    for(int j = 0; j < contLevel->GetSize(); j++) {
      curv = (TGraph*)contLevel->At(j);
      int Npoints = curv->GetN();
      //printf(" ---> graph %2d, size %3d\n", j+1, Npoints);

      

      // if( num_graphs==2 ) {
      // 	for(int ip=0; ip<Npoints; ip++) {
      // 	  double dm2_val, ttt_val;
      // 	  curv->GetPoint(ip, ttt_val, dm2_val);
	  
      // 	  //gh_CL_curve->SetPoint( gh_CL_curve->GetN(), pow(10, ttt_val), pow(10, dm2_val) );
	  
      // 	  gh_CL_curve->SetPoint( gh_CL_curve->GetN(), ttt_val, dm2_val );	  
      // 	}// for(int ip=0; ip<Npoints; ip++)
      // }
      // else {
      
	if(j==j_maxsize_index) {
	  for(int ip=0; ip<Npoints; ip++) {
	    double dm2_val, ttt_val;
	    curv->GetPoint(ip, ttt_val, dm2_val);
	  
	    //gh_CL_curve->SetPoint( gh_CL_curve->GetN(), pow(10, ttt_val), pow(10, dm2_val) );

	    gh_CL_curve->SetPoint( gh_CL_curve->GetN(), ttt_val, dm2_val );	  
	  }// for(int ip=0; ip<Npoints; ip++)
	}// if(j==j_maxsize_index)

      // }
      

      
    }// for(int j = 0; j < contLevel->GetSize(); j++)
  }// for(int i = 0; i < TotalConts; i++)

  ///////

  // for(int i = 0; i < TotalConts; i++) {
  //   contLevel = (TList*)conts->At(i);

  //   if(i!=0) continue;// only use the one having the most points
    
  //   for(int j = 0; j < contLevel->GetSize(); j++) {
  //     curv = (TGraph*)contLevel->At(j);
  //     int Npoints = curv->GetN();
  //     printf(" ---> graph %2d, size %3d\n", j+1, Npoints);

  //     if(i==0) {
  // 	for(int ip=0; ip<Npoints; ip++) {
  // 	  double dm2_val, ttt_val;
  // 	  curv->GetPoint(ip, ttt_val, dm2_val);
	  
  // 	  //gh_CL_curve->SetPoint( gh_CL_curve->GetN(), pow(10, ttt_val), pow(10, dm2_val) );

  // 	  gh_CL_curve->SetPoint( gh_CL_curve->GetN(), ttt_val, dm2_val );
	  
  // 	}// for(int ip=0; ip<Npoints; ip++)
  //     }
      
  //   }// for(int j = 0; j < contLevel->GetSize(); j++)
  // }// for(int i = 0; i < TotalConts; i++)

  // cout<<endl;

  gROOT->SetBatch( 0 );
}

