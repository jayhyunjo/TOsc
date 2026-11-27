//#include "/afs/ihep.ac.cn/users/j/jixiangpan/header.icc"
//#include "/afs/ihep.ac.cn/users/j/jiianggpan/draw.icc"

#include "/afs/ihep.ac.cn/users/j/jixp/header.icc"
#include "/afs/ihep.ac.cn/users/j/jixp/draw.icc"

/////////////////////////////////////////////////////////////////////////
///////////////////////////////// MAIN //////////////////////////////////
/////////////////////////////////////////////////////////////////////////

int main(int argc, char** argv)
{
  cout<<endl;
  cout<<" ---> get the scan-minimum values at obj-grid (dm2, tuu)"<<endl;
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

  TString dir_basic = "../";
  
  /////////////////////////////////////////////////////////////////////////

  cout<<TString::Format(" ---> obj-grid (idm2, ituu): %3d %3d", idm2, ituu)<<endl<<endl;

  ///////
  
  // Declaration of leaf types
  Int_t           grid_idx_dm2;
  Int_t           grid_idx_ttt;
  Int_t           i_toydata;
  Double_t        data_val_dm2;
  Double_t        data_val_ttt;
  Double_t        data_val_t24_prof;
  Double_t        chi2_4v_with_data;
  Double_t        chi2_3v_with_data;
  Double_t        dchi2_with_data;
  vector<double>  *vec_chi2_4v_with_4vToy;
  vector<double>  *vec_chi2_3v_with_4vToy;
  vector<double>  *vec_dchi2_with_4vToy;
  vector<double>  *vec_chi2_4v_with_3vToy;
  vector<double>  *vec_chi2_3v_with_3vToy;
  vector<double>  *vec_dchi2_with_3vToy;

  // List of branches
  TBranch        *b_grid_idx_dm2;   //!
  TBranch        *b_grid_idx_ttt;   //!
  TBranch        *b_i_toydata;   //!
  TBranch        *b_data_val_dm2;   //!
  TBranch        *b_data_val_ttt;   //!
  TBranch        *b_data_val_t24_prof;   //!
  TBranch        *b_chi2_4v_with_data;   //!
  TBranch        *b_chi2_3v_with_data;   //!
  TBranch        *b_dchi2_with_data;   //!
  TBranch        *b_vec_chi2_4v_with_4vToy;   //!
  TBranch        *b_vec_chi2_3v_with_4vToy;   //!
  TBranch        *b_vec_dchi2_with_4vToy;   //!
  TBranch        *b_vec_chi2_4v_with_3vToy;   //!
  TBranch        *b_vec_chi2_3v_with_3vToy;   //!
  TBranch        *b_vec_dchi2_with_3vToy;   //!

  ///////
  
  roostr = dir_basic + TString::Format("/dir_step_3/out_dm2_ttt_%03d_%03d.root", idm2, ituu);
  TFile *inputfile = new TFile(roostr, "read");
  TTree *tree = (TTree*)inputfile->Get("tree");
  int entries = tree->GetEntries();
  cout<<endl;
  cout<<" ---> entries "<<entries<<endl;
  cout<<endl;

  ///////
  
  // Set object pointer
  vec_chi2_4v_with_4vToy = 0;
  vec_chi2_3v_with_4vToy = 0;
  vec_dchi2_with_4vToy   = 0;
  vec_chi2_4v_with_3vToy = 0;
  vec_chi2_3v_with_3vToy = 0;
  vec_dchi2_with_3vToy   = 0;
  
  // Set branch addresses and branch pointers
  tree->SetBranchAddress("grid_idx_dm2", &grid_idx_dm2, &b_grid_idx_dm2);
  tree->SetBranchAddress("grid_idx_ttt", &grid_idx_ttt, &b_grid_idx_ttt);
  tree->SetBranchAddress("i_toydata", &i_toydata, &b_i_toydata);
  tree->SetBranchAddress("data_val_dm2", &data_val_dm2, &b_data_val_dm2);
  tree->SetBranchAddress("data_val_ttt", &data_val_ttt, &b_data_val_ttt);
  tree->SetBranchAddress("data_val_t24_prof", &data_val_t24_prof, &b_data_val_t24_prof);
  tree->SetBranchAddress("chi2_4v_with_data", &chi2_4v_with_data, &b_chi2_4v_with_data);
  tree->SetBranchAddress("chi2_3v_with_data", &chi2_3v_with_data, &b_chi2_3v_with_data);
  tree->SetBranchAddress("dchi2_with_data", &dchi2_with_data, &b_dchi2_with_data);
  tree->SetBranchAddress("vec_chi2_4v_with_4vToy", &vec_chi2_4v_with_4vToy, &b_vec_chi2_4v_with_4vToy);
  tree->SetBranchAddress("vec_chi2_3v_with_4vToy", &vec_chi2_3v_with_4vToy, &b_vec_chi2_3v_with_4vToy);
  tree->SetBranchAddress("vec_dchi2_with_4vToy", &vec_dchi2_with_4vToy, &b_vec_dchi2_with_4vToy);
  tree->SetBranchAddress("vec_chi2_4v_with_3vToy", &vec_chi2_4v_with_3vToy, &b_vec_chi2_4v_with_3vToy);
  tree->SetBranchAddress("vec_chi2_3v_with_3vToy", &vec_chi2_3v_with_3vToy, &b_vec_chi2_3v_with_3vToy);
  tree->SetBranchAddress("vec_dchi2_with_3vToy", &vec_dchi2_with_3vToy, &b_vec_dchi2_with_3vToy);
  
  ///////

  map<int, int>map_i_toydata;
  
  map<int, double>map_data_dchi2;// dchi2 = chi2_4v - chi2_3v
  map<int, int>map_data_pline_4vToy;
  map<int, int>map_data_pline_3vToy;

  for(int ientry=0; ientry<entries; ientry++) {
    tree->GetEntry(ientry);
    map_i_toydata[i_toydata] = i_toydata;
    map_data_dchi2[i_toydata] = dchi2_with_data;

    map_data_pline_4vToy[i_toydata] = 0;
    map_data_pline_3vToy[i_toydata] = 0;
  }

  int size_map_i_toydata = map_i_toydata.size();
  cout<<endl;
  cout<<" ---> size_map_i_toydata "<<size_map_i_toydata<<endl;
  cout<<endl<<endl;

  int nums_toy_pdf = 0;
  
  ///////
  
  for( auto it=map_i_toydata.begin(); it!=map_i_toydata.end(); it++ ) {

    int user_i_toydata = it->first;

    if(user_i_toydata%10==0) cout<<TString::Format(" ---> user_i_toydata %5d", user_i_toydata)<<endl;

    ///////
    
    for(int ientry=0; ientry<entries; ientry++) {
      tree->GetEntry(ientry);

      if( user_i_toydata!=i_toydata ) continue;

      int size_vector = vec_dchi2_with_4vToy->size();      
      
      for(int idx=0; idx<size_vector; idx++) {
	if( vec_dchi2_with_4vToy->at(idx) >  map_data_dchi2[i_toydata] ) map_data_pline_4vToy[i_toydata]++;
	if( vec_dchi2_with_3vToy->at(idx) >  map_data_dchi2[i_toydata] ) map_data_pline_3vToy[i_toydata]++;
      }// for(int idx=0; idx<size_vector; idx++)

      nums_toy_pdf += size_vector;
      
    }// for(int ientry=0; ientry<entries; ientry++)

  }// for( auto it=map_i_toydata.begin(); it!=map_i_toydata.end(); it++ )

  cout<<endl;
  cout<<" ---> nums_toy_pdf "<<nums_toy_pdf/size_map_i_toydata<<endl;
  cout<<endl;
  
  ///////
  
  inputfile->Close();

  /////////////////////////////////////////////////////////////////////////

  int toydata_index = 0;
  int pline_4vToy   = 0;
  int pline_3vToy   = 0;
  
  roostr = TString::Format("out_%03d_%03d.root", grid_idx_dm2, grid_idx_ttt);
  TFile *outfile = new TFile(roostr, "recreate");
  TTree *tree_cls = new TTree("tree_cls", "toydata: 1 for meas, 2 for asimov");
  
  tree_cls->Branch("grid_idx_dm2",   &grid_idx_dm2,   "grid_idx_dm2/I" );
  tree_cls->Branch("grid_idx_ttt",   &grid_idx_ttt,   "grid_idx_ttt/I" );
  tree_cls->Branch("toydata_index",  &toydata_index,  "toydata_index/I" );
  tree_cls->Branch("pline_4vToy",    &pline_4vToy,    "pline_4vToy/I" );
  tree_cls->Branch("pline_3vToy",    &pline_3vToy,    "pline_3vToy/I" );

  for(auto it=map_data_pline_4vToy.begin(); it!=map_data_pline_4vToy.end(); it++) {
    toydata_index = it->first;
    pline_4vToy = map_data_pline_4vToy[toydata_index];
    pline_3vToy = map_data_pline_3vToy[toydata_index];

    tree_cls->Fill();
  }

  tree_cls->Write();
  outfile->Close();
  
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
