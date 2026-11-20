// deterministic regression: patched scanner, default mode, must reproduce the
// final2 values of chi2d_min / Dchi2_data / t24_d at every row-40 grid point.
void regress_check(){
  auto load=[](TString dir,int ROW,std::map<int,std::vector<double>>&out){
    TChain ch("tree"); ch.Add(dir+"/*.root");
    int idm2,iamp; double c,dd,t24;
    ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp);
    ch.SetBranchAddress("chi2d_min",&c); ch.SetBranchAddress("Dchi2_data",&dd);
    ch.SetBranchAddress("t24_d",&t24);
    for(int i=0;i<ch.GetEntries();i++){ ch.GetEntry(i);
      if(idm2==ROW) out[iamp]={c,dd,t24}; } };
  std::map<int,std::vector<double>> A,B;
  load("output_3p1_final2",40,A); load("test_regress_r40",40,B);
  double mx=0; int n=0;
  for(auto&kv:B){ if(!A.count(kv.first)) continue; n++;
    for(int j=0;j<3;j++){ double d=fabs(kv.second[j]-A[kv.first][j]); if(d>mx) mx=d; } }
  printf("REGRESSION row40: %d points compared, max |diff| over chi2d_min/Dchi2_data/t24_d = %.3e  -> %s\n",
    n, mx, (n>=60&&mx<1e-9)?"PASS":"CHECK");
}
