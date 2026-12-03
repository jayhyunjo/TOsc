// distribution-level check of the final grid vs production files, rows 47/61
void dist_fcfinal2(){
  TFile fx("Xiangpan_reference/zz_results_pvalue_map.root");
  for(int R : {47,61}){
    double dm2=pow(10,-2+(R+0.5)*4./80), ld=log10(dm2);
    std::vector<double> H;
    for(int t=3;t<=1002;t++){ TGraph*g=(TGraph*)fx.Get(TString::Format("map_toydata_gh_cls_invert_%05d",t));
      if(!g||g->GetN()<2) continue; double x0,y0,x1,y1; g->GetPoint(0,x0,y0); g->GetPoint(g->GetN()-1,x1,y1);
      if(!((ld>=x0&&ld<=x1)||(ld>=x1&&ld<=x0))) continue; H.push_back(g->Eval(ld)); }
    std::sort(H.begin(),H.end());
    TChain ch("tree"); ch.Add("output_3p1_fcfinal2/*.root");
    int idm2,iamp; std::vector<double>*cs=0;
    ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp); ch.SetBranchAddress("cls_sm",&cs);
    std::vector<std::vector<double>> C(60);
    for(long long i=0;i<ch.GetEntries();i++){ ch.GetEntry(i); if(idm2==R) C[iamp]=*cs; }
    int NSM=0; for(auto&v:C) if(!v.empty()){NSM=v.size();break;} if(!NSM){ printf("row %d: no data\n",R); continue; }
    std::vector<double> O;
    for(int m=0;m<NSM;m++) for(int j=1;j<60;j++){ if(C[j-1].empty()||C[j].empty()) continue;
      double c0=C[j-1][m],c1=C[j][m];
      if(c0>0.05&&c1<=0.05){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
        O.push_back(x0+(x1-x0)*(0.05-c0)/(c1-c0)); break; } }
    std::sort(O.begin(),O.end()); int n=O.size();
    printf("row %d (dm2 %.3f): fcfinal2 vs production crossings, diff(dex) at quantiles:\n  ",R,dm2);
    for(double r : {0.10,0.25,0.50,0.75,0.90})
      printf("q%.0f%+.4f  ",r*100,H[(int)(r*H.size())]-O[(int)(r*n)]);
    printf("(n=%d)\n",n);
  }
}
