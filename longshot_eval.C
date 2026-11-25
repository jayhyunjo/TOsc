// Long shots on stored 4000-toy samples: (1) mean instead of median of the
// per-toy limits (linear and log space); (2) wrong CLs threshold (0.10, 0.0455).
void longshot_eval(){
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pm=(TGraph*)fr.Get("gh_median_val");
  auto ev=[](TGraph*g,double y)->double{ for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\n row   dm2    med/pub | mean_lin/pub mean_log/pub | med(CLs<0.10)/pub med(CLs<0.0455)/pub\n");
  for(int ROW : {40,45,46,47,48,49,61}){
    TString dir = (ROW>=45&&ROW<=49)? TString::Format("test_core_r%d",ROW) : TString::Format("test_core_r%d",ROW);
    TChain ch("tree"); ch.Add(dir+"/*.root");
    if(ch.GetEntries()==0){ // controls live elsewhere: hisigma for 47/61 handled above; use smaller runs
      ch.Add(TString::Format("test_hisigma_r%d/*.root",ROW)); if(ch.GetEntries()==0) continue; }
    int idm2,iamp; std::vector<double>*cs=0;
    ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp); ch.SetBranchAddress("cls_sm",&cs);
    std::vector<std::vector<double>> C(60);
    for(int i=0;i<ch.GetEntries();i++){ ch.GetEntry(i); if(idm2==ROW) C[iamp]=*cs; }
    int NSM=0; for(auto&v:C) if(!v.empty()){NSM=v.size();break;} if(!NSM) continue;
    auto limits=[&](double thr)->std::vector<double>{ std::vector<double> L;
      for(int m=0;m<NSM;m++) for(int j=1;j<60;j++){ if(C[j-1].empty()||C[j].empty()) continue;
        double c0=C[j-1][m],c1=C[j][m];
        if(c0>thr&&c1<=thr){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
          L.push_back(x0+(x1-x0)*(thr-c0)/(c1-c0)); break; } } return L; };
    std::vector<double> L=limits(0.05); std::sort(L.begin(),L.end()); int n=L.size();
    double med=pow(10,L[n/2]);
    double mlin=0, mlog=0; for(double v:L){ mlin+=pow(10,v); mlog+=v; } mlin/=n; mlog=pow(10,mlog/n);
    std::vector<double> L10=limits(0.10); std::sort(L10.begin(),L10.end());
    std::vector<double> L2s=limits(0.0455); std::sort(L2s.begin(),L2s.end());
    double dm2=pow(10,-2+(ROW+0.5)*4./80), P=ev(pm,dm2);
    printf(" %2d  %6.3f   %5.3f  |    %5.3f       %5.3f     |      %5.3f            %5.3f\n",ROW,dm2,
      med/P, mlin/P, mlog/P,
      L10.empty()? -1 : pow(10,L10[L10.size()/2])/P,
      L2s.empty()? -1 : pow(10,L2s[L2s.size()/2])/P);
  }
}
