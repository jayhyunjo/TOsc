void oldflux_eval(){
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pm=(TGraph*)fr.Get("gh_median_val");TGraph*pd=(TGraph*)fr.Get("gh_meas");
  TGraph*p1L=(TGraph*)fr.Get("gh_median_m1sigma"),*p1R=(TGraph*)fr.Get("gh_median_p1sigma");
  auto ev=[](TGraph*g,double y)->double{ for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\n OLD FLUX (input2 XsFlux_edit), production config, ratios ours/published:\n");
  printf(" row   dm2     data    med    -1s    +1s   | new-flux med (core rows)\n");
  std::map<int,double> was={{40,0.97},{46,1.118},{47,1.180},{48,1.212},{61,1.06}};
  for(int ROW : {40,46,47,48,61}){
    TChain ch("tree"); ch.Add(TString::Format("test_oldflux_r%d/*.root",ROW)); if(ch.GetEntries()==0) continue;
    int idm2,iamp; double cd; std::vector<double>*cs=0;
    ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp);
    ch.SetBranchAddress("cls_data",&cd); ch.SetBranchAddress("cls_sm",&cs);
    std::vector<std::vector<double>> C(60); std::vector<double> CD(60,-1);
    for(int i=0;i<ch.GetEntries();i++){ ch.GetEntry(i); if(idm2==ROW){C[iamp]=*cs; CD[iamp]=cd;} }
    int NSM=0; for(auto&v:C) if(!v.empty()){NSM=v.size();break;} if(!NSM) continue;
    std::vector<double> L;
    for(int m=0;m<NSM;m++) for(int j=1;j<60;j++){ if(C[j-1].empty()||C[j].empty()) continue;
      double c0=C[j-1][m],c1=C[j][m];
      if(c0>0.05&&c1<=0.05){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
        L.push_back(x0+(x1-x0)*(0.05-c0)/(c1-c0)); break; } }
    double xd=-1;
    for(int j=1;j<60;j++){ if(CD[j-1]<0||CD[j]<0) continue;
      if(CD[j-1]>0.05&&CD[j]<=0.05){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
        xd=pow(10,x0+(x1-x0)*(0.05-CD[j-1])/(CD[j]-CD[j-1])); break; } }
    std::sort(L.begin(),L.end()); int n=L.size();
    auto q=[&](double r)->double{ int i=(int)(r*n); if(i>=n)i=n-1; return pow(10,L[i]); };
    double dm2=pow(10,-2+(ROW+0.5)*4./80);
    printf(" %2d  %6.3f   %5.3f  %5.3f  %5.3f  %5.3f  |   %5.3f   (n=%d)\n",ROW,dm2,
      xd/ev(pd,dm2), q(0.5)/ev(pm,dm2), q(0.1587)/ev(p1L,dm2), q(0.8413)/ev(p1R,dm2), was[ROW], n);
  }
}
