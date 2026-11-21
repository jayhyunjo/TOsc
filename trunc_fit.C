// trunc_fit: can a single weak-toy drop fraction f per dm2 row map OUR clean
// quantiles onto the PUBLISHED ones? Dropping the weakest (largest-x) fraction
// f leaves quantile q of the kept sample at clean rank q*(1-f). Fit f to the
// median, then PREDICT +-1 sigma and +2 sigma and compare with published.
void trunc_fit(){
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pm=(TGraph*)fr.Get("gh_median_val");
  TGraph*p1L=(TGraph*)fr.Get("gh_median_m1sigma"),*p1R=(TGraph*)fr.Get("gh_median_p1sigma");
  TGraph*p2R=(TGraph*)fr.Get("gh_median_p2sigma");TGraph*pA=(TGraph*)fr.Get("gh_asimov");
  auto ev=[](TGraph*g,double y)->double{ for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\n row   dm2     f_fit |  pred/pub(+1s) pred/pub(-1s) pred/pub(+2s) | our_med/our_asimov  pub_med/pub_asimov\n");
  struct R{int row; const char*dir;};
  std::vector<R> rows={{30,"output_3p1_final2"},{36,"output_3p1_final2"},{40,"output_3p1_final2"},
                       {47,"test_hisigma_r47"},{52,"output_3p1_final2"},{56,"output_3p1_final2"},
                       {61,"test_hisigma_r61"},{66,"output_3p1_final2"},{72,"output_3p1_final2"}};
  // our asimov-as-data crossings from eval_overnight (rows 30..72)
  std::map<int,double> asid={{30,0.01264},{36,0.003816},{40,0.002035},{47,0.001379},{52,0.001936},
                             {56,0.002107},{61,0.002181},{66,0.002197},{72,0.002232}};
  for(auto&rr:rows){ int ROW=rr.row; double dm2=pow(10,-2+(ROW+0.5)*4./80);
    TChain ch("tree"); ch.Add(TString::Format("%s/*.root",rr.dir)); if(ch.GetEntries()==0) continue;
    int idm2,iamp; std::vector<double>*cs=0;
    ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp); ch.SetBranchAddress("cls_sm",&cs);
    std::vector<std::vector<double>> C(60);
    for(int i=0;i<ch.GetEntries();i++){ ch.GetEntry(i); if(idm2==ROW) C[iamp]=*cs; }
    int NSM=0; for(auto&v:C) if(!v.empty()){NSM=v.size();break;} if(!NSM) continue;
    std::vector<double> L;
    for(int m=0;m<NSM;m++) for(int j=1;j<60;j++){ if(C[j-1].empty()||C[j].empty()) continue;
      double c0=C[j-1][m],c1=C[j][m];
      if(c0>0.05&&c1<=0.05){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
        L.push_back(x0+(x1-x0)*(0.05-c0)/(c1-c0)); break; } }
    std::sort(L.begin(),L.end()); int n=L.size(); if(n<200) continue;
    auto q=[&](double rank)->double{ int i=(int)(rank*n); if(i<0)i=0; if(i>=n)i=n-1; return pow(10,L[i]); };
    double PM=ev(pm,dm2), P1R=ev(p1R,dm2), P1L=ev(p1L,dm2), P2R=ev(p2R,dm2), PA=ev(pA,dm2);
    // fit f so q(0.5*(1-f)) = published median
    double f=0, best=1e9;
    for(double ft=0; ft<0.7; ft+=0.005){ double d=fabs(log(q(0.5*(1-ft))/PM)); if(d<best){best=d; f=ft;} }
    double k=1-f;
    printf(" %2d %7.3f   %4.2f |     %5.3f         %5.3f        %5.3f    |      %5.3f               %5.3f\n",
      ROW,dm2,f, q(0.8413*k)/P1R, q(0.1587*k)/P1L, q(0.97725*k)/P2R, q(0.5)/asid[ROW], PM/PA);
  }
  printf("\n If truncation is the mechanism: f ~ 0 at low dm2, pred/pub columns ~ 1.00 everywhere.\n");
}
