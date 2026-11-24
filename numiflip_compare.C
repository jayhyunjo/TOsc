// NuMI-only rows vs the published NuMI-only 95% CLs exclusion (this analysis).
void numiflip_compare(){
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/NuMI_only_app_data.root");
  TGraph *pub=(TGraph*)fr.Get("NuMIonly_data");
  auto ev=[](TGraph*g,double y)->double{ for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\nNuMI-only DATA, production-era toy recipe (flip+rethrow), ours vs published:\n row   dm2      ours        pub       ratio\n");
  int rows[9]={30,36,40,47,52,56,61,66,72};
  for(int ir=0;ir<9;ir++){ int ROW=rows[ir];
    TChain ch("tree"); ch.Add(TString::Format("test_numiflip_r%d/*.root",ROW));
    if(ch.GetEntries()==0) continue;
    int idm2,iamp; double cls;
    ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp); ch.SetBranchAddress("cls_data",&cls);
    std::vector<double> C(60,-1);
    for(int i=0;i<ch.GetEntries();i++){ ch.GetEntry(i); if(idm2==ROW) C[iamp]=cls; }
    double dm2=pow(10,-2+(ROW+0.5)*4./80), xd=-1;
    for(int j=1;j<60;j++){ if(C[j-1]<0||C[j]<0) continue;
      if(C[j-1]>0.05&&C[j]<=0.05){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
        xd=pow(10,x0+(x1-x0)*(0.05-C[j-1])/(C[j]-C[j-1])); break; } }
    double p=ev(pub,dm2);
    printf("  %2d %7.3f  %9.4g  %9.4g   %6.3f\n",ROW,dm2,xd,p,(xd>0&&p>0)?xd/p:-1);
  }
}
