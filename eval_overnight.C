void eval_overnight(){
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pA=(TGraph*)fr.Get("gh_asimov");TGraph*pm=(TGraph*)fr.Get("gh_median_val");
  TGraph*p1L=(TGraph*)fr.Get("gh_median_m1sigma");TGraph*p1R=(TGraph*)fr.Get("gh_median_p1sigma");
  auto ev=[](TGraph*g,double y)->double{ if(!g)return -1; for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  auto dataCross=[&](TString dir,int ROW)->double{
    TChain ch("tree"); ch.Add(dir+"/*.root"); if(ch.GetEntries()==0) return -1;
    int idm2,iamp; double cls; ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp); ch.SetBranchAddress("cls_data",&cls);
    std::vector<double> C(60,-1);
    for(int i=0;i<ch.GetEntries();i++){ ch.GetEntry(i); if(idm2==ROW) C[iamp]=cls; }
    for(int j=1;j<60;j++){ if(C[j-1]<0||C[j]<0) continue;
      if(C[j-1]>0.05&&C[j]<=0.05){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
        return pow(10,x0+(x1-x0)*(0.05-C[j-1])/(C[j]-C[j-1])); } } return -1; };
  printf("\nA) Asimov-as-data CLs vs published gh_asimov (and vs gh_median for reference):\n");
  printf("   row   dm2     ours      /gh_asimov   /gh_median\n");
  int rows[9]={30,36,40,47,52,56,61,66,72};
  for(int ir=0;ir<9;ir++){ int R=rows[ir]; double dm2=pow(10,-2+(R+0.5)*4./80);
    double x=dataCross(TString::Format("test_asidata_r%d",R),R);
    if(x>0) printf("   %2d %7.3f  %9.4g   %6.3f      %6.3f\n",R,dm2,x,x/ev(pA,dm2),x/ev(pm,dm2)); }
  printf("\nB) High-stat SM rows (4000 toys): median and 1sigma edges vs published:\n");
  for(int R : {47,61}){
    double dm2=pow(10,-2+(R+0.5)*4./80);
    TChain ch("tree"); ch.Add(TString::Format("test_hisigma_r%d/*.root",R)); if(ch.GetEntries()==0) continue;
    int idm2,iamp; double cd; std::vector<double>*cs=0;
    ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp);
    ch.SetBranchAddress("cls_data",&cd); ch.SetBranchAddress("cls_sm",&cs);
    std::vector<std::vector<double>> C(60); std::vector<double> CD(60,-1);
    for(int i=0;i<ch.GetEntries();i++){ ch.GetEntry(i); if(idm2==R){ C[iamp]=*cs; CD[iamp]=cd; } }
    int NSM=0; for(auto&v:C) if(!v.empty()){NSM=v.size();break;}
    std::vector<double> L;
    for(int m=0;m<NSM;m++) for(int j=1;j<60;j++){ if(C[j-1].empty()||C[j].empty()) continue;
      double c0=C[j-1][m],c1=C[j][m];
      if(c0>0.05&&c1<=0.05){ double x0=-4+(j-0.5)*4./60,x1=-4+(j+0.5)*4./60;
        L.push_back(x0+(x1-x0)*(0.05-c0)/(c1-c0)); break; } }
    std::sort(L.begin(),L.end()); int n=L.size();
    double md=pow(10,L[n/2]), lo=pow(10,L[(int)(.1587*n)]), hi=pow(10,L[(int)(.8413*n)]);
    printf("   row %d dm2 %.3f (n=%d): med %.3f  -1s %.3f  +1s %.3f\n",R,dm2,n,
      md/ev(pm,dm2), lo/ev(p1L,dm2), hi/ev(p1R,dm2));
  }
  printf("\nC) Toy-free ee-disappearance vs published Dis file:\n");
  TFile fe("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_Dis_asimov_median_band_data.root");
  TGraph*em=(TGraph*)fe.Get("gh_median_val");TGraph*e1L=(TGraph*)fe.Get("gh_median_m1sigma");TGraph*e1R=(TGraph*)fe.Get("gh_median_p1sigma");
  FILE*fp=gSystem->OpenPipe("cat oe_*.txt | awk '{print $3, $17, $19, $21}' | sort -g","r");
  double d,m,w,st; printf("   dm2    med/pub  -1s/pub  +1s/pub\n");
  while(fscanf(fp,"%lf %lf %lf %lf",&d,&m,&w,&st)==4){
    double a=ev(em,d),b=ev(e1L,d),c=ev(e1R,d);
    if(a>0&&m>0) printf(" %6.2f   %6.3f   %6.3f   %6.3f\n",d,m/a,(st>0&&b>0)?st/b:-1,(w>0&&c>0)?w/c:-1); }
  gSystem->ClosePipe(fp);
  printf("\nD) Toy-free numu-disappearance vs published note file:\n");
  TFile fm("/home/jjo/Work/MicroBooNE/natureReproducer/data/note_numuDIS_3plus1_profiling_both_BNB_NuMI.root");
  TGraph*mm=(TGraph*)fm.Get("gh_median_cv_");TGraph*m1L=(TGraph*)fm.Get("gh_median_1sigma_left_");TGraph*m1R=(TGraph*)fm.Get("gh_median_1sigma_right_");
  FILE*fq=gSystem->OpenPipe("cat om_*.txt | awk '{print $3, $17, $19, $21}' | sort -g","r");
  printf("   dm2    med/pub  -1s/pub  +1s/pub\n");
  while(fscanf(fq,"%lf %lf %lf %lf",&d,&m,&w,&st)==4){
    double a=ev(mm,d),b=ev(m1L,d),c=ev(m1R,d);
    if(a>0&&m>0) printf(" %6.2f   %6.3f   %6.3f   %6.3f\n",d,m/a,(st>0&&b>0)?st/b:-1,(w>0&&c>0)?w/c:-1); }
  gSystem->ClosePipe(fq);
}
