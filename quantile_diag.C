// quantile_diag: per dm2 row, how many SM-toy contours actually enter the
// quantile sample, and how the quantiles move if dropped toys are counted as
// weak (no exclusion at that row) instead of silently removed.
#include <vector>
#include <algorithm>
static TGraph* get_contour_95(TH2D *h2, int uid){
  TCanvas *canv = new TCanvas(TString::Format("cq%d",uid),"",800,600);
  TH2D *hc=(TH2D*)h2->Clone(TString::Format("hq%d",uid));
  double lv[1]={0.95}; hc->SetContour(1,lv); hc->Draw("cont z list"); canv->Update();
  TGraph *out=new TGraph(); out->SetName(TString::Format("gq%d",uid));
  TObjArray *conts=(TObjArray*)gROOT->GetListOfSpecials()->FindObject("contours");
  if( conts && conts->GetSize()>=1 ){
    TList *lvl=(TList*)conts->At(0);
    if( lvl && lvl->GetSize()>0 ){
      TGraph *g=(TGraph*)lvl->First();
      for(int i=0;i<g->GetN();i++){ double x,y; g->GetPoint(i,x,y);
        out->SetPoint(out->GetN(), pow(10.,y), pow(10.,x)); } // transposed: (dm2, x)
    }
  }
  delete canv;
  return out;
}
void quantile_diag(TString indir="output_3p1_final2", int NUM_dm2=80, int NUM_amp=60){
  gROOT->SetBatch(1);
  const double DM2_LO=-2, DM2_HI=2, AMP_LO=-4, AMP_HI=0;
  TChain ch("tree"); ch.Add(indir+"/*.root");
  int idm2,iamp; double cls_data; std::vector<double>*cls_sm=0;
  ch.SetBranchAddress("idm2",&idm2); ch.SetBranchAddress("iamp",&iamp);
  ch.SetBranchAddress("cls_data",&cls_data); ch.SetBranchAddress("cls_sm",&cls_sm);
  int nent=ch.GetEntries(); ch.GetEntry(0); int NSM=cls_sm->size();
  printf(" entries %d, SM toys %d\n",nent,NSM);
  std::vector<TH2D*> h2(NSM);
  for(int m=0;m<NSM;m++) h2[m]=new TH2D(TString::Format("h2q_%d",m),"",NUM_amp,AMP_LO,AMP_HI,NUM_dm2,DM2_LO,DM2_HI);
  for(int i=0;i<nent;i++){ ch.GetEntry(i);
    for(int m=0;m<NSM;m++) h2[m]->SetBinContent(iamp+1,idm2+1,1-cls_sm->at(m)); }
  std::vector<TGraph*> gT(NSM);
  int n_empty=0;
  for(int m=0;m<NSM;m++){ gT[m]=get_contour_95(h2[m],m); if(gT[m]->GetN()<2) n_empty++; }
  printf(" toys with NO contour at all: %d of %d\n",n_empty,NSM);
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pm=(TGraph*)fr.Get("gh_median_val");
  TGraph*p1L=(TGraph*)fr.Get("gh_median_m1sigma"),*p1R=(TGraph*)fr.Get("gh_median_p1sigma");
  TGraph*p2L=(TGraph*)fr.Get("gh_median_m2sigma"),*p2R=(TGraph*)fr.Get("gh_median_p2sigma");
  auto ev=[](TGraph*g,double y)->double{ for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\n row  dm2      Nin  drop |  med_A/pub med_B/pub | p1R_A/pub p1R_B/pub | p2R_A/pub p2R_B/pub\n");
  int rows[9]={30,36,40,47,52,56,61,66,72};
  for(int ir=0; ir<9; ir++){
    double dm2v=pow(10,-2+(rows[ir]+0.5)*4./80);
    std::vector<double> vc;
    for(int m=0;m<NSM;m++){ int nps=gT[m]->GetN(); if(nps<2) continue;
      double d1,t1,d2,t2; gT[m]->GetPoint(0,d1,t1); gT[m]->GetPoint(nps-1,d2,t2);
      bool in=(dm2v>=d1&&dm2v<=d2)||(dm2v>=d2&&dm2v<=d1); if(!in) continue;
      vc.push_back(gT[m]->Eval(dm2v)); }
    std::sort(vc.begin(),vc.end());
    int n=vc.size(), drop=NSM-n;
    // A = production: quantile over kept only. B = dropped count as weak (+inf).
    auto qA=[&](double qq)->double{ for(int i=0;i<n;i++) if(i+1>=n*qq) return vc[i]; return vc[n-1]; };
    auto qB=[&](double qq)->double{ int idx=-1; for(int i=0;i<NSM;i++) if(i+1>=NSM*qq){idx=i;break;}
      if(idx<0||idx>=n) return -1; return vc[idx]; };
    double pmv=ev(pm,dm2v),p1r=ev(p1R,dm2v),p2r=ev(p2R,dm2v);
    auto r=[&](double v,double p)->double{ return (v>0&&p>0)? v/p : -1; };
    printf(" %2d %7.3f  %4d  %4d |   %6.3f   %6.3f   |  %6.3f    %6.3f   |  %6.3f    %6.3f\n",
      rows[ir],dm2v,n,drop,
      r(qA(0.5),pmv),            r(qB(0.5),pmv),
      r(qA(0.5+0.6827/2),p1r),   r(qB(0.5+0.6827/2),p1r),
      r(qA(0.5+0.9545/2),p2r),   r(qB(0.5+0.9545/2),p2r));
  }
}
