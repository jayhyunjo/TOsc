#include<iostream>
#include<sstream>
#include<cmath>
#include<cstring>
#include<algorithm>
#include "stdlib.h"
using namespace std;
#include<vector>
#include<map>
#include "WCPLEEANA/TOsc.h"
#include "WCPLEEANA/Configure_Osc.h"
#include "TROOT.h"
#include "TDecompChol.h"
// asimov_altplane: toy-free test of the ALTERNATE construction suggested by
// the commented array_t24 mapping in ea_frequentis_CLs.cc: scan the plane in
// y = sin^2(2theta_14), fit t24 to DATA at each point, cross the CLs thresholds
// in y, then map the result to x = y * t24_fit at the crossing.
// scanner. Gaussian-CLs theory: 1-sigma band width = (1/n)*log10(7.438/1.994)
// band edges. Options let the t24 profiling range and branch be restricted, so
static inline double qf(const double *v,const double *M,int n){
  double s=0; for(int i=0;i<n;i++){ double vi=v[i]; if(vi==0) continue;
    const double*r=M+(Long64_t)i*n; double a=0; for(int j=0;j<n;j++) a+=r[j]*v[j]; s+=vi*a; } return s; }
static inline double qfd(const double*a,const double*b,const double*M,int n,double*buf){
  for(int j=0;j<n;j++) buf[j]=a[j]-b[j]; return qf(buf,M,n); }
static TMatrixD pinv(const TMatrixD&P,const TMatrixD&S){
  int n=P.GetNcols(); TMatrixDSym C(n);
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) C(i,j)=0.5*(S(i,j)+S(j,i));
  for(int i=0;i<n;i++){ double st=P(0,i); if(st==0) st=1e-6; C(i,i)+=st; }
  TDecompChol ch(C); ch.Decompose(); ch.Invert(C); return TMatrixD(C); }
int main(int argc,char**argv){
  gROOT->SetBatch(1);
  double DM2=1.0; int n_t24=50; double TMAX=1.0; int BRANCH=0; int SUB=0; int SEL=0; int DUMP=0;
  double T14MAX=1.0, T14MIN=0.0;
  for(int i=1;i<argc;i++){ TString a=argv[i];
    if(a=="-dm2") DM2=atof(argv[++i]); else if(a=="-k") n_t24=atoi(argv[++i]);
    else if(a=="-tmax") TMAX=atof(argv[++i]); else if(a=="-branch") BRANCH=atoi(argv[++i]);
    else if(a=="-sub") SUB=atoi(argv[++i]); else if(a=="-sel") SEL=atoi(argv[++i]);
    else if(a=="-t14max") T14MAX=atof(argv[++i]); else if(a=="-t14min") T14MIN=atof(argv[++i]);
    else if(a=="-dump") DUMP=atoi(argv[++i]); }

  TOsc *osc_test = new TOsc();

  ///////

  osc_test->tosc_scaleF_POT_BNB  = 1;
  osc_test->tosc_scaleF_POT_NuMI = 1;
     
  ///////

  osc_test->flag_apply_oscillation_BNB  = Configure_Osc::flag_apply_oscillation_BNB;
  osc_test->flag_apply_oscillation_NuMI = Configure_Osc::flag_apply_oscillation_NuMI;

  osc_test->flag_goodness_of_fit_CNP    = Configure_Osc::flag_goodness_of_fit_CNP;

  ///////

  osc_test->flag_syst_dirt   = Configure_Osc::flag_syst_dirt;
  osc_test->flag_syst_mcstat = Configure_Osc::flag_syst_mcstat;
  osc_test->flag_syst_flux   = Configure_Osc::flag_syst_flux;
  osc_test->flag_syst_geant  = Configure_Osc::flag_syst_geant;
  osc_test->flag_syst_Xs     = Configure_Osc::flag_syst_Xs;
  osc_test->flag_syst_det    = Configure_Osc::flag_syst_det;
  
  ///////

  osc_test->flag_NuMI_nueCC_from_intnue         = Configure_Osc::flag_NuMI_nueCC_from_intnue;
  osc_test->flag_NuMI_nueCC_from_overlaynumu    = Configure_Osc::flag_NuMI_nueCC_from_overlaynumu;
  osc_test->flag_NuMI_nueCC_from_appnue         = Configure_Osc::flag_NuMI_nueCC_from_appnue;
  osc_test->flag_NuMI_nueCC_from_appnumu        = Configure_Osc::flag_NuMI_nueCC_from_appnumu;
  osc_test->flag_NuMI_nueCC_from_overlaynueNC   = Configure_Osc::flag_NuMI_nueCC_from_overlaynueNC;
  osc_test->flag_NuMI_nueCC_from_overlaynumuNC  = Configure_Osc::flag_NuMI_nueCC_from_overlaynumuNC;
  
  osc_test->flag_NuMI_numuCC_from_overlaynumu   = Configure_Osc::flag_NuMI_numuCC_from_overlaynumu;
  osc_test->flag_NuMI_numuCC_from_overlaynue    = Configure_Osc::flag_NuMI_numuCC_from_overlaynue;
  osc_test->flag_NuMI_numuCC_from_appnue        = Configure_Osc::flag_NuMI_numuCC_from_appnue;
  osc_test->flag_NuMI_numuCC_from_appnumu       = Configure_Osc::flag_NuMI_numuCC_from_appnumu;
  osc_test->flag_NuMI_numuCC_from_overlaynumuNC = Configure_Osc::flag_NuMI_numuCC_from_overlaynumuNC;
  osc_test->flag_NuMI_numuCC_from_overlaynueNC  = Configure_Osc::flag_NuMI_numuCC_from_overlaynueNC;  
  
  osc_test->flag_NuMI_CCpi0_from_overlaynumu    = Configure_Osc::flag_NuMI_CCpi0_from_overlaynumu;
  osc_test->flag_NuMI_CCpi0_from_appnue         = Configure_Osc::flag_NuMI_CCpi0_from_appnue;
  osc_test->flag_NuMI_CCpi0_from_overlaynumuNC  = Configure_Osc::flag_NuMI_CCpi0_from_overlaynumuNC;
  osc_test->flag_NuMI_CCpi0_from_overlaynueNC   = Configure_Osc::flag_NuMI_CCpi0_from_overlaynueNC;
  
  osc_test->flag_NuMI_NCpi0_from_overlaynumu    = Configure_Osc::flag_NuMI_NCpi0_from_overlaynumu;
  osc_test->flag_NuMI_NCpi0_from_appnue         = Configure_Osc::flag_NuMI_NCpi0_from_appnue;
  osc_test->flag_NuMI_NCpi0_from_overlaynumuNC  = Configure_Osc::flag_NuMI_NCpi0_from_overlaynumuNC;
  osc_test->flag_NuMI_NCpi0_from_overlaynueNC   = Configure_Osc::flag_NuMI_NCpi0_from_overlaynueNC;


  ///////
  
  osc_test->flag_BNB_nueCC_from_intnue         = Configure_Osc::flag_BNB_nueCC_from_intnue;
  osc_test->flag_BNB_nueCC_from_overlaynumu    = Configure_Osc::flag_BNB_nueCC_from_overlaynumu;
  osc_test->flag_BNB_nueCC_from_appnue         = Configure_Osc::flag_BNB_nueCC_from_appnue;
  osc_test->flag_BNB_nueCC_from_appnumu        = Configure_Osc::flag_BNB_nueCC_from_appnumu;
  osc_test->flag_BNB_nueCC_from_overlaynueNC   = Configure_Osc::flag_BNB_nueCC_from_overlaynueNC;
  osc_test->flag_BNB_nueCC_from_overlaynumuNC  = Configure_Osc::flag_BNB_nueCC_from_overlaynumuNC;
  
  osc_test->flag_BNB_numuCC_from_overlaynumu   = Configure_Osc::flag_BNB_numuCC_from_overlaynumu;
  osc_test->flag_BNB_numuCC_from_overlaynue    = Configure_Osc::flag_BNB_numuCC_from_overlaynue;
  osc_test->flag_BNB_numuCC_from_appnue        = Configure_Osc::flag_BNB_numuCC_from_appnue;
  osc_test->flag_BNB_numuCC_from_appnumu       = Configure_Osc::flag_BNB_numuCC_from_appnumu;
  osc_test->flag_BNB_numuCC_from_overlaynumuNC = Configure_Osc::flag_BNB_numuCC_from_overlaynumuNC;
  osc_test->flag_BNB_numuCC_from_overlaynueNC  = Configure_Osc::flag_BNB_numuCC_from_overlaynueNC;  
  
  osc_test->flag_BNB_CCpi0_from_overlaynumu    = Configure_Osc::flag_BNB_CCpi0_from_overlaynumu;
  osc_test->flag_BNB_CCpi0_from_appnue         = Configure_Osc::flag_BNB_CCpi0_from_appnue;
  osc_test->flag_BNB_CCpi0_from_overlaynumuNC  = Configure_Osc::flag_BNB_CCpi0_from_overlaynumuNC;
  osc_test->flag_BNB_CCpi0_from_overlaynueNC   = Configure_Osc::flag_BNB_CCpi0_from_overlaynueNC;
  
  osc_test->flag_BNB_NCpi0_from_overlaynumu    = Configure_Osc::flag_BNB_NCpi0_from_overlaynumu;
  osc_test->flag_BNB_NCpi0_from_appnue         = Configure_Osc::flag_BNB_NCpi0_from_appnue;
  osc_test->flag_BNB_NCpi0_from_overlaynumuNC  = Configure_Osc::flag_BNB_NCpi0_from_overlaynumuNC;
  osc_test->flag_BNB_NCpi0_from_overlaynueNC   = Configure_Osc::flag_BNB_NCpi0_from_overlaynueNC;
  
  /////// set only one time

  osc_test->Set_default_cv_cov(Configure_Osc::default_cv_file,Configure_Osc::default_dirtadd_file,
                               Configure_Osc::default_mcstat_file,Configure_Osc::default_fluxXs_dir,
                               Configure_Osc::default_detector_dir);
  osc_test->Set_oscillation_base(Configure_Osc::default_eventlist_dir);
  osc_test->flag_osc_appearance_only=false; osc_test->flag_toy_clip0=true;
  osc_test->Set_oscillation_pars(0,0,0,0); osc_test->Apply_oscillation(); osc_test->Set_apply_POT();
  int LO=0, HI=osc_test->matrix_tosc_eff_newworld_pred.GetNcols()-1;
  if(SUB==1){ LO=0;      HI=26*7-1; }
  if(SUB==2){ LO=26*7;   HI=26*14-1; }
  osc_test->Set_meas2fitdata();
  TMatrixD DAT=osc_test->matrix_tosc_fitdata_newworld.GetSub(0,0,LO,HI);
  const double*pd=DAT.GetMatrixArray();
  TMatrixD P3=osc_test->matrix_tosc_eff_newworld_pred.GetSub(0,0,LO,HI);
  int NB=P3.GetNcols(); vector<double> buf(NB);
  const double*p3=P3.GetMatrixArray();

  // D(x) on a 0.1-dex ladder; D is a clean power law in x so log-log
  // interpolation between neighbouring rungs locates a crossing accurately.
  const int NX=33; vector<double> lx(NX), lD(NX), lt24(NX);
  for(int k=0;k<NX;k++){
    double y=pow(10,-3.2+0.1*k);// y = sin^2(2theta_14)
    double best=1e99, selbest=1e99, bt24=-1; int bbr=-1;
    double root=sqrt(1-((y<1)?y:1));
    for(int t=0;t<n_t24;t++){
      double t24=pow(10,-4.0+(log10(TMAX)+4.0)*double(t)/(n_t24-1));
      if(t24>TMAX) t24=TMAX;
      for(int br=0;br<2;br++){
        if(br==1&&root==0) continue;
        if(BRANCH==1&&br==1) continue;
        if(BRANCH==2&&br==0) continue;
        double t14=(br==0)?(1-root)/2:(1+root)/2;
        if(t14>T14MAX||t14<T14MIN) continue;
        osc_test->Set_oscillation_pars(DM2,t14,t24,0); osc_test->Apply_oscillation(); osc_test->Set_apply_POT();
        TMatrixD P4=osc_test->matrix_tosc_eff_newworld_pred.GetSub(0,0,LO,HI);
        TMatrixD S4=osc_test->matrix_tosc_eff_newworld_abs_syst_total.GetSub(LO,HI,LO,HI);
        TMatrixD C4=pinv(P4,S4);
        const double*p4=P4.GetMatrixArray(); const double*ci=C4.GetMatrixArray();
        double D=qfd(p3,p4,ci,NB,&buf[0]);
        if(SEL==0){ if(D<best){ best=D; bt24=t24; bbr=br; } }
        else { double cd=qfd(pd,p4,ci,NB,&buf[0]);
               if(cd<selbest){ selbest=cd; best=D; bt24=t24; bbr=br; } }
      }
    }
    lx[k]=log10(y); lD[k]=log10(best); lt24[k]=bt24;
    if(DUMP) printf("LADDER y= %12.5e  D= %10.4f  t24= %10.5g  branch= %d\n",y,best,bt24,bbr);
  }
  auto cross=[&](double target)->double{ double lt=log10(target);
    for(int k=0;k+1<NX;k++){ if((lD[k]-lt)*(lD[k+1]-lt)<=0&&lD[k]!=lD[k+1]){
        double f=(lt-lD[k])/(lD[k+1]-lD[k]);
        double ly=lx[k]+(lx[k+1]-lx[k])*f;
        double t24c=(f<0.5)?lt24[k]:lt24[k+1];// t24_fit at the nearer rung
        return pow(10,ly)*t24c; } }
    return -1.0; };
  double med=cross(3.841), lo=cross(7.438), hi=cross(1.994);
  double lo2=cross(13.366), hi2=cross(1.107);
  printf("RESULT dm2= %10.5g  sel= %d sub= %d k= %3d tmax= %6.4f t14max= %7.5f branch= %d  med= %12.6e  left= %12.6e  right= %12.6e  width= %6.3f  left2= %12.6e  right2= %12.6e\n",
         DM2, SEL, SUB, n_t24, TMAX, T14MAX, BRANCH, med, lo, hi, (lo>0&&hi>0)?log10(hi/lo):-1., lo2, hi2);
  return 0;
}
