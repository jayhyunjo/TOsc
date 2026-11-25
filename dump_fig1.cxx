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
// dump_fig1: reproduce the published Figure 1 oscillated spectra. Nature Fig 1
// uses dm2_41 = 1.2 eV^2, sin^2(2theta_mue) = 0.003, with sin^2(theta_24) = 0.018
// scanner. Gaussian-CLs theory: 1-sigma band width = (1/n)*log10(7.438/1.994)
// where D ~ x^n. Published band 0.296 dex implies n = 2.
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
  double DM2 = (argc>1)? atof(argv[1]) : 1.0;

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
  osc_test->flag_osc_appearance_only=false;
  // sin^2(2theta_mue) = 4*t14*(1-t14)*t24 = 0.003
  //   t24 = 0.018  -> 4t14(1-t14) = 1/6   -> t14 = 0.0435645 (lower) / 0.9564355
  //   t24 = 0.0045 -> 4t14(1-t14) = 2/3   -> t14 = 0.2113249 (lower) / 0.7886751
  // The text says BNB app/disapp cancel for t24=0.0045 (large nue disappearance),
  // so the lower branch is the one plotted in both cases.
  struct Hyp { const char*tag; double dm2,t14,t24; };
  Hyp H[3] = { {"3nu",0,0,0}, {"4nu_t24_0.018",1.2,0.0435645,0.018}, {"4nu_t24_0.0045",1.2,0.2113249,0.0045} };
  double spec[3][2][26];
  for(int h=0;h<3;h++){
    osc_test->Set_oscillation_pars(H[h].dm2,H[h].t14,H[h].t24,0);
    osc_test->Apply_oscillation(); osc_test->Set_apply_POT();
    const double*P=osc_test->matrix_tosc_eff_newworld_pred.GetMatrixArray();
    for(int b=0;b<26;b++){ spec[h][0][b]=P[b]; spec[h][1][b]=P[26*7+b]; }
  }
  const char*det[2]={"BNB_nueCC_FC","NuMI_nueCC_FC"};
  for(int d=0;d<2;d++){
    printf("\n=== %s : bin  3nu      4nu(t24=0.018)  ratio   4nu(t24=0.0045)  ratio\n",det[d]);
    double s0=0,s1=0,s2=0;
    for(int b=0;b<26;b++){
      double a=spec[0][d][b], x=spec[1][d][b], y=spec[2][d][b];
      s0+=a; s1+=x; s2+=y;
      printf("SPEC %s %2d  %9.4f  %9.4f  %6.4f  %9.4f  %6.4f\n",det[d],b,a,x,(a>0?x/a:0),y,(a>0?y/a:0));
    }
    printf("TOTAL %s  3nu %.3f   t24=0.018 %.3f (ratio %.4f)   t24=0.0045 %.3f (ratio %.4f)\n",
           det[d],s0,s1,s1/s0,s2,s2/s0);
  }
  return 0;
}
