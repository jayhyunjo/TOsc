// flipgrid vs published, full-curve ratios at a dense dm2 ladder.
void fcfinal2_compare(){
  TFile f("contour_3p1_fcfinal2.root");
  TGraph*gd=(TGraph*)f.Get("g_data_thiswork");TGraph*gm=(TGraph*)f.Get("g_sens_median_thiswork");
  TGraph*l1=(TGraph*)f.Get("g_1s_LL");TGraph*r1=(TGraph*)f.Get("g_1s_RR");
  TGraph*l2=(TGraph*)f.Get("g_2s_LL");TGraph*r2=(TGraph*)f.Get("g_2s_RR");
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pd=(TGraph*)fr.Get("gh_meas");TGraph*pm=(TGraph*)fr.Get("gh_median_val");
  TGraph*p1L=(TGraph*)fr.Get("gh_median_m1sigma");TGraph*p1R=(TGraph*)fr.Get("gh_median_p1sigma");
  TGraph*p2L=(TGraph*)fr.Get("gh_median_m2sigma");TGraph*p2R=(TGraph*)fr.Get("gh_median_p2sigma");
  auto ev=[](TGraph*g,double y)->double{ if(!g)return -1; for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\nPRODGRID (production recipe + lattice bounds) vs published, ratios:\n  dm2     data   med    -1s    +1s    -2s    +2s\n");
  double ds[13]={0.15,0.25,0.335,0.5,0.668,1.059,1.5,2.371,4.217,6.683,11.885,21.135,42.17};
  for(double d:ds) printf("%7.3f  %5.2f  %5.2f  %5.2f  %5.2f  %5.2f  %5.2f\n",d,
    ev(gd,d)/ev(pd,d),ev(gm,d)/ev(pm,d),ev(l1,d)/ev(p1L,d),ev(r1,d)/ev(p1R,d),ev(l2,d)/ev(p2L,d),ev(r2,d)/ev(p2R,d));
}
