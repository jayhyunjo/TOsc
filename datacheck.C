void datacheck(){
  TFile a("contour_3p1_prod.root"), b("contour_3p1_flipgrid.root"), c("contour_3p1_final2.root");
  TGraph*ga=(TGraph*)a.Get("g_data_thiswork");TGraph*gb=(TGraph*)b.Get("g_data_thiswork");TGraph*gc=(TGraph*)c.Get("g_data_thiswork");
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pd=(TGraph*)fr.Get("gh_meas");
  auto ev=[](TGraph*g,double y)->double{ if(!g)return -1; for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\nDATA CURVE (the veto), ratios ours/published:\n   dm2    prod   flip   final2\n");
  double s1=0,s2=0,s3=0; int n=0;
  for(double d : {0.15,0.25,0.335,0.5,0.668,1.059,1.5,2.113,2.371,2.661,2.985,3.35,3.758,4.217,6.683,11.885,21.135,42.17}){
    double ra=ev(ga,d)/ev(pd,d), rb=ev(gb,d)/ev(pd,d), rc=ev(gc,d)/ev(pd,d);
    printf("%7.3f  %5.3f  %5.3f  %5.3f\n",d,ra,rb,rc);
    if(ra>0&&rb>0&&rc>0){ s1+=fabs(log(ra)); s2+=fabs(log(rb)); s3+=fabs(log(rc)); n++; }
  }
  printf("mean |log ratio|: prod %.4f  flip %.4f  final2 %.4f  (lower is better)\n",s1/n,s2/n,s3/n);
}
