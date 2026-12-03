void vplots_fcfinal2(){
  gStyle->SetOptStat(0);
  TString B="/home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup/";
  TFile f(B+"contour_3p1_fcfinal2.root");
  TGraph *gd=(TGraph*)f.Get("g_data_thiswork"), *gm=(TGraph*)f.Get("g_sens_median_thiswork");
  TGraph *rd=(TGraph*)f.Get("ref_data"), *rm=(TGraph*)f.Get("ref_median");
  TGraph *l1=(TGraph*)f.Get("g_1s_LL"), *r1=(TGraph*)f.Get("g_1s_RR");
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph *pl=(TGraph*)fr.Get("gh_median_m1sigma"), *pr=(TGraph*)fr.Get("gh_median_p1sigma");
  auto ev=[](TGraph*g,double y)->double{ if(!g) return -1;
    for(int k=0;k<g->GetN()-1;k++){ double x0,y0,x1,y1; g->GetPoint(k,x0,y0); g->GetPoint(k+1,x1,y1);
      if((y0-y)*(y1-y)<=0&&y0!=y1) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0))); } return -1.0; };
  auto ratio=[&](TGraph*a,TGraph*b,int col)->TGraph*{ TGraph*g=new TGraph();
    for(int i=0;i<=300;i++){ double y=pow(10,-1.55+3.5*i/300.0); double xa=ev(a,y),xb=ev(b,y);
      if(xa>0&&xb>0) g->SetPoint(g->GetN(),y,xa/xb); }
    g->SetMarkerStyle(20); g->SetMarkerSize(0.45); g->SetMarkerColor(col); g->SetLineColor(col); return g; };

  // ---- panel builder
  auto mk=[&](const char*tag,const char*title,TGraph*ours,TGraph*ref,int col,
              TGraph*oL,TGraph*oR,TGraph*pL,TGraph*pR){
    TCanvas*c=new TCanvas(Form("c%s",tag),"",860,920);
    TPad*p1=new TPad("p1","",0,0.36,1,1); p1->SetLogx(); p1->SetLogy(); p1->SetBottomMargin(0.02); p1->SetLeftMargin(0.13);
    TPad*p2=new TPad("p2","",0,0,1,0.36); p2->SetLogx(); p2->SetTopMargin(0.03); p2->SetBottomMargin(0.28); p2->SetLeftMargin(0.13);
    p1->Draw(); p2->Draw(); p1->cd();
    TH2D*fr1=new TH2D(Form("f1%s",tag),Form("%s;;#Deltam^{2}_{41} (eV^{2})",title),10,2e-4,0.4,10,1e-2,1e2);
    fr1->GetXaxis()->SetLabelSize(0); fr1->Draw();
    if(pL){ pL->SetLineColor(kGray+2); pL->SetLineWidth(3); pL->SetLineStyle(2); pL->Draw("l same");
            pR->SetLineColor(kGray+2); pR->SetLineWidth(3); pR->SetLineStyle(2); pR->Draw("l same"); }
    ref->SetLineColor(kBlack); ref->SetLineWidth(3); ref->SetLineStyle(2); ref->Draw("l same");
    if(oL){ oL->SetLineColor(kGreen+2); oL->SetLineWidth(2); oL->Draw("l same");
            oR->SetLineColor(kGreen+2); oR->SetLineWidth(2); oR->Draw("l same"); }
    ours->SetLineColor(col); ours->SetLineWidth(3); ours->Draw("l same");
    TLegend*lg=new TLegend(0.15,0.14,0.66,0.33); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.030);
    lg->AddEntry(ours,"this work (confirmed inputs + toy-coherence fix)","l");
    lg->AddEntry(ref,"published (Nature)","l");
    if(oL){ lg->AddEntry(oL,"this work #pm1#sigma","l"); lg->AddEntry(pL,"published #pm1#sigma","l"); }
    lg->Draw();
    p2->cd();
    TH2D*fr2=new TH2D(Form("f2%s",tag),";#Deltam^{2}_{41} (eV^{2});ours / published",10,1e-2,1e2,10,0.6,1.45);
    fr2->GetXaxis()->SetTitleSize(0.10); fr2->GetXaxis()->SetLabelSize(0.085);
    fr2->GetYaxis()->SetTitleSize(0.085); fr2->GetYaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetTitleOffset(0.62);
    fr2->Draw();
    for(double v : {0.9,1.1}){ TLine*l=new TLine(1e-2,v,1e2,v); l->SetLineStyle(3); l->Draw(); }
    TLine*l0=new TLine(1e-2,1,1e2,1); l0->SetLineColor(kGray+1); l0->Draw();
    ratio(ours,ref,col)->Draw("p same");
    if(oL){ ratio(oL,pL,kGreen+2)->Draw("p same"); ratio(oR,pR,kRed)->Draw("p same");
      TLegend*lg2=new TLegend(0.15,0.80,0.90,0.97); lg2->SetNColumns(3); lg2->SetBorderSize(0); lg2->SetFillStyle(0); lg2->SetTextSize(0.07);
      TGraph*a=new TGraph(); a->SetMarkerStyle(20); a->SetMarkerColor(kGreen+2);
      TGraph*b=new TGraph(); b->SetMarkerStyle(20); b->SetMarkerColor(col);
      TGraph*cc=new TGraph(); cc->SetMarkerStyle(20); cc->SetMarkerColor(kRed);
      lg2->AddEntry(a,"-1#sigma edge","p"); lg2->AddEntry(b,"median","p"); lg2->AddEntry(cc,"+1#sigma edge","p"); lg2->Draw(); }
    c->SaveAs(B+Form("verdict_%s_fcfinal2.png",tag));
  };
  mk("data","Data exclusion (95% CL_{s})",gd,rd,kRed,0,0,0,0);
  mk("median","Median sensitivity (95% CL_{s})",gm,rm,kAzure+2,0,0,0,0);
  mk("bands","Sensitivity: median and #pm1#sigma band",gm,rm,kAzure+2,l1,r1,pl,pr);
}
