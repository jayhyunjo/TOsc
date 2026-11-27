void gen_list_grid()
{
  int from = 1001;
  int to   = 5000;
  int line = 0;
  
  TString str_exe = "./read_01_cls ";
  TString File = "";
  TString roostr = "";
  
  cout<<endl;
  cout<<endl;

  ofstream ListWrite("cmd_list.csh", ios::out|ios::trunc);
    
  //for(int idx=from; idx<=to; idx++)
  for(int idx=1; idx<=80; idx++) {
    for(int jdx=1; jdx<=60; jdx++)
      {
	line++;
     
	if( line%100==0 ) 
	  cout<<TString::Format(" ---> processing %5d", line)<<endl;

	TString filename = TString::Format("cmd_ee_%06d.csh", line);
	
	ofstream WriteFile("./"+filename,ios::out|ios::trunc);
	WriteFile<<"#!/bin/tcsh"<<endl;

	roostr = TString::Format(" -idm2 %d -it14 %d > log_dm_%02d_it_%02d", idx, jdx, idx, jdx);
      
	WriteFile<<str_exe<<roostr<<endl;
	WriteFile<<endl;
	WriteFile.close();

	ListWrite<<"hep_sub "+filename<<endl;
      }
  }

  ///////

  //TString str_cmd = TString::Format("hep_sub -n %d ", line)+"cmd_ee_%\"{ProcId+1:%06d}\".csh";
  //ListWrite<<str_cmd<<endl;

  ///////
  
  ListWrite.close();

  cout<<endl;
  cout<<endl;


}

