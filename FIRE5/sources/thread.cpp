/* thread.cpp by Alexander Smirnov
 * This file is a part of the FIRE package
 */


#include "functions.h"

string common::FIRE_folder;
string common::config_file;

//main
int main(int argc, char *argv[])


{
  
     int sector; 
        int thread_number;
	    string output;
	    string in;
	     set<point,indirect_more> points;
try {
    if ((argc==2) && !strcmp(argv[1],"-test")) {
      printf("Ok\n");
      return 0;
    }


    char current[PATH_MAX];
    if (!getcwd(current,PATH_MAX)) {
      cerr<<"Can't get current dir name"<<endl;
      return 1;
    }
    string scurrent = (string)current;

    string srun=(string)argv[0];
    srun = srun.substr(0,srun.length()-6);  // this is important, there's the length of program name here!

    if (srun[0]=='/') {  // running with full path
      common::FIRE_folder=srun;
    }  else  { //relative path, using current dir
      common::FIRE_folder=scurrent+"/"+srun;
    }


    

    in=(string)argv[0];
    if ((argc>1) && (((string)argv[1])=="-c")) {
        in=(string)argv[2];
    }

    if ((argc!=4) && (argc!=7)) {
      cerr<<"Incorrect arguments ("<<argc<<")"<<endl;
      cerr<<"Syntax is "<<endl<<"-c CONFIGNAME sector"<<endl<<"or"<<endl<<"-c CONFIGNAME sector thread_number pipe_out pipe_in"<<endl;
      throw 1;
    }
    

    s2i(argv[3],sector);
    
    
    
    
    if (argc>5) {
	s2i(argv[4],thread_number);
	int fd;
	s2i(argv[5],fd);
	common::child_stream_from_child = fdopen(fd,"w");
	s2i(argv[6],fd);
	common::child_stream_to_child = fdopen(fd,"r");

/*	
	fputs("1\n",common::child_stream_from_child);
	fflush(common::child_stream_from_child);
	
	char buf[49];
	buf[48]='\n';
	
	point p = point();
	p.safe_string(buf);

	fputs(buf,common::child_stream_from_child);
	fflush(common::child_stream_from_child);
*/	
	
	//fputs("Hello from child again!\n",common::child_stream_from_child);
	//fflush(common::child_stream_from_child);
	
	//char buf[1024];
	//char *res = fgets(buf, 1024, common::child_stream_to_child);
	//cout<<buf;
	
	
	

    } else
      thread_number = 0;
    
   
 if (parse_config((in+".config").c_str(),points,output,sector)!=0) return -1;


    
} catch(int a)
  {
    cout << "Caught exception number:  " << a << endl;
    cout << argc <<endl;
    cout << argv[0] <<endl;
    cout << argv[1] <<endl;
    cout << argv[2] <<endl;
    cout << argv[3] <<endl;
    cout << argv[4] <<endl;
    throw 1;
  }    
    
    //parsing input
    // points is for the list of points to be reduced.............................. just skip it?
    // output is the returned output path
   

   
    if (sector>0) // forward    
	Laporta(thread_number,sector);
    else if (sector<0)
	perform_substitution(thread_number,-sector);
    else {// should not be
	cout<<"0 sector requested for FLAME"<<endl;
	throw 1;
    }
  if (argc>5) {
    	fclose(common::child_stream_from_child);
	fclose(common::child_stream_to_child);
  }
    
  
  
    equation::f_stop=true;

    for (int i=0;i!=common::f_number;++i) sem_post(equation::f_submit_sem[i%common::f_queues]);
    for (int i=0;i!=common::f_number;++i) pthread_join( equation::f_threads[i], NULL);
    
    // clean up semaphores
    char sname[20];
    char rname[20];
                

    int pid = (int) getpid();
	    

    for (int i=0;i!=common::f_queues;++i) {
	sprintf(sname,"FIRE_fs%d:%d",i,pid);
	sem_unlink(sname);      
    }
    for (int i=0;i!=common::threads_number;++i) {
	sprintf(rname,"FIRE_fr%d:%d",i,pid);
	sem_unlink(rname);      
    }


    return 0;

}

