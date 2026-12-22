#include "epoch_model.h"
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace std;
int main(int argc,char** argv){
 tsk_treeseq_t ts{};
 if(tsk_treeseq_load(&ts,argv[1],0)<0)return 1;
 double S=stod(argv[2]),T=stod(argv[3]),p=stod(argv[4]);
 vector<double> n={stod(argv[5]),stod(argv[6])},g={stod(argv[7]),stod(argv[8])};
 auto start=chrono::steady_clock::now();
 auto elapsed=[&](){return chrono::duration<double,micro>(chrono::steady_clock::now()-start).count();};
 epochfit::Ensemble e(ts,{T,S*.9,S,p,.5,.5,10000,10000,10000},vector<int>(ts.num_samples,0),0,1,2);
 double build=elapsed();
 e.set_sizes(n,g);
 double setup=elapsed()-build;
 auto &a=e.trees_[0];
 auto j=e.locate(a,T);
 double l=e.evaluate(T,p);
 double before=elapsed(),v=0;
 for(int i=0;i<100;i++)v+=e.evaluate(T,p+i*1e-6);
 cout<<setprecision(17)<<l<<" "<<build<<" "<<setup<<" "<<(elapsed()-before)/100<<" "<<e.bytes()<<" "<<v<<"\n";
 for(size_t s=0;s<a.scenarios;s++)cout<<a.root_log_likelihood+a.tail_prefix-e.partial(a,0,j,T)+e.score(a,s,j,T,p)<<"\n";
 tsk_treeseq_free(&ts);
}
