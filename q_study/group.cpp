#include <cmath>
#include <vector>
#include <iostream>
#include <chrono>
#include <bit>
#include <iomanip>
using namespace std;
// Inactive indices last. Recursively maintain fields only for undecided bits.
struct Model{
 int m,d,u;
 vector<double> h,q,logbin;
 double peak=0,sum=0,comp=0;
 void add(double v){
    if(v>peak){sum*=exp(peak-v);comp*=exp(peak-v);peak=v;}
    double y=exp(v-peak)-comp,t=sum+y;comp=(t-sum)-y;sum=t;
 }
 void visit(int i,double value,double* F){
    if(i==d){
        if(!u){add(value);return;}
        for(int k=0;k<=u;k++)add(value+logbin[k]+k*F[d]);
        return;
    }
    visit(i+1,value,F);
    double child[70];
    for(int j=i+1;j<=d && j<m;j++)child[j]=F[j]-2*q[i*m+j];
    visit(i+1,value+F[i],child);
 }
 void run(){
    h.resize(m);q.resize(m*m);u=m-d;
    for(auto &x:h)cin>>x;
    for(auto &x:q)cin>>x;
    for(int i=0;i<d;i++)h[i]-=q[i*m+i];
    logbin.resize(u+1);
    for(int k=1;k<=u;k++)logbin[k]=logbin[k-1]+log(double(u-k+1)/k)-(2*k-1)*q[d*m+d];
    auto start=chrono::steady_clock::now();
    int reps=max(1,100000/((1<<d)*(u+1)));
    for(int j=0;j<reps;j++){peak=0;sum=0;comp=0;visit(0,0,h.data());}
    cout<<setprecision(17)<<peak+log(sum)<<" "<<chrono::duration<double,micro>(chrono::steady_clock::now()-start).count()/reps<<endl;
 }
};
int main(){Model a;while(cin>>a.m>>a.d)a.run();}
