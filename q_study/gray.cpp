#include <cmath>
#include <vector>
#include <iostream>
#include <chrono>
#include <bit>
#include <iomanip>
using namespace std;
int main(){
 int m;while(cin>>m){
 vector<double> h(m),q(m*m);
 for(auto &x:h)cin>>x;
 for(auto &x:q)cin>>x;
 auto start=chrono::steady_clock::now();
 double ans=0;
 int reps=max(1,100000/(1<<m));
 for(int j=0;j<reps;j++){
    auto field=h;
    for(int i=0;i<m;i++)field[i]-=q[i*m+i];
    double v=0,peak=0,total=1;
    for(unsigned a=1;a<(1u<<m);a++){
        int i=countr_zero(a);
        double sign=(a&(2u<<i))?-1.:1.;
        v+=sign*field[i];
        for(int k=0;k<m;k++)if(k!=i)field[k]-=2*sign*q[i*m+k];
        if(v>peak){total*=exp(peak-v);peak=v;}
        total+=exp(v-peak);
    }
    ans+=peak+log(total);
 }
 cout<<setprecision(17)<<ans/reps<<" "<<chrono::duration<double,micro>(chrono::steady_clock::now()-start).count()/reps<<endl;
 }}
