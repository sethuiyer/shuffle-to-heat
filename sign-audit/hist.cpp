#include<bits/stdc++.h>
#include<gmp.h>
using namespace std;
int main(int argc,char**argv){
 static_assert(GMP_NUMB_BITS == 64, "Expected 64-bit GMP limbs");
 if(argc!=2 || (string(argv[1])!="22" && string(argv[1])!="23")){cerr<<"Usage: hist 22|23\n";return 2;}
 int m=atoi(argv[1]),M=1<<m,h=m/2;
 assert(m==22||m==23);
 vector<int> lo(M),len(M),id(M),v; vector<unsigned> prev(1,1);
 for(int k=1;k<=h;k++){
 v.clear();size_t tot=0;
 for(int s=1;s<M;s++)if(__builtin_popcount(s)==k){
 int i=0,hi=0;
 for(int u=s;u;u&=u-1){int b=1+__builtin_ctz(u);hi+=i*b;lo[s]+=(k-1-i++)*b;}
 len[s]=hi-lo[s]+1;id[s]=tot;tot+=len[s];v.push_back(s);}
 vector<unsigned> now(tot);len[0]=1;
 #pragma omp parallel for
 for(int a=0;a<(int)v.size();a++){
 int s=v[a];for(int u=s;u;u&=u-1){int p=s^(u&-u);int off=id[s]+lo[p]+(k-1)*(1+__builtin_ctz(u))-lo[s];
 for(int z=0;z<len[p];z++)now[off+z]+=prev[id[p]+z];}}
 prev.swap(now);}
 // For odd m construct the larger half on demand.
 if(m%2)for(int s:v){int p=M-1-s,i=0,hi=0;
 for(int u=p;u;u&=u-1){int b=1+__builtin_ctz(u);hi+=i*b;lo[p]+=(h-i++)*b;}
 len[p]=hi-lo[p]+1;}
 vector<__int128> H(m*(m*m-1)/6+1);
 #pragma omp parallel
 {
 vector<__int128> V(H.size());mp_limb_t A[1024],B[1024],C[2048];
 #pragma omp for
 for(int a=0;a<(int)v.size();a++){
 int s=v[a],p=M-1-s,t=lo[s]+lo[p]-m*(m*m-1)/6;
 for(int u=p;u;u&=u-1)t+=h*(1+__builtin_ctz(u));
 for(int i=0;i<len[s];i++)A[i]=prev[id[s]+i];
 if(m%2){
 fill(B,B+len[p],0);
 for(int u=p;u;u&=u-1){int q=p^(u&-u),off=lo[q]+h*(1+__builtin_ctz(u))-lo[p];
 for(int i=0;i<len[q];i++)B[off+i]+=prev[id[q]+i];}
 }else for(int i=0;i<len[p];i++)B[i]=prev[id[p]+i];
 if(len[s]>=len[p])mpn_mul(C,A,len[s],B,len[p]);else mpn_mul(C,B,len[p],A,len[s]);
 for(int i=0;i<len[s]+len[p]-1;i++)V[t+i]+=C[i];}
 #pragma omp critical
 for(int i=0;i<H.size();i++)H[i]+=V[i];}
 for(auto c:H){string str;do{str+=char(48+c%10);c/=10;}while(c);reverse(str.begin(),str.end());cout<<str<<" ";}
}
