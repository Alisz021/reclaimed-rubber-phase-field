#include<cstdio>
#include<vector>
#include<cmath>
#include<algorithm>
#include<set>
using namespace std;
using V=vector<double>;
struct LDL{
 int n,N; vector<int> p,idx;vector<vector<int>> adj;V A,r;
 void order(int a,int b,int c,int d){
  if(b<=a||d<=c)return;
  if(b-a>=d-c){int k=(a+b)/2;order(a,k,c,d);order(k+1,b,c,d);for(int j=c;j<d;j++)p.push_back(k*n+j);}
  else{int k=(c+d)/2;order(a,b,c,k);order(a,b,k+1,d);for(int i=a;i<b;i++)p.push_back(i*n+k);}
 }
 int pos(int i,int j){return i*(2*n+5)+j-i;} // replaced by precomputed sparse offsets
 vector<int> off,diag,links,ed;
 LDL(int n):n(n),N(n*n),idx(N),adj(N),r(N){
  order(0,n,0,n);for(int i=0;i<N;i++)idx[p[i]]=i;
  vector<set<int>> g(N);
  for(int i=0;i<N;i++)for(int j:{i+1,i+n})if(j<N&&(j!=i+1||j%n)){int a=idx[i],b=idx[j];g[min(a,b)].insert(max(a,b));}
  for(int i=0;i<N;i++){adj[i].assign(g[i].begin(),g[i].end());off.push_back(A.size());A.resize(A.size()+1+g[i].size());for(int j:g[i])g[j].insert(g[i].upper_bound(j),g[i].end());}
  auto at=[&](int i,int j){if(i>j)swap(i,j);return off[i]+(i==j?0:1+int(lower_bound(adj[i].begin(),adj[i].end(),j)-adj[i].begin()));};
  for(int i=0;i<N;i++){diag.push_back(off[idx[i]]);for(int j:{i+1,i+n})if(j<N&&(j!=i+1||j%n))ed.push_back(at(idx[i],idx[j]));
  for(int j:adj[i])for(int k:adj[i])if(k>=j)links.push_back(at(j,k));}
 }
 void solve(V &x,V &w,V &mass,V &rhs,vector<char>&fixed){
  fill(A.begin(),A.end(),0);int e=0;
  for(int i=0;i<N;i++){A[diag[i]]=mass[i];r[idx[i]]=rhs[i];}
  for(int i=0;i<N;i++)for(int j:{i+1,i+n})if(j<N&&(j!=i+1||j%n)){
   double a=(w[i]+w[j])*.5;A[diag[i]]+=a;A[diag[j]]+=a;
   if(fixed[i])r[idx[j]]+=a*x[i];else if(fixed[j])r[idx[i]]+=a*x[j];else A[ed[e]]=-a;e++;}
  int t=0;
  for(int i=0;i<N;i++){
   double *v=&A[off[i]];int m=adj[i].size();
   double inv=1/v[0];r[i]=fixed[p[i]]?0:r[i]*inv;
   for(int j=0;j<m;j++){double a=v[1+j];r[adj[i][j]]-=a*r[i];a*=inv;
    if(a==0){t+=m-j;continue;}for(int k=j;k<m;k++)A[links[t++]]-=a*v[1+k];v[1+j]=a;}
  }
  for(int i=N-1;i>=0;i--){int k=off[i];for(int j:adj[i])r[i]-=A[++k]*r[j];if(!fixed[p[i]])x[p[i]]=r[i];}
 }
};
extern "C" double peak(int n,double* G,int steps,double* log,double ell){
 static thread_local LDL S(n);if(S.n!=n) S=LDL(n);int N=n*n;V u(N),d(N),z(N),w(N),m(N),l(N),f(N),grad(N),a(N);vector<char>bc(N),fix(N);
 for(int i=0;i<N;i++){bc[i]=i<n||i>=N-n;l[i]=ell*G[i];if(i/n==n/2&&i%n<=(n-1)/4)d[i]=1;}
 auto mech=[&](){for(int i=0;i<N;i++)w[i]=(1-d[i])*(1-d[i])+1e-6;S.solve(u,w,z,z,bc);};
 double P=0;
 for(int s=0;s<=steps;s++){
  V floor=d;fill(u.end()-n,u.end(),s*.37/steps);
  int it;double err;
  for(it=0;it<6000;it++){
   mech();fill(f.begin(),f.end(),0);
   for(int i=0;i<N;i++)for(int j:{i+1,i+n})if(j<N&&(j!=i+1||j%n)){double t=.5*pow(u[i]-u[j],2);f[i]+=t;f[j]+=t;}
   for(int i=0;i<N;i++)m[i]=G[i]/(ell*(n-1)*(n-1))+f[i];
   V trial=d,x;vector<char> previous;
   for(int k=0;k<25;k++){
    a=m;for(int i=0;i<N;i++)grad[i]=m[i]*trial[i]-f[i];
    for(int i=0;i<N;i++)for(int j:{i+1,i+n})if(j<N&&(j!=i+1||j%n)){
     double t=.5*(l[i]+l[j]),v=t*(trial[i]-trial[j]);grad[i]+=v;grad[j]-=v;a[i]+=t;a[j]+=t;}
    for(int i=0;i<N;i++)fix[i]=(trial[i]-floor[i]<=grad[i]/a[i]||floor[i]==1);
    if(k && previous==fix)break;previous=fix;x=floor;S.solve(x,l,m,f,fix);double dif=0;for(int i=0;i<N;i++)dif=max(dif,abs(x[i]-trial[i]));if(dif<1e-8)break;trial=x;// Retain the 25th iterate as in the reference implementation.
   }
   err=0;for(int i=0;i<N;i++){x[i]=clamp(x[i],floor[i],1.);err=max(err,abs(d[i]-x[i]));}d=x;if(err<.0005)break;
  }
  if(it==6000)return -1;
  mech();double R=0;for(int i=N-n;i<N;i++)R+=.5*(w[i]+w[i-n])*(u[i]-u[i-n]);
  log[3*s]=R;log[3*s+1]=it+1;log[3*s+2]=err;P=max(P,R);if(s>=5&&R<.08*P)break;
 }
 return P;
}
