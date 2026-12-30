#include <cmath>
#include <algorithm>
extern "C" double ev(int n,double B,double *G,double*x,double*g,double*o){
 int N=n*n,q=0; double h=1./(n-1),ell=.0625,E=0,A=h*h/2;
 std::fill(g,g+3*N,0.);
 for(int j=0;j<n-1;j++)for(int i=0;i<n-1;i++)for(int k:{1,-1}){
 int a=j*n+i+(k<0?n+1:0),b=a+k,c=a+k*n;double t=k/h; a=(n-1-a/n)*n+a%n;b=(n-1-b/n)*n+b%n;c=(n-1-c/n)*n+c%n;
 double X=1+t*(x[b]-x[a]),Y=-t*(x[c]-x[a]),Z=t*(x[N+b]-x[N+a]),W=1-t*(x[N+c]-x[N+a]);
 double J=X*W-Y*Z,H=X*X+Y*Y+Z*Z+W*W;
 if(J<1e-6)return 1e30;
 double L=1/(J*J),psi=.5*((1-B)*(H+L-3)+B*(J*J+H*L-3)),p=1-B+B*L,r=B*J-(1-B+B*H)*L/J;
 double xx=p*X+r*W,xy=p*Y-r*Z,yx=p*Z-r*Y,yy=p*W+r*X;
 double u=x[2*N+a]/.035,v=x[2*N+b]/.035,w=x[2*N+c]/.035,d=(u+v+w)/3,f=(1-d)*(1-d)+1e-6;
 double C=(G[a]+G[b]+G[c])/3,dy=t*(v-u),dz=t*(w-u),S=.5*C*((u*u+v*v+w*w)/(3*ell)+ell*(dy*dy+dz*dz));
 double R=A*t*f;
 g[a]-=R*(xx-xy);g[b]+=R*xx;g[c]-=R*xy;g[N+a]-=R*(yx-yy);g[N+b]+=R*yx;g[N+c]-=R*yy;
 double M=A/.035,D=-2*(1-d)*psi/3,Q=C/(3*ell),T=t*C*ell;
 g[2*N+a]+=M*(D+Q*u-T*(dy+dz));g[2*N+b]+=M*(D+Q*v+T*dy);g[2*N+c]+=M*(D+Q*w+T*dz);
 E+=A*(f*psi+S);
 for(double z:{J,.5*(Y*Y+W*W-1),f*(yx*Z+yy*W),d,A*f*psi,A*S})o[q++]=z;
 }return E;
}
