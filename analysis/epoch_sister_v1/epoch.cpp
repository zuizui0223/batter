#include <cmath>
struct V{double x,y;
V operator+(V b){return {x+b.x,y+b.y};}
V operator-(V b){return {x-b.x,y-b.y};}};
struct M{double x,y,z;
M operator+(M b){return {x+b.x,y+b.y,z+b.z};}
M operator-(M b){return {x-b.x,y-b.y,z-b.z};}
V operator*(V v){return {x*v.x+y*v.y,y*v.x+z*v.y};}
M trans(double a,double b,double c,double d){
return {a*a*x+2*a*b*y+b*b*z,a*c*x+(a*d+b*c)*y+b*d*z,c*c*x+2*c*d*y+d*d*z};}
};
// single cross-drift at a time, stationary covariance under unit diffusion SD
struct OU {
 double a,b,c,d;
 M S;
 OU(double a,double b,int dir,double k,double rho):a(a),b(b),c(dir==1?k*sqrt(a*b):0),d(dir==2?k*sqrt(a*b):0){
 double h=(rho+c/(2*b)+d/(2*a))/(a+b);
 S={(1+2*c*h)/(2*a),h,(1+2*d*h)/(2*b)};
 }
 M trans(M Z,double t){
 double f=exp(-a*t),g=exp(-b*t),h=a==b?t*f:(f-g)/(b-a);
 return Z.trans(f,c*h,d*h,g);
 }
};
extern "C" double score(int n,double *L,double *Y,double a,double b,double cut,int old,int recent,double ko,double kr,double rho,double *o){
 OU U(a,b,old,ko,rho),V0(a,b,recent,kr,rho);
 M E=V0.trans(U.S-V0.S,cut),S=V0.S+E;
 M C[2048]; V x[2048],y[2048];double ld=0,A0=0,B0=0,C0=0;
 for(int i=0;i<n;i++){C[i]=S;x[i]={Y[2*i],0};y[i]={0,Y[2*i+1]};}
 for(int k=n;k<2*n;k++){
 bool root=k==2*n-1; int i=root?k-1:int(L[0]),j=root?0:int(L[1]);
 M A=C[i],B=C[j],P={0,0,0};
 if(!root){
 double t=L[2];
 P=t<cut?V0.trans(V0.S,t)+E:V0.trans(U.trans(U.S,t-cut),cut);
 A=A-P;B=B-P;L+=4;}
 M D=root?A:A+B;double det=D.x*D.z-D.y*D.y;if(!(det>0&&D.x>0))return 1e12;
 M R={D.z/det,-D.y/det,D.x/det};
 V e=root?x[i]:x[i]-x[j],f=root?y[i]:y[i]-y[j],z=R*e,w=R*f;
 ld+=log(det); A0+=e.x*z.x+e.y*z.y;B0+=f.x*w.x+f.y*w.y;C0+=e.x*w.x+e.y*w.y;
 if(!root){C[k]=C[i]-R.trans(A.x,A.y,A.y,A.z);x[k]=x[i]-A*z;y[k]=y[i]-A*w;}
 }
 double g=(1+C0/sqrt(A0*B0))/n;
 o[0]=sqrt(A0*g);o[1]=sqrt(B0*g);
 return ld+n*log(A0*B0*g*g)+2*n;
}
