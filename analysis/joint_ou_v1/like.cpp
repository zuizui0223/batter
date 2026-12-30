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
extern "C" double score(int n,double *L,double *Y,double *p,double eta){
 double a=exp(p[0]),b=exp(p[1]),c=p[4]*sqrt(a*b),d=p[5]*sqrt(a*b);
 double q=exp(p[2]),r=exp(p[3]),w=tanh(p[6])*q*r;
 double h=(w+c*r*r/(2*b)+d*q*q/(2*a))/((a+b)*(1-c*d/(a*b)));
 M S={(q*q+2*c*h)/(2*a),h,(r*r+2*d*h)/(2*b)};
 M C[2048]; V y[2048];double dev=0;
 for(int i=0;i<n;i++){C[i]={S.x*(1+eta),S.y,S.z*(1+eta)};y[i]={Y[2*i],Y[2*i+1]};}
 for(int k=n;k<2*n;k++){
 bool root=k==2*n-1; int i=root?k-1:int(L[0]),j=root?0:int(L[1]);
 M A=C[i],B=C[j],P={0,0,0};
 if(!root){
 double t=L[2],m=(a+b)/2,u=(b-a)/2,v=u*u+c*d,f,g;
 if(fabs(v)*t*t<1e-10){f=exp(-m*t);g=t*f;}
 else if(v>0){double s=sqrt(v),l=exp((s-m)*t),r0=exp((-s-m)*t);f=(l+r0)/2;g=(l-r0)/(2*s);}
 else{double s=sqrt(-v);f=exp(-m*t)*cos(t*s);g=exp(-m*t)*sin(t*s)/s;}
 P=S.trans(f+u*g,c*g,d*g,f-u*g);A=A-P;B=B-P;L+=4;}
 M D=root?A:A+B;double det=D.x*D.z-D.y*D.y;if(!(det>0&&D.x>0))return 1e12;
 M R={D.z/det,-D.y/det,D.x/det};
 V e=root?y[i]:y[i]-y[j],z=R*e;dev+=log(det)+e.x*z.x+e.y*z.y;
 if(!root){C[k]=C[i]-R.trans(A.x,A.y,A.y,A.z);y[k]=y[i]-A*z;}
 }
 return dev;
}
