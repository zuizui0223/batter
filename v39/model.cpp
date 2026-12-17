#include <bits/stdc++.h>
using namespace std;
using Vec=vector<double>;
double sq(double x){return x*x;}
mt19937_64 gen;
double U(){return uniform_real_distribution<double>(0,1)(gen);}
double Z(){return normal_distribution<double>()(gen);}
template<class F> double draw_slice(double x,double w,F f){
    double level=f(x)+log(U()),l=x-w*U(),r=l+w;
    while(f(l)>level)l-=w;
    while(f(r)>level)r+=w;
    for(;;){
        double a=l+(r-l)*U();
        if(f(a)>=level)return a;
        if(a<x)l=a;else r=a;
    }
}
struct Obs{double u,n,o;};
struct Cell{int i,j;vector<Obs> rows;};
int main(int argc,char**argv){
    if(argc!=3)return 1;
    ifstream in(argv[1]);string mode=argv[2],line;
    vector<Cell> cells;Vec x;int F=0;
    getline(in,line);
    while(getline(in,line)){
        replace(line.begin(),line.end(),',',' ');
        int i,j,k;double v,u,n,r;
        istringstream s(line);if(!(s>>i>>j>>k>>v>>u>>n>>r))return 2;
        if(i==int(x.size()))x.push_back(v);
        F=max(F,j+1);
        if(k==int(cells.size()))cells.push_back({i,j,{}});
        assert(cells.at(k).i==i && cells[k].j==j && r>0 && n>=u && u>=0);
        cells[k].rows.push_back({u,n,log(r)});
    }
    int S=x.size(),K=cells.size();assert(S>1);
    vector<vector<int>> sp(S),forest(F);
    for(int k=0;k<K;k++){sp[cells[k].i].push_back(k);forest[cells[k].j].push_back(k);}
    bool bb=mode=="bb";
    cout<<setprecision(12)<<"chain,iter,intercept,mean_wl,log_tau,log_omega,alpha,beta,gamma";
    for(int i=0;i<S;i++)cout<<",mu"<<i;
    for(int j=0;j<F;j++)cout<<",b"<<j;
    cout<<"\n";
    for(int chain=0;chain<4;chain++){
        gen.seed(39261217+chain);
        Vec m(S),b(F),y(K),ss(S),prec(S);
        double a=Z(),d=Z(),t=log(2)+.5*Z(),o=log(.7)+.4*Z(),h=.5*Z(),q=mode=="null"?0:.5*Z(),g=0;
        for(auto&v:m)v=Z();
        for(int it=1;it<=15000;it++){
            auto precision=[&](){for(int i=0;i<S;i++)prec[i]=exp(-2*(h+q*x[i]+g*abs(m[i])/2));};
            precision();
            for(int k=0;k<K;k++){
                auto &c=cells[k];double center=m[c.i]+b[c.j],p=prec[c.i],info=p;
                for(auto z:c.rows)info+=.25*z.n;
                y[k]=draw_slice(y[k],2/sqrt(info),[&](double v){
                    double L=-.5*p*sq(v-center);
                    for(auto z:c.rows){double e=v+z.o;
                        if(bb){
                            double a1=19/(1+exp(-e)),a2=19/(1+exp(e));
                            if(a1==0 || a2==0)return -INFINITY*1.;
                            L+=lgamma(a1+z.u)-lgamma(a1)+lgamma(a2+(z.n-z.u))-lgamma(a2);
                        }else L+=z.u*e-z.n*(max(e,0.)+log1p(exp(-abs(e))));}
                    return L;
                });
            }
            double T=exp(-2*t),O=exp(-2*o);
            for(int i=0;i<S;i++){
                double center=a+d*x[i],P=T+sp[i].size()*prec[i],A=center*T;
                for(int k:sp[i])A+=prec[i]*(y[k]-b[cells[k].j]);
                if(mode!="edge")m[i]=A/P+Z()/sqrt(P);
                else m[i]=draw_slice(m[i],.7,[&](double v){
                    double l=h+q*x[i]+g*abs(v)/2,R=0;
                    for(int k:sp[i])R+=sq(y[k]-b[cells[k].j]-v);
                    return -.5*T*sq(v-center)-sp[i].size()*l-.5*R*exp(-2*l);
                });
            }
            precision();
            for(int j=0;j<F;j++){
                double P=O,A=0;
                for(int k:forest[j]){int i=cells[k].i;P+=prec[i];A+=prec[i]*(y[k]-m[i]);}
                b[j]=A/P+Z()/sqrt(P);
            }
            double P=1./9+S*T,A=0;
            for(int i=0;i<S;i++)A+=T*(m[i]-d*x[i]);
            a=A/P+Z()/sqrt(P);
            A=0;P=.25;
            for(int i=0;i<S;i++){P+=T*sq(x[i]);A+=T*x[i]*(m[i]-a);}
            d=A/P+Z()/sqrt(P);
            double R=0,B=0;
            for(int i=0;i<S;i++){
                R+=sq(m[i]-a-d*x[i]);ss[i]=0;
                for(int k:sp[i])ss[i]+=sq(y[k]-m[i]-b[cells[k].j]);
            }
            for(double v:b)B+=sq(v);
            t=draw_slice(t,.35,[&](double v){return -S*v-.5*R*exp(-2*v)-.5*sq((v-log(2))/.7);});
            o=draw_slice(o,.35,[&](double v){return -F*v-.5*B*exp(-2*v)-.5*sq((v-log(.7))/.7);});
            auto ll=[&](double H,double Q,double G){
                double L=-.5*(sq(H/.8)+sq(Q/(mode=="wide"?1.:.5))+sq(G/.5));
                for(int i=0;i<S;i++){
                    double l=H+Q*x[i]+G*abs(m[i])/2;
                    L-=sp[i].size()*l+.5*ss[i]*exp(-2*l);
                }
                return L;
            };
            h=draw_slice(h,.2,[&](double v){return ll(v,q,g);});
            if(mode!="null")q=draw_slice(q,.2,[&](double v){return ll(h,v,g);});
            if(mode=="edge")g=draw_slice(g,.2,[&](double v){return ll(h,q,v);});
            if(it>3000 && it%4==0){
                cout<<chain<<","<<it;
                for(double v:{a,d,t,o,h,q,g})cout<<","<<v;
                for(double v:m)cout<<","<<v;
                for(double v:b)cout<<","<<v;
                cout<<"\n";
            }
        }
    }
}
