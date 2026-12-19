// Monotone cubic Hermite inverter for h'=G'(0)-G'(u).
// Rows of Q are covariates including normalization. Input moments are the
// only distribution summaries received here. Maximum rank is explicitly limited.
#include <cmath>
#include <algorithm>
#include <vector>
using std::abs;
constexpr int D=12;
extern "C" int solve(int n,int d,int k,const double *x,const double *y,
 const double *s,const double *Q,const double *mom,double *theta,
 double *r,double *w,int maxit,double tol) {
 if(d>D)return -2;
 std::vector<double> area(k,0.),prob(n),deriv(n);
 for(int j=1;j<k;j++){
    double h=x[j]-x[j-1];
    if(y[j]<=y[j-1])return -3;
    area[j]=area[j-1]+h*((y[j-1]+y[j])*.5+h*(s[j-1]-s[j])/12.);
 }
 auto calc=[&](const double *t,double *out,double *weight,double *g){
    double obj=0.;
    for(int a=0;a<d;a++){g[a]=-mom[a];obj-=t[a]*mom[a];}
    int j=0;
    for(int i=0;i<n;i++){
        const double *q=Q+i*d;
        double v=0.;for(int a=0;a<d;a++)v+=q[a]*t[a];
        if(v<=0.){out[i]=weight[i]=0.;continue;}
        if(v>=y[k-1]){out[i]=1.;weight[i]=0.;obj+=v-area[k-1];}
        else{
            if(v<y[j]||v>y[j+1]){
                if(j+2<k && v>=y[j+1]&&v<=y[j+2])j++;
                else if(j>0 && v>=y[j-1]&&v<=y[j])j--;
                else j=int(std::upper_bound(y,y+k,v)-y)-1;
            }
            double h=x[j+1]-x[j],dy=y[j+1]-y[j],u=v-y[j];
            double b=h*s[j],c=3*dy-2*b-h*s[j+1],a=b+h*s[j+1]-2*dy;
            double z=u/dy,lo=0.,hi=1.;
            for(int l=0;l<30;l++){
                double e=z*(b+z*(c+z*a))-u;
                if(abs(e)<1e-15)break;
                if(e>0)hi=z;else lo=z;
                double p=z-e/(b+z*(2*c+3*a*z));z=(p>lo&&p<hi)?p:(lo+hi)*.5;
            }
            out[i]=x[j]+h*z;weight[i]=h/std::max(1.e-30,b+z*(2*c+3*a*z));
            obj+=v*out[i]-area[j]-h*z*(y[j]+z*(b/2+z*(c/3+z*a/4)));
        }
        for(int a=0;a<d;a++)g[a]+=q[a]*out[i];
    }
    return obj;
 };
 double g[D],ng[D],u[D],v[D],t[D],H[D][D],step[D];
 double obj=calc(theta,r,w,g);
 for(int it=0;it<maxit;it++){
    double err=0.;for(int a=0;a<d;a++){err=std::max(err,abs(g[a]));for(int b=0;b<=a;b++)H[a][b]=0.;}
    if(err<tol)return it;
    for(int i=0;i<n;i++)if(w[i]>0){
        const double *q=Q+i*d;
        for(int a=0;a<d;a++){double f=w[i]*q[a];for(int b=0;b<=a;b++)H[a][b]+=f*q[b];}
    }
    double mx=0.;for(int a=0;a<d;a++)mx=std::max(mx,H[a][a]);
    for(int a=0;a<d;a++){
        H[a][a]+=std::max(1.e-15,mx*2.e-15);
        for(int b=0;b<=a;b++){
            double z=H[a][b];for(int c=0;c<b;c++)z-=H[a][c]*H[b][c];
            H[a][b]=a==b?std::sqrt(std::max(z,1.e-20)):z/H[b][b];
        }
        double z=-g[a];for(int b=0;b<a;b++)z-=H[a][b]*u[b];u[a]=z/H[a][a];
    }
    double dot=0.;
    for(int a=d-1;a>=0;a--){
        double z=u[a];for(int b=a+1;b<d;b++)z-=H[b][a]*step[b];
        step[a]=z/H[a][a];dot+=step[a]*g[a];
    }
    double alpha=1.;
    for(int rep=0;rep<60;rep++){
        for(int a=0;a<d;a++)t[a]=theta[a]+alpha*step[a];
        double value=calc(t,prob.data(),deriv.data(),ng);
        double ne=0;for(int a=0;a<d;a++)ne=std::max(ne,abs(ng[a]));
        if(value<=obj+.05*alpha*dot+2e-16*(1+abs(obj)) || (ne<err*.7 && err<1e-7)){
            std::copy(t,t+d,theta);std::copy(ng,ng+d,g);obj=value;
            std::copy(prob.begin(),prob.end(),r);std::copy(deriv.begin(),deriv.end(),w);break;
        }
        if (rep==59)return -4;
        alpha*=.5;
    }
 }
 return -1;
}
