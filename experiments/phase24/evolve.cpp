// Tensor Gauss collocation of X_uuww. Build after generate.py.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
using namespace std;
using V=array<double,4>;
V operator+(V a,const V& b){for(int i=0;i<4;i++) a[i]+=b[i]; return a;}
V operator*(double s,V a){for(double& t:a)t*=s;return a;}
using Jet=V[3][3];
double a=.25,b=-1./12,c=10,f=1/(8*sqrt(2.)*M_PI),d=-60;
V source(const Jet& x){
    double m[4][5];
    #include "rhs.inc"
    for(int i=0;i<4;i++){
        for(int j=i+1;j<4;j++) if(abs(m[j][i])>abs(m[i][i])) swap(m[j],m[i]);
        for(int j=i+1;j<4;j++){
            double s=m[j][i]/m[i][i];
            for(int k=i+1;k<5;k++) m[j][k]-=s*m[i][k];
        }
    }
    V t{};
    for(int i=3;i>=0;i--){
        double y=m[i][4];
        for(int j=i+1;j<4;j++) y-=m[i][j]*t[j];
        t[i]=y/m[i][i];
    }
    return t;
}
constexpr int N=3;
const double nodes[]={.5-sqrt(.15),.5,.5+sqrt(.15),1};
struct Pair{V y,z;}; // value, first derivative
using Edge=array<Pair,N>;
struct Rule{
    double h,A[N+1][N],B[N+1][N];
    Rule(double step):h(step){
        for(int i=0;i<=N;i++)for(int j=0;j<N;j++){
            double t=nodes[i],p=nodes[(j+1)%N],q=nodes[(j+2)%N];
            double fac=h*t/((nodes[j]-p)*(nodes[j]-q));
            A[i][j]=fac*(p*q-t*(p+q)/2+t*t/3);
            B[i][j]=fac*h*t*(p*q/2-t*(p+q)/6+t*t/12);
        }
    }
    Pair at(int i,Pair t,const V* second)const{
        t.y=t.y+(nodes[i]*h)*t.z;
        for(int j=0;j<N;j++){
            t.y=t.y+B[i][j]*second[j];
            t.z=t.z+A[i][j]*second[j];
        }
        return t;
    }
};
struct Corner{Pair x,u;}; // (X,Xw), (Xu,Xuw)
struct Cell{Rule w; Edge bottom;};
// Find data for u=0. Integrate r'' and differentiate the two transport laws.
Cell initial(double w,double h,Corner s,double M,double Q,double ps){
    Cell cell{Rule(h),{}};
    double L=-4*d,k=2*Q/L;
    V acc[N]{};
    for(int it=0;it<8;it++)for(int j=0;j<N;j++){
        double t=w+nodes[j]*h,Z=sqrt(k*t),E=exp(-Z);
        double m=M*(1-Z*Z*cyl_bessel_k(2,Z)/2+ps*pow(Z,4)*E);
        double m1=M*k*(Z*cyl_bessel_k(1,Z)/4+ps*Z*Z*(4-Z)*E/2);
        double m2=M*k*k*(-cyl_bessel_k(0,Z)/8+ps*(8-7*Z+Z*Z)*E/4);
        Pair x=cell.w.at(j,s.x,acc);
        double r=x.y[0],v=x.z[0],r2=2*L*m2/(r*r+2*L*m/r);
        acc[j][0]=r2;
        double P=s.u.y[0];
        for(int l=0;l<N;l++){
            double R=cell.w.at(l,s.x,acc).y[0],z=sqrt(k*(w+nodes[l]*h));
            double mass=M*(1-z*z*cyl_bessel_k(2,z)/2+ps*pow(z,4)*exp(-z));
            P-=cell.w.A[j][l]*mass/(2*R*R);
        }
        double Pu=-m/(2*r*r),Hu=(m/r-.25-P*v)/(r*r);
        cell.bottom[j]={acc[j],{-(m1-2*m*v/r)/(2*r*r),
            ((m1-m*v/r)/r-Pu*v-P*r2)/(r*r)-2*Hu*v/r}};
    }
    return cell;
}
Corner advance(Corner s,const Cell& cell){
    V q[N],p[N];
    for(int j=0;j<N;j++){q[j]=cell.bottom[j].y;p[j]=cell.bottom[j].z;}
    return {cell.w.at(N,s.x,q),cell.w.at(N,s.u,p)};
}
// Left carries Xuu and Xuuw at the u nodes. Bottom carries Xww and Xuww.
int solve(const Rule& U,Cell& cell,Edge& left,Corner s,bool scaled){
    auto& W=cell.w;
    Jet x[N][N]{};
    V F[N][N]{},q[N],p[N];
    Pair bx[N],bu[N];
    for(int j=0;j<N;j++){q[j]=cell.bottom[j].y;p[j]=cell.bottom[j].z;}
    for(int j=0;j<N;j++){bx[j]=W.at(j,s.x,q);bu[j]=W.at(j,s.u,p);}
    for(int it=1;it<=30;it++){
        for(int i=0;i<N;i++)for(int j=0;j<N;j++){
            auto t=W.at(j,left[i],F[i]);
            x[i][j][2][0]=t.y; x[i][j][2][1]=t.z;
        }
        double error=0;
        for(int j=0;j<N;j++){
            V col[N];
            for(int i=0;i<N;i++){
                q[i]=x[i][j][2][0];p[i]=x[i][j][2][1];col[i]=F[i][j];
            }
            for(int i=0;i<N;i++){
                auto& t=x[i][j];
                Pair l=U.at(i,{bx[j].y,bu[j].y},q),r=U.at(i,{bx[j].z,bu[j].z},p);
                Pair e=U.at(i,cell.bottom[j],col);
                t[0][0]=l.y;t[1][0]=l.z;t[0][1]=r.y;t[1][1]=r.z;
                t[0][2]=e.y;t[1][2]=e.z;
                V y=source(t);
                for(int k=0;k<4;k++){
                    double delta=abs(y[k]-F[i][j][k]);
                    if(!isfinite(delta)||t[0][0][0]<=0) return -1;
                    error=max(error,delta/((scaled?1.e-7/(U.h*U.h):1.e-7)+abs(y[k])));
                }
                F[i][j]=y;
            }
        }
        if(error<1.e-7){
            for(int i=0;i<N;i++)left[i]=W.at(N,left[i],F[i]);
            for(int j=0;j<N;j++){
                for(int i=0;i<N;i++)q[i]=F[i][j];
                cell.bottom[j]=U.at(N,cell.bottom[j],q);
            }
            return it;
        }
    }
    return -2;
}
int main(int argc,char** argv){
    if(argc!=11 && argc!=12)return 2;
    double M=atof(argv[1]),step=atof(argv[2]),end=atof(argv[3]),Q=M*atof(argv[4]);
    double ps=atof(argv[5]); d=atof(argv[6]);a=atof(argv[7]);b=atof(argv[8]);
    c=atof(argv[9]);f=atof(argv[10]);
    vector<Cell> grid;
    auto front=[&](double u){return Corner{{{Q-u/2},{.5}},{{-.5},{}}};};
    Corner s=front(0);
    bool refined=argc==12 && (argv[11][0]=='r' || argv[11][0]=='f');
    double initialStep=refined?.25:step;
    int grade=ceil(16/initialStep);
    double w=0;
    for(int j=1;w<end;j++){
        double next=min(end,j<=grade?4*pow(double(j)/grade,4):4+(j-grade)*initialStep);
        if(refined && w>=100)next=min(end,w+step);
        grid.push_back(initial(w,next-w,s,M,Q,ps));
        s=advance(s,grid.back());w=next;
    }
    if(argc==12 && (argv[11][0]=='q' || argv[11][0]=='f')){
        printf("%.16g,%.16g,%.16g\n",s.x.y[0],s.x.z[0],s.x.y[0]*(1+4*s.u.y[0]*s.x.z[0])/2);
        return 0;
    }
    puts("u,w,r,h,phi,chi,ru,rw,ruw,huw,affine,mMS,thetaU,thetaW,phiuw,chiuw");
    bool adaptive=argc==12;
    bool separate=adaptive && argv[11][0]=='i';
    double u=0,du=step;
    for(int n=0;n<20000;n++){
        Corner start=front(u);s=start;
        Edge left{}; Rule U(du); double slope=.5;
        w=0;double affine=0;
        bool save=adaptive || (n%int(round(2/step))==0);
        for(auto& cell:grid){
            Corner next=advance(s,cell);
            int status=solve(U,cell,left,s,separate || (adaptive && argv[11][0]=='s'));
            if(status<0){
                fprintf(stderr,"failure %d u=%.12g w=%.12g r=%.12g\n",status,u,w,s.x.y[0]);
                return 1;
            }
            affine+=cell.w.h*(exp(2*s.x.y[1])+exp(2*next.x.y[1]))/2;
            s=next;w+=cell.w.h;
            slope=max(slope,abs(s.u.y[0]));
            if((!separate || w==end || (n%20==0 && abs(s.x.z[0])<0.0001)) && save && ((!adaptive && (u==0 || u>=2*Q-65)) || w==end || abs(s.x.z[0])<0.003)){
                auto y=s.x.y;
                double r=y[0],l=exp(-2*y[1]),ru=s.u.y[0],rw=s.x.z[0];
                printf("%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g,%.14g\n",
                  u,w,r,y[1],y[2],y[3],ru,rw,s.u.z[0],s.u.z[1],affine,r*(1+4*l*ru*rw)/2,2*l*ru/r,2*l*rw/r,s.u.z[2],s.u.z[3]);
            }
        }
        u+=du;
        if(refined && u>=401)return 0;
        if(!adaptive && u>2*Q-4)return 0;
        if(adaptive){
            du=min(step,0.3*step/slope);
            if((!separate && u+du==u) || s.x.y[0]<5){
                fprintf(stderr,"stop u=%.17g du=%g slope=%g r=%g\n",u,du,slope,s.x.y[0]);
                return 3;
            }
        }
    }
    fprintf(stderr,"row limit\n");
    return 4;
}
