// Constant u rescaling on a smooth off-shell jet. X_uuww must scale as s^2.
#define main characteristic_main
#include "evolve.cpp"
#undef main

int main(){
    Jet base{};
    base[0][0]={20.,.2,-.25,.04};
    base[1][0]={-1.,.04,-.01,.003};
    base[0][1]={.01,.005,-.003,.001};
    base[1][1]={-.02,.0003,-.0005,.0001};
    V ref=source(base);
    puts("delta_h,max_component_relative_error,finite");
    for(double H:{0.,10.,30.,50.,75.,90.,100.,125.,150.,160.,170.,175.,180.,200.}){
        Jet x{};
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)
            if(i<2)x[i][j]=exp(2*i*H)*base[i][j];
        x[0][0][1]+=H;
        V y=source(x);
        double err=0;
        bool ok=true;
        for(int k=0;k<4;k++){
            double ratio=y[k]/exp(2*H)/exp(2*H)/ref[k];
            ok=ok && isfinite(ratio);
            err=max(err,abs(ratio-1));
        }
        printf("%g,%.12g,%d\n",H,ok?err:NAN,int(ok));
    }
}
