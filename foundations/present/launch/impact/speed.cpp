// Sample only the two contour stencils. The drive is the reviewed one-sided input.
#define TRAIN_CLOCK_RAYS
#include "review/launch_check.cpp"

int main(int argc,char** argv){
    if(argc!=4) return 1;
    int n=stoi(argv[1]),d=stoi(argv[2]);
    double u=stod(argv[3]),h=1./n;
    Flight s(2,n,d,1,0,2*d+220,true);
    auto& p=s.f;
    auto& z=s.z;
    for(int i=2;i<s.count-2;i++){
        double x=(i-s.half)*h;
        double amplitude=abs(x)>240?0.:sqrt(.32/(1+.6*cosh(.8*x/u)));
        p.x[i]=amplitude;
        z.x[i]=amplitude*cos(sqrt(.84)*h);
        z.y[i]=-amplitude*sin(sqrt(.84)*h);
    }
    cout<<setprecision(17);
    for(int t=0;t<=(d+112)*n;t++){
        int hits=0;
        array<int,2> edge{};
        bool inside=false;
        for(int i=s.half-192*n;i<=s.half+192*n;++i){
            bool now=p.x[i]*p.x[i]+p.y[i]*p.y[i]>=.1;
            if(inside!=now){
                if(hits<2)edge[hits]=i-1;
                ++hits;
            }
            inside=now;
        }
        cout<<hits;
        for(int i:edge){
            cout<<" "<<(i-s.half)*h;
            for(int j=i-1;j<=i+2;j++){
                if(hits==2)cout<<" "<<p.x[j]<<" "<<p.y[j];
                else cout<<" 0 0";
            }
        }
        cout<<"\n";
        #pragma omp simd
        for(int i=2;i<s.count-2;i++){
            double rho=p.x[i]*p.x[i]+p.y[i]*p.y[i];
            double a=1+.5*h*h*(1+rho*(3*rho-2)+10*(p.r[i]*p.r[i]+p.s[i]*p.s[i]));
            double b=1+5*h*h*rho;
            z.x[i]=(2*(1-u*u)*p.x[i]+u*u*(p.x[i-1]+p.x[i+1]))/a-z.x[i];
            z.y[i]=(2*(1-u*u)*p.y[i]+u*u*(p.y[i-1]+p.y[i+1]))/a-z.y[i];
            z.r[i]=(p.r[i-1]+p.r[i+1])/b-z.r[i];
            z.s[i]=(p.s[i-1]+p.s[i+1])/b-z.s[i];
        }
        swap(p,z);
    }
}
