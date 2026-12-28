// Virtual flash from the simultaneous half-peak midpoint. Code-level diagnostic.
#define TRAIN_CLOCK_RAYS
#include "launch_check.cpp"
struct Edge { double x=0,phi=0; };
using Pair=array<Edge,2>;
Pair read_edges(const Flight& flight){
    Pair out;
    int hits=0;
    for(int i=flight.half-192*flight.n;i<flight.half+192*flight.n;i++){
        const auto& f=flight.f;
        double a=f.x[i]*f.x[i]+f.y[i]*f.y[i],b=f.x[i+1]*f.x[i+1]+f.y[i+1]*f.y[i+1];
        if((a>=.1)==(b>=.1))continue;
        if(++hits>2)throw runtime_error("ambiguous contour");
        double r=(.1-a)/(b-a);
        double angle=atan2((1-r)*f.y[i]+r*f.y[i+1],(1-r)*f.x[i]+r*f.x[i+1]);
        out[hits-1]={(i-flight.half+r)*flight.h,angle};
    }
    if(hits!=2)throw runtime_error("missing contour");
    return out;
}
Edge contact(const vector<Pair>& hist,int start,int edge,int n){
    double center=.5*(hist[start][0].x+hist[start][1].x);
    double s=edge==0?-1.:1.;
    double before=s*(hist[start][edge].x-center);
    for(int i=start+1;i<int(hist.size());i++){
        double now=s*(hist[i][edge].x-center)-(i-start)*1./n;
        if(now<=0){
            double r=before/(before-now);
            // Return the delay and unwrapped phase at the first contact.
            return {(i-1-start+r)/n,hist[i-1][edge].phi+r*(hist[i][edge].phi-hist[i-1][edge].phi)};
        }
        before=now;
    }
    throw runtime_error("ray did not reach contour");
}
void train(int mode,int n,int D){
    // mode 0 is an analytically imposed travelling profile, used only to
    // calibrate the ray diagnostic. 2 and 4 start at rest and are driven.
    constexpr double v=.33105;
    const double lor=1/sqrt(1-v*v),omega=sqrt(.84);
    Flight f(mode==0?2:mode,n,D,1,0,2*D+220,true);
    vector<Pair> record;
    Track speed,rate;
    const double twopi=2*acos(-1.);
    for(int t=mode==0?(D+80)*n:0;t<=(D+112)*n;t++){
        if(t>=(D+80)*n){
            double T=(t-(D+80)*n)*f.h;
            if(mode==0){
                for(int i=f.half-192*n;i<=f.half+192*n;++i){
                    double x=(i-f.half)*f.h;
                    double amp=sqrt(.32/(1+.6*cosh(.8*lor*(x-v*T))));
                    double ph=omega*lor*(T-v*x);
                    f.f.x[i]=amp*cos(ph);f.f.y[i]=amp*sin(ph);
                }
            }
            Pair edge=read_edges(f);
            for(int j:{0,1}){
                if(record.empty()&&j==0)continue;
                double last=record.empty()?edge[0].phi:record.back()[j].phi;
                edge[j].phi=last+remainder(edge[j].phi-last,twopi);
            }
            speed.put(T,.5*(edge[0].x+edge[1].x));
            rate.put(T,.5*(edge[0].phi+edge[1].phi));
            record.push_back(edge);
        }
        if(mode==2){f.forward();swap(f.f,f.z);}
        if(mode==4){f.step4(false);f.step4(false);}
    }
    cout<<setprecision(15)<<"T "<<mode<<" "<<n<<" "<<D<<" "<<speed.slope()<<" "<<rate.slope()<<"\n";
    for(int i=4*n;i<=24*n;i+=n){
        Edge b=contact(record,i,0,n),a=contact(record,i,1,n);
        double phase=a.phi-b.phi,offset=record[i][1].phi-record[i][0].phi;
        cout<<"H "<<80+i/n<<" "<<b.x<<" "<<a.x<<" "<<a.x-b.x<<" "<<offset
            <<" "<<phase<<" "<<phase/twopi<<" "<<(a.x-b.x)*rate.slope()+offset<<"\n";
    }
}
int main(int argc,char** argv){
    if(argc!=4)return 1;
    int mode=atoi(argv[1]),n=atoi(argv[2]),D=atoi(argv[3]);
    if((mode!=0&&mode!=2&&mode!=4)||D<24||D>448)return 1;
    train(mode,n,D);
}
