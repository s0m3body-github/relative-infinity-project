// Exact local rotations and one-cell streaming. Full line, no imposed reflection.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
using C = std::complex<double>;

extern "C" int advance_waves(C* field, int length, int steps, int n, double e, int support) {
    if (length<5 || length%2!=1 || steps<0 || n<1 || support<1) return 1;
    const int mid=length/2;
    const double h=0.5/n;
    const double self=e<0 ? 0. : e, cross=e<0 ? 0. : (1.-e)*h;
    const C m0(std::cos(h),-std::sin(h));
    std::vector<C> temp(2*length);
    auto mix = [=](C &a,C &b) {
        C m=m0;
        if (self!=0.) {
            const double x=h*(1.-self*(a.real()*b.real()+a.imag()*b.imag()));
            m=C(std::cos(x),-std::sin(x));
        }
        const C left=m.real()*a+C(0,m.imag())*b;
        b=m.real()*b+C(0,m.imag())*a;
        a=left;
    };
    auto phase = [=](C &a,C &b) {
        if (cross!=0.) {
            const double x=cross*std::norm(b), y=cross*std::norm(a);
            a*=C(std::cos(x),std::sin(x));
            b*=C(std::cos(y),std::sin(y));
        }
    };
    for (int tick=0;tick<steps;tick++) {
        const int radius=std::min(mid-1,support+tick);
        for (int i=mid-radius;i<=mid+radius;i++) {
            C a=field[i], b=field[length+i];
            phase(a,b);
            mix(a,b);
            temp[i+1]=a;
            temp[length+i-1]=b;
        }
        for (int i=mid-radius-1;i<=mid+radius+1;i++) {
            C a=temp[i], b=temp[length+i];
            mix(a,b);
            phase(a,b);
            field[i]=a;
            field[length+i]=b;
        }
    }
    return 0;
}
