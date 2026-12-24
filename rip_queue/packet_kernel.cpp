// Lossless return on complete excited packets, in the archived flux basis.
// Callers supply channel-contiguous spin columns. No angular projection here.
#include <cmath>
#include <complex>
#include <vector>

using C = std::complex<double>;

extern "C" int return_columns(int rows, int nj, int nc, int width, int ns,
  const int* offsets, const int* keep, const int* spec, const double* rates,
  const C* b, const C* launches, const double* loads, const C* phase,
  const double* parity, C* result) {
  std::vector<C> diag(width), axis(width);
  for (int i=0; i<rows; ++i) {
    const int *law = spec + 6*i;
    const int k=law[0], group=law[1], arc=law[2], sign=law[3], mode=law[4], spin=law[5];
    if (rates[i] == 0) continue;
    const C* d = phase + (k*2+arc)*nc;
    for (int s=0; s<2; ++s) {
      if ((spin==1 && s==1) || (spin==2 && s==0)) continue;
      const C* o = launches + (k*2+s)*nc;
      const double* g = loads + ((group*ns+k)*2+s)*nc;
      const C* source = b + s*nc;
      C* out = result + (i*2+s)*width;
      for (int j=0; j<nj; ++j) {
        const int start=offsets[j], end=offsets[j+1];
        C h(0.), y(0.);
        int lo=width, hi=0;
        for (int m=start; m<end; ++m) {
          const int idx = keep[m];
          if (idx<0 && mode==0) continue;
          const double load = rates[i]*g[m];
          const double a = load/(2.+load);
          const double c = sign ? -d[m].imag() : d[m].real();
          const double t = sign ? d[m].real() : d[m].imag();
          const double re=a*c, f=load>0 ? 1./(re*re+t*t) : 0.;
          const C inv(re*f,t*f);
          const C u = (mode==2 ? parity[m] : 1.)*o[m];
          const C z = std::sqrt(a)*inv;
          if (mode && load>0) {
            h += std::norm(u)*C(c,-a*t)*inv;
            y += std::conj(u)*source[m]*z;
          }
          if (idx>=0) {
            if (idx<lo) lo=idx;
            hi=idx+1;
            diag[idx] = -2.*re*inv*source[m];
            axis[idx] = u*z;
          }
        }
        C reflected = (mode && std::norm(h)>0) ? (2.*y)/h : C(0.);
        for (int m=lo;m<hi;++m) out[m]=diag[m]+axis[m]*reflected;
      }
    }
  }
  return 0;
}
