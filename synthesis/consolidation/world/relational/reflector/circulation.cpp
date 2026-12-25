// Two point oscillators. Each evolves on its own incoming null label s.
// The propagation histories contain the radiation, with no encounter list.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using Complex = std::complex<double>;
using std::norm;
const double pi = std::acos(-1.);
const double width = 16*pi;

struct Pulse {
    double energy, length;
    double phase(double s) const { return s-(length-width)/2; }
    Complex operator()(double s) const {
        double x = phase(s);
        if (x<=0 || x>=width) return 0.;
        double envelope = std::sin(pi*x/width);
        return std::polar(std::sqrt(8*energy/(3*width))*envelope*envelope,-x);
    }
    double consumed(double s) const {
        double x = std::clamp(phase(s)/width,0.,1.);
        return energy*(x-2*std::sin(2*pi*x)/(3*pi)+std::sin(4*pi*x)/(12*pi));
    }
};

struct Body {
    Complex q{}, velocity{};
    double eta{}, ray{}, clock{}, escaped{}, radiated{}, receipt{}, moment{};
    double internal() const { return (norm(q)+norm(velocity))/2; }
    Body increment(double step, const Body& d) const {
        return {q+step*d.q, velocity+step*d.velocity, eta+step*d.eta, ray+step*d.ray,
                clock+step*d.clock, escaped+step*d.escaped, radiated+step*d.radiated,
                receipt+step*d.receipt, moment+step*d.moment};
    }
    Body slope(Complex f, double lambda) const {
        const double h = std::exp(eta);
        const Complex c = (lambda/2)*velocity;
        // d tau / ds = h. Local acceleration includes retained energy in inertia.
        return {h*velocity, -h*q-lambda*(f+h*c), -2*std::real(std::conj(c)*f)/(1+internal()),
                h*h, h, norm(f+h*c), norm(c), norm(f)/h, clock*norm(f)/h};
    }
    Body advance(double step, double lambda, Complex a, Complex b, Complex c) const {
        Body k1 = slope(a,lambda);
        Body k2 = increment(step/2,k1).slope(b,lambda);
        Body k3 = increment(step/2,k2).slope(b,lambda);
        Body k4 = increment(step,k3).slope(c,lambda);
        return increment(step/6,k1).increment(step/3,k2).increment(step/3,k3).increment(step/6,k4);
    }
};

struct Sample {
    double ray;
    Complex field;
    double radiated;
};

struct History {
    std::vector<Sample> samples;
    size_t cursor = 0;
    void append(const Body& body, double lambda) {
        if (!samples.empty() && !(body.ray>samples.back().ray))
            throw std::runtime_error("nonmonotone emission");
        samples.push_back({body.ray,(lambda/2)*body.velocity*std::exp(-body.eta),body.radiated});
    }
    Sample read(double s) {
        if (s<=samples.front().ray) return {s,0.,0.};
        while (cursor && samples[cursor].ray>s) --cursor;
        while (cursor+1<samples.size() && samples[cursor+1].ray<s) ++cursor;
        if (samples.size()<4 || cursor+2>=samples.size())
            throw std::runtime_error("unavailable retarded history");
        const auto* p = samples.data()+(cursor ? cursor-1 : 0);
        Sample value{s,0.,0.};
        for (int i=0;i<4;i++) {
            double weight = 1.;
            for (int j=0;j<4;j++) if (i!=j) weight *= (s-p[j].ray)/(p[i].ray-p[j].ray);
            value.field += weight*p[i].field;
            value.radiated += weight*p[i].radiated;
        }
        return value;
    }
};

// Read only. These windows never send data back to either oscillator.
struct Recorder {
    std::array<double,8> ends;
    int index = 0;
    double previous = 0., moment = 0.;
    void observe(const Body& before, const Body& after) {
        if (index==8 || after.clock<ends[index]) return;
        const double u = (ends[index]-before.clock)/(after.clock-before.clock);
        const double total = before.receipt+u*(after.receipt-before.receipt);
        const double sum = before.moment+u*(after.moment-before.moment);
        const double radiation = before.radiated+u*(after.radiated-before.radiated);
        const double leak = before.escaped+u*(after.escaped-before.escaped);
        std::cout << total-previous << ' ' << sum-moment << ' ' << radiation << ' ' << leak << ' ';
        previous = total;
        moment = sum;
        ++index;
    }
};

int main() {
    double length, energy, g, step;
    if (!(std::cin>>length>>energy>>g>>step) || !(length>width && energy>0 && g>=0 && step>0))
        throw std::invalid_argument("invalid physical preparation");
    const double lambda = std::sqrt(2*g);
    const Pulse pulse{energy,length};
    std::cout << std::setprecision(17);
    Body body[2];
    History history[2];
    Recorder rec[2];
    for (int i=0;i<2;++i) {
        body[i].clock = length/2;
        body[i].ray = length;
        for (double& end : rec[i].ends) if (!(std::cin>>end))
            throw std::invalid_argument("missing scoring window");
        history[i].append(body[i],lambda);
    }
    double max_e = 0., max_p = 0., margin = length, remainder = 0.;
    // index 0 is right (outward +), index 1 left (outward -).
    for (long j=0;;++j) {
        const double s = j*step;
        if (s>55*length) throw std::runtime_error("incomplete clock record");
        Body next[2];
        double de = -pulse.consumed(s+step), dp = de;
        remainder = energy+de;
        for (int i=0;i<2;++i) {
            History& input = history[1-i];
            margin = std::min(margin,input.samples.back().ray-(s+step));
            if (margin<=0.) throw std::runtime_error("overlapping update fronts");
            auto field = [&](double u) {return input.read(u).field+(i==0 ? pulse(u) : Complex{});};
            Complex a = field(s);
            Complex b = field(s+step/2);
            Complex c = field(s+step);
            Body& z = next[i];
            z = body[i].advance(step,lambda,a,b,c);
            if (rec[i].index<8 && z.clock>=rec[i].ends[rec[i].index])
                std::cout << i << ' ' << rec[i].index << ' ';
            rec[i].observe(body[i],z);
            // Integrate radiation in flight from the sending history, independently
            // of the receiving oscillator's integrated incident intensity.
            double spent = history[i].read(s+step).radiated;
            const double gap = z.radiated-spent;
            remainder += gap;
            de += z.internal()+(1+z.internal())*2*std::pow(std::sinh(z.eta/2),2)+z.escaped+gap;
            dp += (i==0 ? 1 : -1)*((1+z.internal())*std::sinh(z.eta)+z.escaped-gap);
        }
        for (int i=0;i<2;++i) {
            body[i] = next[i];
            history[i].append(body[i],lambda);
        }
        if (!std::isfinite(de+dp)) throw std::runtime_error("nonfinite balance");
        max_e = std::max(max_e,std::abs(de));
        max_p = std::max(max_p,std::abs(dp));
        if (rec[0].index==8 && rec[1].index==8) break;
    }
    std::cout << max_e/energy << ' ' << max_p/energy << ' ' << margin << ' '
              << (body[0].escaped+body[1].escaped)/energy << ' ' << remainder/energy;
    for (auto& z : body) std::cout << ' ' << z.eta << ' ' << z.internal();
    std::cout << '\n';
}
