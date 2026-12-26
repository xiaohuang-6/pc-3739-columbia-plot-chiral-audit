// Portable ISO C++17 repaired solver for the PC-3739 0D O(4) sextic reference model.
// Exact radial substitution u = z^2 eliminates the |z|^3 non-smoothness at z = 0,
// enforces exact odd-parity <z> = 0, resolves both u = 0 and u > 0 saddle regions
// via adaptive-breakpoint composite 16-point Gauss-Legendre quadrature with a rigorous
// convexity-based upper-tail bound, and reports both archive-compatible moments and
// properly normalized O(4) vector / single-component cumulants.
//
// Compile: g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -o solve_fixed solve_fixed.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr std::array<double, 8> kGL16Nodes = {
    0.09501250983763744018531933542496,
    0.28160355077925891323046050146050,
    0.45801677765722738634241944298358,
    0.61787624440264374844667176404879,
    0.75540440835500303389510119484744,
    0.86563120238783174388046789771239,
    0.94457502307323257607798841553461,
    0.98940093499164993259615417345033
};

constexpr std::array<double, 8> kGL16Weights = {
    0.18945061045506849628539672320828,
    0.18260341504492358886676366796922,
    0.16915651939500253818931207903036,
    0.14959598881657673208150173054748,
    0.12462897125553387205247628219202,
    0.09515851168249278480992510760225,
    0.06225352393864789286284383699438,
    0.02715245941175409485178057245602
};

inline double f_pot(double u, double a, double b) {
    // f(u) = a*u/2 + b*u^2/4 + u^3/6
    return u * (0.5 * a + u * (0.25 * b + u / 6.0));
}

inline double f_prime(double u, double a, double b) {
    return 0.5 * (a + u * (b + u));
}

inline double f_second(double u, double b) {
    return 0.5 * b + u;
}

struct MomentsResult {
    double M1_r;       // <r> = <sqrt(u)>
    double M2;         // <r^2> = <u>
    double M3_r;       // <r^3> = <u^{3/2}>
    double M4;         // <r^4> = <u^2>
    double susc_arch;  // V * M2 (disconnected for signed z since <z>=0)
    double susc_r;     // V * (M2 - M1_r^2) (connected radial susceptibility)
    double susc_phi1;  // V * M2 / 4 (single-component susceptibility)
    double k4_arch;    // M4 - 3 * M2^2 (archive formula)
    double k4_phi1;    // (M4 - 1.5 * M2^2) / 8 (single-component 4th cumulant)
    double B4_rad;     // M4 / M2^2 (radial kurtosis)
    double U4_arch;    // 1 - M4 / (3 * M2^2) (archive Binder formula)
    double U4_phi1;    // 1 - 2 * M4 / (3 * M2^2) (single-component Binder ratio)
    double tail_bound; // relative upper bound on neglected tail contribution to Z_0
};

MomentsResult compute_exact_moments(double a, double b, double V, int sub_split = 1) {
    if (!(std::isfinite(a) && std::isfinite(b) && std::isfinite(V) && V > 0.0)) {
        throw std::invalid_argument("Invalid parameters: require finite a, b and V > 0");
    }
    if (sub_split < 1 || sub_split > 128) {
        throw std::invalid_argument("Invalid sub_split: require 1..128");
    }

    // Locate global minimum of f(u) on [0, inf).
    double u_min = 0.0;
    double f_min = 0.0;
    const double disc = b * b - 4.0 * a;
    double r_pos = -1.0;
    if (disc >= 0.0) {
        const double sd = std::sqrt(disc);
        const double r = (b >= 0.0) ? (-2.0 * a / (b + sd)) : (0.5 * (-b + sd));
        if (r > 0.0) {
            r_pos = r;
            const double fr = f_pot(r, a, b);
            if (fr < f_min) {
                u_min = r;
                f_min = fr;
            }
        }
    }

    // Choose upper cutoff u_hi so that V*(f(u_hi)-f_min) >= 85 and f'(u_hi) > 0, f''(u_hi) > 0.
    const double u_conv = std::max(0.0, -0.5 * b);
    double u_hi = std::max({2.0, u_min + 2.0, u_conv + 1.0});
    while (V * (f_pot(u_hi, a, b) - f_min) < 85.0 || f_prime(u_hi, a, b) <= 0.0) {
        u_hi *= 1.5;
        if (u_hi > 1e6) {
            throw std::runtime_error("Upper cutoff search failed to converge");
        }
    }

    // Build adaptive breakpoints capturing boundary layer at u=0 and saddle at r_pos.
    std::vector<double> raw_pts;
    raw_pts.reserve(40);
    raw_pts.push_back(0.0);
    raw_pts.push_back(u_hi);

    // Local scale near u = 0: take the tightest of quadratic, quartic, and sextic scales.
    double s0 = u_hi;
    if (a > 0.0) s0 = std::min(s0, 2.0 / (V * a));
    if (b > 0.0) s0 = std::min(s0, std::sqrt(4.0 / (V * b)));
    s0 = std::min(s0, std::cbrt(6.0 / V));
    for (double mult : {0.15, 0.4, 1.0, 2.2, 4.5, 8.5, 16.0, 32.0}) {
        const double p = mult * s0;
        if (p > 0.0 && p < u_hi) raw_pts.push_back(p);
    }

    // Local scale near positive stationary point r_pos (if present and relevant)
    if (r_pos > 0.0 && r_pos < u_hi) {
        const double fpp = f_second(r_pos, b);
        const double w = (fpp > 0.0) ? std::min(u_hi, 1.0 / std::sqrt(V * fpp)) : s0;
        for (double mult : {-12.0, -5.0, -2.0, 0.0, 2.0, 5.0, 12.0}) {
            const double p = r_pos + mult * w;
            if (p > 0.0 && p < u_hi) raw_pts.push_back(p);
        }
    }

    std::sort(raw_pts.begin(), raw_pts.end());
    std::vector<double> pts;
    pts.reserve(raw_pts.size());
    const double merge_tol = 1e-13 * u_hi;
    for (double p : raw_pts) {
        if (pts.empty() || (p - pts.back()) > merge_tol) {
            pts.push_back(p);
        }
    }
    if (pts.back() < u_hi) pts.push_back(u_hi);

    // Optional uniform subdivision of each panel for convergence verification.
    std::vector<double> panel_pts;
    if (sub_split == 1) {
        panel_pts = std::move(pts);
    } else {
        panel_pts.reserve((pts.size() - 1) * static_cast<size_t>(sub_split) + 1);
        for (size_t i = 0; i + 1 < pts.size(); ++i) {
            const double lo = pts[i];
            const double hi = pts[i + 1];
            for (int s = 0; s < sub_split; ++s) {
                panel_pts.push_back(lo + (hi - lo) * static_cast<double>(s) / static_cast<double>(sub_split));
            }
        }
        panel_pts.push_back(pts.back());
    }

    double Z0 = 0.0, Z1r = 0.0, Z2 = 0.0, Z3r = 0.0, Z4 = 0.0;
    for (size_t i = 0; i + 1 < panel_pts.size(); ++i) {
        const double lo = panel_pts[i];
        const double hi = panel_pts[i + 1];
        const double mid = 0.5 * (hi + lo);
        const double half = 0.5 * (hi - lo);
        double l0 = 0.0, l1r = 0.0, l2 = 0.0, l3r = 0.0, l4 = 0.0;
        for (size_t q = 0; q < 8; ++q) {
            const double dx = half * kGL16Nodes[q];
            const double wt = kGL16Weights[q];
            for (int sgn = -1; sgn <= 1; sgn += 2) {
                const double u = mid + sgn * dx;
                const double arg = -V * (f_pot(u, a, b) - f_min);
                if (arg < -740.0) continue;
                const double w = wt * u * std::exp(arg);
                const double su = std::sqrt(u);
                const double u2 = u * u;
                l0 += w;
                l1r += w * su;
                l2 += w * u;
                l3r += w * u * su;
                l4 += w * u2;
            }
        }
        Z0 += half * l0;
        Z1r += half * l1r;
        Z2 += half * l2;
        Z3r += half * l3r;
        Z4 += half * l4;
    }

    if (!(Z0 > 0.0 && std::isfinite(Z0))) {
        throw std::runtime_error("Normalization integral Z0 is not strictly positive and finite");
    }

    // Rigorous upper bound on int_{u_hi}^{inf} u * exp(-V*(f(u)-f_min)) du
    // using convexity f(u) >= f(u_hi) + s*(u - u_hi) where s = f'(u_hi) > 0.
    const double s_hi = f_prime(u_hi, a, b);
    const double tail_arg = -V * (f_pot(u_hi, a, b) - f_min);
    const double tail_abs = (tail_arg < -740.0)
                                ? 0.0
                                : std::exp(tail_arg) * (u_hi / (V * s_hi) + 1.0 / ((V * s_hi) * (V * s_hi)));

    MomentsResult res{};
    res.M1_r = Z1r / Z0;
    res.M2 = Z2 / Z0;
    res.M3_r = Z3r / Z0;
    res.M4 = Z4 / Z0;
    res.susc_arch = V * res.M2;
    res.susc_r = V * std::max(0.0, res.M2 - res.M1_r * res.M1_r);
    res.susc_phi1 = 0.25 * V * res.M2;
    res.k4_arch = res.M4 - 3.0 * res.M2 * res.M2;
    res.k4_phi1 = 0.125 * (res.M4 - 1.5 * res.M2 * res.M2);
    res.B4_rad = res.M4 / (res.M2 * res.M2);
    res.U4_arch = 1.0 - res.B4_rad / 3.0;
    res.U4_phi1 = 1.0 - (2.0 / 3.0) * res.B4_rad;
    res.tail_bound = tail_abs / Z0;
    return res;
}

double parse_double_arg(const std::string& val, const char* name) {
    char* end = nullptr;
    const double x = std::strtod(val.c_str(), &end);
    if (end == val.c_str() || *end != '\0' || !std::isfinite(x)) {
        throw std::invalid_argument(std::string("Invalid floating-point argument for ") + name + ": " + val);
    }
    return x;
}

int parse_int_arg(const std::string& val, const char* name) {
    char* end = nullptr;
    const long x = std::strtol(val.c_str(), &end, 10);
    if (end == val.c_str() || *end != '\0' || x < std::numeric_limits<int>::min() || x > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(std::string("Invalid integer argument for ") + name + ": " + val);
    }
    return static_cast<int>(x);
}

void usage(const char* prog) {
    std::cerr << "Usage:\n"
              << "  " << prog << " --mode=grid --V=<V> --N=<N> --out=<path> [--split=<1..64>]\n"
              << "  " << prog << " --mode=point --a=<a> --b=<b> --V=<V> [--split=<1..64>]\n";
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::string mode;
        std::string out_path;
        double a = 0.0, b = 0.0, V = 0.0;
        int N = 0;
        int split = 1;
        bool has_a = false, has_b = false, has_V = false, has_N = false;

        for (int i = 1; i < argc; ++i) {
            std::string arg(argv[i]);
            if (arg.rfind("--mode=", 0) == 0) {
                mode = arg.substr(7);
            } else if (arg.rfind("--out=", 0) == 0) {
                out_path = arg.substr(6);
            } else if (arg.rfind("--a=", 0) == 0) {
                a = parse_double_arg(arg.substr(4), "--a");
                has_a = true;
            } else if (arg.rfind("--b=", 0) == 0) {
                b = parse_double_arg(arg.substr(4), "--b");
                has_b = true;
            } else if (arg.rfind("--V=", 0) == 0) {
                V = parse_double_arg(arg.substr(4), "--V");
                has_V = true;
            } else if (arg.rfind("--N=", 0) == 0) {
                N = parse_int_arg(arg.substr(4), "--N");
                has_N = true;
            } else if (arg.rfind("--split=", 0) == 0) {
                split = parse_int_arg(arg.substr(8), "--split");
            } else {
                usage(argv[0]);
                return 2;
            }
        }

        if (mode == "point") {
            if (!has_a || !has_b || !has_V || V <= 0.0) {
                usage(argv[0]);
                return 2;
            }
            const MomentsResult r1 = compute_exact_moments(a, b, V, split);
            const MomentsResult r2 = compute_exact_moments(a, b, V, split * 2);
            const double diff_u4 = std::abs(r1.U4_arch - r2.U4_arch);
            const double rel_m2 = std::abs(r1.M2 - r2.M2) / r2.M2;
            std::cout << std::setprecision(17)
                      << "{\"a\":" << a << ",\"b\":" << b << ",\"V\":" << V
                      << ",\"mean\":0"
                      << ",\"M1_r\":" << r2.M1_r
                      << ",\"M2\":" << r2.M2
                      << ",\"M4\":" << r2.M4
                      << ",\"susc_arch\":" << r2.susc_arch
                      << ",\"susc_r\":" << r2.susc_r
                      << ",\"susc_phi1\":" << r2.susc_phi1
                      << ",\"k4_arch\":" << r2.k4_arch
                      << ",\"k4_phi1\":" << r2.k4_phi1
                      << ",\"B4_rad\":" << r2.B4_rad
                      << ",\"U4_arch\":" << r2.U4_arch
                      << ",\"U4_phi1\":" << r2.U4_phi1
                      << ",\"tail_bound\":" << r2.tail_bound
                      << ",\"conv_diff_u4\":" << diff_u4
                      << ",\"conv_rel_m2\":" << rel_m2
                      << "}\n";
            return 0;
        }

        if (mode == "grid") {
            if (!has_V || !has_N || V <= 0.0 || N <= 0 || N > 4096 || out_path.empty()) {
                usage(argv[0]);
                return 2;
            }
            std::ofstream ofs(out_path);
            if (!ofs) {
                throw std::runtime_error("Failed to open output file: " + out_path);
            }
            ofs << std::setprecision(17);
            ofs << "{\"pc\":3739,\"V\":" << V << ",\"N\":" << N
                << ",\"columns\":\"x y a b mean susc_arch k4_arch U4_arch M1_r susc_r susc_phi1 k4_phi1 B4_rad U4_phi1 tail_bound\",\"rows\":[";
            const int64_t total = static_cast<int64_t>(N) * static_cast<int64_t>(N);
            for (int64_t i = 0; i < total; ++i) {
                const double x = (static_cast<double>(i % N) + 0.5) / static_cast<double>(N);
                const double y = (static_cast<double>(i / N) + 0.5) / static_cast<double>(N);
                const double ai = 1.2 * (x - 0.5);
                const double bi = 2.0 * y - 1.0;
                const MomentsResult r = compute_exact_moments(ai, bi, V, split);
                if (i > 0) ofs << ",";
                ofs << "[" << x << "," << y << "," << ai << "," << bi << ",0,"
                    << r.susc_arch << "," << r.k4_arch << "," << r.U4_arch << ","
                    << r.M1_r << "," << r.susc_r << "," << r.susc_phi1 << ","
                    << r.k4_phi1 << "," << r.B4_rad << "," << r.U4_phi1 << ","
                    << r.tail_bound << "]";
            }
            ofs << "]}\n";
            if (!ofs) {
                throw std::runtime_error("Write failed for output file: " + out_path);
            }
            return 0;
        }

        usage(argv[0]);
        return 2;
    } catch (const std::exception& ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
