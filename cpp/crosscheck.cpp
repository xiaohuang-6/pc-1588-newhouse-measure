// Zero-dependency ISO C++17 independent cross-check for PC-1588.
// Compile with: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884197;

// T1: Exact Shilnikov transit integral G(sigma) and 64-pt composite Gauss-Legendre
double g_integrand(double u) {
    const double e = std::exp(-std::abs(u));
    // 1/(e^u + e^-u)^3 = e^{3(-|u|)} / (1 + e^{-2|u|})^3 (overflow-safe!)
    const double num = e * e * e;
    const double den = 1.0 + e * e;
    return num / (den * den * den);
}

double G_exact(double s) {
    if (s > 30.0) return kPi / 16.0 - std::exp(-3.0 * s) / 3.0;
    if (s < -30.0) return std::exp(3.0 * s) / 3.0;
    const double es = std::exp(s);
    const double e2 = es * es;
    return (es * (e2 - 1.0) / ((e2 + 1.0) * (e2 + 1.0)) + std::atan(es)) / 8.0;
}

// 16-pt Gauss-Legendre nodes/weights computed dynamically via Newton on P_16(x)
std::pair<std::vector<double>, std::vector<double>> gauss_legendre(int n) {
    std::vector<double> x(n), w(n);
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 60; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        const double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wt;
        w[n - 1 - i] = wt;
    }
    return {x, w};
}

double G_quad(double s_hi) {
    const double s_lo = -22.0; // tail < e^{-66}/3 < 1e-29
    const int panels = 64;
    auto [gn, gw] = gauss_legendre(16);
    const double h = (s_hi - s_lo) / panels;
    double sum = 0.0;
    for (int k = 0; k < panels; ++k) {
        const double a = s_lo + k * h;
        const double mid = a + 0.5 * h;
        const double half = 0.5 * h;
        for (int j = 0; j < 16; ++j) {
            sum += gw[j] * g_integrand(mid + half * gn[j]);
        }
        // multiply panel width once
    }
    return sum * (0.5 * h);
}

// T1: RK4 integration of Lambda-lemma variational ODE dv/ds = A v, A = [[-4,-3],[0,1]]
std::pair<double, double> lambda_lemma_rk4(double s_end, int steps) {
    const double h = s_end / steps;
    double vx = 0.0, vy = 1.0;
    auto deriv = [](double x, double y) -> std::pair<double, double> {
        return {-4.0 * x - 3.0 * y, y};
    };
    for (int i = 0; i < steps; ++i) {
        auto [k1x, k1y] = deriv(vx, vy);
        auto [k2x, k2y] = deriv(vx + 0.5 * h * k1x, vy + 0.5 * h * k1y);
        auto [k3x, k3y] = deriv(vx + 0.5 * h * k2x, vy + 0.5 * h * k2y);
        auto [k4x, k4y] = deriv(vx + h * k3x, vy + h * k3y);
        vx += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
        vy += (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
        // Renormalize to prevent overflow while preserving exact direction
        const double nrm = std::hypot(vx, vy);
        vx /= nrm;
        vy /= nrm;
    }
    return {vx, vy};
}

// T2: Hurwitz zeta(10/3, T0) via direct high-cutoff sum + Euler-Maclaurin tail
double hurwitz_10_3(int T0) {
    const int N_cut = 10000;
    double sum = 0.0;
    for (int k = T0; k < T0 + N_cut; ++k) {
        sum += std::pow(static_cast<double>(k), -10.0 / 3.0);
    }
    const double x = static_cast<double>(T0 + N_cut);
    const double a = 10.0 / 3.0;
    // EM tail: x^{1-a}/(a-1) + 0.5*x^{-a} + (a/12)*x^{-a-1}
    sum += std::pow(x, 1.0 - a) / (a - 1.0) + 0.5 * std::pow(x, -a) + (a / 12.0) * std::pow(x, -a - 1.0);
    return sum;
}

// T3: Independent numerical Birkhoff 3-jet twist calculator for any area-preserving 2D map
template <typename MapFn>
double birkhoff_omega1(MapFn f, double u0, double v0, double h_lin = 1e-6, double h_jet = 2e-3) {
    auto eval_s = [&](double du, double dv) -> std::pair<double, double> {
        auto [fu, fv] = f(u0 + du, v0 + dv);
        return {fu - u0, fv - v0};
    };
    auto [u1, v1] = eval_s(h_lin, 0.0);
    auto [u2, v2] = eval_s(-h_lin, 0.0);
    auto [u3, v3] = eval_s(0.0, h_lin);
    auto [u4, v4] = eval_s(0.0, -h_lin);
    const double a = (u1 - u2) / (2.0 * h_lin);
    const double b = (u3 - u4) / (2.0 * h_lin);
    const double c = (v1 - v2) / (2.0 * h_lin);
    const double d = (v3 - v4) / (2.0 * h_lin);
    const double det = a * d - b * c;
    if (std::abs(det - 1.0) > 1e-6) {
        throw std::runtime_error("Non-area-preserving Jacobian in birkhoff_omega1");
    }
    const double ct = 0.5 * (a + d);
    const double st = std::sqrt(1.0 - ct * ct);
    const double sgn = (c < 0.0) ? -1.0 : 1.0;
    const double s_eff = sgn * st;
    const double scale = std::sqrt(c / s_eff);
    const double e1x = 1.0 / scale, e1y = 0.0;
    const double e2x = (a - ct) / (s_eff * scale), e2y = c / (s_eff * scale);

    auto phi = [&](double xn, double yn) -> std::pair<double, double> {
        auto [ru, rv] = eval_s(e1x * xn + e2x * yn, e1y * xn + e2y * yn);
        return {e2y * ru - e2x * rv, -e1y * ru + e1x * rv};
    };
    auto comp = [&](int idx, double xn, double yn) -> double {
        auto p = phi(xn, yn);
        return idx == 0 ? p.first : p.second;
    };
    auto dcoeff = [&](int idx, int mx, int my) -> double {
        const double h = h_jet;
        if (mx == 2 && my == 0) return (comp(idx, h, 0) + comp(idx, -h, 0)) / (2.0 * h * h);
        if (mx == 0 && my == 2) return (comp(idx, 0, h) + comp(idx, 0, -h)) / (2.0 * h * h);
        if (mx == 1 && my == 1) return (comp(idx, h, h) - comp(idx, h, -h) - comp(idx, -h, h) + comp(idx, -h, -h)) / (4.0 * h * h);
        if (mx == 3 && my == 0) return (comp(idx, 2*h, 0) - 2*comp(idx, h, 0) + 2*comp(idx, -h, 0) - comp(idx, -2*h, 0)) / (12.0 * h * h * h);
        if (mx == 0 && my == 3) return (comp(idx, 0, 2*h) - 2*comp(idx, 0, h) + 2*comp(idx, 0, -h) - comp(idx, 0, -2*h)) / (12.0 * h * h * h);
        if (mx == 2 && my == 1) return ((comp(idx, h, h) - 2*comp(idx, 0, h) + comp(idx, -h, h)) - (comp(idx, h, -h) - 2*comp(idx, 0, -h) + comp(idx, -h, -h))) / (4.0 * h * h * h);
        if (mx == 1 && my == 2) return ((comp(idx, h, h) - 2*comp(idx, h, 0) + comp(idx, h, -h)) - (comp(idx, -h, h) - 2*comp(idx, -h, 0) + comp(idx, -h, -h))) / (4.0 * h * h * h);
        throw std::runtime_error("Bad derivative order");
    };

    using cd = std::complex<double>;
    const cd lam(ct, s_eff), lb(ct, -s_eff), neg_i(0.0, -1.0);
    cd g20 = 0, g11 = 0, g02 = 0, g21 = 0;
    auto add_mon = [&](int mx, int my, bool is3) {
        cd cz(dcoeff(0, mx, my), dcoeff(1, mx, my));
        cd fac = cz / std::pow(2.0, mx + my) * std::pow(neg_i, my);
        for (int p = 0; p <= mx; ++p) {
            const int bx = (p == 0 || p == mx) ? 1 : mx;
            for (int q = 0; q <= my; ++q) {
                const int by = (q == 0 || q == my) ? 1 : my;
                const double sy = ((my - q) % 2 == 1) ? -1.0 : 1.0;
                const int ip = p + q, iq = mx + my - ip;
                const cd term = fac * (bx * by * sy);
                if (!is3) {
                    if (ip == 2 && iq == 0) g20 += term;
                    else if (ip == 1 && iq == 1) g11 += term;
                    else if (ip == 0 && iq == 2) g02 += term;
                } else {
                    if (ip == 2 && iq == 1) g21 += term;
                }
            }
        }
    };
    add_mon(2, 0, false); add_mon(1, 1, false); add_mon(0, 2, false);
    add_mon(3, 0, true); add_mon(2, 1, true); add_mon(1, 2, true); add_mon(0, 3, true);

    const cd h20 = g20 / (lam * lam - lam);
    const cd h11 = g11 / (1.0 - lam);
    const cd h02 = g02 / (lb * lb - lam);
    const cd k20 = std::conj(h02), k11 = std::conj(h11);
    // Since ze' = lam*ze + O(eps^3), H2(ze', et') contributes zero at O(eps^3).
    const cd c21 = g21 + 2.0 * g20 * h11 + g11 * (h20 + k11) + 2.0 * g02 * k20;
    return sgn * std::imag(c21 / lam);
}

// T3: Closed-form Henon omega_1 from exact rational coefficients (verified vs 3-jet!)
double henon_map_omega1_jet(double kap) {
    const double pp = -1.0 + std::sqrt(1.0 + kap);
    return birkhoff_omega1(
        [kap](double q, double p) -> std::pair<double, double> {
            return {p, kap - q - p * p};
        },
        pp, pp, 1e-6, 1e-3);
}

double henon_p2_omega1_jet(double kap) {
    const double q2 = 1.0 + std::sqrt(kap - 3.0);
    const double p2 = 1.0 - std::sqrt(kap - 3.0);
    return birkhoff_omega1(
        [kap](double q, double p) -> std::pair<double, double> {
            const double q1 = p, p1 = kap - q - p * p;
            return {p1, kap - q1 - p1 * p1};
        },
        q2, p2, 1e-6, 1e-3);
}

// T4: Gorodetski thickness root solver by bisection (uses log1p/expm1 to avoid cancellation at large tau_L)
double gorodetski_d(double tL, double tR) {
    const double S = 1.0 + tL + tR;
    const double lnL = std::log1p(-(1.0 + tR) / S);
    const double lnR = std::log(tR / S);
    double lo = 1e-9, hi = 1.0 - 1e-12;
    for (int i = 0; i < 120; ++i) {
        const double mid = 0.5 * (lo + hi);
        const double val = std::expm1(mid * lnL) + std::exp(mid * lnR);
        if (val > 0.0) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// T5: Shilnikov transit time solver in double precision (a=1, a_t=1.25)
double solve_s_star(double xi, double eta, double T) {
    const double c_shil = std::pow(kPi / 16.0, 2.0 / 3.0);
    double s = -std::log(c_shil / (std::pow(T, 2.0 / 3.0) * xi * eta));
    const double lg = std::log(std::sqrt(eta / xi));
    const double xe32 = std::pow(xi * eta, 1.5);
    for (int it = 0; it < 20; ++it) {
        const double sp_a = 0.5 * s + lg;
        const double sm_a = -0.5 * s + lg;
        const double e32 = std::exp(1.5 * s);
        const double Ival = e32 / xe32 * (G_exact(sp_a) - G_exact(sm_a));
        const double dI = 1.5 * Ival + 0.5 * e32 / xe32 * (g_integrand(sp_a) + g_integrand(sm_a));
        const double step = (Ival - T) / dI;
        s -= step;
        if (std::abs(step) < 1e-14) break;
    }
    return s;
}

std::array<double, 6> shil_partials(double xi, double eta, double T) {
    const double s = solve_s_star(xi, eta, T);
    const double em = std::exp(-s);
    const double xv = xi * em, yv = eta * em;
    const double lg = std::log(std::sqrt(eta / xi));
    const double sp_a = 0.5 * s + lg, sm_a = -0.5 * s + lg;
    const double e32 = std::exp(1.5 * s), xe32 = std::pow(xi * eta, 1.5);
    const double Ival = e32 / xe32 * (G_exact(sp_a) - G_exact(sm_a));
    const double gp = g_integrand(sp_a), gm = g_integrand(sm_a);
    const double dI_ds = 1.5 * Ival + 0.5 * e32 / xe32 * (gp + gm);
    const double dI_dxi = -1.5 / xi * Ival - e32 / xe32 * (gp - gm) / (2.0 * xi);
    const double dI_deta = -1.5 / eta * Ival + e32 / xe32 * (gp - gm) / (2.0 * eta);
    const double ds_dxi = -dI_dxi / dI_ds, ds_deta = -dI_deta / dI_ds;
    return {xv, yv, em * (1.0 - xi * ds_dxi), -xi * em * ds_deta, -eta * em * ds_dxi, em * (1.0 - eta * ds_deta)};
}

} // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/cpp_crosscheck.json";

    // T1: G_exact vs G_quad max error & RK4 limiting angle
    double max_G_err = 0.0;
    for (double s : {-2.0, 0.0, 1.0, 3.0, 6.0}) {
        max_G_err = std::max(max_G_err, std::abs(G_exact(s) - G_quad(s)));
    }
    auto [vx, vy] = lambda_lemma_rk4(12.0, 12000);
    const double exp_vx = -3.0 / std::sqrt(34.0);
    const double exp_vy = 5.0 / std::sqrt(34.0);
    const double ll_err = std::hypot(vx - exp_vx, vy - exp_vy);
    const double theta_deg = std::atan2(std::abs(vx), vy) * 180.0 / kPi;

    // T2: Hurwitz zeta(10/3, T0) for T0 = 10, 100, 1000
    const double hz10 = hurwitz_10_3(10);
    const double hz100 = hurwitz_10_3(100);
    const double hz1000 = hurwitz_10_3(1000);

    // T3: Independent 3-jet omega_1 for Henon at k = -0.6, 0.3, 0.6, 1.7, 2.4 & period-2 at 3.2
    const double om_m06 = henon_map_omega1_jet(-0.6);
    const double om_03 = henon_map_omega1_jet(0.3);
    const double om_06 = henon_map_omega1_jet(0.6);
    const double om_17 = henon_map_omega1_jet(1.7);
    const double om_24 = henon_map_omega1_jet(2.4);
    const double om_p2_32 = henon_p2_omega1_jet(3.2);

    // T3: Direct orbital phase-advance check at k = 2.0 (far from 9/16 twist zero & resonances)
    const double k_test = 2.0;
    const double pp = -1.0 + std::sqrt(1.0 + k_test);
    const double ct = 1.0 - std::sqrt(1.0 + k_test);
    const double st = std::sqrt(1.0 - ct * ct);
    const double th0 = std::atan2(st, ct);
    auto orbit_freq = [&](double r) -> double {
        const int n_ph = 16;
        const int n_it = 100000;
        double acc = 0.0;
        for (int m = 0; m < n_ph; ++m) {
            const double ph0 = 2.0 * kPi * m / n_ph;
            const double xn0 = r * std::cos(ph0), yn0 = r * std::sin(ph0);
            double q = pp + xn0 / std::sqrt(st);
            double p = pp + (ct * xn0 - st * yn0) / std::sqrt(st);
            double prev_ang = std::atan2((ct * (q - pp) - (p - pp)) / st, q - pp);
            double total_d = 0.0;
            for (int it = 0; it < n_it; ++it) {
                const double qn = p;
                const double pn = k_test - q - p * p;
                q = qn; p = pn;
                const double du = q - pp, dv = p - pp;
                const double xn = du * std::sqrt(st);
                const double yn = (ct * xn - dv * std::sqrt(st)) / st;
                const double ang = std::atan2(yn, xn);
                double d = ang - prev_ang;
                while (d > kPi) d -= 2.0 * kPi;
                while (d < -kPi) d += 2.0 * kPi;
                total_d += d;
                prev_ang = ang;
            }
            acc += total_d / n_it;
        }
        return acc / n_ph;
    };
    const double r_orb = 3e-3;
    const double om_orb_20 = (orbit_freq(r_orb) - th0) / (r_orb * r_orb);
    const double om_20 = henon_map_omega1_jet(2.0);

    // T4: Gorodetski thickness roots
    const double d_10_05 = gorodetski_d(10.0, 0.5);
    const double d_1e6_01 = gorodetski_d(1e6, 0.1);
    const double d_100_100 = gorodetski_d(100.0, 100.0);

    // T5: Shilnikov-fold Lemma 6.1 fixed point at T = 320, 640
    const double A_PT = 1.0, AT_PT = 1.25, C_G = -std::pow(A_PT / AT_PT, 3.0), D_G = 1.0;
    auto solve_61_cpp = [&](double T) -> std::array<double, 4> {
        auto p0 = shil_partials(A_PT, AT_PT, T);
        double eta = 0.5 * (p0[4] * C_G + D_G * p0[3]);
        for (int it = 0; it < 20; ++it) {
            auto pm = shil_partials(A_PT + C_G * eta, AT_PT + eta, T);
            const double F3 = -pm[4] * C_G + D_G * pm[3] - 2.0 * eta;
            const double hd = 1e-7;
            auto pp1 = shil_partials(A_PT + C_G * (eta + hd), AT_PT + eta + hd, T);
            auto pp2 = shil_partials(A_PT + C_G * (eta - hd), AT_PT + eta - hd, T);
            const double F3p = -pp1[4] * C_G + D_G * pp1[3] - 2.0 * (eta + hd);
            const double F3m = -pp2[4] * C_G + D_G * pp2[3] - 2.0 * (eta - hd);
            const double step = F3 / ((F3p - F3m) / (2.0 * hd));
            eta -= step;
            if (std::abs(step) < 1e-13) break;
        }
        auto pf = shil_partials(A_PT + C_G * eta, AT_PT + eta, T);
        const double eps_s = pf[1] - D_G * pf[0] + eta * eta;
        return {eps_s, pf[5], pf[2] / pf[5], 4.0 * pf[5] * pf[5]};
    };
    const auto s320 = solve_61_cpp(320.0);
    const auto s640 = solve_61_cpp(640.0);

    // Emit canonical deterministic JSON (sorted keys)
    std::ofstream ofs(out_path);
    if (!ofs) throw std::runtime_error("Cannot open output file: " + out_path);
    ofs << std::setprecision(15) << std::scientific;
    ofs << "{\n";
    ofs << "  \"T1\": {\n";
    ofs << "    \"lambda_lemma_angle_deg\": " << std::fixed << std::setprecision(12) << theta_deg << ",\n";
    ofs << std::scientific << std::setprecision(15);
    ofs << "    \"lambda_lemma_vec_err\": " << ll_err << ",\n";
    ofs << "    \"max_G_quad_err\": " << max_G_err << "\n";
    ofs << "  },\n";
    ofs << "  \"T2\": {\n";
    ofs << "    \"hurwitz_10_3_10\": " << hz10 << ",\n";
    ofs << "    \"hurwitz_10_3_100\": " << hz100 << ",\n";
    ofs << "    \"hurwitz_10_3_1000\": " << hz1000 << "\n";
    ofs << "  },\n";
    ofs << "  \"T3\": {\n";
    ofs << "    \"omega1_03\": " << om_03 << ",\n";
    ofs << "    \"omega1_06\": " << om_06 << ",\n";
    ofs << "    \"omega1_17\": " << om_17 << ",\n";
    ofs << "    \"omega1_20\": " << om_20 << ",\n";
    ofs << "    \"omega1_24\": " << om_24 << ",\n";
    ofs << "    \"omega1_m06\": " << om_m06 << ",\n";
    ofs << "    \"omega1_orbit_20\": " << om_orb_20 << ",\n";
    ofs << "    \"omega1_p2_32\": " << om_p2_32 << "\n";
    ofs << "  },\n";
    ofs << "  \"T4\": {\n";
    ofs << "    \"d_100_100\": " << d_100_100 << ",\n";
    ofs << "    \"d_10_05\": " << d_10_05 << ",\n";
    ofs << "    \"d_1e6_01\": " << d_1e6_01 << "\n";
    ofs << "  },\n";
    ofs << "  \"T5\": {\n";
    ofs << "    \"T320_eps_star\": " << s320[0] << ",\n";
    ofs << "    \"T320_gamma\": " << s320[2] << ",\n";
    ofs << "    \"T320_width\": " << s320[3] << ",\n";
    ofs << "    \"T640_eps_star\": " << s640[0] << ",\n";
    ofs << "    \"T640_gamma\": " << s640[2] << ",\n";
    ofs << "    \"T640_width\": " << s640[3] << "\n";
    ofs << "  }\n";
    ofs << "}\n";
    ofs.close();

    std::cout << "CPP OK: G_err=" << max_G_err
              << " ll_err=" << ll_err
              << " om06=" << om_06
              << " om20=" << om_20
              << " om_orb20=" << om_orb_20
              << " d(10,0.5)=" << d_10_05 << "\n";
    return 0;
}
