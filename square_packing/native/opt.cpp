// Native local optimiser for packing unit squares in a square.
//
// The objective for a fixed container side s is the squared penalty
//
//   E = sum_{i<j} max(0, p_ij)^2 + sum_i (boundary violations)^2
//
// where p_ij is the separating-axis penetration depth (see geometry.py).
// The energy is piecewise smooth; we minimise it with L-BFGS and backtracking
// line search.  The exported functions are called from Python through ctypes.
//
// Build: g++ -O3 -std=c++17 -shared -fPIC -o square_packing/native/libopt.so square_packing/native/opt.cpp

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

namespace {

inline double sq_sign(double v) { return (v > 0.0) - (v < 0.0); }

inline double half_width(double t) {
    return 0.5 * (std::fabs(std::cos(t)) + std::fabs(std::sin(t)));
}

inline double d_half_width(double t) {
    const double c = std::cos(t), s = std::sin(t);
    return 0.5 * (-sq_sign(c) * s + sq_sign(s) * c);
}

inline double dot3(const std::vector<double>& a, const std::vector<double>& b) {
    double r = 0.0;
    for (size_t i = 0; i < a.size(); ++i) r += a[i] * b[i];
    return r;
}

struct EvalResult {
    double energy = 0.0;
    double max_pen = 0.0;
    double max_bnd = 0.0;
};

// Candidate pairs: centres within CELL in both coordinates.  CELL > sqrt(2)
// guarantees that no overlapping pair is missed.
constexpr double CELL = 1.55;

void build_pairs(const std::vector<double>& z, int n, double s, std::vector<int>& pairs) {
    pairs.clear();
    if (n < 2) return;
    // Grid covering [-CELL, s + CELL]; positions outside are clamped.
    const double span = s + 3.0 * CELL;
    int nx = std::max(1, static_cast<int>(std::floor(span / CELL)) + 1);
    int ny = nx;
    if (nx > 512) nx = ny = 512;  // huge containers: clamping only merges far cells
    std::vector<int> head(static_cast<size_t>(nx) * ny, -1);
    std::vector<int> next(n, -1);
    std::vector<int> cx(n), cy(n);
    for (int i = 0; i < n; ++i) {
        double x = z[3 * i] + CELL;
        double y = z[3 * i + 1] + CELL;
        int ix = static_cast<int>(std::floor(x / CELL));
        int iy = static_cast<int>(std::floor(y / CELL));
        ix = std::max(0, std::min(nx - 1, ix));
        iy = std::max(0, std::min(ny - 1, iy));
        cx[i] = ix;
        cy[i] = iy;
        next[i] = head[static_cast<size_t>(ix) * ny + iy];
        head[static_cast<size_t>(ix) * ny + iy] = i;
    }
    const double cut2 = CELL * CELL;
    auto add_pair = [&](int i, int j) {
        if (i == j) return;
        if (i > j) std::swap(i, j);
        const double dx = z[3 * i] - z[3 * j];
        const double dy = z[3 * i + 1] - z[3 * j + 1];
        if (dx * dx <= cut2 && dy * dy <= cut2) {
            pairs.push_back(i);
            pairs.push_back(j);
        }
    };
    const int dirs[4][2] = {{1, 0}, {0, 1}, {1, 1}, {-1, 1}};
    for (int ix = 0; ix < nx; ++ix) {
        for (int iy = 0; iy < ny; ++iy) {
            const size_t k = static_cast<size_t>(ix) * ny + iy;
            for (int i = head[k]; i != -1; i = next[i]) {
                for (int j = next[i]; j != -1; j = next[j]) add_pair(i, j);
                for (const auto& d : dirs) {
                    const int jx = ix + d[0], jy = iy + d[1];
                    if (jx < 0 || jx >= nx || jy < 0 || jy >= ny) continue;
                    for (int j = head[static_cast<size_t>(jx) * ny + jy]; j != -1; j = next[j]) {
                        add_pair(i, j);
                    }
                }
            }
        }
    }
}

EvalResult evaluate(const std::vector<double>& z, int n, double s,
                    std::vector<double>& g, bool need_grad) {
    EvalResult res;
    if (need_grad) std::fill(g.begin(), g.end(), 0.0);

    std::vector<int> pairs;
    build_pairs(z, n, s, pairs);

    const double inv2 = 2.0;
    for (size_t q = 0; q + 1 < pairs.size(); q += 2) {
        const int i = pairs[q], j = pairs[q + 1];
        const double xi = z[3 * i], yi = z[3 * i + 1], ti = z[3 * i + 2];
        const double xj = z[3 * j], yj = z[3 * j + 1], tj = z[3 * j + 2];
        const double dx = xi - xj;
        const double dy = yi - yj;
        const double phi = ti - tj;
        const double cphi = std::cos(phi), sphi = std::sin(phi);
        const double u = 0.5 + 0.5 * (std::fabs(cphi) + std::fabs(sphi));
        const double du = 0.5 * (-sq_sign(cphi) * sphi + sq_sign(sphi) * cphi);

        const double ci = std::cos(ti), si = std::sin(ti);
        const double cj = std::cos(tj), sj = std::sin(tj);
        const double ax[4] = {ci, -si, cj, -sj};
        const double ay[4] = {si, ci, sj, cj};
        const double dax[4] = {-si, -ci, -sj, -cj};
        const double day[4] = {ci, -si, cj, -sj};

        int best = 0;
        double best_abs = -1.0, best_dot = 0.0;
        for (int k = 0; k < 4; ++k) {
            const double d = ax[k] * dx + ay[k] * dy;
            const double ad = std::fabs(d);
            if (ad > best_abs) {
                best_abs = ad;
                best = k;
                best_dot = d;
            }
        }
        const double p = u - best_abs;
        if (p <= 0.0) continue;
        if (p > res.max_pen) res.max_pen = p;
        res.energy += p * p;
        if (!need_grad) continue;

        const double sgn = (best_dot >= 0.0) ? 1.0 : -1.0;
        const double coef = 2.0 * p;
        // dp/d(ci - cj) = -sgn * a_best
        const double gdx = -sgn * ax[best];
        const double gdy = -sgn * ay[best];
        g[3 * i] += coef * gdx;
        g[3 * i + 1] += coef * gdy;
        g[3 * j] -= coef * gdx;
        g[3 * j + 1] -= coef * gdy;

        double dM_dti = 0.0, dM_dtj = 0.0;
        if (best == 0 || best == 1) {
            dM_dti = sgn * (dax[best] * dx + day[best] * dy);
        } else {
            dM_dtj = sgn * (dax[best] * dx + day[best] * dy);
        }
        // phi = ti - tj, so du/dti = +du and du/dtj = -du
        g[3 * i + 2] += coef * (du - dM_dti);
        g[3 * j + 2] += coef * (-du - dM_dtj);
    }

    (void)inv2;
    for (int i = 0; i < n; ++i) {
        const double x = z[3 * i], y = z[3 * i + 1], t = z[3 * i + 2];
        const double h = half_width(t);
        const double dh = d_half_width(t);
        // left: f = h - x > 0
        double f = h - x;
        if (f > 0.0) {
            if (f > res.max_bnd) res.max_bnd = f;
            res.energy += f * f;
            if (need_grad) {
                g[3 * i] += -2.0 * f;
                g[3 * i + 2] += 2.0 * f * dh;
            }
        }
        // right: f = x + h - s > 0
        f = x + h - s;
        if (f > 0.0) {
            if (f > res.max_bnd) res.max_bnd = f;
            res.energy += f * f;
            if (need_grad) {
                g[3 * i] += 2.0 * f;
                g[3 * i + 2] += 2.0 * f * dh;
            }
        }
        // bottom
        f = h - y;
        if (f > 0.0) {
            if (f > res.max_bnd) res.max_bnd = f;
            res.energy += f * f;
            if (need_grad) {
                g[3 * i + 1] += -2.0 * f;
                g[3 * i + 2] += 2.0 * f * dh;
            }
        }
        // top
        f = y + h - s;
        if (f > 0.0) {
            if (f > res.max_bnd) res.max_bnd = f;
            res.energy += f * f;
            if (need_grad) {
                g[3 * i + 1] += 2.0 * f;
                g[3 * i + 2] += 2.0 * f * dh;
            }
        }
    }
    return res;
}

using Clock = std::chrono::steady_clock;

double elapsed_ms(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// L-BFGS for a fixed container side.  z is updated in place.
EvalResult optimize_fixed(std::vector<double>& z, int n, double s, int max_iter,
                          double stop_viol, double deadline_ms, Clock::time_point t0) {
    const int dim = 3 * n;
    std::vector<double> g(dim, 0.0), gnew(dim, 0.0), znew(dim, 0.0);
    std::vector<double> d(dim, 0.0), q(dim, 0.0);

    EvalResult cur = evaluate(z, n, s, g, true);
    if (cur.max_pen < 0.0) cur.max_pen = 0.0;
    if (cur.max_bnd < 0.0) cur.max_bnd = 0.0;

    const int M = 5;
    std::vector<std::vector<double>> S, Y;
    std::vector<double> rho, alpha(M, 0.0);
    S.reserve(M); Y.reserve(M); rho.reserve(M);

    const bool debug = std::getenv("SQP_DEBUG") != nullptr;
    for (int iter = 0; iter < max_iter; ++iter) {
        if (std::max(cur.max_pen, cur.max_bnd) <= stop_viol) break;
        if (elapsed_ms(t0) > deadline_ms) break;
        if (!(cur.energy > 0.0) || !std::isfinite(cur.energy)) break;

        // Two-loop recursion.
        q = g;
        const int m = static_cast<int>(S.size());
        for (int i = m - 1; i >= 0; --i) {
            alpha[i] = rho[i] * dot3(S[i], q);
            for (int k = 0; k < dim; ++k) q[k] -= alpha[i] * Y[i][k];
        }
        double gamma = 1.0;
        if (m > 0) {
            const double yy = dot3(Y[m - 1], Y[m - 1]);
            if (yy > 1e-30) gamma = dot3(S[m - 1], Y[m - 1]) / yy;
        }
        for (int k = 0; k < dim; ++k) d[k] = gamma * q[k];
        for (int i = 0; i < m; ++i) {
            const double beta = rho[i] * dot3(Y[i], d);
            const double a = alpha[i] - beta;
            for (int k = 0; k < dim; ++k) d[k] += a * S[i][k];
        }
        for (int k = 0; k < dim; ++k) d[k] = -d[k];

        double gd = dot3(g, d);
        const double gg = dot3(g, g);
        // If the quasi-Newton direction is a poor descent direction, reset the
        // history and use steepest descent (the energy is non-smooth at contacts).
        if (!(gd < -1e-4 * gg) || !std::isfinite(gd)) {
            for (int k = 0; k < dim; ++k) d[k] = -g[k];
            gd = -gg;
            S.clear(); Y.clear(); rho.clear();
            if (!(gd < 0.0)) break;
        }

        // Cap the largest single-variable move to keep linearisation valid.
        double maxd = 0.0;
        for (int k = 0; k < dim; ++k) maxd = std::max(maxd, std::fabs(d[k]));
        double step = (maxd > 0.25) ? (0.25 / maxd) : 1.0;
        step = std::min(step, 1.0);

        EvalResult nxt;
        bool accepted = false;
        for (int ls = 0; ls < 30; ++ls) {
            for (int k = 0; k < dim; ++k) znew[k] = z[k] + step * d[k];
            nxt = evaluate(znew, n, s, gnew, true);
            if (nxt.max_pen < 0.0) nxt.max_pen = 0.0;
            if (nxt.max_bnd < 0.0) nxt.max_bnd = 0.0;
            // Armijo with a floor that avoids stalling on tiny energies.
            if (nxt.energy <= cur.energy + 1e-4 * step * gd ||
                (nxt.energy <= cur.energy + 1e-18 * std::max(1.0, cur.energy) && nxt.energy < cur.energy)) {
                accepted = true;
                break;
            }
            step *= 0.5;
            if (step < 1e-12) break;
        }
        if (debug && iter < 30) {
            std::fprintf(stderr, "it=%d E=%.9g pen=%.3g gd=%.3g step=%.3g acc=%d m=%d\n", iter, cur.energy, cur.max_pen, gd, step, (int)accepted, m);
        }
        if (!accepted) {
            // One steepest-descent try, then give up.
            if (m > 0) {
                S.clear(); Y.clear(); rho.clear();
                continue;
            }
            break;
        }

        // Update L-BFGS history.
        std::vector<double> sv(dim), yv(dim);
        double sy = 0.0, yy = 0.0;
        for (int k = 0; k < dim; ++k) {
            sv[k] = znew[k] - z[k];
            yv[k] = gnew[k] - g[k];
            sy += sv[k] * yv[k];
            yy += yv[k] * yv[k];
        }
        z.swap(znew);
        g.swap(gnew);
        cur = nxt;
        if (sy > 0.0 && std::isfinite(sy) && sy > 1e-16 * yy) {
            if (static_cast<int>(S.size()) == M) {
                S.erase(S.begin()); Y.erase(Y.begin()); rho.erase(rho.begin());
            }
            S.push_back(std::move(sv));
            Y.push_back(std::move(yv));
            rho.push_back(1.0 / sy);
        }
    }
    return cur;
}

// Minimal uniform scale (about the origin) that removes every violation.
double repair_lambda(const std::vector<double>& z, int n, double s) {
    double lam = 1.0;
    for (int i = 0; i < n; ++i) {
        const double x = z[3 * i], y = z[3 * i + 1], t = z[3 * i + 2];
        const double h = half_width(t);
        if (x <= 1e-15 || s - x <= 1e-15 || y <= 1e-15 || s - y <= 1e-15) return std::numeric_limits<double>::infinity();
        lam = std::max(lam, h / x);
        lam = std::max(lam, h / (s - x));
        lam = std::max(lam, h / y);
        lam = std::max(lam, h / (s - y));
    }
    std::vector<int> pairs;
    build_pairs(z, n, s, pairs);
    for (size_t q = 0; q + 1 < pairs.size(); q += 2) {
        const int i = pairs[q], j = pairs[q + 1];
        const double xi = z[3 * i], yi = z[3 * i + 1], ti = z[3 * i + 2];
        const double xj = z[3 * j], yj = z[3 * j + 1], tj = z[3 * j + 2];
        const double dx = xi - xj, dy = yi - yj, phi = ti - tj;
        const double u = 0.5 + 0.5 * (std::fabs(std::cos(phi)) + std::fabs(std::sin(phi)));
        const double ci = std::cos(ti), si = std::sin(ti);
        const double cj = std::cos(tj), sj = std::sin(tj);
        const double m = std::max(std::max(std::fabs(ci * dx + si * dy), std::fabs(-si * dx + ci * dy)),
                                  std::max(std::fabs(cj * dx + sj * dy), std::fabs(-sj * dx + cj * dy)));
        if (m <= 1e-15) return std::numeric_limits<double>::infinity();
        lam = std::max(lam, u / m);
    }
    return std::max(1.0, lam) * (1.0 + 1e-13);
}

void apply_repair(std::vector<double>& z, int n, double& s) {
    const double lam = repair_lambda(z, n, s);
    if (!std::isfinite(lam)) return;
    for (int i = 0; i < n; ++i) {
        z[3 * i] *= lam;
        z[3 * i + 1] *= lam;
        // Angles do not scale.
    }
    s *= lam;
}

void rescale_to(std::vector<double>& z, int n, double s_old, double s_new) {
    const double c = s_old / 2.0;
    const double f = s_new / s_old;
    for (int i = 0; i < n; ++i) {
        z[3 * i] = c + (z[3 * i] - c) * f;
        z[3 * i + 1] = c + (z[3 * i + 1] - c) * f;
    }
}

}  // namespace

extern "C" {

// Exposed for gradient tests: returns the energy and writes the gradient.
double sqp_eval(int n, double s, const double* x, const double* y, const double* t,
                double* gx, double* gy, double* gt) {
    std::vector<double> z(3 * static_cast<size_t>(n)), g(3 * static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        z[3 * i] = x[i];
        z[3 * i + 1] = y[i];
        z[3 * i + 2] = t[i];
    }
    EvalResult r = evaluate(z, n, s, g, true);
    for (int i = 0; i < n; ++i) {
        if (gx) gx[i] = g[3 * i];
        if (gy) gy[i] = g[3 * i + 1];
        if (gt) gt[i] = g[3 * i + 2];
    }
    return r.energy;
}

// Minimise the penalty at fixed s.  Returns the final energy; stats receives
// [max_penetration, max_boundary, energy].
double sqp_optimize(int n, double s, double* x, double* y, double* t,
                    int max_iter, double stop_viol, double* stats) {
    std::vector<double> z(3 * static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        z[3 * i] = x[i];
        z[3 * i + 1] = y[i];
        z[3 * i + 2] = t[i];
    }
    const auto t0 = Clock::now();
    EvalResult r = optimize_fixed(z, n, s, max_iter, stop_viol, 1e100, t0);
    for (int i = 0; i < n; ++i) {
        x[i] = z[3 * i];
        y[i] = z[3 * i + 1];
        t[i] = z[3 * i + 2];
    }
    if (stats) {
        stats[0] = r.max_pen;
        stats[1] = r.max_bnd;
        stats[2] = r.energy;
    }
    return r.energy;
}

// Polish a seed at side s_guess, then optionally shrink toward target_side
// while time remains.  Returns 1 if a valid packing was produced.
int sqp_solve(int n, double s_guess, double target_side, double* x, double* y, double* t,
              double time_ms, int max_iter, double* out_side, double* out_stats) {
    const auto t0 = Clock::now();
    std::vector<double> z(3 * static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        z[3 * i] = x[i];
        z[3 * i + 1] = y[i];
        z[3 * i + 2] = t[i];
    }
    const double stop_viol = 2e-8;
    double s = s_guess;
    double total_iters = 0.0;

    // Stage 1: make the seed feasible at s_guess (or at a slightly larger side).
    EvalResult r = optimize_fixed(z, n, s, max_iter, stop_viol, time_ms, t0);
    total_iters += max_iter;
    double lam = repair_lambda(z, n, s);
    if (!std::isfinite(lam)) {
        if (out_stats) { out_stats[0] = 1; out_stats[1] = std::numeric_limits<double>::infinity(); }
        return 0;
    }
    // If the repaired side is far above s_guess, try a couple of larger sides
    // with the (still overlapping) configuration; otherwise accept the repair.
    if (lam > 1.0 + 2e-5) {
        for (int k = 1; k <= 6; ++k) {
            const double s_try = s_guess * (1.0 + 0.0002 * k);
            std::vector<double> zt = z;
            std::vector<double> dummy(3 * static_cast<size_t>(n), 0.0);
            EvalResult rt = optimize_fixed(zt, n, s_try, max_iter, stop_viol, time_ms, t0);
            (void)rt;
            double lt = repair_lambda(zt, n, s_try);
            if (std::isfinite(lt) && lt * s_try < lam * s) {
                z.swap(zt);
                s = s_try;
                lam = lt;
                r = rt;
            }
            if (lam <= 1.0 + 2e-6) break;
        }
    }
    apply_repair(z, n, s);
    double best_s = s;
    std::vector<double> best_z = z;

    // Stage 2: shrink the container by small steps, keeping only valid results.
    if (target_side < best_s - 1e-10) {
        double step = std::min(0.01 * best_s, best_s - target_side);
        if (step < 1e-9) step = 1e-9;
        while (elapsed_ms(t0) < time_ms) {
            double s_try = std::max(target_side, best_s - step);
            if (s_try >= best_s - 1e-12) break;
            std::vector<double> zt = best_z;
            rescale_to(zt, n, best_s, s_try);
            EvalResult rt = optimize_fixed(zt, n, s_try, max_iter, stop_viol, time_ms, t0);
            double lt = repair_lambda(zt, n, s_try);
            const double s_ok = std::isfinite(lt) ? lt * s_try : std::numeric_limits<double>::infinity();
            if (s_ok < best_s - 1e-11 && rt.max_pen < 1e-5) {
                apply_repair(zt, n, s_try);
                best_s = s_try;
                best_z.swap(zt);
                step *= 1.25;
                if (step > 0.03 * best_s) step = 0.03 * best_s;
                if (best_s <= target_side + 1e-10) break;
            } else {
                step *= 0.5;
                if (step < 1e-9 * std::max(1.0, best_s)) break;
            }
        }
    }

    for (int i = 0; i < n; ++i) {
        x[i] = best_z[3 * i];
        y[i] = best_z[3 * i + 1];
        t[i] = best_z[3 * i + 2];
    }
    if (out_side) *out_side = best_s;
    if (out_stats) {
        out_stats[0] = r.max_pen;
        out_stats[1] = r.max_bnd;
        out_stats[2] = total_iters;
    }
    return 1;
}

}  // extern "C"
