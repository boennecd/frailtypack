// Integrate the part of a cluster's log likelihood that depends on its
// Gaussian frailties. Each event process contributes d * eta - H * exp(eta).
#define ARMA_DONT_USE_WRAPPER
#include <quadLik/gaussian/hermite.h>
#include <quadLik/gaussian/genz-keister-cache.h>
#include <R_ext/RS.h>

namespace {
namespace gauss = quadLik::gaussian;
using workspace = quadLik::simple_mem_stack<double>;
constexpr double invalid = -std::numeric_limits<double>::infinity();

struct point {
    double x, y;
    double dot(point b) const { return x * b.x + y * b.y; }
};

// z = mode + A u for a standard normal quadrature point u.
// A is the inverse transpose of the Cholesky factor of the precision.
struct transform {
    point mode{0, 0};
    double a = 1, b = 0, c = 1, lower = 0;
    point apply(point u) const {
        return {mode.x + a*u.x + b*u.y, mode.y + lower*u.x + c*u.y};
    }
};

// Fixed physical nodes and loadings are common to all clusters in a
// likelihood evaluation. Cache only the most recent parameter vector.
struct fixed_scalar {
    int order = 0;
    double variance = 0, loading[3]{};
    std::vector<double> node, log_weight, relative[3], values;

    double integrate(int n, double var, const double *load,
                     const double *counts, const double *hazards) {
        if (n != order || var != variance) {
            const auto gh = gauss::hermite_rule(n);
            node.resize(n);
            values.resize(n);
            log_weight.resize(n);
            for (int i = 0; i < n; ++i) {
                node[i] = gh.nodes[i]*std::sqrt(0.5);
                log_weight[i] = std::log(gh.weights[i]) +
                    node[i]*node[i]*(1 - 0.5/var) - 0.5*std::log(2*var);
            }
            if (n != order)
                for (auto &v : relative) v.clear();
            order = n;
            variance = var;
        }
        double linear = 0;
        for (int j = 0; j < 3; ++j) {
            const double a = load[2*j];
            if (relative[j].empty() || loading[j] != a) {
                relative[j].resize(n);
                for (int i = 0; i < n; ++i)
                    relative[j][i] = std::exp(a*node[i]);
                loading[j] = a;
            }
            linear += counts[j]*a;
        }
        double peak = invalid;
        for (int i = 0; i < n; ++i) {
            double v = log_weight[i] + linear*node[i];
            for (int j = 0; j < 3; ++j)
                if (hazards[j] != 0) v -= hazards[j]*relative[j][i];
            values[i] = v;
            peak = std::max(peak, v);
        }
        double sum = 0;
        for (double v : values) sum += std::exp(v - peak);
        return sum > 0 ? peak + std::log(sum) : invalid;
    }
};

struct cluster final : quadLik::integrand {
    int dim, terms;
    point linear{0, 0}, loading[3];
    double risk[3];
    transform map;
    mutable double shift = 0;

    size_t n_vars() const override { return dim; }
    size_t n_out() const override { return 1; }

    double log_joint(point z) const {
        double value = linear.dot(z) - 0.5*z.dot(z);
        for (int j = 0; j < terms; ++j)
            value -= risk[j] * std::exp(loading[j].dot(z));
        return value;
    }

    // Work in whitened coordinates. The negative Hessian is I plus
    // positive semidefinite rank-one updates, even at zero variance.
    bool adapt() {
        point &z = map.mode;
        for (int it = 0; it < 80; ++it) {
            point score{linear.x - z.x, linear.y - z.y};
            double xx = 1, xy = 0, yy = 1;
            for (int j = 0; j < terms; ++j) {
                const auto v = loading[j];
                const double hazard = risk[j] * std::exp(v.dot(z));
                score.x -= hazard*v.x;
                score.y -= hazard*v.y;
                xx += hazard*v.x*v.x;
                xy += hazard*v.x*v.y;
                yy += hazard*v.y*v.y;
            }
            map.a = 1/std::sqrt(xx);
            map.c = 1/std::sqrt(yy - xy*xy/xx);
            map.b = -xy/xx * map.c;
            // Newton step A A' score. The unused second axis is identity.
            const double dy = map.b*score.x + map.c*score.y;
            point step{score.x/xx + map.b*dy, map.c*dy};
            const double gain = step.dot(score);
            if (!std::isfinite(gain) || gain < 0) return false;
            if (gain < 1e-24) return true;
            const double start = log_joint(z);
            double scale = 1;
            for (;;) {
                point trial{z.x + scale*step.x, z.y + scale*step.y};
                // Near the solution the change rounds to zero.
                if (gain < 1e-12 ||
                    log_joint(trial) >= start + 1e-4*scale*gain) {
                    z = trial;
                    break;
                }
                scale *= 0.5;
                if (scale < 1e-16) return false;
            }
        }
        return false;
    }

    // One batch per cluster. Remove the standard normal density supplied
    // by the rule and centre the exponent before summing signed weights.
    void eval(const double *nodes, size_t n, double *out, workspace &) const override {
        shift = invalid;
        for (size_t i = 0; i < n; ++i) {
            point u{nodes[i], dim == 2 ? nodes[n+i] : 0};
            out[i] = log_joint(map.apply(u)) + 0.5*u.dot(u);
            shift = std::max(shift, out[i]);
        }
        for (size_t i = 0; i < n; ++i)
            out[i] = std::exp(out[i] - shift);
    }

    double integrate(const int *rule, const double *cov, const double *load,
                     const double *counts, const double *hazards) {
        const int order = rule[0], level = rule[1];
        const bool adaptive = rule[2] != 0;
        dim = rule[3];
        if (dim < 1 || dim > 2 || order < 1 || order > 256 || level < 0 || level > 16)
            return invalid;
        for (int j = 0; j < 3; ++j)
            if (hazards[j] < 0) return invalid;
        if (!adaptive && !level && dim == 1) {
            static thread_local fixed_scalar cache;
            return cache.integrate(order, cov[0], load, counts, hazards);
        }
        // b = L z, L lower triangular. cov contains variances and correlation.
        const double s = std::sqrt(cov[0]);
        const double t = dim == 2 ? std::sqrt(cov[1]) : 1;
        const double rho = dim == 2 ? cov[2] : 0;
        const double l21 = t*rho, l22 = t*std::sqrt(1-rho*rho);
        terms = 0;
        for (int j = 0; j < 3; ++j) {
            point v{s*load[2*j] + l21*load[2*j+1], l22*load[2*j+1]};
            linear.x += counts[j]*v.x;
            linear.y += counts[j]*v.y;
            if (hazards[j] != 0) {
                risk[terms] = hazards[j];
                loading[terms++] = v;
            }
        }
        if (adaptive) {
            if (!adapt()) return invalid;
        } else if (!level) {
            // Historical fixed GH integrates on the physical frailty scale
            // with exp(-x^2) nodes. Transform u/sqrt(2) back through L.
            map.a = std::sqrt(0.5)/s;
            map.c = std::sqrt(0.5)/l22;
            map.lower = -l21*map.a/l22;
        }

        static thread_local workspace mem;
        workspace::scope rewind(mem);
        double value;
        if (level) {
            const auto grid = gauss::cached_genz_keister(dim, level, 1024);
            gauss::integrate_rule(&value, *grid, *this, mem);
        } else {
            const auto gh = gauss::hermite_rule(order);
            const size_t size = dim == 1 ? gh.n_nodes : gh.n_nodes*gh.n_nodes;
            gauss::integrate_rule(&value, gh, *this, mem, size + 1);
        }
        if (!(value > 0) || !std::isfinite(value)) return invalid;
        return std::log(value) + shift + std::log(map.a) + std::log(map.c);
    }
};
} // namespace

extern "C" void F77_NAME(frailtygh)(const int *rule, const double *cov,
    const double *load, const double *counts, const double *hazards, double *out) {
    // No C++ exception may unwind through the Fortran optimizer.
    try {
        *out = cluster{}.integrate(rule, cov, load, counts, hazards);
    } catch (...) {
        *out = invalid;
    }
}
