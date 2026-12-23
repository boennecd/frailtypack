// The longitudinal models already evaluate a log density in physical
// coordinates. Keep their censoring, link and marker calculations in Fortran.
// Handle failed decompositions via their return status in prepare().
#define ARMA_WARN_LEVEL 0
#define ARMA_DONT_USE_WRAPPER
#include <quadLik/gaussian/hermite.h>
#include <quadLik/gaussian/genz-keister-cache.h>
#include <R_ext/RS.h>

namespace {
using workspace = quadLik::simple_mem_stack<double>;
using log_density = double (*)(const double *);

struct longitudinal final : quadLik::integrand {
    log_density density;
    arma::vec mode;
    arma::mat scale;
    mutable double shift = 0;
    double log_jacobian = 0;
    bool fixed = false;

    longitudinal(int dim, log_density f) : density(f), mode(dim, arma::fill::zeros),
        scale(dim, dim, arma::fill::eye) {}

    size_t n_vars() const override { return mode.n_elem; }
    size_t n_out() const override { return 1; }

    // The marker model can be nonlinear. Differentiate its joint log
    // density locally, including the Gaussian prior, for each patient.
    void derivatives(arma::vec &score, arma::mat &precision) const {
        arma::vec x = mode;
        const arma::vec h = 5e-5 * (1 + arma::abs(mode));
        for (size_t j = 0; j < n_vars(); ++j) {
            x[j] = mode[j] + h[j];
            const double plus = density(x.memptr());
            x[j] = mode[j] - h[j];
            const double minus = density(x.memptr());
            x[j] = mode[j];
            score[j] = (plus - minus)/(2*h[j]);
            precision(j,j) = ((shift - plus) + (shift - minus))/(h[j]*h[j]);
            for (size_t i = 0; i < j; ++i) {
                double mixed = 0;
                for (int a : {-1,1}) {
                    x[i] = mode[i] + a*h[i];
                    for (int b : {-1,1}) {
                        x[j] = mode[j] + b*h[j];
                        mixed -= a*b*density(x.memptr());
                    }
                }
                x[i] = mode[i];
                x[j] = mode[j];
                precision(i,j) = precision(j,i) = mixed/(4*h[i]*h[j]);
            }
        }
    }

    bool prepare(bool adapt) {
        shift = density(mode.memptr());
        if (!std::isfinite(shift)) return false;
        if (!adapt) {
            fixed = true;
            scale *= std::sqrt(0.5);
            log_jacobian = -0.5*n_vars()*std::log(2.);
            return true;
        }
        arma::vec score(n_vars());
        arma::mat precision(n_vars(), n_vars());
        for (int it = 0; it < 50; ++it) {
            derivatives(score, precision);
            if (!score.is_finite() || !precision.is_finite()) return false;
            arma::mat upper;
            const bool positive = arma::chol(upper, precision);
            arma::vec step = score;
            if (positive) {
                if (!arma::inv(scale, arma::trimatu(upper))) return false;
                step = scale * (scale.t() * score);
                if (arma::dot(score, step) < 1e-11) {
                    log_jacobian = arma::accu(arma::log(scale.diag()));
                    return true;
                }
            }
            // Use an ascent direction until the curvature is positive.
            const double gain = arma::dot(score, step);
            double fraction = 1;
            for (;;) {
                arma::vec trial = mode + fraction*step;
                const double value = density(trial.memptr());
                if (std::isfinite(value) && (value >= shift + 1e-4*fraction*gain ||
                    (positive && gain < 1e-9 && value >= shift - 1e-12))) {
                    shift = value;
                    mode = trial;
                    break;
                }
                fraction *= 0.5;
                if (fraction < 1e-14) return false;
            }
        }
        return false;
    }

    void eval(const double *nodes, size_t n, double *out, workspace &) const override {
        double x[5];
        for (size_t i = 0; i < n; ++i) {
            double square = 0;
            for (size_t j = 0; j < n_vars(); ++j) {
                x[j] = mode[j];
                for (size_t k = j; k < n_vars(); ++k)
                    x[j] += scale(j,k)*nodes[k*n+i];
                square += nodes[j*n+i]*nodes[j*n+i];
            }
            out[i] = density(x) + 0.5*square;
        }
        // A fixed grid can be far from the posterior mode.
        if (fixed) shift = *std::max_element(out, out+n);
        for (size_t i = 0; i < n; ++i)
            out[i] = std::exp(out[i] - shift);
    }
};
} // namespace

extern "C" void F77_NAME(longigh)(const int *rule, const int *dim,
                                   log_density density, double *out) {
    // Invalid signed sums must reach the optimizer's invalid-trial check.
    *out = std::numeric_limits<double>::quiet_NaN();
    if (*dim < 1 || *dim > 5) return;
    try {
        namespace g = quadLik::gaussian;
        static thread_local workspace mem;
        workspace::scope rewind(mem);
        longitudinal model(*dim, density);
        if (!model.prepare(rule[2] != 0)) return;
        double result;
        if (rule[1]) {
            // One batch so all signed weights share the same shift. The
            // largest supported grid (5 dimensions, level 16) has 110647 points.
            auto grid = g::cached_genz_keister(*dim, rule[1], 131072);
            if (grid->n_points() > 131072) return;
            g::integrate_rule(&result, *grid, model, mem);
        } else
            g::integrate_rule(&result, g::hermite_rule(rule[0]), model, mem);
        if (result > 0 && std::isfinite(result))
            *out = std::log(result) + model.shift + model.log_jacobian +
                0.5*(*dim)*std::log(2*arma::datum::pi);
    } catch (...) {
        // Keep exceptions inside C++.
    }
}

// The Standard and Pseudo-adaptive longitudinal routines take physical
// Hermite nodes and weights with exp(-x^2) divided out.
extern "C" void F77_NAME(hermite100)(double *nodes, double *weights) {
    try {
        const auto rule = quadLik::gaussian::hermite_rule(100);
        for (int j = 0; j < 100; ++j) {
            nodes[j] = rule.nodes[j]*std::sqrt(0.5);
            weights[j] = rule.weights[j]*std::sqrt(arma::datum::pi)*
                std::exp(nodes[j]*nodes[j]);
        }
    } catch (...) {
        std::fill_n(nodes, 100, 0.);
        std::fill_n(weights, 100, std::numeric_limits<double>::quiet_NaN());
    }
}
