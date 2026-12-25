#include <RcppArmadillo.h>
#include <quadLik/gaussian/hermite.h>
#include <quadLik/gaussian/genz-keister-cache.h>

namespace {
namespace gaussian = quadLik::gaussian;

// Derivatives with respect to the linear predictor in residual SD units.
struct term {
    double logp, score, curvature, third;
};

term observation(double e, int censor, double log_sigma) {
    const double log_phi = -M_LN_SQRT_2PI - 0.5 * e * e;
    if (censor == 0)
        return {log_phi - log_sigma, e, -1, 0};
    if (censor == 2) return {0, 0, 0, 0}; // Outside the specified bounds.
    const double lp = R::pnorm(e, 0, 1, censor < 0, true);
    const double x = censor * e;
    if (x > 12) {
        // Laplace's continued fraction for the inverse Mills ratio,
        // x + 1/(x + 2/(x + ...)). Differentiate each denominator to
        // avoid cancellation in both the curvature and its derivative.
        double r = x, dr = 1, ddr = 0;
        for (int k = 12; k > 0; --k) {
            const double factor = k / (r * r);
            ddr = factor * (2 * dr * dr / r - ddr);
            dr = 1 - factor * dr;
            r = x + k / r;
        }
        return {lp, censor * r, -dr, censor * ddr};
    }
    const double s = censor * std::exp(log_phi - lp);
    const double h = s * (e - s);
    return {lp, s, h, h * (e - 2 * s) - s};
}

// One individual's conditional likelihood, integrated over a standard normal
// variate z. The random intercept is sd.eta * z, and a = sd.eta / sd.nu.
struct panel : quadLik::integrand {
    const double *residual;
    const int *censor, *counts, *slots;
    term *cache;
    term *mode_terms;
    const size_t n;
    const double a, log_sigma;
    double mode = 0, width = 1;
    mutable double offset = 0;

    panel(const double *r, const int *c, const int *counts, size_t count,
          double a, double log_sigma, const int *slots, term *cache, term *mode_terms)
        : residual(r), censor(c), counts(counts), slots(slots), cache(cache),
          mode_terms(mode_terms), n(count), a(a), log_sigma(log_sigma) {}

    size_t n_vars() const override { return 1; }
    size_t n_out() const override { return 3 * n + 3; }

    term at(size_t i, double z) const {
        return observation(residual[i] - a * z, censor[i], log_sigma);
    }

    // A slot identifies one response and design row across individuals.
    // The table lasts for just one evaluation at fixed parameter values.
    term node_term(size_t i, double z, size_t k, size_t count) const {
        // Odd-order adaptive rules include the mode itself.
        if (mode_terms && z == mode) return mode_terms[i];
        if (!slots || !slots[i]) return at(i, z);
        auto &t = cache[(slots[i] - 1) * count + k];
        if (std::isnan(t.logp)) t = at(i, z);
        return t;
    }

    // The log posterior is strictly concave. Keep the Newton steps inside
    // the bracket established by the signs of its derivative.
    bool adapt() {
        double left = R_NegInf, right = R_PosInf;
        for (int iter = 0; iter < 80; ++iter) {
            double g = -mode, information = 1;
            for (size_t i = 0; i < n; ++i) {
                mode_terms[i] = at(i, mode);
                const auto &t = mode_terms[i];
                g += counts[i] * a * t.score;
                information -= counts[i] * a * a * t.curvature;
            }
            if (!(information > 0) || !std::isfinite(g)) return false;
            const double step = g / information;
            if (std::abs(step) <= 1e-12 * (1 + std::abs(mode))) {
                width = 1 / std::sqrt(information);
                return width > 0;
            }
            if (g > 0) left = mode;
            else right = mode;
            mode += step;
            if (mode <= left || mode >= right) mode = (left + right) / 2;
        }
        return false;
    }

    void eval(const double *x, size_t count, double *out,
              quadLik::simple_mem_stack<double> &) const override {
        for (size_t k = 0; k < count; ++k) {
            const double z = mode + width * x[k];
            // Include the change of density before exponentiation.
            double lp = std::log(width) + (x[k] - z) * (x[k] + z) / 2;
            double dz = -z;
            for (size_t i = 0; i < n; ++i) {
                const auto t = node_term(i, z, k, count);
                // Only joint quantities use multiplicities. R expands each
                // observation score back to the original rows for maxLik.
                lp += counts[i] * t.logp;
                dz += counts[i] * a * t.score;
                const double e = residual[i] - a * z;
                double *scores = out + k + (3 + 3 * i) * count;
                scores[0] = t.score;
                scores[count] = e * t.score - (censor[i] == 0);
                scores[2 * count] = z * t.score;
            }
            out[k] = lp;
            out[k + count] = dz;
            out[k + 2 * count] = 1 / width + x[k] * dz;
        }

        // Both one-dimensional rules evaluate all nodes in one batch.
        // Shift the log likelihoods together, retaining signed GK weights.
        offset = *std::max_element(out, out + count);
        for (size_t k = 0; k < count; ++k)
            out[k] = std::exp(out[k] - offset);
        for (size_t j = 1; j < n_out(); ++j)
            for (size_t k = 0; k < count; ++k)
                out[k + j * count] *= out[k];
    }

    // Differentiate the finite rule, including the movement of its nodes.
    // Implicit differentiation of the mode equation gives dm. The width
    // is the inverse square root of the negative log posterior curvature.
    void adjust(double *result) const {
        double third = 0;
        for (size_t i = 0; i < n; ++i) third += counts[i] * mode_terms[i].third;
        for (size_t i = 0; i < n; ++i) {
            const auto &t = mode_terms[i];
            const double direction[] = {1, residual[i] - a * mode, mode};
            const double da[] = {0, -a, 1};
            for (size_t j = 0; j < 3; ++j) {
                const double dm = width * width *
                    (da[j] * t.score + a * t.curvature * direction[j]);
                const double dw = 0.5 * width * width * width *
                    (2 * a * da[j] * t.curvature +
                     a * a * (t.third * direction[j] + a * third * dm));
                result[3 + 3 * i + j] += result[1] * dm + result[2] * dw;
            }
        }
    }
};
} // namespace

// [[Rcpp::export]]
Rcpp::List pldv_integrate(Rcpp::NumericVector residual, Rcpp::IntegerVector censor,
                          Rcpp::IntegerVector counts, Rcpp::IntegerVector sizes,
                          Rcpp::IntegerVector slots, double sigma, double eta,
                          int order, int level, bool adaptive) {
    if (residual.size() != censor.size() || residual.size() != counts.size() ||
        order < 1 || level < 0 || level > 16)
        Rcpp::stop("Invalid panel or quadrature rule");
    const auto grid = level ? gaussian::cached_genz_keister(1, level) : nullptr;
    const auto gh = gaussian::hermite_rule(level ? 1 : order);
    quadLik::simple_mem_stack<double> workspace;
    std::vector<double> result;
    // Retain derivatives from the last Newton step for the adaptive score.
    std::vector<term> mode_terms;
    std::vector<term> cache;
    if (slots.size()) {
        if (adaptive || slots.size() != residual.size() ||
            *std::min_element(slots.begin(), slots.end()) < 0)
            Rcpp::stop("Invalid fixed quadrature slots");
        const size_t n_slots = *std::max_element(slots.begin(), slots.end());
        const size_t nodes = grid ? grid->n_points() : gh.n_nodes;
        if (n_slots > static_cast<size_t>(residual.size()) ||
            n_slots > cache.max_size() / nodes)
            Rcpp::stop("Invalid quadrature cache size");
        cache.resize(n_slots * nodes, term{R_NaN, 0, 0, 0});
    }
    Rcpp::NumericMatrix score(residual.size(), 3);
    double value = 0;
    R_xlen_t start = 0;
    for (int size : sizes) {
        if (size <= 0 || size > residual.size() - start || size > (INT_MAX - 3) / 3)
            Rcpp::stop("Invalid panel size");
        Rcpp::checkUserInterrupt();
        if (adaptive) mode_terms.resize(size);
        panel p(residual.begin() + start, censor.begin() + start, counts.begin() + start,
                size, eta / sigma, std::log(sigma), slots.size() ? slots.begin() + start : nullptr,
                cache.data(), adaptive ? mode_terms.data() : nullptr);
        if (adaptive && !p.adapt()) return Rcpp::List::create(NA_REAL);
        result.resize(p.n_out());
        if (grid) quadLik::integrate(result.data(), *grid, p, workspace);
        else quadLik::integrate(result.data(), gh, p, workspace);

        // A signed rule can yield a nonpositive integral. Reject this trial
        // parameter vector instead of changing the rule during optimization.
        if (!(result[0] > 0) || !std::isfinite(result[0]))
            return Rcpp::List::create(NA_REAL);
        value += p.offset + std::log(result[0]);
        if (adaptive) p.adjust(result.data());
        for (int i = 0; i < size; ++i)
            for (int j = 0; j < 3; ++j)
                score(start + i, j) = result[3 + 3 * i + j] / result[0] / sigma;
        start += size;
    }
    if (start != residual.size()) Rcpp::stop("Incomplete panel sizes");
    return Rcpp::List::create(value, score);
}
