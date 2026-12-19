#pragma once

#include "record_model.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <vector>

enum class PlQuality { invalid, flat, informative };

struct PlPattern {
    View token;
    PlQuality quality = PlQuality::invalid;
    std::size_t offset = 0;
    unsigned eligible = 0;
    int strong = -1;
};

class Likelihoods {
    static constexpr unsigned max_phred = 3300;
    std::vector<std::size_t> slots_;
    std::size_t genotypes_ = 0;
    std::vector<unsigned> phred_;
    std::vector<double> likelihoods_;
    std::vector<PlPattern> patterns_;

    static const std::array<double, max_phred + 1>& phred_factors() {
        static const auto factors = [] {
            std::array<double, max_phred + 1> out{};
            for (unsigned i = 0; i <= max_phred; ++i)
                out[i] = std::pow(10.0, -static_cast<double>(i) / 10);
            return out;
        }();
        return factors;
    }

    void parse(PlPattern& p) {
        const char* cursor = p.token.data();
        const char* end = cursor + p.token.size();
        unsigned smallest = std::numeric_limits<unsigned>::max();
        unsigned largest = 0;
        std::size_t best = 0;
        for (std::size_t g = 0; g < genotypes_; ++g) {
            unsigned value = 0;
            const auto parsed = std::from_chars(cursor, end, value);
            if (parsed.ec != std::errc() || value > 2147483647U)
                return;
            cursor = parsed.ptr;
            if (g + 1 == genotypes_) {
                if (cursor != end)
                    return;
            } else {
                if (cursor == end || *cursor != ',')
                    return;
                ++cursor;
            }
            phred_[g] = value;
            if (value < smallest) {
                smallest = value;
                best = g;
            }
            largest = std::max(largest, value);
        }
        if (smallest == largest) {
            p.quality = PlQuality::flat;
            return;
        }
        p.quality = PlQuality::informative;
        p.offset = likelihoods_.size();
        const auto& factors = phred_factors();
        double alternative = 0;
        for (std::size_t g = 0; g < genotypes_; ++g) {
            const double value = factors[std::min(phred_[g] - smallest, max_phred)];
            likelihoods_.push_back(value);
            if (g != best)
                alternative += value;
        }
        // Min-subtraction makes L_best = 1. This compares to q >= 0.99 without
        // subtracting a nearly unit value from the normalized total.
        if (alternative * 99 <= 1)
            p.strong = static_cast<int>(best);
    }

  public:
    void reset(std::size_t genotypes, std::size_t samples) {
        genotypes_ = genotypes;
        phred_.resize(genotypes);
        likelihoods_.clear();
        patterns_.clear();
        std::size_t count = 1;
        while (count < 2 * samples)
            count *= 2;
        slots_.assign(count, 0);
    }

    PlPattern& get(View token) {
        const auto mask = slots_.size() - 1;
        auto slot = std::hash<View>{}(token)&mask;
        while (slots_[slot]) {
            auto& match = patterns_[slots_[slot] - 1];
            if (match.token == token)
                return match;
            slot = (slot + 1) & mask;
        }
        slots_[slot] = patterns_.size() + 1;
        patterns_.push_back({token});
        PlPattern& added = patterns_.back();
        parse(added);
        return added;
    }

    std::size_t genotypes() const {
        return genotypes_;
    }
    const std::vector<PlPattern>& patterns() const {
        return patterns_;
    }
    const double* values(const PlPattern& p) const {
        return likelihoods_.data() + p.offset;
    }
};

class FrequencyFit {
    static constexpr double simplex_floor = 1e-14;
    static constexpr double max_gap = 1e-7;
    static constexpr double active_mass = 1e-8;
    static constexpr double rank_tolerance = 1e-10;
    // SQUAREM extrapolation is accepted only if it improves the two-step EM objective.
    static constexpr unsigned max_cycles = 48;
    struct Entry {
        const double* likelihood;
        double weight;
    };
    std::vector<Entry> entries_;
    std::vector<double> step_one_, step_two_, candidate_, gradient_;
    std::vector<unsigned> shared_best_;
    std::vector<std::size_t> face_, pivots_;
    std::vector<double> basis_, residual_;

    double evaluate(const std::vector<double>& f, std::vector<double>* em, double* gap) {
        double log_likelihood = 0;
        const std::size_t n = f.size();
        if (em)
            std::fill(gradient_.begin(), gradient_.end(), 0);
        for (const Entry& entry : entries_) {
            double predicted = 0;
            for (std::size_t g = 0; g < n; ++g)
                predicted += entry.likelihood[g] * f[g];
            log_likelihood += entry.weight * std::log(predicted);
            if (em) {
                const double scale = entry.weight / predicted;
                for (std::size_t g = 0; g < n; ++g)
                    gradient_[g] += entry.likelihood[g] * scale;
            }
        }
        if (em) {
            double total = 0;
            double max_gradient = 0;
            for (std::size_t g = 0; g < n; ++g) {
                (*em)[g] = std::max(simplex_floor, f[g] * gradient_[g]);
                total += (*em)[g];
                max_gradient = std::max(max_gradient, gradient_[g]);
            }
            for (double& value : *em)
                value /= total;
            // The tangent to the concave objective bounds the possible gain anywhere
            // in the simplex. Sum(f * gradient) is exactly one in this scaling.
            *gap = max_gradient - 1;
        }
        return log_likelihood;
    }

    bool add_rank_row() {
        const std::size_t width = face_.size();
        for (std::size_t k = 0; k < pivots_.size(); ++k) {
            const double multiplier = residual_[pivots_[k]];
            const double* basis = basis_.data() + k * width;
            for (std::size_t g = 0; g < width; ++g)
                residual_[g] -= multiplier * basis[g];
        }
        std::size_t pivot = 0;
        for (std::size_t g = 1; g < width; ++g)
            if (std::abs(residual_[g]) > std::abs(residual_[pivot]))
                pivot = g;
        const double scale = residual_[pivot];
        if (std::abs(scale) <= rank_tolerance)
            return false;
        double* destination = basis_.data() + pivots_.size() * width;
        for (std::size_t g = 0; g < width; ++g)
            destination[g] = residual_[g] / scale;
        pivots_.push_back(pivot);
        return true;
    }

    bool deficient_face(const std::vector<double>& f) {
        face_.clear();
        for (std::size_t g = 0; g < f.size(); ++g) {
            // Positive-mass components and boundary components with a near-zero
            // marginal penalty may exchange mass without changing the objective.
            if (f[g] > active_mass || gradient_[g] >= 1 - max_gap)
                face_.push_back(g);
        }
        const std::size_t width = face_.size();
        if (width < 2)
            return false;
        if (width > entries_.size() + 1)
            return true;
        pivots_.clear();
        basis_.resize(width * width);
        residual_.assign(width, 1.0); // The fitted frequencies must also sum to one.
        add_rank_row();
        for (const Entry& entry : entries_) {
            for (std::size_t g = 0; g < width; ++g)
                residual_[g] = entry.likelihood[face_[g]];
            if (add_rank_row() && pivots_.size() == width)
                return false;
        }
        return true;
    }

  public:
    // The returned objective is the equally weighted per-material likelihood. Exact
    // duplicate likelihood rows are evaluated once with their sample multiplicity.
    bool fit(const Likelihoods& likelihoods, unsigned eligible, std::vector<double>& f,
             std::vector<double>& soft, bool& nonunique) {
        const auto n = likelihoods.genotypes();
        f.assign(n, 0);
        soft.assign(n, 0);
        nonunique = false;
        if (eligible == 0)
            return false;

        entries_.clear();
        shared_best_.resize(n);
        std::iota(shared_best_.begin(), shared_best_.end(), 0U);
        for (const auto& p : likelihoods.patterns()) {
            if (p.eligible == 0)
                continue;
            const double* values = likelihoods.values(p);
            const double total = std::accumulate(values, values + n, 0.0);
            const double weight = static_cast<double>(p.eligible) / total;
            for (std::size_t g = 0; g < n; ++g)
                soft[g] += weight * values[g];
            entries_.push_back({values, static_cast<double>(p.eligible) / eligible});
            if (!shared_best_.empty()) {
                shared_best_.erase(std::remove_if(shared_best_.begin(), shared_best_.end(),
                                                  [values](unsigned g) { return values[g] != 1.0; }),
                                   shared_best_.end());
            }
        }
        if (!shared_best_.empty()) {
            // If a genotype maximizes every component independently, the maximum is
            // attained on the face consisting of the shared maxima. It needs no EM.
            nonunique = shared_best_.size() > 1;
            for (unsigned g : shared_best_)
                f[g] = 1.0 / shared_best_.size();
            return true;
        }

        f.assign(n, 1.0 / n);
        step_one_.resize(n);
        step_two_.resize(n);
        candidate_.resize(n);
        gradient_.resize(n);
        double gap = 0;
        for (unsigned cycle = 0; cycle < max_cycles; ++cycle) {
            evaluate(f, &step_one_, &gap);
            if (gap <= max_gap) {
                nonunique = deficient_face(f);
                return true;
            }
            evaluate(step_one_, &step_two_, &gap);
            if (gap <= max_gap) {
                f.swap(step_one_);
                nonunique = deficient_face(f);
                return true;
            }

            double r_square = 0, v_square = 0;
            for (std::size_t g = 0; g < n; ++g) {
                const double r = step_one_[g] - f[g];
                const double v = step_two_[g] - step_one_[g] - r;
                r_square += r * r;
                v_square += v * v;
            }
            const double distance = v_square > 0 ? std::min(64.0, std::sqrt(r_square / v_square)) : 1;
            if (distance > 1.1) {
                double sum = 0;
                for (std::size_t g = 0; g < n; ++g) {
                    const double r = step_one_[g] - f[g];
                    const double v = step_two_[g] - step_one_[g] - r;
                    candidate_[g] =
                        std::max(simplex_floor, f[g] + 2 * distance * r + distance * distance * v);
                    sum += candidate_[g];
                }
                for (double& value : candidate_)
                    value /= sum;
                if (evaluate(candidate_, nullptr, nullptr) >= evaluate(step_two_, nullptr, nullptr)) {
                    f.swap(candidate_);
                    continue;
                }
            }
            f.swap(step_two_);
        }
        evaluate(f, &step_one_, &gap);
        if (gap > max_gap)
            return false;
        nonunique = deficient_face(f);
        return true;
    }
};
