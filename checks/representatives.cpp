// A fresh election with the dimensions and split dependency law of Nunley.
// Only entries used by this election are drawn. No exponential-size tables.
// Compile and run with checks/representatives.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace {
constexpr int n = 100, p = 25, c = 5, edits = 4, m = 1 << edits;
using Bits = std::uint32_t;
using Traits = std::array<Bits, n>;
using Values = std::array<double, m>;
using Ballot = std::array<double, c>;
using Orders = std::array<double, p + 1>;
using People = std::array<Values, n>;
using Credits = std::array<Values, p + 1>;
using Overlap = std::array<Orders, c>;
using Nominations = std::array<int, c>;
constexpr Bits all = (1u << p) - 1;
int size_of(Bits set) { return __builtin_popcount(set); }

template <typename A> int best(const A &x) {
    return int(std::max_element(x.begin(), x.end()) - x.begin());
}

struct Random {
    std::mt19937_64 engine;
    explicit Random(std::uint64_t seed) : engine(seed) {}
    double unit() { return (engine() >> 11) * 0x1.0p-53; }
    int index(int d) {
        // Discard the small incomplete congruence block.
        std::uint64_t a;
        const auto cutoff = (std::uint64_t(0) - d) % d;
        do {
            a = engine();
        } while (a < cutoff);
        return int(a % d);
    }
    Bits subset(int count, int exclude) {
        int remaining = p - (exclude >= 0);
        const bool complement = count > remaining / 2;
        if (complement) count = remaining - count;
        Bits s = 0;
        for (int i = 0; count > 0; ++i) {
            if (i == exclude) continue;
            if (index(remaining) < count) {
                s |= Bits(1) << i;
                --count;
            }
            --remaining;
        }
        return complement ? s ^ (all ^ (exclude < 0 ? 0 : (1u << exclude))) : s;
    }
};

struct Table {
    Bits policy, traits;
};

// Relabel the edited positions as 0..3. Unedited public inputs are held fixed.
Table draw_table(int owner, int k, double alpha, Random &rng) {
    int cross = int(k * alpha);
    cross += rng.unit() < k * alpha - cross;
    const int j = owner % p;
    Bits own = rng.subset(k - cross, j) | (1u << j);
    Bits other = rng.subset(cross, -1);
    if (owner >= p) std::swap(own, other);
    assert(size_of(own) + size_of(other) == k + 1);
    return {own & (m - 1), other};
}

// Draw a full vector for a single personal pattern, copying entries for
// proposals identical on the policy inputs of this table.
Values draw_row(Bits mask, Random &rng) {
    Values v;
    for (int x = 0; x < m; ++x) {
        int j = x & mask;
        v[x] = j == x ? 2 * rng.unit() - 1 : v[j];
    }
    return v;
}

void add(Values &a, const Values &b) {
    for (int x = 0; x < m; ++x) a[x] += b[x];
}

// In the fitting sample use one person only. In the test sample also
// track that person's contribution from each order as a check on the formula.
Orders utilities(int k, double alpha, Random &rng, const Traits &traits,
                 People &u, bool fit) {
    Credits piece{};
    for (int owner = 0; owner < 2 * p; ++owner) {
        auto t = draw_table(owner, k, alpha, rng);
        if (!t.policy) continue;
        Values first = draw_row(t.policy, rng);
        add(piece[size_of(t.traits)], first);
        add(u[0], first);
        if (fit) continue;
        // Masking the observed traits implements the equality relation on
        // personal table inputs. At most 100 of 256 hash slots can be used.
        std::array<Bits, 256> keys;
        keys.fill(~0u);
        std::array<Values, 256> rows;
        for (int i = 0; i < n; ++i) {
            Bits key = traits[i] & t.traits;
            int slot = (key * 2654435761u) >> 24;
            while (keys[slot] != ~0u && keys[slot] != key) slot = (slot + 1) & 255;
            if (keys[slot] == ~0u) {
                keys[slot] = key;
                rows[slot] = i ? draw_row(t.policy, rng) : first;
            }
            if (i) add(u[i], rows[slot]);
        }
    }
    int winner = best(u[0]);
    Orders amounts{};
    for (int s = 0; s <= p; ++s) {
        // Subtract the mean on a uniform proposal to reduce variance.
        const auto &v = piece[s];
        amounts[s] = v[winner] - std::accumulate(v.begin(), v.end(), 0.) / m;
    }
    return amounts;
}

Overlap fractions(const std::array<std::array<int, c>, n> &matches) {
    // Average fraction of s-sets matched by each nominee.
    static const auto lookup = [] {
        std::array<Orders, p + 1> f{};
        for (int h = 0; h <= p; ++h) {
            f[h][0] = 1;
            for (int s = 1; s <= h; ++s)
                f[h][s] = f[h][s - 1] * (h - s + 1) / (p - s + 1);
        }
        return f;
    }();
    Overlap out{};
    for (int j = 0; j < c; ++j) {
        std::array<int, p + 1> counts{};
        for (const auto &row : matches) ++counts[row[j]];
        for (int h = 0; h <= p; ++h)
            if (counts[h])
                for (int s = 0; s <= h; ++s)
                    out[j][s] += counts[h] * lookup[h][s] / n;
    }
    return out;
}

double assess(const Orders &weights, const Orders &coverage) {
    return std::inner_product(weights.begin(), weights.end(), coverage.begin(), 0.);
}

struct Moment {
    double sum = 0, sum2 = 0;
    int count = 0;
    void add_observation(double x) {
        sum += x;
        sum2 += x * x;
        ++count;
    }
    double mean() const { return sum / count; }
    double se() const {
        return std::sqrt(std::max(0., sum2 / count - mean() * mean()) / (count - 1));
    }
};

template <typename A> double mean(const A &x) {
    return std::accumulate(x.begin(), x.end(), 0.) / x.size();
}

struct Experiment {
    int k;
    double alpha;
    Random rng;
    Orders weights{};
    std::array<Moment, p + 1> estimates{};
    Experiment(int degree, int quarter, std::uint64_t seed)
        : k(degree), alpha(quarter / 4.), rng(seed) {}

    void fit_scores(int trials) {
        for (int trial = 0; trial < trials; ++trial) {
            People u{};
            auto a = utilities(k, alpha, rng, Traits{}, u, true);
            for (int s = 0; s <= p; ++s) estimates[s].add_observation(a[s]);
        }
        for (int s = 0; s <= p; ++s) weights[s] = std::max(0., estimates[s].mean());
    }

    // Output a fixed set of paired comparisons. Nominees are people 0..4
    // by exchangeability. Self and constituency platforms use the same voters.
    auto election() {
        Traits traits;
        for (auto &t : traits) t = Bits(rng.engine()) & all;
        People u{};
        auto a = utilities(k, alpha, rng, traits, u, false);
        std::array<std::array<int, c>, n> matches;
        Nominations votes{}, split_votes{}, totals{}, randomized_votes{};
        std::array<Values, c> groups{}, randomized_groups{};
        Values welfare{};
        int tied = 0;
        for (int i = 0; i < n; ++i) {
            auto &h = matches[i];
            for (int j = 0; j < c; ++j) {
                h[j] = p - size_of(traits[i] ^ traits[j]);
                totals[j] += h[j];
            }
            const int f = best(h);
            const int copies = std::count(h.begin(), h.end(), h[f]);
            tied += copies > 1;
            int pick = rng.index(copies);
            for (int j = 0; j < c; ++j) {
                if (h[j] != h[f]) continue;
                split_votes[j] += 60 / copies; // exact fractional votes for c=5
                if (pick-- == 0) {
                    ++randomized_votes[j];
                    add(randomized_groups[j], u[i]);
                }
            }
            ++votes[f];
            add(groups[f], u[i]);
            add(welfare, u[i]);
        }
        const double baseline = mean(welfare);
        for (auto &x : welfare) x = (x - baseline) / n;
        const Overlap coverage = fractions(matches);
        Ballot self{}, delegate{}, randomized{}, prediction{}, test_scores{};
        for (int j = 0; j < c; ++j) {
            self[j] = welfare[best(u[j])];
            delegate[j] = votes[j] ? welfare[best(groups[j])] : self[j];
            randomized[j] = randomized_votes[j] ? welfare[best(randomized_groups[j])] : self[j];
            prediction[j] = assess(weights, coverage[j]);
            test_scores[j] = assess(a, coverage[j]);
        }
        int score = best(totals), plurality = best(votes);
        const double top = prediction[best(prediction)];
        int kernel = 0;
        while (prediction[kernel] < top - 1e-13) ++kernel;
        if (k == 1 && alpha > 0) assert(kernel == score);
        int split = best(split_votes), random_plurality = best(randomized_votes);
        // All differences are paired at the level of a fresh election.
        return std::array<double, 25>{
            welfare[best(welfare)], mean(self), self[best(self)],
            self[score], self[plurality], self[kernel], mean(test_scores),
            test_scores[kernel] - mean(test_scores),
            test_scores[kernel] - test_scores[score],
            test_scores[score] - test_scores[plurality],
            self[kernel] - test_scores[kernel], double(kernel != score),
            mean(delegate), delegate[best(delegate)], delegate[score],
            delegate[plurality], delegate[plurality] - delegate[score],
            delegate[plurality] - delegate[split], delegate[plurality] - self[plurality],
            randomized[random_plurality] - randomized[score],
            double(tied)/n, double(votes[plurality]), double(randomized_votes[random_plurality]),
            double(plurality != score), delegate[plurality] - mean(delegate)
        };
    }
};

const std::array<std::string,25> names = {
    "direct", "self_random", "self_policy", "self_identity_score",
    "self_plurality", "self_match", "formula_random", "formula_match_gain",
    "formula_match_minus_score", "formula_score_minus_plurality",
    "self_match_minus_formula", "match_score_disagree",
    "delegate_random", "delegate_policy", "delegate_identity_score",
    "delegate_plurality", "delegate_plurality_minus_score",
    "delegate_plurality_minus_split", "delegate_minus_self_plurality",
    "random_ties_delegate_plurality_minus_score", "nearest_tie_share",
    "largest_group", "random_ties_largest_group", "plurality_score_disagree",
    "delegate_plurality_gain"
};
} // namespace

int main(int argc, char **argv) {
    if (argc != 5) return 2;
    const int k = std::stoi(argv[1]), quarter = std::stoi(argv[2]);
    const int fit = std::stoi(argv[3]), trials = std::stoi(argv[4]);
    if (k < 0 || k >= p || quarter < 0 || quarter > 4 || fit < 2 || trials < 2) return 2;
    Experiment ex(k, quarter, 981717ull + k * 81173ull + quarter * 21523ull);
    ex.fit_scores(fit);
    std::array<Moment, names.size()> results{};
    for (int trial = 0; trial < trials; ++trial) {
        auto values = ex.election();
        for (std::size_t j = 0; j < values.size(); ++j) results[j].add_observation(values[j]);
    }
    std::cout << std::setprecision(15);
    auto emit = [&](const std::string &name, const Moment &stat) {
        std::cout << k << ',' << ex.alpha << ',' << name << ',' << stat.count
                  << ',' << stat.mean() << ',' << stat.se() << '\n';
    };
    for (int s = 0; s <= p; ++s)
        if (ex.estimates[s].sum2 > 0) emit("weight_" + std::to_string(s), ex.estimates[s]);
    for (std::size_t j = 0; j < names.size(); ++j) emit(names[j],results[j]);
}
