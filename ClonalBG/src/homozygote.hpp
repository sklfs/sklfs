#pragma once

#include "record_model.hpp"

struct SnpHomozygote {
    RecordType type;
    bool ready = false;
    std::array<unsigned, 4> partner_mask{};
    std::vector<View> fields, values;
    std::array<int, 4> ad{};
    std::array<int, 10> pl{};

    void begin(RecordType record_type) {
        type = record_type;
        ready = false;
    }

    void prepare(const RecordModel& model) {
        ready = true;
        partner_mask.fill(0);
        for (const auto item : model.background) {
            int a, b;
            require(genotype(item, static_cast<int>(model.alleles.size()), a, b),
                    "invalid working background");
            if (a == b)
                continue;
            if (type == RecordType::snp) {
                require(model.alleles.size() <= 4, "pure SNP should have at most four bases");
                partner_mask[a] |= 1u << b;
                partner_mask[b] |= 1u << a;
            }
        }
    }

    size_t screen_stage(const RecordModel& model, const VcfCalls& calls, View cell, int retained,
                        int min_dp = 8, int hom_dp = 20, double p_bg = 0.99) {
        const auto m = model.alleles.size();
        require(m <= 4 && calls.gt >= 0 && calls.dp >= 0 && calls.ad >= 0 && calls.pl >= 0,
                "SNP screen requires at most four alleles and GT, DP, AD, PL");
        require(partner_mask[retained] != 0,
                "outside known homozygote must have a background heterozygous partner");
        split(cell, ':', fields);
        if (static_cast<int>(fields.size()) <= calls.needed)
            return 0;
        if (calls.ft >= 0 && !fields[calls.ft].empty() && fields[calls.ft] != "." &&
            fields[calls.ft] != "PASS")
            return 1;
        int dp;
        if (!number(fields[calls.dp], dp) || dp < min_dp)
            return 2;
        split(fields[calls.ad], ',', values);
        if (values.size() != m)
            return 3;
        for (size_t i = 0; i < m; ++i)
            if (!number(values[i], ad[i]))
                return 3;
        if (dp < hom_dp)
            return 4;
        if (ad[retained] < hom_dp)
            return 5;
        for (size_t i = 0; i < m; ++i)
            if ((partner_mask[retained] & (1u << i)) && ad[i] > 1)
                return 6;
        const auto n = m * (m + 1) / 2;
        split(fields[calls.pl], ',', values);
        if (values.size() != n)
            return 7;
        int minimum = std::numeric_limits<int>::max(), maximum = -1;
        for (size_t i = 0; i < n; ++i) {
            if (!number(values[i], pl[i]))
                return 7;
            minimum = std::min(minimum, pl[i]);
            maximum = std::max(maximum, pl[i]);
        }
        if (minimum == maximum)
            return 8;
        const auto weight = [&](int x) {
            const auto delta = static_cast<size_t>(x - minimum);
            return delta < calls.mass.size() ? calls.mass[delta] : 0.;
        };
        double sum = 0, best = 0;
        for (size_t i = 0; i < n; ++i)
            sum += weight(pl[i]);
        for (const auto i : model.background_indices)
            best = std::max(best, weight(pl[i]));
        return best / sum >= p_bg ? 9 : 10;
    }
};

enum class Outcome {
    star_partner,
    ref_partner_ambiguous,
    other_alt_ambiguous,
    duplicate_allele,
    complex_partner,
    indel_partner_not_pure,
    partner_span_gt50,
    format_key_missing,
    sample_fields_missing,
    ft_filtered,
    dp_invalid,
    dp_lt8,
    ad_invalid,
    dp_lt20,
    informative_ad_lt20,
    ref_ad_lt20,
    partner_ad_gt1,
    pl_invalid,
    pl_flat,
    bg_pl_high,
    nonpartner_star_ad_gt1,
    other_alt_ad_gt1,
    both_other_alt_signals,
    pass
};
struct StopDefinition {
    View code;
    bool assessable_failure;
};
constexpr std::array<StopDefinition, 24> non_snp_outcomes = {{
    {"star_partner", false},
    {"ref_partner_ambiguous", false},
    {"other_alt_ambiguous", false},
    {"duplicate_allele", false},
    {"complex_partner", false},
    {"indel_partner_not_pure", false},
    {"partner_span_gt50", false},
    {"format_key_missing", false},
    {"sample_fields_missing", false},
    {"ft_filtered", false},
    {"dp_invalid", false},
    {"dp_lt8", false},
    {"ad_invalid", false},
    {"dp_lt20", false},
    {"informative_ad_lt20", false},
    {"ref_ad_lt20", true},
    {"partner_ad_gt1", true},
    {"pl_invalid", false},
    {"pl_flat", false},
    {"bg_pl_high", true},
    {"nonpartner_star_ad_gt1", true},
    {"other_alt_ad_gt1", true},
    {"both_other_alt_signals", true},
    {"pass", false},
}};

inline std::pair<size_t, size_t> trimmed_dimensions(View a, View b) {
    while (!a.empty() && !b.empty() && a.front() == b.front()) {
        a.remove_prefix(1);
        b.remove_prefix(1);
    }
    while (!a.empty() && !b.empty() && a.back() == b.back()) {
        a.remove_suffix(1);
        b.remove_suffix(1);
    }
    return {a.size(), b.size()};
}

struct NonSnpRefHom {
    RecordType type;
    bool ready = false;
    Outcome representation = Outcome::pass;
    std::vector<bool> partner;
    std::vector<std::string> allele_sequences;
    std::vector<View> fields, values;
    std::vector<int> ad, pl;

    void begin(RecordType row_type) {
        type = row_type;
        ready = false;
    }

    void prepare(const RecordModel& model) {
        ready = true;
        representation = Outcome::pass;
        const size_t m = model.alleles.size();
        require(!model.compatible[0] && model.present[0] && type != RecordType::snp,
                "non-SNP known REF homozygote outside expected input");
        partner.assign(m, false);
        for (const auto g : model.background) {
            int a, b;
            require(genotype(g, static_cast<int>(m), a, b), "invalid working background genotype");
            if (a == b)
                continue;
            if (a == 0)
                partner[b] = true;
            if (b == 0)
                partner[a] = true;
        }
        require(std::any_of(partner.begin(), partner.end(), [](bool x) { return x; }),
                "background REF has no partner");
        for (size_t i = 1; i < m; ++i) {
            if (partner[i] && model.alleles[i] == "*") {
                representation = Outcome::star_partner;
                return;
            }
        }
        allele_sequences.resize(m);
        for (size_t i = 0; i < m; ++i) {
            auto& seq = allele_sequences[i];
            seq.assign(model.alleles[i]);
            for (auto& ch : seq)
                if (ch >= 'a' && ch <= 'z')
                    ch = static_cast<char>(ch - 'a' + 'A');
        }
        if (!dna(allele_sequences[0])) {
            representation = Outcome::ref_partner_ambiguous;
            return;
        }
        for (size_t i = 1; i < m; ++i) {
            if (partner[i] && !dna(allele_sequences[i])) {
                representation = Outcome::ref_partner_ambiguous;
                return;
            }
        }
        for (size_t i = 1; i < m; ++i) {
            if (!partner[i] && !dna(allele_sequences[i]) &&
                !(type == RecordType::star && allele_sequences[i] == "*")) {
                representation = Outcome::other_alt_ambiguous;
                return;
            }
        }
        for (size_t i = 1; i < m; ++i) {
            for (size_t j = 0; j < i; ++j) {
                if (allele_sequences[i] == allele_sequences[j]) {
                    representation = Outcome::duplicate_allele;
                    return;
                }
            }
        }
        bool complex = false, equal_length = false, too_long = false;
        for (size_t i = 1; i < m; ++i) {
            if (!partner[i])
                continue;
            const auto [r, a] = trimmed_dimensions(allele_sequences[0], allele_sequences[i]);
            complex |= r > 0 && a > 0 && r != a;
            equal_length |= r == a;
            too_long |= std::max(r, a) > 50;
        }
        if (complex)
            representation = Outcome::complex_partner;
        else if (type == RecordType::indel && equal_length)
            representation = Outcome::indel_partner_not_pure;
        else if (too_long)
            representation = Outcome::partner_span_gt50;
    }

    Outcome screen(const RecordModel& model, const VcfCalls& calls, View cell,
                   int min_dp = 8, int hom_dp = 20, double p_bg = 0.99) {
        if (representation != Outcome::pass)
            return representation;
        if (calls.dp < 0 || calls.ad < 0 || calls.pl < 0)
            return Outcome::format_key_missing;
        split(cell, ':', fields);
        if (static_cast<int>(fields.size()) <= calls.needed)
            return Outcome::sample_fields_missing;
        if (calls.ft >= 0 && !fields[calls.ft].empty() && fields[calls.ft] != "." &&
            fields[calls.ft] != "PASS")
            return Outcome::ft_filtered;
        int dp;
        if (!number(fields[calls.dp], dp))
            return Outcome::dp_invalid;
        if (dp < min_dp)
            return Outcome::dp_lt8;

        const auto m = model.alleles.size();
        split(fields[calls.ad], ',', values);
        if (values.size() != m)
            return Outcome::ad_invalid;
        ad.resize(m);
        Count sum_ad = 0;
        for (size_t i = 0; i < m; ++i) {
            if (!number(values[i], ad[i]))
                return Outcome::ad_invalid;
            sum_ad += static_cast<Count>(ad[i]);
        }
        if (dp < hom_dp)
            return Outcome::dp_lt20;
        if (sum_ad < static_cast<Count>(hom_dp))
            return Outcome::informative_ad_lt20;
        if (ad[0] < hom_dp)
            return Outcome::ref_ad_lt20;
        for (size_t i = 1; i < m; ++i)
            if (partner[i] && ad[i] > 1)
                return Outcome::partner_ad_gt1;

        const auto n = m * (m + 1) / 2;
        split(fields[calls.pl], ',', values);
        if (values.size() != n)
            return Outcome::pl_invalid;
        pl.resize(n);
        int minimum = std::numeric_limits<int>::max(), maximum = -1;
        for (size_t i = 0; i < n; ++i) {
            if (!number(values[i], pl[i]))
                return Outcome::pl_invalid;
            minimum = std::min(minimum, pl[i]);
            maximum = std::max(maximum, pl[i]);
        }
        if (minimum == maximum)
            return Outcome::pl_flat;
        const auto weight = [&](int x) {
            const auto d = static_cast<size_t>(x - minimum);
            return d < calls.mass.size() ? calls.mass[d] : 0.;
        };
        double sum = 0, best = 0;
        for (const auto x : pl)
            sum += weight(x);
        for (const auto index : model.background_indices)
            best = std::max(best, weight(pl[index]));
        if (best / sum >= p_bg)
            return Outcome::bg_pl_high;

        bool star_signal = false, other_signal = false;
        for (size_t i = 1; i < m; ++i) {
            if (partner[i] || ad[i] <= 1)
                continue;
            if (allele_sequences[i] == "*")
                star_signal = true;
            else
                other_signal = true;
        }
        if (star_signal && other_signal)
            return Outcome::both_other_alt_signals;
        if (star_signal)
            return Outcome::nonpartner_star_ad_gt1;
        if (other_signal)
            return Outcome::other_alt_ad_gt1;
        return Outcome::pass;
    }
};
