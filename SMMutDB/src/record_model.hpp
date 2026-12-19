#pragma once

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using View = std::string_view;
using Count = std::uint64_t;

void require(bool test, const char* message) {
    if (!test)
        throw std::runtime_error(message);
}

void split(View text, char delimiter, std::vector<View>& parts) {
    parts.clear();
    do {
        const auto cut = text.find(delimiter);
        parts.push_back(text.substr(0, cut));
        if (cut == View::npos)
            return;
        text.remove_prefix(cut + 1);
    } while (true);
}

bool number(View text, int& value) {
    if (text.empty())
        return false;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    return result.ec == std::errc() && result.ptr == text.data() + text.size() && value >= 0;
}

int to_position(View text) {
    int value;
    require(number(text, value) && value > 0, "invalid position");
    return value;
}

int genotype_index(int a, int b) {
    if (a > b)
        std::swap(a, b);
    return b * (b + 1) / 2 + a;
}

bool genotype(View g, int size, int& a, int& b) {
    if (g.size() == 3 && (g[1] == '/' || g[1] == '|')) {
        a = g[0] - '0';
        b = g[2] - '0';
        return a >= 0 && a <= 9 && b >= 0 && b <= 9 && a < size && b < size;
    }
    const auto sep = g.find_first_of("/|");
    return sep != View::npos && number(g.substr(0, sep), a) && number(g.substr(sep + 1), b) && a < size &&
           b < size;
}

bool dna(View bases) {
    return !bases.empty() && bases.find_first_not_of("ACGT") == View::npos;
}

int indel_length(View a, View b) {
    while (!a.empty() && !b.empty() && a.front() == b.front()) {
        a.remove_prefix(1);
        b.remove_prefix(1);
    }
    while (!a.empty() && !b.empty() && a.back() == b.back()) {
        a.remove_suffix(1);
        b.remove_suffix(1);
    }
    return a.empty() != b.empty() ? static_cast<int>(std::max(a.size(), b.size())) : 0;
}

int column(const std::vector<View>& names, View name) {
    const auto found = std::find(names.begin(), names.end(), name);
    return found == names.end() ? -1 : static_cast<int>(found - names.begin());
}

enum class Model { none, snp, short_hom, short_het, long_het, long_hom, combo };

struct RecordModel {
    std::vector<View> alleles, background;
    std::vector<bool> present, compatible;
    std::vector<int> background_indices;
    std::vector<Model> allele_model;
    bool pure_snp = false;

    void scan(View ref, View alt, View category, View bg) {
        split(alt, ',', alleles);
        alleles.insert(alleles.begin(), ref);
        const auto m = static_cast<int>(alleles.size());
        split(bg, ',', background);
        present.assign(m, false);
        compatible.assign(m * (m + 1) / 2, false);
        allele_model.assign(m, Model::none);
        background_indices.clear();
        bool heterozygous_background = false;
        for (const View text : background) {
            int a, b;
            require(genotype(text, m, a, b), "invalid working background genotype");
            const int index = genotype_index(a, b);
            require(!compatible[index], "duplicate background genotype");
            compatible[index] = present[a] = present[b] = true;
            background_indices.push_back(index);
            heterozygous_background |= a != b;
        }

        pure_snp = category == "PURE_SNP";
        if (pure_snp) {
            for (int a = 0; a < m; ++a)
                if (!present[a])
                    allele_model[a] = Model::snp;
            return;
        }
        if (category != "INDEL_REPRESENTATION")
            return;
        if (!std::all_of(alleles.begin(), alleles.end(), dna))
            return;
        // The classical indel channel requires two explicit alleles.
        if (m == 2 && !heterozygous_background) {
            const auto length = indel_length(alleles[0], alleles[1]);
            if (length >= 1 && length <= 15) {
                for (int a = 0; a < 2; ++a)
                    if (!present[a])
                        allele_model[a] = Model::short_hom;
                return;
            }
        }

        // The expanded scanner first rejects complex or duplicate REF/ALT representations.
        for (int a = 1; a < m; ++a) {
            if (indel_length(ref, alleles[a]) == 0)
                return;
            for (int b = 1; b < a; ++b)
                if (alleles[a] == alleles[b])
                    return;
        }
        for (int a = 0; a < m; ++a) {
            if (present[a])
                continue;
            int longest = 0;
            bool all_simple = true;
            for (int b = 0; b < m; ++b) {
                if (!present[b])
                    continue;
                const auto length = indel_length(alleles[a], alleles[b]);
                all_simple &= length > 0;
                longest = std::max(longest, length);
            }
            if (!all_simple || longest > 50 || longest == 0)
                continue;
            if (longest > 15)
                allele_model[a] = heterozygous_background ? Model::long_het : Model::long_hom;
            else if (heterozygous_background)
                allele_model[a] = Model::short_het;
        }
    }
};

enum class RecordType { snp, indel, mixed, star };
constexpr std::array<View, 4> record_names = {"PURE_SNP", "INDEL_REPRESENTATION", "MIXED", "STAR"};

RecordType record_type(View label) {
    const auto found = std::find(record_names.begin(), record_names.end(), label);
    require(found != record_names.end(), "unexpected record class");
    return static_cast<RecordType>(found - record_names.begin());
}

enum class OutsideReason {
    known_hom_ref,
    known_hom_alt,
    known_het_non_snp,
    novel_star_carried,
    novel_star_other_alleles,
    novel_mixed,
    indel_non_acgt,
    indel_ref_alt_not_simple,
    indel_duplicate_alt,
    // The last seven values are the union of positive reason bits
    // across the observed unseen allele(s) in a single GT.
    indel_target_not_simple_to_background,
    indel_target_gt50,
    indel_not_simple_and_gt50,
    indel_short_multi_allelic_hom_bg,
    indel_not_simple_and_short_multi_allelic_hom_bg,
    indel_gt50_and_short_multi_allelic_hom_bg,
    indel_all_three,
};
constexpr int indel_non_simple = 1, indel_gt50 = 2, indel_short_hom = 4;

struct ResidualModel {
    RecordType type;
    bool indel_ready = false;
    // Each record-level rejection is applied in this fixed order.
    // If no record-level rejection applies, assign a reason to each
    // observed unseen allele and take their set union for the slot.
    int indel_row_reason = -1;
    std::vector<int> unseen_reasons;

    void begin(View category) {
        type = record_type(category);
        indel_ready = false;
    }

    void prepare_indel(const RecordModel& model) {
        indel_ready = true;
        indel_row_reason = -1;
        if (!std::all_of(model.alleles.begin(), model.alleles.end(), dna)) {
            indel_row_reason = static_cast<int>(OutsideReason::indel_non_acgt);
            return;
        }
        const auto ref = model.alleles.front();
        for (size_t i = 1; i < model.alleles.size(); ++i) {
            if (indel_length(ref, model.alleles[i]) == 0) {
                indel_row_reason = static_cast<int>(OutsideReason::indel_ref_alt_not_simple);
                return;
            }
        }
        for (size_t i = 1; i < model.alleles.size(); ++i) {
            for (size_t j = 1; j < i; ++j) {
                if (model.alleles[i] == model.alleles[j]) {
                    indel_row_reason = static_cast<int>(OutsideReason::indel_duplicate_alt);
                    return;
                }
            }
        }

        unseen_reasons.assign(model.alleles.size(), 0);
        for (size_t i = 0; i < model.alleles.size(); ++i) {
            if (model.present[i] || model.allele_model[i] != Model::none)
                continue;
            int maximum = 0;
            bool all_simple = true;
            for (size_t j = 0; j < model.alleles.size(); ++j) {
                if (!model.present[j])
                    continue;
                const auto span = indel_length(model.alleles[i], model.alleles[j]);
                if (span == 0)
                    all_simple = false;
                maximum = std::max(maximum, span);
            }
            if (!all_simple) {
                unseen_reasons[i] = indel_non_simple;
            } else if (maximum > 50) {
                unseen_reasons[i] = indel_gt50;
            } else {
                require(maximum >= 1 && maximum <= 15 && model.alleles.size() > 2,
                        "short excluded indel does not meet expected scope conditions");
                for (const auto bg : model.background) {
                    int a, b;
                    require(genotype(bg, static_cast<int>(model.alleles.size()), a, b) && a == b,
                            "short excluded indel unexpectedly has a heterozygous background");
                }
                unseen_reasons[i] = indel_short_hom;
            }
        }
    }

    OutsideReason classify(const RecordModel& model, int a, int b) {
        if (model.present[a] && model.present[b]) {
            if (a == b)
                return a == 0 ? OutsideReason::known_hom_ref : OutsideReason::known_hom_alt;
            require(type != RecordType::snp,
                    "known heterozygote in pure-SNP row should have been nominated");
            return OutsideReason::known_het_non_snp;
        }
        if (type == RecordType::star) {
            return model.alleles[a] == "*" || model.alleles[b] == "*"
                       ? OutsideReason::novel_star_carried
                       : OutsideReason::novel_star_other_alleles;
        }
        if (type == RecordType::mixed)
            return OutsideReason::novel_mixed;
        require(type == RecordType::indel, "unseen pure-SNP allele should have been nominated");
        if (!indel_ready)
            prepare_indel(model);
        if (indel_row_reason >= 0)
            return static_cast<OutsideReason>(indel_row_reason);
        const auto mask = unseen_reasons[a] | unseen_reasons[b];
        require(mask != 0, "unseen allele has no recorded reason");
        return static_cast<OutsideReason>(
            static_cast<int>(OutsideReason::indel_target_not_simple_to_background) + mask - 1);
    }
};

struct VcfCalls {
    int gt = -1, dp = -1, ad = -1, pl = -1, ft = -1, needed = -1;
    std::string current;
    std::vector<View> format, fields;
    std::array<double, 1000> mass{};

    VcfCalls() {
        for (unsigned i = 0; i < mass.size(); ++i)
            mass[i] = std::pow(10.0, -0.1 * i);
    }

    void set_format(View raw) {
        if (current == raw)
            return;
        current = raw;
        split(current, ':', format);
        gt = column(format, "GT");
        dp = column(format, "DP");
        ad = column(format, "AD");
        pl = column(format, "PL");
        ft = column(format, "FT");
        needed = std::max({gt, dp, ad, pl, ft});
    }

    bool read_gt(View cell, int alleles, int& a, int& b) {
        if (gt < 0)
            return false;
        if (gt == 0) {
            if (cell.empty() || cell[0] == '.')
                return false;
            if (cell.size() >= 4 && cell[3] == ':')
                return genotype(cell.substr(0, 3), alleles, a, b);
            return genotype(cell.substr(0, cell.find(':')), alleles, a, b);
        }
        split(cell, ':', fields);
        return gt < static_cast<int>(fields.size()) && genotype(fields[gt], alleles, a, b);
    }
};
