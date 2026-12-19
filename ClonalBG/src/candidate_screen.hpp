#pragma once

#include "homozygote.hpp"
#include <utility>

struct IntakeOptions {
    double max_missing = 0.50;
    double p_bg = 0.99;
    unsigned min_samples = 5;
    unsigned min_groups = 3;
    int min_dp = 8;
    int min_ad = 2;
    int hom_dp = 20;
};

enum class State { pass, fail, unable };
struct Decision {
    State state;
    View reason;
};
constexpr Decision pass{State::pass, "pass"};
constexpr Decision fail(View reason) {
    return {State::fail, reason};
}
constexpr Decision unable(View reason) {
    return {State::unable, reason};
}

constexpr std::array<View, 3> state_names{"PASS", "FAIL_THRESHOLD", "UNABLE_TO_EVAL"};

struct Fields {
    std::vector<View> parts, values;
    std::vector<int> ad, pl;
    int dp = 0;

    Decision read(View cell, const VcfCalls& keys, size_t m, bool empty_ft_ok, int min_dp = 8) {
        if (keys.dp < 0 || keys.ad < 0 || keys.pl < 0)
            return unable("format_key_missing");
        split(cell, ':', parts);
        if (static_cast<size_t>(keys.needed) >= parts.size())
            return unable("sample_fields_missing");
        if (keys.ft >= 0) {
            const auto ft = parts[keys.ft];
            if (ft.empty() && !empty_ft_ok)
                return unable("empty_ft");
            if (ft != "." && ft != "PASS" && !ft.empty())
                return fail("ft_filtered");
        }
        if (!number(parts[keys.dp], dp))
            return unable("dp_invalid");
        if (dp < min_dp)
            return fail("dp_lt8");
        split(parts[keys.ad], ',', values);
        if (values.size() != m)
            return unable("ad_invalid");
        ad.resize(m);
        for (size_t i = 0; i < m; ++i)
            if (!number(values[i], ad[i]))
                return unable("ad_invalid");
        return pass;
    }

    Decision check_pl(const VcfCalls& keys, size_t m, const RecordModel* model, double p_bg = 0.99) {
        const size_t n = m * (m + 1) / 2;
        split(parts[keys.pl], ',', values);
        if (values.size() != n)
            return unable("pl_invalid");
        pl.resize(n);
        for (size_t i = 0; i < n; ++i)
            if (!number(values[i], pl[i]))
                return unable("pl_invalid");
        const auto extrema = std::minmax_element(pl.begin(), pl.end());
        const auto lo = extrema.first, hi = extrema.second;
        if (*lo == *hi)
            return unable("pl_flat");
        if (model) {
            const auto weight = [&](int x) {
                const auto delta = static_cast<size_t>(x - *lo);
                return delta < keys.mass.size() ? keys.mass[delta] : 0.0;
            };
            double total = 0, best = 0;
            for (const int value : pl)
                total += weight(value);
            for (const int index : model->background_indices)
                best = std::max(best, weight(pl[index]));
            if (best / total >= p_bg)
                return fail("bg_pl_high");
        }
        return pass;
    }
};

struct DeletionAllele {
    int index, first, last;
};

inline bool deletion_interval(int pos, View ref, View alt, int index, DeletionAllele& result) {
    if (alt.size() >= ref.size() || !dna(ref) || !dna(alt))
        return false;
    int prefix = 0;
    while (!ref.empty() && !alt.empty() && ref.front() == alt.front()) {
        ref.remove_prefix(1);
        alt.remove_prefix(1);
        ++prefix;
    }
    while (!ref.empty() && !alt.empty() && ref.back() == alt.back()) {
        ref.remove_suffix(1);
        alt.remove_suffix(1);
    }
    if (!alt.empty() || ref.empty())
        return false;
    result = {index, pos + prefix, pos + prefix + static_cast<int>(ref.size()) - 1};
    return true;
}

struct DeletionRow {
    int pos, max_end;
    std::string format, sample_cells;
    size_t allele_count;
    std::vector<DeletionAllele> events;
    std::vector<size_t> cell_starts;

    View cell(size_t sample) const {
        const size_t start = cell_starts[sample], end = cell_starts[sample + 1];
        return View(sample_cells).substr(start, end - start - 1);
    }
};

struct Deletions {
    std::vector<DeletionRow> active;
    std::vector<View> alleles;
    VcfCalls keys;
    Fields fields;
    int last_pos = 0;

    void on_row(int pos, View ref, View alt, View format, View samples, size_t sample_count) {
        if (pos != last_pos) {
            active.erase(std::remove_if(active.begin(), active.end(),
                                        [&](const DeletionRow& row) { return row.max_end < pos; }),
                         active.end());
            last_pos = pos;
        }
        if (ref.size() < 2)
            return;
        split(alt, ',', alleles);
        std::vector<DeletionAllele> events;
        int max_end = pos;
        for (size_t i = 0; i < alleles.size(); ++i) {
            DeletionAllele event{};
            if (!deletion_interval(pos, ref, alleles[i], static_cast<int>(i + 1), event) ||
                event.last <= pos)
                continue;
            max_end = std::max(max_end, event.last);
            events.push_back(event);
        }
        if (events.empty())
            return;
        DeletionRow row{
            pos, max_end, std::string(format), std::string(samples), alleles.size() + 1, std::move(events),
            {}};
        row.cell_starts.reserve(sample_count + 1);
        row.cell_starts.push_back(0);
        for (size_t at = 0; at < samples.size(); ++at)
            if (samples[at] == '\t')
                row.cell_starts.push_back(at + 1);
        require(row.cell_starts.size() == sample_count, "upstream VCF row has wrong sample count");
        row.cell_starts.push_back(samples.size() + 1);
        active.push_back(std::move(row));
    }

    Decision locate(int pos, size_t sample, const IntakeOptions& opt) {
        bool overlap = false, carried = false, matched = false;
        for (const DeletionRow& row : active) {
            if (row.pos >= pos)
                continue;
            if (std::none_of(row.events.begin(), row.events.end(),
                             [&](const DeletionAllele& x) { return x.first <= pos && pos <= x.last; }))
                continue;
            overlap = true;
            keys.set_format(row.format);
            const View cell = row.cell(sample);
            int a, b;
            if (!keys.read_gt(cell, static_cast<int>(row.allele_count), a, b))
                continue;
            for (const DeletionAllele& event : row.events) {
                if (event.first > pos || event.last < pos || (a != event.index && b != event.index))
                    continue;
                carried = true;
                if (fields.read(cell, keys, row.allele_count, false, opt.min_dp).state != State::pass ||
                    fields.ad[event.index] < opt.min_ad ||
                    fields.check_pl(keys, row.allele_count, nullptr, opt.p_bg).state != State::pass)
                    continue;
                if (matched)
                    return unable("upstream_deletion_multiple");
                matched = true;
            }
        }
        if (matched)
            return pass;
        if (carried)
            return unable("upstream_deletion_quality");
        if (overlap)
            return unable("upstream_deletion_not_carried");
        return unable("upstream_deletion_missing");
    }
};

struct Result {
    Decision decision = pass;
    std::array<int, 2> focus{{-1, -1}};
};

struct AlleleScreen {
    SnpHomozygote snp_hom;
    NonSnpRefHom non_snp_ref;
    Fields fields;
    std::vector<std::vector<int>> partners;
    std::vector<View> repr_stop;
    int star = -1;
    bool prepared = false;

    void begin(RecordType type, const RecordModel& model) {
        snp_hom.begin(type);
        non_snp_ref.begin(type);
        prepared = false;
        star = -1;
        if (type == RecordType::star) {
            const auto it = std::find(model.alleles.begin(), model.alleles.end(), "*");
            if (it != model.alleles.end())
                star = static_cast<int>(it - model.alleles.begin());
        }
    }

    void prepare(const RecordModel& model) {
        if (prepared)
            return;
        prepared = true;
        const int m = static_cast<int>(model.alleles.size());
        partners.resize(m);
        for (auto& set : partners)
            set.clear();
        repr_stop.assign(m, {});
        for (const View g : model.background) {
            int a, b;
            require(genotype(g, m, a, b), "invalid background when finding partners");
            if (a == b)
                continue;
            partners[a].push_back(b);
            partners[b].push_back(a);
        }
        for (auto& set : partners) {
            std::sort(set.begin(), set.end());
            set.erase(std::unique(set.begin(), set.end()), set.end());
        }
    }

    View retained_representation(const RecordModel& model, RecordType type, int focus) {
        if (!repr_stop[focus].empty())
            return repr_stop[focus];
        const auto focal = model.alleles[focus];
        if (!dna(focal))
            return repr_stop[focus] = "retained_sequence_ambiguous";
        if (std::count(model.alleles.begin(), model.alleles.end(), focal) != 1)
            return repr_stop[focus] = "duplicate_retained_sequence";
        for (const int idx : partners[focus]) {
            const auto other = model.alleles[idx];
            if (other == "*")
                return repr_stop[focus] = "star_partner";
            if (!dna(other))
                return repr_stop[focus] = "partner_sequence_ambiguous";
            if (std::count(model.alleles.begin(), model.alleles.end(), other) != 1)
                return repr_stop[focus] = "duplicate_partner_sequence";
            const auto [a, b] = trimmed_dimensions(focal, other);
            if (a > 0 && b > 0 && a != b)
                return repr_stop[focus] = "complex_partner";
            if (type == RecordType::indel && a == b)
                return repr_stop[focus] = "indel_partner_not_pure";
            if (std::max(a, b) > 50)
                return repr_stop[focus] = "partner_span_gt50";
        }
        return {};
    }

    Result reference(View cell, const VcfCalls& keys, const RecordModel& model, RecordType type,
                     const IntakeOptions& opt) {
        Result result;
        result.focus[0] = 0;
        if (type == RecordType::snp) {
            if (!snp_hom.ready)
                snp_hom.prepare(model);
            const size_t stage = snp_hom.screen_stage(model, keys, cell, 0, opt.min_dp, opt.hom_dp, opt.p_bg);
            constexpr std::array<Decision, 11> by_stage{unable("sample_fields_missing"),
                                                        fail("ft_filtered"),
                                                        unable("dp_lt8_or_invalid"),
                                                        unable("ad_invalid"),
                                                        unable("dp_lt20"),
                                                        fail("ref_ad_lt20"),
                                                        fail("partner_ad_gt1"),
                                                        unable("pl_invalid"),
                                                        unable("pl_flat"),
                                                        fail("bg_pl_high"),
                                                        pass};
            result.decision = by_stage[stage];
        } else {
            if (!non_snp_ref.ready)
                non_snp_ref.prepare(model);
            const auto outcome = non_snp_ref.screen(model, keys, cell, opt.min_dp, opt.hom_dp, opt.p_bg);
            if (outcome != Outcome::pass) {
                const auto info = non_snp_outcomes[static_cast<size_t>(outcome)];
                result.decision = info.assessable_failure ? fail(info.code) : unable(info.code);
            }
        }
        if (result.decision.state == State::pass)
            require(fields.read(cell, keys, model.alleles.size(), true, opt.min_dp).state == State::pass,
                    "inconsistent homozygote screen");
        return result;
    }

    Result alternative(View cell, const VcfCalls& keys, const RecordModel& model, RecordType type,
                       int focus, const IntakeOptions& opt) {
        Result result;
        result.focus[0] = focus;
        prepare(model);
        require(!partners[focus].empty(), "known ALT homozygote lacks a background partner");
        if (type == RecordType::snp) {
            if (!snp_hom.ready)
                snp_hom.prepare(model);
            const size_t stage = snp_hom.screen_stage(model, keys, cell, focus, opt.min_dp, opt.hom_dp, opt.p_bg);
            constexpr std::array<Decision, 11> by_stage{unable("sample_fields_missing"),
                                                        fail("ft_filtered"),
                                                        unable("dp_lt8_or_invalid"),
                                                        unable("ad_invalid"),
                                                        unable("dp_lt20"),
                                                        fail("focal_ad_lt20"),
                                                        fail("partner_ad_gt1"),
                                                        unable("pl_invalid"),
                                                        unable("pl_flat"),
                                                        fail("bg_pl_high"),
                                                        pass};
            result.decision = by_stage[stage];
            if (result.decision.state == State::pass)
                require(fields.read(cell, keys, model.alleles.size(), true, opt.min_dp).state == State::pass,
                        "inconsistent alternate-homozygote screen");
            return result;
        }
        if (const View stop = retained_representation(model, type, focus); !stop.empty()) {
            result.decision = unable(stop);
            return result;
        }
        result.decision = fields.read(cell, keys, model.alleles.size(), true, opt.min_dp);
        if (result.decision.state != State::pass)
            return result;
        if (fields.dp < opt.hom_dp)
            result.decision = fail("dp_lt20");
        else if (fields.ad[focus] < opt.hom_dp)
            result.decision = fail("focal_ad_lt20");
        else if (std::any_of(partners[focus].begin(), partners[focus].end(),
                             [&](int i) { return fields.ad[i] > 1; }))
            result.decision = fail("partner_ad_gt1");
        else
            result.decision = fields.check_pl(keys, model.alleles.size(), &model, opt.p_bg);
        return result;
    }

    Result novel(View cell, const VcfCalls& keys, const RecordModel& model, int a, int b, size_t which,
                 int pos, size_t sample, Deletions& deletions, const IntakeOptions& opt) {
        Result result;
        std::array<int, 2> candidates{{a, a == b ? -1 : b}};
        std::sort(candidates.begin(), candidates.end());
        bool have_target = false;
        for (const int target : candidates) {
            if (target < 0 || model.present[target] || target == star)
                continue;
            have_target = true;
        }
        if (!have_target) {
            result.decision = unable("no_nonstar_novel_allele");
            return result;
        }
        result.decision = fields.read(cell, keys, model.alleles.size(), false, opt.min_dp);
        if (result.decision.state != State::pass)
            return result;
        size_t emitted = 0, usable = 0;
        for (const int target : candidates) {
            if (target < 0 || model.present[target] || target == star)
                continue;
            const auto allele = model.alleles[target];
            if (!dna(allele) || std::count(model.alleles.begin(), model.alleles.end(), allele) != 1) {
                continue;
            }
            ++usable;
            if (fields.ad[target] < opt.min_ad)
                continue;
            result.focus[emitted++] = target;
        }
        if (emitted == 0) {
            result.decision = usable == 0 ? unable("novel_sequence_ambiguous") : fail("focus_ad_lt2");
            return result;
        }
        result.decision = fields.check_pl(keys, model.alleles.size(), which == 2 ? nullptr : &model, opt.p_bg);
        if (result.decision.state == State::pass && which == 2)
            result.decision = deletions.locate(pos, sample, opt);
        return result;
    }
};

inline bool remainder_pair(View target, View background, bool allow_snp) {
    const auto [a, b] = trimmed_dimensions(target, background);
    return ((a == 0) != (b == 0) && std::max(a, b) <= 50) || (allow_snp && a == 1 && b == 1);
}

struct RemainderScreen {
    Fields fields;

    Result evaluate(View cell, const VcfCalls& keys, const RecordModel& model, int a, int b,
                    OutsideReason reason, const IntakeOptions& opt) {
        Result result;
        const size_t m = model.alleles.size();
        if (reason == OutsideReason::indel_non_acgt || reason == OutsideReason::indel_duplicate_alt ||
            reason == OutsideReason::indel_all_three) {
            result.decision = unable("no_resolved_sequence_model");
            return result;
        }
        result.decision = fields.read(cell, keys, m, false, opt.min_dp);
        if (result.decision.state != State::pass)
            return result;
        if (fields.dp < opt.hom_dp) {
            result.decision = fail("dp_lt20");
            return result;
        }
        result.decision = fields.check_pl(keys, m, nullptr, opt.p_bg);
        if (result.decision.state != State::pass)
            return result;

        const bool combo = reason == OutsideReason::known_het_non_snp;
        if (combo || !model.present[a])
            result.focus[0] = a;
        if (a != b && (combo || !model.present[b])) {
            if (result.focus[0] < 0)
                result.focus[0] = b;
            else
                result.focus[1] = b;
        }
        require(result.focus[0] >= 0, "remainder slot lacks target allele");
        for (const int idx : result.focus) {
            if (idx >= 0 && fields.ad[idx] < opt.min_ad) {
                result.decision = fail("target_ad_lt2");
                return result;
            }
        }
        if (combo || reason == OutsideReason::indel_ref_alt_not_simple ||
            reason == OutsideReason::indel_target_not_simple_to_background) {
            result.decision = fields.check_pl(keys, m, &model, opt.p_bg);
            if (result.decision.state != State::pass)
                return result;
        }

        switch (reason) {
        case OutsideReason::indel_target_not_simple_to_background:
            result.decision = unable("target_background_complex_haplotype_pending");
            return result;
        case OutsideReason::indel_target_gt50:
            result.decision = unable("span_gt50_long_read_pending");
            return result;
        case OutsideReason::indel_not_simple_and_gt50:
            result.decision = unable("double_reason_complex_and_gt50_pending");
            return result;
        case OutsideReason::indel_not_simple_and_short_multi_allelic_hom_bg:
            result.decision = unable("double_reason_complex_and_multiallelic_pending");
            return result;
        case OutsideReason::indel_gt50_and_short_multi_allelic_hom_bg:
            result.decision = unable("double_reason_gt50_and_multiallelic_pending");
            return result;
        default:
            break;
        }
        const auto unique_explicit = [&](size_t i) {
            const auto allele = model.alleles[i];
            return dna(allele) && std::count(model.alleles.begin(), model.alleles.end(), allele) == 1;
        };
        if (combo) {
            if (!unique_explicit(a) || !unique_explicit(b))
                result.decision = unable("called_allele_not_unique_explicit_sequence");
            else if (!remainder_pair(model.alleles[a], model.alleles[b], true))
                result.decision = unable("two_called_alleles_outside_snp_single_gap_model");
            return result;
        }
        require(reason == OutsideReason::novel_mixed || reason == OutsideReason::indel_ref_alt_not_simple,
                "unhandled complex record class");
        if (reason == OutsideReason::indel_ref_alt_not_simple &&
            !std::all_of(model.alleles.begin(), model.alleles.end(), dna)) {
            result.decision = unable("record_has_non_acgt_allele");
            return result;
        }
        for (const int target : result.focus) {
            if (target < 0)
                continue;
            if (!unique_explicit(target)) {
                result.decision = unable("target_not_unique_explicit_sequence");
                return result;
            }
            for (size_t j = 0; j < m; ++j) {
                if (!model.present[j])
                    continue;
                if (!unique_explicit(j)) {
                    result.decision = unable("background_not_unique_explicit_sequence");
                    return result;
                }
                if (!remainder_pair(model.alleles[target], model.alleles[j],
                                    reason == OutsideReason::novel_mixed)) {
                    result.decision = unable("target_background_outside_supported_representation");
                    return result;
                }
            }
        }
        return result;
    }
};
