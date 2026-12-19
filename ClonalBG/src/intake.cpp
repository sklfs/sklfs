#include "candidate_screen.hpp"
#include "likelihood.hpp"

#include <cstdlib>

struct Sample {
    std::string name, group;
    int group_index;
};

std::vector<Sample> read_samples(const char* path, const std::vector<View>& columns) {
    std::ifstream input(path);
    require(static_cast<bool>(input), "cannot open sample table");
    std::unordered_map<std::string, Sample> roster;
    std::unordered_map<std::string, int> groups;
    std::vector<View> fields;
    std::string line;
    require(static_cast<bool>(std::getline(input, line)), "sample table is empty");
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
    if (line.compare(0, 3, "\xEF\xBB\xBF") == 0)
        line.erase(0, 3);
    split(line, '\t', fields);
    int sample_col = column(fields, "sample");
    if (sample_col < 0)
        sample_col = column(fields, "sample_id");
    int group_col = column(fields, "mother_group");
    if (group_col < 0)
        group_col = column(fields, "group_id");
    const int role_col = column(fields, "role");
    const auto width = fields.size();
    require(sample_col >= 0 && group_col >= 0,
            "sample table needs sample_id/group_id or sample/mother_group[/role]");
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty())
            continue;
        split(line, '\t', fields);
        require(fields.size() == width, "invalid sample table row");
        Sample sample{std::string(fields[sample_col]), std::string(fields[group_col]), -1};
        require(!sample.name.empty() && sample.name != ".", "empty sample name");
        const View role = (role_col >= 0) ? fields[role_col] : View("derived");
        if (role == "derived") {
            require(!sample.group.empty() && sample.group != ".",
                    "missing group_id/mother_group for derived sample");
            sample.group_index =
                groups.emplace(sample.group, static_cast<int>(groups.size())).first->second;
        } else {
            require(role == "control", "role must be derived or control");
        }
        require(roster.emplace(sample.name, sample).second, "duplicate sample name in roster");
    }
    require(!groups.empty(), "no derived samples in sample table");
    const auto n = columns.size() - 9;
    require(n == roster.size(), "VCF and roster have different sample counts");
    std::vector<Sample> ordered;
    for (size_t i = 9; i < columns.size(); ++i) {
        auto found = roster.find(std::string(columns[i]));
        require(found != roster.end(), "unknown or duplicate VCF sample");
        ordered.push_back(found->second);
        roster.erase(found);
    }
    return ordered;
}

struct Background {
    Likelihoods likelihoods;
    FrequencyFit fit;
    std::vector<unsigned> members, support;
    std::vector<std::unordered_set<int>> groups;
    std::vector<View> fields;
    std::vector<double> frequency, soft;
    unsigned observed = 0, eligible = 0, strong = 0;

    void infer(const std::vector<View>& cells, const std::vector<Sample>& roster, VcfCalls& keys,
               int n_alleles, bool supported, const IntakeOptions& opt) {
        const auto states = static_cast<size_t>(n_alleles) * (n_alleles + 1) / 2;
        likelihoods.reset(states, roster.size(), opt.p_bg);
        support.assign(states, 0);
        groups.resize(states);
        for (auto& group : groups)
            group.clear();
        members.clear();
        observed = eligible = strong = 0;
        for (size_t i = 0; i < cells.size(); ++i) {
            if (roster[i].group_index < 0)
                continue;
            split(cells[i], ':', fields);
            int a, b, dp;
            if (keys.gt < 0 || keys.gt >= static_cast<int>(fields.size()) || keys.dp < 0 ||
                keys.dp >= static_cast<int>(fields.size()) || !genotype(fields[keys.gt], n_alleles, a, b) ||
                !number(fields[keys.dp], dp) || dp == 0)
                continue;
            ++observed;
            if (keys.ft >= 0 && keys.ft < static_cast<int>(fields.size()) && !fields[keys.ft].empty() &&
                fields[keys.ft] != "PASS" && fields[keys.ft] != ".")
                continue;
            if (keys.pl < 0 || keys.pl >= static_cast<int>(fields.size()) || fields[keys.pl] == ".")
                continue;
            auto& pattern = likelihoods.get(fields[keys.pl]);
            if (pattern.quality != PlQuality::informative)
                continue;
            ++eligible;
            ++pattern.eligible;
            if (pattern.strong >= 0) {
                ++strong;
                ++support[pattern.strong];
                groups[pattern.strong].insert(roster[i].group_index);
            }
        }
        if (!supported)
            return;
        for (size_t g = 0; g < states; ++g)
            if (support[g] >= opt.min_samples && groups[g].size() >= opt.min_groups)
                members.push_back(static_cast<unsigned>(g));
        if (members.size() <= 1)
            return;
        bool nonunique = false;
        if (fit.fit(likelihoods, eligible, frequency, soft, nonunique)) {
            std::stable_sort(members.begin(), members.end(),
                             [&](int a, int b) { return frequency[a] > frequency[b]; });
        }
    }
};

inline View category(const std::vector<View>& alleles) {
    const auto ref = alleles.front();
    bool single = ref.size() == 1 && dna(ref);
    bool all_bases = single, has_base = false, length_change = ref.size() != 1, star = false;
    std::unordered_set<View> seen{ref};
    bool duplicate = false;
    for (size_t i = 1; i < alleles.size(); ++i) {
        const auto alt = alleles[i];
        require(!alt.empty(), "empty alternate allele");
        require(alt != "." || alleles.size() == 2, "missing ALT in a list of alternate alleles");
        const bool base = alt.size() == 1 && dna(alt);
        has_base |= base;
        all_bases &= base;
        duplicate |= !seen.insert(alt).second;
        star |= alt == "*";
        length_change |= alt.size() > 1 && alt.front() != '<';
    }
    if (all_bases) {
        require(!duplicate, "duplicate SNP allele");
        return "PURE_SNP";
    }
    if (star)
        return "STAR";
    if (single && has_base)
        return "MIXED";
    if (length_change)
        return "INDEL_REPRESENTATION";
    return "OTHER_SYMBOLIC";
}

const std::array<View, 7> channels{".",
                                   "novel_snp",
                                   "simple_indel_hom_background_1_15",
                                   "haplo_indel_het_background_1_15",
                                   "haplo_indel_het_background_16_50",
                                   "haplo_indel_hom_background_16_50",
                                   "novel_combo"};
const std::array<View, 16> atomic_ids{"C01", "C02", "C03", "C04", "C05", "C06", "C07", "C08",
                                      "C09", "C10", "C11", "C12", "C13", "C14", "C15", "C16"};

struct TargetWriter {
    std::ostream& out;
    View chrom, ref, alt, background;
    int pos;
    bool include_nonpass;

    void write(const Sample& sample, View gt, View family, View atom, View channel, View target,
               Decision decision) const {
        if (decision.state != State::pass && !include_nonpass)
            return;
        out << sample.name << '\t' << sample.group << '\t' << chrom << '\t' << pos << '\t' << ref << '\t'
            << alt << '\t' << gt << '\t' << background << '\t' << family << '\t' << atom << '\t' << channel
            << '\t' << target << '\t' << state_names[static_cast<int>(decision.state)] << '\t'
            << decision.reason << '\n';
    }
};

class Intake {
    VcfCalls keys;
    Background bg;
    RecordModel model;
    ResidualModel residual;
    AlleleScreen priority;
    RemainderScreen remainder;
    Fields fields;
    Deletions deletions;
    std::vector<View> alleles, alternate, cells, fixed;
    std::vector<std::string> genotypes;
    std::unordered_set<std::string> finished_chroms, position_keys;
    std::string last_chrom;
    int last_pos = 0;
    size_t derived;
    const std::vector<Sample>& roster;
    bool include_nonpass;
    IntakeOptions opt;

    void route(const TargetWriter& writer, const Sample& sample, View cell, const std::string& gt, int a,
               int b, bool simple_bg, RecordType type, size_t sample_index) {
        const auto ma = model.allele_model[a], mb = model.allele_model[b];
        if (model.pure_snp && a != b && model.present[a] && model.present[b]) {
            const std::string pair = std::string(alleles[a]) + "," + std::string(alleles[b]);
            writer.write(sample, gt, "M6", "B31", "novel_combo", pair, pass);
            return;
        }
        if (ma != Model::none || mb != Model::none) {
            const auto mode = std::max(ma, mb);
            const bool snp = mode == Model::snp;
            const auto fam = snp ? (simple_bg ? "M1" : "M2") : (mode == Model::short_hom ? "M3" : "M4");
            const auto atom = snp ? "B11" : "B21";
            auto decision = fields.read(cell, keys, alleles.size(), snp || mode == Model::short_hom, opt.min_dp);
            if (decision.state == State::pass)
                decision = fields.check_pl(keys, alleles.size(), &model, opt.p_bg);
            bool any = false;
            if (decision.state == State::pass) {
                for (int target : {a, b == a ? -1 : b}) {
                    if (target >= 0 && model.allele_model[target] != Model::none &&
                        fields.ad[target] >= opt.min_ad) {
                        writer.write(sample, gt, fam, atom,
                                     channels[static_cast<int>(model.allele_model[target])],
                                     alleles[target], pass);
                        any = true;
                    }
                }
                if (!any)
                    decision = fail("target_ad_lt2");
            }
            if (!any)
                writer.write(sample, gt, fam, atom, channels[static_cast<int>(mode)], ".", decision);
            return;
        }
        const auto reason = residual.classify(model, a, b);
        const size_t index = static_cast<size_t>(reason);
        const View atom = atomic_ids.at(index);
        const View family = index < 2 ? "M7" : index == 2 ? "M6" : "M5";
        Result result;
        if (index <= 1 && type == RecordType::snp && keys.ad < 0) {
            result.decision = unable("format_key_missing");
        } else if (index == 0)
            result = priority.reference(cell, keys, model, type, opt);
        else if (index == 1)
            result = priority.alternative(cell, keys, model, type, a, opt);
        else if (index == 3 || index == 4 || index == 12) {
            const size_t branch = index == 3 ? 2 : index == 4 ? 3 : 4;
            result = priority.novel(cell, keys, model, a, b, branch, writer.pos, sample_index, deletions, opt);
        } else {
            result = remainder.evaluate(cell, keys, model, a, b, reason, opt);
        }
        if (result.decision.state != State::pass) {
            writer.write(sample, gt, family, atom, atom, ".", result.decision);
        } else {
            for (int t : result.focus)
                if (t >= 0)
                    writer.write(sample, gt, family, atom, atom, alleles[t], result.decision);
        }
    }

  public:
    Intake(const std::vector<Sample>& samples, bool all, const IntakeOptions& options)
        : roster(samples), include_nonpass(all), opt(options) {
        derived =
            std::count_if(roster.begin(), roster.end(), [](const Sample& s) { return s.group_index >= 0; });
    }

    void record(View row, std::ostream& background) {
        fixed.clear();
        for (int i = 0; i < 9; ++i) {
            const auto end = row.find('\t');
            require(end != View::npos, "VCF row lacks fixed or sample columns");
            fixed.push_back(row.substr(0, end));
            row.remove_prefix(end + 1);
        }
        split(row, '\t', cells);
        require(cells.size() == roster.size(), "wrong number of VCF sample fields");
        const auto chrom = fixed[0], ref = fixed[3], alt = fixed[4];
        const int pos = to_position(fixed[1]);
        if (chrom != last_chrom) {
            if (!last_chrom.empty())
                finished_chroms.insert(last_chrom);
            last_chrom = std::string(chrom);
            require(!finished_chroms.count(last_chrom), "VCF contigs are not contiguous");
            last_pos = 0;
            deletions.active.clear();
            deletions.last_pos = 0;
        }
        require(pos >= last_pos, "VCF not in coordinate order");
        if (pos != last_pos)
            position_keys.clear();
        require(position_keys.emplace(std::string(ref) + "\t" + std::string(alt)).second,
                "duplicate VCF record key (CHROM,POS,REF,ordered ALT)");
        last_pos = pos;
        split(alt, ',', alternate);
        alleles = {ref};
        alleles.insert(alleles.end(), alternate.begin(), alternate.end());
        const auto type_name = category(alleles);
        keys.set_format(fixed[8]);
        deletions.on_row(pos, ref, alt, fixed[8], row, roster.size());
        const bool supported =
            dna(ref) &&
            std::all_of(alternate.begin(), alternate.end(), [](View a) { return a == "*" || dna(a); }) &&
            type_name != "OTHER_SYMBOLIC";
        const int m = alt == "." ? 1 : static_cast<int>(alleles.size());
        require(static_cast<unsigned long long>(m) * (m + 1) / 2 <= std::numeric_limits<int>::max(),
                "too many diploid genotype states");
        bg.infer(cells, roster, keys, m, supported, opt);
        bool covered = false;
        if (std::abs(opt.max_missing - 0.50) < 1e-12) {
            covered = bg.observed * 2ULL >= derived;
        } else {
            covered = static_cast<double>(bg.observed) + 1e-12 >=
                      (1.0 - opt.max_missing) * static_cast<double>(derived);
        }
        genotypes.clear();
        for (int b = 0; b < m; ++b)
            for (int a = 0; a <= b; ++a)
                genotypes.push_back(std::to_string(a) + "/" + std::to_string(b));
        std::string backgrounds;
        for (auto g : bg.members) {
            if (!backgrounds.empty())
                backgrounds += ',';
            backgrounds += genotypes[g];
        }
        background << chrom << '\t' << pos << '\t' << ref << '\t' << alt << '\t' << type_name << '\t'
                   << (covered ? "PASS" : "LOW") << '\t' << bg.observed << '\t' << bg.eligible << '\t'
                   << bg.strong << '\t';
        if (!supported) {
            background << ".\t.\t.\n";
            return;
        }
        background << bg.members.size() << '\t' << (backgrounds.empty() ? "." : backgrounds) << '\t';
        bool any = false;
        for (size_t g = 0; g < bg.support.size(); ++g) {
            if (bg.support[g]) {
                if (any)
                    background << ',';
                background << genotypes[g] << ':' << bg.support[g] << ':' << bg.groups[g].size();
                any = true;
            }
        }
        if (!any)
            background << '.';
        background << '\n';
        if (!covered || backgrounds.empty())
            return;
        model.scan(ref, alt, type_name, backgrounds);
        residual.begin(type_name);
        const auto type = record_type(type_name);
        priority.begin(type, model);
        const bool simple_bg =
            bg.members.size() == 1 && std::count(model.present.begin(), model.present.end(), true) == 1;
        TargetWriter writer{std::cout, chrom, ref, alt, backgrounds, pos, include_nonpass};
        for (size_t i = 0; i < cells.size(); ++i) {
            if (roster[i].group_index < 0)
                continue;
            int a, b;
            if (!keys.read_gt(cells[i], m, a, b))
                continue;
            const int gt_index = genotype_index(a, b);
            if (model.compatible[gt_index])
                continue;
            if (a > b)
                std::swap(a, b);
            route(writer, roster[i], cells[i], genotypes[gt_index], a, b, simple_bg, type, i);
        }
    }
};

double parse_double(const char* s, const char* name) {
    char* end = nullptr;
    const double v = std::strtod(s, &end);
    require(end != s && *end == '\0' && std::isfinite(v), name);
    return v;
}

int parse_int(const char* s, const char* name) {
    int v = 0;
    require(number(View(s), v), name);
    return v;
}

int main(int argc, char** argv) try {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::vector<const char*> positional;
    IntakeOptions opt;
    for (int i = 1; i < argc; ++i) {
        const View arg(argv[i]);
        auto next_val = [&](const char* flag) -> const char* {
            require(i + 1 < argc, flag);
            return argv[++i];
        };
        if (arg == "--max-missing") {
            opt.max_missing = parse_double(next_val("missing value for --max-missing"), "invalid --max-missing");
            require(opt.max_missing >= 0.0 && opt.max_missing < 1.0, "--max-missing must be in [0, 1)");
        } else if (arg == "--p-bg") {
            opt.p_bg = parse_double(next_val("missing value for --p-bg"), "invalid --p-bg");
            require(opt.p_bg > 0.5 && opt.p_bg < 1.0, "--p-bg must be in (0.5, 1)");
        } else if (arg == "--min-samples") {
            opt.min_samples = static_cast<unsigned>(parse_int(next_val("missing value for --min-samples"), "invalid --min-samples"));
            require(opt.min_samples >= 1, "--min-samples must be >= 1");
        } else if (arg == "--min-groups") {
            opt.min_groups = static_cast<unsigned>(parse_int(next_val("missing value for --min-groups"), "invalid --min-groups"));
            require(opt.min_groups >= 1, "--min-groups must be >= 1");
        } else if (arg == "--min-dp") {
            opt.min_dp = parse_int(next_val("missing value for --min-dp"), "invalid --min-dp");
            require(opt.min_dp >= 1, "--min-dp must be >= 1");
        } else if (arg == "--min-ad") {
            opt.min_ad = parse_int(next_val("missing value for --min-ad"), "invalid --min-ad");
            require(opt.min_ad >= 1, "--min-ad must be >= 1");
        } else if (arg == "--hom-dp") {
            opt.hom_dp = parse_int(next_val("missing value for --hom-dp"), "invalid --hom-dp");
            require(opt.hom_dp >= 1, "--hom-dp must be >= 1");
        } else {
            positional.push_back(argv[i]);
        }
    }
    require(positional.size() == 3,
            "usage: clonalbg-intake [options] SAMPLES.tsv BACKGROUND.tsv passed|all < cohort.vcf");
    const View mode = positional[2];
    require(mode == "passed" || mode == "all", "mode must be passed or all");
    std::string line;
    std::vector<View> header;
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.rfind("##", 0) == 0)
            continue;
        split(line, '\t', header);
        break;
    }
    const std::array<View, 9> fixed_fields{"#CHROM", "POS",    "ID",   "REF",   "ALT",
                                           "QUAL",   "FILTER", "INFO", "FORMAT"};
    require(header.size() > 9 && std::equal(fixed_fields.begin(), fixed_fields.end(), header.begin()),
            "expected joint VCF header with diploid sample columns");
    auto roster = read_samples(positional[0], header);
    std::ofstream bg(positional[1]);
    require(static_cast<bool>(bg), "cannot write background TSV");
    bg << "#CHROM\tPOS\tREF\tALT\tRECORD_TYPE\tSITE_COVERAGE\tN_OBS\tN_ELIGIBLE\tN_STRONG\tK\tBACKGROUND_"
          "GT\tSUPPORT_COUNTS\n";
    std::cout << "sample\tmother_group\tchrom\tpos\tref\talt\tgt\tbackground_"
                 "gt\tfamily\tmodel\tchannel\ttarget\tvcf_gate\treason\n";
    Intake intake(roster, mode == "all", opt);
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty())
            continue;
        try {
            intake.record(line, bg);
        } catch (const std::exception& error) {
            std::cerr << "VCF " << View(line).substr(0, line.find('\t', line.find('\t') + 1)) << ": ";
            throw;
        }
    }
    require(std::cin.eof() && !std::cin.bad(), "failed reading VCF input");
    bg.close();
    std::cout.flush();
    require(bg.good() && std::cout.good(), "failed writing TSV output");
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
