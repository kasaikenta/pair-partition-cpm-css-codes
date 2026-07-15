#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr int MAX_N = 4096;
constexpr int MAX_M = 1024;
constexpr int MAX_N_WORDS = (MAX_N + 63) / 64;
constexpr int MAX_M_WORDS = (MAX_M + 63) / 64;

template <std::size_t W>
struct Bits {
    std::array<std::uint64_t, W> a{};

    bool test(int i) const { return (a[i >> 6] >> (i & 63)) & 1ULL; }
    void set(int i) { a[i >> 6] |= 1ULL << (i & 63); }
    void clear(int i) { a[i >> 6] &= ~(1ULL << (i & 63)); }
    void xor_with(const Bits &b, int words) {
        for (int i = 0; i < words; ++i) a[i] ^= b.a[i];
    }
    void or_with(const Bits &b, int words) {
        for (int i = 0; i < words; ++i) a[i] |= b.a[i];
    }
    bool intersects(const Bits &b, int words) const {
        for (int i = 0; i < words; ++i) if (a[i] & b.a[i]) return true;
        return false;
    }
    bool zero(int words) const {
        for (int i = 0; i < words; ++i) if (a[i]) return false;
        return true;
    }
    int popcount(int words) const {
        int s = 0;
        for (int i = 0; i < words; ++i) s += __builtin_popcountll(a[i]);
        return s;
    }
    int first(int words) const {
        for (int i = 0; i < words; ++i) {
            if (a[i]) return 64 * i + __builtin_ctzll(a[i]);
        }
        return -1;
    }
    int highest(int words) const {
        for (int i = words - 1; i >= 0; --i) {
            if (a[i]) return 64 * i + 63 - __builtin_clzll(a[i]);
        }
        return -1;
    }
};

using Support = Bits<MAX_N_WORDS>;
using Syndrome = Bits<MAX_M_WORDS>;

struct CPMInstance {
    std::string name;
    int p = 0;
    int l = 0;
    int jx = 0;
    int jz = 0;
    std::vector<std::vector<int>> ex;
    std::vector<std::vector<int>> ez;
};

struct Options {
    std::string input;
    std::string output;
    std::string mode = "css";
    std::string side = "X";
    int max_weight = -1;
    int root_start = 0;
    int root_end = -1;
    int threads = 1;
    bool qc_reduce = true;
    bool stop_on_witness = true;
    bool quiet = false;
};

struct SearchStats {
    std::uint64_t states = 0;
    std::uint64_t branches = 0;
    std::uint64_t forced = 0;
    std::uint64_t weight_prunes = 0;
    std::uint64_t lower_bound_prunes = 0;
    std::uint64_t infeasible_prunes = 0;
    std::uint64_t kernel_circuits = 0;
    std::uint64_t stabilizer_circuits = 0;

    SearchStats &operator+=(const SearchStats &b) {
        states += b.states; branches += b.branches; forced += b.forced;
        weight_prunes += b.weight_prunes;
        lower_bound_prunes += b.lower_bound_prunes;
        infeasible_prunes += b.infeasible_prunes;
        kernel_circuits += b.kernel_circuits;
        stabilizer_circuits += b.stabilizer_circuits;
        return *this;
    }
};

struct RootResult {
    int root = -1;
    bool complete = false;
    bool found = false;
    Support witness;
    int witness_weight = 0;
    SearchStats stats;
    double elapsed = 0.0;
};

bool is_prime(int n) {
    if (n < 2) return false;
    for (int d = 2; 1LL * d * d <= n; ++d) if (n % d == 0) return false;
    return true;
}

CPMInstance read_instance(const std::string &path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open input: " + path);
    std::string magic;
    f >> magic;
    if (magic != "CPM_CSS_V1") throw std::runtime_error("expected CPM_CSS_V1");
    CPMInstance x;
    f >> x.name >> x.p >> x.l >> x.jx >> x.jz;
    if (!f || x.p <= 0 || x.l <= 0 || x.jx < 0 || x.jz < 0)
        throw std::runtime_error("invalid header");
    x.ex.assign(x.jx, std::vector<int>(x.l));
    x.ez.assign(x.jz, std::vector<int>(x.l));
    for (auto &row : x.ex) for (int &v : row) f >> v;
    for (auto &row : x.ez) for (int &v : row) f >> v;
    if (!f) throw std::runtime_error("truncated exponent arrays");
    for (const auto &row : x.ex) for (int v : row)
        if (v < 0 || v >= x.p) throw std::runtime_error("X exponent out of range");
    for (const auto &row : x.ez) for (int v : row)
        if (v < 0 || v >= x.p) throw std::runtime_error("Z exponent out of range");
    if (x.p * x.l > MAX_N || std::max(x.jx, x.jz) * x.p > MAX_M)
        throw std::runtime_error("instance exceeds compiled MAX_N or MAX_M");
    return x;
}

std::vector<std::vector<int>> lifted_rows(
    const std::vector<std::vector<int>> &e, int p, int l
) {
    std::vector<std::vector<int>> rows;
    rows.reserve(e.size() * p);
    for (const auto &block_row : e) {
        for (int a = 0; a < p; ++a) {
            std::vector<int> row;
            row.reserve(l);
            for (int t = 0; t < l; ++t) {
                int g = (a - block_row[t]) % p;
                if (g < 0) g += p;
                row.push_back(l * g + t);
            }
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

class SearchEngine {
public:
    SearchEngine(
        int n_, const std::vector<std::vector<int>> &checks_,
        const std::vector<std::vector<int>> &stabilizers_, int max_weight_,
        std::atomic<bool> &global_stop_
    ) : n(n_), max_weight(max_weight_), checks(checks_),
        stabilizers(stabilizers_), global_stop(global_stop_) {
        m = static_cast<int>(checks.size());
        n_words = (n + 63) / 64;
        m_words = (m + 63) / 64;
        col_masks.assign(n, Syndrome{});
        basis.assign(n, Support{});
        has_pivot.assign(n, 0);
        max_col_weight = 0;
        std::vector<int> degree(n, 0);
        for (int r = 0; r < m; ++r) {
            for (int v : checks[r]) {
                if (v < 0 || v >= n) throw std::runtime_error("column out of range");
                col_masks[v].set(r);
                ++degree[v];
            }
        }
        for (int d : degree) max_col_weight = std::max(max_col_weight, d);
        build_stabilizer_basis();
    }

    RootResult run_root(int root) {
        RootResult result;
        result.root = root;
        current = &result;
        auto t0 = std::chrono::steady_clock::now();
        Support support, forbidden;
        support.set(root);
        Syndrome syndrome = col_masks[root];
        dfs(root, support, forbidden, syndrome, 1);
        result.complete = !global_stop.load(std::memory_order_relaxed) || result.found;
        result.elapsed = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
        current = nullptr;
        return result;
    }

private:
    int n = 0, m = 0, n_words = 0, m_words = 0;
    int max_weight = 0, max_col_weight = 0;
    const std::vector<std::vector<int>> &checks;
    const std::vector<std::vector<int>> &stabilizers;
    std::vector<Syndrome> col_masks;
    // A full support vector is comparatively large.  Keep the elimination
    // basis on the heap: macOS worker threads have a small default stack.
    std::vector<Support> basis;
    std::vector<unsigned char> has_pivot;
    std::atomic<bool> &global_stop;
    RootResult *current = nullptr;

    void build_stabilizer_basis() {
        for (const auto &row : stabilizers) {
            Support x;
            for (int v : row) x.set(v);
            while (!x.zero(n_words)) {
                int p = x.highest(n_words);
                if (has_pivot[p]) x.xor_with(basis[p], n_words);
                else { basis[p] = x; has_pivot[p] = 1; break; }
            }
        }
    }

    bool in_stabilizer_span(Support x) const {
        while (!x.zero(n_words)) {
            int p = x.highest(n_words);
            if (!has_pivot[p]) return false;
            x.xor_with(basis[p], n_words);
        }
        return true;
    }

    std::vector<int> available_on_check(
        int check, int root, const Support &support, const Support &forbidden
    ) const {
        std::vector<int> out;
        for (int v : checks[check]) {
            if (v > root && !support.test(v) && !forbidden.test(v)) out.push_back(v);
        }
        return out;
    }

    struct BoundInfo {
        bool feasible = true;
        int lower = 0;
        int branch_check = -1;
        std::vector<int> branch_vars;
    };

    BoundInfo analyze(
        int root, const Support &support, const Support &forbidden,
        const Syndrome &syndrome
    ) const {
        BoundInfo info;
        int unsat = syndrome.popcount(m_words);
        if (unsat == 0) return info;
        info.lower = (unsat + std::max(1, max_col_weight) - 1) /
                     std::max(1, max_col_weight);

        struct CandidateSet { int check; std::vector<int> vars; };
        std::vector<CandidateSet> sets;
        sets.reserve(unsat);
        for (int wi = 0; wi < m_words; ++wi) {
            std::uint64_t z = syndrome.a[wi];
            while (z) {
                int b = __builtin_ctzll(z);
                int c = 64 * wi + b;
                z &= z - 1;
                if (c >= m) continue;
                auto vars = available_on_check(c, root, support, forbidden);
                if (vars.empty()) { info.feasible = false; return info; }
                if (info.branch_check < 0 || vars.size() < info.branch_vars.size()) {
                    info.branch_check = c;
                    info.branch_vars = vars;
                }
                sets.push_back({c, std::move(vars)});
            }
        }

        std::sort(sets.begin(), sets.end(), [](const auto &a, const auto &b) {
            return a.vars.size() < b.vars.size();
        });
        Support used;
        int packing = 0;
        for (const auto &s : sets) {
            bool disjoint = true;
            for (int v : s.vars) if (used.test(v)) { disjoint = false; break; }
            if (disjoint) {
                ++packing;
                for (int v : s.vars) used.set(v);
            }
        }
        info.lower = std::max(info.lower, packing);

        std::sort(info.branch_vars.begin(), info.branch_vars.end(), [&](int a, int b) {
            int sa = 0, sb = 0;
            for (int wi = 0; wi < m_words; ++wi) {
                sa += __builtin_popcountll(col_masks[a].a[wi] & syndrome.a[wi]);
                sb += __builtin_popcountll(col_masks[b].a[wi] & syndrome.a[wi]);
            }
            return sa != sb ? sa > sb : a < b;
        });
        return info;
    }

    void dfs(
        int root, Support support, Support forbidden,
        Syndrome syndrome, int weight
    ) {
        if (global_stop.load(std::memory_order_relaxed)) return;
        ++current->stats.states;

        if (syndrome.zero(m_words)) {
            ++current->stats.kernel_circuits;
            if (stabilizers.empty() || !in_stabilizer_span(support)) {
                current->found = true;
                current->witness = support;
                current->witness_weight = weight;
                global_stop.store(true, std::memory_order_relaxed);
            } else {
                ++current->stats.stabilizer_circuits;
            }
            // A minimum-weight non-stabilizer kernel vector contains no proper
            // nonzero kernel subset, so closed circuits need not be extended.
            return;
        }
        if (weight >= max_weight) { ++current->stats.weight_prunes; return; }

        BoundInfo info = analyze(root, support, forbidden, syndrome);
        if (!info.feasible) { ++current->stats.infeasible_prunes; return; }
        if (weight + info.lower > max_weight) {
            ++current->stats.lower_bound_prunes;
            return;
        }

        Support local_forbidden = forbidden;
        for (int v : info.branch_vars) {
            if (global_stop.load(std::memory_order_relaxed)) return;
            ++current->stats.branches;
            Support child_support = support;
            child_support.set(v);
            Syndrome child_syndrome = syndrome;
            child_syndrome.xor_with(col_masks[v], m_words);
            dfs(root, child_support, local_forbidden, child_syndrome, weight + 1);
            local_forbidden.set(v);
        }
    }
};

std::string json_escape(const std::string &s) {
    std::ostringstream o;
    for (char c : s) {
        if (c == '\\' || c == '"') o << '\\' << c;
        else if (c == '\n') o << "\\n";
        else o << c;
    }
    return o.str();
}

std::vector<int> support_list(const Support &s, int n) {
    std::vector<int> out;
    for (int i = 0; i < n; ++i) if (s.test(i)) out.push_back(i);
    return out;
}

void print_int_array(std::ostream &o, const std::vector<int> &v) {
    o << '[';
    for (std::size_t i = 0; i < v.size(); ++i) { if (i) o << ','; o << v[i]; }
    o << ']';
}

Options parse_options(int argc, char **argv) {
    Options o;
    auto value = [&](int &i) -> std::string {
        if (++i >= argc) throw std::runtime_error("missing option value");
        return argv[i];
    };
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--input") o.input = value(i);
        else if (a == "--output") o.output = value(i);
        else if (a == "--mode") o.mode = value(i);
        else if (a == "--side") o.side = value(i);
        else if (a == "--max-weight") o.max_weight = std::stoi(value(i));
        else if (a == "--root-start") o.root_start = std::stoi(value(i));
        else if (a == "--root-end") o.root_end = std::stoi(value(i));
        else if (a == "--threads") o.threads = std::stoi(value(i));
        else if (a == "--no-qc-reduce") o.qc_reduce = false;
        else if (a == "--no-stop") o.stop_on_witness = false;
        else if (a == "--quiet") o.quiet = true;
        else if (a == "--help") {
            std::cout << "Usage: cpm_distance --input FILE --mode css|classical "
                      << "--side X|Z --max-weight W [--root-start A --root-end B] "
                      << "[--threads T] [--no-qc-reduce] [--output FILE]\n";
            std::exit(0);
        } else throw std::runtime_error("unknown option: " + a);
    }
    if (o.input.empty() || o.max_weight < 1) throw std::runtime_error("--input and --max-weight are required");
    if (o.mode != "css" && o.mode != "classical") throw std::runtime_error("--mode must be css or classical");
    if (o.side != "X" && o.side != "Z") throw std::runtime_error("--side must be X or Z");
    o.threads = std::max(1, o.threads);
    return o;
}

} // namespace

int main(int argc, char **argv) {
    try {
        Options opt = parse_options(argc, argv);
        CPMInstance inst = read_instance(opt.input);
        int n = inst.p * inst.l;
        auto hx = lifted_rows(inst.ex, inst.p, inst.l);
        auto hz = lifted_rows(inst.ez, inst.p, inst.l);

        const std::vector<std::vector<int>> *checks = nullptr;
        const std::vector<std::vector<int>> *stabilizers = nullptr;
        static const std::vector<std::vector<int>> empty;
        if (opt.mode == "classical") {
            checks = (opt.side == "X") ? &hx : &hz;
            stabilizers = &empty;
        } else if (opt.side == "X") {
            checks = &hz; stabilizers = &hx;
        } else {
            checks = &hx; stabilizers = &hz;
        }

        int root_count = n;
        if (opt.qc_reduce) {
            if (!is_prime(inst.p) || opt.max_weight >= inst.p)
                throw std::runtime_error("QC root reduction requires prime P and max_weight < P; use --no-qc-reduce");
            root_count = inst.l;
        }
        int begin = std::max(0, opt.root_start);
        int end = opt.root_end < 0 ? root_count : std::min(root_count, opt.root_end);
        if (begin >= end) throw std::runtime_error("empty root range");

        // If every column of the selected check matrix has odd weight, then
        // 1^T H = 1^T and every kernel vector has even Hamming weight.  This
        // is detected from the actual instance; no fixed column weight is
        // assumed.  An odd requested cutoff can therefore be reduced by one.
        std::vector<int> check_degree(n, 0);
        for (const auto &row : *checks) for (int q : row) ++check_degree[q];
        bool kernel_even_weight = std::all_of(
            check_degree.begin(), check_degree.end(),
            [](int d) { return (d & 1) != 0; });
        int effective_max_weight = opt.max_weight;
        if (kernel_even_weight && (effective_max_weight & 1))
            --effective_max_weight;

        std::atomic<bool> global_stop{false};
        std::atomic<int> next_root{begin};
        std::mutex result_mutex;
        std::vector<RootResult> results;
        results.reserve(end - begin);
        auto all_started = std::chrono::steady_clock::now();

        int worker_count = std::min(opt.threads, end - begin);
        std::vector<std::thread> workers;
        for (int tid = 0; tid < worker_count; ++tid) {
            workers.emplace_back([&] {
                SearchEngine engine(n, *checks, *stabilizers, effective_max_weight, global_stop);
                while (true) {
                    if (opt.stop_on_witness && global_stop.load(std::memory_order_relaxed)) break;
                    int root = next_root.fetch_add(1);
                    if (root >= end) break;
                    RootResult rr = engine.run_root(root);
                    {
                        std::lock_guard<std::mutex> lock(result_mutex);
                        results.push_back(rr);
                        if (!opt.quiet) {
                            std::cerr << "root " << root << " states=" << rr.stats.states
                                      << " found=" << rr.found << " sec=" << rr.elapsed << "\n";
                        }
                    }
                    if (rr.found && opt.stop_on_witness) break;
                    if (!opt.stop_on_witness) global_stop.store(false);
                }
            });
        }
        for (auto &t : workers) t.join();
        std::sort(results.begin(), results.end(), [](const auto &a, const auto &b) { return a.root < b.root; });

        SearchStats total;
        bool found = false;
        RootResult witness;
        std::vector<int> completed;
        for (const auto &r : results) {
            total += r.stats;
            completed.push_back(r.root);
            if (r.found && !found) { found = true; witness = r; }
        }
        bool complete = !found && static_cast<int>(results.size()) == end - begin;
        double elapsed = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - all_started).count();

        std::ostringstream json;
        json << "{\n"
             << "  \"schema\": \"cpm-distance-certificate-v1\",\n"
             << "  \"instance\": \"" << json_escape(inst.name) << "\",\n"
             << "  \"mode\": \"" << opt.mode << "\",\n"
             << "  \"side\": \"" << opt.side << "\",\n"
             << "  \"n\": " << n << ",\n"
             << "  \"P\": " << inst.p << ",\n"
             << "  \"base_columns\": " << inst.l << ",\n"
             << "  \"check_rows\": " << checks->size() << ",\n"
             << "  \"stabilizer_rows\": " << stabilizers->size() << ",\n"
             << "  \"max_weight\": " << opt.max_weight << ",\n"
             << "  \"effective_max_weight\": " << effective_max_weight << ",\n"
             << "  \"kernel_even_weight\": " << (kernel_even_weight ? "true" : "false") << ",\n"
             << "  \"qc_root_reduction\": " << (opt.qc_reduce ? "true" : "false") << ",\n"
             << "  \"root_start\": " << begin << ",\n"
             << "  \"root_end\": " << end << ",\n"
             << "  \"completed_roots\": ";
        print_int_array(json, completed);
        json << ",\n  \"complete\": " << (complete ? "true" : "false")
             << ",\n  \"found\": " << (found ? "true" : "false") << ",\n"
             << "  \"witness\": ";
        if (found) {
            json << "{\"weight\":" << witness.witness_weight << ",\"support\":";
            print_int_array(json, support_list(witness.witness, n));
            json << "}";
        } else json << "null";
        json << ",\n  \"stats\": {"
             << "\"states\":" << total.states
             << ",\"branches\":" << total.branches
             << ",\"forced\":" << total.forced
             << ",\"weight_prunes\":" << total.weight_prunes
             << ",\"lower_bound_prunes\":" << total.lower_bound_prunes
             << ",\"infeasible_prunes\":" << total.infeasible_prunes
             << ",\"kernel_circuits\":" << total.kernel_circuits
             << ",\"stabilizer_circuits\":" << total.stabilizer_circuits
             << "},\n  \"elapsed_sec\": " << elapsed << "\n}\n";

        if (!opt.output.empty()) {
            std::ofstream out(opt.output);
            if (!out) throw std::runtime_error("cannot write output: " + opt.output);
            out << json.str();
        }
        std::cout << json.str();
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "cpm_distance: " << e.what() << "\n";
        return 2;
    }
}
