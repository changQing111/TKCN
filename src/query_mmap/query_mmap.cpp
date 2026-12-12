#include "kmc_file.h"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

std::string rc(std::string s) {
    std::reverse(s.begin(), s.end());
    for (char &c : s) {
        c = c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : 'C';
    }
    return s;
}

class CInspectableKmer : public CKmerAPI {
public:
    explicit CInspectableKmer(uint32 length = 0) : CKmerAPI(length) {}
    uint64 first_word() const { return kmer_data[0]; }
    uchar alignment() const { return byte_alignment; }
    uint32 signature(uint32 sig_len) { return get_signature(sig_len); }
};

class CSortedMmapKMCFile : public CKMCFile {
public:
    // Inspect the in-memory .kmc_pre LUT (zero .kmc_suf I/O) to obtain the
    // physical suffix-array start index for sorting lookups monotonically.
    // Returns false only when the bucket is guaranteed empty/out-of-bounds.
    bool GetSuffixStart(CInspectableKmer &kmer, int64 &index_start) const {
        if (is_opened != opened_for_RA || end_of_file) {
            return false;
        }
        uint64 pattern_prefix_value = kmer.first_word();
        uint32 pattern_offset =
            (sizeof(pattern_prefix_value) * 8) - (lut_prefix_length * 2) - (kmer.alignment() * 2);
        pattern_prefix_value = pattern_prefix_value >> pattern_offset;
        if (pattern_prefix_value >= prefix_file_buf_size) {
            return false;
        }
        int64 index_stop = -1;
        if (kmc_version == 0x200) {
            uint32 sig = kmer.signature(signature_len);
            uint32 bin_start_pos = signature_map[sig];
            bin_start_pos *= single_LUT_size;
            index_start = static_cast<int64>(*(prefix_file_buf + bin_start_pos + pattern_prefix_value));
            index_stop = static_cast<int64>(*(prefix_file_buf + bin_start_pos + pattern_prefix_value + 1)) - 1;
        } else if (kmc_version == 0) {
            index_start = static_cast<int64>(prefix_file_buf[pattern_prefix_value]);
            index_stop = static_cast<int64>(prefix_file_buf[pattern_prefix_value + 1]) - 1;
        } else {
            index_start = std::numeric_limits<int64>::max();
            return true;
        }
        return index_start <= index_stop && index_start < static_cast<int64>(total_kmers);
    }
};

struct QueryItem {
    std::string id;
    std::string seq;
    CInspectableKmer kmer;
    int64 suffix_start = std::numeric_limits<int64>::max();
    bool has_range = false;
    uint64 count = 0;
};

size_t parse_positive_threads(const std::string &val) {
    if (val.empty()) {
        throw std::runtime_error("Invalid --threads value: empty");
    }
    char *end = nullptr;
    long parsed = std::strtol(val.c_str(), &end, 10);
    if (!end || *end != '\0' || parsed < 1) {
        throw std::runtime_error("Invalid --threads value (must be >= 1): " + val);
    }
    return static_cast<size_t>(parsed);
}

} // namespace

int main(int argc, char **argv) {
    try {
        std::vector<std::string> positional;
        size_t num_threads = 1;
        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            if (arg == "-t" || arg == "--threads") {
                if (i + 1 >= argc) {
                    throw std::runtime_error("Missing value for " + arg);
                }
                num_threads = parse_positive_threads(argv[++i]);
            } else if (arg.rfind("--threads=", 0) == 0) {
                num_threads = parse_positive_threads(arg.substr(10));
            } else {
                positional.push_back(arg);
            }
        }
        if (positional.size() != 2) {
            throw std::runtime_error("Usage: query_mmap [-t|--threads N] DB_PREFIX markers.fa");
        }
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);

        CSortedMmapKMCFile db;
        if (!db.OpenForRA(positional[0])) {
            throw std::runtime_error("Cannot open database");
        }
        CKMCFileInfo info;
        if (!db.Info(info) || info.kmer_length == 0 || !info.both_strands || info.mode != 0) {
            throw std::runtime_error("Requires canonical occurrence KMC database");
        }
        const uint32 klen = info.kmer_length;

        std::ifstream in(positional[1]);
        if (!in) {
            throw std::runtime_error("Cannot open query FASTA");
        }

        std::vector<QueryItem> queries;
        std::set<std::string> seen;
        std::string line, id, seq;

        auto enqueue = [&]() {
            if (id.empty()) return;
            for (char &c : seq) {
                c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            }
            if (seq.size() != klen || seq.find_first_not_of("ACGT") != std::string::npos || !seen.insert(id).second) {
                throw std::runtime_error("Invalid marker: " + id);
            }
            std::string canonical = std::min(seq, rc(seq));
            queries.emplace_back();
            QueryItem &item = queries.back();
            item.id = id;
            item.seq = seq;
            item.kmer = CInspectableKmer(klen);
            if (!item.kmer.from_string(canonical)) {
                throw std::runtime_error("Cannot encode kmer: " + id);
            }
            int64 index_start = 0;
            if (db.GetSuffixStart(item.kmer, index_start)) {
                item.suffix_start = index_start;
                item.has_range = true;
            }
        };

        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') {
                enqueue();
                id = line.substr(1);
                id = id.substr(0, id.find_first_of(" \t"));
                seq.clear();
            } else {
                seq += line;
            }
        }
        enqueue();
        if (queries.empty()) {
            throw std::runtime_error("No queries");
        }

        // Sort lookups by physical .kmc_suf start index so page faults sweep
        // monotonically forward instead of jumping randomly across large files.
        std::vector<size_t> order;
        order.reserve(queries.size());
        for (size_t i = 0; i < queries.size(); ++i) {
            if (queries[i].has_range) {
                order.push_back(i);
            }
        }
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            if (queries[a].suffix_start != queries[b].suffix_start) {
                return queries[a].suffix_start < queries[b].suffix_start;
            }
            return a < b;
        });

        // CKMCFile::CheckKmer is read-only after OpenForRA; concurrent threads
        // dramatically increase I/O queue depth on network/distributed storage.
        const size_t active_threads = std::min(num_threads, order.size());
        if (active_threads <= 1) {
            for (size_t idx : order) {
                uint64 count = 0;
                if (!db.CheckKmer(queries[idx].kmer, count)) {
                    count = 0;
                }
                queries[idx].count = count;
            }
        } else {
            std::atomic<size_t> next_pos{0};
            auto worker = [&]() {
                while (true) {
                    size_t pos = next_pos.fetch_add(1, std::memory_order_relaxed);
                    if (pos >= order.size()) break;
                    size_t idx = order[pos];
                    uint64 count = 0;
                    if (!db.CheckKmer(queries[idx].kmer, count)) {
                        count = 0;
                    }
                    queries[idx].count = count;
                }
            };
            std::vector<std::thread> pool;
            pool.reserve(active_threads);
            for (size_t t = 0; t < active_threads; ++t) {
                pool.emplace_back(worker);
            }
            for (auto &th : pool) {
                th.join();
            }
        }

        // Emit results in original FASTA order for full backward compatibility.
        std::cout << "kmer_id\tsequence\tstored_count\tstored_min_count\tcounter_bytes\n";
        for (const auto &item : queries) {
            std::cout << item.id << '\t' << item.seq << '\t' << item.count
                      << '\t' << info.min_count << '\t' << info.counter_size << '\n';
        }
        db.Close();
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
