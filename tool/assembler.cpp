#include <algorithm>
#include <array>
#include <cerrno>
#include <cinttypes>
#include <cstdint>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

using std::string;
using std::uint64_t;

namespace {

constexpr uint64_t EMPTY = std::numeric_limits<uint64_t>::max();

std::array<unsigned char, 256> make_base_table() {
    std::array<unsigned char, 256> t{};
    t.fill(4);
    t[static_cast<unsigned char>('A')] = 0;
    t[static_cast<unsigned char>('a')] = 0;
    t[static_cast<unsigned char>('C')] = 1;
    t[static_cast<unsigned char>('c')] = 1;
    t[static_cast<unsigned char>('G')] = 2;
    t[static_cast<unsigned char>('g')] = 2;
    t[static_cast<unsigned char>('T')] = 3;
    t[static_cast<unsigned char>('t')] = 3;
    return t;
}

const std::array<unsigned char, 256> BASE = make_base_table();

uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

string shell_quote(const string& s) {
    string out = "'";
    for (char c : s) {
        if (c == '\'') {
            out += "'\\''";
        } else {
            out += c;
        }
    }
    out += "'";
    return out;
}

string dirname_of(const string& path) {
    std::filesystem::path p(path);
    auto parent = p.parent_path();
    return parent.empty() ? "." : parent.string();
}

string join_path(const string& dir, const string& rel) {
    std::filesystem::path p(rel);
    if (p.is_absolute()) return p.string();
    return (std::filesystem::path(dir) / p).string();
}

std::vector<string> split(const string& s, char sep) {
    std::vector<string> out;
    size_t start = 0;
    while (start <= s.size()) {
        size_t p = s.find(sep, start);
        if (p == string::npos) p = s.size();
        out.push_back(s.substr(start, p - start));
        start = p + 1;
        if (p == s.size()) break;
    }
    return out;
}

void strip_cr(string& s) {
    if (!s.empty() && s.back() == '\r') s.pop_back();
}

struct FastqRead {
    string name;
    string seq;
    string qual;
};

class FastqReader {
public:
    explicit FastqReader(const string& path) : path_(path) {
        if (path.size() >= 3 && path.substr(path.size() - 3) == ".gz") {
            string cmd = "gzip -dc -- " + shell_quote(path);
            pipe_ = popen(cmd.c_str(), "r");
            fh_ = pipe_;
        } else {
            fh_ = std::fopen(path.c_str(), "rb");
        }
        if (!fh_) {
            std::cerr << "could not open " << path << ": " << std::strerror(errno) << "\n";
            std::exit(2);
        }
        buf_.resize(1 << 20);
    }

    FastqReader(const FastqReader&) = delete;
    FastqReader& operator=(const FastqReader&) = delete;

    ~FastqReader() {
        if (pipe_) {
            pclose(pipe_);
        } else if (fh_) {
            std::fclose(fh_);
        }
    }

    bool next(FastqRead& r) {
        if (!read_line(r.name)) return false;
        if (!read_line(r.seq) || !read_line(scratch_) || !read_line(r.qual)) {
            std::cerr << "truncated FASTQ in " << path_ << "\n";
            std::exit(2);
        }
        return true;
    }

private:
    bool read_line(string& out) {
        out.clear();
        for (;;) {
            if (!std::fgets(buf_.data(), static_cast<int>(buf_.size()), fh_)) {
                return !out.empty();
            }
            size_t n = std::strlen(buf_.data());
            bool done = n > 0 && buf_[n - 1] == '\n';
            if (done) --n;
            out.append(buf_.data(), n);
            if (done) {
                strip_cr(out);
                return true;
            }
            if (buf_.size() < (1U << 24)) buf_.resize(buf_.size() * 2);
        }
    }

    string path_;
    FILE* fh_ = nullptr;
    FILE* pipe_ = nullptr;
    std::vector<char> buf_;
    string scratch_;
};

uint64_t revcomp(uint64_t x, int k) {
    uint64_t y = 0;
    for (int i = 0; i < k; ++i) {
        y = (y << 2) | (3ULL - (x & 3ULL));
        x >>= 2;
    }
    return y;
}

uint64_t canonical(uint64_t x, int k) {
    uint64_t y = revcomp(x, k);
    return x < y ? x : y;
}

char bits_base(uint64_t b) {
    static constexpr char map[4] = {'A', 'C', 'G', 'T'};
    return map[b & 3ULL];
}

string decode_kmer(uint64_t x, int k) {
    string s(k, 'A');
    for (int i = k - 1; i >= 0; --i) {
        s[i] = bits_base(x);
        x >>= 2;
    }
    return s;
}

void wrap_write(std::ofstream& out, const string& name, const string& seq) {
    if (seq.size() < 500) return;
    out << '>' << name << '\n';
    for (size_t i = 0; i < seq.size(); i += 80) {
        out.write(seq.data() + i, std::min<size_t>(80, seq.size() - i));
        out << '\n';
    }
}

class BitSeen {
public:
    explicit BitSeen(size_t pow2_bits) : mask_(pow2_bits - 1), words_(pow2_bits / 64, 0) {}

    bool test_and_set(uint64_t h) {
        size_t bit = h & mask_;
        uint64_t m = 1ULL << (bit & 63);
        uint64_t& w = words_[bit >> 6];
        bool old = (w & m) != 0;
        w |= m;
        return old;
    }

private:
    size_t mask_;
    std::vector<uint64_t> words_;
};

class KmerTable {
public:
    static constexpr size_t npos = std::numeric_limits<size_t>::max();

    explicit KmerTable(size_t initial_pow2) {
        init(1ULL << initial_pow2);
    }

    bool add(uint64_t key) {
        if ((used_ + used_ / 3) >= keys_.size()) {
            if (keys_.size() >= max_slots_) return false;
            rehash(keys_.size() * 2);
        }
        return place(key, 1);
    }

    bool contains(uint64_t key) const {
        size_t m = keys_.size() - 1;
        size_t i = mix64(key) & m;
        while (true) {
            uint64_t got = keys_[i];
            if (got == key) return true;
            if (got == EMPTY) return false;
            i = (i + 1) & m;
        }
    }

    uint16_t value(uint64_t key) const {
        size_t i = find_slot(key);
        return i == npos ? 0 : vals_[i];
    }

    size_t find_slot(uint64_t key) const {
        size_t m = keys_.size() - 1;
        size_t i = mix64(key) & m;
        while (true) {
            uint64_t got = keys_[i];
            if (got == key) return i;
            if (got == EMPTY) return npos;
            i = (i + 1) & m;
        }
    }

    const std::vector<uint64_t>& keys() const { return keys_; }
    const std::vector<std::uint32_t>& occupied_slots() const { return occupied_; }
    uint16_t value_at(size_t i) const { return vals_[i]; }
    size_t size() const { return used_; }

    void set_max_slots(size_t n) { max_slots_ = n; }

private:
    void init(size_t cap) {
        keys_.assign(cap, EMPTY);
        vals_.assign(cap, 0);
        occupied_.clear();
        used_ = 0;
    }

    bool place(uint64_t key, uint16_t add) {
        size_t m = keys_.size() - 1;
        size_t i = mix64(key) & m;
        while (true) {
            uint64_t& got = keys_[i];
            if (got == key) {
                if (vals_[i] < 65535) vals_[i] = std::min<int>(65535, vals_[i] + add);
                return true;
            }
            if (got == EMPTY) {
                got = key;
                vals_[i] = add;
                occupied_.push_back(static_cast<std::uint32_t>(i));
                ++used_;
                return true;
            }
            i = (i + 1) & m;
        }
    }

    void rehash(size_t cap) {
        std::vector<uint64_t> old_keys;
        std::vector<uint16_t> old_vals;
        old_keys.swap(keys_);
        old_vals.swap(vals_);
        init(cap);
        for (size_t i = 0; i < old_keys.size(); ++i) {
            if (old_keys[i] != EMPTY) place(old_keys[i], old_vals[i]);
        }
    }

    std::vector<uint64_t> keys_;
    std::vector<uint16_t> vals_;
    std::vector<std::uint32_t> occupied_;
    size_t used_ = 0;
    size_t max_slots_ = 1ULL << 29;
};

struct ManifestRow {
    string sample;
    string tech;
    std::vector<string> files;
};

std::vector<ManifestRow> read_manifest(const string& manifest) {
    std::ifstream in(manifest);
    if (!in) {
        std::cerr << "could not read manifest " << manifest << "\n";
        std::exit(2);
    }
    string dir = dirname_of(manifest);
    string line;
    if (!std::getline(in, line)) {
        std::cerr << "empty manifest\n";
        std::exit(2);
    }
    std::vector<ManifestRow> rows;
    while (std::getline(in, line)) {
        strip_cr(line);
        if (line.empty()) continue;
        auto f = split(line, '\t');
        if (f.size() < 3) continue;
        ManifestRow r;
        r.sample = f[0];
        r.tech = f[1];
        for (const string& rel : split(f[2], ',')) r.files.push_back(join_path(dir, rel));
        rows.push_back(r);
    }
    return rows;
}

class ShortAssembler {
public:
    explicit ShortAssembler(std::ofstream& out) : out_(out), kmers_(27), seen1_(1ULL << 29), seen2_(1ULL << 29) {
        kmers_.set_max_slots(1ULL << 29);
    }

    void add_file(const string& path) {
        files_.push_back(path);
        FastqReader fq(path);
        FastqRead r;
        uint64_t n = 0;
        while (fq.next(r)) {
            add_read(r.seq, r.qual);
            if ((++n & ((1U << 20) - 1)) == 0 && stopped_) break;
        }
    }

    void emit() {
        build_masks();
        edge_seen_.reserve(kmers_.size() / 2);
        uint64_t n = 0;
        const auto& keys = kmers_.keys();
        std::vector<size_t> solid_slots;
        solid_slots.reserve(kmers_.size());
        for (std::uint32_t i : kmers_.occupied_slots()) {
            if (solid_slot(i)) solid_slots.push_back(i);
        }
        for (size_t i : solid_slots) {
            uint64_t key = keys[i];
            if (!solid_slot(i) || used_.find(key) != used_.end()) continue;
            for (uint64_t ori : {key, revcomp(key, k_)}) {
                if (used_.find(canonical(ori, k_)) != used_.end()) continue;
                if (indegree(ori) == 1) continue;
                for (int b = 0; b < 4; ++b) {
                    uint64_t nxt = next_kmer(ori, b);
                    if (solid(nxt) && edge_seen_.find(edge_code(ori, nxt)) == edge_seen_.end()) {
                        string s = path_from(ori, nxt);
                        if (s.size() >= 500 && remember(s)) wrap_write(out_, "dbg_" + std::to_string(++n), s);
                    }
                }
            }
        }

        for (size_t i : solid_slots) {
            uint64_t key = keys[i];
            if (!solid_slot(i) || used_.find(key) != used_.end()) continue;
            uint64_t ori = indegree(key) == 1 && outdegree(key) == 1 ? key : revcomp(key, k_);
            if (indegree(ori) != 1 || outdegree(ori) != 1) continue;
            string s = cycle_from(ori);
            if (s.size() >= 500 && remember(s)) wrap_write(out_, "dbg_" + std::to_string(++n), s);
        }
        std::cerr << "solid_kmers\t" << kmers_.size() << "\n";
        std::cerr << "contigs\t" << n << "\n";
    }

private:
    void add_read(const string& seq, const string& qual) {
        uint64_t fw = 0, rv = 0;
        int valid = 0;
        const uint64_t mask = (1ULL << (2 * k_)) - 1;
        const int shift = 2 * (k_ - 1);
        for (size_t i = 0; i < seq.size(); ++i) {
            unsigned char b = BASE[static_cast<unsigned char>(seq[i])];
            if (b < 4 && (qual.empty() || (i < qual.size() && qual[i] >= char(33 + 15)))) {
                fw = ((fw << 2) | b) & mask;
                rv = (rv >> 2) | (uint64_t(3 - b) << shift);
                if (++valid >= k_) {
                    uint64_t key = fw < rv ? fw : rv;
                    uint64_t h = mix64(key);
                    bool old = seen1_.test_and_set(h);
                    old = seen2_.test_and_set(h >> 17) && old;
                    if (old && !kmers_.add(key)) {
                        stopped_ = true;
                        return;
                    }
                }
            } else {
                fw = rv = 0;
                valid = 0;
            }
        }
    }

    uint64_t next_kmer(uint64_t x, int b) const {
        return ((x << 2) | uint64_t(b)) & ((1ULL << (2 * k_)) - 1);
    }

    uint64_t prev_kmer(uint64_t x, int b) const {
        return (x >> 2) | (uint64_t(b) << (2 * (k_ - 1)));
    }

    bool solid_key(uint64_t key) const {
        size_t i = kmers_.find_slot(key);
        return i != KmerTable::npos && solid_slot(i);
    }

    bool solid(uint64_t oriented) const {
        return solid_key(canonical(oriented, k_));
    }

    bool solid_slot(size_t i) const {
        return kmers_.keys()[i] != EMPTY && kmers_.value_at(i) >= min_count_;
    }

    void build_masks() {
        const auto& keys = kmers_.keys();
        next0_.assign(keys.size(), 0);
        next1_.assign(keys.size(), 0);
        for (const string& path : files_) add_edges_file(path);
    }

    uint8_t outmask(uint64_t x) const {
        uint64_t key = canonical(x, k_);
        size_t i = kmers_.find_slot(key);
        if (i == KmerTable::npos) return 0;
        return x == kmers_.keys()[i] ? next0_[i] : next1_[i];
    }

    int outdegree(uint64_t x) const {
        return __builtin_popcount(static_cast<unsigned>(outmask(x)));
    }

    int indegree(uint64_t x) const {
        return outdegree(revcomp(x, k_));
    }

    int only_out(uint64_t x) const {
        uint8_t m = outmask(x);
        return m ? __builtin_ctz(static_cast<unsigned>(m)) : -1;
    }

    void add_edges_file(const string& path) {
        FastqReader fq(path);
        FastqRead r;
        while (fq.next(r)) add_read_edges(r.seq, r.qual);
    }

    void add_read_edges(const string& seq, const string& qual) {
        uint64_t fw = 0, rv = 0, prev = 0;
        int valid = 0;
        bool have_prev = false;
        const uint64_t mask = (1ULL << (2 * k_)) - 1;
        const int shift = 2 * (k_ - 1);
        for (size_t i = 0; i < seq.size(); ++i) {
            unsigned char b = BASE[static_cast<unsigned char>(seq[i])];
            if (b < 4 && (qual.empty() || (i < qual.size() && qual[i] >= char(33 + 15)))) {
                fw = ((fw << 2) | b) & mask;
                rv = (rv >> 2) | (uint64_t(3 - b) << shift);
                if (++valid >= k_) {
                    if (solid(fw)) {
                        if (have_prev) set_edge(prev, fw);
                        prev = fw;
                        have_prev = true;
                    } else {
                        have_prev = false;
                    }
                }
            } else {
                fw = rv = 0;
                valid = 0;
                have_prev = false;
            }
        }
    }

    void set_half_edge(uint64_t from, uint64_t to) {
        uint64_t key = canonical(from, k_);
        size_t i = kmers_.find_slot(key);
        if (i == KmerTable::npos) return;
        uint8_t bit = uint8_t(1U << (to & 3ULL));
        if (from == kmers_.keys()[i]) {
            next0_[i] |= bit;
        } else {
            next1_[i] |= bit;
        }
    }

    void set_edge(uint64_t from, uint64_t to) {
        set_half_edge(from, to);
        set_half_edge(revcomp(to, k_), revcomp(from, k_));
    }

    string path_from(uint64_t a, uint64_t b) {
        string s = decode_kmer(a, k_);
        uint64_t cur = b;
        uint64_t prev = a;
        std::unordered_set<uint64_t> local;
        local.insert(canonical(a, k_));
        used_.insert(canonical(a, k_));
        while (true) {
            edge_seen_.insert(edge_code(prev, cur));
            s.push_back(bits_base(cur));
            uint64_t ccur = canonical(cur, k_);
            if (used_.find(ccur) != used_.end()) break;
            if (!local.insert(ccur).second) break;
            used_.insert(ccur);
            if (indegree(cur) != 1 || outdegree(cur) != 1) break;
            int nb = only_out(cur);
            uint64_t nxt = next_kmer(cur, nb);
            if (canonical(nxt, k_) == canonical(a, k_)) break;
            prev = cur;
            cur = nxt;
            if (s.size() >= 60000) break;
        }
        return s;
    }

    string cycle_from(uint64_t start_key) {
        uint64_t start = start_key;
        uint64_t cur = start;
        string s = decode_kmer(cur, k_);
        do {
            used_.insert(canonical(cur, k_));
            int nb = only_out(cur);
            if (nb < 0) break;
            uint64_t nxt = next_kmer(cur, nb);
            edge_seen_.insert(edge_code(cur, nxt));
            cur = nxt;
            if (canonical(cur, k_) != canonical(start, k_)) s.push_back(bits_base(cur));
        } while (canonical(cur, k_) != canonical(start, k_) && s.size() < 60000);
        return s;
    }

    uint64_t edge_code(uint64_t a, uint64_t b) const {
        uint64_t f = mix64(a) ^ ((mix64(b) << 1) | (mix64(b) >> 63));
        uint64_t ra = revcomp(b, k_);
        uint64_t rb = revcomp(a, k_);
        uint64_t r = mix64(ra) ^ ((mix64(rb) << 1) | (mix64(rb) >> 63));
        return f < r ? f : r;
    }

    bool remember(const string& s) {
        uint64_t h1 = 1469598103934665603ULL;
        uint64_t h2 = 1469598103934665603ULL;
        for (char c : s) h1 = (h1 ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
        for (size_t i = s.size(); i-- > 0;) {
            unsigned char b = BASE[static_cast<unsigned char>(s[i])];
            char c = b < 4 ? bits_base(3 - b) : 'N';
            h2 = (h2 ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
        }
        uint64_t h = std::min(h1, h2);
        if (emitted_.find(h) != emitted_.end()) return false;
        emitted_.insert(h);
        return true;
    }

    static constexpr int k_ = 31;
    static constexpr uint16_t min_count_ = 2;
    std::ofstream& out_;
    KmerTable kmers_;
    BitSeen seen1_;
    BitSeen seen2_;
    bool stopped_ = false;
    std::unordered_set<uint64_t> used_;
    std::unordered_set<uint64_t> edge_seen_;
    std::unordered_set<uint64_t> emitted_;
    std::vector<uint8_t> next0_;
    std::vector<uint8_t> next1_;
    std::vector<string> files_;
};

class LongSelector {
public:
    explicit LongSelector(std::ofstream& out) : out_(out) {
        seen_.reserve(1 << 20);
    }

    void add_file(const string& path) {
        FastqReader fq(path);
        FastqRead r;
        while (fq.next(r)) consider(r.seq);
    }

private:
    void consider(const string& raw) {
        string seq;
        seq.reserve(raw.size());
        for (char c : raw) {
            unsigned char b = BASE[static_cast<unsigned char>(c)];
            if (b < 4) seq.push_back(bits_base(b));
        }
        if (seq.size() < 500) return;

        std::vector<uint64_t> sk;
        sketch(seq, sk);
        if (sk.empty()) return;
        size_t hits = 0;
        for (uint64_t h : sk) hits += seen_.find(h) != seen_.end();
        if (hits * 100 > sk.size() * 52) return;

        for (uint64_t h : sk) seen_.insert(h);
        wrap_write(out_, "read_" + std::to_string(++n_), seq);
    }

    void sketch(const string& seq, std::vector<uint64_t>& out) {
        uint64_t fw = 0, rv = 0;
        int valid = 0;
        const int k = 17;
        const uint64_t mask = (1ULL << (2 * k)) - 1;
        const int shift = 2 * (k - 1);
        for (char c : seq) {
            unsigned char b = BASE[static_cast<unsigned char>(c)];
            fw = ((fw << 2) | b) & mask;
            rv = (rv >> 2) | (uint64_t(3 - b) << shift);
            if (++valid >= k) {
                uint64_t key = std::min(fw, rv);
                uint64_t h = mix64(key);
                if ((h & 31ULL) == 0) out.push_back(h);
            }
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
    }

    std::ofstream& out_;
    std::unordered_set<uint64_t> seen_;
    uint64_t n_ = 0;
};

}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: run.sh <manifest.tsv> <out.fa> <threads>\n";
        return 2;
    }

    auto rows = read_manifest(argv[1]);
    std::ofstream out(argv[2]);
    if (!out) {
        std::cerr << "could not write " << argv[2] << "\n";
        return 2;
    }

    bool has_illumina = false;
    for (const auto& r : rows) has_illumina = has_illumina || r.tech == "illumina";

    if (has_illumina) {
        ShortAssembler assembler(out);
        for (const auto& r : rows) {
            if (r.tech != "illumina") continue;
            for (const string& f : r.files) assembler.add_file(f);
        }
        assembler.emit();
    } else {
        LongSelector selector(out);
        for (const auto& r : rows) {
            for (const string& f : r.files) selector.add_file(f);
        }
    }

    return 0;
}
