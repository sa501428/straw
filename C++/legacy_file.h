#pragma once
// A v6-v9 file, opened once.
//
// The functions in straw.h open their file again for every query. A viewer that keeps a file open
// can use File instead: it holds on to the header, the footer's indexes and recent blocks, and
// fetches what a view needs in as few round trips as possible. Expected curves and the block lists
// of levels that nothing has asked for are left in the file. C++14.
#include "byte_ranges.h"
#include "legacy_norm_index.h"
#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <future>
#include <list>
#include <set>
#include <thread>
#include <tuple>
#include <utility>
#include <zlib.h>
#include <zstd.h>
namespace straw_legacy {
using straw_file::Bytes;
using straw_file::Range;
using straw_file::Ranges;

struct EndOfData {};
[[noreturn]] inline void corrupt(const std::string &what) {
    throw StrawException(StrawErrorCode::CorruptFile, what);
}

template <class T>
inline T decode(const uint8_t *from) {
    uint64_t bits = 0;
    for (size_t i = 0; i < sizeof(T); ++i) bits |= uint64_t(from[i]) << (8 * i);
    T value;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
    bits <<= 8 * (sizeof bits - sizeof(T));
#endif
    std::memcpy(&value, &bits, sizeof(T));
    return value;
}

inline int64_t checkedCount(int64_t count) {
    if (count < 0 || count > (int64_t(1) << 31)) corrupt("a count in the file is out of range");
    return count;
}

inline bool isWholeGenome(std::string name) {
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return char(std::tolower(c)); });
    return name == "all";
}

// ---------------------------------------------------------------- blocks

// Contact depth does not bound the compression ratio, so the output grows as needed.
inline Bytes unpack(const uint8_t *from, size_t size) {
    const size_t limit = size_t(INT32_MAX);
    Bytes out(std::min(limit, std::max<size_t>(65536, size * 10)));
    const bool zstd = size >= 4 && decode<uint32_t>(from) == 0xFD2FB528u;
    for (;;) {
        if (zstd) {
            const size_t result = ZSTD_decompress(out.data(), out.size(), from, size);
            if (!ZSTD_isError(result)) {
                out.resize(result);
                return out;
            }
            const unsigned long long declared = ZSTD_getFrameContentSize(from, size);
            if (declared == ZSTD_CONTENTSIZE_ERROR || declared == ZSTD_CONTENTSIZE_UNKNOWN || declared <= out.size())
                corrupt("Unable to decompress .hic zstd block");
        } else {
            uLongf length = uLongf(out.size());
            const int status = uncompress(out.data(), &length, from, uLong(size));
            if (status == Z_OK) {
                out.resize(length);
                return out;
            }
            if (status != Z_BUF_ERROR) corrupt("Unable to decompress .hic zlib block");
        }
        if (out.size() == limit) corrupt("Decompressed .hic block exceeds 2 GiB");
        out.resize(std::min(limit, out.size() * 2));
    }
}

class BlockBytes {
  public:
    explicit BlockBytes(const Bytes &bytes) : at(bytes.data()), end(at + bytes.size()) {}
    template <class T>
    T get() {
        if (size_t(end - at) < sizeof(T)) corrupt("Corrupt .hic block: it ends early");
        const T value = decode<T>(at);
        at += sizeof(T);
        return value;
    }

  private:
    const uint8_t *at, *end;
};

inline void addRecord(std::vector<contactRecord> &out, size_t limit, int32_t x, int32_t y, float value) {
    if (out.size() == limit) corrupt("Corrupt .hic block: more records than the block header declares");
    contactRecord r = contactRecord();
    r.binX = x;
    r.binY = y;
    r.counts = value;
    out.push_back(r);
}

template <class Row, class Column, class Value>
inline void readRows(BlockBytes &in, int32_t x0, int32_t y0, size_t limit, std::vector<contactRecord> &out) {
    const int32_t rows = in.get<Row>();
    for (int32_t r = 0; r < rows; ++r) {
        const int32_t y = y0 + in.get<Row>();
        const int32_t columns = in.get<Column>();
        for (int32_t c = 0; c < columns; ++c) {
            const int32_t x = x0 + in.get<Column>();
            addRecord(out, limit, x, y, float(in.get<Value>()));
        }
    }
}
template <class Value>
inline void readRows(BlockBytes &in, bool shortX, bool shortY, int32_t x0, int32_t y0, size_t limit,
                     std::vector<contactRecord> &out) {
    if (shortX && shortY) readRows<int16_t, int16_t, Value>(in, x0, y0, limit, out);
    else if (shortX) readRows<int32_t, int16_t, Value>(in, x0, y0, limit, out);
    else if (shortY) readRows<int16_t, int32_t, Value>(in, x0, y0, limit, out);
    else readRows<int32_t, int32_t, Value>(in, x0, y0, limit, out);
}

// The contacts of one compressed block of a v6-v9 file, in file order.
inline std::vector<contactRecord> decodeBlock(const uint8_t *data, size_t size, int32_t version) {
    std::vector<contactRecord> out;
    if (!size) return out;
    const Bytes raw = unpack(data, size);
    BlockBytes in(raw);
    const size_t count = size_t(uint32_t(in.get<int32_t>()));
    // A record takes at least a byte, so more than that means the header is corrupt.
    if (count > raw.size()) corrupt("Corrupt .hic block: record count exceeds block size");
    out.reserve(count);
    if (version < 7) {
        for (size_t i = 0; i < count; ++i) {
            const int32_t x = in.get<int32_t>(), y = in.get<int32_t>();
            addRecord(out, count, x, y, in.get<float>());
        }
        return out;
    }
    const int32_t x0 = in.get<int32_t>(), y0 = in.get<int32_t>();
    const bool shorts = in.get<uint8_t>() == 0;  // yes, this is the opposite of usual
    bool shortX = true, shortY = true;
    if (version > 8) {
        shortX = in.get<uint8_t>() == 0;
        shortY = in.get<uint8_t>() == 0;
    }
    const uint8_t layout = in.get<uint8_t>();
    if (layout == 1) {
        if (shorts) readRows<int16_t>(in, shortX, shortY, x0, y0, count, out);
        else readRows<float>(in, shortX, shortY, x0, y0, count, out);
    } else if (layout == 2) {
        const int32_t points = in.get<int32_t>();
        const int32_t width = in.get<int16_t>();
        if (points > 0 && width <= 0) corrupt("Corrupt .hic block: it has no width");
        for (int32_t i = 0; i < points; ++i) {
            float value;
            if (shorts) {
                const int16_t stored = in.get<int16_t>();
                if (stored == INT16_MIN) continue;
                value = stored;
            } else {
                value = in.get<float>();
                if (std::isnan(value)) continue;
            }
            addRecord(out, count, x0 + i % width, y0 + i / width, value);
        }
    }
    return out;
}

// ---------------------------------------------------------------- footer

// Little-endian reader that fetches ever larger pieces.
class Cursor {
  public:
    Cursor(Ranges &source, int64_t position, Bytes first = Bytes())
        : ranges(&source), start(position), buffer(std::move(first)) {}
    template <class T>
    T get() {
        fill(sizeof(T));
        const T value = decode<T>(buffer.data() + at);
        at += sizeof(T);
        return value;
    }
    std::string text() {
        std::string out;
        for (char c; (c = char(get<uint8_t>())) != '\0';) out += c;
        return out;
    }
    int64_t position() const { return start + int64_t(at); }
    bool holds(int64_t bytes) const { return int64_t(buffer.size() - at) >= bytes; }
    void skip(int64_t count) { seek(position() + count); }
    void seek(int64_t to) {
        if (to >= start && to <= start + int64_t(buffer.size())) {
            at = size_t(to - start);
            return;
        }
        buffer.clear();
        start = to;
        at = 0;
    }
    // Small ranges likely to be wanted after the one that is missing now, to fetch along with it.
    // A wrong guess costs a request and nothing else.
    void setGuess(std::function<std::vector<Range>()> f) { guess = std::move(f); }

  private:
    void fill(size_t need) {
        if (buffer.size() - at >= need || takeGuessed(need)) return;
        buffer.erase(buffer.begin(), buffer.begin() + std::ptrdiff_t(at));
        start += int64_t(at);
        at = 0;
        if (guess && buffer.empty()) {
            std::vector<Range> wanted{Range{start, 4096}};
            for (const Range &g : guess())
                if (g.position > start) wanted.push_back(g);
            std::vector<Bytes> got = ranges->read(wanted);
            buffer = std::move(got.front());
            guessed.clear();
            for (size_t i = 1; i < wanted.size(); ++i) guessed[wanted[i].position] = std::move(got[i]);
            if (buffer.size() >= need) return;
        }
        const Bytes more = ranges->read(start + int64_t(buffer.size()), std::min(piece, ranges->readAhead()));
        piece = std::min<int64_t>(piece * 4, 64 * 1024 * 1024);
        buffer.insert(buffer.end(), more.begin(), more.end());
        if (buffer.size() < need) throw EndOfData{};
    }
    bool takeGuessed(size_t need) {
        auto it = guessed.upper_bound(position());
        if (it == guessed.begin()) return false;
        --it;
        const int64_t offset = position() - it->first;
        if (offset + int64_t(need) > int64_t(it->second.size())) return false;
        start = it->first;
        at = size_t(offset);
        buffer = it->second;
        return true;
    }
    Ranges *ranges;
    int64_t start;
    size_t at = 0;
    Bytes buffer;
    int64_t piece = 64 * 1024;
    std::function<std::vector<Range>()> guess;
    std::map<int64_t, Bytes> guessed;  // by position
};

// Foresees where the next expected curves end. Their values take nearly all of the footer, but what
// is needed from it lies between them, and following it one curve at a time takes a round trip each.
class CurveLayout {
  public:
    struct Shape {
        std::string norm, unit;
        int32_t binSize;
        int64_t count;
    };
    CurveLayout(int64_t longest, const std::vector<int32_t> &bp, const std::vector<int32_t> &fragments, int64_t width,
                int64_t curves)
        : width(width), left(curves), longest(longest) {
        for (int32_t b : bp) levels.push_back(Level("BP", b));
        for (int32_t b : fragments) levels.push_back(Level("FRAG", b));
    }
    void add(const Shape &shape, int64_t position) {
        if (!seen.empty() && seen.back().unit == shape.unit && seen.back().binSize == shape.binSize) {
            byLevel = true;
        } else {
            previousRun = run;
            run = 0;
        }
        ++run;
        --left;
        end = position + shape.count * width;
        if (shape.unit == "BP" && shape.binSize > 0) extra = shape.count - longest / shape.binSize;
        seen.push_back(shape);
    }
    void setFactors(int64_t count) { factors = count; }

    std::vector<Range> guess() const {
        std::vector<Range> out;
        if (seen.empty()) return out;
        size_t level = size_t(std::find(levels.begin(), levels.end(), Level(seen.back().unit, seen.back().binSize)) - levels.begin());
        int64_t at = end, inRun = run;
        const int64_t tail = 4 + factors * (4 + width), head = int64_t(seen.back().norm.size()) + 16;
        for (int64_t i = 0; i < std::min<int64_t>(left, 24) && level < levels.size(); ++i) {
            if (!byLevel || inRun >= std::max(previousRun, run)) {
                level = (level + 1) % levels.size();
                inRun = 0;
            }
            ++inRun;
            const int64_t count = countAt(levels[level]);
            if (count < 0) break;
            at += tail + head + count * width;
            const int64_t slack = 1024;  // names differ in length, and fragment levels are rounded
            out.push_back(Range{at - slack, 2 * slack + tail + head});
        }
        return out;
    }

  private:
    using Level = std::pair<std::string, int32_t>;
    int64_t countAt(const Level &level) const {
        const Shape *fragments = nullptr;
        for (const Shape &s : seen) {
            if (s.unit == level.first && s.binSize == level.second) return s.count;
            if (s.unit == "FRAG") fragments = &s;
        }
        if (level.second <= 0) return -1;
        if (level.first == "BP") return longest / level.second + extra;
        return fragments ? fragments->count * fragments->binSize / level.second : -1;
    }
    int64_t width, left, longest, extra = 0, end = 0, factors = 0, run = 0, previousRun = 0;
    bool byLevel = false;
    std::vector<Level> levels;
    std::vector<Shape> seen;
};

// ---------------------------------------------------------------- file

// Use an instance from one thread at a time.
class File {
  public:
    using Block = std::shared_ptr<const std::vector<contactRecord>>;
    using Vector = std::shared_ptr<const std::vector<double>>;
    struct Zoom {
        float sumCounts = 0;
        int32_t binSize = 0, blockBinCount = 0, blockColumnCount = 0;
        std::vector<std::pair<int32_t, indexEntry>> blocks;  // by number
    };

    // Null for a v10 file. The normalizations are read now if the caller is sure to want them.
    static std::unique_ptr<File> open(const std::string &path, bool withNormalizations = true) {
        std::unique_ptr<File> file(new File(path));
        try {
            if (!file->readHeader()) return nullptr;
            file->readFooter(withNormalizations);
        } catch (const EndOfData &) {
            corrupt("the file ends early");
        }
        return file;
    }

    int32_t version() const { return version_; }
    const std::string &genome() const { return genome_; }
    const std::vector<chromosome> &chromosomes() const { return chromosomes_; }  // by index
    const std::vector<int32_t> &resolutions() const { return bp_; }
    const std::vector<int32_t> &fragmentResolutions() const { return fragments_; }
    const std::vector<std::pair<std::string, std::string>> &attributes() const { return attributes_; }
    // In file order, without NONE.
    const std::vector<std::string> &normalizations() {
        readNormalizations();
        return names_;
    }

    // Chromosome indices in increasing order. Null if the file has no such matrix or level. Valid
    // until another matrix is asked for.
    const Zoom *zoom(int32_t first, int32_t second, int32_t binSize, const std::string &unit = "BP") {
        try {
            Matrix *m = matrix(first, second);
            if (!m) return nullptr;
            const ZoomKey key(unit, binSize);
            for (;;) {
                const auto it = m->zooms.find(key);
                if (it != m->zooms.end()) {
                    loadBlockList(it->second);
                    return &it->second.zoom;
                }
                if (m->left <= 0) return nullptr;
                resumable(m->at, [&] { nextZoom(*m, key); });
            }
        } catch (const EndOfData &) {
            corrupt("the file ends inside a matrix");
        }
    }
    // Every level of a matrix.
    std::vector<int32_t> zooms(int32_t first, int32_t second, const std::string &unit = "BP") {
        zoom(first, second, -1, unit);  // walks to the end
        std::vector<int32_t> out;
        if (const Matrix *m = matrix(first, second))
            for (const auto &z : m->zooms)
                if (z.first.first == unit) out.push_back(z.first.second);
        return out;
    }

    // Positions in zoom.blocks of the stored blocks that hold any of these inclusive bins.
    std::vector<size_t> blocksWithBins(const Zoom &zoom, bool cis, int64_t x0, int64_t x1, int64_t y0, int64_t y1) const {
        std::vector<size_t> present;
        if (zoom.blocks.empty()) return present;
        const int64_t size = zoom.blockBinCount, columns = zoom.blockColumnCount;
        std::set<int64_t> numbers;
        if (version_ > 8 && cis) {
            // Blocks lie along the diagonal, in bands that widen with the distance from it.
            const int64_t lower = (x0 + y0) / 2 / size, higher = (x1 + y1) / 2 / size + 1;
            const auto depth = [&](int64_t distance) {
                return int64_t(std::log2(1 + double(std::abs(distance)) / std::sqrt(2.0) / double(size)));
            };
            const int64_t one = depth(x0 - y1), other = depth(x1 - y0);
            const bool crosses = (x0 > y1 && x1 < y0) || (x1 > y0 && x0 < y1);
            for (int64_t d = crosses ? 0 : std::min(one, other); d <= std::max(one, other) + 1; ++d)
                for (int64_t p = lower; p <= higher; ++p) numbers.insert(d * columns + p);
        } else {
            const int64_t lastRow = zoom.blocks.back().first / columns;
            const auto add = [&](int64_t r, int64_t c) {
                if (r <= lastRow && c < columns) numbers.insert(r * columns + c);
            };
            for (int64_t r = y0 / size; r <= y1 / size; ++r)
                for (int64_t c = x0 / size; c <= x1 / size; ++c) {
                    add(r, c);
                    if (cis) add(c, r);
                }
        }
        for (int64_t number : numbers) {
            auto after = std::upper_bound(zoom.blocks.begin(), zoom.blocks.end(), number,
                                          [](int64_t n, const std::pair<int32_t, indexEntry> &b) { return n < b.first; });
            if (after != zoom.blocks.begin() && (--after)->first == number)
                present.push_back(size_t(after - zoom.blocks.begin()));
        }
        return present;
    }

    // Raw counts and bin indices, x on the chromosome with the lower index, each cis cell once.
    // What is not held yet is downloaded together and decoded side by side.
    std::vector<Block> blocks(int32_t first, int32_t second, const Zoom &zoom, const std::vector<size_t> &which) {
        std::vector<Block> out(which.size());
        std::vector<size_t> missing;
        std::vector<Range> wanted;
        for (size_t i = 0; i < which.size(); ++i) {
            const auto &entry = zoom.blocks.at(which[i]);
            const auto hit = byKey_.find(BlockKey(first, second, zoom.binSize, entry.first));
            if (hit == byKey_.end()) {
                missing.push_back(i);
                wanted.push_back(Range{entry.second.position, entry.second.size});
                continue;
            }
            held_.splice(held_.begin(), held_, hit->second);
            out[i] = hit->second->second;
        }
        if (missing.empty()) return out;
        const std::vector<Bytes> raw = ranges_.read(wanted);

        std::atomic<size_t> next(0);
        const auto work = [&] {
            for (size_t m; (m = next++) < missing.size();) {
                if (int64_t(raw[m].size()) != wanted[m].size) corrupt("the file ends inside a block");
                out[missing[m]] = std::make_shared<const std::vector<contactRecord>>(
                    decodeBlock(raw[m].data(), raw[m].size(), version_));
            }
        };
        const size_t threads = std::min(missing.size(), std::min<size_t>(8, std::max(1u, std::thread::hardware_concurrency())));
        std::vector<std::future<void>> others;
        for (size_t t = 1; t < threads; ++t) others.push_back(std::async(std::launch::async, work));
        work();
        for (auto &o : others) o.get();

        const size_t limit = 16000000;  // records, about 200 MB
        for (size_t i : missing) {
            const BlockKey key(first, second, zoom.binSize, zoom.blocks[which[i]].first);
            held_.push_front(std::make_pair(key, out[i]));
            byKey_[key] = held_.begin();
            heldRecords_ += out[i]->size();
        }
        while (heldRecords_ > limit && held_.size() > missing.size()) {
            heldRecords_ -= held_.back().second->size();
            byKey_.erase(held_.back().first);
            held_.pop_back();
        }
        return out;
    }

    // By distance in bins. A chromosome index divides by that chromosome's factor; -1 gives the
    // genome-wide curve. Empty if the file has none.
    std::vector<double> expected(const std::string &norm, int32_t binSize, int32_t chromosomeIndex,
                                 const std::string &unit = "BP") {
        try {
            if (norm == "NONE" && !haveRawCurves_) {
                Cursor in(ranges_, rawCurvesAt_);
                readCurves(in, false);
                haveRawCurves_ = true;
            } else if (norm != "NONE" && !haveNormalizedCurves_) {
                Cursor in(ranges_, normalizedAt_);
                try {
                    readCurves(in, true);
                } catch (const EndOfData &) {
                    // The file ends before this section when nothing was normalized.
                }
                haveNormalizedCurves_ = true;
            }
        } catch (const EndOfData &) {
            corrupt("the file ends inside its footer");
        }
        const auto it = curves_.find(CurveKey(norm, unit, binSize));
        if (it == curves_.end()) return {};
        std::vector<double> out = numbers(ranges_.read(it->second.position, it->second.count * width()), it->second.count);
        const auto factor = it->second.factors.find(chromosomeIndex);
        if (factor != it->second.factors.end())
            for (double &v : out) v /= factor->second;
        return out;
    }

    // One per chromosome, null where the file has no such vector.
    std::vector<Vector> vectors(const std::string &norm, int32_t binSize, const std::vector<int32_t> &chromosomeIndices,
                                const std::string &unit = "BP") {
        readNormalizations();
        std::vector<VectorKey> keys;
        std::vector<Range> wanted;
        const int64_t head = version_ > 8 ? 8 : 4;
        std::vector<Vector> out;
        for (int32_t index : chromosomeIndices) {
            const VectorKey key(norm, unit, binSize, index);
            const auto it = vectorAt_.find(key);
            if (it == vectorAt_.end() || vectors_.count(key) || std::find(keys.begin(), keys.end(), key) != keys.end()) continue;
            if (it->second.size < head) corrupt("a normalization vector has no size");
            keys.push_back(key);
            wanted.push_back(Range{it->second.position + head, it->second.size - head});
        }
        if (!keys.empty()) {
            const std::vector<Bytes> raw = ranges_.read(wanted);
            if (vectors_.size() >= 32) {
                std::map<VectorKey, Vector> kept;  // those asked for now
                for (int32_t index : chromosomeIndices) {
                    const auto it = vectors_.find(VectorKey(norm, unit, binSize, index));
                    if (it != vectors_.end()) kept.insert(*it);
                }
                vectors_.swap(kept);
            }
            for (size_t i = 0; i < keys.size(); ++i)
                vectors_[keys[i]] = std::make_shared<const std::vector<double>>(numbers(raw[i], wanted[i].size / width()));
        }
        for (int32_t index : chromosomeIndices) {
            const auto it = vectors_.find(VectorKey(norm, unit, binSize, index));
            out.push_back(it == vectors_.end() ? nullptr : it->second);
        }
        return out;
    }

  private:
    using ZoomKey = std::pair<std::string, int32_t>;
    using CurveKey = std::tuple<std::string, std::string, int32_t>;
    using VectorKey = std::tuple<std::string, std::string, int32_t, int32_t>;
    using BlockKey = std::tuple<int32_t, int32_t, int32_t, int32_t>;
    struct Curve {
        int64_t position = 0, count = 0;
        std::map<int32_t, double> factors;
    };
    struct StoredZoom {
        Zoom zoom;
        Range pending{0, 0};  // its block list, if that is still in the file
    };
    struct Matrix {
        Cursor at;
        int32_t left;  // levels not read yet, -1 before the first
        std::map<ZoomKey, StoredZoom> zooms;
    };

    explicit File(const std::string &path) : ranges_(path) {}
    int64_t width() const { return version_ > 8 ? 4 : 8; }
    int64_t count(Cursor &in) const { return checkedCount(version_ > 8 ? in.get<int64_t>() : in.get<int32_t>()); }

    // A cancelled download must not leave the cursor halfway.
    template <class F>
    static void resumable(Cursor &in, F &&read) {
        const int64_t from = in.position();
        try {
            read();
        } catch (...) {
            in.seek(from);
            throw;
        }
    }

    bool readHeader() {
        Cursor in(ranges_, 0);
        for (char c : {'H', 'I', 'C', '\0'})
            if (char(in.get<uint8_t>()) != c) corrupt("this is not a .hic file");
        version_ = in.get<int32_t>();
        if (version_ == 10) return false;
        if (version_ < 6 || version_ > 9)
            throw StrawException(StrawErrorCode::UnsupportedVersion, "version " + std::to_string(version_) + " files are not supported");
        footerAt_ = in.get<int64_t>();
        genome_ = in.text();
        if (version_ > 8) {
            vectorIndex_.position = in.get<int64_t>();
            vectorIndex_.size = in.get<int64_t>();
        }
        for (int64_t left = checkedCount(in.get<int32_t>()); left > 0; --left) {
            const std::string key = in.text();
            attributes_.emplace_back(key, in.text());
        }
        const int64_t names = checkedCount(in.get<int32_t>());
        for (int64_t i = 0; i < names; ++i) {
            chromosome c;
            c.name = in.text();
            c.index = int32_t(i);
            c.length = version_ > 8 ? in.get<int64_t>() : int64_t(in.get<int32_t>());
            chromosomes_.push_back(c);
        }
        for (std::vector<int32_t> *list : {&bp_, &fragments_})
            for (int64_t left = checkedCount(in.get<int32_t>()); left > 0; --left) list->push_back(in.get<int32_t>());
        return true;
    }

    void readFooter(bool withNormalizations) {
        Cursor in(ranges_, footerAt_);
        const int64_t length = count(in);
        normalizedAt_ = footerAt_ + (version_ > 8 ? 8 : 4) + length;
        for (int64_t left = checkedCount(in.get<int32_t>()); left > 0; --left) {
            const std::string key = in.text();
            indexEntry entry;
            entry.position = in.get<int64_t>();
            entry.size = in.get<int32_t>();
            const size_t middle = key.find('_');
            if (middle == std::string::npos) continue;
            matrixAt_[std::make_pair(std::atoi(key.c_str()), std::atoi(key.c_str() + middle + 1))] = entry;
        }
        rawCurvesAt_ = in.position();
        if (!withNormalizations) return;

        // The whole-genome matrix is the first thing a viewer shows, so it comes along.
        std::vector<Range> wanted{normalizationRange()};
        auto overview = matrixAt_.end();
        for (const chromosome &c : chromosomes_)
            if (isWholeGenome(c.name) && overview == matrixAt_.end()) overview = matrixAt_.find(std::make_pair(c.index, c.index));
        if (overview != matrixAt_.end()) wanted.push_back(Range{overview->second.position, 64 * 1024});
        std::vector<Bytes> got = ranges_.read(wanted);
        if (overview != matrixAt_.end())
            matrices_.emplace(overview->first, Matrix{Cursor(ranges_, overview->second.position, std::move(got[1])), -1, {}});
        readNormalizations(std::move(got[0]));
    }

    bool isIndexed() const { return vectorIndex_.position > 0 && vectorIndex_.size > 0; }
    Range normalizationRange() const {
        if (!isIndexed()) return Range{normalizedAt_, std::min<int64_t>(ranges_.readAhead(), 1024 * 1024)};
        if (uint64_t(vectorIndex_.size) > straw_v10::allocationLimit) corrupt("v9 normalization index exceeds allocation limit");
        return vectorIndex_;
    }

    void readNormalizations(Bytes first = Bytes()) {
        if (haveNames_) return;
        const Range range = normalizationRange();
        if (isIndexed()) {
            if (first.empty()) first = ranges_.read(range.position, range.size);
            if (int64_t(first.size()) != range.size) corrupt("truncated v9 normalization index");
            try {
                for (const auto &e : straw_v9::normalizationIndex(first.data(), first.size())) {
                    indexEntry entry;
                    entry.position = e.position;
                    entry.size = e.size;
                    addVector(e.normalization, e.unit, e.resolution, e.chromosome, entry);
                }
            } catch (const StrawException &) {
                throw;
            } catch (const std::exception &e) {
                names_.clear();
                vectorAt_.clear();
                corrupt(e.what());
            }
            haveNames_ = true;
            return;
        }
        Cursor in(ranges_, range.position, std::move(first));
        try {
            readCurves(in, true);
            haveNormalizedCurves_ = true;
            for (int64_t left = checkedCount(in.get<int32_t>()); left > 0; --left) {
                const std::string norm = in.text();
                const int32_t index = in.get<int32_t>();
                const std::string unit = in.text();
                const int32_t binSize = in.get<int32_t>();
                indexEntry entry;
                entry.position = in.get<int64_t>();
                entry.size = version_ > 8 ? in.get<int64_t>() : int64_t(in.get<int32_t>());
                addVector(norm, unit, binSize, index, entry);
            }
        } catch (const EndOfData &) {
            // The file ends before this section when nothing was normalized.
            if (!names_.empty()) corrupt("truncated normalization index");
            haveNormalizedCurves_ = true;
        }
        haveNames_ = true;
    }
    void addVector(const std::string &norm, const std::string &unit, int32_t binSize, int32_t index, const indexEntry &entry) {
        if (std::find(names_.begin(), names_.end(), norm) == names_.end()) names_.push_back(norm);
        vectorAt_[VectorKey(norm, unit, binSize, index)] = entry;  // the last of several wins
    }

    void readCurves(Cursor &in, bool named) {
        const int64_t curves = checkedCount(in.get<int32_t>());
        int64_t longest = 0;
        for (const chromosome &c : chromosomes_)
            if (!isWholeGenome(c.name)) longest = std::max(longest, c.length);
        CurveLayout layout(longest, bp_, fragments_, width(), curves);
        if (ranges_.isDistant()) in.setGuess([&] { return layout.guess(); });
        struct Reset {
            Cursor &in;
            ~Reset() { in.setGuess(nullptr); }
        } reset{in};
        for (int64_t left = curves; left > 0; --left) {
            const std::string norm = named ? in.text() : "NONE", unit = in.text();
            const int32_t binSize = in.get<int32_t>();
            Curve curve;
            curve.count = count(in);
            curve.position = in.position();
            layout.add(CurveLayout::Shape{named ? norm : "", unit, binSize, curve.count}, curve.position);
            in.skip(curve.count * width());
            int64_t factors = checkedCount(in.get<int32_t>());
            layout.setFactors(factors);
            for (; factors > 0; --factors) {
                const int32_t index = in.get<int32_t>();
                curve.factors[index] = version_ > 8 ? double(in.get<float>()) : in.get<double>();
            }
            curves_[CurveKey(norm, unit, binSize)] = std::move(curve);
        }
    }

    Matrix *matrix(int32_t first, int32_t second) {
        const auto key = std::make_pair(first, second);
        auto it = matrices_.find(key);
        if (it == matrices_.end()) {
            const auto entry = matrixAt_.find(key);
            if (entry == matrixAt_.end()) return nullptr;
            if (matrices_.size() >= 256) matrices_.clear();
            it = matrices_.emplace(key, Matrix{Cursor(ranges_, entry->second.position), -1, {}}).first;
        }
        Matrix &m = it->second;
        if (m.left < 0)
            resumable(m.at, [&] {
                m.at.skip(8);  // the chromosomes again
                m.left = int32_t(checkedCount(m.at.get<int32_t>()));
            });
        return &m;
    }

    // Levels follow each other, coarsest first, so a view needs only those up to its own.
    void nextZoom(Matrix &m, const ZoomKey &wanted) {
        Cursor &in = m.at;
        StoredZoom stored;
        Zoom &zoom = stored.zoom;
        const std::string unit = in.text();
        in.skip(4);  // the old zoom number
        zoom.sumCounts = in.get<float>();
        in.skip(3 * 4);
        zoom.binSize = in.get<int32_t>();
        zoom.blockBinCount = in.get<int32_t>();
        zoom.blockColumnCount = in.get<int32_t>();
        const int64_t size = checkedCount(in.get<int32_t>()) * 16;
        const ZoomKey key(unit, zoom.binSize);
        // The lists of very fine levels are large. Leave them unless they are here or wanted.
        if (key == wanted || in.holds(size) || size <= 256 * 1024) readBlockList(in, size, zoom);
        else {
            stored.pending = Range{in.position(), size};
            in.skip(size);
        }
        --m.left;
        if (zoom.blockBinCount > 0 && zoom.blockColumnCount > 0) m.zooms.emplace(key, std::move(stored));
    }
    void loadBlockList(StoredZoom &stored) {
        if (!stored.pending.size) return;
        Cursor in(ranges_, stored.pending.position, ranges_.read(stored.pending.position, stored.pending.size));
        readBlockList(in, stored.pending.size, stored.zoom);
        stored.pending.size = 0;
    }
    static void readBlockList(Cursor &in, int64_t size, Zoom &zoom) {
        zoom.blocks.clear();
        zoom.blocks.reserve(size_t(std::min<int64_t>(size / 16, 1 << 20)));
        for (int64_t left = size / 16; left > 0; --left) {
            const int32_t number = in.get<int32_t>();
            indexEntry entry;
            entry.position = in.get<int64_t>();
            entry.size = in.get<int32_t>();
            zoom.blocks.emplace_back(number, entry);
        }
        std::stable_sort(zoom.blocks.begin(), zoom.blocks.end(),
                         [](const std::pair<int32_t, indexEntry> &a, const std::pair<int32_t, indexEntry> &b) { return a.first < b.first; });
    }

    std::vector<double> numbers(const Bytes &raw, int64_t size) const {
        if (int64_t(raw.size()) < size * width()) corrupt("the file ends inside a vector");
        std::vector<double> out(static_cast<size_t>(size));
        for (size_t i = 0; i < out.size(); ++i)
            out[i] = version_ > 8 ? double(decode<float>(raw.data() + i * 4)) : decode<double>(raw.data() + i * 8);
        return out;
    }

    Ranges ranges_;
    int32_t version_ = 0;
    int64_t footerAt_ = 0, rawCurvesAt_ = 0, normalizedAt_ = 0;
    Range vectorIndex_{0, 0};
    std::string genome_;
    std::vector<chromosome> chromosomes_;
    std::vector<int32_t> bp_, fragments_;
    std::vector<std::pair<std::string, std::string>> attributes_;
    std::map<std::pair<int32_t, int32_t>, indexEntry> matrixAt_;
    std::map<std::pair<int32_t, int32_t>, Matrix> matrices_;

    bool haveNames_ = false, haveRawCurves_ = false, haveNormalizedCurves_ = false;
    std::vector<std::string> names_;
    std::map<VectorKey, indexEntry> vectorAt_;
    std::map<VectorKey, Vector> vectors_;
    std::map<CurveKey, Curve> curves_;

    std::list<std::pair<BlockKey, Block>> held_;  // most recent first
    std::map<BlockKey, std::list<std::pair<BlockKey, Block>>::iterator> byKey_;
    size_t heldRecords_ = 0;
};
}
