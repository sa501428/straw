#pragma once
// Many byte ranges of one file, read together. Over HTTP they travel side by side on connections
// that stay open, since each round trip to a server costs more than the bytes it brings.
// C++14, like everything the Python module includes.
#include "straw_network.h"
#include "v10_binary.h"
#include <algorithm>
#include <cstdint>
#include <deque>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>
#include <curl/curl.h>
namespace straw_file {
using straw_v10::Bytes;
struct Range {
    int64_t position, size;
};
inline bool isRemote(const std::string &path) {
    return path.compare(0, 7, "http://") == 0 || path.compare(0, 8, "https://") == 0;
}

// Use an instance from one thread at a time.
class Ranges {
  public:
    explicit Ranges(const std::string &path) : url(path), target(path), remote(isRemote(path)) {
        if (!remote) {
            file.open(path, std::ios::binary);
            if (!file) throw StrawException(StrawErrorCode::Io, "cannot open " + path);
            file.seekg(0, std::ios::end);
            fileSize = int64_t(file.tellg());
            return;
        }
        static std::once_flag once;
        std::call_once(once, [] { curl_global_init(CURL_GLOBAL_DEFAULT); });
        multi = curl_multi_init();
        if (!multi) throw StrawException(StrawErrorCode::Io, "curl initialization failed");
        curl_multi_setopt(multi, CURLMOPT_MAXCONNECTS, long(together));
    }
    ~Ranges() {
        for (CURL *handle : idle) curl_easy_cleanup(handle);
        if (multi) curl_multi_cleanup(multi);
    }
    Ranges(const Ranges &) = delete;
    Ranges &operator=(const Ranges &) = delete;

    bool isDistant() const { return remote; }
    // The most a sequential reader should fetch ahead.
    int64_t readAhead() const { return remote ? together * pieceSize : 512 * 1024; }

    // One answer per range, shorter than asked only where the file ends.
    std::vector<Bytes> read(const std::vector<Range> &wanted) {
        for (const Range &r : wanted)
            if (r.position < 0 || r.size < 0 || r.position > INT64_MAX - r.size)
                throw StrawException(StrawErrorCode::CorruptFile, "a record lies outside the file");
        // Neighbours share a request.
        std::vector<size_t> order(wanted.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(),
                         [&](size_t a, size_t b) { return wanted[a].position < wanted[b].position; });
        const int64_t gap = remote ? 64 * 1024 : 4 * 1024;
        std::vector<Range> merged;
        std::vector<size_t> within(wanted.size());
        for (size_t i : order) {
            const Range &r = wanted[i];
            const int64_t end = r.position + r.size;
            if (!merged.empty() && r.position - (merged.back().position + merged.back().size) <= gap &&
                end - merged.back().position <= pieceSize)
                merged.back().size = std::max(merged.back().size, end - merged.back().position);
            else
                merged.push_back(r);
            within[i] = merged.size() - 1;
        }
        std::vector<Bytes> got = remote ? download(merged) : fromDisk(merged);
        if (merged.size() == wanted.size()) {  // nothing shared, so nothing to copy
            std::vector<Bytes> out(wanted.size());
            for (size_t i = 0; i < wanted.size(); ++i) out[i] = std::move(got[within[i]]);
            return out;
        }
        std::vector<Bytes> out(wanted.size());
        for (size_t i = 0; i < wanted.size(); ++i) {
            const Bytes &from = got[within[i]];
            const size_t first = std::min(from.size(), size_t(wanted[i].position - merged[within[i]].position));
            const size_t last = std::min(from.size(), first + size_t(wanted[i].size));
            out[i].assign(from.begin() + std::ptrdiff_t(first), from.begin() + std::ptrdiff_t(last));
        }
        return out;
    }
    Bytes read(int64_t position, int64_t size) {
        return std::move(read(std::vector<Range>{Range{position, size}}).front());
    }

  private:
    static constexpr int64_t pieceSize = 1024 * 1024;
    static constexpr int together = 8;  // as many as java-straw's BlockLoader
    static constexpr int mostAttempts = 3;

    struct Piece {
        size_t range;
        int64_t position, size;
        Bytes data;
        int attempts;
    };
    // Takes its handles out of the transfer however the read ends.
    struct Running {
        Ranges &owner;
        std::vector<CURL *> handles;
        explicit Running(Ranges &r) : owner(r) {}
        ~Running() {
            for (CURL *handle : handles) {
                curl_multi_remove_handle(owner.multi, handle);
                owner.idle.push_back(handle);
            }
        }
        void finish(CURL *handle) {
            curl_multi_remove_handle(owner.multi, handle);
            handles.erase(std::find(handles.begin(), handles.end(), handle));
            owner.idle.push_back(handle);
        }
    };

    std::vector<Bytes> fromDisk(const std::vector<Range> &ranges) {
        std::vector<Bytes> out;
        for (const Range &r : ranges) {
            Bytes bytes(size_t(std::max<int64_t>(0, std::min(r.size, fileSize - r.position))));
            if (!bytes.empty()) {
                file.clear();
                file.seekg(r.position);
                file.read(reinterpret_cast<char *>(bytes.data()), std::streamsize(bytes.size()));
                bytes.resize(size_t(std::max<std::streamsize>(0, file.gcount())));
            }
            out.push_back(std::move(bytes));
        }
        return out;
    }

    std::vector<Bytes> download(const std::vector<Range> &ranges) {
        // Large ranges are split, so that they too use every connection.
        std::vector<Piece> pieces;
        for (size_t i = 0; i < ranges.size(); ++i)
            for (int64_t done = 0; done < ranges[i].size; done += pieceSize)
                pieces.push_back(Piece{i, ranges[i].position + done,
                                       std::min<int64_t>(pieceSize, ranges[i].size - done), Bytes(), 0});
        std::deque<Piece *> waiting;
        for (Piece &p : pieces) waiting.push_back(&p);
        Running running(*this);
        const StrawInterruptCheck &stop = straw_network::interruptCheck();
        while (!waiting.empty() || !running.handles.empty()) {
            if (stop && stop()) throw StrawException(StrawErrorCode::Interrupted, "the download was interrupted");
            while (!waiting.empty() && running.handles.size() < size_t(together)) {
                CURL *handle = start(*waiting.front());
                running.handles.push_back(handle);
                waiting.pop_front();
            }
            int active = 0;
            if (curl_multi_perform(multi, &active) != CURLM_OK)
                throw StrawException(StrawErrorCode::Io, "a transfer failed");
            bool finished = false;
            int left = 0;
            while (const CURLMsg *message = curl_multi_info_read(multi, &left)) {
                if (message->msg != CURLMSG_DONE) continue;
                finished = true;
                CURL *handle = message->easy_handle;
                const CURLcode result = message->data.result;
                Piece *piece = nullptr;
                curl_easy_getinfo(handle, CURLINFO_PRIVATE, &piece);
                if (!accept(handle, result, *piece)) waiting.push_front(piece);
                running.finish(handle);
            }
            if (!finished && active) curl_multi_wait(multi, nullptr, 0, 200, nullptr);
        }
        std::vector<Bytes> out(ranges.size());
        for (Piece &p : pieces) {
            Bytes &to = out[p.range];
            if (to.empty()) to = std::move(p.data);
            else to.insert(to.end(), p.data.begin(), p.data.end());
        }
        return out;
    }

    CURL *start(Piece &piece) {
        CURL *handle;
        if (!idle.empty()) {
            handle = idle.back();
            idle.pop_back();
        } else {
            handle = curl_easy_init();
            if (!handle) throw StrawException(StrawErrorCode::Io, "curl initialization failed");
            straw_network::prepare(handle);
            // These connections belong to the multi handle, and the check is asked above.
            curl_easy_setopt(handle, CURLOPT_SHARE, nullptr);
            curl_easy_setopt(handle, CURLOPT_NOPROGRESS, 1L);
            curl_easy_setopt(handle, CURLOPT_FOLLOWLOCATION, 1L);
            curl_easy_setopt(handle, CURLOPT_MAXREDIRS, 10L);
            curl_easy_setopt(handle, CURLOPT_USERAGENT, "straw");
            curl_easy_setopt(handle, CURLOPT_WRITEFUNCTION, &Ranges::append);
        }
        ++piece.attempts;
        piece.data.clear();
        piece.data.reserve(size_t(piece.size));
        const std::string range = std::to_string(piece.position) + "-" + std::to_string(piece.position + piece.size - 1);
        curl_easy_setopt(handle, CURLOPT_URL, target.c_str());
        curl_easy_setopt(handle, CURLOPT_RANGE, range.c_str());
        curl_easy_setopt(handle, CURLOPT_WRITEDATA, &piece);
        curl_easy_setopt(handle, CURLOPT_PRIVATE, &piece);
        curl_multi_add_handle(multi, handle);
        return handle;
    }

    // False to try the piece again.
    bool accept(CURL *handle, CURLcode result, Piece &piece) {
        long status = 0;
        curl_easy_getinfo(handle, CURLINFO_RESPONSE_CODE, &status);
        const bool again = piece.attempts < mostAttempts;
        if (result == CURLE_OK && status == 206) {
            // Later requests skip a redirect that each of them would otherwise follow.
            const char *reached = nullptr;
            curl_easy_getinfo(handle, CURLINFO_EFFECTIVE_URL, &reached);
            if (reached && target == url) target = reached;
            return true;
        }
        if (result == CURLE_OK && status == 416) {  // past the end
            piece.data.clear();
            return true;
        }
        if (status == 200) {
            if (result == CURLE_OK && piece.position == 0) return true;  // a small file may come whole
            throw StrawException(StrawErrorCode::Io, "the server ignores byte ranges");
        }
        if (target != url && status >= 400 && status < 500) {  // the redirect has expired
            target = url;
            if (again) return false;
        }
        const bool passing = status >= 500 || status == 429 || result == CURLE_RECV_ERROR || result == CURLE_SEND_ERROR ||
                             result == CURLE_GOT_NOTHING || result == CURLE_PARTIAL_FILE;
        if (again && passing) return false;
        throw StrawException(StrawErrorCode::Io, result != CURLE_OK
            ? std::string("HTTP range read failed: ") + curl_easy_strerror(result)
            : "the server answered " + std::to_string(status));
    }

    static size_t append(char *data, size_t size, size_t count, void *to) {
        Piece &piece = *static_cast<Piece *>(to);
        const size_t n = size * count;
        if (piece.data.size() + n > size_t(piece.size)) return 0;  // more than asked for
        try {
            piece.data.insert(piece.data.end(), data, data + n);
        } catch (...) {
            return 0;
        }
        return n;
    }

    std::string url, target;
    bool remote;
    std::ifstream file;
    int64_t fileSize = 0;
    CURLM *multi = nullptr;
    std::vector<CURL *> idle;
};

// Records fetched together before a loop asks for them one at a time. Each batch is twice the
// last, so that a caller which streams its results gets the first of them without delay.
class ReadAhead {
  public:
    explicit ReadAhead(const std::string &path) : path(path) {}
    // Call before reading record `i` of `count`, where `range(j)` says where record j lies.
    template <class F>
    void before(size_t i, size_t count, F &&range) {
        if (i == 0) {
            next = 0;
            batch = 1;
        }
        if (i < next) return;
        std::vector<Range> wanted;
        for (size_t j = i; j < count && wanted.size() < batch; ++j) wanted.push_back(range(j));
        next = i + wanted.size();
        batch = std::min<size_t>(batch * 2, 16);
        fetch(wanted);
    }
    bool take(int64_t position, int64_t size, Bytes &out) {
        const auto it = held.find(position);
        if (it == held.end() || int64_t(it->second.size()) != size) return false;
        out = std::move(it->second);
        held.erase(it);
        return true;
    }

  private:
    // Replaces what was fetched before. Does nothing for a local file.
    void fetch(const std::vector<Range> &wanted) {
        held.clear();
        if (!isRemote(path) || wanted.size() < 2) return;
        if (!ranges) ranges.reset(new Ranges(path));
        std::vector<Bytes> got = ranges->read(wanted);
        for (size_t i = 0; i < wanted.size(); ++i)
            // The ordinary read reports what is wrong with a short one.
            if (int64_t(got[i].size()) == wanted[i].size) held[wanted[i].position] = std::move(got[i]);
    }
    std::string path;
    std::unique_ptr<Ranges> ranges;
    std::map<int64_t, Bytes> held;
    size_t next = 0, batch = 1;
};
}
