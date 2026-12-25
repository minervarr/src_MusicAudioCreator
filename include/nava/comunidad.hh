// Stage C of docs/24 (author's msgs 101-102): computing a faithful export among many computers, also of people who lend theirs.
//
//   coordinator (`nava coordinar`): cuts each output into parts, hands them out over TCP, receives the .brava of each part, checks
//     it (identity, range, every chunk's SHA-256), and ACCEPTS a part only when `copies` copies from different helpers are
//     identical byte for byte (stage B2 makes every computer give the same bytes, so a disagreement means a damaged or false copy).
//     Optionally it recomputes a random sample of every accepted part itself (`spot_check`). Then the normal export joins them.
//   helper (`nava ayudar HOST:PUERTO`): asks for a part, computes it (resumable), delivers it, asks again; stops when told.
//   brava_spot_check (`nava verificar`): recomputes a random sample of a .brava's chunks here and compares the bytes.
//
// The protocol is a few text lines plus raw bytes, written here on POSIX sockets (no external library). It carries no secret and
// trusts nothing it receives: sizes are fixed by the coordinator, every file is verified before use.
#pragma once
#include <atomic>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "nava/brava.hh"
#include "nava/document.hh"
#include "nava/export.hh"

namespace nava {

struct SpotCheck {
    std::uint64_t checked = 0;
    std::vector<std::uint64_t> wrong;   // chunks whose bytes differ from the recomputation
};
// Recomputes max(min_chunks, fraction of the finished chunks) chosen at random (seed) and compares bytes.
SpotCheck brava_spot_check(const Document& doc, const Brava& b, double fraction, std::uint64_t min_chunks, unsigned threads,
                           std::uint64_t seed, const Log& log = {});

struct CommunityOutput {
    bool dsd = true;
    unsigned multiple = 64;    // DSD: N x 44100 Hz
    std::uint32_t rate = 0;    // PCM: the rate (one .brava serves every format at that rate)
};

struct CoordinatorOptions {
    std::string nava_text;
    std::string base;                       // parts are kept as base.<dsdN|pcm-HZ>.parte-K-de-N.brava
    std::vector<CommunityOutput> outputs;
    int kernel = 3;                         // DSD kernel
    unsigned parts = 8;
    unsigned copies = 1;                    // identical copies from different helpers needed to accept a part
    double spot_check = 0.0;                // fraction of every accepted part recomputed here (0: none)
    unsigned threads = 0;                   // for the spot check
    std::string bind = "0.0.0.0";
    std::uint16_t port = 7737;              // 0: any free port (reported through on_listen)
    double linger_seconds = 15.0;           // after the last part, keep answering "done" at least this long (> the 10 s ESPERA),
    double linger_max_seconds = 120.0;      // and until every helper with a job out came back (spare copies), at most this long
    std::function<void(std::uint16_t)> on_listen;
    std::atomic<bool>* stop = nullptr;
};
struct CoordinatorResult {
    bool ok = false;
    std::string error;
    std::vector<std::string> files;         // the accepted parts, for `nava exportar --brava`
};
CoordinatorResult coordinate(const CoordinatorOptions& o, const Log& log = {});

struct HelperOptions {
    std::string host = "127.0.0.1";
    std::uint16_t port = 7737;
    std::string name;                       // shown to the coordinator (copies must come from different names); default: host name
    unsigned threads = 0;
    std::string workdir = ".";
    double retry_seconds = 30.0;            // when the coordinator does not answer
    int max_retries = 20;
    bool corrupt_for_test = false;          // tests only: deliver a false copy (one value changed, its SHA-256 recomputed)
};
// 0 when the coordinator says everything is done; 1 if it stops answering
int help_coordinator(const HelperOptions& o, const Log& log = {});

}  // namespace nava
