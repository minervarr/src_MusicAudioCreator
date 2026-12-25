// The ONE exporter: a `.nava` (a function) sampled to native DSD at any rate or to PCM of any depth and rate
// (author's msgs 36, 57, 76-78). Nothing is normalised, compressed, limited or clipped (msg 68): the only change of
// level is ONE constant, declared, reversible gain for the whole piece, never above 0 dB.
#pragma once
#include <cstdint>
#include <functional>
#include <ostream>
#include <string>
#include <vector>

#include "nava/document.hh"
#include "nava/wav.hh"

namespace nava {

struct ExportReport {
    std::vector<std::string> info;      // what was done, measured numbers
    std::vector<std::string> warnings;  // limits of the export, of the format and of the hardware
    double gain_db = 0.0;               // the constant declared gain (<= 0)
    bool ok = false;
    double music_seconds = 0.0;      // duration of the exported music
    double compute_seconds = 0.0;    // wall time of the export
    double estimated_seconds = 0.0;  // the estimate shown BEFORE computing (measured on a sample of the piece)
    std::string error;                  // when !ok
};

using Log = std::function<void(const std::string&)>;

struct DsdTarget {
    unsigned multiple = 128;        // DSD64 = 64 (x 44100 Hz); any positive integer
    int kernel = 3;                 // B-spline order of the exact integral (3: alias below the modulator floor, docs/17)
    int order = 7;                  // loop order
    double zeros_band_hz = -1.0;    // -1: 20 kHz up to DSD128, 100 kHz above; 0: every zero at DC
    double h_inf = 1.4;             // max|H| of the design (author's decision, msg 66)
    bool long_double = false;       // precision of the loop arithmetic (parameter, not a ceiling)
    double s_limit = 60.0;          // |s| above this = unstable loop (calibrated, docs/17)
    unsigned threads = 0;           // 0: all
    // The loop's input is the faithful reference (ReferenceDsd: complete function, certified values; docs/21). Its values can be kept
    // in a work file (resumable: an interrupted export continues where it stopped); empty: in memory.
    std::string work_path;
    std::string work_key;           // identity of the values (SHA-256 of the .nava, rate, kernel): a file with another key is redone
    // .brava (docs/24, msgs 101-102): work_path is a .brava; these fields say where else values come from and what to compute.
    std::vector<std::string> inputs;   // .brava from earlier runs or other computers: verified, then used; the missing chunks are computed here
    std::string legacy_path;           // .trabajo of the earlier program for this export: its finished chunks are imported once
    std::string nava_sha;              // SHA-256 of the .nava text (written in the .brava header, for the person)
    unsigned part = 0, parts = 0;      // values only: part k of N (1-based) into work_path, then stop (no audio); 0 = the whole export
    std::uint64_t part_unit = 0;       // parts are cut on multiples of this many chunks (0: 32 in PCM, one superblock; 1 in DSD)
    bool values_only = false;          // compute the values into work_path and stop, without audio (`nava brava`)
    bool keep_brava = false;           // mark the work .brava as made to be kept (`nava brava`)
    // Optional: the same bits also as DSDIFF (.dff) into this stream (never recomputed: the DSF and the DFF carry identical bits).
    std::ostream* dff = nullptr;
};

struct PcmTarget {
    WavFormat format{24, false};
    std::uint32_t rate = 48000;
    unsigned threads = 0;
    // resumable work file of the faithful PCM values (docs/23; as DsdTarget): empty = in memory
    std::string work_path;
    std::string work_key;
    // TPDF dither of the integer file (msg 87): -1 = automatic (on for integer widths up to 20 bits, where the last step is
    // above the noise of the best converters; off from 21 bits, where it would only add noise), 0 = off, 1 = on. Never in the master.
    int dither = -1;
    // .brava (docs/24, msgs 101-102): work_path is a .brava; these fields say where else values come from and what to compute.
    std::vector<std::string> inputs;   // .brava from earlier runs or other computers: verified, then used; the missing chunks are computed here
    std::string legacy_path;           // .trabajo of the earlier program for this export: its finished chunks are imported once
    std::string nava_sha;              // SHA-256 of the .nava text (written in the .brava header, for the person)
    unsigned part = 0, parts = 0;      // values only: part k of N (1-based) into work_path, then stop (no audio); 0 = the whole export
    std::uint64_t part_unit = 0;       // parts are cut on multiples of this many chunks (0: 32 in PCM, one superblock; 1 in DSD)
    bool values_only = false;          // compute the values into work_path and stop, without audio (`nava brava`)
    bool keep_brava = false;           // mark the work .brava as made to be kept (`nava brava`)
};

// How many values (DSD bits per channel, PCM frames) a faithful export of this piece has: the size of its .brava
std::uint64_t dsd_values_total(const Document& doc, unsigned multiple, int kernel);
std::uint64_t pcm_values_total(const Document& doc, std::uint32_t rate);
constexpr std::uint64_t kPcmPartUnit = 32;   // PCM parts are cut every 32 chunks (DSD: every chunk)

ExportReport export_dsd(const Document& doc, const DsdTarget& target, std::ostream& dsf, const Log& log = {});
ExportReport export_pcm(const Document& doc, const PcmTarget& target, std::ostream& wav, const Log& log = {});

}  // namespace nava
