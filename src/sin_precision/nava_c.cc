#include "nava/nava_c.h"

#include <cstdio>
#include <cstring>
#include <new>
#include <span>
#include <string>

#include "nava/parser.hh"
#include "nava/render.hh"

struct nava_doc { nava::Document doc; };

extern "C" {

nava_doc* nava_open(const char* data, size_t len, char* err, size_t err_len) {
    auto set_err = [&](const std::string& m) {
        if (err && err_len) { std::strncpy(err, m.c_str(), err_len - 1); err[err_len - 1] = 0; }
    };
    if (!data) { set_err("sin datos"); return nullptr; }
    auto r = nava::parse(std::string_view(data, len));
    if (!r) {
        set_err("linea " + std::to_string(r.error().line) + ", columna " + std::to_string(r.error().column) + ": " + r.error().message);
        return nullptr;
    }
    auto* d = new (std::nothrow) nava_doc{std::move(*r)};
    if (!d) set_err("sin memoria");
    return d;
}

uint64_t nava_duration_frames(const nava_doc* d, uint32_t rate) { return d ? nava::duration_frames(d->doc, rate) : 0; }

void nava_render(const nava_doc* d, uint32_t rate, uint64_t first, uint64_t count, double* out) {
    if (!d || !out) return;
    nava::render(d->doc, rate, first, count, std::span<double>(out, 2 * count));
}

void nava_close(nava_doc* d) { delete d; }

}
