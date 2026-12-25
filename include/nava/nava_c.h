/* C interface to the .nava renderer, so a C++17 host (audio_engine) can use it. */
#ifndef NAVA_C_H
#define NAVA_C_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

typedef struct nava_doc nava_doc;

/* Returns NULL on error and writes a message into err (if err_len > 0). */
nava_doc* nava_open(const char* data, size_t len, char* err, size_t err_len);
uint64_t  nava_duration_frames(const nava_doc* doc, uint32_t rate);
/* out_stereo holds 2*count doubles, interleaved L,R. */
void      nava_render(const nava_doc* doc, uint32_t rate, uint64_t first, uint64_t count, double* out_stereo);
void      nava_close(nava_doc* doc);

#ifdef __cplusplus
}
#endif
#endif
