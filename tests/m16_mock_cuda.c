// Built as two independent shared libraries by m16_mock_loader.py.
#include "gpu/cuda_plugin_api.hpp"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef MOCK_DRIVER
int cuInit(unsigned flags) { return flags || getenv("MOCK_INIT_FAILURE"); }
int cuDeviceGetCount(int* n) { *n = 2; return 0; }
int cuDeviceGet(int* id, int index) { *id = index; return 0; }
int cuDeviceGetName(char* name, int size, int id) {
    snprintf(name, (size_t)size, "Driver %d", id);
    return 0;
}
int cuDeviceTotalMem_v2(size_t* size, int id) {
    *size = (size_t)(8 + id) << 30;
    return 0;
}
int cuDeviceGetAttribute(int* value, int attr, int id) {
    *value = attr == 75 ? 8 : 6 + id;
    return 0;
}
#else
static int probe(CudaDeviceSummary* out, int max_count) {
    if (!out) return 2;
    for (int i = 0; i < max_count; ++i) {
        out[i].index = i;
        snprintf(out[i].name, sizeof(out[i].name), "Plugin %d", i);
        out[i].vram_total_mb = 8192;
        out[i].vram_free_mb = 4096;
        out[i].compute_major = 8;
        out[i].compute_minor = 9;
    }
    return max_count;
}

// Return a controlled solver error to distinguish a dispatch from a CPU retry.
static int bar(const void* a, const void* b, const void* c, void* d, void* e, void* f, char* error) {
    (void)a; (void)b; (void)c; (void)d; (void)e; (void)f;
    strcpy(error, "fixture bar");
    return 1;
}
static int structural(const void* a, const void* b, void* c, void* d, char* error) {
    (void)a; (void)b; (void)c; (void)d;
    strcpy(error, "fixture structural");
    return 1;
}
static const void* implicit_ops(void) { return NULL; }

const OpenExplicitCudaVtable* openexplicit_cuda_api(void) {
    static OpenExplicitCudaVtable table = {
        OPENEXPLICIT_CUDA_ABI_VERSION, probe, bar, bar, structural, structural, implicit_ops
    };
    if (getenv("MOCK_BAD_ABI")) ++table.abi_version;
    if (getenv("MOCK_MISSING_SLOT")) table.run_structural_fp32 = NULL;
    if (getenv("MOCK_FORBID_PLUGIN")) abort();
    return &table;
}
#endif
