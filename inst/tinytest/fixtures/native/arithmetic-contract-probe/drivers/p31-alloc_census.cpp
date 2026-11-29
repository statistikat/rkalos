// m26 arithmetic-contract probe: LD_PRELOAD allocation census. Counts
// operator new / new[] calls and bytes (item-30 allocation-census role) plus
// malloc; size-histogram buckets. Measurement-only scratch.
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <new>

namespace {

struct Buckets {
    unsigned long long calls = 0, bytes = 0;
    unsigned long long hist[16] = {}; // bucket by size range: [0,16),[16,32)...[64K,inf)
};

Buckets g_new, g_newa, g_malloc;

void note(Buckets& b, std::size_t size) {
    ++b.calls;
    b.bytes += size;
    unsigned bucket = 15;
    if (size < 65536) {
        bucket = 0;
        std::size_t edge = 16;
        while (size >= edge && bucket < 15) { ++bucket; edge *= 2; }
    }
    ++b.hist[bucket];
}

void report() __attribute__((destructor));
void report() {
    fprintf(stderr, "P31-ALLOC-CENSUS\n");
    const Buckets* bs[3] = {&g_new, &g_newa, &g_malloc};
    const char* names[3] = {"operator_new", "operator_new_array", "malloc"};
    for (int i = 0; i < 3; ++i) {
        fprintf(stderr, "ALLOC %s calls=%llu bytes=%llu hist=", names[i],
                bs[i]->calls, bs[i]->bytes);
        for (int h = 0; h < 16; ++h) fprintf(stderr, "%llu,", bs[i]->hist[h]);
        fprintf(stderr, "\n");
    }
    fflush(stderr);
}

} // namespace

void* operator new(std::size_t size) {
    note(g_new, size);
    void* p = std::malloc(size == 0 ? 1 : size);
    if (!p) throw std::bad_alloc();
    return p;
}

void* operator new[](std::size_t size) {
    note(g_newa, size);
    void* p = std::malloc(size == 0 ? 1 : size);
    if (!p) throw std::bad_alloc();
    return p;
}

void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
void* operator new(std::size_t size, std::align_val_t al) {
    note(g_new, size);
    void* p = nullptr;
    if (posix_memalign(&p, static_cast<std::size_t>(al), size == 0 ? 1 : size) != 0)
        throw std::bad_alloc();
    return p;
}
void* operator new[](std::size_t size, std::align_val_t al) {
    note(g_newa, size);
    void* p = nullptr;
    if (posix_memalign(&p, static_cast<std::size_t>(al), size == 0 ? 1 : size) != 0)
        throw std::bad_alloc();
    return p;
}
void operator delete(void* p, std::align_val_t) noexcept { std::free(p); }
void operator delete[](void* p, std::align_val_t) noexcept { std::free(p); }
void operator delete(void* p, std::size_t, std::align_val_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t, std::align_val_t) noexcept { std::free(p); }
