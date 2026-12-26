// CUPTI activity collector for the untimed Flow verification runs.
// Delivered kernel activities with device start/end times prove execution.
#include <cupti.h>
#include <cxxabi.h>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <map>
#include <mutex>
#include <string>

namespace {
struct Record {
    std::uint64_t launches = 0, time_ns = 0;
};
std::map<std::string, Record> kernels;
std::mutex lock;

void CUPTIAPI request(std::uint8_t** buffer, std::size_t* size, std::size_t* max_records) {
    *size = 2 << 20;
    *max_records = 0;
    *buffer = static_cast<std::uint8_t*>(std::malloc(*size));
}

void CUPTIAPI consume(CUcontext, std::uint32_t, std::uint8_t* buffer, std::size_t, std::size_t valid) {
    std::lock_guard<std::mutex> guard(lock);
    CUpti_Activity* activity = nullptr;
    while (cuptiActivityGetNextRecord(buffer, valid, &activity) == CUPTI_SUCCESS) {
        if (activity->kind != CUPTI_ACTIVITY_KIND_CONCURRENT_KERNEL) continue;
        auto* kernel = reinterpret_cast<CUpti_ActivityKernel9*>(activity);
        if (kernel->name && kernel->end > kernel->start) {
            auto& record = kernels[kernel->name];
            ++record.launches;
            record.time_ns += kernel->end - kernel->start;
        }
    }
    std::free(buffer);
}

void report() {
    cuptiActivityFlushAll(1);
    std::lock_guard<std::mutex> guard(lock);
    auto* file = std::fopen("kernels.tsv", "w");
    if (!file) return;
    for (const auto& [symbol, record] : kernels) {
        auto* demangled = abi::__cxa_demangle(symbol.c_str(), nullptr, nullptr, nullptr);
        std::fprintf(file, "%lu\t%lu\t%s\n", record.launches, record.time_ns,
                     demangled ? demangled : symbol.c_str());
        std::free(demangled);
    }
    std::fclose(file);
}
}

extern "C" int InitializeInjection() {
    if (cuptiActivityRegisterCallbacks(request, consume) != CUPTI_SUCCESS) return 0;
    if (cuptiActivityEnable(CUPTI_ACTIVITY_KIND_CONCURRENT_KERNEL) != CUPTI_SUCCESS) return 0;
    std::atexit(report);
    return 1;
}
