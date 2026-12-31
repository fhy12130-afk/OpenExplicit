#include "metal_backend.hpp"
#include "metal_driver.hpp"
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <cstdio>

namespace fhy {
namespace metal_detail {

static bool usable(id<MTLDevice> device) {
    if (@available(macOS 11.0, *))
        return device && device.hasUnifiedMemory && [device supportsFamily:MTLGPUFamilyApple7];
    return false;
}

static id<MTLDevice> select_device() {
    id<MTLDevice> device=MTLCreateSystemDefaultDevice();
    if (usable(device)) return device;
    for (id<MTLDevice> other in MTLCopyAllDevices())
        if (usable(other)) return other;
    return nil;
}

static std::runtime_error failure(const char* operation, NSError* error) {
    return std::runtime_error(std::string("Metal ")+operation+
        (error ? std::string(": ")+error.localizedDescription.UTF8String : " failed"));
}

// Pipeline compilation is independent of the mesh and is amortized across
// solves. Each concurrent solve has its own queue, encoder and shared memory.
struct Pipelines {
    id<MTLDevice> device=select_device();
    id<MTLComputePipelineState> hex, node;

    Pipelines() {
        if (!device) throw std::runtime_error("No Apple Silicon Metal GPU is available");
        MTLCompileOptions* options=[MTLCompileOptions new];
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 150000
        if (@available(macOS 15.0, *)) {
            options.mathMode=MTLMathModeSafe;
            options.mathFloatingPointFunctions=MTLMathFloatingPointFunctionsPrecise;
        } else
#endif
        {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
            options.fastMathEnabled=NO;
#pragma clang diagnostic pop
        }
        NSError* error=nil;
        NSString* source=[NSString stringWithUTF8String:shader_source().c_str()];
        id<MTLLibrary> library=[device newLibraryWithSource:source options:options error:&error];
        if (!library) throw failure("MSL compilation",error);
        hex=compile(library,@"hex8");
        node=compile(library,@"advance_nodes");
    }

    id<MTLComputePipelineState> compile(id<MTLLibrary> library, NSString* name) const {
        id<MTLFunction> fn=[library newFunctionWithName:name];
        if (!fn) throw failure(name.UTF8String,nil);
        NSError* error=nil;
        auto pipeline=[device newComputePipelineStateWithFunction:fn error:&error];
        if (!pipeline) throw failure(name.UTF8String,error);
        return pipeline;
    }
};

static const Pipelines& pipelines() {
    static const Pipelines compiled;
    return compiled;
}

struct Metal {
    const Pipelines& gpu=pipelines();
    id<MTLCommandQueue> queue=[gpu.device newCommandQueue];
    id<MTLBuffer> bindings[16]{};
    id<MTLCommandBuffer> commands=nil;
    id<MTLComputeCommandEncoder> encoder=nil;
    std::size_t bytes=0;

    Metal() {
        if (!queue) throw failure("command queue",nil);
    }

    void* allocate(int slot,std::size_t size) {
        size=std::max<std::size_t>(size,16);
        if (size>gpu.device.maxBufferLength)
            throw std::length_error("Metal buffer exceeds maxBufferLength");
        bindings[slot]=[gpu.device newBufferWithLength:size options:MTLResourceStorageModeShared];
        if (!bindings[slot]) throw failure("shared buffer allocation",nil);
        bytes+=size;
        return bindings[slot].contents;
    }

    void begin() {
        @autoreleasepool {
            commands=[queue commandBuffer];
            encoder=[commands computeCommandEncoder];
            if (!encoder) throw failure("command encoding",nil);
            for (int i=1;i<=15;++i) [encoder setBuffer:bindings[i] offset:0 atIndex:i];
        }
    }

    void dispatch(bool elements,const Params& p,int count) {
        auto pipeline=elements ? gpu.hex : gpu.node;
        [encoder setComputePipelineState:pipeline];
        [encoder setBytes:&p length:sizeof(p) atIndex:0];
        const NSUInteger width=std::min<NSUInteger>(128,pipeline.maxTotalThreadsPerThreadgroup);
        [encoder dispatchThreads:MTLSizeMake(count,1,1) threadsPerThreadgroup:MTLSizeMake(width,1,1)];
    }

    void finish() {
        @autoreleasepool {
            [encoder endEncoding];
            [commands commit];
            [commands waitUntilCompleted];
            if (commands.status!=MTLCommandBufferStatusCompleted)
                throw failure("command buffer execution",commands.error);
            encoder=nil;
            commands=nil;
        }
    }
};

} // namespace metal_detail

std::vector<MetalDeviceSummary> probe_metal_gpus() {
    @autoreleasepool {
        std::vector<MetalDeviceSummary> devices;
        auto append=[&](id<MTLDevice> device) {
            if (!metal_detail::usable(device)) return;
            MetalDeviceSummary summary{};
            summary.index=int(devices.size());
            std::snprintf(summary.name,sizeof(summary.name),"%s",device.name.UTF8String);
            summary.recommended_working_set_mb=device.recommendedMaxWorkingSetSize/(1024*1024);
            summary.unified_memory=true;
            summary.max_threads_per_group=int(device.maxThreadsPerThreadgroup.width);
            devices.push_back(summary);
        };
        for (id<MTLDevice> device in MTLCopyAllDevices()) append(device);
        if (devices.empty()) append(MTLCreateSystemDefaultDevice());
        return devices;
    }
}

bool metal_gpu_available() {
    @autoreleasepool { return metal_detail::select_device()!=nil; }
}

bool metal_supports_bar(const SolverConfig& cfg,std::string* reason) {
    if (reason) reason->clear();
    const char* feature=nullptr;
    if (cfg.material!=MaterialModel::Elastic && cfg.material!=MaterialModel::J2Plastic &&
        cfg.material!=MaterialModel::KCConcrete)
        feature="this material (supported: MAT_001, MAT_003/024 and MAT_072R3)";
    else if (cfg.history_size()) feature="extended material history or EOS";
    if (feature && reason) *reason=std::string("Metal v1 does not support ")+feature;
    return !feature;
}

bool metal_supports_structural(const StructuralModel<float>& m,std::string* reason) {
    auto reject=[&](const char* feature) {
        if (reason) *reason=std::string("Metal v1 does not support ")+feature;
        return false;
    };
    if (m.cfg.subcycle_max_ratio>1) return reject("multi-rate subcycling");
    if (m.implicit.enabled || m.implicit.post_modal || m.implicit.neig || m.implicit.buckling_modes)
        return reject("implicit, modal or buckling analysis");
    if (m.multiphysics.thermal() || m.multiphysics.pore) return reject("multiphysics");
    if (m.contact || !m.contacts.empty() || !m.rigid_contact_faces.empty() ||
        !m.rigid_contact_nodes.empty()) return reject("contact");
    if (!m.shells.empty()) return reject("shells");
    if (!m.beams.empty() || m.cbis) return reject("beams or CBIS");
    if (!m.discrete.empty() || !m.point_masses.empty()) return reject("discrete elements or point masses");
    if (!m.rigid_bodies.empty()) return reject("rigid bodies");
    if (!m.beam_x.empty() || !m.shared_nodes.empty()) return reject("six-DOF beam nodes");
    if (!m.applied.faces.empty() || !m.applied.blasts.empty())
        return reject("surface pressure, blast or non-reflecting boundaries");
    if (m.solid.nodes.empty()) return reject("a model without Hex8 solids");
    for (const auto form:m.solid.forms)
        if (form!=SolidForm::Hex8_1Pt && form!=SolidForm::Hex8_8Pt)
            return reject("non-Hex8 solids (use ELFORM=1 or 2)");
    if (m.solid_materials.empty()) return metal_supports_bar(m.cfg,reason);
    for (const auto& cfg:m.solid_materials) if (!metal_supports_bar(cfg,reason)) return false;
    return true;
}

Result solve_metal_bar_fp32(const Mesh<float>& m,const SolverConfig& cfg,
                            const Checkpoint<float>* initial,Checkpoint<float>* final_state,
                            BarOutput<float>* output) {
    @autoreleasepool {
        std::string reason;
        if (!metal_supports_bar(cfg,&reason)) throw std::invalid_argument(reason);
        return metal_detail::bar<metal_detail::Metal>(m,cfg,initial,final_state,output);
    }
}

StructuralResult<float> solve_metal_structural_fp32(const StructuralModel<float>& m,
                           const StructuralState<float>* initial,StructuralOutput<float>* output) {
    @autoreleasepool {
        std::string reason;
        if (!metal_supports_structural(m,&reason)) throw std::invalid_argument(reason);
        return metal_detail::structural<metal_detail::Metal>(m,initial,output);
    }
}

} // namespace fhy
