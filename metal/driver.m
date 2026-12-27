#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

@interface DarcyKernel : NSObject {
@public
    id<MTLComputePipelineState> pipeline;
    id<MTLCommandQueue> queue;
    id<MTLBuffer> buffers[5];
    NSUInteger cells;
}
@end
@implementation DarcyKernel
@end

// The Rust owner holds one retained reference. Buffers are shared and
// remain mapped for this fixed graph. Dispatch is synchronous.
void *darcy_metal_new(const char *src, const uint32_t *row, const uint32_t *col,
                      uint32_t n, uint32_t nnz, void **mapped) {
    @autoreleasepool {
        id<MTLDevice> dev = MTLCreateSystemDefaultDevice() ?: MTLCopyAllDevices().firstObject;
        // dispatchThreads requires nonuniform threadgroup sizes.
        if (!dev || ![dev supportsFamily:MTLGPUFamilyMac2]) return NULL;
        NSError *error = nil;
        MTLCompileOptions *options = [MTLCompileOptions new];
        // Preserve the rounding steps in the compensated accumulator.
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 150000
        if (@available(macOS 15.0, *)) options.mathMode = MTLMathModeSafe;
        else
#endif
            options.fastMathEnabled = NO;
        id<MTLLibrary> lib = [dev newLibraryWithSource:[NSString stringWithUTF8String:src]
                                              options:options error:&error];
        if (!lib) { NSLog(@"Darcy Metal compilation failed: %@", error); return NULL; }
        id<MTLFunction> fn = [lib newFunctionWithName:@"bsr3"];
        if (!fn) return NULL;
        DarcyKernel *ctx = [DarcyKernel new];
        ctx->pipeline = [dev newComputePipelineStateWithFunction:fn error:&error];
        ctx->queue = [dev newCommandQueue];
        ctx->cells = n;
        if (!ctx->pipeline || !ctx->queue) return NULL;
        NSUInteger sizes[] = {((NSUInteger)n+1)*4, (NSUInteger)nnz*4, (NSUInteger)nnz*72,
                              (NSUInteger)n*24, (NSUInteger)n*24};
        for (int i=0; i<5; ++i) {
            ctx->buffers[i] = [dev newBufferWithLength:sizes[i] options:MTLResourceStorageModeShared];
            if (!ctx->buffers[i]) return NULL;
        }
        memcpy(ctx->buffers[0].contents, row, sizes[0]);
        memcpy(ctx->buffers[1].contents, col, sizes[1]);
        for (int i=0; i<3; ++i) mapped[i] = ctx->buffers[2+i].contents;
        fprintf(stderr, "Darcy Metal: %s, %u cells, %u blocks\n", dev.name.UTF8String, n, nnz);
        return (__bridge_retained void *)ctx;
    }
}

int darcy_metal_run(void *handle) {
    @autoreleasepool {
        DarcyKernel *ctx = (__bridge DarcyKernel *)handle;
        id<MTLCommandBuffer> cmd = [ctx->queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        if (!enc) return 0;
        [enc setComputePipelineState:ctx->pipeline];
        for (int i=0; i<5; ++i) [enc setBuffer:ctx->buffers[i] offset:0 atIndex:i];
        NSUInteger width = MIN(128,ctx->pipeline.maxTotalThreadsPerThreadgroup);
        [enc dispatchThreads:MTLSizeMake(ctx->cells,1,1)
            threadsPerThreadgroup:MTLSizeMake(width,1,1)];
        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];
        if (cmd.status != MTLCommandBufferStatusCompleted) {
            NSLog(@"Darcy Metal failed: %@",cmd.error);
            return 0;
        }
        return 1;
    }
}

void darcy_metal_free(void *handle) {
    @autoreleasepool {
        DarcyKernel *ctx = (__bridge_transfer DarcyKernel *)handle;
        (void)ctx;
    }
}
