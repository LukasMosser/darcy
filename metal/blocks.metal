#include <metal_stdlib>
using namespace metal;

// A = high(A) + low(A). A single float loses small pressure differences in
// nearly cancelling block rows. Keep the product roundoff and the low parts.
inline float2 sum_2(float2 acc, float value) {
    float hi = acc.x + value;
    float tmp = hi - acc.x;
    float lo = (acc.x - (hi - tmp)) + (value - tmp);
    return float2(hi, acc.y + lo);
}

kernel void bsr3(device const uint *row [[buffer(0)]],
                 device const uint *col [[buffer(1)]],
                 device const float2 *a [[buffer(2)]],
                 device const float2 *x [[buffer(3)]],
                 device float2 *out [[buffer(4)]],
                 uint i [[thread_position_in_grid]]) {
    float2 result[3] = {float2(0), float2(0), float2(0)};
    for (uint k = row[i]; k < row[i+1]; ++k) {
        for (uint j = 0; j < 3; ++j) {
            float2 v = x[3*col[k]+j];
            for (uint m = 0; m < 3; ++m) {
                float2 w = a[9*k+3*m+j];
                float p = w.x * v.x;
                float e = fma(w.x, v.x, -p);
                result[m] = sum_2(result[m], p);
                result[m].y += (e + w.x*v.y) + w.y*v.x;
            }
        }
    }
    for (uint m = 0; m < 3; ++m) out[3*i+m] = result[m];
}
