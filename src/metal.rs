//! Mac-only shared-memory sparse product. Keep the original f64 matrix for
//! preconditioning, checking convergence, and retrying an inaccurate solve.
use crate::linear::{Block, V};
use std::ffi::{c_char, c_void};
use std::ptr::null_mut;
type Pair = [f32; 2];
extern "C" {
    fn darcy_metal_new(
        src: *const c_char,
        row: *const u32,
        col: *const u32,
        n: u32,
        nnz: u32,
        mapped: *mut *mut Pair,
    ) -> *mut c_void;
    fn darcy_metal_run(ctx: *mut c_void) -> i32;
    fn darcy_metal_free(ctx: *mut c_void);
}

pub(crate) struct Product {
    ctx: *mut c_void,
    mapped: [*mut Pair; 3],
    cells: usize,
    blocks: usize,
    pub products: usize,
    pub retries: usize,
    pub failed: bool,
}

fn split(value: f64) -> Pair {
    let hi = value as f32;
    [hi, (value - hi as f64) as f32]
}

impl Product {
    pub fn new(rows: &[usize], cols: &[usize]) -> Result<Self, String> {
        let cells = rows.len().saturating_sub(1);
        let blocks = cols.len();
        if cells == 0
            || cells > u32::MAX as usize / 3
            || blocks > u32::MAX as usize / 9
            || rows[0] != 0
            || rows[cells] != blocks
            || rows.windows(2).any(|w| w[0] >= w[1])
            || cols.iter().any(|&c| c >= cells)
        {
            return Err("invalid Metal BSR graph".into());
        }
        let src = concat!(include_str!("../metal/blocks.metal"), "\0");
        let row: Vec<u32> = rows.iter().map(|&i| i as u32).collect();
        let col: Vec<u32> = cols.iter().map(|&i| i as u32).collect();
        let mut mapped = [null_mut(); 3];
        // SAFETY: lengths and indices are validated above. The constructor
        // copies the input arrays before returning a retained context.
        let ctx = unsafe {
            darcy_metal_new(
                src.as_ptr().cast(),
                row.as_ptr(),
                col.as_ptr(),
                cells as u32,
                blocks as u32,
                mapped.as_mut_ptr(),
            )
        };
        if ctx.is_null() {
            return Err("Metal device, pipeline or buffer allocation unavailable".into());
        }
        Ok(Self {
            ctx,
            mapped,
            cells,
            blocks,
            products: 0,
            retries: 0,
            failed: false,
        })
    }
    pub fn upload(&mut self, a: &[Block]) {
        assert_eq!(a.len(), self.blocks);
        // SAFETY: buffer 2 is allocated for 9 pairs per block. No pending commands.
        let dst = unsafe { std::slice::from_raw_parts_mut(self.mapped[0], a.len() * 9) };
        for (d, b) in dst.chunks_exact_mut(9).zip(a) {
            for (r, v) in d.chunks_exact_mut(3).zip(b.0) {
                r.copy_from_slice(&v.0.map(split))
            }
        }
    }
    pub fn apply(&mut self, x: &[V], y: &mut [V]) -> Option<()> {
        assert_eq!((x.len(), y.len()), (self.cells, self.cells));
        // SAFETY: the two vector buffers have 3 pairs per cell. The synchronous
        // command completes before reading or reusing either array on the CPU.
        let src = unsafe { std::slice::from_raw_parts_mut(self.mapped[1], 3 * self.cells) };
        for (s, v) in src.chunks_exact_mut(3).zip(x) {
            s.copy_from_slice(&v.0.map(split))
        }
        if unsafe { darcy_metal_run(self.ctx) } == 0 {
            self.failed = true;
            return None;
        }
        self.products += 1;
        let out = unsafe { std::slice::from_raw_parts(self.mapped[2], 3 * self.cells) };
        for (s, v) in out.chunks_exact(3).zip(y) {
            *v = V(std::array::from_fn(|i| s[i][0] as f64 + s[i][1] as f64));
        }
        Some(())
    }
}
impl Drop for Product {
    fn drop(&mut self) {
        // SAFETY: the retained ObjC context is uniquely owned until drop.
        unsafe { darcy_metal_free(self.ctx) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn invalid_shape_is_rejected_before_dispatch() {
        assert!(Product::new(&[0, 1], &[2]).is_err());
        assert!(Product::new(&[0, 1, 0], &[]).is_err());
    }
    #[test]
    #[ignore = "requires a physical Apple GPU"]
    fn mixed_sign_cancellation_and_reuse() {
        let mut kernel = Product::new(&[0, 2, 3], &[0, 1, 1]).unwrap();
        let a = Block([V([1.000000001, 0., 0.]), V([0., 2., 1.]), V([-1., 2., 3.])]);
        let b = Block([V([-1., 0., 0.]), V([0., 0., 0.]), V([1., 1., 0.])]);
        let mut dst = [V::default(); 2];
        for scale in [1., 0.03125, 100.] {
            kernel.upload(&[a, b, a]);
            kernel
                .apply(
                    &[V([1., 2., -3.]) * scale, V([1., 4., 2.]) * scale],
                    &mut dst,
                )
                .unwrap();
            for (i, t) in [1e-9, 1., -1., 1.000000001, 10., 13.].iter().enumerate() {
                assert!(
                    (dst[i / 3].0[i % 3] - t * scale).abs() < 1e-12 * scale,
                    "{dst:?}"
                );
            }
        }
        assert_eq!(kernel.products, 3);
    }
}

#[cfg(test)]
mod precision {
    use super::*;
    use crate::linear::System;

    #[test]
    #[ignore = "requires a physical Apple GPU"]
    fn out_of_range_product_retries_in_double_precision() {
        let mut system = System::new(vec![vec![]]);
        system.metal = Some(Product::new(&system.row, &system.col).unwrap());
        system.a[0] = Block([V([1., 0., 0.]), V([0., 1., 0.]), V([0., 0., 1.])]);
        system.rhs[0] = V([1e50, -1e50, 2.]);
        assert!(system.solve(1e-10, 10).is_some());
        let count = system.metal.as_ref().unwrap();
        assert!(count.products > 0);
        assert_eq!(count.retries, 1);
        assert_eq!(system.x[0].0, system.rhs[0].0);
    }
}
