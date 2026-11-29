use wide::f32x4;

#[inline(always)]
fn load4(slice: &[f32], offset: usize) -> f32x4 {
    f32x4::new([
        slice[offset],
        slice[offset + 1],
        slice[offset + 2],
        slice[offset + 3],
    ])
}

#[inline(always)]
fn store4(slice: &mut [f32], offset: usize, v: f32x4) {
    let arr: [f32; 4] = v.into();
    slice[offset] = arr[0];
    slice[offset + 1] = arr[1];
    slice[offset + 2] = arr[2];
    slice[offset + 3] = arr[3];
}

#[inline(always)]
fn fft2_x4(a_re: f32x4, a_im: f32x4, b_re: f32x4, b_im: f32x4) -> (f32x4, f32x4, f32x4, f32x4) {
    (a_re + b_re, a_im + b_im, a_re - b_re, a_im - b_im)
}

/// Computes a 16-point `f32` FFT on split `re` and `im` arrays of length 16.
pub fn fft16_split_wide<const INVERSE: bool>(
    in_re: &[f32; 16],
    in_im: &[f32; 16],
) -> ([f32; 16], [f32; 16]) {
    let mut rows_re = [[0.0f32; 8]; 2];
    let mut rows_im = [[0.0f32; 8]; 2];

    let mut row = 0;
    while row < 2 {
        let mut g_re = [0.0f32; 8];
        let mut g_im = [0.0f32; 8];
        let mut i = 0;
        while i < 8 {
            let src = row + 2 * i;
            g_re[i] = in_re[src];
            g_im[i] = in_im[src];
            i += 1;
        }

        let p0_re = f32x4::new([g_re[0], g_re[2], g_re[4], g_re[6]]);
        let p0_im = f32x4::new([g_im[0], g_im[2], g_im[4], g_im[6]]);
        let p1_re = f32x4::new([g_re[1], g_re[3], g_re[5], g_re[7]]);
        let p1_im = f32x4::new([g_im[1], g_im[3], g_im[5], g_im[7]]);

        let (s_re, s_im, d_re, d_im) = fft2_x4(p0_re, p0_im, p1_re, p1_im);
        let s_arr_re: [f32; 4] = s_re.into();
        let s_arr_im: [f32; 4] = s_im.into();
        let d_arr_re: [f32; 4] = d_re.into();
        let d_arr_im: [f32; 4] = d_im.into();

        let sign_im = if INVERSE { 1.0f32 } else { -1.0f32 };
        let inv_sqrt2 = core::f32::consts::FRAC_1_SQRT_2;

        let w_re = f32x4::new([1.0, inv_sqrt2, 0.0, -inv_sqrt2]);
        let w_im = f32x4::new([0.0, sign_im * inv_sqrt2, sign_im, sign_im * inv_sqrt2]);

        let even4_re = f32x4::new([s_arr_re[0], s_arr_re[1], s_arr_re[2], s_arr_re[3]]);
        let even4_im = f32x4::new([s_arr_im[0], s_arr_im[1], s_arr_im[2], s_arr_im[3]]);
        let odd4_re = f32x4::new([d_arr_re[0], d_arr_re[1], d_arr_re[2], d_arr_re[3]]);
        let odd4_im = f32x4::new([d_arr_im[0], d_arr_im[1], d_arr_im[2], d_arr_im[3]]);

        let tw_re = odd4_re * w_re - odd4_im * w_im;
        let tw_im = odd4_re * w_im + odd4_im * w_re;

        store4(&mut rows_re[row], 0, even4_re + tw_re);
        store4(&mut rows_im[row], 0, even4_im + tw_im);
        store4(&mut rows_re[row], 4, even4_re - tw_re);
        store4(&mut rows_im[row], 4, even4_im - tw_im);

        row += 1;
    }

    let mut out_re = [0.0f32; 16];
    let mut out_im = [0.0f32; 16];

    let sign = if INVERSE { 1.0f64 } else { -1.0f64 };

    let mut chunk = 0;
    while chunk < 2 {
        let base = chunk * 4;

        let r0_re = load4(&rows_re[0], base);
        let r0_im = load4(&rows_im[0], base);
        let a1_re = load4(&rows_re[1], base);
        let a1_im = load4(&rows_im[1], base);

        let mut tw_re_arr = [1.0f32; 4];
        let mut tw_im_arr = [0.0f32; 4];
        let mut lane = 0;
        while lane < 4 {
            let k = base + lane;
            if k > 0 {
                let angle = core::f64::consts::TAU * (k as f64) / 16.0;
                tw_re_arr[lane] = angle.cos() as f32;
                tw_im_arr[lane] = (sign * angle.sin()) as f32;
            }
            lane += 1;
        }

        let w_re = f32x4::new(tw_re_arr);
        let w_im = f32x4::new(tw_im_arr);

        let mul_re = a1_re * w_re - a1_im * w_im;
        let mul_im = a1_re * w_im + a1_im * w_re;

        let (t1_re, t1_im) = if chunk == 0 {
            let a_arr_re: [f32; 4] = a1_re.into();
            let a_arr_im: [f32; 4] = a1_im.into();
            let m_arr_re: [f32; 4] = mul_re.into();
            let m_arr_im: [f32; 4] = mul_im.into();
            (
                f32x4::new([a_arr_re[0], m_arr_re[1], m_arr_re[2], m_arr_re[3]]),
                f32x4::new([a_arr_im[0], m_arr_im[1], m_arr_im[2], m_arr_im[3]]),
            )
        } else {
            (mul_re, mul_im)
        };

        let (c0_re, c0_im, c1_re, c1_im) = fft2_x4(r0_re, r0_im, t1_re, t1_im);
        let c0r: [f32; 4] = c0_re.into();
        let c0i: [f32; 4] = c0_im.into();
        let c1r: [f32; 4] = c1_re.into();
        let c1i: [f32; 4] = c1_im.into();

        let mut l = 0;
        while l < 4 {
            let k = base + l;
            out_re[k] = c0r[l];
            out_im[k] = c0i[l];
            out_re[8 + k] = c1r[l];
            out_im[8 + k] = c1i[l];
            l += 1;
        }

        chunk += 1;
    }

    (out_re, out_im)
}
