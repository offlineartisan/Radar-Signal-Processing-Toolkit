//! Optional FFI bridge to the proved Rattle `radar_toolkit` kernels.
//!
//! Runtime selection via `RADAR_RATTLE`:
//! - `rust` (default): pure-Rust Bucket A backport
//! - `base`: proved scalar Rattle kernels (`radar_base`)
//! - `opt` | `all`: proved AVX2/SIMD Rattle kernels (`radar_opt`)

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RattleMode {
    Rust,
    Base,
    Opt,
}

#[inline]
pub fn current_mode() -> RattleMode {
    match std::env::var("RADAR_RATTLE").ok().as_deref().map(str::trim) {
        Some("base") => RattleMode::Base,
        Some("opt") | Some("all") => RattleMode::Opt,
        _ => RattleMode::Rust,
    }
}

unsafe extern "C" {
    fn radar_rattle_cfar_detect_base(
        profile_ptr: *const f64,
        profile_len: usize,
        out_idx_ptr: *mut u32,
        out_idx_len: usize,
        n: usize,
        g: usize,
        t: usize,
        alpha: f64,
        method: u32,
    ) -> usize;

    fn radar_rattle_matched_filter_base(
        sig_re_ptr: *const f64,
        sig_re_len: usize,
        sig_im_ptr: *const f64,
        sig_im_len: usize,
        ref_re_ptr: *const f64,
        ref_re_len: usize,
        ref_im_ptr: *const f64,
        ref_im_len: usize,
        out_re_ptr: *mut f64,
        out_re_len: usize,
        out_im_ptr: *mut f64,
        out_im_len: usize,
        sig_len: usize,
        ref_len: usize,
    );

    fn radar_rattle_cfar_detect_opt(
        profile_ptr: *const f64,
        profile_len: usize,
        out_idx_ptr: *mut u32,
        out_idx_len: usize,
        n: usize,
        g: usize,
        t: usize,
        alpha: f64,
        method: u32,
    ) -> usize;

    fn radar_rattle_matched_filter_opt(
        sig_re_ptr: *const f64,
        sig_re_len: usize,
        sig_im_ptr: *const f64,
        sig_im_len: usize,
        ref_re_ptr: *const f64,
        ref_re_len: usize,
        ref_im_ptr: *const f64,
        ref_im_len: usize,
        out_re_ptr: *mut f64,
        out_re_len: usize,
        out_im_ptr: *mut f64,
        out_im_len: usize,
        sig_len: usize,
        ref_len: usize,
    );

    fn radar_rattle_radix2_stage_opt(
        re_ptr: *mut f64,
        re_len: usize,
        im_ptr: *mut f64,
        im_len: usize,
        tw_re_ptr: *const f64,
        tw_re_len: usize,
        tw_im_ptr: *const f64,
        tw_im_len: usize,
        n: usize,
        half: usize,
    );

    fn radar_rattle_cpx_mag_batch_opt(
        re_ptr: *const f64,
        re_len: usize,
        im_ptr: *const f64,
        im_len: usize,
        out_ptr: *mut f64,
        out_len: usize,
        n: usize,
    );
}

#[inline]
pub fn cfar_detect(
    mode: RattleMode,
    profile: &[f64],
    out_idx: &mut [u32],
    g: usize,
    t: usize,
    alpha: f64,
    method: u32,
) -> usize {
    let n = profile.len();
    unsafe {
        match mode {
            RattleMode::Base => radar_rattle_cfar_detect_base(
                profile.as_ptr(),
                n,
                out_idx.as_mut_ptr(),
                out_idx.len(),
                n,
                g,
                t,
                alpha,
                method,
            ),
            RattleMode::Opt => radar_rattle_cfar_detect_opt(
                profile.as_ptr(),
                n,
                out_idx.as_mut_ptr(),
                out_idx.len(),
                n,
                g,
                t,
                alpha,
                method,
            ),
            RattleMode::Rust => unreachable!(),
        }
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
pub fn matched_filter(
    mode: RattleMode,
    sig_re: &[f64],
    sig_im: &[f64],
    ref_re: &[f64],
    ref_im: &[f64],
    out_re: &mut [f64],
    out_im: &mut [f64],
) {
    let sig_len = sig_re.len();
    let ref_len = ref_re.len();
    unsafe {
        match mode {
            RattleMode::Base => radar_rattle_matched_filter_base(
                sig_re.as_ptr(),
                sig_len,
                sig_im.as_ptr(),
                sig_im.len(),
                ref_re.as_ptr(),
                ref_len,
                ref_im.as_ptr(),
                ref_im.len(),
                out_re.as_mut_ptr(),
                out_re.len(),
                out_im.as_mut_ptr(),
                out_im.len(),
                sig_len,
                ref_len,
            ),
            RattleMode::Opt => radar_rattle_matched_filter_opt(
                sig_re.as_ptr(),
                sig_len,
                sig_im.as_ptr(),
                sig_im.len(),
                ref_re.as_ptr(),
                ref_len,
                ref_im.as_ptr(),
                ref_im.len(),
                out_re.as_mut_ptr(),
                out_re.len(),
                out_im.as_mut_ptr(),
                out_im.len(),
                sig_len,
                ref_len,
            ),
            RattleMode::Rust => unreachable!(),
        }
    }
}

#[inline]
pub fn radix2_stage_opt(
    re: &mut [f64],
    im: &mut [f64],
    tw_re: &[f64],
    tw_im: &[f64],
    n: usize,
    half: usize,
) {
    unsafe {
        radar_rattle_radix2_stage_opt(
            re.as_mut_ptr(),
            re.len(),
            im.as_mut_ptr(),
            im.len(),
            tw_re.as_ptr(),
            tw_re.len(),
            tw_im.as_ptr(),
            tw_im.len(),
            n,
            half,
        );
    }
}

#[inline]
pub fn cpx_mag_batch_opt(re: &[f64], im: &[f64], out: &mut [f64], n: usize) {
    unsafe {
        radar_rattle_cpx_mag_batch_opt(
            re.as_ptr(),
            re.len(),
            im.as_ptr(),
            im.len(),
            out.as_mut_ptr(),
            out.len(),
            n,
        );
    }
}
