use gedk::prelude::*;

/// Minimal headless-safe GEDK view reporting active `radar_toolkit` configuration.
pub struct RadarToolkitView {
    pub backend: &'static str,
    pub cfar_method: &'static str,
    pub cfar_cells: usize,
    pub mf_len: usize,
    pub mf_ref_len: usize,
    pub rd_pulses: usize,
    pub rd_samples: usize,
}

impl Default for RadarToolkitView {
    fn default() -> Self {
        Self {
            backend: "rust",
            cfar_method: "ca/go/so",
            cfar_cells: 4096,
            mf_len: 256,
            mf_ref_len: 32,
            rd_pulses: 32,
            rd_samples: 256,
        }
    }
}

impl Render for RadarToolkitView {
    fn render(&mut self, _window: &mut Window, _cx: &mut Context<Self>) -> impl IntoElement {
        div().flex().flex_col().child(format!(
            "radar_toolkit [{}] cfar={} N={} mf={}x{} rd={}x{}",
            self.backend,
            self.cfar_method,
            self.cfar_cells,
            self.mf_len,
            self.mf_ref_len,
            self.rd_pulses,
            self.rd_samples,
        ))
    }
}
