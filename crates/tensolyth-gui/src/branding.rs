//! Embedded application icon (`assets/icon.png`) and startup splash screen (`assets/splash.png`).

use eframe::egui;
use std::time::Instant;

const ICON_PNG: &[u8] = include_bytes!("../../../assets/icon.png");
const SPLASH_PNG: &[u8] = include_bytes!("../../../assets/splash.png");

const SPLASH_HOLD_SECS: f32 = 2.0;
const SPLASH_FADE_SECS: f32 = 0.4;

/// Decode an embedded PNG into `(width, height, rgba8)` bytes.
fn decode_png_rgba(bytes: &[u8]) -> Option<(u32, u32, Vec<u8>)> {
    let mut decoder = png::Decoder::new(std::io::Cursor::new(bytes));
    decoder.set_transformations(png::Transformations::EXPAND | png::Transformations::STRIP_16);
    let mut reader = decoder.read_info().ok()?;
    let mut buf = vec![0; reader.output_buffer_size()?];
    let info = reader.next_frame(&mut buf).ok()?;
    let raw = &buf[..info.buffer_size()];
    let rgba = match info.color_type {
        png::ColorType::Rgba => raw.to_vec(),
        png::ColorType::Rgb => {
            let mut out = Vec::with_capacity((info.width * info.height * 4) as usize);
            for &[r, g, b] in raw.as_chunks::<3>().0 {
                out.extend_from_slice(&[r, g, b, 255]);
            }
            out
        }
        png::ColorType::GrayscaleAlpha => {
            let mut out = Vec::with_capacity((info.width * info.height * 4) as usize);
            for &[v, a] in raw.as_chunks::<2>().0 {
                out.extend_from_slice(&[v, v, v, a]);
            }
            out
        }
        png::ColorType::Grayscale => {
            let mut out = Vec::with_capacity((info.width * info.height * 4) as usize);
            for &v in raw {
                out.extend_from_slice(&[v, v, v, 255]);
            }
            out
        }
        png::ColorType::Indexed => return None,
    };
    Some((info.width, info.height, rgba))
}

/// Application window/taskbar icon loaded from `assets/icon.png`.
pub fn app_icon() -> Option<egui::IconData> {
    let (width, height, rgba) = decode_png_rgba(ICON_PNG)?;
    Some(egui::IconData { rgba, width, height })
}

/// Startup splash screen overlay showing `assets/splash.png`.
#[derive(Default)]
pub struct SplashScreen {
    active: bool,
    started: Option<Instant>,
    texture: Option<egui::TextureHandle>,
}

impl SplashScreen {
    pub fn active() -> Self {
        Self { active: true, started: None, texture: None }
    }

    #[cfg(test)]
    pub fn is_active(&self) -> bool {
        self.active
    }

    pub fn show(&mut self, ctx: &egui::Context) {
        if !self.active {
            return;
        }
        let started = *self.started.get_or_insert_with(Instant::now);
        let elapsed = started.elapsed().as_secs_f32();
        let total = SPLASH_HOLD_SECS + SPLASH_FADE_SECS;

        let dismiss_key = ctx.input(|i| {
            i.key_pressed(egui::Key::Escape)
                || i.key_pressed(egui::Key::Enter)
                || i.key_pressed(egui::Key::Space)
                || i.pointer.any_click()
        });
        if dismiss_key || elapsed >= total {
            self.active = false;
            self.texture = None;
            return;
        }

        let texture = self.texture.get_or_insert_with(|| {
            let (w, h, rgba) =
                decode_png_rgba(SPLASH_PNG).unwrap_or_else(|| (1, 1, vec![13, 24, 34, 255]));
            let image = egui::ColorImage::from_rgba_unmultiplied([w as usize, h as usize], &rgba);
            ctx.load_texture("tensolyth_splash", image, egui::TextureOptions::LINEAR)
        });

        let alpha = if elapsed <= SPLASH_HOLD_SECS {
            1.0
        } else {
            (1.0 - (elapsed - SPLASH_HOLD_SECS) / SPLASH_FADE_SECS).clamp(0.0, 1.0)
        };

        let screen = ctx.screen_rect();
        egui::Area::new(egui::Id::new("tensolyth_splash_overlay"))
            .fixed_pos(screen.min)
            .order(egui::Order::Foreground)
            .interactable(true)
            .show(ctx, |ui| {
                ui.allocate_rect(screen, egui::Sense::click_and_drag());
                let painter = ui.painter();
                let bg_alpha = (235.0 * alpha) as u8;
                painter.rect_filled(
                    screen,
                    0.0,
                    egui::Color32::from_rgba_unmultiplied(11, 22, 33, bg_alpha),
                );

                let tex_size = texture.size_vec2();
                let aspect = (tex_size.x / tex_size.y.max(1.0)).max(0.1);
                let max_w = (screen.width() * 0.78).min(860.0);
                let max_h = (screen.height() * 0.78).min(max_w / aspect);
                let w = max_w.min(max_h * aspect);
                let h = w / aspect;
                let rect = egui::Rect::from_center_size(screen.center(), egui::vec2(w, h));

                let tint = egui::Color32::from_white_alpha((255.0 * alpha) as u8);
                painter.image(
                    texture.id(),
                    rect,
                    egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)),
                    tint,
                );
                painter.rect_stroke(
                    rect,
                    4.0,
                    egui::Stroke::new(
                        1.5_f32,
                        egui::Color32::from_rgba_unmultiplied(0, 210, 180, (140.0 * alpha) as u8),
                    ),
                    egui::StrokeKind::Outside,
                );
            });

        ctx.request_repaint();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn embedded_icon_and_splash_decode() {
        let icon = app_icon().expect("icon.png must decode");
        assert_eq!((icon.width, icon.height), (256, 256));
        assert_eq!(icon.rgba.len(), 256 * 256 * 4);

        let (w, h, rgba) = decode_png_rgba(SPLASH_PNG).expect("splash.png must decode");
        assert_eq!((w, h), (1280, 720));
        assert_eq!(rgba.len(), (w * h * 4) as usize);
    }

    #[test]
    fn splash_starts_hidden_by_default_and_active_when_requested() {
        assert!(!SplashScreen::default().is_active());
        assert!(SplashScreen::active().is_active());
    }
}
