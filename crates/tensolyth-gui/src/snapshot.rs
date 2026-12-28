//! Drawing without a window: the canvas as a picture with more pixels than the screen has.

use eframe::egui;
use egui::epaint::{ImageDelta, Primitive, Vertex};
use egui::{ColorImage, ImageData, Pos2, TextureFilter, TextureId, Vec2};
use std::collections::HashMap;
use std::path::Path;
use tensolyth_core::{Result, TensoLythError};

/// A picture, row by row from the top.
pub struct Picture {
    pub width: usize,
    pub height: usize,
    pub pixels: Vec<[u8; 3]>,
}

struct Texture {
    image: ColorImage,
    nearest: bool,
}

impl Texture {
    fn update(textures: &mut HashMap<TextureId, Self>, id: TextureId, delta: &ImageDelta) {
        let part = match &delta.image {
            ImageData::Color(image) => (**image).clone(),
            ImageData::Font(font) => {
                ColorImage { size: font.size, pixels: font.srgba_pixels(None).collect() }
            }
        };
        match (delta.pos, textures.get_mut(&id)) {
            (Some([x, y]), Some(whole)) => {
                let [w, h] = part.size;
                for row in 0..h {
                    let to = (y + row) * whole.image.size[0] + x;
                    let from = &part.pixels[row * w..(row + 1) * w];
                    whole.image.pixels[to..to + w].copy_from_slice(from);
                }
            }
            _ => {
                let nearest = delta.options.magnification == TextureFilter::Nearest;
                textures.insert(id, Self { image: part, nearest });
            }
        }
    }

    /// Colour at a place given from 0 to 1, premultiplied, with components from 0 to 1.
    fn at(&self, u: f32, v: f32) -> [f32; 4] {
        let [w, h] = self.image.size;
        if w == 0 || h == 0 || self.image.pixels.len() < w.saturating_mul(h) {
            return [0.0; 4];
        }
        let texel = |x: i64, y: i64| {
            let (x, y) = (x.clamp(0, w as i64 - 1), y.clamp(0, h as i64 - 1));
            self.image.pixels[y as usize * w + x as usize].to_array().map(|c| f32::from(c) / 255.0)
        };
        let (x, y) = (u * w as f32, v * h as f32);
        if self.nearest {
            return texel(x.floor() as i64, y.floor() as i64);
        }
        let (x, y) = (x - 0.5, y - 0.5);
        let (s, t) = (x - x.floor(), y - y.floor());
        let (x, y) = (x.floor() as i64, y.floor() as i64);
        let corners = [texel(x, y), texel(x + 1, y), texel(x, y + 1), texel(x + 1, y + 1)];
        let weights = [(1.0 - s) * (1.0 - t), s * (1.0 - t), (1.0 - s) * t, s * t];
        std::array::from_fn(|c| (0..4).map(|k| weights[k] * corners[k][c]).sum())
    }
}

/// Run `draw` on an area of `size` points with `scale` pixels to a point.
pub fn render(size: Vec2, scale: f32, draw: impl FnMut(&egui::Context)) -> Picture {
    let ctx = egui::Context::default();
    let mut input = egui::RawInput {
        screen_rect: Some(egui::Rect::from_min_size(Pos2::ZERO, size)),
        ..Default::default()
    };
    input.viewports.entry(egui::ViewportId::ROOT).or_default().native_pixels_per_point =
        Some(scale);
    let output = ctx.run(input, draw);
    let mut textures = HashMap::new();
    for (id, delta) in &output.textures_delta.set {
        Texture::update(&mut textures, *id, delta);
    }

    let [width, height] =
        [size.x, size.y].map(|v| (v * scale).round().clamp(1.0, 16384.0) as usize);
    let len = width.checked_mul(height).unwrap_or(1);
    let mut picture = Picture { width, height, pixels: vec![[0; 3]; len] };
    for part in ctx.tessellate(output.shapes, output.pixels_per_point) {
        let Primitive::Mesh(mesh) = part.primitive else { continue };
        let Some(texture) = textures.get(&mesh.texture_id) else { continue };
        let clip =
            [part.clip_rect.min, part.clip_rect.max].map(|p| (p.to_vec2() * scale).to_pos2());
        for t in mesh.indices.as_chunks::<3>().0 {
            let corners = [0, 1, 2].map(|k| {
                let v = mesh.vertices[t[k] as usize];
                Vertex { pos: (v.pos.to_vec2() * scale).to_pos2(), ..v }
            });
            picture.triangle(corners, clip, texture);
        }
    }
    picture
}

impl Picture {
    fn triangle(&mut self, mut v: [Vertex; 3], clip: [Pos2; 2], texture: &Texture) {
        let cross = |a: Vec2, b: Vec2| a.x * b.y - a.y * b.x;
        let mut area = cross(v[1].pos - v[0].pos, v[2].pos - v[0].pos);
        if area == 0.0 || !area.is_finite() {
            return;
        }
        if area < 0.0 {
            v.swap(1, 2);
            area = -area;
        }
        let span = |c: fn(Pos2) -> f32, limit: usize| {
            let (lo, hi) = v
                .iter()
                .fold((f32::MAX, f32::MIN), |(lo, hi), v| (lo.min(c(v.pos)), hi.max(c(v.pos))));
            let (lo, hi) = (lo.max(c(clip[0])), hi.min(c(clip[1])));
            let end = (hi - 0.5).ceil().clamp(0.0, limit as f32) as usize;
            ((lo - 0.5).ceil().clamp(0.0, limit as f32) as usize)..end
        };
        // A pixel on an edge between two triangles belongs to one of them, or half-transparent
        // surfaces would show their edges.
        let owns = |a: Pos2, b: Pos2| (b.y - a.y) < 0.0 || (b.y == a.y && b.x > a.x);
        let edges = [(1, 2), (2, 0), (0, 1)].map(|(i, j)| (v[i].pos, v[j].pos));
        let colors = v.map(|v| v.color.to_array().map(f32::from));
        for y in span(|p| p.y, self.height) {
            for x in span(|p| p.x, self.width) {
                let at = egui::pos2(x as f32 + 0.5, y as f32 + 0.5);
                let w = edges.map(|(a, b)| cross(b - a, at - a));
                let inside = |k: usize| w[k] > 0.0 || (w[k] == 0.0 && owns(edges[k].0, edges[k].1));
                if !(0..3).all(inside) {
                    continue;
                }
                let mix =
                    |f: &dyn Fn(usize) -> f32| (0..3).map(|k| w[k] / area * f(k)).sum::<f32>();
                let texel = texture.at(mix(&|k| v[k].uv.x), mix(&|k| v[k].uv.y));
                let color: [f32; 4] = std::array::from_fn(|c| mix(&|k| colors[k][c]) * texel[c]);
                let below = &mut self.pixels[y * self.width + x];
                for c in 0..3 {
                    let seen = color[c] + f32::from(below[c]) * (1.0 - color[3] / 255.0);
                    below[c] = seen.round().clamp(0.0, 255.0) as u8;
                }
            }
        }
    }

    pub fn save_png(&self, path: &Path) -> Result<()> {
        let failed = |e: String| TensoLythError::Io(format!("PNG write failed: {e}"));
        let file = std::fs::File::create(path).map_err(|e| failed(e.to_string()))?;
        let out = std::io::BufWriter::new(file);
        let mut encoder = png::Encoder::new(out, self.width as u32, self.height as u32);
        encoder.set_color(png::ColorType::Rgb);
        encoder.set_depth(png::BitDepth::Eight);
        let mut writer = encoder.write_header().map_err(|e| failed(e.to_string()))?;
        writer.write_image_data(self.pixels.as_flattened()).map_err(|e| failed(e.to_string()))?;
        writer.finish().map_err(|e| failed(e.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Color32, Rect};

    #[test]
    fn shapes_land_on_their_pixels() {
        let picture = render(egui::vec2(40.0, 20.0), 2.0, |ctx| {
            let painter = ctx.layer_painter(egui::LayerId::background());
            let area = Rect::from_min_size(Pos2::ZERO, egui::vec2(40.0, 20.0));
            painter.rect_filled(area, 0.0, Color32::WHITE);
            let right = Rect::from_min_max(egui::pos2(20.0, 0.0), egui::pos2(40.0, 20.0));
            painter.rect_filled(right, 0.0, Color32::RED);
            // Half red over white, drawn as two triangles.
            let half = Rect::from_min_max(egui::pos2(2.0, 2.0), egui::pos2(18.0, 18.0));
            let mut mesh = egui::Mesh::default();
            mesh.add_colored_rect(half, Color32::from_rgba_premultiplied(128, 0, 0, 128));
            painter.add(egui::Shape::mesh(mesh));
        });
        assert_eq!((picture.width, picture.height), (80, 40));
        let at = |x: usize, y: usize| picture.pixels[y * 80 + x];
        assert_eq!(at(1, 1), [255, 255, 255]);
        assert_eq!(at(60, 20), [255, 0, 0]);
        // The diagonal between the triangles is covered once.
        for i in 5..35 {
            assert_eq!(at(i, i), [255, 127, 127]);
            assert_eq!(at(i, 39 - i), [255, 127, 127]);
        }
    }
}
