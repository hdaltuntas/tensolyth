//! Drives the whole window with mouse and keyboard events, without opening one.

use super::*;
use crate::assign::{AssignTool, Scope};
use egui::{Event, Key, Modifiers, PointerButton, Pos2};
use tensolyth_model::StageLoad;

struct Window {
    app: TensoLythApp,
    ctx: egui::Context,
    time: f64,
}

impl Window {
    /// CAD mode with a 20 x 10 m block, a pit from (6, 6) to (12, 10), and two stages.
    fn open() -> Self {
        let mut app = TensoLythApp::default();
        app.drawing.mesh_size = 2.0;
        app.drawing.add_rectangle("pit", 2, 6.0, 6.0, 6.0, 4.0);
        app.mode = WorkspaceMode::Cad;
        app.notice_drawing_edits();
        assert!(app.remesh());
        let model = app.model.as_mut().unwrap();
        model.stages = vec![Stage::new("initial"), Stage::new("dig")];
        let mut rock = model.materials.values().next().unwrap().clone();
        rock.name = "rock".into();
        model.materials.insert("rock".into(), rock);
        app.restart_history();
        let mut w = Self {
            app,
            ctx: egui::Context::default(),
            time: 0.0,
        };
        w.frame(vec![]);
        w.frame(vec![]);
        w
    }

    fn frame(&mut self, events: Vec<Event>) {
        self.frame_with(events, Modifiers::NONE);
    }

    fn frame_with(&mut self, events: Vec<Event>, modifiers: Modifiers) {
        // Far enough apart that separate clicks are not a double click.
        self.time += 0.05;
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(Pos2::ZERO, egui::vec2(1340.0, 840.0))),
            time: Some(self.time),
            events,
            modifiers,
            ..Default::default()
        };
        let _ = self.ctx.run(input, |ctx| self.app.show(ctx));
    }

    fn screen(&self, p: [f64; 2]) -> Pos2 {
        self.app.world_to_screen(self.app.canvas, p)
    }

    fn button(&mut self, at: Pos2, button: PointerButton, pressed: bool) {
        self.frame(vec![Event::PointerButton {
            pos: at,
            button,
            pressed,
            modifiers: Modifiers::NONE,
        }]);
    }

    fn click_with(&mut self, p: [f64; 2], button: PointerButton) {
        let at = self.screen(p);
        self.time += 1.0;
        self.frame(vec![Event::PointerMoved(at)]);
        self.button(at, button, true);
        self.button(at, button, false);
        self.frame(vec![]);
    }

    fn click(&mut self, p: [f64; 2]) {
        self.click_with(p, PointerButton::Primary);
    }

    fn double_click(&mut self, p: [f64; 2]) {
        self.click(p);
        let at = self.screen(p);
        self.button(at, PointerButton::Primary, true);
        self.button(at, PointerButton::Primary, false);
    }

    fn drag(&mut self, from: [f64; 2], to: [f64; 2]) {
        let (a, b) = (self.screen(from), self.screen(to));
        self.time += 1.0;
        self.frame(vec![Event::PointerMoved(a)]);
        self.button(a, PointerButton::Primary, true);
        for i in 1..=5 {
            self.frame(vec![Event::PointerMoved(a.lerp(b, i as f32 / 5.0))]);
        }
        self.button(b, PointerButton::Primary, false);
        self.frame(vec![]);
    }

    fn ctrl(&mut self, key: Key) {
        let press = Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: Modifiers::COMMAND,
        };
        self.frame_with(vec![press], Modifiers::COMMAND);
        self.frame(vec![]);
    }

    fn model(&self) -> &Model {
        self.app.model.as_ref().unwrap()
    }

    /// Regions excavated in each stage.
    fn excavated(&self) -> Vec<Vec<i32>> {
        let m = self.model();
        let regions = m.mesh.regions();
        let gone = |s: &Stage| {
            let all = regions.iter().copied();
            all.filter(|&r| !is_active(Some(s), r)).collect()
        };
        m.stages.iter().map(gone).collect()
    }
}

#[test]
fn material_brush_paints_and_undo_takes_it_back() {
    let mut w = Window::open();
    let before = w.model().region_material.clone();
    w.app.assign.tool = Some(AssignTool::Material("rock".into()));
    w.click([9.0, 8.0]);
    assert_eq!(w.model().region_material[&2], "rock");
    assert_eq!(w.model().region_material[&1], before[&1]);
    w.drag([-1.0, -1.0], [21.0, 11.0]);
    assert_eq!(w.model().region_material[&1], "rock");
    w.ctrl(Key::Z);
    w.ctrl(Key::Z);
    assert_eq!(w.model().region_material, before);
    w.ctrl(Key::Y);
    assert_eq!(w.model().region_material[&2], "rock");
}

#[test]
fn region_drawn_after_meshing_can_be_excavated_at_once() {
    let mut w = Window::open();
    let layer = vec![[0.0, 3.0], [20.0, 3.0]];
    w.app.drawing.add_line("layer", layer, tensolyth_cad::CadLineKind::Split);
    w.frame(vec![]);
    assert!(w.app.mesh_outdated);
    w.app.selected_stage = 1;
    w.app.assign.tool = Some(AssignTool::Excavate);
    w.click([10.0, 1.0]);
    assert!(!w.app.mesh_outdated && w.app.mode == WorkspaceMode::Cad);
    assert_eq!(w.excavated(), [vec![], vec![1001]]);

    // The same works on the mesh.
    w.app.mode = WorkspaceMode::MeshAndResults;
    w.frame(vec![]);
    w.click([9.0, 8.0]);
    assert_eq!(w.excavated(), [vec![], vec![2, 1001]]);
}

#[test]
fn picked_edges_take_loads_and_restraints() {
    let mut w = Window::open();
    w.app.assign.tool = Some(AssignTool::Boundary);
    w.app.selected_stage = 1;
    // The pit cuts the surface in three; a chain stops at its corners.
    w.click([16.0, 10.0]);
    assert_eq!(w.app.assign.picked.len(), 1);
    w.click([16.0, 10.0]);
    assert!(w.app.assign.picked.is_empty(), "a second click unpicks");
    w.double_click([16.0, 10.0]);
    assert_eq!(w.app.assign.picked.len(), 1);
    w.app.assign_to_boundary(BoundaryCommand::Load(30.0, 0.0));
    let stages = &w.model().stages;
    assert!(stages[0].loads.is_empty());
    let StageLoad::Edge(load) = &stages[1].loads[0] else {
        panic!("no edge load");
    };
    let nodes = &w.model().mesh.node_sets[&load.edge_set];
    assert!(nodes.iter().all(|&n| w.model().mesh.coords[n][0] >= 12.0 - 1e-9));
    w.model().validate().unwrap();

    // Free the left side by window, then undo both steps.
    let fixities = w.model().fixities.clone();
    w.drag([-1.0, -0.5], [1.0, 10.5]);
    assert_eq!(w.app.assign.picked.len(), 1);
    w.app.assign_to_boundary(BoundaryCommand::Restrain(false, false));
    assert_eq!(w.model().fixities.len(), fixities.len() - 1);
    w.ctrl(Key::Z);
    assert_eq!(w.model().fixities, fixities);
    assert_eq!(w.model().stages[1].loads.len(), 1);
    w.ctrl(Key::Z);
    assert!(w.model().stages[1].loads.is_empty());
    assert!(w.app.drawing.boundary_groups.is_empty());
    w.model().validate().unwrap();
}

#[test]
fn corner_picking_finds_a_shared_corner_once() {
    let mut w = Window::open();
    w.app.assign.tool = Some(AssignTool::Boundary);
    w.app.assign.corners = true;
    w.drag([5.0, 9.0], [7.0, 11.0]);
    assert_eq!(w.app.assign.picked.len(), 1);
    w.click([6.0, 10.0]);
    assert!(w.app.assign.picked.is_empty(), "window and click name a corner alike");
}

#[test]
fn piezo_line_is_drawn_and_dragged() {
    let mut w = Window::open();
    w.app.selected_stage = 1;
    w.app.cad.tool = CadTool::DrawPiezoLine;
    for p in [[1.0, 8.0], [11.0, 5.0], [19.0, 4.0]] {
        w.click(p);
    }
    w.click_with([15.0, 2.0], PointerButton::Secondary);
    assert_eq!(w.model().stages[0].water, WaterCondition::None);
    assert_eq!(w.model().stages[1].water.head_at(11.0), 5.0);
    assert_eq!(w.app.assign.menu_region, None, "finishing must not open the menu");

    w.app.cad.tool = CadTool::SelectDrag;
    w.drag([11.0, 5.0], [13.0, 3.0]);
    assert_eq!(w.model().stages[1].water.head_at(13.0), 3.0);
    w.ctrl(Key::Z);
    assert_eq!(w.model().stages[1].water.head_at(11.0), 5.0, "a drag is one step");
    w.ctrl(Key::Z);
    assert_eq!(w.model().stages[1].water, WaterCondition::None);
}

#[test]
fn drawn_tieback_brings_its_properties_and_solves() {
    let mut w = Window::open();
    w.app.cad.tool = CadTool::DrawBolt;
    w.app.cad.bolt.kind = tensolyth_cad::BoltKind::Tieback;
    w.app.cad.bolt.bonded_length = 3.0;
    w.app.cad.bolt.pretension = 60.0;
    w.click([12.0, 9.0]);
    w.click([18.0, 5.0]);
    assert_eq!(w.app.drawing.bolts.len(), 1);
    assert_eq!(w.model().bolts["bolt_1"].pretension, 60.0);
    assert_eq!(w.model().bolts["bolt_1_bond"].pretension, 0.0);
    assert!(w.app.remesh());
    let last = w.model().stages.last().unwrap();
    assert!(last.active_structures.contains("bolt_1_bond"));
    let res = tensolyth_fem::run_model(w.model()).unwrap();
    assert!(res.stages[1].bars["bolt_1"][0] > 0.0);
    w.ctrl(Key::Z);
    assert!(w.app.drawing.bolts.is_empty() && !w.model().bolts.contains_key("bolt_1"));

    // Too short for its grout: refused with a reason.
    w.click([12.0, 9.0]);
    w.click([13.0, 9.0]);
    assert!(w.app.drawing.bolts.is_empty() && !w.app.cad.cli_error.is_empty());
}

#[test]
fn right_click_opens_the_menu_of_the_region_below() {
    let mut w = Window::open();
    w.click_with([9.0, 8.0], PointerButton::Secondary);
    assert_eq!(w.app.assign.menu_region, Some(2));
    w.click_with([3.0, 11.5], PointerButton::Secondary);
    assert_eq!(w.app.assign.menu_region, None);
}

#[test]
fn assignment_tool_and_drafting_do_not_mix() {
    let mut w = Window::open();
    w.app.assign.tool = Some(AssignTool::Restore);
    w.app.assign.scope = Scope::ThisStage;
    let drawing = w.app.drawing.clone();
    let center = w.app.view_center;
    w.app.cad.tool = CadTool::DrawPolygon;
    w.click([3.0, 3.0]);
    w.drag([0.0, 0.0], [4.0, 4.0]);
    assert_eq!(w.app.drawing, drawing);
    assert!(w.app.cad.draft_pts.is_empty());
    assert_eq!(w.app.view_center, center);
    assert!(!w.app.history.can_undo(), "restoring existing ground changes nothing");
}

#[test]
fn point_load_is_placed_on_the_surface_and_stays_there() {
    let mut w = Window::open();
    w.app.cad.snap = false;
    w.app.cad.osnap = false;
    w.app.cad.tool = CadTool::PlacePointLoad;
    w.app.selected_stage = 1;
    // Slightly below the surface: it belongs on it.
    w.click([15.3, 9.97]);
    let loads = |w: &Window| -> Vec<usize> {
        w.model().stages.iter().map(|s| s.loads.len()).collect()
    };
    assert_eq!(loads(&w), [0, 1]);
    let place = |w: &Window| {
        let StageLoad::Point(p) = &w.model().stages[1].loads[0] else { panic!() };
        assert_eq!(p.at, Some(w.model().mesh.coords[p.node]));
        p.at.unwrap()
    };
    let at = place(&w);
    assert!((at[0] - 15.3).abs() < 0.02 && at[1] == 10.0, "{at:?}");
    w.app.drawing.mesh_size = 0.7;
    assert!(w.app.remesh());
    assert_eq!(place(&w), at);
    assert!(tensolyth_fem::run_model(w.model()).is_ok());

    w.click([15.0, 12.0]);
    assert_eq!(loads(&w), [0, 1], "in the air");
    w.app.cad.cli_input = "3, 5".into();
    w.app.cad.submit_cli(&mut w.app.drawing);
    w.frame(vec![]);
    assert_eq!(loads(&w), [0, 2]);
    w.ctrl(Key::Z);
    assert_eq!(loads(&w), [0, 1]);
    assert_eq!(w.app.drawing.load_points, [at]);
}

#[test]
fn joints_and_one_sided_walls_reach_the_model() {
    let mut w = Window::open();
    w.app.cad.tool = CadTool::DrawJoint;
    w.click([0.0, 3.0]);
    w.click([20.0, 4.0]);
    w.click_with([20.0, 4.0], PointerButton::Secondary);
    w.app.cad.tool = CadTool::DrawPile;
    w.app.cad.wall_sides = WallSides::Left;
    w.click([15.0, 10.0]);
    w.click([15.0, 6.0]);
    w.click_with([15.0, 6.0], PointerButton::Secondary);
    assert!(w.app.remesh());

    let m = w.model();
    let interfaces: Vec<&str> = m.interfaces.keys().map(String::as_str).collect();
    assert_eq!(interfaces, ["joint_1", "pile_2_ifR"]);
    let on = |tag: &str| -> Vec<bool> {
        m.stages.iter().map(|s| s.active_structures.contains(tag)).collect()
    };
    assert_eq!(on("joint_1"), [true, true], "part of the ground");
    assert_eq!(on("pile_2"), [false, true]);
    // Down the wall, left is towards larger x: that side has nodes of its own.
    let wall = m.mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("pile_2")).unwrap();
    let ground_on = |right: bool| {
        m.mesh.continuum_blocks().any(|(_, b)| {
            b.conn.chunks(b.nen()).any(|el| {
                let x = el[..3].iter().map(|&n| m.mesh.coords[n][0]).sum::<f64>() / 3.0;
                (x > 15.0) == right && el.contains(wall.conn.last().unwrap())
            })
        })
    };
    assert!(!ground_on(true) && ground_on(false));
    assert!(tensolyth_fem::run_model(m).is_ok());
}

#[test]
fn designed_tunnel_comes_with_supports_and_stages() {
    let mut w = Window::open();
    let cad = &mut w.app.cad;
    cad.tunnel_cfg = tensolyth_cad::TunnelSection {
        center: [15.5, 4.5],
        radius: 1.5,
        wall_radius: 3.0,
        wall_height: 0.8,
        invert_depth: 0.4,
        parts: 2,
        heading_level: 0.0,
        ..Default::default()
    };
    cad.tunnel_lining = true;
    cad.tunnel_fresh_percent = 30.0;
    cad.tunnel_add_bolts = true;
    cad.tunnel_bolt_len = 1.5;
    cad.tunnel_bolt_spacing = 0.5;
    cad.tunnel_stages = true;
    cad.tunnel_released_percent = 50.0;
    let tunnel = cad.insert_tunnel(&mut w.app.drawing).unwrap();
    w.app.tunnel_placed(&tunnel);
    w.frame(vec![]);

    let m = w.model();
    assert_eq!(w.app.status_text, "Added 4 stages for 'NATM'.");
    assert_eq!(w.app.selected_stage, 2);
    assert_eq!(m.liners["NATM_heading_lining"].initial_capacity_percent, 30.0);
    assert!(m.liners["NATM_bench_lining"].shotcrete_ea > 0.0);
    let bolts: Vec<&str> = m.bolts.keys().map(String::as_str).collect();
    assert_eq!(bolts, ["NATM_bolts_bench_1", "NATM_bolts_heading_1"]);
    let count: Vec<usize> = m.stages.iter().map(|s| s.active_structures.len()).collect();
    assert_eq!(count, [0, 0, 0, 3, 3, 6]);
    assert_eq!(m.stages[2].load_split, 0.5);
    assert!(tensolyth_fem::run_model(m).is_ok());

    w.ctrl(Key::Z);
    assert_eq!(w.model().stages.len(), 2, "first the stages go");
    w.ctrl(Key::Z);
    assert!(w.app.drawing.lines.is_empty() && w.app.drawing.bolts.is_empty());

    // A tieback longer than its bolt is refused before anything is drawn.
    w.app.cad.bolt.kind = tensolyth_cad::BoltKind::Tieback;
    assert!(w.app.cad.insert_tunnel(&mut w.app.drawing).is_err());
    assert_eq!(w.app.drawing.regions.len(), 2);
    assert!(w.app.cad.new_liner_specs.is_empty());
}
