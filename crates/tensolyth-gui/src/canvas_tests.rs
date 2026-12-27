//! Drives the whole window with mouse and keyboard events, without opening one.

use super::*;
use crate::assign::{AssignTool, Scope};
use egui::{Event, Key, Modifiers, PointerButton, Pos2};
use tensolyth_model::StageLoad;

struct Window {
    app: TensoLythApp,
    ctx: egui::Context,
    time: f64,
    /// What the last frames asked of the window itself.
    commands: Vec<egui::ViewportCommand>,
    /// What the last frame drew.
    shapes: Vec<egui::Shape>,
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
            commands: Vec::new(),
            shapes: Vec::new(),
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
        self.run(egui::RawInput { events, modifiers, ..Default::default() });
    }

    fn run(&mut self, input: egui::RawInput) {
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(Pos2::ZERO, egui::vec2(1340.0, 840.0))),
            time: Some(self.time),
            ..input
        };
        let output = self.ctx.run(input, |ctx| self.app.show(ctx));
        self.shapes = output.shapes.into_iter().map(|s| s.shape).collect();
        let windows = output.viewport_output.into_values();
        self.commands.extend(windows.flat_map(|w| w.commands));
    }

    /// Click the close button of the window. Returns whether it would close.
    fn close(&mut self) -> bool {
        self.commands.clear();
        let mut input = egui::RawInput::default();
        let root = input.viewports.entry(egui::ViewportId::ROOT).or_default();
        root.events.push(egui::ViewportEvent::Close);
        self.run(input);
        !self.commands.contains(&egui::ViewportCommand::CancelClose)
    }

    fn title(&self) -> &str {
        let title = |c: &'_ egui::ViewportCommand| matches!(c, egui::ViewportCommand::Title(_));
        match self.commands.iter().rfind(|c| title(c)) {
            Some(egui::ViewportCommand::Title(t)) => t,
            _ => "",
        }
    }

    fn key(&mut self, key: Key) {
        self.frame(vec![Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: Modifiers::NONE,
        }]);
        self.frame(vec![]);
    }

    /// Type a command without clicking anywhere first.
    fn command(&mut self, text: &str) {
        for c in text.chars() {
            self.frame(vec![Event::Text(c.to_string())]);
        }
        self.key(Key::Enter);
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

    /// Where a text was drawn last.
    fn find_text(&self, text: &str) -> Option<Pos2> {
        self.shapes.iter().find_map(|s| match s {
            egui::Shape::Text(t) if t.galley.text().contains(text) => {
                Some(t.pos + 0.5 * t.galley.size())
            }
            _ => None,
        })
    }

    fn shows(&self, text: &str) -> bool {
        self.find_text(text).is_some()
    }

    fn press_text(&mut self, text: &str) {
        let at = self.find_text(text).unwrap_or_else(|| panic!("'{text}' is not shown"));
        self.time += 1.0;
        self.frame(vec![Event::PointerMoved(at)]);
        self.button(at, PointerButton::Primary, true);
        self.button(at, PointerButton::Primary, false);
        self.time += 1.0;
        self.frame(vec![]);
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
    let loads =
        |w: &Window| -> Vec<usize> { w.model().stages.iter().map(|s| s.loads.len()).collect() };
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
fn joint_network_is_designed_drawn_and_solved() {
    let mut w = Window::open();
    w.app.cad.network.open = true;
    let design = &mut w.app.cad.network.network;
    design.kind = tensolyth_cad::NetworkKind::Parallel {
        angle: 20.0,
        spacing: 2.5,
        length: 0.0,
        persistence: 1.0,
    };
    w.frame(vec![]);
    w.frame(vec![]);
    let button = |w: &Window, label: &str| {
        let text = |s: &egui::Shape| match s {
            egui::Shape::Text(t) if t.galley.text() == label => {
                Some(t.galley.rect.translate(t.pos.to_vec2()).center())
            }
            _ => None,
        };
        w.shapes.iter().find_map(text).unwrap_or_else(|| panic!("no {label} in {:?}", w.texts()))
    };
    let click = |w: &mut Window, label: &str| {
        let at = button(w, label);
        w.button(at, PointerButton::Primary, true);
        w.button(at, PointerButton::Primary, false);
        w.frame(vec![]);
    };
    click(&mut w, "Add to the drawing");
    assert_eq!(w.app.drawing.networks.len(), 1, "{}", w.app.cad.network.error);
    let count =
        |w: &Window| w.app.drawing.network_joints(&w.app.drawing.networks[0]).unwrap().len();
    let before = count(&w);
    // The same name again changes the network instead of adding one.
    if let tensolyth_cad::NetworkKind::Parallel { spacing, .. } =
        &mut w.app.cad.network.network.kind
    {
        *spacing = 4.0;
    }
    w.frame(vec![]);
    click(&mut w, "Update");
    assert!(w.app.drawing.networks.len() == 1 && count(&w) < before);
    assert!(w.says("joints (joint network)"));
    w.ctrl(Key::Z);
    assert_eq!(count(&w), before);

    assert!(w.app.remesh());
    let m = w.model();
    assert_eq!(m.interfaces.keys().collect::<Vec<_>>(), ["joints"]);
    assert!(m.stages.iter().all(|s| s.active_structures.contains("joints")));
    assert!(tensolyth_fem::run_model(m).is_ok());
}

#[test]
fn every_law_can_be_edited() {
    use tensolyth_model::{
        ConstitutiveParams, InterfaceLaw, InterfaceSpec, MaterialSpec, SmallStrain,
    };
    let mut w = Window::open();
    let mut hs = MaterialSpec::hardening_soil("hs", 3e4, 5.0, 32.0, 19.0);
    if let ConstitutiveParams::HardeningSoil { small_strain, .. } = &mut hs.params {
        *small_strain = Some(SmallStrain { g0: 1.2e5, gamma_07: 1.5e-4 });
    }
    let mut clay = MaterialSpec::soft_soil("clay", 0.1, 0.02, 5.0, 25.0, 16.0);
    if let ConstitutiveParams::SoftSoil { mu_star, .. } = &mut clay.params {
        *mu_star = Some(0.004);
    }
    let layered = MaterialSpec::elastic("layered", 0.0, 0.0, 25.0).with_params(
        ConstitutiveParams::TransverselyIsotropic {
            e: 1e7,
            e_n: 5e6,
            nu: 0.2,
            nu_n: 0.2,
            g_n: 2e6,
            angle: 30.0,
        },
    );
    let mc = MaterialSpec::mohr_coulomb("mc", 5e4, 0.3, 15.0, 28.0, 0.0, 19.0);
    let model = w.app.model.as_mut().unwrap();
    for m in [&hs, &clay, &layered, &mc] {
        model.materials.insert(m.name.clone(), m.clone());
    }
    let joint = InterfaceSpec::barton_bandis("rough", 1e6, 1e5, 8.0, 5e4, 28.0);
    model.interfaces.insert("rough".into(), joint.clone());
    assert_eq!(joint.law, InterfaceLaw::BartonBandis);
    w.app.editors.show_materials = true;
    let expected = [
        ("hs", "gamma_0.7: "),
        ("clay", "Creep mu*"),
        ("layered", "+ Joint set"),
        ("mc", "Loses strength after yielding"),
    ];
    for (name, text) in expected {
        w.app.editors.selected_mat = name.into();
        w.frame(vec![]);
        w.frame(vec![]);
        assert!(w.texts().iter().any(|t| t.contains(text)), "{name}: {:?}", w.texts());
    }
    w.app.editors.show_materials = false;
    w.app.editors.show_structures = true;
    w.frame(vec![]);
    w.frame(vec![]);
    assert!(w.texts().iter().any(|t| t.contains("JRC: ")));
    // Looking at values must not change them.
    let m = w.model();
    assert_eq!([&m.materials["hs"], &m.materials["clay"]], [&hs, &clay]);
    assert_eq!([&m.materials["layered"], &m.materials["mc"]], [&layered, &mc]);
    assert_eq!(m.interfaces["rough"], joint);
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

#[test]
fn typed_commands_draw_without_clicking() {
    let mut w = Window::open();
    w.app.cad.tool = CadTool::DrawPolygon;
    for c in ["14,1", "@3,0", "@9,9", "u", "@0,2", "@2<180"] {
        w.command(c);
    }
    assert_eq!(w.app.cad.draft_pts.len(), 4, "{}", w.app.cad.cli_error);
    w.command("c");
    let drawn = &w.app.drawing.regions.last().unwrap().vertices;
    assert_eq!(drawn.len(), 4);
    assert_eq!(drawn[..3], [[14.0, 1.0], [17.0, 1.0], [17.0, 3.0]]);
    assert!((drawn[3][0] - 15.0).abs() < 1e-9 && (drawn[3][1] - 3.0).abs() < 1e-9);

    // The keyboard is free again after each command.
    w.ctrl(Key::Z);
    assert_eq!(w.app.drawing.regions.len(), 2);

    w.app.cad.tool = CadTool::DrawLiner;
    for c in ["14,1", "17,1", "17,3", "close"] {
        w.command(c);
    }
    let ring = &w.app.drawing.lines[0].vertices;
    assert!(ring.len() == 4 && ring[0] == ring[3]);
    w.command("14,1");
    w.command("nonsense");
    assert!(!w.app.cad.cli_error.is_empty() && w.app.cad.draft_pts.len() == 1);
    // The first Esc drops the mistyped command, the second one the draft.
    w.key(Key::Escape);
    assert!(w.app.cad.cli_input.is_empty() && w.app.cad.draft_pts.len() == 1);
    w.key(Key::Escape);
    assert!(w.app.cad.draft_pts.is_empty() && w.app.cad.cli_input.is_empty());
}

#[test]
fn clicks_snap_to_the_drawing_and_close_a_sound_polygon() {
    let mut w = Window::open();
    w.app.cad.snap = false;
    w.app.cad.tool = CadTool::DrawPolygon;
    // Near the middle of the bottom, a corner of the pit, and the right side.
    w.click([10.1, 0.1]);
    w.click([12.1, 5.9]);
    w.click([19.9, 3.3]);
    let draft = w.app.cad.draft_pts.clone();
    assert_eq!(draft[..2], [[10.0, 0.0], [12.0, 6.0]]);
    assert!(draft[2][0] == 20.0 && (draft[2][1] - 3.3).abs() < 0.05);
    w.click([10.1, 0.1]);
    assert_eq!(w.app.drawing.regions.last().unwrap().vertices, draft, "closed at its start");

    // A bow tie stays a draft.
    for p in [[1.0, 1.0], [4.0, 4.0], [4.0, 1.0], [1.0, 4.0]] {
        w.click(p);
    }
    w.key(Key::Enter);
    assert!(w.app.drawing.regions.len() == 3 && !w.app.cad.cli_error.is_empty());
    w.command("u");
    w.command("u");
    w.click([4.0, 2.0]);
    w.key(Key::Enter);
    assert_eq!(w.app.drawing.regions.len(), 4);
}

#[test]
fn dragged_corner_takes_supports_and_loads_along_in_one_step() {
    let mut w = Window::open();
    w.app.selected_stage = 1;
    w.app.place_point_load([16.0, 10.0]);
    let wall = vec![[14.0, 10.0], [14.0, 5.0]];
    w.app.drawing.add_line("wall", wall, tensolyth_cad::CadLineKind::Pile);
    w.frame(vec![]);
    w.app.restart_history();
    let before = w.app.drawing.clone();
    let load_at = |w: &Window| {
        let StageLoad::Point(p) = &w.model().stages[1].loads[0] else { panic!() };
        p.at.unwrap()
    };

    w.drag([20.0, 10.0], [20.0, 8.0]);
    let surface = |x: f64| 10.0 - 2.0 * x / 20.0;
    let d = &w.app.drawing;
    assert_eq!(d.regions[0].vertices[2], [20.0, 8.0]);
    assert!((d.lines[0].vertices[0][1] - surface(14.0)).abs() < 1e-9);
    assert!((d.regions[1].vertices[2][1] - surface(12.0)).abs() < 1e-9, "the pit too");
    assert!((load_at(&w)[1] - surface(16.0)).abs() < 1e-9);
    assert_eq!(d.load_points, [load_at(&w)]);
    assert!(w.app.remesh(), "{}", w.app.status_text);
    let StageLoad::Point(p) = &w.model().stages[1].loads[0] else { panic!() };
    assert_eq!(w.model().mesh.coords[p.node], load_at(&w));

    w.ctrl(Key::Z);
    assert_eq!(w.app.drawing, before);
    assert_eq!(load_at(&w), [16.0, 10.0]);
    assert!(!w.app.history.can_undo());

    // Passing over a place that would break the polygon is harmless.
    w.drag([20.0, 10.0], [-3.0, -3.0]);
    assert!(tensolyth_cad::is_simple_polygon(&w.app.drawing.regions[0].vertices));
}

#[test]
fn objects_are_selected_one_below_the_other_and_deleted() {
    let mut w = Window::open();
    let wall = vec![[12.0, 10.0], [12.0, 7.0], [12.0, 3.0]];
    w.app.drawing.add_line("wall", wall, tensolyth_cad::CadLineKind::Pile);
    w.app.drawing.add_refinement_zone("fine", [4.0, 3.0], 2.0, 0.5);
    w.frame(vec![]);
    let name = |w: &Window| {
        let selected = w.app.cad.selected.map(|s| s.object);
        selected.map(|o| w.app.drawing.object_name(o).to_string()).unwrap_or_default()
    };
    w.click([12.0, 8.5]);
    assert_eq!(name(&w), "wall");
    w.click([12.0, 8.5]);
    assert_eq!(name(&w), "pit");
    w.click([16.0, 5.0]);
    assert_eq!(name(&w), "");
    w.key(Key::Delete);
    assert_eq!(w.app.drawing.lines.len(), 1, "nothing selected");

    w.click([12.0, 7.0]);
    w.key(Key::Delete);
    assert_eq!(w.app.drawing.lines[0].vertices, [[12.0, 10.0], [12.0, 3.0]]);
    w.key(Key::Delete);
    assert!(w.app.drawing.lines.is_empty());
    w.ctrl(Key::Z);
    assert_eq!(w.app.drawing.lines.len(), 1);

    // The zone is resized by its rim and moved by its center without panning the view.
    let center = w.app.view_center;
    w.drag([6.0, 3.0], [7.0, 3.0]);
    w.drag([4.0, 3.0], [5.0, 4.0]);
    let z = &w.app.drawing.refinement_zones[0];
    assert_eq!((z.center, z.radius), ([5.0, 4.0], 3.0));
    assert_eq!(w.app.view_center, center);
    w.click([5.0, 4.0]);
    w.key(Key::Delete);
    assert!(w.app.drawing.refinement_zones.is_empty());
}

#[test]
fn unsaved_work_is_marked_and_guarded() {
    let path = std::env::temp_dir().join(format!("tensolyth_gui_{}.tlproj", std::process::id()));
    let mut w = Window::open();
    assert_eq!(w.title(), "Untitled — TensoLyth");
    assert!(w.close(), "nothing to lose");

    w.app.drawing.mesh_size = 1.7;
    w.frame(vec![]);
    assert_eq!(w.title(), "Untitled* — TensoLyth");
    assert!(w.app.save_to(&path));
    w.frame(vec![]);
    let name = path.file_stem().unwrap().to_string_lossy().into_owned();
    assert_eq!(w.title(), format!("{name} — TensoLyth"));

    w.app.drawing.mesh_size = 1.9;
    w.frame(vec![]);
    assert!(w.app.has_unsaved_work());
    w.ctrl(Key::Z);
    assert!(!w.app.has_unsaved_work(), "back at what is in the file");
    w.ctrl(Key::Y);

    // Closing asks; staying keeps everything, saving lets the window go.
    assert!(!w.close());
    let ctx = w.ctx.clone();
    w.app.answer_unsaved(&ctx, None);
    assert!(w.app.has_unsaved_work() && w.app.project.asking.is_none());
    w.app.leave(&ctx, Leave::Example(0));
    assert_eq!(w.app.project.asking, Some(Leave::Example(0)));
    assert_eq!(w.app.drawing.mesh_size, 1.9);
    w.frame(vec![]);
    w.key(Key::Escape);
    assert_eq!(w.app.project.asking, None);
    assert!(!w.close());
    w.commands.clear();
    w.app.answer_unsaved(&ctx, Some(true));
    w.frame(vec![]);
    assert!(w.commands.contains(&egui::ViewportCommand::Close));
    assert!(w.close());

    // The file knows that its mesh is older than its drawing.
    let mut other = Window::open();
    other.app.open_from(&path);
    let _ = std::fs::remove_file(&path);
    assert_eq!(other.app.drawing.mesh_size, 1.9);
    assert!(other.app.mesh_outdated && !other.app.has_unsaved_work());
    assert_eq!(other.app.project.path.as_deref(), Some(path.as_path()));
}

#[test]
fn new_results_count_as_unsaved_work() {
    let mut w = Window::open();
    let ctx = w.ctx.clone();
    w.app.start_solve(&ctx);
    while w.app.solving {
        std::thread::sleep(std::time::Duration::from_millis(5));
        w.app.poll_worker();
    }
    assert!(w.app.result.is_some() && w.app.has_unsaved_work());
}

#[test]
fn dxf_comes_with_its_piezometric_line() {
    let path = std::env::temp_dir().join(format!("tensolyth_gui_{}.dxf", std::process::id()));
    let mut w = Window::open();
    let line = vec![[0.0, 8.0], [20.0, 6.0]];
    let water = WaterCondition::piezo(line).unwrap();
    w.app.model.as_mut().unwrap().stages[1].water = water.clone();
    export_dxf(&path, &w.app.drawing, Some((w.model(), 1))).unwrap();
    let mut other = Window::open();
    other.app.import_dxf_from(&path);
    let _ = std::fs::remove_file(&path);
    other.frame(vec![]);
    assert_eq!(other.app.drawing.regions.len(), 2);
    assert!(other.model().stages.iter().all(|s| s.water == water));
    assert!(other.app.mesh_outdated && other.app.remesh());
}

/// The default model with a second stage that carries more load, solved.
fn solved() -> Window {
    let mut w = Window::open();
    w.app.load_example(0);
    let model = w.app.model.as_mut().unwrap();
    let mut heavy = model.stages[0].clone();
    heavy.name = "heavy".into();
    for load in &mut heavy.loads {
        if let StageLoad::Edge(e) = load {
            e.qn *= 3.0;
        }
    }
    model.stages.push(heavy);
    w.app.restart_history();
    let ctx = w.ctx.clone();
    w.app.start_solve(&ctx);
    while w.app.solving {
        std::thread::sleep(std::time::Duration::from_millis(5));
        w.app.poll_worker();
    }
    assert_eq!(w.app.result.as_ref().unwrap().stages.len(), 2, "{}", w.app.status_text);
    w.app.selected_stage = 0;
    w.frame(vec![]);
    w
}

impl Window {
    /// Meshes drawn with the palette: the elements and the legend.
    fn contour_meshes(&self) -> Vec<&egui::Mesh> {
        let meshes = self.shapes.iter().filter_map(|s| match s {
            egui::Shape::Mesh(m) => Some(&**m),
            _ => None,
        });
        meshes.filter(|m| m.texture_id != egui::TextureId::default()).collect()
    }

    fn lines_of(&self, color: egui::Color32) -> usize {
        let drawn = |s: &&egui::Shape| match s {
            egui::Shape::LineSegment { stroke, .. } => stroke.color == color,
            _ => false,
        };
        self.shapes.iter().filter(drawn).count()
    }

    /// Lowest and highest place in the palette among the elements, over the drawn vertices.
    fn palette_use(&self) -> (f32, f32) {
        let mesh = self.contour_meshes()[0];
        let used = mesh.indices.iter().map(|&i| mesh.vertices[i as usize].uv.x);
        used.fold((f32::MAX, f32::MIN), |(lo, hi), u| (lo.min(u), hi.max(u)))
    }
}

#[test]
fn elements_are_drawn_as_one_smooth_mesh() {
    let mut w = solved();
    let ne: usize = w.model().mesh.continuum_blocks().map(|(_, b)| b.ne()).sum();
    let meshes = w.contour_meshes();
    assert_eq!(meshes.len(), 2, "elements and legend");
    assert_eq!(meshes[0].indices.len(), 3 * 4 * ne);
    let (lo, hi) = w.palette_use();
    assert!(lo < 0.01 && hi > 0.99);

    // Contour lines alone leave the ground in the colours of its materials.
    w.app.contour.fill = contour::Fill::Off;
    w.app.contour.lines = true;
    w.frame(vec![]);
    assert_eq!(w.contour_meshes().len(), 1, "only the legend");

    // Without excess pore pressure there is nothing to scale by.
    w.app.selected_field = ScalarField::ExcessPore;
    w.frame(vec![]);
    assert!(w.contour_meshes().is_empty());
}

#[test]
fn locked_scale_is_the_same_in_every_stage() {
    let mut w = solved();
    w.app.contour.range = contour::RangeMode::AllStages;
    w.frame(vec![]);
    let light = w.palette_use().1;
    w.app.selected_stage = 1;
    w.frame(vec![]);
    let heavy = w.palette_use().1;
    assert!(heavy > 0.99 && light < 0.9, "{light} {heavy}");

    // A custom range starts out as that one and then stays as it is set.
    w.app.contour.range = contour::RangeMode::Custom;
    w.frame(vec![]);
    assert!((w.palette_use().1 - heavy).abs() < 1e-6);
    let key = (ScalarField::DispMag, StressSign::TensionPositive);
    w.app.contour.custom.get_mut(&key).unwrap().1 *= 2.0;
    w.frame(vec![]);
    assert!((w.palette_use().1 - 0.5).abs() < 0.01);
}

#[test]
fn stress_sign_turns_the_scale_around() {
    let mut w = solved();
    w.app.selected_field = ScalarField::S1;
    w.app.contour.range = contour::RangeMode::Custom;
    w.frame(vec![]);
    w.app.results_win.stress_sign = StressSign::CompressionPositive;
    w.frame(vec![]);
    let range = |field, sign| w.app.contour.custom[&(field, sign)];
    let largest = range(ScalarField::S1, StressSign::CompressionPositive);
    assert!(largest.1 > 0.0, "the ground is compressed");
    w.app.selected_field = ScalarField::S3;
    w.app.results_win.stress_sign = StressSign::TensionPositive;
    w.frame(vec![]);
    let s3 = w.app.contour.custom[&(ScalarField::S3, StressSign::TensionPositive)];
    assert_eq!(largest, (-s3.1, -s3.0));
}

impl Window {
    /// Run the strength reduction on the slope example, coarsely.
    fn slope_with_srf() -> Self {
        let mut w = Window::open();
        let slope = tensolyth_examples::EXAMPLES.iter().position(|e| e.id == "plaxis_bishop_slope");
        w.app.load_example(slope.unwrap());
        w.app.srf.options.tol = 0.2;
        w.app.srf.options.f_max = 4.0;
        let ctx = w.ctx.clone();
        w.app.start_srf(&ctx);
        let mut seen_running = false;
        while w.app.solving {
            std::thread::sleep(std::time::Duration::from_millis(5));
            w.frame(vec![]);
            seen_running |= w.app.solving && !w.app.srf.trials.is_empty();
        }
        assert!(seen_running, "trials arrive while the analysis runs");
        assert!(w.app.srf_result.is_some(), "{}", w.app.status_text);
        w.frame(vec![]);
        w
    }
}

#[test]
fn critical_srf_state_is_shown_and_kept_in_the_file() {
    let mut w = Window::slope_with_srf();
    let factor = w.app.srf_result.as_ref().unwrap().factor;
    assert_eq!(w.app.srf.trials.len(), w.app.srf_result.as_ref().unwrap().trials.len());
    // It comes up by itself, though the model itself has not been solved.
    assert!(w.app.result.is_none() && w.app.post_cache.critical);
    let name = &w.app.shown_results().0.unwrap().stages[0].name;
    assert!(name.ends_with(&format!("at SRF {factor:.3}")), "{name}");
    w.app.selected_field = ScalarField::GammaMax;
    w.app.results_win.show_query = true;
    w.app.results_win.show_interpret = true;
    w.app.results_win.queried_node = Some(0);
    w.frame(vec![]);
    assert_eq!(w.contour_meshes().len(), 2);

    // The solved stage and the critical state do not mix up their fields.
    let key = (0, ScalarField::GammaMax);
    let critical = w.app.post_cache.fields[&key].values.clone();
    let ctx = w.ctx.clone();
    w.app.start_solve(&ctx);
    while w.app.solving {
        std::thread::sleep(std::time::Duration::from_millis(5));
        w.app.poll_worker();
    }
    w.frame(vec![]);
    assert!(w.app.srf_result.is_some() && !w.app.post_cache.critical);
    assert_ne!(w.app.post_cache.fields[&key].values, critical);
    w.app.show_critical();
    w.frame(vec![]);
    assert_eq!(w.app.post_cache.fields[&key].values, critical);

    let path = std::env::temp_dir().join(format!("tensolyth_srf_{}.tlproj", std::process::id()));
    assert!(w.app.save_to(&path), "{}", w.app.status_text);
    let mut other = Window::open();
    other.app.open_from(&path);
    let _ = std::fs::remove_file(&path);
    assert_eq!(other.app.srf.options, w.app.srf.options);
    assert_eq!(other.app.srf.trials.len(), w.app.srf.trials.len());
    other.app.show_critical();
    other.app.selected_field = ScalarField::GammaMax;
    other.frame(vec![]);
    assert!(other.app.post_cache.critical && other.contour_meshes().len() == 2);
    // Leaving the last stage by any way leaves the critical state.
    let last = other.app.selected_stage;
    if last > 0 {
        other.app.selected_stage = 0;
        other.frame(vec![]);
        other.app.selected_stage = last;
        other.frame(vec![]);
        assert!(!other.app.post_cache.critical);
        other.app.show_critical();
        other.frame(vec![]);
    }

    // Editing the model discards the state along with the other results.
    other.app.invalidate_results();
    other.frame(vec![]);
    assert!(!other.app.post_cache.critical && other.app.srf.trials.is_empty());
}

#[test]
fn search_area_is_picked_on_the_canvas() {
    let mut w = Window::open();
    w.app.mode = WorkspaceMode::MeshAndResults;
    // The panels take two frames to settle.
    w.frame(vec![]);
    w.frame(vec![]);
    w.app.srf.picking_area = true;
    w.click([3.0, 2.0]);
    assert!(w.app.srf.picking_area && w.app.srf.options.search_area.is_none());
    w.click([9.0, 7.0]);
    let [a, b] = w.app.srf.options.search_area.unwrap();
    for (p, q) in [(a, [3.0, 2.0]), (b, [9.0, 7.0])] {
        assert!((p[0] - q[0]).abs() < 0.05 && (p[1] - q[1]).abs() < 0.05);
    }
    assert!(!w.app.srf.picking_area);
    w.app.srf.picking_area = true;
    w.click([1.0, 1.0]);
    w.key(Key::Escape);
    assert!(!w.app.srf.picking_area && w.app.srf.first_corner.is_none());
}

#[test]
fn every_field_draws_and_the_undeformed_outline_follows_the_scale() {
    let mut w = Window::slope_with_srf();
    for field in [
        ScalarField::SxxTotal,
        ScalarField::SyyTotal,
        ScalarField::S1Total,
        ScalarField::S3Total,
        ScalarField::StrengthFactor,
        ScalarField::Exx,
        ScalarField::Eyy,
        ScalarField::Ev,
    ] {
        for sign in [StressSign::TensionPositive, StressSign::CompressionPositive] {
            w.app.selected_field = field;
            w.app.results_win.stress_sign = sign;
            w.frame(vec![]);
            assert_eq!(w.contour_meshes().len(), 2, "{field:?} {sign:?}");
        }
    }
    // Total and effective stresses are not mixed up in the cache.
    assert!(!w.app.post_cache.total_spr_by_stage.is_empty());

    let outline = |w: &mut Window, scale| {
        w.app.deform_scale = scale;
        w.frame(vec![]);
        w.lines_of(stage_canvas::UNDEFORMED)
    };
    assert_eq!(outline(&mut w, 0.0), 0);
    assert!(outline(&mut w, 20.0) > 10);
}

/// An example, solved and shown at its last stage.
fn solved_example(id: &str) -> Window {
    let mut w = Window::open();
    let example = tensolyth_examples::EXAMPLES.iter().position(|e| e.id == id);
    w.app.load_example(example.unwrap());
    let ctx = w.ctx.clone();
    w.app.start_solve(&ctx);
    while w.app.solving {
        std::thread::sleep(std::time::Duration::from_millis(5));
        w.app.poll_worker();
    }
    assert!(w.app.result.is_some(), "{}", w.app.status_text);
    w.app.selected_stage = w.model().stages.len() - 1;
    w.frame(vec![]);
    w.frame(vec![]);
    w
}

impl Window {
    /// Everything written in the last frame.
    fn texts(&self) -> Vec<String> {
        fn collect(shape: &egui::Shape, out: &mut Vec<String>) {
            match shape {
                egui::Shape::Text(t) => out.push(t.galley.text().to_owned()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| collect(s, out)),
                _ => {}
            }
        }
        let mut out = Vec::new();
        self.shapes.iter().for_each(|s| collect(s, &mut out));
        out
    }

    fn says(&self, text: &str) -> bool {
        self.texts().iter().any(|t| t.contains(text))
    }
}

#[test]
fn clicked_anchor_opens_its_chart() {
    let mut w = solved_example("rs2_b5_embedded_tieback");
    let stage = w.app.result.as_ref().unwrap().stages.last().unwrap();
    let bolts = bolt_profiles(w.model(), stage);
    let force = |s: &tensolyth_post::BoltSegment| s.axial.abs();
    let largest = bolts.iter().flat_map(|b| &b.segments).map(force).fold(0.0, f64::max);
    assert!(largest > 0.0);
    assert!(w.says(&format!("T = {largest:.1} kN")), "{:?}", w.texts());
    w.app.results_win.layers.bolts = result_layers::BoltDiagram::Off;
    w.frame(vec![]);
    assert!(!w.says("T = "));

    let [a, b] = bolts[0].segments[0].nodes.map(|n| w.model().mesh.coords[n]);
    let middle = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
    w.app.deform_scale = 0.0;
    w.frame(vec![]);
    w.click(middle);
    assert_eq!(w.app.results_win.layers.bolt, Some((bolts[0].tag.clone(), 1)));
    assert!(w.app.results_win.show_structures);
    w.frame(vec![]);
    assert!(w.says("Largest use"));
}

#[test]
fn groundwater_layers_show_the_flow() {
    let mut w = solved_example("plaxis_dupuit_seepage");
    assert!(w.lines_of(result_layers::WATER_TABLE) > 5);
    assert_eq!(w.lines_of(result_layers::FLOW), 0);
    let layers = &mut w.app.results_win.layers;
    (layers.vectors, layers.equipotentials) = (true, true);
    w.frame(vec![]);
    assert!(w.lines_of(result_layers::FLOW) > 30);
    assert!(w.lines_of(result_layers::EQUIPOTENTIAL) > 50);

    // A section drawn upwards through the dam.
    w.app.results_win.layers.picking_section = true;
    w.click([10.0, -0.5]);
    w.click([10.0, 10.5]);
    let layers = &w.app.results_win.layers;
    assert!(layers.section.is_some() && !layers.picking_section);
    w.frame(vec![]);
    let q = w.app.post_cache.discharge.unwrap().2.unwrap();
    assert!((q / 1.9e-5 - 1.0).abs() < 0.05, "{q}");
    assert!(w.says(&format!("Q = {q:.3e} m3/s/m")));

    // Outside the ground there is none, and Esc gives up a section half drawn.
    w.app.results_win.layers.section = Some([[50.0, 0.0], [50.0, 5.0]]);
    w.frame(vec![]);
    assert!(w.app.post_cache.discharge.unwrap().2.is_none());
    w.app.results_win.layers.picking_section = true;
    w.click([5.0, 1.0]);
    w.key(Key::Escape);
    let layers = &w.app.results_win.layers;
    assert!(!layers.picking_section && layers.section_start.is_none());
}

#[test]
fn support_capacity_keeps_results_and_joins_the_undo() {
    let mut w = solved_example("lined_tunnel");
    w.app.capacity.open = true;
    w.frame(vec![]);
    w.frame(vec![]);
    assert!(w.says("no strengths yet"));
    let liner = w.app.model.as_mut().unwrap().liners.get_mut("shotcrete").unwrap();
    liner.section = Some(tensolyth_model::LinerSection::plain(liner));
    w.frame(vec![]);
    w.frame(vec![]);
    assert!(w.says("M-N: smallest FS") && w.says("V-N: smallest FS"), "{:?}", w.texts());
    assert!(!w.says("Solved with EA"), "a plain section has the stiffness of the liner");
    assert!(w.app.result.is_some());
    w.ctrl(Key::Z);
    assert!(w.model().liners["shotcrete"].section.is_none());
    assert!(w.app.result.is_some(), "the solver does not use the section");

    // The name of a stage is of no concern to the results either, but its loads are.
    w.app.model.as_mut().unwrap().stages[0].name = "start".into();
    w.frame(vec![]);
    w.ctrl(Key::Z);
    let name = w.model().stages[0].name.clone();
    assert!(name != "start" && w.app.result.as_ref().unwrap().stages[0].name == name);
    w.app.model.as_mut().unwrap().stages[0].seismic_kh = 0.1;
    w.frame(vec![]);
    w.ctrl(Key::Z);
    assert!(w.app.result.is_none());
}

#[test]
fn sections_from_the_designer_need_a_model() {
    let mut w = Window::open();
    let spec = tensolyth_cad::LiningSystem::default().to_liner_spec().unwrap();
    let name = spec.name.clone();
    w.app.add_liner(spec.clone());
    assert!(w.app.status_text.contains("Added") && w.model().liners.contains_key(&name));
    w.app.add_liner(spec.clone());
    assert!(w.app.status_text.contains("Replaced"));
    w.app.model = None;
    w.app.add_liner(spec);
    assert!(w.app.status_text.contains("Generate a mesh"));
}

#[test]
fn a_line_cannot_be_finished_while_solving() {
    let mut w = Window::open();
    w.app.cad.tool = CadTool::DrawPiezoLine;
    w.app.cad.draft_pts = vec![[0.0, 8.0], [20.0, 8.0]];
    w.app.solving = true;
    w.frame(vec![]);
    w.frame(vec![]);
    w.press_text("Finish");
    assert_eq!(w.app.cad.draft_pts.len(), 2);
    assert_eq!(w.model().stages[0].water, WaterCondition::None);
    w.app.solving = false;
    w.frame(vec![]);
    w.press_text("Finish");
    assert!(w.app.cad.draft_pts.is_empty());
}

#[test]
fn interface_diagrams_show_pressure_and_opening() {
    let mut w = solved_example("unilateral_contact");
    let show = |w: &mut Window, stage, diagram| {
        w.app.selected_stage = stage;
        w.app.results_win.layers.interfaces = diagram;
        w.frame(vec![]);
        w.frame(vec![]);
    };
    // Pressed together first, then lifted by 5 mm.
    show(&mut w, 0, InterfaceDiagram::Pressure);
    assert!(w.says("299.1 kPa"), "{:?}", w.texts());
    show(&mut w, 0, InterfaceDiagram::Gap);
    assert!(!w.says(" mm"), "closed");
    show(&mut w, 1, InterfaceDiagram::Gap);
    assert!(w.says("5.00 mm"));
    w.app.results_win.show_contact = true;
    w.frame(vec![]);
    w.frame(vec![]);
    assert!(w.says("Plastic slip") && !w.says("older version"));
}

#[test]
fn query_line_takes_corners_and_outlines() {
    let mut w = solved_example("lined_tunnel");
    w.app.deform_scale = 0.0;
    w.app.results_win.query_pick = QueryPick::Line;
    w.click([-15.0, 10.0]);
    w.click([0.0, 10.0]);
    assert_eq!(w.app.results_win.query_draft.len(), 2);
    w.double_click([15.0, 14.0]);
    let query = w.app.results_win.query.clone();
    assert_eq!((query.len(), w.app.results_win.query_pick), (3, QueryPick::Off));
    assert!((query[1][0]).abs() < 0.1 && (query[1][1] - 10.0).abs() < 0.1);
    assert!(w.app.results_win.show_query);
    w.frame(vec![]);
    let (_, profiles) = w.app.post_cache.profiles.as_ref().unwrap();
    assert_eq!(profiles.len(), 2, "one for each stage");
    assert!(profiles.iter().all(|p| p.values.iter().all(|v| v.is_finite())));

    // Enter ends a line as well, and Esc gives one up.
    w.app.results_win.show_query = false;
    w.app.results_win.query_pick = QueryPick::Line;
    w.click([-15.0, -10.0]);
    w.click([15.0, -10.0]);
    w.key(Key::Enter);
    assert_eq!(w.app.results_win.query.len(), 2);
    w.app.results_win.show_query = false;
    w.app.results_win.query_pick = QueryPick::Line;
    w.click([0.0, 15.0]);
    w.key(Key::Escape);
    assert!(w.app.results_win.query_draft.is_empty() && w.app.results_win.query.len() == 2);

    w.app.results_win.query_pick = QueryPick::Outline;
    w.click([0.0, 0.0]);
    let around = &w.app.results_win.query;
    assert!(around.len() > 20 && around[0] == around[around.len() - 1]);
    w.frame(vec![]);
    // Shared by a tunnel and the ground around it, so every point has a value.
    let (_, profiles) = w.app.post_cache.profiles.as_ref().unwrap();
    assert!(profiles[1].values.iter().all(|v| v.is_finite()));
}

#[test]
fn resting_pointer_tells_the_values_below() {
    let mut w = solved_example("rs2_b5_embedded_tieback");
    w.app.deform_scale = 0.0;
    w.frame(vec![]);
    let rest = |w: &mut Window, p| {
        let at = w.screen(p);
        w.frame(vec![Event::PointerMoved(at)]);
        assert!(!w.says("Region "), "not while it moves");
        w.time += 1.0;
        w.frame(vec![]);
        w.frame(vec![]);
    };
    rest(&mut w, [17.0, 3.0]);
    assert!(w.says("Region ") && w.says("|u| [m]: "), "{:?}", w.texts());
    let stage = w.app.result.as_ref().unwrap().stages.last().unwrap();
    let part = bolt_profiles(w.model(), stage).remove(0).segments.remove(0);
    let [a, b] = part.nodes.map(|n| w.model().mesh.coords[n]);
    rest(&mut w, [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]);
    assert!(w.says(&format!("T = {:.1} of", part.axial)));
    w.app.results_win.data_tips = false;
    w.frame(vec![]);
    assert!(!w.says("Region "));
}

#[test]
fn node_history_runs_over_all_stages() {
    let mut w = solved_example("lined_tunnel");
    w.app.results_win.queried_node = Some(0);
    w.app.results_win.show_interpret = true;
    w.frame(vec![]);
    w.frame(vec![]);
    assert!(w.says("Stage history"), "{:?}", w.texts());
}

#[test]
fn exports_write_files_and_leave_the_window_alone() {
    let mut w = solved_example("rs2_b5_embedded_tieback");
    let (canvas, before) = (w.app.canvas, w.contour_meshes().len());
    let picture = w.app.picture(2.0);
    assert_eq!(picture.width, (2.0 * canvas.width()).round() as usize);
    // Contours in many colours above, and a white title block below.
    let colors: std::collections::HashSet<_> = picture.pixels.iter().collect();
    assert!(colors.len() > 500);
    assert_eq!(picture.pixels[picture.pixels.len() - 1], [255; 3]);
    w.frame(vec![]);
    assert_eq!((w.app.canvas, w.contour_meshes().len()), (canvas, before));

    let dir = std::env::temp_dir().join(format!("tensolyth_exports_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for kind in Export::ALL {
        let path = dir.join(format!("{kind:?}.{}", kind.file().1));
        w.app.export(kind, &path);
        assert!(w.app.status_text.starts_with("Exported"), "{}", w.app.status_text);
        assert!(std::fs::metadata(&path).unwrap().len() > 100, "{kind:?}");
    }
    w.app.export(Export::Svg, &dir.join("missing").join("a.svg"));
    assert!(w.app.status_text.starts_with("Export failed"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn geogrids_and_bolts_across_the_mesh_are_drawn() {
    let mut w = Window::open();
    w.app.cad.tool = CadTool::DrawGeogrid;
    w.click([13.0, 8.0]);
    w.click([19.0, 8.0]);
    w.click_with([19.0, 8.0], PointerButton::Secondary);
    w.app.cad.tool = CadTool::DrawBolt;
    w.app.cad.bolt.across = true;
    w.click([12.0, 7.0]);
    w.click([16.0, 5.0]);
    assert!(w.app.remesh());
    let m = w.model();
    let grid = m.mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("geogrid_1")).unwrap();
    assert!(grid.ne() > 1 && m.bolts["geogrid_1"].tension_only);
    let bolt = &w.app.drawing.bolts[0];
    assert!(bolt.across && m.bolts.contains_key(bolt.tag()));
    assert!(!m.mesh.hanging.is_empty());
    m.validate().unwrap();
}

#[test]
fn conditions_of_a_stage_are_shown_and_solved() {
    use tensolyth_model::*;
    let mut w = Window::open();
    w.app.selected_stage = 1;
    let model = w.app.model.as_mut().unwrap();
    let soil = model.region_material[&1].clone();
    let stage = &mut model.stages[1];
    stage.fixities = vec![
        Fixity::sliding("left", Roller::Normal),
        Fixity::sliding("right", Roller::Along(30.0)),
    ];
    stage.released = vec!["left".into(), "right".into()];
    let spring = |name: &str, place| Spring {
        name: name.into(),
        place,
        stiffness: [100.0, 50.0],
        compression_only: false,
    };
    stage.springs = vec![
        spring("bed", SpringPlace::Bed("right".into())),
        spring("nodes", SpringPlace::Nodes("top".into())),
    ];
    stage.pore_rules.insert(soil, PoreRule::Overburden { ru: 0.1 });
    stage.core_softening.insert(2, 50.0);
    let points = vec![[0.0, 0.0], [20.0, 1.0]];
    stage.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        q: [1.0, -5.0],
        profile: Some(LoadProfile { vertical: false, points }),
        ..EdgeLoad::default()
    }));
    stage.dynamics = Some(Dynamics {
        record: vec![[0.0, 0.0], [0.05, 0.5], [0.1, 0.0]],
        watch: vec![WatchPoint { name: "top".into(), at: [0.0, 10.0] }],
        ..Dynamics::new(0.1, 5)
    });
    let before = w.model().stages.clone();
    w.app.mode = WorkspaceMode::MeshAndResults;
    w.app.editors.show_stages = true;
    w.frame(vec![]);
    for title in
        ["Supports and springs of this stage", "Pore pressure rules", "Tunnel core", "Shaking"]
    {
        w.frame(vec![]);
        w.press_text(title);
    }
    w.frame(vec![]);
    assert!(w.shows("Compression only") && w.shows("Set factors"));
    w.app.editors.show_boundaries = true;
    w.app.editors.show_structures = true;
    w.frame(vec![]);
    w.frame(vec![]);
    assert_eq!(w.model().stages, before, "showing changes nothing");

    let result = tensolyth_fem::run_model(w.model()).unwrap();
    w.app.result = Some(result);
    w.app.results_win.show_motion = true;
    w.app.results_win.show_structures = true;
    w.app.editors.show_stages = false;
    w.frame(vec![]);
    w.frame(vec![]);
    assert!(w.shows("Largest acceleration in the model"));
    assert!(w.shows("Spring 'bed'"));
}

#[test]
fn sliding_supports_and_beds_are_assigned_by_picking() {
    let mut w = Window::open();
    w.app.selected_stage = 1;
    w.app.assign.tool = Some(AssignTool::Boundary);
    let pick = |w: &mut Window| {
        let segments = w.app.drawing.boundary_segments().unwrap();
        let right = segments.iter().find(|s| s.ends.iter().all(|p| p[0] == 20.0)).unwrap();
        w.app.assign.picked = vec![right.span.clone()];
    };
    pick(&mut w);
    w.app.assign_to_boundary(BoundaryCommand::Slide);
    pick(&mut w);
    w.app.assign_to_boundary(BoundaryCommand::Bed(500.0));
    let m = w.model();
    m.validate().unwrap();
    assert!(m.stages[0].fixities.is_empty() && m.stages[0].springs.is_empty());
    let stage = &m.stages[1];
    assert!(m.mesh.node_sets.contains_key(&stage.fixities[0].node_set));
    assert!(m.mesh.edge_sets.contains_key(stage.springs[0].place.set()));
}

#[test]
fn mesh_stays_while_the_solver_runs() {
    let mut w = Window::open();
    let nodes = w.model().mesh.nn();
    w.app.solving = true;
    w.app.drawing.mesh_size = 1.0;
    w.frame(vec![]);
    w.press_text("4. Mesh");
    assert_eq!(w.model().mesh.nn(), nodes);
    assert!(!w.app.remesh());
    w.app.solving = false;
    w.press_text("4. Mesh");
    assert!(w.model().mesh.nn() > nodes);
}

#[test]
fn window_is_free_again_after_a_solver_crash() {
    let mut w = Window::open();
    let (tx, rx) = mpsc::channel();
    (w.app.solving, w.app.rx) = (true, Some(rx));
    w.frame(vec![]);
    assert!(w.app.solving, "nothing has arrived yet");
    drop(tx);
    w.frame(vec![]);
    assert!(!w.app.solving && w.app.rx.is_none());
    assert!(w.app.status_text.contains("unexpectedly"), "{}", w.app.status_text);
}

#[test]
fn solving_keeps_the_geometry_of_an_open_example() {
    let mut w = Window::open();
    w.app.load_example(0);
    w.frame(vec![]);
    let mesh = w.model().mesh.clone();
    w.app.drawing.add_rectangle("another", 9, 30.0, 0.0, 5.0, 5.0);
    w.frame(vec![]);
    assert!(!w.app.mesh_outdated);
    assert!(w.app.mesh_is_ready());
    assert_eq!(w.model().mesh, mesh);
    assert!(w.app.solve_log.iter().any(|l| l.contains("not its geometry")));
    // Asking for the mesh of the drawing still gives it.
    w.app.generate_mesh_from_cad();
    assert!(w.app.mesh_from_drawing && w.model().mesh != mesh);
}

#[test]
fn renamed_stages_keep_their_results() {
    let mut w = solved();
    w.app.model.as_mut().unwrap().stages[0].name = "renamed".into();
    w.app.editors.show_stages = true;
    w.frame(vec![]);
    let result = w.app.result.as_ref().expect("a name changes no result");
    assert_eq!(result.stages[0].name, "renamed");
}

#[test]
fn cad_files_tell_when_they_fail() {
    let mut w = Window::open();
    let dir = std::env::temp_dir().join(format!("tensolyth_cad_{}", std::process::id()));
    let path = dir.join("drawing.tlcad.json");
    w.app.save_cad(&path);
    assert!(w.app.status_text.contains("not saved"), "{}", w.app.status_text);
    std::fs::create_dir_all(&dir).unwrap();
    w.app.save_cad(&path);
    assert!(w.app.status_text.starts_with("Saved CAD"), "{}", w.app.status_text);
    let drawing = std::mem::take(&mut w.app.drawing);
    w.app.load_cad(&path);
    assert_eq!(w.app.drawing.regions.len(), drawing.regions.len());
    std::fs::write(&path, "{ broken").unwrap();
    w.app.load_cad(&path);
    assert!(w.app.status_text.contains("not loaded"), "{}", w.app.status_text);
    assert_eq!(w.app.drawing.regions.len(), drawing.regions.len());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn forgotten_core_support_can_be_taken_off() {
    let mut w = Window::open();
    let stage = &mut w.app.model.as_mut().unwrap().stages[1];
    stage.active_regions = None;
    stage.core_support.insert(2, 60.0);
    assert!(w.model().validate().is_err());
    w.app.selected_stage = 1;
    w.app.mode = WorkspaceMode::MeshAndResults;
    w.app.editors.show_stages = true;
    w.frame(vec![]);
    // Sections above it have to be drawn before it is in its place.
    w.frame(vec![]);
    w.press_text("Tunnel core");
    w.frame(vec![]);
    assert!(w.shows("is not excavated, please uncheck"));
}
