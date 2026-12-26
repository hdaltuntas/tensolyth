//! 8-step guided geotechnical workflow bar (Geometry -> Results).

use egui::Color32;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WorkflowStep {
    Geometry,
    Supports,
    FixityLoad,
    Mesh,
    Materials,
    Stages,
    Solve,
    Results,
}

impl WorkflowStep {
    pub const ALL: [WorkflowStep; 8] = [
        Self::Geometry,
        Self::Supports,
        Self::FixityLoad,
        Self::Mesh,
        Self::Materials,
        Self::Stages,
        Self::Solve,
        Self::Results,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Geometry => "1. Geometry",
            Self::Supports => "2. Supports",
            Self::FixityLoad => "3. Fixity/Load",
            Self::Mesh => "4. Mesh",
            Self::Materials => "5. Materials",
            Self::Stages => "6. Stages",
            Self::Solve => "7. Solve",
            Self::Results => "8. Results",
        }
    }
}

pub struct WorkflowStatus {
    pub has_geometry: bool,
    pub has_supports: bool,
    pub has_fixity_or_load: bool,
    pub has_fresh_mesh: bool,
    pub has_materials: bool,
    pub has_stages: bool,
    pub has_solved: bool,
}

impl WorkflowStatus {
    pub fn is_done(&self, step: WorkflowStep) -> bool {
        match step {
            WorkflowStep::Geometry => self.has_geometry,
            WorkflowStep::Supports => self.has_supports,
            WorkflowStep::FixityLoad => self.has_fixity_or_load,
            WorkflowStep::Mesh => self.has_fresh_mesh,
            WorkflowStep::Materials => self.has_materials,
            WorkflowStep::Stages => self.has_stages,
            WorkflowStep::Solve => self.has_solved,
            WorkflowStep::Results => self.has_solved,
        }
    }

    pub fn next_hint(&self) -> &'static str {
        if !self.has_geometry {
            "Next: draw soil/rock polygons in CAD or open a Validation Example."
        } else if !self.has_fresh_mesh {
            "Next: generate T6 mesh from CAD geometry."
        } else if !self.has_fixity_or_load {
            "Next: assign boundary fixities and loads."
        } else if !self.has_materials {
            "Next: define constitutive materials and assign to regions."
        } else if !self.has_stages {
            "Next: configure construction stages."
        } else if !self.has_solved {
            "Next: run Solve or SRF stability analysis."
        } else {
            "Ready: inspect contours, N-V-M diagrams, Query Line, Contact, or export VTU/CSV/HTML."
        }
    }
}

/// Draw the 8-step guided workflow bar and return any clicked step. While `solving`, the steps that
/// mesh and solve are locked.
pub fn show_workflow_bar(
    ui: &mut egui::Ui,
    active: WorkflowStep,
    status: &WorkflowStatus,
    solving: bool,
) -> Option<WorkflowStep> {
    let mut clicked = None;
    ui.horizontal_wrapped(|ui| {
        for (i, step) in WorkflowStep::ALL.iter().enumerate() {
            if i > 0 {
                ui.weak("›");
            }
            let done = status.is_done(*step);
            let prefix = if done { "✓ " } else { "" };
            let text = egui::RichText::new(format!("{prefix}{}", step.label())).color(if done {
                Color32::from_rgb(130, 225, 160)
            } else if active == *step {
                Color32::WHITE
            } else {
                Color32::LIGHT_GRAY
            });
            let locked = solving && matches!(step, WorkflowStep::Mesh | WorkflowStep::Solve);
            let label = egui::SelectableLabel::new(active == *step, text);
            if ui.add_enabled(!locked, label).clicked() {
                clicked = Some(*step);
            }
        }
    });
    clicked
}
