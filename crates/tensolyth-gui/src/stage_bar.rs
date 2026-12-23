//! Always-visible stage tabs and the stage list operations behind them.

use tensolyth_model::Stage;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StageAction {
    Select(usize),
    /// Append a stage that continues from the last one.
    Add,
    Duplicate(usize),
    Rename(usize, String),
    MoveEarlier(usize),
    MoveLater(usize),
    Delete(usize),
}

/// Draw the tabs. Selecting is always possible, editing only if `editable`.
pub fn show_stage_tabs(
    ui: &mut egui::Ui,
    stages: &[Stage],
    selected: usize,
    editable: bool,
) -> Option<StageAction> {
    let mut action = None;
    ui.horizontal_wrapped(|ui| {
        ui.weak("Stages:");
        for (i, st) in stages.iter().enumerate() {
            let tab = ui.selectable_label(i == selected, format!("{}. {}", i + 1, st.name));
            if tab.clicked() || tab.secondary_clicked() {
                action = Some(StageAction::Select(i));
            }
            if !editable {
                continue;
            }
            tab.context_menu(|ui| {
                let mut name = st.name.clone();
                ui.horizontal(|ui| {
                    ui.label("Name:");
                    let edit = egui::TextEdit::singleline(&mut name).desired_width(140.0);
                    if ui.add(edit).changed() {
                        action = Some(StageAction::Rename(i, name.clone()));
                    }
                });
                ui.separator();
                let mut item = |ui: &mut egui::Ui, enabled: bool, text: &str, a: StageAction| {
                    if ui.add_enabled(enabled, egui::Button::new(text)).clicked() {
                        action = Some(a);
                        ui.close_menu();
                    }
                };
                item(ui, true, "Duplicate", StageAction::Duplicate(i));
                item(ui, i > 0, "Move earlier", StageAction::MoveEarlier(i));
                item(
                    ui,
                    i + 1 < stages.len(),
                    "Move later",
                    StageAction::MoveLater(i),
                );
                ui.separator();
                // Stage edits have no undo, so deleting takes a second click.
                ui.add_enabled_ui(stages.len() > 1, |ui| {
                    ui.menu_button("Delete", |ui| {
                        item(
                            ui,
                            true,
                            &format!("Delete '{}'", st.name),
                            StageAction::Delete(i),
                        );
                    });
                });
            });
        }
        if ui
            .add_enabled(editable, egui::Button::new("+"))
            .on_hover_text("Add a stage that continues from the last one")
            .clicked()
        {
            action = Some(StageAction::Add);
        }
    });
    action
}

/// Apply `action`, keeping `selected` on the stage the user is working on. Returns `true` if solved
/// results no longer match the stages.
pub fn apply_stage_action(
    stages: &mut Vec<Stage>,
    selected: &mut usize,
    action: StageAction,
) -> bool {
    match action {
        StageAction::Select(i) => {
            *selected = i;
            false
        }
        StageAction::Rename(i, name) => {
            stages[i].name = name;
            false
        }
        StageAction::Add => {
            add_stage(stages, "");
            *selected = stages.len() - 1;
            true
        }
        StageAction::Duplicate(i) => {
            let mut copy = stages[i].clone();
            copy.name = unused_name(stages, &format!("{} copy", copy.name));
            stages.insert(i + 1, copy);
            *selected = i + 1;
            true
        }
        StageAction::MoveEarlier(i) => {
            stages.swap(i, i - 1);
            *selected = i - 1;
            true
        }
        StageAction::MoveLater(i) => {
            stages.swap(i, i + 1);
            *selected = i + 1;
            true
        }
        StageAction::Delete(i) => {
            stages.remove(i);
            if *selected > i || *selected == stages.len() {
                *selected = selected.saturating_sub(1);
            }
            true
        }
    }
}

/// Append a stage that changes nothing by itself: loads, water, overrides, regions, and supports are
/// totals in every stage, so they continue from the last one. One-time settings start fresh. An empty
/// `name` gives the stage a numbered one.
pub fn add_stage(stages: &mut Vec<Stage>, name: &str) {
    let name = if name.is_empty() {
        unused_name(stages, &format!("stage_{}", stages.len() + 1))
    } else {
        unused_name(stages, name)
    };
    let next = match stages.last() {
        Some(last) => Stage {
            name,
            load_split: 1.0,
            reset_displacements: false,
            drained: false,
            ..last.clone()
        },
        None => Stage::new(name),
    };
    stages.push(next);
}

fn unused_name(stages: &[Stage], wanted: &str) -> String {
    let taken = |n: &str| stages.iter().any(|s| s.name == n);
    if !taken(wanted) {
        return wanted.to_string();
    }
    (2..)
        .map(|k| format!("{wanted} {k}"))
        .find(|n| !taken(n))
        .unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::{BTreeMap, BTreeSet};
    use tensolyth_model::{EdgeLoad, StageLoad, WaterCondition};

    fn stages(names: &[&str]) -> Vec<Stage> {
        names.iter().map(|n| Stage::new(*n)).collect()
    }

    fn names(stages: &[Stage]) -> Vec<&str> {
        stages.iter().map(|s| s.name.as_str()).collect()
    }

    #[test]
    fn added_stage_continues_from_the_last_one() {
        let last = Stage {
            active_regions: Some(BTreeSet::from([1])),
            active_structures: BTreeSet::from(["wall".into()]),
            material_override: BTreeMap::from([(1, "grouted".into())]),
            loads: vec![StageLoad::Edge(EdgeLoad {
                edge_set: "top".into(),
                qn: 20.0,
                qt: 0.0,
            })],
            water: WaterCondition::piezo(vec![[0.0, 4.0]]).unwrap(),
            load_split: 0.4,
            reset_displacements: true,
            drained: true,
            ..Stage::new("excavate")
        };
        let mut list = vec![Stage::new("initial"), last.clone()];
        let mut selected = 0;
        assert!(apply_stage_action(&mut list, &mut selected, StageAction::Add));
        assert_eq!(selected, 2);
        assert_eq!(
            list[2],
            Stage {
                name: "stage_3".into(),
                load_split: 1.0,
                reset_displacements: false,
                drained: false,
                ..last
            }
        );
    }

    #[test]
    fn selection_follows_moved_duplicated_and_deleted_stages() {
        let mut list = stages(&["a", "b", "c"]);
        let mut selected = 0;
        apply_stage_action(&mut list, &mut selected, StageAction::MoveLater(0));
        assert_eq!((names(&list), selected), (vec!["b", "a", "c"], 1));
        apply_stage_action(&mut list, &mut selected, StageAction::MoveEarlier(1));
        assert_eq!((names(&list), selected), (vec!["a", "b", "c"], 0));
        apply_stage_action(&mut list, &mut selected, StageAction::Duplicate(0));
        assert_eq!((names(&list), selected), (vec!["a", "a copy", "b", "c"], 1));

        // Deleting an earlier stage keeps the selected one; deleting the last selects its neighbour.
        selected = 3;
        apply_stage_action(&mut list, &mut selected, StageAction::Delete(0));
        assert_eq!((names(&list), selected), (vec!["a copy", "b", "c"], 2));
        apply_stage_action(&mut list, &mut selected, StageAction::Delete(2));
        assert_eq!((names(&list), selected), (vec!["a copy", "b"], 1));
    }

    #[test]
    fn only_selecting_and_renaming_keep_results() {
        let mut list = stages(&["a", "b"]);
        let mut selected = 0;
        let rename = StageAction::Rename(1, "dig".into());
        assert!(!apply_stage_action(&mut list, &mut selected, rename));
        assert!(!apply_stage_action(&mut list, &mut selected, StageAction::Select(1)));
        assert_eq!((names(&list), selected), (vec!["a", "dig"], 1));
        assert!(apply_stage_action(&mut list, &mut selected, StageAction::Duplicate(1)));
    }
}
