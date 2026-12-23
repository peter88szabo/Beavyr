use super::*;
use chelate::{Binding, Helicity, Plan, Shell, LIGANDS};

#[test]
fn crowded_trans_bipyridine_warns_without_altering_or_blocking_site_choices() {
    let mut f = EditorFixture::new("0\n\n");
    for label in [
        "Coordination",
        "Octahedral",
        "Bidentate",
        "Bis",
        "Place template",
        "Pick 4 X sites",
    ] {
        f.click(label);
    }
    let warning = "Short ligand contact under 1.5 Å. Check the geometry.";
    select(&mut f, &[1, 2, 3, 4]);
    assert!(label_rect(&f.frame(vec![], [1280., 720.]), warning).is_none());
    f.click("Clear picks");
    select(&mut f, &[1, 2, 4, 5]);
    assert!(label_rect(&f.frame(vec![], [1280., 720.]), warning).is_some());
    assert_eq!(coordination::vacancies(&f.mol).len(), 6);
    f.click("Place both");
    check_rings(&f.mol, &[("bpy", [1, 2]), ("bpy", [4, 5])]);
    assert_eq!(coordination::vacancies(&f.mol), [(0, 3), (0, 6)]);
}

#[test]
fn mixed_all_bidentate_and_dummy_combinations_preserve_template_connectivity() {
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    let mut choices = vec![(None, false)];
    for l in LIGANDS.iter().filter(|l| l.binding == Binding::Cis) {
        choices.push((Some(l), false));
        if l.donor_ends().is_some() {
            choices.push((Some(l), true));
        }
    }
    let mut total = 0;
    let mut smallest = (f32::INFINITY, String::new());
    for &a in &choices {
        for &b in &choices {
            for &c in &choices {
                let mut mixed = chelate::Mixed::new(0);
                mixed.ligands = [a.0, b.0, c.0];
                mixed.reversed = [a.1, b.1, c.1];
                mixed.pairs = [vec![1, 5], vec![2, 6]];
                let mut m = f.mol.clone();
                let result = mixed.place(&mut m, &f.zmat.selection);
                if mixed.ligands.iter().all(Option::is_none) {
                    assert!(result.is_err());
                    assert_eq!(m.topology, f.mol.topology);
                    continue;
                }
                result.unwrap();
                let mut rings = vec![];
                for (i, mut pair) in [[1, 5], [2, 6], [3, 4]].into_iter().enumerate() {
                    if let Some(l) = mixed.ligands[i] {
                        if mixed.reversed[i] {
                            pair.swap(0, 1);
                        }
                        rings.push((l.code, pair));
                    } else {
                        for site in pair {
                            assert!(coordination::is_site(&m, site));
                            assert_eq!(m.pos[site], f.mol.pos[site]);
                        }
                    }
                }
                check_rings(&m, &rings);
                for (i, p) in m.pos.iter().enumerate() {
                    assert!(p.is_finite());
                    for (j, q) in m.pos[..i].iter().enumerate() {
                        let d = p.distance(*q);
                        if d < smallest.0 {
                            smallest = (d, format!("{rings:?} at {i} and {j}"));
                        }
                    }
                }
                total += 1;
            }
        }
    }
    assert_eq!(total, 3374);
    assert!(smallest.0 > 0.6, "{smallest:?}");
}

#[test]
fn mixed_facial_presets_follow_geometry_for_every_order_of_the_first_two_pairs() {
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    let shell = Shell::new(&f.mol, 0).unwrap();
    let mut checked = 0;
    let mut hands = [0; 2];
    for a in 1usize..=6 {
        for b in 1..=6 {
            for c in 1..=6 {
                for d in 1..=6 {
                    let mut mixed = chelate::Mixed::new(0);
                    mixed.ligands = ["gly", "pic", "pzpy"].map(|code| Some(bidentate(code)));
                    mixed.pairs = [vec![a, b], vec![c, d]];
                    let rest: Vec<usize> = (1..=6).filter(|i| ![a, b, c, d].contains(i)).collect();
                    let fits = rest.len() == 2
                        && a.abs_diff(b) != 3
                        && c.abs_diff(d) != 3
                        && rest[0].abs_diff(rest[1]) != 3;
                    assert_eq!(mixed.check(&shell, &f.zmat.selection, true).is_ok(), fits);
                    if !fits {
                        assert_eq!(shell.winding(&[a, b], &[c, d]), None);
                        continue;
                    }
                    let hand = shell.winding(&[a, b], &[c, d]).unwrap();
                    assert_eq!(shell.winding(&[b, a], &[d, c]), Some(hand));
                    hands[usize::from(hand == Helicity::Delta)] += 1;
                    let face = mixed.face(&shell).unwrap();
                    for flip in [None, Some(0), Some(1), Some(2)] {
                        mixed.reversed = face;
                        if let Some(i) = flip {
                            mixed.reversed[i] = !mixed.reversed[i];
                        }
                        let mut mol = f.mol.clone();
                        mixed.place(&mut mol, &f.zmat.selection).unwrap();
                        let mut pairs = [[a, b], [c, d], [rest[0], rest[1]]];
                        for (p, r) in pairs.iter_mut().zip(mixed.reversed) {
                            if r {
                                p.swap(0, 1);
                            }
                        }
                        check_rings(
                            &mol,
                            &[("gly", pairs[0]), ("pic", pairs[1]), ("pzpy", pairs[2])],
                        );
                        let ends = pairs.map(|p| mol.pos[p[0]].normalize());
                        let trans = (0..3)
                            .filter(|&i| ends[i].dot(ends[(i + 1) % 3]) < -0.9)
                            .count();
                        assert_eq!(trans, usize::from(flip.is_some()));
                        // Measure the winding using the other two actual rings.
                        let [p, q] = pairs[1].map(|i| mol.pos[i]);
                        let [r, s] = pairs[2].map(|i| mol.pos[i]);
                        let twist = (q - p).dot(s - r) * (q - p).dot((r - p).cross(s - r));
                        assert_eq!(twist > 0., hand == Helicity::Delta);
                        checked += 1;
                    }
                }
            }
        }
    }
    assert_eq!(checked, 768);
    assert_eq!(hands, [96, 96]);
}

#[test]
fn invalid_mixed_placements_never_leave_a_partial_ring() {
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    let mut mixed = chelate::Mixed::new(0);
    mixed.ligands = ["gly", "pic", "ox"].map(|code| Some(bidentate(code)));
    let before = f.mol.clone();
    for picks in [
        [vec![1, 2], vec![4, 5]], // remaining sites opposite
        [vec![1, 4], vec![3, 5]], // first pair opposite
        [vec![1, 3], vec![2, 5]], // second pair opposite
        [vec![1, 2], vec![3, 2]], // duplicate
        [vec![1, 2], vec![3, 8]], // stale site
        [vec![1, 2], vec![3]],    // incomplete
    ] {
        mixed.pairs = picks;
        assert!(mixed.place(&mut f.mol, &f.zmat.selection).is_err());
    }
    mixed.pairs = [vec![1, 2], vec![3, 4]];
    f.zmat.selection.frozen.insert(5);
    assert!(mixed.place(&mut f.mol, &f.zmat.selection).is_err());
    f.zmat.selection.frozen.clear();
    f.zmat.selection.hidden.insert(1);
    assert!(mixed.place(&mut f.mol, &f.zmat.selection).is_err());
    f.zmat.selection.hidden.clear();
    mixed.ligands[2] = LIGANDS.iter().find(|l| l.binding == Binding::Mer);
    assert!(mixed.place(&mut f.mol, &f.zmat.selection).is_err());
    assert_eq!(f.mol.pos, before.pos);
    assert_eq!(f.mol.atoms, before.atoms);
    assert_eq!(f.mol.topology, before.topology);
}

#[test]
fn bis_and_tris_flip_controls_assign_specific_donors_in_both_editor_layouts() {
    for dock in [false, true] {
        for code in ["gly", "pzpy"] {
            for bis in [false, true] {
                let mut f = EditorFixture::new("0\n\n");
                restore_editor_docking(&f.ctx, dock);
                f.click("Coordination");
                f.click("Octahedral");
                f.click("Bidentate");
                f.click("2,2'-Bipyridine");
                f.click(bidentate(code).name);
                if bis {
                    f.click("Bis");
                    f.click("Place template");
                    f.click("Pick 4 X sites");
                    select(&mut f, &[1, 2, 3, 4]);
                    f.click("Flip 2");
                    f.click("Place both");
                    check_rings(&f.mol, &[(code, [1, 2]), (code, [4, 3])]);
                } else {
                    f.click("Tris");
                    f.click("Λ Left-handed");
                    f.click("Mer 2");
                    assert_eq!(
                        panel_state(&f.ctx)
                            .template
                            .geometry
                            .chelate()
                            .unwrap()
                            .reversed,
                        [false, true, false]
                    );
                    f.click(if code == "gly" {
                        "1  N / O"
                    } else {
                        "1  A / B"
                    });
                    f.click("Place template");
                    check_rings(&f.mol, &[(code, [6, 1]), (code, [5, 3]), (code, [2, 4])]);
                }
            }
        }
    }
}

fn bidentate(code: &str) -> &'static chelate::Ligand {
    LIGANDS
        .iter()
        .find(|l| l.code == code && l.binding == Binding::Cis)
        .unwrap()
}

// Check which end really bonded to each site, including the two inequivalent
// nitrogens in pzpy and impy. Checking the element alone would miss a flip.
fn check_rings(mol: &Molecule, expected: &[(&str, [usize; 2])]) {
    let t = mol.topology.as_ref().unwrap();
    assert!(t.valid_for(&mol.atoms));
    let mut next = 7;
    let mut edges = t.bonds[6..].iter();
    for &(code, sites) in expected {
        let ligand = bidentate(code);
        let id = |j| if j < 2 { sites[j] } else { next + j - 2 };
        for (i, &(atom, _, charge)) in ligand.atoms.iter().enumerate() {
            assert_eq!(mol.atoms[id(i)], atom, "{code} at {sites:?}");
            assert_eq!(t.atoms[id(i)].charge, Some(charge));
        }
        for &(u, v, order) in ligand.bonds {
            assert_eq!(
                *edges.next().unwrap(),
                (id(u), id(v), order),
                "{code} at {sites:?}"
            );
            let length =
                Vec3::from_array(ligand.atoms[u].1).distance(Vec3::from_array(ligand.atoms[v].1));
            assert!((mol.pos[id(u)].distance(mol.pos[id(v)]) - length).abs() < 1e-5);
        }
        next += ligand.atoms.len() - 2;
    }
    assert!(edges.next().is_none());
    assert_eq!(mol.atoms.len(), next);
    assert_eq!(coordination::vacancies(mol).len(), 6 - 2 * expected.len());
}

#[test]
fn asymmetric_bis_obeys_the_two_ordered_pairs_and_each_flip() {
    for code in ["gly", "pic", "pzpy", "impy"] {
        let ligand = bidentate(code);
        assert!(ligand.donor_ends().is_some());
        for flags in 0..4 {
            let mut f = EditorFixture::new("0\n\n");
            let plan = Plan {
                ligand,
                copies: 2,
                pick_sites: true,
                reversed: [flags & 1 != 0, flags & 2 != 0, false],
                ..Default::default()
            };
            f.act(template(plan)).unwrap();
            let shell = f.mol.clone();
            select(&mut f, &[3, 1, 6, 2]);
            f.act(Action::PlaceChelate).unwrap();
            let a = if flags & 1 == 0 { [3, 1] } else { [1, 3] };
            let b = if flags & 2 == 0 { [6, 2] } else { [2, 6] };
            check_rings(&f.mol, &[(code, a), (code, b)]);
            for i in [4, 5] {
                assert_eq!(shell.pos[i], f.mol.pos[i]);
            }
        }
    }
    for code in ["bpy", "acac", "en", "dmpe", "ox", "phen"] {
        assert!(bidentate(code).donor_ends().is_none());
    }
}

#[test]
fn asymmetric_tris_preserves_delta_lambda_and_all_eight_donor_orders() {
    for code in ["gly", "pic", "pzpy", "impy"] {
        for mask in 0u8..8 {
            let reversed = [mask & 1 != 0, mask & 2 != 0, mask & 4 != 0];
            let build = |helicity| {
                let mut f = EditorFixture::new("0\n\n");
                let plan = Plan {
                    ligand: bidentate(code),
                    copies: 3,
                    helicity,
                    reversed,
                    ..Default::default()
                };
                f.act(template(plan)).unwrap();
                let mut pairs = match helicity {
                    Helicity::Delta => [[1, 5], [2, 6], [3, 4]],
                    Helicity::Lambda => [[1, 6], [3, 5], [2, 4]],
                };
                for (i, pair) in pairs.iter_mut().enumerate() {
                    if reversed[i] {
                        pair.swap(0, 1);
                    }
                }
                check_rings(&f.mol, &pairs.map(|p| (code, p)));
                let ends = pairs.map(|p| f.mol.pos[p[0]].normalize());
                let trans = (0..3)
                    .filter(|&i| ends[i].dot(ends[(i + 1) % 3]) < -0.9)
                    .count();
                assert_eq!(trans, usize::from(mask != 0 && mask != 7), "{code}, {mask}");
                f.mol
            };
            let delta = build(Helicity::Delta);
            let lambda = build(Helicity::Lambda);
            for (i, p) in delta.pos.iter().enumerate() {
                let j = [0, 1, 3, 2, 4, 6, 5].get(i).copied().unwrap_or(i);
                assert!(Vec3::new(p.x, p.z, p.y).distance(lambda.pos[j]) < 1e-5);
            }
        }
    }
}

fn start_mixed(f: &mut EditorFixture) {
    f.click("Coordination");
    f.click("Octahedral");
    f.click("Mixed chelates");
    assert_eq!(coordination::vacancies(&f.mol).len(), 6);
    assert_eq!(f.zmat.history.depth(), 1);
    assert!(matches!(f.zmat.chelating, Some(chelate::Picking::Mixed(_))));
}

fn mixed_state(f: &EditorFixture) -> &chelate::Mixed {
    let Some(chelate::Picking::Mixed(s)) = f.zmat.chelating.as_ref() else {
        panic!("Expected mixed chelates");
    };
    s
}

#[test]
fn mixed_editor_uses_two_pickers_derives_the_third_and_places_at_once() {
    for dock in [false, true] {
        let mut f = EditorFixture::new("0\n\n");
        restore_editor_docking(&f.ctx, dock);
        start_mixed(&mut f);
        let bare = f.mol.clone();
        for code in ["gly", "pic", "pzpy"] {
            f.click("Dummy (X, X)");
            f.click(bidentate(code).name);
        }
        let state = mixed_state(&f);
        assert_eq!(
            state.ligands.map(|s| s.unwrap().code),
            ["gly", "pic", "pzpy"]
        );
        f.click("Pick pair 1");
        f.click("X2");
        f.click("X3");
        f.click("Pick pair 2");
        f.click("X4");
        f.click("X5");
        assert_eq!(mixed_state(&f).pairs, [vec![1, 2], vec![3, 4]]);
        assert_eq!(
            mixed_state(&f).remaining(&Shell::new(&f.mol, 0).unwrap()),
            [5, 6]
        );
        for i in 0..3 {
            f.click(&format!("Mer {}", i + 1));
            let mut expected = [false; 3];
            expected[i] = true;
            assert_eq!(mixed_state(&f).reversed, expected);
        }
        f.click("Fac");
        assert_eq!(mixed_state(&f).reversed, [false; 3]);
        f.click("Flip 1");
        f.click("Flip 3");
        assert_eq!(mixed_state(&f).reversed, [true, false, true]);
        assert_eq!(f.mol.topology, bare.topology);
        f.click("Place mixed");
        assert!(f.zmat.chelating.is_none());
        assert_eq!(f.zmat.history.depth(), 2);
        check_rings(
            &f.mol,
            &[("gly", [2, 1]), ("pic", [3, 4]), ("pzpy", [6, 5])],
        );
        let complete = f.mol.clone();
        f.click("Undo");
        assert_eq!(f.mol.topology, bare.topology);
        assert_eq!(f.mol.pos, bare.pos);
        f.click("Redo");
        assert_eq!(f.mol.topology, complete.topology);
        assert_eq!(f.mol.pos, complete.pos);
    }
}

#[test]
fn mixed_dummies_preserve_trans_sites_repick_and_cancel() {
    let mut f = EditorFixture::new("Ru 1 -2 0");
    start_mixed(&mut f);
    let bare = f.mol.clone();
    for code in ["ox", "gly"] {
        f.click("Dummy (X, X)");
        f.click(bidentate(code).name);
    }
    f.click("Pick pair 2");
    select(&mut f, &[4, 5]);
    f.click("Pick pair 1");
    select(&mut f, &[1, 2]);
    assert_eq!(mixed_state(&f).pairs, [vec![1, 2], vec![4, 5]]);
    f.click("Pick pair 1");
    assert_eq!(mixed_state(&f).pairs, [vec![], vec![4, 5]]);
    select(&mut f, &[5, 2, 1]);
    assert_eq!(mixed_state(&f).pairs, [vec![2, 1], vec![4, 5]]);
    f.click("Flip 2");
    f.click("Place mixed");
    check_rings(&f.mol, &[("ox", [2, 1]), ("gly", [5, 4])]);
    assert_eq!(coordination::vacancies(&f.mol), [(0, 3), (0, 6)]);
    for i in [0, 3, 6] {
        assert_eq!(f.mol.pos[i], bare.pos[i]);
    }
    f.click("Undo");
    f.click("Add chelate…");
    f.click("Mixed chelates");
    f.click("Pick pair 1");
    select(&mut f, &[3, 4]);
    f.click("Cancel");
    assert_eq!(f.mol.pos, bare.pos);
    assert_eq!(f.mol.topology, bare.topology);
    assert!(f.zmat.chelating.is_none());
    assert!(f.zmat.selection.atoms.is_empty());
    assert_eq!(f.zmat.history.depth(), 1);
}

fn template(plan: Plan) -> Action {
    Action::Template(coordination::Template {
        geometry: coordination::Geometry::Chelate(plan),
        ..Default::default()
    })
}

fn select(f: &mut EditorFixture, indices: &[usize]) {
    for &i in indices {
        pick_chelate_site(&mut f.zmat, &f.mol, Some(i));
    }
}

fn choose_bis_oxalate(f: &mut EditorFixture) {
    f.click("Coordination");
    f.click("Octahedral");
    f.click("Bidentate");
    f.click("2,2'-Bipyridine");
    f.click("Oxalate");
    f.click("Bis");
}

fn check_bis_oxalate(f: &EditorFixture) {
    let m = &f.mol;
    assert_eq!(m.atoms.len(), 15, "expected Fe(ox)₂X₂, got {:?}", m.atoms);
    assert_eq!(m.atoms.iter().filter(|s| *s == "C").count(), 4);
    assert_eq!(m.atoms.iter().filter(|s| *s == "O").count(), 8);
    assert_eq!(coordination::vacancies(m).len(), 2);
    let t = m.topology.as_ref().unwrap();
    assert!(t.valid_for(&m.atoms));
    assert_eq!(t.bonds.len(), 16);
    for i in 1..=6 {
        assert!(t.bonds.contains(&(0, i, 0)));
        if m.atoms[i] != "X" {
            assert_eq!(m.atoms[i], "O");
            assert_eq!(t.atoms[i].charge, Some(-1));
        }
    }
    assert!(f.zmat.chelating.is_none());
    assert!(f.zmat.last_error.is_none());
}

#[test]
fn bis_oxalate_waits_for_four_explicit_sites_and_undo_removes_both_rings() {
    for docked in [false, true] {
        let mut f = EditorFixture::new("0\n\n");
        restore_editor_docking(&f.ctx, docked);
        choose_bis_oxalate(&mut f);
        f.click("Place template");
        let bare = f.mol.clone();
        assert_eq!(coordination::vacancies(&bare).len(), 6);
        assert_eq!(f.zmat.history.depth(), 1);
        select(&mut f, &[1, 2]);
        assert!(f
            .zmat
            .chelating
            .as_ref()
            .unwrap()
            .selected_sites()
            .is_empty());
        f.click("Pick 4 X sites");
        f.click("X2");
        f.click("X3");
        f.click("Place both");
        assert_eq!(f.mol.topology, bare.topology);
        f.click("X5");
        f.click("X6");
        assert_eq!(f.mol.pos, bare.pos);
        f.click("Place both");
        check_bis_oxalate(&f);
        assert_eq!(f.zmat.history.depth(), 2);
        assert_eq!(coordination::vacancies(&f.mol), [(0, 3), (0, 6)]);
        let full = f.mol.clone();
        f.click("Undo");
        assert_eq!(coordination::vacancies(&f.mol).len(), 6);
        assert!(f.zmat.chelating.is_none());
        f.click("Redo");
        assert_eq!(f.mol.topology, full.topology);
        assert_eq!(f.mol.pos, full.pos);
    }
}

#[test]
fn bis_oxalate_manual_sites_can_leave_adjacent_vacancies() {
    for docked in [false, true] {
        let mut f = EditorFixture::new("0\n\n");
        restore_editor_docking(&f.ctx, docked);
        choose_bis_oxalate(&mut f);
        f.click("Place template");
        f.click("Pick 4 X sites");
        assert_eq!(coordination::vacancies(&f.mol).len(), 6);
        for site in ["X2", "X3", "X4", "X5"] {
            f.click(site);
        }
        f.click("Place both");
        check_bis_oxalate(&f);
        assert_eq!(coordination::vacancies(&f.mol), [(0, 5), (0, 6)]);
        assert_eq!(f.zmat.history.depth(), 2);
    }
}

#[test]
fn all_ligand_and_count_choices_place_complete_complexes_from_the_editor() {
    let mut automatic = 0;
    let mut manual = 0;
    for ligand in LIGANDS {
        let n = ligand.binding.donors();
        let (menu, default) = match n {
            2 => ("Bidentate", "2,2'-Bipyridine"),
            3 => ("Tridentate", "2,2':6',2''-Terpyridine · mer"),
            _ => ("Tetradentate", "Porphyrin (porphinato)"),
        };
        let label = match ligand.binding {
            Binding::Mer => format!("{} · mer", ligand.name),
            Binding::Fac => format!("{} · fac", ligand.name),
            _ => ligand.name.to_owned(),
        };
        for copies in 1..=6 / n {
            for second in [false, true] {
                let mut f = EditorFixture::new("0\n\n");
                f.click("Coordination");
                f.click("Octahedral");
                f.click(menu);
                if label != default {
                    f.click(default);
                    f.click(&label);
                }
                if copies == 2 {
                    f.click("Bis");
                } else if copies == 3 {
                    f.click("Tris");
                    if second {
                        f.click("Λ Left-handed");
                    }
                }
                let chosen = panel_state(&f.ctx).template.geometry.chelate().unwrap();
                assert_eq!(chosen.ligand.code, ligand.code, "{label}");
                assert_eq!(chosen.ligand.binding, ligand.binding, "{label}");
                assert_eq!(chosen.copies, copies, "{label}");
                if chosen.is_bis_bidentate() {
                    manual += 1;
                    f.click("Place template");
                    f.click("Pick 4 X sites");
                    let order = if second { [2, 1, 4, 5] } else { [1, 2, 3, 4] };
                    for site in order {
                        f.click(&format!("X{}", site + 1));
                    }
                    f.click("Place both");
                } else if second && copies < 3 {
                    manual += 1;
                    f.click("Pick sites…");
                    let groups: &[&[usize]] = match ligand.binding {
                        Binding::Cis => &[&[2, 1], &[4, 5]],
                        Binding::Mer => &[&[4, 1, 2], &[3, 5, 6]],
                        Binding::Fac => &[&[1, 3, 2], &[4, 5, 6]],
                        Binding::Square => &[&[1, 4, 2, 5]],
                    };
                    for sites in &groups[..copies] {
                        for site in *sites {
                            f.click(&format!("X{}", site + 1));
                        }
                        f.click("Place chelate");
                    }
                } else {
                    automatic += 1;
                    assert_eq!(chosen.helicity == Helicity::Lambda, second);
                    f.click("Place template");
                }
                let m = &f.mol;
                let case = format!("{label} × {copies}, second option {second}");
                assert!(f.zmat.chelating.is_none(), "{case}");
                assert!(f.zmat.last_error.is_none(), "{case}");
                assert_eq!(
                    m.atoms.len(),
                    7 + copies * (ligand.atoms.len() - n),
                    "{case}"
                );
                assert_eq!(coordination::vacancies(m).len(), 6 - copies * n, "{case}");
                let t = m.topology.as_ref().unwrap();
                assert!(t.valid_for(&m.atoms), "{case}");
                assert_eq!(t.bonds.len(), 6 + copies * ligand.bonds.len(), "{case}");
                assert_eq!(m.bonds.len(), t.bonds.len(), "{case}");
                for (i, p) in m.pos.iter().enumerate() {
                    assert!(p.is_finite(), "{case}");
                    assert!(m.pos[..i].iter().all(|q| p.distance(*q) > 0.6), "{case}");
                }
                for ring in t.bonds[6..].chunks_exact(ligand.bonds.len()) {
                    for (&(a, b, order), &(u, v, expected)) in ring.iter().zip(ligand.bonds) {
                        assert_eq!(order, expected, "{case}");
                        for (i, j) in [(a, u), (b, v)] {
                            assert_eq!(m.atoms[i], ligand.atoms[j].0, "{case}");
                            assert_eq!(t.atoms[i].charge, Some(ligand.atoms[j].2), "{case}");
                        }
                    }
                }
            }
        }
    }
    assert_eq!((automatic, manual), (48, 48));
}

#[test]
fn all_manual_site_orders_fit_without_reusing_a_donor_or_moving_a_previous_ligand() {
    // Enumerate independently of Shell::groups. In the ideal template X2
    // through X7 are +x,+y,+z,-x,-y,-z, hence opposite indices differ by 3.
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    let mut checked = 0;
    for ligand in LIGANDS {
        let binding = ligand.binding;
        let n = binding.donors();
        let mut orders = vec![Vec::<usize>::new()];
        for _ in 0..n {
            let mut next = Vec::new();
            for prefix in orders {
                for site in 1..=6 {
                    if !prefix.contains(&site) {
                        let mut order = prefix.clone();
                        order.push(site);
                        next.push(order);
                    }
                }
            }
            orders = next;
        }
        let plan = Plan {
            ligand,
            pick_sites: true,
            ..Default::default()
        };
        let shell = Shell::new(&f.mol, 0).unwrap();
        orders.retain(|order| {
            let pairs = (1..=3)
                .filter(|i| order.contains(i) && order.contains(&(*i + 3)))
                .count();
            let fits = match binding {
                Binding::Cis | Binding::Fac => pairs == 0,
                Binding::Mer => pairs == 1,
                Binding::Square => pairs == 2,
            };
            assert_eq!(shell.accepts(plan, order, &f.zmat.selection), fits);
            fits
        });
        let bind = |m: &mut Molecule, sites: &[usize], copies| {
            let before = m.pos.clone();
            chelate::place(m, 0, Plan { copies, ..plan }, sites, &f.zmat.selection).unwrap();
            for (i, p) in before.into_iter().enumerate() {
                if sites.contains(&i) {
                    assert!(p.normalize().dot(m.pos[i].normalize()) > 0.94);
                } else {
                    assert_eq!(m.pos[i], p);
                }
            }
            assert!(m.topology.as_ref().unwrap().valid_for(&m.atoms));
            assert!(m.pos.iter().all(|p| p.is_finite()));
        };
        for first in &orders {
            let mut one = f.mol.clone();
            bind(&mut one, first, 1);
            checked += 1;
            if n == 4 {
                continue;
            }
            let mut bis = f.mol.clone();
            if n == 3 {
                bind(&mut bis, first, 2);
                assert_eq!(one.pos, bis.pos);
            }
            for second in orders
                .iter()
                .filter(|s| s.iter().all(|i| !first.contains(i)))
            {
                let mut both = bis.clone();
                if n == 2 {
                    bind(
                        &mut both,
                        &[first.as_slice(), second.as_slice()].concat(),
                        2,
                    );
                    for &site in first {
                        assert_eq!(one.pos[site], both.pos[site]);
                    }
                    assert_eq!(&one.pos[7..], &both.pos[7..one.pos.len()]);
                } else {
                    bind(&mut both, second, 1);
                }
                assert_eq!(coordination::vacancies(&both).len(), 6 - 2 * n);
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 5952);
}

#[test]
fn add_chelate_works_on_a_partially_filled_shell_and_keeps_the_other_ligand() {
    let mut f = EditorFixture::new("0\n\n");
    f.click("Coordination");
    f.click("Place template");
    f.click("Cl");
    f.click("Fill site");
    let partial = f.mol.clone();
    f.click("Add chelate…");
    f.click("2,2'-Bipyridine");
    f.click("Oxalate");
    f.click("Bis");
    f.click("Pick 4 X sites");
    select(&mut f, &[2, 3, 5, 6]);
    f.click("Place both");
    assert_eq!(f.mol.atoms[1], "Cl");
    assert_eq!(f.mol.pos[1], partial.pos[1]);
    assert_eq!(coordination::vacancies(&f.mol).len(), 1);
    assert_eq!(f.mol.atoms.iter().filter(|s| *s == "O").count(), 8);
    f.click("Undo");
    assert_eq!(f.mol.pos, partial.pos);
    assert_eq!(f.mol.topology, partial.topology);
}

#[test]
fn existing_shell_uses_only_free_sites_and_never_partially_places_a_bis_request() {
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    let plan = Plan {
        ligand: LIGANDS.iter().find(|l| l.code == "ox").unwrap(),
        copies: 2,
        ..Default::default()
    };
    let shell = f.mol.clone();
    f.zmat.selection.hidden.insert(1);
    f.zmat.selection.frozen.extend([2, 3]);
    assert!(f.act(Action::BeginChelate(0, plan)).is_err());
    assert_eq!(f.mol.topology, shell.topology);
    assert_eq!(f.mol.pos, shell.pos);
    assert_eq!(f.zmat.history.depth(), 1);
    f.zmat.selection.frozen.remove(&3);
    f.act(Action::BeginChelate(
        0,
        Plan {
            pick_sites: true,
            ..plan
        },
    ))
    .unwrap();
    select(&mut f, &[3, 4, 5, 6]);
    f.act(Action::PlaceChelate).unwrap();
    check_bis_oxalate(&f);
    assert_eq!(coordination::vacancies(&f.mol), [(0, 1), (0, 2)]);
    assert_eq!(&f.mol.pos[..3], &shell.pos[..3]);
    assert_eq!(f.zmat.selection.hidden, [1].into());
    assert_eq!(f.zmat.selection.frozen, [2].into());
}

#[test]
fn every_template_retains_its_bonds_and_fills_only_the_requested_sites() {
    for ligand in LIGANDS {
        let mut f = EditorFixture::new("Ru 4 -2 6");
        let plan = Plan {
            ligand,
            pick_sites: true,
            ..Default::default()
        };
        f.act(template(plan)).unwrap();
        let initial = f.mol.clone();
        let picks: &[usize] = match ligand.binding {
            Binding::Cis => &[2, 1],
            Binding::Mer => &[4, 1, 2],
            Binding::Fac => &[1, 3, 2],
            Binding::Square => &[1, 4, 2, 5],
        };
        select(&mut f, picks);
        f.act(Action::PlaceChelate).unwrap();
        let mol = &f.mol;
        let t = mol.topology.as_ref().unwrap();
        assert!(t.valid_for(&mol.atoms), "{}", ligand.name);
        assert_eq!(t.bonds.len(), 6 + ligand.bonds.len());
        assert_eq!(mol.atoms.len(), 7 + ligand.atoms.len() - picks.len());
        assert_eq!(coordination::vacancies(mol).len(), 6 - picks.len());
        assert_eq!(mol.pos[0], initial.pos[0]);
        for i in 1..=6 {
            assert_eq!(
                t.atoms[i].id,
                initial.topology.as_ref().unwrap().atoms[i].id
            );
            if picks.contains(&i) {
                let v = mol.pos[i] - mol.pos[0];
                assert!((1.8..2.5).contains(&v.length()));
                assert!(
                    v.normalize()
                        .dot((initial.pos[i] - initial.pos[0]).normalize())
                        > 0.94
                );
            } else {
                assert!(coordination::is_site(mol, i));
                assert_eq!(mol.pos[i], initial.pos[i]);
            }
        }
        // Every ligand edge should retain exactly its template length and order.
        for (&(a, b, order), &(i, j, o)) in ligand.bonds.iter().zip(&t.bonds[6..]) {
            assert_eq!(o, order);
            let d =
                Vec3::from_array(ligand.atoms[a].1).distance(Vec3::from_array(ligand.atoms[b].1));
            assert!(
                (d - mol.pos[i].distance(mol.pos[j])).abs() < 1e-5,
                "{}",
                ligand.name
            );
            for (p, q) in [(i, a), (j, b)] {
                assert_eq!(mol.atoms[p], ligand.atoms[q].0);
                assert_eq!(t.atoms[p].charge, Some(ligand.atoms[q].2));
            }
        }
        assert!(f.zmat.placed_editor.moving.is_none());
        f.act(Action::Undo).unwrap();
        assert_eq!(f.mol.topology, initial.topology);
        assert_eq!(f.mol.pos, initial.pos);
    }
}

#[test]
fn tris_complexes_are_actual_mirror_partners_with_the_named_handedness() {
    for ligand in LIGANDS.iter().filter(|l| l.binding == Binding::Cis) {
        let build = |helicity| {
            let mut f = EditorFixture::new("0\n\n");
            f.act(template(Plan {
                ligand,
                copies: 3,
                helicity,
                ..Default::default()
            }))
            .unwrap();
            assert!(coordination::vacancies(&f.mol).is_empty());
            assert_eq!(f.mol.atoms.len(), 1 + 3 * ligand.atoms.len());
            assert_eq!(f.mol.bonds.len(), 6 + 3 * ligand.bonds.len());
            // Identify the two donor sites from each ligand's actual edges.
            let pairs: Vec<_> = f.mol.bonds[6..]
                .chunks_exact(ligand.bonds.len())
                .map(|edges| {
                    let mut ids = std::collections::BTreeSet::new();
                    for &(a, b, _) in edges {
                        ids.extend([a, b].into_iter().filter(|&i| i <= 6));
                    }
                    assert_eq!(ids.len(), 2);
                    let mut sites = ids.into_iter();
                    (
                        f.mol.pos[sites.next().unwrap()],
                        f.mol.pos[sites.next().unwrap()],
                    )
                })
                .collect();
            // The component of a tangent along the first chelate line
            // and its winding about that line agree for a right-hand screw.
            for i in 0..3 {
                let (a, b) = pairs[i];
                let (c, d) = pairs[(i + 1) % 3];
                let axis = b - a;
                let tangent = d - c;
                let hand = axis.dot(tangent) * axis.dot((c - a).cross(tangent));
                assert_eq!(hand > 0., helicity == Helicity::Delta, "{}", ligand.name);
                assert!(hand.abs() > 1.);
            }
            f.mol
        };
        let delta = build(Helicity::Delta);
        let lambda = build(Helicity::Lambda);
        for (i, p) in delta.pos.iter().enumerate() {
            let j = [0, 1, 3, 2, 4, 6, 5].get(i).copied().unwrap_or(i);
            assert_eq!(delta.atoms[i], lambda.atoms[j]);
            assert!(Vec3::new(p.x, p.z, p.y).distance(lambda.pos[j]) < 1e-5);
        }
    }
}

#[test]
fn tris_uses_no_manual_picks_and_undo_stops_on_the_plain_octahedron() {
    for dock in [false, true] {
        let mut f = EditorFixture::new("0\n\n");
        restore_editor_docking(&f.ctx, dock);
        f.click("Coordination");
        f.click("Octahedral");
        f.click("Bidentate");
        f.click("Tris");
        f.click("Λ Left-handed");
        f.click("Place template");
        for _ in 0..4 {
            f.frame(vec![], [1280., 720.]);
        }
        assert_eq!(f.mol.atoms.len(), 61);
        assert_eq!(f.zmat.history.depth(), 2);
        let full = f.mol.clone();
        f.click("Undo");
        assert_eq!(coordination::vacancies(&f.mol).len(), 6);
        assert!(f.zmat.chelating.is_none());
        f.click("Redo");
        assert_eq!(f.mol.pos, full.pos);
        assert_eq!(f.mol.topology, full.topology);
    }
}

#[test]
fn bis_preserves_the_first_pair_and_validates_every_site_before_mutation() {
    let mut f = EditorFixture::new("0\n\n");
    let ligand = LIGANDS.iter().find(|l| l.code == "acac").unwrap();
    let plan = Plan {
        ligand,
        copies: 2,
        pick_sites: true,
        ..Default::default()
    };
    f.act(template(plan)).unwrap();
    select(&mut f, &[1, 4]); // opposite: reject the second pick
    assert_eq!(f.zmat.chelating.as_ref().unwrap().selected_sites(), [1]);
    assert!(f.act(Action::PlaceChelate).is_err());
    let first = f.mol.clone();
    select(&mut f, &[2, 4, 5]);
    f.zmat.selection.frozen.insert(2);
    assert!(f.act(Action::PlaceChelate).is_err());
    f.zmat.selection.frozen.clear();
    assert_eq!(first.topology, f.mol.topology);
    select(&mut f, &[4]);
    assert_eq!(f.zmat.chelating.as_ref().unwrap().selected_sites(), [1, 2]);
    select(&mut f, &[4, 5]);
    f.act(Action::PlaceChelate).unwrap();
    assert_eq!(coordination::vacancies(&f.mol), [(0, 3), (0, 6)]);
    for i in [0, 3, 6] {
        assert_eq!(f.mol.pos[i], first.pos[i]);
    }
    assert!(f.zmat.chelating.is_none());
    assert!(!Shell::new(&f.mol, 0)
        .unwrap()
        .accepts(Plan::default(), &[], &f.zmat.selection));
}

#[test]
fn existing_centres_count_the_old_bond_and_do_not_rebuild_it() {
    let mut f = EditorFixture::new("Cl 4 5 6\nPt 4 7.3 6");
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(1));
    let before = f.mol.clone();
    assert!(f
        .act(template(Plan {
            copies: 3,
            ..Default::default()
        }))
        .is_err());
    assert_eq!(f.mol.pos, before.pos);
    assert_eq!(f.mol.topology, before.topology);
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(1));
    f.act(template(Plan {
        pick_sites: true,
        ..Default::default()
    }))
    .unwrap();
    select(&mut f, &[2, 3]);
    f.act(Action::PlaceChelate).unwrap();
    assert_eq!(&f.mol.pos[..2], before.pos.as_slice());
    assert_eq!(coordination::vacancies(&f.mol).len(), 3);
    assert!(f
        .mol
        .bonds
        .iter()
        .any(|&(i, j, _)| (i, j) == (0, 1) || (i, j) == (1, 0)));
}

#[test]
fn coordination_replace_metal_keeps_the_entire_shell_and_undo() {
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    let shell = f.mol.clone();
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
    choose_atom(&mut f.zmat, "Ru");
    f.act(Action::Replace).unwrap();
    assert_eq!(coordination::vacancies(&f.mol).len(), 6);
    assert_eq!(f.mol.atoms[0], "Ru");
    assert_eq!(f.mol.pos, shell.pos);
    assert_eq!(f.mol.bonds, shell.bonds);
    assert!(f.mol.topology.as_ref().unwrap().valid_for(&f.mol.atoms));
    f.act(Action::Undo).unwrap();
    assert_eq!(f.mol.topology, shell.topology);
    assert_eq!(f.mol.pos, shell.pos);
    assert_eq!(f.mol.atoms, shell.atoms);
}

#[test]
fn coordination_delete_centre_clears_only_its_empty_sites() {
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    f.zmat.frag_name = "Ligand: CO".into();
    f.act(Action::Fill {
        site: 2,
        all: false,
    })
    .unwrap();
    let old = f.mol.clone();
    f.act(Action::Delete(0)).unwrap();
    assert_eq!(f.mol.atoms, ["C", "O"]);
    assert_eq!(f.mol.pos, [old.pos[2], old.pos[7]]);
    assert_eq!(f.mol.topology.as_ref().unwrap().bonds, [(0, 1, 3)]);
    f.act(Action::Undo).unwrap();
    assert_eq!(f.mol.topology, old.topology);
    assert_eq!(f.mol.pos, old.pos);
}
