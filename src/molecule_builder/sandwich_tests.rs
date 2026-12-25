use super::*;
use crate::molecule::{dummy_count, without_dummies};
use crate::molecule_builder::sandwich::{Face, Group, Plan, GROUPS};
use coordination::{Geometry, Template};
use Group::*;

fn template(upper: Group, bottom: Group) -> Template {
    Template {
        geometry: Geometry::Sandwich(Plan {
            upper: Face::new(upper),
            bottom: Face::new(bottom),
            twist: 23.,
        }),
        ..Default::default()
    }
}

// Expected carbon, hydrogen and open-site counts, and metal contacts.
fn formula(g: Group) -> (usize, usize, usize, usize) {
    match g {
        Cp => (5, 5, 0, 5),
        CpStar => (10, 15, 0, 5),
        Indenyl => (9, 7, 0, 5),
        Fluorenyl => (13, 9, 0, 5),
        Benzene => (6, 6, 0, 6),
        Mesitylene => (9, 12, 0, 6),
        Cymene => (10, 14, 0, 6),
        Hexamethylbenzene => (12, 18, 0, 6),
        Cycloheptatrienyl => (7, 7, 0, 7),
        Cyclooctatetraenyl => (8, 8, 0, 8),
        Acene(n) => (4 * n as usize + 2, 2 * n as usize + 4, 0, 6),
        Legs(n) => (0, 0, n as usize, n as usize),
    }
}

#[test]
fn all_upper_and_bottom_pairs_keep_their_formula_contacts_and_vacancies() {
    for angle in [0., 23.] {
        for &(upper, _) in GROUPS {
            for &(bottom, _) in GROUPS {
                let mut m = Molecule::empty();
                let mut request = template(upper, bottom);
                let Geometry::Sandwich(plan) = &mut request.geometry else {
                    unreachable!()
                };
                plan.twist = angle;
                let first = coordination::place(&mut m, None, &request)
                    .unwrap()
                    .first_site;
                m.recompute_bonds(1.2, 3.);
                let t = m.topology.as_ref().unwrap();
                assert!(t.valid_for(&m.atoms));
                let (c, h, x, a) = formula(upper);
                let (d, j, y, b) = formula(bottom);
                let case = format!("{upper:?}/{bottom:?} at {angle}°");
                assert_eq!(m.atoms.len(), 1 + c + h + x + d + j + y, "{case}");
                assert_eq!(
                    m.atoms.iter().filter(|s| *s == "C").count(),
                    c + d,
                    "{case}"
                );
                assert_eq!(
                    m.atoms.iter().filter(|s| *s == "H").count(),
                    h + j,
                    "{case}"
                );
                assert_eq!(dummy_count(&m.atoms), x + y, "{case}");
                let sites = coordination::vacancies(&m);
                assert_eq!(sites.len(), x + y, "{case}");
                assert_eq!(first, sites.first().map(|&(_, i)| i), "{case}");
                assert_eq!(without_dummies(&m.atoms, &m.pos).unwrap().0.len(), 1 + c + h + d + j);
                let mut degree = vec![0; m.atoms.len()];
                let mut edges = std::collections::BTreeSet::new();
                let mut metal_contacts = 0;
                for &(i, k, order) in &t.bonds {
                    assert!(edges.insert((i.min(k), i.max(k))), "{case}");
                    let length = m.pos[i].distance(m.pos[k]);
                    if i == 0 {
                        metal_contacts += 1;
                        assert_eq!(order, 0);
                        assert!(matches!(m.atoms[k].as_str(), "X" | "C"));
                    } else {
                        degree[i] += 1;
                        degree[k] += 1;
                        let range = match order {
                            4 => 1.39..=1.44,
                            1 if m.atoms[k] == "H" => 1.07..=1.10,
                            1 => 1.50..=1.52,
                            _ => panic!("{case}: unexpected bond order {order}"),
                        };
                        assert!(range.contains(&length), "{case}: {i}–{k} = {length}");
                    }
                }
                assert_eq!(metal_contacts, a + b, "{case}");
                for (i, p) in m.pos.iter().enumerate().skip(1) {
                    assert!(p.is_finite(), "{case}");
                    assert_eq!(p.y > 0., i <= c + h + x, "{case}: {i}");
                    match m.atoms[i].as_str() {
                        "C" => assert!((3..=4).contains(&degree[i])),
                        "H" => assert_eq!(degree[i], 1),
                        "X" => assert!(coordination::is_site(&m, i)),
                        _ => panic!("{case}"),
                    }
                    for (j, q) in m.pos[..i].iter().enumerate() {
                        if !edges.contains(&(j, i)) {
                            assert!(
                                p.distance(*q) > 1.4,
                                "{case}: {i} and {j} too close at {}",
                                p.distance(*q)
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn all_leg_counts_are_symmetric_fillable_and_reversible_on_either_side() {
    for n in 1..=4 {
        for upper in [false, true] {
            let mut f = EditorFixture::new("Ru 3 -2 1");
            let choice = if upper {
                template(Legs(n), Cp)
            } else {
                template(Cp, Legs(n))
            };
            let origin = f.mol.pos[0];
            f.act(Action::Template(choice)).unwrap();
            let before = f.mol.clone();
            let sites = coordination::vacancies(&before);
            let vectors: Vec<_> = sites.iter().map(|&(_, i)| before.pos[i] - origin).collect();
            assert_eq!(vectors.len(), n as usize);
            let mean = vectors.iter().copied().sum::<Vec3>() / n as f32;
            assert!(mean.x.abs() < 1e-5 && mean.z.abs() < 1e-5);
            assert_eq!(mean.y > 0., upper);
            for (i, &v) in vectors.iter().enumerate() {
                assert!((v.length() - 2.).abs() < 1e-5);
                assert!((v.y - mean.y).abs() < 1e-5);
                let next = vectors[(i + 1) % vectors.len()];
                assert!(
                    ((v - mean).dot(next - mean)
                        - (v - mean).length_squared() * (std::f32::consts::TAU / n as f32).cos())
                    .abs()
                        < 1e-5
                );
            }
            f.zmat.frag_name = "Ligand: CO".into();
            f.act(Action::Fill {
                site: sites[0].1,
                all: true,
            })
            .unwrap();
            assert!(coordination::vacancies(&f.mol).is_empty());
            assert_eq!(&f.mol.pos[..before.pos.len()], &before.pos);
            for &(centre, site) in &sites {
                assert_eq!(centre, 0);
                assert_eq!(f.mol.atoms[site], "C");
                assert!(f
                    .mol
                    .topology
                    .as_ref()
                    .unwrap()
                    .bonds
                    .iter()
                    .any(|&(i, j, b)| { i == site && f.mol.atoms[j] == "O" && b == 3 }));
            }
            f.act(Action::Undo).unwrap();
            assert_eq!(f.mol.topology, before.topology);
            assert_eq!(f.mol.pos, before.pos);
            f.act(Action::Undo).unwrap();
            assert_eq!(f.mol.atoms, ["Ru"]);
            assert_eq!(f.mol.pos, [origin]);
        }
    }
}

#[test]
fn both_menus_can_make_and_swap_a_half_sandwich_in_the_editor() {
    for dock in [false, true] {
        let mut f = EditorFixture::new("0\n\n");
        restore_editor_docking(&f.ctx, dock);
        f.click("Coordination");
        f.click("Octahedral");
        f.click("Sandwich");
        f.click(Cp.label());
        f.click("Pentacene");
        f.click(Cp.label());
        f.click("Dummy (X3)");
        f.click("Swap");
        f.click("Place template");
        let sites = coordination::vacancies(&f.mol);
        assert_eq!(sites, [(0, 1), (0, 2), (0, 3)]);
        assert_eq!(f.zmat.selected_index, Some(1));
        assert!(f.mol.pos[1..4].iter().all(|p| p.y > 0.));
        assert!(f.mol.pos[4..].iter().all(|p| p.y < 0.));
        assert_eq!(f.mol.atoms.len(), 1 + 3 + 22 + 14);
        f.click("Cl");
        f.click("Fill site");
        assert_eq!(f.mol.atoms[1], "Cl");
        assert_eq!(f.zmat.placed_editor.moving.as_deref(), Some(&[1][..]));
        f.click("Undo");
        assert_eq!(coordination::vacancies(&f.mol), sites);
    }
}

#[test]
fn each_acene_ring_can_be_centred_and_the_other_face_twists_independently() {
    let origin = Vec3::new(4., -2., 3.);
    for count in 2..=6 {
        for ring in 1..=count {
            let mut cfg = Plan {
                upper: Face::new(Acene(count)),
                ..Default::default()
            };
            cfg.upper.ring = ring;
            cfg.upper.distance = 1.83;
            cfg.bottom.distance = 1.58;
            let build = |plan| {
                let mut m = Molecule::from_xyz("Ru 4 -2 3");
                let t = Template {
                    geometry: Geometry::Sandwich(plan),
                    ..Default::default()
                };
                assert_eq!(
                    coordination::place(&mut m, None, &t).unwrap().first_site,
                    None
                );
                m
            };
            let m = build(cfg);
            let end = 1 + formula(Acene(count)).0 + formula(Acene(count)).1;
            let centroid =
                |points: &[Vec3]| points.iter().copied().sum::<Vec3>() / points.len() as f32;
            assert!(centroid(&m.pos[1..7]).distance(origin + Vec3::Y * 1.83) < 1e-5);
            assert!(centroid(&m.pos[end..end + 5]).distance(origin - Vec3::Y * 1.58) < 1e-5);
            // A fused ring shifts the outer edge by twice the apothem.
            let left = m.pos[1..end]
                .iter()
                .map(|p| p.x)
                .fold(f32::INFINITY, f32::min);
            let edge = (1.4 * 3.0_f32.sqrt() / 2. + 1.08 * 3.0_f32.sqrt() / 2.)
                + (ring - 1) as f32 * 1.4 * 3.0_f32.sqrt();
            assert!((origin.x - left - edge).abs() < 1e-4);
            cfg.twist = 37.;
            let turned = build(cfg);
            assert_eq!(m.pos[..end], turned.pos[..end]);
            assert_eq!(m.topology, turned.topology);
            let rotation = bevy::prelude::Quat::from_rotation_y(cfg.twist.to_radians());
            for i in end..m.atoms.len() {
                assert!(turned.pos[i].distance(origin + rotation * (m.pos[i] - origin)) < 1e-5);
            }
        }
    }
}

#[test]
fn invalid_input_and_occupied_centres_cannot_leave_half_a_complex() {
    let mut f = EditorFixture::new("Fe 0 0 0\nCl 0 2 0");
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
    let before = f.mol.clone();
    assert!(f.act(Action::Template(template(Cp, Legs(3)))).is_err());
    assert_eq!(f.mol.atoms, before.atoms);
    assert_eq!(f.mol.topology, before.topology);
    assert_eq!(f.zmat.history.depth(), 0);
    let mut f = EditorFixture::new("0\n\n");
    for group in [Legs(0), Legs(5), Acene(0)] {
        assert!(f.act(Action::Template(template(Cp, group))).is_err());
        assert!(f.mol.atoms.is_empty());
        assert_eq!(f.zmat.history.depth(), 0);
    }
}
