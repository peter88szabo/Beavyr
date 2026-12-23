use super::*;
use crate::molecule_builder::crown::{Guest, Plan, GUESTS, MAX_COPIES, MAX_UNITS, MIN_UNITS};
use coordination::{Geometry, Template};

fn template(plan: Plan) -> Action {
    Action::Template(Template {
        geometry: Geometry::Crown(plan),
        ..Default::default()
    })
}

#[test]
fn every_size_is_a_closed_ether_with_tetrahedral_methylene_pairs() {
    for units in MIN_UNITS..=MAX_UNITS {
        let mut fixture = EditorFixture::new("0\n\n");
        let plan = Plan {
            units,
            ..Default::default()
        };
        let (_, message) = fixture.act(template(plan)).unwrap().unwrap();
        assert_eq!(message, format!("Placed {}-crown-{units}", 3 * units));
        let m = &fixture.mol;
        assert_eq!(m.atoms.len(), 7 * units);
        assert!(coordination::vacancies(m).is_empty());
        assert_eq!(m.atoms.iter().filter(|s| *s == "H").count(), 4 * units);
        let t = m.topology.as_ref().unwrap();
        assert!(t.valid_for(&m.atoms));
        assert_eq!(t.bonds.len(), m.atoms.len());
        let mut degree = vec![0; m.atoms.len()];
        for &(i, j, order) in &t.bonds {
            assert_eq!(order, 1);
            let d = m.pos[i].distance(m.pos[j]);
            let range = match (m.atoms[i].as_str(), m.atoms[j].as_str()) {
                ("C", "O") | ("O", "C") => 1.38..=1.48,
                ("C", "C") => 1.48..=1.58,
                ("C", "H") => 1.08..=1.1,
                _ => panic!("unexpected bond {i}-{j}"),
            };
            assert!(range.contains(&d), "{units} units, bond {i}-{j} = {d} Å");
            degree[i] += 1;
            degree[j] += 1;
        }
        let mut centroid = Vec3::ZERO;
        for i in 0..3 * units {
            let next = (i + 1) % (3 * units);
            assert!(t.bonds.contains(&(i, next, 1)));
            if i % 3 == 0 {
                assert_eq!(m.atoms[i], "O");
                assert_eq!(degree[i], 2);
                centroid += m.pos[i];
            } else {
                assert_eq!(m.atoms[i], "C");
                assert_eq!(degree[i], 4);
                let h: Vec<_> = t
                    .bonds
                    .iter()
                    .filter(|&&(a, b, _)| a == i && m.atoms[b] == "H")
                    .map(|&(_, b, _)| (m.pos[b] - m.pos[i]).normalize())
                    .collect();
                assert_eq!(h.len(), 2);
                assert!((h[0].dot(h[1]) + 1. / 3.).abs() < 1e-5);
            }
        }
        assert!(centroid.length() < 0.0001);
        for (i, p) in m.pos.iter().enumerate() {
            assert!(p.is_finite() && p.length() > 1.5, "{units} units, atom {i}");
            for (j, q) in m.pos[..i].iter().enumerate() {
                if !t
                    .bonds
                    .iter()
                    .any(|&(a, b, _)| (a, b) == (i, j) || (a, b) == (j, i))
                {
                    assert!(
                        p.distance(*q) > 1.65,
                        "{units} units, close contact {i}-{j}"
                    );
                }
            }
        }
    }
}

#[test]
fn repeated_hosts_do_not_overlap_or_join_and_undo_in_one_step() {
    for guest in std::iter::once(Guest::None).chain(GUESTS.map(Guest::Element)) {
        let mut fixture = EditorFixture::new("O 0 0 0\nH 0.95 0 0");
        let before = fixture.mol.clone();
        let stride = 7 * MAX_UNITS + usize::from(guest != Guest::None);
        fixture
            .act(template(Plan {
                units: MAX_UNITS,
                copies: MAX_COPIES,
                guest,
            }))
            .unwrap();
        let m = &fixture.mol;
        assert_eq!(m.atoms.len(), 2 + MAX_COPIES * stride);
        assert_eq!(m.pos[..2], before.pos);
        let topology = m.topology.as_ref().unwrap();
        assert!(topology.valid_for(&m.atoms));
        assert_eq!(topology.bonds.len(), 1 + MAX_COPIES * 7 * MAX_UNITS);
        for &(i, j, _) in &topology.bonds {
            if i >= 2 {
                assert_eq!((i - 2) / stride, (j - 2) / stride);
            }
        }
        for k in 0..MAX_COPIES {
            let start = 2 + stride * k;
            if let Guest::Element(symbol) = guest {
                assert_eq!(m.atoms[start], symbol);
                assert!(!topology
                    .bonds
                    .iter()
                    .any(|&(i, j, _)| i == start || j == start));
            }
            for p in &m.pos[start..start + stride] {
                assert!(m.pos[..start].iter().all(|q| p.distance(*q) >= 2.99));
            }
        }
        let built = m.clone();
        assert_eq!(fixture.zmat.history.depth(), 1);
        fixture.act(Action::Undo).unwrap();
        assert_eq!(fixture.mol.pos, before.pos);
        assert_eq!(fixture.mol.topology, before.topology);
        fixture.act(Action::Redo).unwrap();
        assert_eq!(fixture.mol.pos, built.pos);
        assert_eq!(fixture.mol.topology, built.topology);
    }
}

#[test]
fn an_existing_guest_is_reused_and_invalid_requests_leave_no_half_ring() {
    let selected = Plan {
        guest: Guest::Selected,
        ..Default::default()
    };
    let mut fixture = EditorFixture::new("K 4 -2 1");
    let origin = fixture.mol.pos[0];
    fixture.act(template(selected)).unwrap();
    assert_eq!(fixture.mol.atoms.len(), 43);
    assert_eq!(fixture.mol.pos[0], origin);
    let centroid: Vec3 = fixture.mol.pos[1..19]
        .iter()
        .step_by(3)
        .copied()
        .sum::<Vec3>()
        / 6.;
    assert!(centroid.distance(origin) < 1e-5);
    for plan in [
        selected,
        Plan {
            copies: 0,
            ..Default::default()
        },
        Plan {
            units: 2,
            ..Default::default()
        },
        Plan {
            units: MAX_UNITS + 1,
            ..Default::default()
        },
        Plan {
            copies: 2,
            ..selected
        },
    ] {
        let mut fixture = EditorFixture::new("C 0 0 0\nH 1.09 0 0");
        set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
        let before = fixture.mol.clone();
        assert!(fixture.act(template(plan)).is_err());
        assert_eq!(fixture.mol.pos, before.pos);
        assert_eq!(fixture.mol.topology, before.topology);
        assert_eq!(fixture.zmat.history.depth(), 0);
    }
}

#[test]
fn crown_picker_and_presets_work_in_both_editor_layouts() {
    for dock in [false, true] {
        let mut f = EditorFixture::new("0\n\n");
        restore_editor_docking(&f.ctx, dock);
        f.click("Coordination");
        f.click("Octahedral");
        f.click("Crown ether");
        f.click("15-crown-5");
        f.click("Free ring");
        f.click("Na");
        f.click("Place template");
        assert_eq!(f.mol.atoms.len(), 36);
        assert_eq!(f.mol.atoms[0], "Na");
        assert_eq!(f.mol.atoms.iter().filter(|s| *s == "O").count(), 5);
        f.click("Undo");
        assert!(f.mol.atoms.is_empty());
    }
}
