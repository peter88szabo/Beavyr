use bevy::prelude::*;
use std::collections::HashMap;

use crate::settings::ColorScheme;

pub use crate::molecule::ELEMENT_SYMBOLS;

// Default sRGB values, indexed by atomic number minus one. H–Mt follow
// Jmol's element colours (https://jmol.sourceforge.net/jscolors/ and
// https://3dmol.csb.pitt.edu/doc/source/colors-ts/index.html).
// Ds–Og extend the transition-metal ramp and heavy p-block in Beavyr.
#[rustfmt::skip]
const JMOL_RGB: [u32; ELEMENT_SYMBOLS.len()] = [
    0xFFFFFF, 0xD9FFFF, 0xCC80FF, 0xC2FF00, 0xFFB5B5, 0x909090, // H He Li Be B C
    0x3050F8, 0xFF0D0D, 0x90E050, 0xB3E3F5, 0xAB5CF2, 0x8AFF00, // N O F Ne Na Mg
    0xBFA6A6, 0xF0C8A0, 0xFF8000, 0xFFFF30, 0x1FF01F, 0x80D1E3, // Al Si P S Cl Ar
    0x8F40D4, 0x3DFF00, 0xE6E6E6, 0xBFC2C7, 0xA6A6AB, 0x8A99C7, // K Ca Sc Ti V Cr
    0x9C7AC7, 0xE06633, 0xF090A0, 0x50D050, 0xC88033, 0x7D80B0, // Mn Fe Co Ni Cu Zn
    0xC28F8F, 0x668F8F, 0xBD80E3, 0xFFA100, 0xA62929, 0x5CB8D1, // Ga Ge As Se Br Kr
    0x702EB0, 0x00FF00, 0x94FFFF, 0x94E0E0, 0x73C2C9, 0x54B5B5, // Rb Sr Y Zr Nb Mo
    0x3B9E9E, 0x248F8F, 0x0A7D8C, 0x006985, 0xC0C0C0, 0xFFD98F, // Tc Ru Rh Pd Ag Cd
    0xA67573, 0x668080, 0x9E63B5, 0xD47A00, 0x940094, 0x429EB0, // In Sn Sb Te I Xe
    0x57178F, 0x00C900, 0x70D4FF, 0xFFFFC7, 0xD9FFC7, 0xC7FFC7, // Cs Ba La Ce Pr Nd
    0xA3FFC7, 0x8FFFC7, 0x61FFC7, 0x45FFC7, 0x30FFC7, 0x1FFFC7, // Pm Sm Eu Gd Tb Dy
    0x00FF9C, 0x00E675, 0x00D452, 0x00BF38, 0x00AB24, 0x4DC2FF, // Ho Er Tm Yb Lu Hf
    0x4DA6FF, 0x2194D6, 0x267DAB, 0x266696, 0x175487, 0xD0D0E0, // Ta W Re Os Ir Pt
    0xFFD123, 0xB8B8D0, 0xA6544D, 0x575961, 0x9E4FB5, 0xAB5C00, // Au Hg Tl Pb Bi Po
    0x754F45, 0x428296, 0x420066, 0x007D00, 0x70ABFA, 0x00BAFF, // At Rn Fr Ra Ac Th
    0x00A1FF, 0x008FFF, 0x0080FF, 0x006BFF, 0x545CF2, 0x785CE3, // Pa U Np Pu Am Cm
    0x8A4FE3, 0xA136D4, 0xB31FD4, 0xB31FBA, 0xB30DA6, 0xBD0D87, // Bk Cf Es Fm Md No
    0xC70066, 0xCC0059, 0xD1004F, 0xD90045, 0xE00038, 0xE6002E, // Lr Rf Db Sg Bh Hs
    0xEB0026, 0xEF001F, 0xF50018, 0xFA0010, 0x995C53, 0x687483, // Mt Ds Rg Cn Nh Fl
    0xC06093, 0xA14E24, 0x643E59, 0x386979, // Mc Lv Ts Og
];

const HALO_F: Color = Color::srgb(0.22, 1.0, 0.08); // neon green
const HALO_CL: Color = Color::srgb(0.70, 1.0, 0.05); // yellowish green
const HALO_BR: Color = Color::srgb(235.0 / 255.0, 161.0 / 255.0, 0.0); // #EBA100
const HALO_I: Color = Color::srgb(0.80, 0.20, 0.80); // purple-pink
const IRON_COLOR: Color = Color::srgb(209.0 / 255.0, 114.0 / 255.0, 4.0 / 255.0); // #D17204

/// A dummy atom's colour, the same in every scheme.
///
/// A clear sky blue: a dummy is a placeholder, not an element, so it should
/// never be mistaken for one, and nitrogen's darker blue is the nearest thing
/// on screen it could be confused with.
pub const DUMMY_COLOR: Color = Color::srgb(0.25, 0.65, 1.0);

const UNKNOWN: Color = Color::srgb(0.7, 0.7, 0.7);

/// Use the same values for the settings map, the builder and any atoms
/// missing from a saved custom palette.
pub fn color_scheme_map(scheme: ColorScheme) -> HashMap<String, Color> {
    let mut colors: HashMap<_, _> = ELEMENT_SYMBOLS
        .iter()
        .enumerate()
        .map(|(i, &symbol)| (symbol.to_owned(), element_color(i, scheme)))
        .collect();
    colors.insert(crate::molecule::DUMMY_SYMBOL.into(), DUMMY_COLOR);
    colors.insert("Xx".into(), DUMMY_COLOR);
    colors
}

pub fn color_for(atom: &str, scheme: ColorScheme) -> Color {
    if crate::molecule::is_dummy(atom) {
        return DUMMY_COLOR;
    }
    ELEMENT_SYMBOLS
        .iter()
        .position(|symbol| symbol.eq_ignore_ascii_case(atom.trim()))
        .map_or(UNKNOWN, |i| element_color(i, scheme))
}

fn element_color(index: usize, scheme: ColorScheme) -> Color {
    use ColorScheme::*;

    // Retain the existing Beavyr variants for the elements they define.
    // Jmol supplies the shared periodic-table colours for the remainder.
    match (scheme, ELEMENT_SYMBOLS[index]) {
        (Jmol, _) => {}
        (_, "Fe") => return IRON_COLOR,
        (_, "F") => return HALO_F,
        (_, "Cl") => return HALO_CL,
        (_, "Br") => return HALO_BR,
        (_, "I") => return HALO_I,
        (CPK | Custom, "N") => return Color::srgb(0.2, 0.2, 1.0),
        (CPK | Custom, "O") => return Color::srgb(1.0, 0.0, 0.0),
        (CPK | Custom, "S") => return Color::srgb(1.0, 1.0, 0.0),
        (VMD, "H") => return Color::srgb(0.85, 0.85, 0.85),
        (VMD, "C") => return Color::srgb(0.30, 0.30, 0.30),
        (VMD, "N") => return Color::srgb(0.10, 0.30, 0.90),
        (VMD, "O") => return Color::srgb(0.90, 0.10, 0.10),
        (VMD, "S") => return Color::srgb(1.0, 0.90, 0.10),
        (Molden, "H") => return Color::srgb(0.90, 0.90, 0.90),
        (Molden0, "H") => return Color::srgb(0.95, 0.95, 0.95),
        (Molden | Molden0, "N") => return Color::srgb(0.15, 0.25, 0.95),
        (Molden, "O") => return Color::srgb(1.0, 0.05, 0.05),
        (Molden0, "O") => return Color::srgb(0.90, 0.05, 0.05),
        (Molden | Molden0, "S") => return Color::srgb(0.95, 0.90, 0.10),
        (_, "C") => return Color::srgb(0.2, 0.2, 0.2),
        _ => {}
    }
    let [_, r, g, b] = JMOL_RGB[index].to_be_bytes();
    Color::srgb_u8(r, g, b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ColorScheme::*;

    #[test]
    fn every_element_has_a_consistent_swatch_and_builder_entry() {
        assert_eq!(ELEMENT_SYMBOLS.len(), 118);
        for scheme in [CPK, Jmol, VMD, Molden, Molden0, Custom] {
            let map = color_scheme_map(scheme);
            assert_eq!(map.len(), 120);
            for (i, &symbol) in ELEMENT_SYMBOLS.iter().enumerate() {
                let z = i as u32 + 1;
                assert_eq!(crate::molecule::element_symbol(z), Some(symbol));
                assert_eq!(crate::molecule::atomic_number(symbol), Some(z));
                assert!(crate::molecule::atomic_mass_amu(symbol).unwrap() > 0.0);
                assert_ne!(map[symbol], UNKNOWN, "{symbol} in {scheme:?}");
                assert_eq!(map[symbol], color_for(symbol, scheme));
            }
            assert_eq!(map["X"], DUMMY_COLOR);
            assert_eq!(map["Xx"], DUMMY_COLOR);
            assert_eq!(color_for("?", scheme), UNKNOWN);
            assert_eq!(color_for("NI", scheme), map["Ni"]);
            assert_ne!(map["Co"], map["Ni"]);
            assert_ne!(map["Cu"], map["Au"]);
            assert_ne!(map["Pd"], map["Pt"]);
        }
    }

    #[test]
    fn jmol_matches_reference_srgb_values() {
        for (symbol, rgb) in [
            ("H", [255, 255, 255]), ("P", [255, 128, 0]), ("Fe", [224, 102, 51]),
            ("Ni", [80, 208, 80]), ("Cu", [200, 128, 51]), ("Pt", [208, 208, 224]),
            ("Au", [255, 209, 35]), ("U", [0, 143, 255]),
        ] {
            assert_eq!(color_for(symbol, Jmol), Color::srgb_u8(rgb[0], rgb[1], rgb[2]));
        }
    }
}
