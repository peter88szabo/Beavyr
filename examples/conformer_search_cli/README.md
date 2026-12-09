# Conformer search from the command line

Beavyr's conformer search, the one in the Conformer Search panel, runs without the window:

    beavyr confsearch --input start.xyz --level GFN2-xTB --xtb /path/to/xtb --mult 2 --max 50

It writes every conformer it keeps into one multi-frame XYZ file (a trajectory), lowest energy
first. Any viewer that reads XYZ trajectories, Beavyr included, can step through the result.

## Running the examples

    ./01_butane_dreiding.sh               # n-butane, DREIDING force field, seconds
    ./02_pentene_frozen_double_bond.sh    # (E)-pent-2-ene, keeping the C=C as E
    XTB=/path/to/xtb ./03_ZZallyl_radical_gfn2.sh   # isoprene OH-allyl radical, GFN2-xTB, minutes

The scripts build and run this checkout with `cargo run`, unless `BEAVYR` names an executable:

    BEAVYR=/path/to/Beavyr ./01_butane_dreiding.sh

The default build links Bevy dynamically. `cargo run` sets up the library path for that; if you
call `target/debug/Beavyr` or `target/release/Beavyr` directly, add
`target/<profile>/deps` and `$(rustc --print sysroot)/lib/rustlib/<target>/lib` to
`LD_LIBRARY_PATH`.

| script | input | level | shows |
|---|---|---|---|
| `01_butane_dreiding.sh` | `butane.xyz` | DREIDING | the basic call; no external program |
| `02_pentene_frozen_double_bond.sh` | `pent-2-ene_E.xyz` | DREIDING | `--freeze-bond` keeping an E double bond E |
| `03_ZZallyl_radical_gfn2.sh` | `../ZZAllyl.xyz` | GFN2-xTB | a radical (`--mult 2`) with Grimme's xtb, two frozen allyl bonds, `--max` |

## Options

    --input FILE          starting structure, XYZ in Å (the first frame is used)      [required]
    --output FILE         multi-frame XYZ to write          [default: <input>_confsearch.xyz]
    --level NAME          energy model, named as in the panel:
                            DREIDING, GFN-FF, GFN1-xTB, GFN2-xTB, TASI      [default: DREIDING]
    --xtb PATH            Grimme's xtb, for GFN-FF / GFN1-xTB / GFN2-xTB
                            [default: $BEAVYR_XTB, else `xtb` on PATH]
    --behemoth PATH       Behemoth, for TASI     [default: $BEAVYR_BEHEMOTH, else `behemoth`]
    --charge N            total charge                                         [default: 0]
    --mult N              spin multiplicity 2S+1 (2 for a radical)            [default: 1]
    --thoroughness T      quick, normal or thorough                       [default: normal]
    --ncore N             structures optimised at once                         [default: 4]
    --window KCAL         keep conformers within this window of the lowest   [default: 10]
    --max N               write at most the N lowest conformers           [default: all]
    --freeze-bond I,J     do not sample the torsion about bond I-J (repeatable)
    --random              do not fix the random seed (the default is reproducible)
    --rerank N            afterwards re-optimise the N lowest with GFN2-xTB and re-rank (needs --xtb)

Atom numbers are one-based, as in the XYZ file. `beavyr confsearch --help` prints the same list.

## Output

Each frame's comment line gives the rank, the level, the absolute energy on that level, the
energy relative to the lowest conformer and the 298 K Boltzmann population of the written set:

    ZZAllyl conformer 1/8 level=GFN2-xTB E=-27.3362538050 Eh rel=0.000 kcal/mol pop=0.4771

DREIDING energies have no absolute meaning, so that level writes `E=n/a`. The same table
is printed on the terminal.

## Two things the search does for you

- **Bonds that look double are reported.** An XYZ file has no bond orders, so the search treats
  a C=C (alkene, enol, allyl) as a rotatable bond, and E/Z configurations can change. At start-up
  it lists every bond short enough to be double that it is about to sample, together with the
  `--freeze-bond` option that would keep it.
- **Structures that react are rejected.** xTB levels can break and form bonds, so a "local
  optimisation" sometimes ends as a different molecule: a radical closing a ring, a proton
  moving. Every optimised structure whose bonding differs from the input is rejected, and the
  number rejected is printed (`rejected ...`).
