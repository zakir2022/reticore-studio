# Build tab: COFs, MOFs and polymers

The Build tab makes periodic structures from building blocks, ready for
the Calculation tab. Open it from the tab bar or from *Build › COF / MOF
builder…* and *Build › Polymer builder…*.

![COF-366 built on the sql net, 3 × 3 cells](screenshots/build-cof-366.png)

## Frameworks (COF and MOF)

A framework is a node on each vertex of a net, joined along every
edge by a linker (or directly, node to node).

1. Pick a known framework to start from (COF-1, COF-5, TAPB-PDA, TAPB-TFB,
   COF-42, ACOF-1, TpPa-1, CTF-1, COF-366, an ETTA kagome COF, COF-300, MOF-5, IRMOF-10, UiO-66,
   UiO-66-NH2, UiO-67, Cu(BDC) sheets), or choose the parts yourself.
2. Net (topology, from the RCSR definitions):

   | Net | Dim | Node | Typical frameworks |
   |---|---|---|---|
   | sql | 2D | 4-c square | COF-366, Cu-paddlewheel sheets |
   | hcb | 2D | 3-c (two vertices, may differ) | COF-1, COF-5, TAPB-PDA, TAPB-TFB |
   | kgm | 2D | 4-c | tetraphenylethylene and pyrene kagome COFs |
   | hxl | 2D | 6-c | hexatopic COFs |
   | dia | 3D | 4-c tetrahedral | COF-300 |
   | pcu | 3D | 6-c octahedral | MOF-5 and the IRMOF series |
   | fcu | 3D | 12-c cuboctahedral | UiO-66, UiO-67 |
   | srs | 3D | 3-c, chiral | chiral 3D frameworks |

3. Node A (and Node B on hcb and dia) and the Linker. The
   library holds metal clusters (Zn4O(CO2)6, M2(CO2)4 paddlewheels,
   Zr6O4(OH)4(CO2)12, with the metal swappable) and 33 organic blocks
   (amines, aldehydes, boronate and boroxine units, porphyrins, pyrenes,
   tetrahedral cores, BDC/BPDC/NDC-type linkers). Your own block can be a
   SMILES with `[*]` at each connection point, or a molecule drawn in the 3D
   view with one atom selected at each connection (it stands in for the
   partner and is removed).

   The Linkage list narrows the blocks to one chemistry: imine,
   hydrazone, azine, β-ketoenamine, boroxine, boronate ester, triazine (CTF)
   or metal carboxylate (MOF).

   Blocks are written as the fragment left after the linking reaction: an
   amine as `N=[*]`, an aldehyde as `C=[*]` (together an imine C=N), a ring
   carbon `[*]c` for the bond to a carboxylate carbon of a metal cluster or
   to boron. Pairing two amines or two aldehydes is flagged.
4. 2D nets: stacking AA (eclipsed), AB (staggered), ABC, serrated (AA′
   zigzag), inclined (every layer slipped the same way) or a monolayer with
   vacuum. The interlayer distance is 3.6 Å for organic COFs; layers with
   metals (paddlewheels) get the smallest spacing without clashes. Type a
   value to override it. 3D nets: optional 2-fold interpenetration, and the
   primitive or the conventional cubic cell.
5. Build framework. The result appears in a small 3D preview (1, 2 × 2
   or 3 × 3 cells) with a check report, then Load into the 3D view (or
   *Load and set up a calculation*), or save the cell straight away as
   CIF, POSCAR or XYZ.

To make a new framework from a known one, click the preset (MOF-5,
TAPB-PDA, …), change only the linker (pick another, or choose *SMILES with
two [\*]* and type your own), and press Build framework again. The cell
is rescaled to the new linker and named after the preset (`MOF-5-variant`).

![ETTA-PDA kagome COF](screenshots/build-kagome.png)

### How it is assembled

The net's edge is scaled to node + linker + node, each node is rotated onto
its vertex so its connection bonds point along the vertex's edges (choosing,
among the symmetric fits, the set in which neighbouring nodes match), each
linker is placed on its edge and turned about it so its bonds line up with
the nodes' and nothing overlaps, then layers are stacked. Organic blocks were
embedded once with RDKit (ETKDG + MMFF) and ship as coordinates; metal
clusters are built from their crystal geometry.

### Checks

* every new bond against its ideal length (C=N 1.28 Å, aryl–carboxylate C–C
  1.48 Å, B–C 1.56 Å, …), with a note if any is off by more than 0.25 Å;
* atom pairs closer than 75 % of a bond (overlaps);
* shortest contact, density and the largest sphere that fits between the
  van der Waals surfaces (a rough cavity size).

Checked cells: MOF-5 a = 12.96 Å (experiment 12.92 Å), UiO-66 a = 20.78 Å
(20.75 Å), COF-366 25.6 Å (25.4 Å), TAPB-PDA 37.2 Å (37.1 Å). The structure
is a starting geometry: relax cell and atoms before computing properties.

![MOF-5 on pcu, 2 × 2 × 2 cells](screenshots/build-mof-5.png)

## Polymers

Give the repeat unit as SMILES with the head and the tail marked by `[*]`
(`[*]CC[*]` is polyethylene) or pick an example (PE, PTFE, PVDF,
polyacetylene, PPP, PPV, polythiophene, PEDOT, polyaniline, PEO, nylon-6,
PET, a 2D phenylene-butadiynylene sheet). A drawn unit works too: select the
end atoms in pairs, head then tail.

* Periodic polymer: an infinite chain along a with vacuum around it, or
  for 2D and 3D polymers label the pairs `[1*]` (along a), `[2*]` (b) and
  `[3*]` (c). A 2D sheet gets vacuum above it or stacks at the interlayer
  distance you give.
* Finite chain: n repeat units, ends capped with H.

The translation that joins one unit to the next is worked out from both
ends, so the new bond gets the length the anchor atoms need (1.52 Å for
sp3–sp3, about 1.48 Å between rings) and the angles at both ends share any
strain. Chains whose zigzag needs two units to repeat (PEO, nylon-6,
polyaniline) are doubled automatically. Polyethylene comes out with a
2.52 Å repeat (fibre repeat 2.55 Å).

![PET chain, 3 repeat units](screenshots/build-polymer-pet.png)
