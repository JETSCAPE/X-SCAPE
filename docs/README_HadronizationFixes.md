# Hadronization fixes: HybridHadronization and LBT's colour tags

This page describes the branch `hadronization_fixes`: the bug fixes in
`HybridHadronization` (and the fixes `iColoredHadronization` needed, which it inherits), every
switch they brought, their defaults, and how to run the original design. The bug items are
numbered as in the bug report "HybridHadronization thermal partons lack the longitudinal boost
on 3+1D hydro" (sizes of the effects are there, not here).

## What the branch is and is not

It is: the coding faults of Hybrid fixed, so that the module runs as designed on a 3+1D hydro
with initial-state radiation (3dMCGlauber strings, MUSIC); the fixes that needed a modelling
choice, each with a switch back to the original; LBT's colour tags made an opt-in again; and
iColored's fixes from `contrib` (one colour-tag counter per event, input checks, checked
`pythia.next()`, `ad1095be`; the liquefier's absorbed partons marked -11, `780f5036`).

It is not: the extensions of the hadronization studied alongside (a cluster step, the thermal
return of borrowed partons, deposition of soft partons into the fluid, surface and mixed colour
closures, heavy string ends, an extra energy loss at the exit). They stay on their own branches.

## Fixes without a switch

These are coding faults; the fix is always on.

| Item | Fault | Fix | Commit |
| --- | --- | --- | --- |
| 4 | `ThermalPartonSampler` shuffled an empty thermal-parton list (undefined behaviour, a crash in events without a fluid) | no shuffle of an empty list | `54069868` |
| 11 | Hybrid hadronized the liquefier's bookkeeping partons (status -11, -13, -17), which the fluid already carries | skipped, counted in the run summary | `2c299fa7` |
| 12 | an event without positive partons skipped the reset of the thermal partons' flags, so the whole thermal list became holes; the negative hadrons' energy factor could be 0/0 | flags reset; a non-finite factor leaves the hadrons as they are | `2c299fa7` |
| 14 | a pass whose partons were all colour singlets (e.g. one photon) read an empty list and threw | the singlets go out as they are; no strings, no recombination | `78dea306` |
| 16 | a parton handed over before the hydro's start was read as outside the fluid: the hydro has no cells before its start time tau0 (temperature 0), and a fluid fed by string sources is still below Tc just after it | steps before tau0 are skipped; the parton's line is then followed until it meets fluid above Tc, up to the end of the stored evolution (never: it stays where it was, as in vacuum); partons handed over after the start as before | `8975616b`, `d0cdc254` |

## Switches

All in `config/jetscape_main.xml`, `<JetHadronization>` unless noted. "Original" is the value
that gives the released behaviour of that part.

| Switch | Default | Original | What it changes | Bug item |
| --- | --- | --- | --- | --- |
| `thermal_lab_flow` | 1 | 0 | thermal partons on a 3+1D (Milne) surface: the cell's four-velocity converted to the lab frame, the number per cell from its rest-frame volume | main report |
| `thermal_surface_tau` | 1 | 0 | the surface element multiplied by tau (MUSIC's d3sigma carries none) | main report |
| `negative_pass_local` | 1 | 0 | holes and thermal holes strung among themselves, local in rapidity, without recombination, instead of the original negative pass (recombination among holes, string repair with fake partons at rest) | 1 to 3 |
| `neg_string_mmin` | 1.0 GeV | not used | smallest string mass of the local negative pass | 1 to 3 |
| `negative_pass_reco_holes` | 1 | 0 | with `negative_pass_local` 0: the holes of thermal partons used in the positive pass's recombination are hadronized (0: dropped, as released). The local pass always hadronizes them | 2 |
| `junction_baryon_mmax` | 2.0 GeV | 0 | a junction whose three legs are all shared becomes one baryon only up to this mass; heavier, a Y-shaped string in Pythia | 8 |
| `surface_from_hydro` | 1 | 0 | 1: the hydro's own freeze-out surface, with its freeze-out temperature as Tc for sampling and propagation; 0: SurfaceFinder on the stored evolution at `hydro_Tc` | design choice |
| `<Eloss><Lbt><colour_tags>` | 0 | 0 (main has no tags) | 1: LBT's partons carry the colour flow's tags, needed by iColored's colour closure when iColored runs with LBT (experimental) | none |
| `colour_closure` (iColored) | `reconnect` | none (main closes nothing) | how iColored closes colour lines that end in the medium; with Matter alone (no LBT, no recoils) no line ends there and it never acts | none |
| `beam_remnants` (Hybrid) | 0 | 0 | 1: the hard scatterings' beam remnants added, as iColored takes them (an option of the ISR chain) | none |
| `thermal_partons` (Hybrid) | 1 | 1 | 0: the medium is ignored (no thermal partons, vacuum propagation), e.g. a vacuum p+p reference in a chain whose events may have a fluid | 7 (workaround) |
| `close_pair_shift` (Colorless) | 1 | 1 | 0: no shift of collinear partons along the beam (the shift adds energy) | 9 |

Other switches of this work report or diagnose and leave the output unchanged unless set:
`scale_negative_hadrons` (the negative hadrons' common energy factor, item 3), `reco_prefilter`
(an exact pre-filter in recombination, same output), `n_frag` and `resample_per_sample`
(fragmentation oversamples), `strip_recoil_colour`, `debug_string_pt`, `debug_bookkeeping`.

## Fixes that needed a modelling choice

* **The local negative pass (items 1 to 3).** The original negative pass ties every thermal
  hole to a fake parton at rest; Pythia collapses these light strings and hands their energy
  to other strings, which then make hard negative hadrons, and the pass does not conserve
  energy. Fixing it means choosing how holes form strings: here each quark takes the
  antiquark nearest in rapidity among those giving at least `neg_string_mmin`, gluons join
  the nearest string, and there is no recombination among holes.
* **Heavy junction baryons (item 8).** A junction whose three legs are all shared becomes one
  baryon with the quarks' invariant mass, without a kinematic check; with the corrected
  sampler this made baryons far heavier than any hadron. The threshold above which such a
  junction goes to Pythia as a Y-shaped string (2 GeV) is a choice.
* **The extended rule of item 16.** Following a line until it meets fluid above Tc, bounded by
  the stored evolution, is one way to treat partons from before the hydro's start; Hybrid's
  authors may prefer another.
* **The hadronization surface** (`surface_from_hydro`) is a design difference, not a fault:
  one surface at the hydro's freeze-out temperature against Hybrid's own surface at
  `hydro_Tc`. A question for the authors.

## Running the original design

Every switch at its original value:

```xml
<JetHadronization>
  <name>hybrid</name>
  <thermal_lab_flow>0</thermal_lab_flow>
  <thermal_surface_tau>0</thermal_surface_tau>
  <negative_pass_local>0</negative_pass_local>
  <negative_pass_reco_holes>0</negative_pass_reco_holes>
  <junction_baryon_mmax>0</junction_baryon_mmax>
  <surface_from_hydro>0</surface_from_hydro>   <!-- SurfaceFinder at <hydro_Tc> -->
  <hydro_Tc>0.16</hydro_Tc>
</JetHadronization>
```

with `<Eloss><Lbt><colour_tags>0` and `<beam_remnants>0` (the defaults). In js-contrib's O+O
driver this is `--jet-hadronization hybrid --hybrid-original --hybrid-surface finder`.

This is the original design with the coding faults removed, not X-SCAPE `main`: the fixes
without a switch (items 4, 11, 12, 14 and 16) stay, and so do the framework's own fixes since
2.1 (`RELEASE_NOTES.md`). On a test job (central Au+Au, run 1' settings, the hydro's surface)
the switches above reproduce the code before the fixes bit for bit up to item 16: items 4, 11,
12 and 14 did not act there, item 16 changes the output. SurfaceFinder on a 3+1D MUSIC
evolution costs about 20 times the hydro's own surface per hydro event.

## LBT's colour tags and iColored's closure

LBT's partons carry no colour tags by default, as in JETSCAPE and as Hybrid assumes.
`<Eloss><Lbt><colour_tags>1` gives them the tags of the colour flow, which iColored's colour
closure (`<colour_closure>`) needs to hadronize a Matter + LBT shower through its colour flow.
This is an experimental extension ([README_ColourFlow.md](README_ColourFlow.md)); iColored with
Matter alone needs neither. The kinematics of LBT are the same with and without tags.

## Open

| Item | Issue | State |
| --- | --- | --- |
| 5 | the thermal partons' shuffle never moves the last parton | not changed: the fix changes the random sequence |
| 10 | Hybrid gives fewer hard hadrons in the medium than the other modules on the same partons | cause not known |
| 13 | hadrons with a non-finite four-momentum in p+p without a fluid | code path not traced |
| 15 | excited mesons recombine without the colour factor and the recombination strength | read from the code; a question for the authors |

Item 6 was withdrawn (a design difference, now `surface_from_hydro`).
