# OpenExplicit structural solver

The C++17 library entry points are [solve_structural_cpu](src/cpu/structural_cpu.hpp) and [solve_structural_gpu](src/gpu/structural_gpu.hpp). Both accept [StructuralModel<T>](src/common/structural_model.hpp) with `T = float` or `double`. Link `fhy_cpu` or `fhy_gpu` as appropriate. On macOS, `fhy_metal` provides [solve_metal_structural_fp32](src/gpu/metal_backend.hpp) for the [explicit solid subset](#m21-r12-regression-and-metal-v2). The CLI uses the structural solver for `--rc-column` and `--deck`.

[M23 engineering workstation](#m23-engineering-workstation) connects six deck generators, preflight, simulation and true-scale inspection. The [24 milestones from M0 to M23](ROADMAP.md) cover the solver and Desktop. The [release workflow](.github/workflows/release.yml) targets Windows x64 MSI, macOS arm64 DMG and Linux x64 AppImage and DEB.

See [M22 preload, damping and frequency response](#m22-preload-damping-and-frequency-response) for two-step Abaqus analyses, seismic envelopes, harmonic sweeps and CUDA Gather subcycling.

See [M21 R12 regression and Metal v2](#m21-r12-regression-and-metal-v2) for the five reference decks and the Apple GPU capability matrix.

See [M20 post-processing and automation](#m20-post-processing-and-automation) for binary layouts, visual scales, metrics and sweeps.

See [M19 continuation and multi-rate integration](#m19-arc-length-and-subcycling) and the [Case 09 audit](#m19-case-09-physical-audit).

See [M18 mesh import and CFL diagnostics](#m18-mesh-import-and-cfl-diagnostics) for Abaqus, Gmsh and pre-solve inspection.

## v3.0.0 Supported LS-DYNA Keyword & Element Formulation Reference Matrix

This reference covers the structural `--deck` reader. It lists the base keyword spellings in the [classifier](src/io/k_preprocessor.hpp), the fields consumed by the [card reader](src/io/k_reader.hpp) and the formulations available at model assembly. Use consistent units throughout a deck. The examples and output labels assume SI. Material generation and blast calculations have their own unit selectors.

### Fail-closed preflight

```sh
./build/openexplicit --check-deck examples/m9_impact.k --json compatibility.json
```

Use `--json` for a single JSON document on stdout or `--json PATH` to save the same document and print the human-readable tables. The other solve flags are excluded. See [M16 inspection](#m16-portable-backend-and-inspection) for memory estimates and raw source lookup. The [CLI](apps/fhy_gpufem_bench.cpp) parses includes and parameters without constructing a solver. Counts cover raw records before deletion, rigid-body merging or mass-set expansion. The report groups occurrences by normalized keyword in `supported` and `compat_ignored` and lists individual `unsupported_blockers` with keyword, file, line and reason. A reason can be empty for an unknown name.

| Exit | Meaning | Next step |
|---|---|---|
| 0 | All parsed blocks are `Supported` or `CompatIgnored`. Fragments are allowed. | Review ignored controls and the field limits below. Run `--deck` to resolve references, build geometry and check the assembled model. |
| 1 | Input, I/O or option error, including a missing include, invalid parameter or malformed required card. | Correct the diagnostic first. A complete JSON report may be unavailable. |
| 2 | Preflight found at least one `UnsupportedBlocker`. | Inspect every reported location, including nested files. An unknown base keyword outside the compatibility list, an unsupported solid/shell/beam ELFORM or unsupported BLAST mode blocks the deck. |

A regular `--deck` load stops at the first blocker. Unsupported Abaqus step chains also return 2 during a solve. Other load errors normally return 1. There is no switch to run through an unknown physics keyword. **The check covers names, selected formulations and parsed fields.** Recognized cards can have unused columns and optional trailing records. A successful check gives no assurance that those options affect the solution, that cross-references resolve or that a model is numerically suitable.

The **`CompatIgnored` list** below is exhaustive. Preflight counts these cards and skips their payloads.

| Group | Names or prefixes |
|---|---|
| Database metadata | `*DATABASE_TPRINT`, `*DATABASE_TRHIST`, `*DATABASE_TRACER`, `*DATABASE_EXTENT_BINARY` |
| Binary output | All names beginning with `*DATABASE_BINARY_` except `*DATABASE_BINARY_D3PLOT`, which supplies a plot interval |
| Controls | `*CONTROL_ENERGY`, `*CONTROL_OUTPUT`, `*CONTROL_PARALLEL`, `*CONTROL_ACCURACY`, `*CONTROL_SOLID`, `*CONTROL_CONTACT` and all names beginning with `*CONTROL_MPP_` |

### File syntax, groups and curves

Keyword and parameter names are case-insensitive. The reader strips `$` comments, accepts CRLF and skips a UTF-8 BOM at the beginning of a file. Suffixes `_TITLE` and `_ID` consume one heading line. Contact and cross-section headings can begin with an ID in the first ten columns. The `_LOCAL` suffix scopes parameter definitions to the active file and its children.

Use commas to preserve empty columns or supply fixed-width fields. Most numeric cards use width 10. The reader tries fixed slicing before a whitespace fallback. Blank numeric fields become zero, and several scale fields map zero to one. Reals accept `E` and `D` exponents. Keep external IDs in the signed 32-bit range. In the tables, a slash between records indicates a new data line and an empty comma-separated field preserves an unused position.

| Supported keyword | Card convention and scope |
|---|---|
| `*KEYWORD`, `*TITLE`, `*END` | Start the deck, read a title line, close the current file. Options such as `LONG=S` and `MEMORY=100M` on the opening line are accepted and ignored. An included file may end at EOF. |
| `*INCLUDE`, `*INCLUDE_PATH`, `*INCLUDE_PATH_RELATIVE` | One path per line, optionally quoted. Search the including directory first, then added paths in order. A relative `*INCLUDE_PATH` in a child also adds the path relative to the top-level directory. Active include cycles fail. |
| `*PARAMETER`, `*PARAMETER_LOCAL` | Pairs of typed name and value, e.g. `I PID,3,R stroke,1.2D-3`. Integer assignment truncates. Substitute `&name` or `&-name` after slicing the receiving field. |
| `*PARAMETER_EXPRESSION`, `*PARAMETER_EXPRESSION_LOCAL` | One typed assignment per line. Operators `+ - * / ** ^`, parentheses, `sin cos tan asin acos atan atan2 sqrt abs exp log min max`. Powers associate to the right. |
| `*PART_COMPOSITE` | Optional title, `PID,ELFORM,SHRF,0,0,HGID` then 1–16 centered shell plies. See [ply cards](#ply-cards-and-failure). |
| `*PART` | Optional heading followed by `PID,SECID,MID,EOSID,HGID,,,TMID`. Supply section and material definitions for active parts. See [M15](#m15-solid-multiphysics) for thermal-only parts. |
| `*SET_NODE`, `*SET_NODE_LIST`, `*SET_PART`, `*SET_PART_LIST`, `*SET_BEAM`, `*SET_BEAM_LIST`, `*SET_SHELL`, `*SET_SHELL_LIST`, `*SET_SOLID`, `*SET_SOLID_LIST` | SID on the first card, then lists of external IDs. Zero is padding. Repeated blocks for a given set append members. |
| `*SET_SEGMENT`, `*SET_SEGMENT_LIST` | SID, then one ordered face per line. Use three or four NIDs, repeating N3 or omitting N4 for a triangle. Two NIDs can select a tied slave edge. |
| `*DELETE_PART`, `*DELETE_ELEMENT_SOLID`, `*DELETE_ELEMENT_BEAM`, `*DELETE_ELEMENT_SHELL` | Direct PID or EID lists. Normal input removes matching records before assembly. Springback element deletions preserve inactive topology. M11 dynamic packages use set IDs in version 2 dynain. Older direct EID histories remain readable. |
| `*DEFINE_CURVE` | `LCID,,SFA,SFO,OFFA,OFFO` / pairs `x,y` (fixed 2E20). Apply `SFA × (x + OFFA)` and `SFO × (y + OFFO)`. Abscissae must increase strictly. Time histories use linear interpolation and hold the endpoints. |
| `*DEFINE_BOX` | `BOXID,xmin,xmax,ymin,ymax,zmin,zmax` for initial-velocity filtering. |

### Mesh, sections and element formulations

| Supported keyword | Input fields and interpretation |
|---|---|
| `*NODE` | `NID,X,Y,Z` (I8 + 3E16). A solid and a beam or shell sharing one NID advance together in translation. Use SPC cards for constraints. |
| `*ELEMENT_SOLID`, `*ELEMENT_SOLID_TET4` | `EID,PID,N1,…,N8` in I8 or I10, optionally splitting after PID. Four explicit nodes or repeated final corners encode a tet. Wedge patterns include `a,b,c,c,d,e,f,f` and `a,b,c,d,e,e,f,f`. |
| `*ELEMENT_SHELL`, `*ELEMENT_SHELL_THICKNESS` | `EID,PID,N1,N2,N3,N4` in I8. The thickness variant adds a row of corner thicknesses per element. Their active-corner mean overrides the section thickness. |
| `*ELEMENT_BEAM` | `EID,PID,N1,N2,N3` in I8. Optional N3 gives the local y director for bending beams. |
| `*ELEMENT_DISCRETE` | `EID,PID,N1,N2,VID,S,PF,OFFSET` (5I8, E16, I8, E16). Use distinct node IDs and VID=0. The force equals preload PF plus scale S times material force. OFFSET adds to extension. |
| `*ELEMENT_MASS`, `*ELEMENT_MASS_NODE_SET` | `EID,NID or NSID,MASS,PID` (I8, I8, E16, I8). Every selected node receives the full positive mass. |

Use `SECID,ELFORM` on solid sections, `SECID,ELFORM,SHRF,NIP` on shells and `SECID,ELFORM,SHRF,QR,CST` on beams. Omitted or zero ELFORM selects 1 for solids and beams, 2 for shells. Connectivity determines the solid topology. For example, only a tetrahedral connectivity with form 13 selects the nodal-pressure algorithm.

| Section | Selector | Formulation and data |
|---|---|---|
| `*SECTION_SOLID` | 1 / 2 | Reduced one-point Hex8 with stiffness hourglass control / eight-point Hex8 with center dilatation. |
| `*SECTION_SOLID` | 10 / 13 / 15 | Constant-strain Tet4 / Tet4 with material-specific nodal pressure averaging / two-point Wedge6 with mean dilatation. [Solid domain](#m5-solid-domain). |
| `*SECTION_SHELL` | 2 / 4 | Four-node Belytschko–Tsay / three-node C0. An omitted N4, N4=0 or N4=N3 also gives a triangle. Second card `T1,T2,T3,T4`. Default SHRF=5/6 and NIP=5, with 2–9 layers. |
| `*SECTION_BEAM` | 1 | Hughes–Liu. Fields 1 and 3 on card 2 give width and depth for CST=0 or outside and inside diameters for CST=1. A compact diameter-only card is accepted. Rectangular QR=0, 2, 3, 4 or 5 selects the [quadrature rule](#cards-and-conventions). |
| `*INTEGRATION_BEAM` | QR = −IRID | `IRID,NIP,RA,ICST`. ICST=0 takes 1–32 normalized `s,t,weight,0` fibers with weights summing to one. ICST=1 (I) and 5 (box) take width, flange thickness, depth and web thickness. |
| `*SECTION_BEAM` | 2 / 3 | Resultant section with `A,ISS,ITT,J` and four equivalent fibers / axial truss with `AREA`. |
| `*SECTION_BEAM` | 6 | Tension-only MAT_071 cable. Card 2 uses VOL in field 1 and CA in field 4. CA falls back to VOL when omitted. |
| `*SECTION_DISCRETE` | `SECID,DRO` | DRO=0 follows the chord. DRO=1, 2 or 3 selects global X, Y or Z and allows coincident end positions. |

### Materials and failure

MAT_001, MAT_003, MAT_015 and MAT_024 are available for deformable beams of forms 1–3 and for shells. Shells also support rubber and orthotropic plies. Solids support rubber, foams, brittle damage, K&C, CSCM and four geotechnical models. See [M14 finite strain and layered shells](#m14-finite-strain-and-layered-shells) for material assumptions and limits. See [M13 card layouts and conventions](#m13-materials-and-equations-of-state) and [materials and erosion](#materials-and-erosion) for rate laws, damage criteria and units.

| Supported keyword or alias | Card convention |
|---|---|
| `*MAT_ELASTIC`, `*MAT_001` | `MID,RO,E,PR` for isotropic elasticity. |
| `*MAT_PLASTIC_KINEMATIC`, `*MAT_003` | `MID,RO,E,PR,SIGY,ETAN,BETA` / `SRC,SRP,FS,VP`. Mixed J2 hardening with BETA from 0 (kinematic) to 1 (isotropic). VP=0. |
| `*MAT_PIECEWISE_LINEAR_PLASTICITY`, `*MAT_024` | `MID,RO,E,PR,SIGY,ETAN,FAIL` / `C,P,LCSS,LCSR,VP`. VP=0. In place of LCSS supply up to eight EPS values followed by a row of ES values. Hardening starts at zero plastic strain. LCSR takes priority over C and P. |
| `*MAT_CONCRETE_DAMAGE_REL3`, `*MAT_072R3` | `MID,RO,PR` / `FT,A0,A1,A2,B1,OMEGA,A1F`. Negative A0 selects strength scaling by −A0. Card 3 fields 4 and 6 set the length conversion and LCRATE. Other K&C constants use the solver defaults. |
| `*MAT_CSCM_CONCRETE`, `*MAT_159_CONCRETE` | `MID,RO,,INCRE,IRATE,ERODE,RECOV,ITRACT` / optional PRED / `FPC,DAGG,UNITS`. IRATE=0 or 1. UNITS=0…4, with 4 for Pa, m, s. |
| `*MAT_CSCM`, `*MAT_159` | Same first card. Accepts the generated-property layout above or explicit PRED, shear surface, Rubin factors, cap, damage and optional rate data. See [CSCM parameters](src/common/cscm.hpp). |
| `*MAT_JOHNSON_COOK`, `*MAT_015` | [Rate, temperature, damage and spall](#johnsoncook-metal). |
| `*MAT_SOIL_AND_FOAM`, `*MAT_005` | Compaction table or LCUR and pressure-dependent shear strength. |
| `*MAT_MOHR_COULOMB`, `*MAT_173` | Principal stress return with non-associated dilation and optional tensile cutoff. |
| `*MAT_DRUCKER_PRAGER`, `*MAT_193` | Smooth cone and apex. See the [pressure convention](#geotechnical-solids). |
| `*MAT_GEOLOGIC_CAP_MODEL`, `*MAT_025` | Shear envelope, tension cutoff and hardening elliptical cap. |
| `*MAT_MOONEY-RIVLIN_RUBBER`, `*MAT_027` | `MID,RO,PR,A,B` for solids and shells. |
| `*MAT_OGDEN_RUBBER`, `*MAT_077_O` | `MID,RO,PR,N / MU1,…,MUN / ALPHA1,…,ALPHAN` for solids and shells. |
| `*MAT_CRUSHABLE_FOAM`, `*MAT_063` | `MID,RO,E,0,LCID,TSC,DAMP` for solids. Optional rate curve ID on the next line. |
| `*MAT_LOW_DENSITY_FOAM`, `*MAT_057` | `MID,RO,E,LCID,TC,HU,0,DAMP / SHAPE` for solids. |
| `*MAT_ENHANCED_COMPOSITE_DAMAGE`, `*MAT_054`, `*MAT_055` | [Orthotropic shell plies](#ply-cards-and-failure) with Chang–Chang or Tsai–Wu matrix interaction. |
| `*MAT_BRITTLE_DAMAGE`, `*MAT_096` | `MID,RO,E,PR,FN,FS,GF,BETA / 0,0,0,0,0,0,FC` for solids. |
| `*EOS_LINEAR_POLYNOMIAL`, `*EOS_GRUNEISEN`, `*EOS_TABULATED_COMPACTION` | Independent solid pressure via [EOSID](#independent-solid-eos). |
| `*MAT_ADD_EROSION` | Solids and Johnson–Cook sections. MID, EXCL, MXPRES, MNEPS, EFFEPS, VOLEPS, NUMFIP, NCS / MNPRES, SIGP1, SIGVM, MXEPS, EPSSH, SIGTH, IMPULSE, FAILTM. Leave SIGTH and IMPULSE inactive. NCS=1…10 counts concurrent criteria. |
| `*MAT_RIGID`, `*MAT_020` | `MID,RO,E,PR` / `CMO,CON1,CON2`. Rigid solids, beams and shells contribute mass and inertia. CMO=0 gives no locks. CMO=1 uses global locks described below. |
| `*MAT_CABLE_DISCRETE_BEAM`, `*MAT_071` | `MID,RO,E,LCID,F0,TMAX,TRAMP,LREAD`. Use E or an LCID stress–strain law. TRAMP ramps prestress F0. TMAX and LREAD are metadata. |
| `*MAT_SPRING_ELASTIC`, `*MAT_S01` | MID and stiffness. |
| `*MAT_DAMPER_VISCOUS`, `*MAT_S02` | MID and viscosity. |
| `*MAT_SPRING_ELASTOPLASTIC`, `*MAT_S03` | MID, initial stiffness, post-yield tangent and yield force. Isotropic hardening. |
| `*MAT_SPRING_NONLINEAR_ELASTIC`, `*MAT_S04` | MID, force–extension curve ID and optional relative-rate multiplier curve ID. |
| `*MAT_DAMPER_NONLINEAR_VISCOUS`, `*MAT_S05` | MID and force–rate curve ID. |
| `*MAT_SPRING_GENERAL_NONLINEAR`, `*MAT_S06` | MID, loading and unloading curve IDs, BETA, tension and compression yield forces. Requires an increasing unloading curve and increasing hardening branches. BETA=0 uses an envelope approximation at reversal. |
| `*MAT_SPRING_MAXWELL`, `*MAT_S07` | MID, initial and long-term stiffnesses, decay coefficient, cutoff time, cutoff force and continuous-time option. |
| `*MAT_SPRING_INELASTIC`, `*MAT_S08` | MID, envelope curve ID, unloading stiffness and CTF. CTF=1 selects compression and −1 tension. |

The S03, S06 and S07 card conventions were checked against the material manuals for [R7.1](https://ftp.lstc.com/anonymous/outgoing/jday/manuals/LS-DYNA_manual_Vol_II_R7.1.pdf#page=1226) and [R14](https://dyna.oasys-software.com/content/uploads/2025/06/LS-DYNA_Manual_Volume_II_R14.pdf#page=2028). The spring checks use constitutive examples and analytical solutions. The R12 cantilever comparisons below concern solid elements.

For explicit `*MAT_CSCM` or `*MAT_159`, the standard field order after the control card is

```text
PRED
G,K,ALPHA,THETA,LAMBDA,BETA,NH,CH
ALPHA1,THETA1,LAMBDA1,BETA1,ALPHA2,THETA2,LAMBDA2,BETA2
R,X0,W,D1,D2
B,GFC,D,GFT,GFS,PWRC,PWRT,PMOD
ETA0C,NC,ETA0T,NT,OVERC,OVERT,SRATIO,REPOW
```

PRED and the final rate row are optional. The [CSCM regression fixtures](tests/m6_cscm.hpp) also show split Rubin rows and the reserved zero card after PRED.

### Controls, constraints and initial motion

The [implicit card table](#implicit-cards) lists static, dynamic, vibration, buckling and switching parameters.

| Supported keyword | Card convention and limits |
|---|---|
| `*CONTROL_TERMINATION` | A positive ENDTIM takes precedence over ENDCYC. |
| `*CONTROL_TIMESTEP` | Fields 1, 2 and 5 set the fixed step if positive, TSSFAC if positive and DT2MS mass scaling if negative. Otherwise automatic stepping uses CFL bounds. |
| `*CONTROL_BULK_VISCOSITY` | Quadratic and linear coefficients Q1, Q2. |
| `*HOURGLASS` | `HGID,IHQ,QM,,Q1,Q2`. Solids use QM and viscosity coefficients. Quads use IHQ 1–3 for viscous or 4 for stiffness stabilization. A single definition can serve as the default. |
| `*CONTROL_SHELL` | `WRPANG,ESORT` / `,INTGRD`. WRPANG is metadata. ESORT=0 and 1 both permit degenerate quads. INTGRD=0 selects Gauss, 1 selects Lobatto for NIP≥3. |
| `*DAMPING_FREQUENCY_RANGE` | `CDAMP,FLOW,FHIGH,PSID`. Match the damping ratio at two positive frequencies in Hz, globally or on a part set. |
| `*DAMPING_PART_STIFFNESS` | `PID,COEF`. Use the classical form with COEF = −β in seconds. Positive COEF requests a different formulation and is rejected. |
| `*FREQUENCY_DOMAIN_RESPONSE_SPECTRUM` | Single-point relative response, SRSS or CQC. See [M22](#m22-preload-damping-and-frequency-response) for the three cards. |
| `*DAMPING_GLOBAL` | `LCID,VALDMP`. A positive curve ID takes precedence over constant mass-proportional damping. |
| `*BOUNDARY_SPC_NODE`, `*BOUNDARY_SPC_SET` | `NID or NSID,0,TX,TY,TZ,RX,RY,RZ`. Nonzero flags lock global axes. Solids have translations only. |
| `*BOUNDARY_PRESCRIBED_MOTION_NODE`, `*BOUNDARY_PRESCRIBED_MOTION_SET` | `NID or NSID,DOF,VAD,LCID,SF`. Global DOFs 1–3 translate, 5–7 rotate where available. VAD=0 velocity or 2 displacement. |
| `*BOUNDARY_PRESCRIBED_MOTION_RIGID` | `PID,DOF,VAD,LCID,SF,,DEATH,BIRTH`. Same global DOFs, with VAD=1 acceleration also supported. |
| `*CONSTRAINED_NODAL_RIGID_BODY`, `*CONSTRAINED_NODAL_RIGID_BODY_SPC` | `PID,,NSID`. The SPC form adds `CMO,CON1,CON2`. For CMO=1, CON1 locks translations and CON2 rotations. Codes 0…7 mean free, X, Y, Z, XY, YZ, XZ, XYZ respectively. |
| `*CONSTRAINED_EXTRA_NODES_NODE`, `*CONSTRAINED_EXTRA_NODES_SET` | Rigid PID followed by NID or NSID. A node can belong to only one final body. |
| `*CONSTRAINED_RIGID_BODIES` | Master PID followed by slave PID. Merges precede inertia assembly. Cycles fail. |
| `*CONSTRAINED_BEAM_IN_SOLID` | Enables coupling over the entire deformable beam and solid domains. Field 7 sets positive NCOUP (default 2) interior points per beam, plus shared endpoints. Part selectors do not restrict this search. |
| `*INITIAL_VELOCITY_NODE` | NID, then global translational and angular velocity triples. |
| `*INITIAL_VELOCITY` | `NSID,NSIDEX,BOXID,,0` / velocity and angular velocity triples / optional exempt-set rates. NSID=0 selects all nodes before box filtering. |
| `*INITIAL_VELOCITY_GENERATION` | `ID,STYP,OMEGA,VX,VY,VZ,IVATN,0` / rotation center, axis direction and PHASE=0. STYP 0…3 selects all, a part set, a part or a node set. IVATN=0 or 1. Use `-999,N1,N2` in the axis slots for an axis through two nodes. |

### Forces, pressure, blast and absorbing faces

| Supported keyword | Card convention and limits |
|---|---|
| `*LOAD_BODY_X`, `*LOAD_BODY_Y`, `*LOAD_BODY_Z`, `*LOAD_BODY_PARTS` | Axis cards take LCID and SF. The applied acceleration is −SF times the curve. The parts card takes a PSID to restrict participating physical mass. |
| `*LOAD_NODE_POINT`, `*LOAD_NODE_SET`, `*LOAD_RIGID_BODY` | `NID,DOF,LCID,SF` with NSID or PID for the corresponding variant. Global forces use 1–3, moments 5–7. A nodal force on a rigid body retains its lever arm. |
| `*LOAD_SEGMENT`, `*LOAD_SEGMENT_SET` | `LCID,SF,AT,N1,N2,N3,N4` or `SSID,LCID,SF,AT`. Pressure follows current area, positive inward for outward winding. AT delays the curve. |
| `*BOUNDARY_NON_REFLECTING` | `SSID,AD,AS`. Each face needs one adjacent deformable solid. AD=0 enables normal impedance and AS=0 enables shear impedance. |
| `*LOAD_BLAST_ENHANCED` | `BID,mass,X,Y,Z,TBO,UNIT,BLAST` / `CFM,CFL,CFT,CFP,NIDBO,DEATH,NEGPHS`. Stationary positive phase only. BLAST=1 hemispherical or 2 spherical. See [unit mappings and the UNIT=3 caveat](#excitation-and-boundaries). |
| `*LOAD_BLAST_SEGMENT`, `*LOAD_BLAST_SEGMENT_SET` | `BID,N1,N2,N3,N4,0,SF` or `BID,SSID,0,SF`. The ALE option must be zero. |

### Three-dimensional contact

| Supported keyword | Interface |
|---|---|
| `*CONTACT_SURFACE_TO_SURFACE`, `*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE` | Directed pair or automatic two-pass search. |
| `*CONTACT_NODES_TO_SURFACE`, `*CONTACT_AUTOMATIC_NODES_TO_SURFACE` | Slave nodes against master faces. |
| `*CONTACT_AUTOMATIC_SINGLE_SURFACE` | Self-contact with neighbor exclusion. SSID=0 selects all parts. |
| `*CONTACT_ERODING_SURFACE_TO_SURFACE`, `*CONTACT_ERODING_NODES_TO_SURFACE`, `*CONTACT_ERODING_SINGLE_SURFACE` | Update exposed faces after erosion. EROSOP controls detached-node retention. |
| `*CONTACT_TIED_SURFACE_TO_SURFACE`, `*CONTACT_TIED_NODES_TO_SURFACE`, `*CONTACT_TIED_SHELL_EDGE_TO_SURFACE` | Penalty ties from reference projections of surfaces, nodes and shell edges. |

The selection card is `SSID,MSID,SSTYP,MSTYP,SBOXID,MBOXID,SPR,MPR`. Types 0…5 select segment set, shell set, part set, part, node set and all parts. Type 4 is limited to nodal and tied-edge slaves. Use `FS,FD,DC,VC,VDC,PENCHK,BT,DT` for friction and activation, then `SFS,SFM,SST,MST,SFST,SFMT,FSF,VSF` for penalty and thickness. Eroding cards may add `ISYM,EROSOP,IADJ` before `SOFT,SOFSCL`. Use SOFT=0 for bulk or 1 for mass penalty. See [formulation and limits](#formulation-and-limits) for metadata-only fields, defaults and the absence of a distinct SOFT=2 algorithm.

### Database selection and springback

| Supported keyword | Input and effect |
|---|---|
| `*DATABASE_BINARY_D3PLOT` | Nonnegative DT drives requested `--pvd` and `--d3plot` series. |
| `*DATABASE_GLSTAT`, `*DATABASE_MATSUM`, `*DATABASE_SPCFORC`, `*DATABASE_RCFORC`, `*DATABASE_RBDOUT`, `*DATABASE_NODOUT`, `*DATABASE_SECFORC`, `*DATABASE_ELOUT` | First field is the nonnegative DT for the corresponding CSV, LSDA or ASCII history. See [sampling priority](#sampling) and [CSV contents](#split-history-databases). |
| `*DATABASE_HISTORY_NODE`, `*DATABASE_HISTORY_NODE_SET` | Lists of NIDs or node set IDs for nodout. |
| `*DATABASE_HISTORY_SOLID`, `*DATABASE_HISTORY_SOLID_SET`, `*DATABASE_HISTORY_BEAM`, `*DATABASE_HISTORY_BEAM_SET`, `*DATABASE_HISTORY_SHELL`, `*DATABASE_HISTORY_SHELL_SET` | Lists of EIDs or corresponding set IDs for elout. Direct and expanded selections are combined and deduplicated. |
| `*DATABASE_CROSS_SECTION_PLANE` | `PSID,X1,Y1,Z1,X2,Y2,Z2`. Normal points from the first point to the second. PSID=0 includes the whole model. Coincident legacy Y cuts may merge. |
| `*INTERFACE_SPRINGBACK_LSDYNA` | Requests whole-model ASCII `dynain` at termination, including when no data card follows. `--save-dynain` overrides the destination. |
| `*INITIAL_STRESS_SOLID` | `EID,NINT,NHISV,LARGE,IVEFLG`. NINT=1, 2 or 8. For NHISV=0/1 the reader imports stress and effective plastic strain and skips the optional extra slot. History layouts 5, 8 (IVEFLG=1) and 28 carry J2, K&C and CSCM state. [M13 fields](#history-restart-and-output) and [M14 fields](#m14-history-and-verification) extend NHISV per point. |
| `*INITIAL_STRESS_BEAM` | `EID,RULE,NPTS,LOCAL,LARGE,NHISV,NAXES`. Axial export uses RULE=1, NPTS=1, LOCAL=1, LARGE=1, NHISV=2 and NAXES=0. Fiber export uses `2,NPTS,0,1,5,12` with the section's fiber count. Add five fields for MAT_015. |
| `*INITIAL_STRESS_SHELL` | `EID,NPLANE,NTHICK,NHISV,NTENSR,LARGE`. One plane, 1–9 distinct layers, NHISV=0, 5 or 10 (MAT_015), NTENSR=0. The reader sorts layers by ζ in [−1,1], interpolates and clamps to the source endpoints before rotating to the receiving frame. |

For stress tensors use the component order xx, yy, zz, xy, yz, zx. LARGE=1 selects width 16 and LARGE=0 width 10 for solid and shell payloads. Beam histories require LARGE=1. A springback file transfers the deformed geometry and selected histories to a new stage. A [checkpoint](#m4-execution-and-file-formats) also restores the clock, velocities and contact state.

## M15 solid multiphysics

The [thermal](src/multiphysics/thermal_solver.hpp) and [pore-fluid](src/multiphysics/pore_fluid.hpp) engines operate on deformable Hex8, Tet4 and Wedge6 solids. The equations use the reference mesh, SI units and absolute temperatures in K. Shared solid nodes carry a single scalar value. Shells, beams and rigid bodies may participate mechanically but have no independent scalar equations. Each scalar field is active only on parts with its own property card. Unspecified exterior fluxes are zero.

### Thermal cards

Use the following OpenExplicit card layouts. A zero curve ID selects a constant given by its multiplier. For a nonzero curve ID the multiplier scales the ordinates, with a blank or zero multiplier interpreted as one. Time curves use seconds. Temperature-property curves use K as their abscissa.

| Keyword | Fields and behavior |
|---|---|
| `*CONTROL_SOLUTION` | `SOLN` selects structural (0, default), thermal-only (1) or coupled (2). Thermal-only steps bypass structural equilibrium and CFL control. |
| `*CONTROL_THERMAL_SOLVER` | `ATYPE,PTYPE,SOLVER,CGTOL,GPT,EQHEAT,FWORK`. SOLVER 0 selects automatically, 1 uses sparse LDLᵀ, 2 uses PCG. The default relative tolerance is 1e−10. One thermal energy unit corresponds to EQHEAT mechanical work units (default 1). FWORK defaults to 0.9 and accepts an explicit zero. |
| `*CONTROL_THERMAL_TIMESTEP` | `TS,TIP,ITS,TMIN,TMAX,DTEMP,TSCP,LCTS`. TIP is θ, from 0.5 to 1 (default 1). A positive time-step curve LCTS overrides ITS. A positive TSCP scales the proposal before the TMIN and TMAX bounds. TS=1 allows cutbacks for changes above DTEMP at free nodes. With no ITS or LCTS the interval defaults to the mechanical step or to the requested time interval in thermal-only mode. Scalar steps clip to the enclosing step. |
| `*MAT_THERMAL_ISOTROPIC` | `TMID,TRO,TGRLC,TGMULT,T1,T2,T3,T4` / `HC,TC`. Supply density in kg/m³, specific heat in J/(kg K) and conductivity in W/(m K). Optional TGRLC and TGMULT prescribe generation in W/m³. Set field 8 of `*PART` to TMID or match TMID to MID. SOLN=1 permits omission of the mechanical material. |
| `*MAT_ADD_THERMAL_EXPANSION` | `PID,LCID,MULT,LCIDY,MULTY,LCIDZ,MULTZ`. Expansion in K⁻¹ may be constant or piecewise linear in temperature. Missing Y and Z pairs inherit the first coefficient. Directions are global. |
| `*MAT_ADD_THERMAL_DEGRADATION` | OpenExplicit extension `PID,LCID_E,LCID_Y`. Positive elastic and nonnegative strength factors multiply the reference properties. Omit LCID_Y to reuse LCID_E. The [steel example](examples/m15_fire_column.k) provides illustrative reduction curves. |
| `*INITIAL_TEMPERATURE_NODE`, `*INITIAL_TEMPERATURE_SET` | `NID or NSID,TEMP,LOC`. Defaults to 293.15 K or the Johnson–Cook reference temperature. Initial temperatures define the stress-free thermal reference. |
| `*BOUNDARY_TEMPERATURE_NODE`, `*BOUNDARY_TEMPERATURE_SET` | `NID or NSID,LCID,CMULT,LOC`. An initial jump from the supplied initial value acts during the first step. |
| `*BOUNDARY_CONVECTION_SET` | `SSID,HLCID,HMULT,TLCID,TMULT` supplies the film coefficient in W/(m² K) and ambient temperature. |
| `*BOUNDARY_RADIATION_SET` | `SSID,TYPE,FLCID,FMULT,TLCID,TMULT` supplies effective emissivity (0–1) and radiative surroundings temperature. |
| `*LOAD_THERMAL_CONSTANT_NODE`, `*LOAD_THERMAL_VARIABLE_NODE` | `NID,power` or `NID,LCID,scale`. Positive power adds heat in W. |

The implementation solves transient conduction with constant HC and TC. ATYPE, PTYPE, GPT, T1–T4, LOC and radiation TYPE are retained as card metadata. They do not select other formulations, through-thickness layers or enclosure view factors.

### Heat balance and mechanical coupling

[Scalar integration](src/multiphysics/scalar_fem.hpp) uses eight Gauss points for a hex, a triangle rule times two axial points for a wedge and the constant gradient for a tet. Row-sum lumping gives $C_i=\int N_i\rho c_p\,dV$. The θ method solves for the increment with $C/\Delta t+\theta K$ and the residual of the previous field. θ=1 gives backward Euler and θ=0.5 gives Crank–Nicolson. The boundary integral uses $h(T-T_a)$ and $\epsilon\sigma(T^4-T_a^4)$ with $\sigma=5.670374419\times10^{-8}$ W/(m² K⁴). Newton iterations use the radiation tangent $4\epsilon\sigma T^3$ at each surface quadrature point.

The [solid update](src/common/coupled_solid.hpp) interpolates the cell-mean temperature and subtracts $\int_{T_n}^{T_{n+1}}\alpha_i(T)\,dT$ from each normal strain increment. The rate-based elastic, J2, K&C and CSCM updates use the reduced elastic properties and the applicable strength factors. The residual modal tangent uses the same temperature field. MAT_015 samples the nodal field for its homologous temperature and disables its separate adiabatic update. The finite-strain rubber, foam and brittle laws have no calibrated thermal expansion or strength model in this release.

After conduction and the stress return, each thermal solid distributes its accepted plastic work times FWORK/EQHEAT by nodal volume weights. A prescribed-temperature node exchanges its share with the thermostat. The next mechanical increment includes the temperature rise from this split source. Rejected Newton trials leave the committed thermal field and heat tally unchanged. Physical density controls heat capacity even with mechanical mass scaling.

### Saturated solids and drainage

| Keyword | Fields and behavior |
|---|---|
| `*CONTROL_PORE_FLUID` | `ATYPE,WTYPE,RHO_W,K_W,GRAV,SIGV0` activates pore pressure for SOLN 0 or 2. Defaults are 1000 kg/m³, 2.2 GPa and 9.81 m/s². ATYPE is metadata. Optional positive SIGV0 gives the reference vertical effective stress in Pa for diagnostics. |
| `*MAT_ADD_PERMEABILITY` | `PID,PERM_X,PERM_Y,PERM_Z,POROSITY,BIOT_ALPHA,VISC,KS`. WTYPE=0 uses hydraulic conductivity in m/s divided by water unit weight. WTYPE=1 uses intrinsic permeability in m² divided by viscosity (default 0.001 Pa s). Missing Y/Z use X. Explicit zeros block flow. BIOT_ALPHA defaults to 1. The optional last field is grain bulk modulus in Pa, zero for rigid grains. |
| `*INITIAL_PORE_PRESSURE_SET` | `NSID,P,HEAD`. The default excess pressure is zero. HEAD=1 converts metres of pressure head to Pa using water unit weight. |
| `*BOUNDARY_PORE_PRESSURE_SET` | `NSID,P` or `NSID,LCID,CMULT,HEAD`. Use `NSID,0` for drainage. Unspecified boundaries are impermeable. |

The skeleton stores effective Cauchy stress with tension positive. Soil yielding (MAT_005/173/193/025) uses that stress. The internal force includes the pressure load corresponding to $\sigma=\sigma'-\alpha_B p I$. The small-strain Biot projection uses cell-average pressure and the matching volumetric gradient. This field is independent of the ELFORM 13 volumetric projection. The lumped storage integrates $S_s=n/K_w+(\alpha_B-n)/K_s$ and must be positive.

The backward-Euler step solves $(S+\Delta t H)p_{n+1}=S p_n-G\Delta u$, with Darcy matrix $H$ and coupling $G$ from the reference volume. Explicit cycles use the drift increment and include $\alpha_B^2/S_s$ in the undrained longitudinal stiffness for the wave-speed bound. In implicit equilibrium each trial satisfies fluid balance. The [coupled tangent](src/implicit/biot_tangent.hpp) uses a symmetric augmented LDLᵀ solve or applies $K+G^T(S+\Delta t H)^{-1}G$ in PCG. The pressure equation models excess pressure, with no water inertia, cavitation or unsaturated flow. Very low permeability and nearly incompressible grains warrant time-step and mesh refinement checks for oscillatory pressure.

### Execution, output and verification

Mechanical-only runs retain their device view and allocate zero nodal scalar buffer bytes. Empty host containers still occupy descriptor space. See [M19 explicit CUDA coupling](#explicit-cuda-coupling) for the device-resident scalar updates, diffusion solves and output transfers.

* VTU/PVD point arrays are `temperature_k` and `pore_pressure_pa`. Thermal d3plot writes IT=1 with nodal temperatures between coordinates and velocities. Coordinates use physical displacement at 1×. Cell stress output remains the skeleton stress.
* `--db-dir` adds `thout.csv` and/or `poreout.csv` on the GLSTAT schedule. `--lsdyna-ascii-dir` adds `thout`. Temperature statistics include $\sum_i C_i T_i$ and cumulative plastic heat. Pore statistics include the minimum current-to-initial effective stress ratio, maximum $r_u=p/\sigma'_{v0}$ and a flag for $r_u\ge1$. The default denominator is the initial compressive Z stress projected by tributary volume. Without a positive reference, ratio and indicator columns are blank. The flag alone does not establish liquefaction.
* Use `--save-ckpt` and `--load-ckpt` for exact continuation. The optional v6 MPX1 record preserves nodal fields, accumulated heat, pending thermal strain input and reference stresses. A dry v6 record retains its earlier layout. The mechanical dynain format does not transfer these additional fields.

Run `ctest --test-dir build -R test_m15_multiphysics -V`. The [suite](tests/test_m15_multiphysics.cpp) registers alongside the previous tests for a total of 19 CPU tests or 20 including CUDA smoke. CPU FP64 checks include the following.

| Case | Check |
|---|---|
| Unit slab with a sine initial condition | Maximum error relative to the decaying amplitude was 0.3221% for backward Euler and 0.0791% for Crank–Nicolson. The step/Robin case uses the roots of $\lambda\cos\lambda+2\sin\lambda=0$. |
| 200 K temperature rise | Free axial extension and zero stress, or clamped stress $-E\alpha\Delta T$, under both implicit static and damped explicit loading. |
| Insulated two-cell bar | MAT_015 and MAT_024 plastic work, nodal heating, subsequent diffusion, thermal softening and total heat balance. |
| [Steel column](examples/m15_fire_column.k) | ISO-834-style heating followed by 10 mm compression and partial unloading. Hot and ambient reactions at that displacement are 1.23 and 3.63 MN. Residual first frequencies are 44.74 and 105.05 Hz. The comparison isolates material degradation by omitting expansion. |
| [Terzaghi column](examples/m15_terzaghi_consolidation.k) | $H=2$ m, 100 kPa surcharge, drained top and sealed base. The test adjusts conductivity for finite water compressibility to give $c_v=0.01$ m²/s. It compares base pressure and integrated consolidation at $T_v=0.05,0.2,0.5,1$ against the series measured from the drained surface. The final settlement approaches 20 mm. |
| Oblique impulse | Drained and sealed MAT_173 columns compared with dry material under the same load. Checks include pressure buildup, effective confinement, plastic strain and subsequent drainage. |

The tests also check both checkpoint precisions, M11 d3plot readback and conditional CUDA comparisons. The engineering examples are numerical regressions without a claim of experimental calibration.

## M14 finite strain and layered shells

Use the structural solver and consistent units. The direct-input subset below follows the card layouts in the [LS-DYNA material manual](https://lsdyna.ansys.com/wp-content/uploads/2025/04/LS-DYNA_Manual_Vol_II_R16.pdf) and [PART_COMPOSITE reference](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R13.pdf#page=3227). The equations, history fields and extensions here define OpenExplicit behavior. Leave EOSID zero for these materials.

### Deformation and stress

For Hex8, Tet4 and Wedge6, [the element kernel](src/common/mixed_solid.hpp) computes $F=I+\nabla_X u$ at each integration point. Here $J=\det F>0$, $\bar B=J^{-2/3}FF^T$, and $\bar\lambda_i$ are the square roots of its eigenvalues. M14 uses local dilatation and its work-conjugate gradients at every point, including on forms 2, 13 and 15. The M13 projected pressure options apply to the older rate-based materials. On an updated dynain mesh the incremental map is $F_{n+1}=(I-\Delta t L_{n+1})^{-1}F_n$ with the velocity gradient referred to the end configuration.

[Rubber](src/common/hyperelastic.hpp) has volumetric energy $K(J-1)^2/2$ per reference volume. The Cauchy stress is $\mathrm{dev}(T)/J+K(J-1)I$. No small-strain stress rate is integrated.

* MAT_027 uses $T=2(A\bar B-B\bar B^{-1})$, $G=2(A+B)$ and the specified $K=G(1+\nu)/[3(1-2\nu)]$. The effective linear elastic Poisson ratio computed from this $K,G$ pair differs from the PR input.
* MAT_077_O uses $T_i=\sum_p\mu_p\bar\lambda_i^{\alpha_p}$ in orthonormal principal directions, $G=\sum_p\mu_p\alpha_p/2$ and $K=2G(1+\nu)/[3(1-2\nu)]$. A row of moduli precedes the row of exponents. N=0 infers the active count. Specifying N=1…8 is an OpenExplicit extension. Curve fitting and viscoelastic branches are outside this subset.
* Use $-1<\nu<0.5$ and positive $G,K$. The reference wave speed is $\sqrt{(K+4G/3)/\rho_0}$. Large K reduces the stable explicit step. Verify time-step convergence for strongly stiffening materials.
* Shells use the corotating in-plane map, director curvature and transverse shear. The thickness stretch solves $\sigma_{33}=0$. The implicit rubber operator uses the analytic spatial elasticity tensor with the repeated-stretch limit, a separate geometric stiffness and plane-stress condensation on shells. Each nonlinear trial starts from the committed state.

### Crushing, recovery and cracking

The two [foam models](src/common/foam.hpp) read positive compression and stress magnitudes from LCID, starting at zero strain. Ordinates interpolate linearly and hold their endpoint values. E is the elastic modulus. The optional Kelvin viscosity is $\eta=\mathrm{DAMP}\,E V_0^{1/3}/c_p$.

* MAT_063 clamps the principal elastic trial to the compressive yield magnitude at $1-J$ and to TSC in tension. The permanent compaction tensor remains in the polar material frame. Unloading has zero Poisson coupling. An optional extra card containing one rate-scale LCID is an OpenExplicit extension.
* MAT_057 integrates the nominal loading curve over positive principal compressions $1-\lambda_i$ to obtain W. With peak $W_m$, unloading and reloading below the peak scale compression by $(W/W_m)^p$, where $p=\mathrm{SHAPE}(1-\mathrm{HU})/\mathrm{HU}$. This choice returns $W_m/(1+p)$ on a full undamped unload. HU=0 gives no recovery work and HU=1 is reversible. Omitted HU and SHAPE default to one. Tensile response is elastic up to TC. The principal nominal stresses are converted to Cauchy stresses using $\lambda_i/J$ with a tensile cap. The energy integral is exact for the rate-independent piecewise-linear loading and specified unloading law. Damped and rate-dependent cases use trapezoidal work.
* [MAT_096](src/common/brittle.hpp) uses polar strain $U-I$ and up to three fixed orthogonal crack planes in the material frame. An effective peak normal traction $t_m$ gives opening $w=V_0^{1/3}\max(t_m-f_n,0)/E$ and softening traction $f_n\exp(-f_n w/G_f)$. Its integral over opening is $G_f$. Reopening follows the degraded secant. Compressive closure restores normal stiffness without clearing the tensile peak. BETA specifies residual shear retention, FS optionally limits shear and FC enables a compressive J2 return. Reinforcing bars and directional reinforcement cards are outside this law.
* M12 evaluates the foam and crack return on both sides of each strain perturbation from a copy of the committed state. The symmetric part of the numerical spatial derivative enters LDL or PCG. Softening and contact can require smaller increments or displacement control. An indefinite stiffness can prevent convergence.

### Ply cards and failure

The [laminate](src/common/composite.hpp) is ordered from the negative to positive shell normal. Specify 1–16 rows of `MID,THICK,B` in `*PART_COMPOSITE`, or two plies per row using `MID1,T1,B1,0,MID2,T2,B2,0`. B is in degrees from the element material axis. The sum of thicknesses is h. Each ply uses its centroid $\zeta_k=2z_k/h$ relative to the midsurface and weight $2t_k/h$. Its intrinsic $t_k^3/12$ term contributes to bending. A single ply can also use an ordinary `*PART` and shell section.

```text
*MAT_054
MID,RO,EA,EB,0,PRBA
GAB,GBC,GCA
0
0,0,0,0,0,0,DFAILM,DFAILS
TFAIL,0,0,0,0,DFAILT,DFAILC
XC,XT,YC,YT,SC,CRIT,BETA
```

The three optional rows before the strength row may be omitted together. This implementation uses AOPT=0 and 2WAY=0. PRBA is the minor Poisson ratio, with $\nu_{ab}=\nu_{ba} E_a/E_b$. Strengths are positive magnitudes. Both faces of each ply are checked. Fiber tension uses $(\sigma_a/X_t)^2+\mathrm{BETA}(\tau_{ab}/S_c)^2$, and compression uses $-\sigma_a/X_c$. MAT_054 uses Chang–Chang transverse tension and compression. MAT_055 retains the separate fiber modes and uses the Tsai–Wu matrix surface $\sigma_b(\sigma_b+Y_c-Y_t)/(Y_cY_t)+(\tau_{ab}/S_c)^2$. CRIT=54 or 55 overrides the keyword choice.

Matrix or in-plane shear failure removes transverse and in-plane shear stiffness. Fiber failure removes the ply. Optional DFAILT, DFAILC, DFAILM and DFAILS are strain deletion thresholds, with DFAILS applied to tensor shear strain. Positive TFAIL up to 0.1 compares against the element stable time step, larger values compare against the ratio to its initial value. A shell erodes when its last ply fails. The implicit section tangent freezes the current ply failure flags for its stiffness columns.

### M14 history and verification

These field counts are per point in [HistoryPool](src/common/history_pool.hpp). The layout descriptor is still nine integers, with the same ordering for existing widths. No legacy element or shell history record grows. Models using only pre-M13 laws and no independent EOS allocate neither values nor offsets.

| Material | Fields | Contents |
|---|---:|---|
| MAT_027, MAT_077_O | 9 | Row-major F in solid or corotating shell coordinates |
| MAT_063 | 15 | F and six compaction components |
| MAT_057 | 15 | F, peak potential, recoverable energy, dissipated work and three principal compressions |
| MAT_096 | 27 | F, nine crack basis components, three tensile maxima, six plastic strain components |
| MAT_054, MAT_055 | 17 | Four fiber/matrix flags, three material strains, shear flag, five shell stresses, ply deletion flag, three curvatures |

Use `cfg.extended().rubber`, `.foam` or `.brittle` for solids and `model.shell_rubber` or `model.laminates` for shells. Access a ply with `shell_point(model,state,e,k)` for all 16 possible layers. Checkpoint v6 carries the history in EXT1. OpenExplicit dynain stores the above point fields with the solid stress or after five shell backstress fields. The original solid reference volume and the laminate reference time step use OpenExplicit comments. These ASCII conventions support stage transfer between OpenExplicit runs. Use binary checkpoints for exact continuation. VTU uses physical coordinates at 1×. The scalar channel reports compaction for MAT_063, worst tensile stiffness loss per point for MAT_096 and a failed-ply indicator for laminates. The d3plot shell record includes layer stresses and integrated resultants. Full point history is available in checkpoints and dynain.

Run `ctest --test-dir build -R test_m14_hyper_foam_composite -V`. The [suite](tests/test_m14_hyper_foam_composite.cpp) covers both precisions and conditionally compares CUDA when a device is available. At v1.7.0 the project registered 18 CPU tests and 19 with CUDA.

* The rubber sweep checks $\lambda=0.6$ to 2.0. At prescribed $J=1$ the pressure-independent axial traction $\sigma_{11}-\sigma_{22}$ equals the incompressible uniaxial solution $s(\lambda)$. With free sides, $3KJ(J-1)=s(\lambda/J^{1/3})$ and $\sigma_{11}=s(\lambda/J^{1/3})/J$. The explicit patch prescribes the analytically computed transverse stretch and checks both transverse tractions. The implicit patch solves for that stretch with free transverse degrees of freedom. At PR=0.495 and stretch 2 the finite-K predictions for the test cards are 2.8773 and 4.7737 MPa versus 2.9750 and 4.9371 MPa in the strictly incompressible limit. The differences of 3.28% and 3.31% exceed 1.5%. The free-side test also checks the 1.5% incompressible tolerance at PR=0.4995.
* The [bearing](examples/m14_lrb_rubber.k) has two 25 mm rubber layers, a 4 mm steel shim and a 40 mm square MAT_024 lead core. The cap shortens the bearing by 0.1 mm, holds the shortening and cycles through ±10 mm. Both faces of the shim follow half the cap displacement horizontally. The measured generalized reaction includes half of both guide reactions. On AppleClang CPU, implicit and explicit work were approximately 371.58 and 371.65 J and secant stiffness was 1.710 MN/m. Full integration eliminates hourglass modes. The dissipation comes from the lead core. Rubber alone is conservative.
* The [impact deck](examples/m14_cfrp_impact.k) uses a guided 150 m/s striker, clamped edges and a 0/90/90/0 plate. The tests check loss of transverse stress, partial failure and full-ply erosion for both criteria. The cylindrical bending test measures $D_{11}$ with prescribed rotations and independently with applied couples. When $D_{16}$ couples bending and twisting, a second unit-load solution determines the side reactions needed to suppress twist. For the 4 mm plates, quadrilateral and triangular shells give 724.83, 640.94 and 229.35 N m for the unidirectional, symmetric cross-ply and symmetric angle-ply layups. These agree with classical lamination theory to within 0.001% on the AppleClang CPU build. Other cases check foam loading and unloading to 50% compression, crack energy and closure, and byte-for-byte continuation of rubber and impact checkpoints.

The [M21 regressions](#m21-r12-regression-and-metal-v2) compare bearing energies and striker motion with R12. These small models have no experimental calibration.

## M13 materials and equations of state

Use the structural solver (`--deck` or `StructuralModel<T>`). The two [examples](examples/) use m, kg, s, Pa and K. Stress is positive in tension, pressure is positive in compression, $p=-\mathrm{tr}(\sigma)/3$, $J_2=\mathbf{s}:\mathbf{s}/2$ and $q=\sqrt{3J_2}$. Material angles are in radians.

`*PART` takes `PID,SECID,MID,EOSID,HGID`. Blank or zero EOSID selects the material's volumetric law. A positive value references a unique EOS card, including a card defined later in the file. Two parts sharing a MID can use different pressure laws. The reader and `--check-deck` reject missing references, duplicate IDs, invalid constants and inconsistent table lengths.

The [solid update](src/common/material_dispatch.hpp) uses ordinary functions and tagged parameters on CPU and CUDA. It rotates the old stress, returns the deviatoric stress, computes EOS pressure and recombines $\sigma=\mathbf{s}-p\mathbf{I}$ before testing fracture, spall and [erosion](src/common/failure.hpp). Pressure-sensitive soil updates iterate from the same committed state when EOS pressure depends on plastic work. Existing K&C and CSCM returns retain their internal pressure dependence when an independent EOS replaces the mean stress. Leave EOSID blank for their original calibrated volumetric response.

### Johnson–Cook metal

`*MAT_015` and `*MAT_JOHNSON_COOK` accept the following cards. The last two supply heating, spall and fracture data.

```text
MID,RO,G,E,PR,DTF,VP,RATEOP
A,B,N,C,M,TM,TR,EPSO
CP,PC,SPALL,IT,D1,D2,D3,D4
D5,C2/P,EROD,EFMIN,NUMINT,K,EPS1
```

With EOSID and positive G, the solver derives elastic constants from G and the reference EOS bulk modulus. Otherwise supply E and PR, giving $K=E/[3(1-2\nu)]$. Defaults are EPSO=1, TR=293, EFMIN=1e−6 and TM=1800 when M=0. For M>0 supply TM greater than TR. The supported rate option has VP=RATEOP=C2/P=0. Nonzero alternatives are rejected. DTF, IT, EROD, NUMINT, K and EPS1 have no effect in this implementation.

The [return mapping](src/common/johnson_cook.hpp) uses a bracketed Newton solve for the equivalent plastic strain increment $d$. For a solid, $q_{trial}-3Gd=Y$. Define $r=\ln\max(1,d/(\Delta t\,\mathrm{EPSO}))$ and $T^*=\mathrm{clamp}((T-T_r)/(T_m-T_r),0,1)$. The flow stress is

$$Y=[A+B(\bar\varepsilon_p+d)^n](1+Cr)[1-(T^*)^m].$$

M=0 disables thermal softening. Outside the [coupled thermal domain](#m15-solid-multiphysics) the solve uses the committed temperature. For CP>0 in this adiabatic mode the accepted update adds $0.9qd/(\rho C_p)$ to the temperature once. Any nonzero D coefficient enables fracture. With $\eta=\mathrm{clamp}(-p/\max(q,1\,\mathrm{Pa}),-1.5,3)$, the accumulated damage increment uses the updated temperature,

$$\Delta D=\frac{d}{\max(\mathrm{EFMIN},(D_1+D_2\exp(D_3\eta))(1+D_4r)(1+D_5T^*))}.$$

D≥1 fails the point. With SPALL active and PC<0, p<PC also fails the point and sets D to at least one. The independent `*MAT_ADD_EROSION` card can trigger deletion without fracture coefficients. Solid deletion defaults to the first failed point. In shells and beams a failed layer or fiber stops carrying stress. Section deletion requires all points to fail unless an active erosion card supplies NUMFIP.

Shell ELFORM 2 and 4 enforce plane stress. Beam ELFORM 1, 2 and 3 use the section's axial and shear components. Each section point solves the reduced yield equation with distinct normal and shear denominators. For a Johnson–Cook section an EOS reference can supply the elastic moduli. Independent volume and energy evolution applies to solids only.

### Independent solid EOS

The [EOS engine](src/common/eos.hpp) accepts these names and their numeric aliases. Slashes separate cards. V0 defaults to 1 and E0 to 0.

| Keyword | Fields |
|---|---|
| `*EOS_LINEAR_POLYNOMIAL`, `*EOS_001`, `*EOS_1` | `EOSID,C0,C1,C2,C3,C4,C5,C6 / E0,V0` |
| `*EOS_GRUNEISEN`, `*EOS_004`, `*EOS_4` | `EOSID,C,S1,S2,S3,GAMAO,A,E0 / V0` |
| `*EOS_TABULATED_COMPACTION`, `*EOS_008`, `*EOS_8` | `EOSID,GAMA,E0,V0 / EV1…EV10 / C1…C10 / T1…T10 / K1…K10` |

Let $J$ be the current to initial element volume ratio, $V=V_0J$, $\mu=1/V-1$ and $p=p_c+A(\mu)E$. With $\Delta V=V^{n+1}-V^n$, the local energy per reference volume follows the M13 update

$$ E^{n+1}=\frac{E^n-\tfrac12 p^n\Delta V+\Delta W_{dev}}{1+\tfrac12 A(\mu)\Delta V}. $$

The numerator includes irreversible deviatoric work, $qd(V^n+V^{n+1})/2$ for Johnson–Cook. The solver rejects nonpositive volume or energy denominator. Global internal energy comes from integrated stress work, including recoverable work. The EOS energy slot alone cannot be used to check global energy conservation.

* **Linear polynomial.** $p_c=C_0+C_1\mu+C_2\mu^2+C_3\mu^3$ and $A=C_4+C_5\mu+C_6\mu^2$. In tension only the C2 and C6 terms drop out.
* **Grüneisen.** Set $b=\rho_0 C^2$, $x=\mu/(1+\mu)$, $a$ equal to input field A and $A(\mu)=\gamma_0+a\mu$. In compression use $d_s=\max(0.05,1-\mu[(S_1-1)+S_2x+S_3x^2])$ and $p_c=b\mu[1+(1-\gamma_0/2)\mu-a\mu^2/2]/d_s^2$. In tension $p_c=b\mu$. The CFL estimate uses $K_{eff}=\max(b,(1+\mu)\partial p/\partial\mu)$ at fixed E, including the derivative of the guarded branch.
* **Tabulated compaction.** Supply 2–10 matching entries per row, starting at EV=0 and extending to negative log volumes. Reverse order is accepted. Let $e=\ln V$ and $e_m$ be the most compressive value reached. New loading follows $C(e)+\gamma T(e)E$. Unloading and reloading use $C(e_m)+\gamma T(e_m)E-K(e_m)(e-e_m)$ with a zero tensile cutoff until the loading curve is reached again. Interpolation is piecewise linear.

### Geotechnical solids

[Four soil models](src/common/geotech.hpp) support Hex8, Tet4 and Wedge6. Use consistent stress units throughout, including the pressure table and cohesion. Supply $G>0$, $-1<\nu<0.5$ where applicable.

| Keyword | Fields in card order |
|---|---|
| `*MAT_005`, `*MAT_SOIL_AND_FOAM` | `MID,RO,G,KUN,A0,A1,A2,PC / VCR,REF,LCUR / EPS1…EPS10 / P1…P10` |
| `*MAT_173`, `*MAT_MOHR_COULOMB` | `MID,RO,G,PR,,PHI,CVAL,PSI / TVAL,ET` |
| `*MAT_193`, `*MAT_DRUCKER_PRAGER` | `MID,RO,G,PR,,PHIC,CVAL,PSI` |
| `*MAT_025`, `*MAT_GEOLOGIC_CAP_MODEL` | `MID,RO,BULK,G,ALPHA,THETA,GAMMA,BETA / R,D,W,X0,C,NPLOT / TOFF` |

**Soil and Foam.** Supply 2–10 points inline or by LCUR. Either consistent sign of compressive strain is accepted. The solver interpolates nonnegative pressures against absolute table strain. For VCR=0 the maximum of $-\ln J$ anchors the unloading/reloading line of slope KUN. VCR=1 follows the loading curve in compression. PC≤0 bounds the tensile pressure. The deviatoric return enforces $J_2\le\max(0,A_0+A_1p+A_2p^2)$. REF is reserved.

**Mohr–Coulomb.** Ordered principal stresses satisfy $\sigma_1\ge\sigma_2\ge\sigma_3$. The yield function is $(\sigma_1-\sigma_3)+(\sigma_1+\sigma_3)\sin\varphi-2c\cos\varphi$. The flow direction uses $\psi$. The return selects the main plane, either repeated-principal-stress edge or the tensile apex $c\cot\varphi$, then rotates back to global axes. Optional TVAL adds a maximum-principal-stress cutoff. A blank TVAL leaves the natural apex. A complete eight-zero R12 Card 2 also preserves that default and may be followed by the default Card 3 (`0,0,0,0,0,0,0,1`). A compact `0,0` still sets TVAL to zero. ET is the cohesion slope against equivalent plastic strain.

**Drucker–Prager convention.** For this MAT_193 subset the pressure argument is the mean compressive stress. The input angle PHIC is $\varphi$. The smooth return and the apex use

$$\sqrt{J_2}-\alpha_\varphi p-k_c\le0,\qquad
\alpha_\varphi=\frac{2\sin\varphi}{\sqrt3(3-\sin\varphi)},\qquad
k_c=\frac{6c\cos\varphi}{\sqrt3(3-\sin\varphi)}.$$

Replace $\varphi$ by $\psi$ in the dilation coefficient. Under positive lateral confinement $\sigma_c$, the axial stress difference at yield is $(\alpha_\varphi\sigma_c+k_c)/(1/\sqrt3-\alpha_\varphi/3)$. A convention using the compressive first invariant $I_1=3p$ requires dividing the coefficient of $p$ by three. Check this convention when transferring parameters between codes.

**Geologic Cap.** With $I_1=3p$, $F_e(i)=\alpha-\gamma\exp(-\beta i)+\theta i$, $L=\max(\kappa,0)$ and $X=\kappa+R F_e(\kappa)$, the cap radius beyond L is $\sqrt{\max(0,(X-L)^2-(I_1-L)^2)}/R$. Initialization solves $X(\kappa_0)=X_0$. The return treats the tension cutoff $I_1=-\mathrm{TOFF}$ (default zero), shear envelope, shoulder and cap separately. A safeguarded scalar Newton solve on the hardening cap uses $\varepsilon_v^p=W[1-\exp(-D(X-X_0))]$ with compaction positive. C and NPLOT are metadata.

M12 implicit and modal assembly use a symmetric elastic predictor for the five new laws, with the current EOS bulk modulus where active. Plastic flow and damage are evaluated in the stress update. This choice preserves a positive material stiffness for non-associated flow and thermal softening. It does not provide a consistent plastic Jacobian or guarantee convergence under arbitrary loads.

### History, restart and output

[`HistoryPool<T>`](src/common/history_pool.hpp) groups points of equal width in dense columns. The element offset selects the first point, and the column stride selects the field. In a mixed model an unused offset is −1. In a legacy-only model both vectors are empty with zero capacity. The CUDA path maps the values to one device buffer and the offsets to a separate index buffer only when needed.

| Point | Fields in storage order |
|---|---|
| MAT_015 | equivalent plastic strain, D, T, plastic strain rate, maximum triaxiality |
| MAT_005 | maximum compressive volumetric strain, equivalent plastic strain |
| MAT_173, MAT_193 | equivalent plastic strain, plastic volume strain (dilation positive) |
| MAT_025 | κ, equivalent plastic strain, plastic volume strain (compaction positive) |
| Independent solid EOS | E, minimum log volume, previous V, appended after the strength fields |

In C++ use `cfg.extended().jc`, `.geo` or `.eos` for optional parameters. Read a field with `state.ext_value(element, ip, field)`. The zero-based global order is solids, beams, shells. The original `State<double>`, `Material<double>`, `BeamElement<double>` and `ShellElement<double>` sizes on AppleClang arm64 remain 504, 280, 1024 and 152 bytes. Host containers have fixed descriptor costs. The pool eliminates per-element and per-point extensions on legacy models. The host selects a separate kernel instantiation for legacy phases, so they skip the extension pointers as well as the history buffers.

* Structural checkpoint v6 appends a checked `EXT1` block only for nonempty history. Offsets and strides are reconstructed from the model. Existing v5 and v6 files without this block remain readable with their original models.
* In `*INITIAL_STRESS_SOLID`, add the field counts above to the native NHISV count (0, 5 for J2, 8 for K&C or 28 for CSCM). For example, a Johnson–Cook solid with EOS has NHISV=8 and IVEFLG=0. K&C uses IVEFLG=1. Johnson–Cook axial beams use NHISV=7, fibers and shell layers use 10. These extensions are an OpenExplicit dynain convention. ASCII stage transfer has finite precision. Use binary checkpoints for exact continuation.
* VTU `damage_or_epsp` and the solid d3plot `EffPlastStrn` channel carry peak D for Johnson–Cook with fracture or spall enabled, otherwise effective plastic strain for the new models. Shell d3plot records use layer values. Beam d3plot records report section resultants. Coordinates use physical displacement at 1×. CLI JSON reports `ext_history_bytes`, `max_solid_epsp` and Johnson–Cook extrema for models with extended history. Single-material decks also report `eos_model`.

### M13 verification

Run `ctest --test-dir build -R test_m13_eos_jc_geotech -V`. The [test executable](tests/test_m13_eos_jc_geotech.cpp) runs the examples and a programmatically constructed perforation case. Local AppleClang Release CPU measurements are shown below. The [M21 regressions](#m21-r12-regression-and-metal-v2) compare selected Taylor and pile–soil results with R12. Neither set of checks establishes mesh convergence or agreement with experiments.

| Quantity | FP64 | FP32 | Acceptance |
|---|---:|---:|---|
| Taylor final length / initial length | 0.660162 | 0.660162 | 0.65–0.85 |
| Taylor foot radius / initial radius | 1.61128 | 1.61128 | 1.35–2.00 |
| Taylor peak temperature rise | 103.67 K | 103.67 K | >100 K |
| Taylor peak plastic strain | 1.02721 | 1.02720 | >0 |
| Taylor maximum sampled energy drift | 0.018274% | 0.018283% | <2% |
| Plate peak D / deleted cells | 1.15531 / 88 | 1.15531 / 88 | D≥1, through-hole |
| Striker speed at 6 μs | 525.768 m/s | 525.768 m/s | between 0 and 700 m/s |
| Pile gravity settlement | 11.873 μm | 11.873 μm | >0, 4 implicit steps |
| Side boundary energy absorbed | 147.943 J | 147.943 J | >0 |
| Peak soil plastic strain increment | 0.00517572 | 0.00517571 | >0 |
| Pile head rotation estimate | 0.00161662 rad | 0.00161663 rad | magnitude >1e−5 rad |

* [Taylor impact](examples/m13_taylor_jc.k) uses a quarter OFHC copper rod (32.4 mm long, 3.2 mm radius), 528 reduced-integration bricks and 190 m/s impact speed. The wall face starts at rest with zero normal displacement and free radial slip. Length and foot radius are measured at 80 μs. The energy check samples kinetic, internal and hourglass energy every 50 steps and at termination. Final kinetic energy must fall below 1% of its initial value.
* [Plate perforation](tests/m13_engineering_cases.hpp) uses a clamped 12 × 12 × 1 mm steel plate with 12 × 12 × 3 fully integrated bricks, a guided 3 × 3 × 10 mm rigid steel striker and eroding two-pass contact. The damage parameters are (0.05, 3.44, −2.12, 0.002, 0.61). Every deleted cell must have failed by D, and the central 2 × 2 mm area must open through all three layers.
* [Pile and soil](examples/m13_geotech_ssi.k) uses a shared-node equivalent elastic RC pile and Mohr–Coulomb soil. Gravity ramps to 9.81 m/s² by 10 ms. An explicit lateral pressure pulse peaks at 1 MPa at 10.5 ms and ends at 15 ms. At 30 ms the test computes absorbed energy as gravity work minus net external work on the side nodes and estimates bending from differential pile-head settlement.
* Copper Grüneisen at μ=0.05, 0.15 and −0.02, the polynomial branches and tabulated compaction loops use a 1e−12 scaled tolerance. [Soil tests](tests/m13_geotech_cases.hpp) hold lateral confinement at 50, 100 and 200 kPa for Mohr–Coulomb and 50 and 150 kPa for Drucker–Prager. Peak error tolerances are 1e−10 in FP64 and 1e−5 in FP32. They also check dilation, principal stress edges, foam shear and permanent compaction, and cap hardening.
* A [65-cell mixed mesh](tests/m13_mixed_solids.hpp) covers five formulations and thirteen material/EOS combinations. One and three CPU threads must produce identical extended histories. [Section checks](tests/m13_sections.hpp) cover all five beam and shell formulations. Johnson–Cook with EOS and Geologic Cap each require byte-identical checkpoints after a split run, ASCII history transfer within formatting precision and VTU/d3plot readback at physical scale.

A host-side allocation comparison against M12 (`45625b4`) used 2³ and 16³ single-material Hex8 meshes for Elastic, J2, K&C and CSCM in both precisions. The combined sizes of the model, workspace and their live heap requests fell by 704 bytes per case after removal of duplicate concrete tables. The sum of the mapped array sizes and the device view fell by 976 bytes for Elastic/J2, 376 bytes for K&C and 632 bytes for CSCM. These byte counts exclude allocator overhead, kernel resources and any driver allocations.

At v1.5.0 the CPU suite had 17 tests and CUDA builds registered 18 including the device smoke test. M13 was verified with **0 warnings** across macOS AppleClang Release (`17/17` CTest + ASan/UBSan), Ubuntu `g++ 13.3` (`-Wall -Wextra -Wpedantic -Werror`), and `dell-4080` (Windows MSVC 14.38 `/W4` + NVCC 12.1 `sm_89`, NVIDIA RTX 4080): on the RTX 4080, CUDA `FP64` and `FP32` reproduced CPU `FP64`/`FP32` to 6 significant digits across Taylor impact (`L/L0=0.660162`, `R/R0=1.61128`, `dT=103.67 K`), eroding plate perforation (`88` eroded cells, residual `525.768 m/s`), and pile–soil SSI (`NRB=147.943 J`, `soil epsp=0.00517572`).

## M12 implicit analysis and phase transfer

The structural API takes an [ImplicitConfig](src/common/unified_state.hpp) in `model.implicit`. Use `enabled=true` and `imflag=1` for an implicit run. Deck parsing sets both from the general card. An explicit model can request a final modal analysis by setting `post_modal` alone. The CLI examples use SI, double precision and one thread by default.

```sh
./build/openexplicit --deck examples/m12_static.k --implicit-solver auto \
  --db-dir out/static --db-dt 0.25 --d3plot out/static/d3plot --json out/static.json
./build/openexplicit --deck examples/m12_modal.k --eigout out/eigout \
  --d3eigv out/d3eigv --json out/modal.json
./build/openexplicit --deck examples/m12_switch.k --post-modal 2 \
  --eigout out/post/eigout --d3eigv out/post/d3eigv --json out/post.json
```

### Implicit cards

Each row gives the first card in field order. The preflight recognizes these six keywords. Additional records and the method selectors listed below are outside the implemented options.

| Keyword | Fields | Behavior |
|---|---|---|
| `*CONTROL_IMPLICIT_GENERAL` | `IMFLAG,DT0,IFORM,NSBS,IGS,CNSTN,FORM` | 0 explicit, 1 implicit, 2 switch by curve 2, negative switch by curve ID −IMFLAG. DT0 sets the first implicit step. IFORM=1 uses linear geometry, 2 nonlinear. IGS controls initial-stress stiffness in nonlinear equilibrium and prestressed modes. |
| `*CONTROL_IMPLICIT_AUTO` | `IAUTO,ITEOPT,ITEWIN,DTMIN,DTMAX,DTEXP,KFAIL,KCYCLE` | IAUTO=0 fixed. With 1 the default target is 11 iterations with a window of 5. Fast convergence grows the step by 1.5, slow convergence halves it. Up to five halvings retry a failed increment within the specified bounds. |
| `*CONTROL_IMPLICIT_SOLUTION` | `NSOLVR,ILIMIT,MAXREF,DCTOL,ECTOL,RCTOL,LSTOL,ABSTOL` | 1 linear, 2 Newton, 12 BFGS (default), [6 and 9 for arc length](#proportional-static-continuation). Defaults are 40 iterations, 15 tangent formations, relative displacement, energy and force tolerances of 0.001, 0.01 and 0.01, secant tolerance 0.9 and zero absolute force tolerance. |
| `*CONTROL_IMPLICIT_DYNAMICS` | `IMASS,GAMMA,BETA,TDYBIR,TDYDTH,TDYBUR,IRATE,ALPHA` | 0 static, 1 dynamic. Newmark defaults to γ=0.5 and β=0.25. For −0.3 ≤ α < 0, omitted values become γ=0.5−α and β=(1−α)²/4. Birth and death delimit the dynamic interval. |
| `*CONTROL_IMPLICIT_EIGENVALUE` | `NEIG,CENTER,LFLAG,LFTEND,RFLAG,RHTEND,EIGMTH,SHFSCL` | With IMFLAG=1 request NEIG modes near CENTER in Hz. Nonzero LFLAG and RFLAG enable the lower and upper frequency bounds. A loaded model with end time greater than DT0 first equilibrates the preload. |
| `*CONTROL_IMPLICIT_BUCKLE` | `NMODE,BCKMTH` | With IMFLAG=1 request NMODE positive multipliers of the end-time reference load. Select one of buckling and vibration per run. |

NSBS, CNSTN, FORM, DTEXP, KFAIL, KCYCLE, TDYBUR, IRATE, EIGMTH, SHFSCL and BCKMTH are stored for inspection. They do not select alternate algorithms. The material cards govern strain-rate effects. Set an explicit DT0 for predictable implicit spacing. With DT0 omitted the solver uses a positive fixed time step or the remaining analysis duration. Switch curves use physical time even with a cumulative `--steps N` target. An implicit increment or an explicit cycle clipped at a crossing counts as one step. Express a load release with a separate load curve. The [switch example](examples/m12_switch.k) places the 0.5 crossing at 10 ms with the full preload still applied.

### Equilibrium, matrices and normalization

* [DOF mapping](src/implicit/dof_map.hpp) gives translations to solids, trusses, cables and discrete nodes. Bending beams and shells add rotations. Shared nodes use the same translation slots. Rigid members follow six generalized coordinates and a quaternion. Prescribed increments enter the trial state before free-row projection. Applied node and segment forces, body acceleration and imposed motion are evaluated at the step endpoint.
* [Assembly](src/implicit/tangent_assembly.hpp) uses the common constitutive return maps and midpoint spatial gradients. The force integrates the trial Cauchy stress on the current geometry. Hex8 form 2 uses eight deviatoric points with center dilatation on both sides of the stiffness operator. Form 1 includes the projected stiffness hourglass modes. Tet4 form 13 projects dilatation in separate material patches. The solid J2 tangent differentiates radial return at the evaluated rate factor and the active hardening slope. The K&C post-peak envelope and irreversible CSCM tensile/compressive damage scale the elastic tangent. A small positive floor applies to retained material. Eroded elements supply no stiffness.
* Shell and beam forces use the shared element operators. Yielding fibers and shell layers use local directional differences. CBIS uses a penalty based on reinforcement stiffness. Contact uses a symmetric active normal tangent with frozen projection and normal, including tied directions for tied contacts. The method omits a full friction and follower-load Jacobian. Check equilibrium and step sensitivity when contact sets or damage change rapidly.
* [Newton and BFGS](src/implicit/nonlinear_implicit.hpp) evaluate each trial from the last converged histories. BFGS applies inverse secant updates with a backtracking line search. Convergence checks use displacement correction divided by displacement, absolute incremental residual work divided by initial work, and residual force divided by the maximum of applied force norm, resisting force norm and one. HHT uses the weighted end and start net forces with mass damping. The effective tangent is `(1+α)(K + γC/(βΔt)) + M/(βΔt²)`. Lumped mass is the default. The API can select `consistent_mass=true`.
* The default linear solver uses sparse symmetric LDLᵀ with minimum-degree ordering, symbolic reach and small-pivot perturbation plus refinement. Above 18,000 free DOFs, translational systems use PCG with block Jacobi and a two-level unsmoothed aggregation correction. Automatic selection returns to LDLᵀ on detected nonpositive curvature. `--implicit-solver ldl|pcg` overrides equilibrium solves. Shifted and buckling factorizations always use LDLᵀ. With `--backend cuda` the PCG matrix stays on the device in CSR or 3×3 BSR form. CUDA computes the matrix product and curvature reduction. Assembly, vector updates, preconditioning, direct solves and eigenanalysis run on the host.
* [Block shift-invert Lanczos](src/implicit/eigen_solver.hpp) uses repeated orthogonalization, a small symmetric Ritz solve and thick restarts. Vibration uses `(K−σM)⁻¹M` and unit modal mass. Translation and rotation participation factors are `φᵀ M R`, with rotations about the deck origin. Their squares give effective masses. Buckling solves a linear reference step and then uses `K⁻¹(−Kg)` in the elastic energy inner product. Modes have unit elastic norm and positive load factors.

### Files, restart and residual modes

The CLI writes `eigout`, `eigout.csv` and the binary `d3eigv` family for eigenanalysis. Override the two base paths with `--eigout PATH` and `--d3eigv PATH`. In C++ these paths are opt-in. `StructuralResult::modes` contains free-coordinate shapes. The ASCII file follows the R12 table columns and identifies OpenExplicit as producer. Binary frames use the M11 double-precision structural plot layout. Time is frequency in Hz or a buckling multiplier. Repeated times are valid for independent modes. Coordinates are `X0 + φ` at **1×** with zero transient fields. The shape normalization is mathematical and does not prescribe a physical vibration amplitude. Ordinary d3plot and VTU/PVD frames continue to store `X0 + u`.

A positive interval of the switch curve above 0.5 uses implicit integration. At or below 0.5 the solver uses explicit integration. Linear interpolation locates crossings inside curve segments. Switching passes nodal motion, stresses, all integration-point histories, erosion flags and contact histories in memory. A static equilibrium has zero velocities. Dynamic transitions carry velocities. On entering an explicit phase a zero-duration assembly rebuilds resisting forces and the CFL bound before the first half kick. The same streaming observer receives the transition frame once. Structural checkpoint **v6** adds phase, normalized load time, implicit step count, next step size, beam rotations and Newmark accelerations. The reader accepts v5 and retains the earlier compatibility checks. Use the binary checkpoint to preserve the clock across processes.

The following commands stop at the fourth implicit increment (10 ms), then resume through the explicit phase to cycle 145. The [restart package](#dynamic-transfer) starts a separate stage at time zero.

```sh
./build/openexplicit --deck examples/m12_switch.k --steps 4 --save-ckpt preload.bin
./build/openexplicit --deck examples/m12_switch.k --load-ckpt preload.bin --steps 145 --json release.json
```

`--post-modal N` resets element histories in a separate reference state and compares its modes with those of the deformed, damaged tangent. Both calculations exclude geometric prestress and disconnected zero-stiffness rows. The final time state is preserved. The JSON summary contains `intact_frequencies_hz` and `damaged_frequencies_hz` in ascending order. With no `--json`, the default path is the eigout path plus `.json`. The reference uses the supplied mesh, so it cannot reconstruct an earlier undeformed mesh from an updated-geometry restart. Modes are sorted independently. Check mode shapes before interpreting frequency changes across crossings.

### M12 verification

[CTest](tests/test_m12_implicit_modal_state.cpp) embeds R12.1-190 double-precision reference data. The 1 m cantilever has a 0.1 m square section, 99 nodes and 40 form-2 solids, with nine clamped nodes and nine equally loaded tip nodes. The buckling model uses 64 solids over 2 m. The following measurements use AppleClang Release, CPU FP64. The three-stage impact and switch checks are physical consistency tests. They do not rely on R12 post-release amplitudes.

| Observable | R12 DP | OpenExplicit |
|---|---:|---:|
| Elastic tip (mm), internal energy (J) | −2.755058, 24.7983 | −2.75506, 24.7982 |
| MAT_024 tip at 72 kN (mm) | −11.03858 | −11.0388 |
| MAT_024 tip at 135 kN, x and z (m), BFGS | −0.063294, −0.337732 | −0.0630124, −0.336685 |
| Newmark min, max, end (mm), 0.5 ms step and 2 ms output | −1.905546, 1.798077, −1.747391 | −1.92358, 1.81400, −1.76220 |
| Ten modes (Hz), ×2 denotes a repeated pair | 92.4704 ×2, 549.6281 ×2, 638.3242, 1266.416, 1437.357 ×2, 1899.255, 2590.155 | All ten within 0.001% |
| Four buckling multipliers | 17.40913 ×2, 155.6668 ×2 | 17.40589 ×2, 155.53076 ×2 |

The undamped release reached +2.63031 mm with a maximum total-energy drift of 0.0024%. A separate 30 MPa CSCM case applies axial gravity, then a transverse triangular 90 kN pulse over 0.4 ms. The first mode changed from 61.43 to 29.10 Hz. These are mesh- and loading-specific checks. Tests also check the 6×6 J2 tangent against central differences for mixed, isotropic and tabulated hardening at a fixed rate. A piecewise linear spring exercises step rejection, cutback and the lower step bound. Further checks cover mass normalization, native reader round trips, mixed-domain theory, restart and CUDA PCG parity. On `dell-4080` (NVIDIA RTX 4080, MSVC 14.38 `/W4`, NVCC 12.1 `sm_89`, **0 warnings**), `test_m12_implicit_modal_state` passed both CPU and CUDA PCG trajectories, and **ParaView 6.2.0 (`vtkLSDynaReader`)** opened the generated `d3eigv` directly (`RC=0`, `10` modes, `f1=92.4704 Hz`, `f10=2590.1553 Hz`, `99` points, `40` cells).

## M11 native output and dynamic restart

Use a fresh working directory for each run. Plot and history outputs can share a directory. Existing files at the requested destinations are replaced.

```sh
./build/openexplicit --deck examples/m9_impact.k --steps 150 \
  --d3plot out/d3plot --d3plot-prec sp --d3plot-max-mb 1024 \
  --binout out/binout0000 --lsdyna-ascii-dir out --db-dir out/csv \
  --pvd out/impact.pvd --vtu out/final.vtu --save-restart-deck out/stage \
  --ipc-jsonl out/status.jsonl --control-file out/control
./build/openexplicit --deck out/stage/continue_in_lsdyna.k --steps 5
```

### Plot family and histories

The [plot writer](src/io/d3plot_writer.hpp) writes geometry to the base file, then whole states to `01`, `02`, … in time order. Each file ends with −999999 and padding to 512 words. Geometry and one state are indivisible, so either can exceed a small volume threshold. Surplus members of a previous recognized family are moved aside on close. Use `--d3plot-prec sp` (default, I4R4) or `dp` (I8R8) independently of solver precision. The volume cap is `--d3plot-max-mb N` in MiB (default 1024). The [sampling rules](#sampling) apply to PVD and d3plot together. The CUDA writer requests the fields for a due frame or history plus a full state for restart, switch handling or return to the caller.

- The 64-word little-endian structural header uses NDIM=4, ICODE=6, IU=IV=IA=1 and MDLOPT=2. NARBS carries the external node, element and part IDs. Indexed connectivity uses the cell-bearing parts. Isolated point masses still contribute to global energy.
- Coordinates include the Y origin and are physical `X0 + u` at **1×**. Display them directly. Rigid points follow body translation and rotation. Structural nodal acceleration uses the last completed velocity increment divided by its time step. The benchmark bar uses differences between samples.
- Global output contains KE, IE, total energy and mean velocity followed by part IE, KE, mean velocity, mass and hourglass energy. A solid has six stress components and plastic strain or concrete damage. Beams carry axial force, two shear forces and moments in local r, s, t order. Shells carry seven values per layer plus twelve resultant and thickness/energy slots. Deletion flags follow solid, shell, beam order. The reader accepts both live value 1 and positive R12 material numbers.
- Interpret named components carefully. The [database manual](https://ftp.lstc.com/anonymous/outgoing/lsprepost/d3plot_database_manual/ls-dyna_database_Jan2023.pdf#page=49) and [VTK beam labels](https://github.com/Kitware/VTK/blob/master/IO/LSDyna/vtkLSDynaReader.cxx#L1938-L1944) put the two bending moments before torsion. This writer uses the requested torsion-first order. Some VTK versions also label shell resultants differently and may show the repeated-node wedge as a degenerate brick.

The [LSDA implementation](src/io/binout_writer.hpp) uses the R12 eight-byte profile `08 08 08 01 01 01 00 00`, 64-bit lengths and offsets, directory and data records, and linked symbol tables. Each populated group has metadata and numbered states. ELOUT separates solid, beam and shell groups. The [ASCII writer](src/io/lsdyna_ascii_writer.hpp) produces `glstat`, `matsum`, `spcforc`, `rcforc`, `rbdout`, `nodout`, `secforc`, `elout` and a short `d3hsp` with the normal termination banner. These histories follow the same clocks and selections as the [CSV tables](#split-history-databases).

**Field limits.** RCFORC gives side forces. Contact moments, contact mass, tie diagnostics, optional ELOUT strains and other detailed R12 branches are outside this export. SECFORC moments use the positive-side mass centre. The area field is zero because the cut area is unavailable. Beam and shell angular displacement in NODOUT integrates sampled angular velocity by the trapezoidal rule. Do not interpret placeholders as measured zeroes.

```cpp
#include "io/d3plot_reader.hpp"
#include "io/binout_writer.hpp"

void inspect_output() {
    fhy::D3plotReader family("out/d3plot");
    auto first = family.read(0);  // zero-based, flat element blocks at file strides
    fhy::BinoutReader archive("out/binout0000");
    auto ke = archive.scalar("/glstat/d000001/kinetic_energy");
    auto ids = archive.read<int>("/matsum/metadata/ids");
    (void)first; (void)ke; (void)ids;
}
```

The [plot reader](src/io/d3plot_reader.hpp) indexes the structural I4R4 and I8R8 layouts with MDLOPT 0 or 2. It retains the source NV3D/NV1D/NV2D strides, including additional R12 fields. The LSDA reader exposes `symbols()`, `contains()`, `text()`, `scalar()` and typed `read<T>()`. Both readers seek to requested records. Unsupported layouts and incomplete records raise exceptions.

### Dynamic transfer

With `--deck`, `--save-restart-deck DIR` calls [write_structural_restart_package](src/common/dynain_io.hpp). The stage contains the following files.

| File | Contents |
|---|---|
| `base_model.k` | Topology, materials, boundary conditions, loading and controls. Relative `base_model_N.k` includes preserve nested local parameters. Superseded nodes, initial velocities, stress blocks and springback requests are removed. |
| `dynain` | Current external nodal coordinates (I8 + 3E16.8), erosion and solid, beam and shell stress histories. Axial beams use RULE=1, NPTS=1. Shell stations are sorted by ζ. |
| `velocities.k` | Fixed-width `*INITIAL_VELOCITY_NODE` rows with translation and rotation. Each rigid point uses **v** = **v**₍cm₎ + **ω** × **r** with the current arm. |
| `continue_in_lsdyna.k` | Main keyword deck with relative includes for the three inputs. In the stage directory the intended R12 invocation is `lsdyna i=continue_in_lsdyna.k`. |

**Time and portability.** This is a new stage at time zero. The original curves, prescribed motions, time-dependent loads and termination remain in effect. Review their time origins to avoid replaying a load. Use `--save-ckpt` and `--load-ckpt` for continuity of the OpenExplicit clock and integration phase. OpenExplicit comments preserve original inertia and mass scaling, contact reference geometry and sliding history, and rounding residuals. Other solvers can ignore those comments. The [R12 restart chapter](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=3316) describes deletion via element sets. Acceptance of deletion in a fresh input run, retained eroded mass and material-specific history variables, particularly CSCM, require a direct R12 continuation test.

Short CPU transfers for all twelve M10 inputs preserved the deletion counts. These checks used six steps before export for Cases 01–11 and 130 steps for Case 12, followed by two steps on re-import.

The [dynamic regression](tests/m11_restart.hpp) exports a spinning rigid impactor in sliding contact at 15 µs with plasticity, concrete damage and a deleted solid. Across an OpenExplicit CPU FP64 export and re-import, relative changes in KE, linear momentum and angular momentum were 2.92×10⁻¹⁴, 2.65×10⁻¹⁶ and 6.55×10⁻¹⁵. The largest relative L2 jump among solid force, beam force, beam moment and interface force was 0.0515%. A new assembly can change staggered damping forces. This measurement covers that fixture and receiving solver only.

**Energy accounting across stages.** New-stage cumulative work channels, including sliding work and the integrated beam and shell work, start over. To illustrate, the supplied `m11_ref.k` in OpenExplicit reached 10 µs with KE 149.787729 J and reported total energy 157.005596 J. On re-import the KE was still 149.787729 J and the new total was 149.810663 J. Compare instantaneous velocities, momentum and forces across stages. Concatenating total-energy columns without carrying the work offset would introduce an artificial jump.

### Live status and sense switches

`--ipc-jsonl PATH` creates a new stream and flushes each complete line. `-` directs JSONL to stderr, leaving stdout available for reports. Each record includes `event` (`init`, `progress`, `sense_switch`, `done`), `step`, `time_s`, `tend_s`, `dt_s`, `pct`, `ke_j`, `ie_j`, `te_j`, `eroded_solids`, `ns_per_elem_cycle`, `sense_switch` and `stopped`. Progress uses the sample cadence or 100 cycles and the final state. A step target takes priority over the time target for percentage. The elapsed rate includes pauses and output. Enabling status alone introduces no additional physical time ticks.

Publish a single lowercase token to `--control-file PATH` by writing a sibling and renaming it in the same directory. For example, run `printf 'pause\n' > out/control.new && mv out/control.new out/control` from another terminal. Wait for the switch event before publishing the next command. The solver claims the file by rename and removes that claimed file after processing. It polls at CPU step or CUDA batch boundaries and every 50 ms while paused. No polling occurs without this option.

| Command | Effect |
|---|---|
| `pause`, `resume` | Suspend or continue at the current completed state. Snapshots and stop remain available while paused. |
| `sw1` | Save to `--save-ckpt` or `openexplicit_sw1.bin` in the working directory. |
| `sw2` | Write the current d3plot/PVD frame once per time and the configured VTU. Without a plot or VTU destination, write `openexplicit_sw2.vtu`. |
| `sw3` | Export the deck stage to `--save-restart-deck` or `openexplicit_sw3`, plus any requested `--save-dynain`. For a generated model use `--save-dynain` or `openexplicit_sw3.dynain`. |
| `stop` | Finish at the current state, flush requested outputs and exit 0. The final event retains the actual percentage and `stopped=true`. |

Configured final destinations are written again at termination. Copy an intermediate snapshot before resuming if it must be kept. An unrecognized command yields `sense_switch="unknown"` when streaming is enabled.

### M11 verification

`test_m11_lsdyna_io_restart` runs with generated inputs only when reference files are absent. Set CMake `-DM11_REF_DIR=/path/to/fixtures` to override `/tmp/oe_m11_r12_ref`. The local R12.1-190 mixed reference yielded four frames across two state volumes and 694 LSDA symbols. The same-input regression compares initial geometry, motion, global quantities and ASCII KE (157 J). Of 304 R12 metadata and first-state symbols and 264 generated symbols, 257 matched by name, type and length. The 47 reference-only entries comprise 21 ELOUTDET metadata items, 18 ELOUT strain components, two beam diagnostics and six RCFORC moment, mass and tie fields. The seven additional output entries cover mass scaling, hourglass energy and support moments. Symbol agreement does not imply equal values or trajectories. R12 used a different initial step and step controller. OpenExplicit reports zero elapsed step length at initialization.

**External tool & real LS-DYNA R12 verification (`dell-4080`, RTX 4080 CUDA + MSVC 14.38 `/W4` + NVCC 12.1, 0 warnings across 40/40 targets):**
- **ParaView 6.2.0 (`vtkLSDynaReader`)**: Opened OpenExplicit GPU-written SP and DP `d3plot` families on mixed Solid/Shell/Beam/Cable/Rigid (`examples/m9_impact.k`, 5 states, all 7 blocks & nodal/cell fields) and eroding concrete slab (`case12`, `RC=0`, automatically hiding the 8 eroded solids so 12 alive cells remain).
- **Independent Python `d3plot` reader**: Decoded the generated `case12` `d3plot` family (`numnp`, `nel8`, timestamps).
- **Direct LS-DYNA R12 DP continuation (`lsdyna_mpp_dp_msmpi.exe i=continue_in_lsdyna.k`)**: Reached `Normal termination` on both `m11_ref.k` (mixed Solid/Shell/Beam/Cable/Rigid exported mid-flight at 10 µs from RTX 4080 GPU: Stage-1 end KE `149.788 J` → R12 Stage-2 start KE `149.788 J`, `0.00%` difference) and `case12` (exported at 350 µs with CSCM damage and 8 `*DELETE_ELEMENT_SOLID` cells: `Normal termination`, KE `150.664 J` → `158.332 J` reflecting detached eroded-node mass convention).

## M11 impact audit

A standalone per-cycle observer ran the unchanged [M10 generator](tools/gen_v1_validation_matrix.py) decks with four CPU threads, Gather assembly and their original 20 µs history clocks. It observed each completed step by cycle number. Adding a new time interval would clip the CFL steps and could change the fracture trajectory. Values below are AppleClang FP64 observations. A sign change is bracketed by successive observations. No interpolation or parameter fitting was used.

### Case 12 · Projectile rebound precedes erosion

**There was no opportunity for a hit on an exposed interior face.** The mass-weighted axial velocity of the uniform steel projectile changed sign between steps 59 and 60. The interface force vanished more than 59 µs before any interior face became active. The distance between the lowest projectile node and highest exposed target vertex stayed positive for the rest of the run. The comparison uses all exposed interior facets, including those outside the projectile footprint, so it gives a lower bound on separation along Z.

| Event | M10 `ccc1e31` step / time (µs) | M11 step / time (µs) |
|---|---:|---:|
| First nonzero interface Fz | 4 / 8.196222126 | 4 / 8.196222126 |
| Peak magnitude, respectively 686.561 and 693.653 kN | 42 / 84.081107547 | 43 / 86.121519225 |
| Last downward mean velocity, −0.976343 and −0.444388 m/s | 59 / 118.377607397 | 59 / 118.376091770 |
| First upward mean velocity, +0.130845 and +0.673413 m/s | 60 / 120.000000000 | 60 / 120.000000000 |
| Last nonzero Fz, −92.873 and −55.812 N | 96 / 192.289256109 | 93 / 186.144479213 |
| Zero Fz through termination | 97 / 194.338034438 | 94 / 188.192781244 |
| First deletion, respectively 2 cells / 12 faces and 1 cell / 6 faces | 127 / 254.338200487 | 124 / 248.194584062 |
| 4 cells deleted, 16 exposed faces | 128 / 256.385796800 | 125 / 250.242995854 |
| 8 cells deleted, 20 exposed faces | 146 / 292.289104569 | 146 / 292.289835000 |
| End, exposed_hit=0 | 500 / 1000 | 500 / 1000 |

At first deletion in M10 the projectile was moving upward at 16.208028 m/s. Its lowest Z was 56.872589 mm and the highest exposed Z was 35.896869 mm. The minimum separation over the entire exposed period was **20.975721 mm**. M11 gave +15.996351 m/s, 56.792800 mm, 35.621351 mm and **21.171448 mm** respectively. FP32 reproduced the event ordering, zero hits and the eight deletions, with minimum separations of 20.974898 and 21.171642 mm. M11 final KE was 145.825 J (FP64) and 145.845 J (FP32). The [R12 reference](tests/data/scnet_r12_12cases.json) gives 819.96 J. The timing explains the zero hit count. It leaves that energy discrepancy unresolved.

**Contact and erosion checks.** The deck specifies ISYM=EROSOP=IADJ=1. [Setup](src/common/contact_setup.hpp) retains shared facets for eroding contact and creates queries in both directions. In [contact_3d.hpp](src/common/contact_3d.hpp) equal owner liveness gives zero orientation. Losing one owner exposes the facet with the surviving owner's outward orientation. The search refreshes the hash and the newly exposed flag bypasses the prior-step negative-gap rejection. The hit counter requires nonzero force on a facet with an interior neighbour. Exposed area alone cannot set it. The M8 regression exercises a positive hit on an exposed surface.

[R12 Volume I, eroding contact](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=1040) describes EROSOP as an interior-node storage option fixed to 1. OpenExplicit stores interior facets for eroding contact independently and also uses EROSOP to keep detached nodes eligible. These conventions differ. Neither disables the new faces here. For ERODE=1.12, [OpenExplicit's erosion test](src/common/erosion.hpp) checks damage ≥0.99 together with maximum principal logarithmic strain ≥0.12. [R12 Volume II, MAT_159](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_II_R12.pdf#page=1072) describes damage and the ERODE−1 principal strain threshold. The equality convention and strain measure should be checked separately before assuming identical deletion times. No contact or erosion thresholds changed.

### Case 09 · RC beam and rigid hammer

| Event | Step | Time (µs) | Observation |
|---|---:|---:|---|
| First nonzero contact | 63 | 84.065175 | Hammer vz −5.999 m/s |
| First tensile damage | 155 | 206.775273 | Maximum tensile damage 0.000585 |
| Peak of per-cycle force | 244 | 325.420185 | 526.651 kN, maximum tensile damage 0.334638 |
| First tensile damage ≥0.99 | 437 | 582.710072 | Two cells |
| First loss of contact | 542 | 722.710079 | Hammer vz −1.894 m/s |
| Recontact | 1797 | 2396.260527 | Fz −1.388 kN |
| Minimum displacement at node 246 | 2509 | 3345.420174 | −6.615134 mm |
| End | 4500 | 6000 | Hammer vz +1.048383 m/s |

On the original database grid the peak is 526.277 kN against R12's 653.959 kN. Cycle-level sampling adds only 0.374 kN. R12 reports −9.02945 mm at midspan and +1.1886 m/s at termination. Peak force precedes extensive tensile failure. Neither output sampling nor the substep fix below explains the force or deflection gap.

- **Tensile fracture.** [FHWA-HRT-05-062, chapter 2](https://www.fhwa.dot.gov/publications/research/infrastructure/pavements/05062/chapt2b.cfm) gives the tensile driver, softening function, mesh regularization and rate correction. [The CSCM code](src/common/cscm.hpp) uses √E times the maximum principal strain. Its tensile slope uses the shifted threshold times ∛V₀ times (1+D) ln(1+D) / (D Gf), with rate scaling applied to Gf. The audit found no missing length or factor of two in this expression. This comparison does not establish equality of stress return, initiation threshold or unloading histories with R12.
- **Proved defect.** The paragraph following FHWA Fig. 46 limits the damage increase to 0.1 in one physical time step. The old code applied that bound separately in each plastic return subincrement. In Case 12 step 83 at 166.144563186 µs one cell gained 0.999 in tensile damage. M11 also bounds each irreversible tensile and compressive history against its step-entry value before applying crack closure. A [two-step test](tests/test_m11_lsdyna_io_restart.cpp) checks 0.1 followed by 0.2. Case 09 had no such violation. Its FP32 and FP64 cycle records were each byte-identical before and after the correction.
- **Contact.** The [automatic surface pair](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=1006) uses FS=FD=0.2, VDC=20, SFS=SFM=1 and no explicit SOFT override. OpenExplicit distributes a bulk-modulus penalty across facet nodes, averages passes, reduces stiffness for dissimilar moduli and caps it at 0.45 m_eff / Δt². Damping is also bounded. The reference extrema alone cannot distinguish these choices from concrete softening or embedded-bar coupling. Matching R12 penetration, per-side forces and material-point histories would be needed to separate them. No stiffness, damping, material constants, meshes or acceptance tolerances were adjusted.

### Reproducing the audit

Generate the unmodified Case 09 and Case 12 decks with `python3 tools/gen_v1_validation_matrix.py --out-dir build/v1_matrix` and inspect per-cycle trajectories via `solve_structural_cpu` or `--sample-every 1 --db-dir`. The CSCM step-level 0.1 damage-increment cap is guarded directly by the two-step regression in [tests/test_m11_lsdyna_io_restart.cpp](tests/test_m11_lsdyna_io_restart.cpp).

## M10 validation matrix

The [SCNet Kunshan reference](tests/data/scnet_r12_12cases.json) comes from 16-core SMP LS-DYNA R12.1-190. OpenExplicit v1.0.0 measurements cover four-thread CPU (AppleClang Release) and NVIDIA RTX 4080 CUDA (NVCC 12.1 `sm_89` / MSVC 14.38 Release) with Gather assembly, unchanged decks and deck-defined database intervals. ME sums simultaneous kinetic and internal energies. KE denotes kinetic energy and IE denotes final internal energy.

| ID | Case | Observable | SCNet R12 | CPU FP64 | CUDA FP64 | CUDA FP32 |
|---|---|---|---:|---:|---:|---:|
| 01 | Elastic wave, NRB | ME peak → end (J) | 0.252784 → 0.009884 | 0.253360 → 0.019358 | 0.253360 → 0.019358 | 0.253360 → 0.019358 |
| 02 | Cyclic J2, 8-point Hex8 | Fy min / max (kN), IE (J) | −518.35 / +530.89, 4288.66 | −518.36 / +531.04, 4288.71 | −518.36 / +531.04, 4288.71 | −518.36 / +531.04, 4288.71 |
| 03 | Tet4 cantilever, ELFORM 13 | Fx end (kN), IE (J) | −48.057, 454.59 | −48.176, 454.58 | −48.176, 454.58 | −48.176, 454.58 |
| 04 | Merged L-shaped gyro | KE end (J) | 18.6361 | 18.3167 | 18.3167 | 18.3167 |
| 05 | Steel slab, BLAST 1 | uz min (mm), Fz peak (kN), IE (kJ) | −66.37, 4055.0, 64.34 | −65.87, 3660.4, 61.47 | −65.87, 3660.4, 61.47 | −65.87, 3660.4, 61.47 |
| 06 | RC column, BLAST 2 | uz min (mm), Fz peak (kN), IE (J) | −5.316, 952.47, 1401.2 | −4.612, 1036.05, 1354.4 | −4.664, 1036.05, 1352.5 | −4.530, 1036.05, 1358.0 |
| 07 | Crater pushdown | P peak (kN), θz (rad), rebar (kN) | 771.52, −0.01354, 337.5 | 830.80, −0.01108, 329.44 | 830.80, −0.01108, 329.44 | 830.84, −0.01110, 329.63 |
| 08 | Prestressed box girder | Fz end (kN), IE (J), T₅₀₀₁ / T₅₀₀₂ (kN) | 317.23, 2355.0, 74.65 / 71.80 | 329.32, 2412.8, 76.40 / 75.81 | 329.32, 2412.8, 76.40 / 75.81 | 329.32, 2412.8, 76.40 / 75.81 |
| 09 | RC beam drop hammer | uz min (mm), vz end (m/s), Fz peak (kN) | −9.029, +1.189, 653.96 | −6.615, +1.048, 526.28 | −6.639, +0.987, 526.28 | −6.634, +1.149, 526.28 |
| 10 | Tube crush and `dynain` | Fz peak (kN), IE (J), IE / 24 mm (kN) | 389.22, 5049.9, 210.41 | 362.21, 5267.0, 219.46 | 361.02, 4726.5, 196.94 | 362.08, 4581.4, 190.89 |
| 11 | Isolated portal frame | KE initial (J), ux₁ max (mm), Fx peak (kN) | 3783.66, 45.248, 136.71 | 3783.66, 45.319, 136.67 | 3783.66, 45.319, 136.67 | 3783.66, 45.319, 136.67 |
| 12 | Projectile and eroding slab | KE peak → end (J) | 2219.8 → 819.96 | 2119.5 → 143.89 | 2119.5 → 143.89 | 2119.5 → 143.79 |

The supplied validation notes give the case 07 rebar reference and approximate 11 translations at 40 ms. Both CPU and CUDA in both precisions give 41.25 and 43.02 mm for nodes 1 and 17 (reference ≈41 and ≈43 mm). The JSON field `ux_end_mm=0` for 11 comes from the rotation table and is excluded. For 12 the R12 starting entry is a peak. OpenExplicit's initial and peak energies both equal 2119.5 J.

**Limits of the comparison.** In 09 the hammer rebounds on both CPU and CUDA with 10-digit identical primary impact force (`526.277 kN`), while midspan deflection magnitude is about 27% below R12 and late-time CSCM fracture chatter spreads residual rebound velocity across math libraries (`+0.99`–`+1.50 m/s`, total velocity reversal `Δv = 6.99–7.50 m/s`, checked within 12% across backends). In 10 thin-walled buckling bifurcation separates final internal energy across precisions and platforms (`4581.4`–`5267.0 J`). In 12 all backends delete eight cells and expose 20 interior faces; no force on a newly exposed face was recorded, so the energy drop cannot be attributed to renewed contact with the inner layer.

### Reproducing the measurements

Build in Release mode with a Python 3 interpreter on the path. CMake generates `build/v1_matrix/*.k` from the [standalone generator](tools/gen_v1_validation_matrix.py) and the [M3d column generator](tools/gen_m3d_rc_column_deck.py). The first command below also works outside the build. It writes the same twelve inputs to a separate directory.

```sh
python3 tools/gen_v1_validation_matrix.py --out-dir decks
./build/openexplicit --check-deck decks/case10_steel_tube_crush_dynain.k
./build/openexplicit --deck decks/case10_steel_tube_crush_dynain.k --threads 4 --backend cpu --prec fp64 --db-dir tube_db --save-dynain tube.dynain
ctest --test-dir build -C Release -R test_m10_v1_validation -V
```

The [matrix test](tests/test_m10_v1_validation.cpp) uses the numerical references in the table at their original precision. It checks every deck for blockers and ignored cards, runs both precisions to the requested end time and reads the same CSV columns as the CLI. Use a separate `--db-dir` per trajectory and leave `--steps`, `--sample-every` and `--db-dt` unset. Changing output times can change integration step boundaries. Without Python, the C++17 build runs only an inline case 04 rigid-body kernel check in this test.

**How to read the numbers.** Energies come from `glstat`. Support resultants use `spcforc` set 0, with signed extrema in 02 and signed final values in 03 and 08. Other force peaks use absolute values. Case 07 uses the platen peak over every cycle and the final steel force in `secforc` section 102. Case 09 uses contact `rcforc`, distinct from the support reaction. Displacements use external node IDs 145, 739, 246 and 1 in cases 05, 06, 09 and 11. Mean crush force in case 10 is final internal energy divided by stroke.

### Regression criteria

These are per-observable checks. The project adds regression tolerances where the supplied benchmark only reports a value. In particular, the peak in 01, absolute energy in 04, numerical bands in 07 and 10, and displacement and force bands in 09 are project choices. They do not establish general model accuracy. Percentages below are relative to the absolute reference magnitude.

| ID | Required checks in OpenExplicit |
|---|---|
| 01 | Peak ME within 5% and final / peak below 0.12. The measured energy reduction is 92.36% vs 96.09% in R12. |
| 02–03 | Both signed force extrema and final IE within 5% for 02. Final force and IE within 6% for 03. |
| 04 | One merged body, final KE within 3% and relative free-spin range below 10⁻⁶. After 4.01 ms, (max − min) / first KE is 5.43 × 10⁻¹⁵ in both runs. Absolute KE is 1.71% below R12. |
| 05–06 | For 05, displacement −85 to −45 mm and IE 45 to 85 kJ. For 06, displacement −7.5 to −3.5 mm and base shear 700 to 1250 kN. |
| 07 | Platen peak within 15%, final tilt within 25%, reinforcement within 6%. Require active CBIS and platen models. |
| 08 | Final reaction within 15%. All four cables gain over 15 kN from 50 kN. Check `elout` histories for EIDs 5001 and 5002. |
| 09 | Initial KE within 0.1% of 900 J, final hammer velocity above +0.3 m/s, deflection and contact force within 35%. |
| 10 | Peak reaction and IE within 20%. Re-read the deformed `*NODE` coordinates and 768 `*INITIAL_STRESS_SHELL` records. Check the 24 mm stroke. |
| 11 | Initial KE, peak base displacement, base shear and both approximate final translations within 6%. |
| 12 | Incident KE within 0.1% of 2119.5 J from deck mass and speed. Require target erosion, exposed interior faces, a decrease in projectile axial momentum magnitude and final KE below 1400 J. |

In case 12, projectile Z momentum changes from −56.52 to +12.21 N·s in both precisions. The last sampled nonzero contact force occurs at 0.18 ms and the first sampled deletion at 0.26 ms. The solver also reports `hit_exposed_face=false` across integration steps. The separate [M8 erosion test](tests/test_m8_contact_3d.cpp) checks second-layer load transfer in a different geometry.

With a CUDA build and an available device, the matrix repeats each solve on CUDA, applies the same R12 checks and compares each recorded metric with the matching CPU precision. Case 12 requires identical erosion counts, exposed face counts and contact flags. For continuous quantities the relative tolerances range from 1% to 20%, with the widest allowance for tube folding energy (and 12% on case 09 total velocity reversal `vz + 6.0 m/s`). All 48 trajectories pass on NVIDIA RTX 4080 (`sm_89`, CUDA 12.1) in `118.88 s`, while the hosted CUDA CI job checks compilation and linking on CPU runners.

### Numerical changes in v1.0.0

- [CBIS](src/common/cbis.hpp) uses the difference between beam velocity and interpolated solid velocity at each coupling point. Compatible affine motion no longer incurs an artificial transfer impulse.
- [CSCM](src/common/cscm.hpp) bounds the ductile damage threshold below by the energy measure at peak unconfined compression, following the default parameter discussion in [FHWA-HRT-05-062, chapter 2](https://www.fhwa.dot.gov/publications/research/infrastructure/pavements/05062/chapt2c.cfm). OpenExplicit takes the larger of the first yield measure and `fc / sqrt(E)` before the rate shift. This is a modeling choice for early shear yield.
- For reduced [CSCM Hex8](src/common/hex8.hpp), the larger of tensile and compressive damage reduces hourglass stiffness. Only an increase in damage reduces stored modal force, so crack closure cannot restore a released numerical spring.

## M9 output and springback

Run the [mixed impact example](examples/m9_impact.k) from the repository root. A rigid hammer strikes a structure containing Hex8, Tet4, a quadrilateral shell, a beam, a cable and a spring.

```sh
./build/openexplicit --deck examples/m9_impact.k --threads 4 \
  --pvd impact.pvd --vtu final.vtu --db-dir history --save-dynain stage1.dynain
ctest --test-dir build -R test_m9_vtu_databases_dynain -V
```

Open `impact.pvd` in ParaView and press Play. Keep the sibling `impact_frames/` directory with the index. The deck requests a frame every 2.5 µs and a sample every 2 µs through 20 µs. Expect nine frames starting at `frame_00000.vtu`, eleven sample times and a `final.vtu` identical to the last frame.

### Coordinates and fields

The [writer](src/io/vtu_writer.hpp) uses VTK XML UnstructuredGrid 1.0 with raw appended data, little-endian UInt64 byte counts and offsets measured from the first byte after the underscore. `FieldData/deformation_scale` is always 1.0. Points use Float64 world coordinates **X0 + u** even for a Float32 solve. Applying Warp By Vector with the displacement field again would double the deformation. Use a VTK reader for the binary grid and a regular XML reader for the collection.

* Point arrays are `displacement` in m and `velocity` in m/s. These vectors and the floating-point cell fields use the solver precision.
* Cell arrays include external `part_id`, `element_id`, `element_kind`, `alive`, `pressure_pa`, `von_mises_pa`, `damage_or_epsp` and `axial_force_n`. Filter on `alive = 1` to hide deleted cells. Connectivity is retained across erosion.
* Kind 1 covers solids (VTK 12, 13, 10), 2 shells (9, 5), 3 beams and trusses (3), 4 cables (3), 5 discrete lines and point masses (3, 1), and 6 rigid meshes and standalone rigid points. Shared physical nodes appear once. A rigid vertex without an element uses its node ID.

### Sampling

| Requested output | Interval selection, highest priority first |
|---|---|
| `--vtu FILE` | Final state only |
| `--pvd FILE`, `--d3plot PATH` | `--plot-dt S` or `--plot-every N`, then `*DATABASE_BINARY_D3PLOT` DT, then the solver sample cadence or 100 cycles |
| `--db-dir DIR`, `--binout PATH`, `--lsdyna-ascii-dir DIR` | `--db-dt S`, explicit `--sample-every N`, each table's `*DATABASE_...` DT, then the solver sample cadence or 100 cycles |

Intervals use seconds. A cold run includes step zero and always writes the final state once. An explicit `--sample-every 0` disables intermediate database samples unless `--db-dt` is set. Each PVD entry records the actual solver time. Runs controlled by end time can shorten a step at an output boundary, which may change the integration grid. Runs with `--steps` preserve their cycle grid and sample the first step crossing a requested time. Several crossings in one step yield one state. Use a cycle interval if the solver grid must remain unchanged.

On checkpoint resume the new series starts at the saved time. The new CSV files start at the next due sample. Time intervals stay aligned to multiples of DT from zero. Output-only work integrals for beams, shells, discrete elements, contacts and external loads restart with each run. Compare energy changes within one run. Choose distinct destinations for the next stage.

For library use, construct `fhy::StructuralWriter<T>` with the model and `fhy::OutputOptions`, then pass it to `solve_structural_cpu_stream<T>` or `solve_structural_gpu_stream<T>`. Call `close()` to check for late write errors. The [bar adapter](src/io/output_writer.hpp) uses `BarWriter<T>`. CUDA steps between output events keep the model on device. The host receives the batch clock and any compact legacy samples. An independent CSV event can transfer the arrays needed for those tables between plot frames. The final result includes the complete state.

### Split history databases

`--db-dir` creates all eight CSV files with headers, SI units, `step` and `time_s`. A table without matching objects has only its header. The names and selections follow the LS-DYNA databases. The [CSV schemas](src/io/database_writer.hpp) use one row per object and sample.

| File | Contents and conventions |
|---|---|
| `glstat.csv` | Step duration, energies, external work, total energy, ratio and added mass. Total = kinetic + internal + hourglass + spring/damper + contact sliding. The ratio divides total by initial energy plus external work. Signed contact work includes normal penalty storage, damping and friction and can decrease during separation. |
| `matsum.csv` | Part energy, momentum and eroded count. Shared-node inertia is apportioned by element mass. Compare part sums at matching times. |
| `spcforc.csv` | Support force and moment about the world origin. Set 0 counts each constrained degree of freedom once, including overlapping sets. |
| `rcforc.csv` | Equal and opposite slave and master force vectors per interface, with normal and tangential magnitudes. |
| `rbdout.csv` | Rigid center displacement and velocity, integrated rotation, spin, force and moment. |
| `nodout.csv` | Displacement and velocity for the union of `*DATABASE_HISTORY_NODE` and `*DATABASE_HISTORY_NODE_SET`, falling back to probes. |
| `secforc.csv` | Section force and compression-positive normal, concrete and rebar contributions. Coincident legacy Y cuts share the first section ID. |
| `elout.csv` | External EID, domain, stress components, plastic strain or damage and axial force for `*DATABASE_HISTORY_SOLID`, `_BEAM` and `_SHELL` selections. Beam stresses are area averages and shell stresses are thickness averages in local axes. |

### Starting a new loading stage

`--save-dynain PATH` writes an ASCII keyword file from the final state. A structural deck with `*INTERFACE_SPRINGBACK_LSDYNA` defaults to `dynain` in the working directory. An explicit destination takes precedence. The card triggers whole-model export. Part-set filtering is unavailable.

The receiving deck supplies the topology, parts, sections, materials, constraints and next load history. Keep the same external NIDs and EIDs. For example, a second stage with the original definitions separated into `model.k` and the new loading in `reload.k` can use

```text
*KEYWORD
*INCLUDE
model.k
*INCLUDE
stage1.dynain
*INCLUDE
reload.k
*END
```

The file supplies `*NODE` coordinates in I8 + 3E16.8 format. In OpenExplicit, a generated dynain can override the original coordinates by ID. For exchange with another reader, supply topology without duplicate node definitions. Deleted elements appear under `*DELETE_ELEMENT_SOLID`, `_BEAM` or `_SHELL` and have no initial stress record.

* `*INITIAL_STRESS_SOLID` stores one point for reduced Hex8 and Tet4, two for Wedge6 and eight for fully integrated Hex8. The material history counts are 0 for elastic, 5 for J2 and MAT_024 backstress, 8 for K&C and 28 for CSCM. Add the [M13 history fields](#history-restart-and-output) for the new materials and EOS.
* `*INITIAL_STRESS_BEAM` stores fiber stresses, plastic strain, backstress and end axes (60 values for four Hughes–Liu fibers), axial stress for trusses or axial force for cables.
* `*INITIAL_STRESS_SHELL` uses one plane, the layer count, history count, NTENSR and LARGE. Each layer carries its natural thickness coordinate, global stress, plastic strain and optional backstress. The reader rotates to the receiving frame and interpolates between supplied layers when needed.

OpenExplicit comments preserve coordinate rounding residuals, stabilization state and discrete history. Other readers can ignore comments. Material history layouts, especially CSCM, need verification against the receiving solver. The [M9 release notes](CHANGELOG.md) record bidirectional exchange with LS-DYNA R12. The [local regression](tests/m9_dynain.hpp) exercises OpenExplicit round trips without requiring LS-DYNA. The stage starts at time zero. Use `--save-ckpt` and `--load-ckpt` to resume the clock, velocities and contact history. `--load-dynain` is the separate K&C bar history overlay.

### M9 verification

The [M9 test](tests/test_m9_vtu_databases_dynain.cpp) checks all binary offsets and byte counts, topology and per-point coordinates at each frame (absolute tolerances of 1e−12 m for FP64 and 1e−6 m for FP32). The [history checks](tests/m9_database.hpp) reconcile global and part energies, reactions, contact forces and selected object histories with solver state. In the AppleClang CPU FP64 impact run the maximum sampled energy imbalance was about 0.0022%.

The [staged test](tests/m9_dynain.hpp) preloads constrained specimens, unloads partially and holds them at rest before writing the include. It compares each specimen's assembled forces and moments at the first evaluation of stage two and checks the retained yield threshold and concrete damage during reloading. The maximum relative jump in the CPU FP64 run was 3.0e−10 against a 0.002 threshold. CUDA builds also run the mixed case and compare stage histories and forces with CPU at 1e−5 tolerance.

The [CI workflow](.github/workflows/ci.yml) builds the CPU tests on Linux, macOS and Windows. A separate NVCC compile job links the GPU test branch without running it. Use a CUDA-enabled machine for the device checks. To reproduce the sanitizer runs with AppleClang, use separate build directories and allow extra time for the larger restart tests.

```sh
for san in address,undefined thread
do
  cmake -S . -B "build/$san" -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF \
    -DOPENEXPLICIT_TEST_TIMEOUT=1500 \
    -DCMAKE_CXX_FLAGS_RELEASE="-O2 -gline-tables-only -DNDEBUG -fno-omit-frame-pointer -fsanitize=$san -fno-sanitize-recover=all"
  cmake --build "build/$san" --parallel 4
  TSAN_OPTIONS=halt_on_error=1 ctest --test-dir "build/$san" --parallel 4 --output-on-failure
done
```

## M8 general 3D contact

Run the [oblique hammer](examples/m8_oblique_drop.k) to exercise an off-center rigid impact. The hammer starts 40 µm above the block and moves at (1, 0, −10) m/s. The contact force produces both translation and rotation. The deck requests `*INTERFACE_SPRINGBACK_LSDYNA`. Since M9 it writes a [springback file](#starting-a-new-loading-stage) at the end of the run.

```sh
./build/openexplicit --check-deck examples/m8_oblique_drop.k
./build/openexplicit --deck examples/m8_oblique_drop.k --threads 4 --sample-every 1 --csv contact.csv --json drop.json
ctest --test-dir build -R test_m8_contact_3d -V
```

### Interface selection

The reader consumes an optional `_ID` or `_TITLE` heading, then the selection, friction and penalty cards. General interfaces appear in deck order in `StructuralModel::contacts`. Each side can use segment sets (0), shell element sets (1), part sets (2), part IDs (3) or all parts (5). A node-set slave uses type 4. Solid segments should face outward. Shell contact is two-sided. Beam, truss and cable nodes participate as node slaves.

| Keyword after `*CONTACT_` | Search |
|---|---|
| `AUTOMATIC_SURFACE_TO_SURFACE`, `SURFACE_TO_SURFACE` | Automatic uses both directions at half weight. The plain form uses the specified slave side. |
| `AUTOMATIC_NODES_TO_SURFACE`, `NODES_TO_SURFACE` | Slave nodes against master facets, with full master reaction |
| `AUTOMATIC_SINGLE_SURFACE` | Exterior nodes against non-neighbor facets of the selected surface. SSID 0 selects all parts. |
| `ERODING_SURFACE_TO_SURFACE`, `ERODING_NODES_TO_SURFACE`, `ERODING_SINGLE_SURFACE` | Live faces and nodes update in the deletion step. Nonzero EROSOP retains detached nodes. |
| `TIED_SURFACE_TO_SURFACE`, `TIED_NODES_TO_SURFACE`, `TIED_SHELL_EDGE_TO_SURFACE` | Reference projection of slave surface nodes, selected nodes or free shell edges |

The existing M3 plate path remains available via `model.contact`. For a single rectangular upper platen pushing on the solid mesh along Y, the reader preserves the legacy plate state, two-dimensional search, sampling and optional rigid-body coupling. Free impactors, general directions and multiple interfaces use the 3D path.

### Formulation and limits

[Reference setup](src/common/contact_setup.hpp) creates face ownership, canonical shared nodes and CSR incidence once. A face with two solid owners is exposed when exactly one survives. Its orientation and stiffness follow the survivor. A quad bordering two tetrahedra is split across their common diagonal. Self-contact excludes incident facets and their one-ring neighbors. A tie stores its facet, natural coordinates, interpolation weights and initial gap within a tolerance of the larger of 5% of the segment length and the contact skin. It uses a mass-weighted penalty with damping and transports the offset in the segment frame. A finite displacement jump is possible. Unmatched nodes remain free.

The [shared CPU and CUDA phases](src/common/contact_3d.hpp) hash expanded facet boxes in three dimensions. Oversized facets use a spill list. Each slave in a search pass selects one host with continuity across steps and deterministic tie breaking. Each contact card maintains separate history. Triangles use closest barycentric coordinates. Quads use bilinear Newton projection, constrained edge minima and a triangle fallback for folded or collapsed parameterizations. Search is discrete in time. Resolve travel across a facet with multiple steps for fast impacts.

* SOFT 0 uses the tributary share of `0.1 K A²/V` per facet corner. SOFT 1 uses `SOFSCL m_eff/Δt²`. The default uses the mass law for single surfaces. For other untied contacts it scales the bulk penalty by the geometric-to-arithmetic mean ratio of the two moduli when available. The step uses SFS or SFM and caps the local stiffness at `0.45 m_eff/Δt²`. Contact uses the unclipped integration step for stiffness.
* Shell skins default to half the section thickness on each side. SST/MST override full thickness. SFST/SFMT scale the default. BT and DT gate the interface. VDC sets the percentage of critical damping with an impulse cap. The friction spring rotates with the master and is limited by Coulomb friction with `μ = FD + (FS − FD) exp(−DC |v_t|)`. VC can cap the shear traction.
* Shape functions distribute the master reaction. A zero-net-force couple balances the moment of the finite gap. Rigid points contribute a resultant and a moment about the moving center of mass. Gather orders hit lists by slave index before nodal summation. Atomic scatters directly. All time-loop buffers are preallocated. The CUDA path updates the deletion flag, active faces, hash and histories on device.
* M8 reads SBOXID, MBOXID, SPR, MPR, PENCHK, VSF, ISYM and IADJ as metadata. It does not implement LS-DYNA box filtering, print selection or all optional card controls. The erosion surface pair uses two passes. M8 supports the bulk and mass penalty laws, without a separate LS-DYNA SOFT 2 segment-to-segment algorithm.

### Output and restart

`StructuralSample::contact_resultants` and `StructuralState::contact_resultants` hold world-frame forces in deck order. Reverse contributions are signed onto the declared slave side. For a single surface the sum over querying nodes may cancel. `StructuralResult::peak_contact_force` stores componentwise absolute peaks over the invocation. `exposed_contacts` flags interfaces with a nonzero hit on a previously internal face. CSV columns start at `contact_1_fx_n`, `contact_1_fy_n`, `contact_1_fz_n`. JSON `contact_interfaces` maps these one-based indices to deck IDs. Legacy plate columns keep their original meaning.

Structural checkpoint v5 adds friction springs, host IDs, rigid contact wrenches and interface forces. Deformable resisting forces include the contact contribution. The reader rebuilds static ties from the reference mesh and the active surface from saved deletion flags. It accepts compatible v1–v4 histories for models without general contact.

### M8 verification

[The CTest fixtures](tests/test_m8_contact_3d.cpp) reconstruct the four supplied R12 comparisons in SI with ELFORM 2 and 1 µs steps. The displacement tests use half-cosine ramps over 10 ms. The striker starts 0.5 mm above its target. The table reports CPU FP64 Gather results. Reference values and acceptance intervals came from the engineering brief. No R12 executable was run here.

| Measurement | Supplied comparison | OpenExplicit |
|---|---:|---:|
| Bar 1 / 2 final axial speed (m/s) | 0.205 / 9.795 | 0.115 / 9.885 |
| Bar 1 / 2 final transverse speed (m/s) | 1.644 / 0.356 | 1.643 / 0.357 |
| Peak axial force (kN) | 225.67, accepted 180–290 | 263.80 |
| Lower arm tip, minimum gap (mm) | tip below −0.30, gap ≥ −0.20 | −4.023, +0.023 |
| Combined root reaction / single-arm reaction | > 1.7 | 1.753 |
| Tied / monolithic root force (kN) | −153.90 / −153.49 | −152.89 / −154.45 |
| Largest tie displacement jump | continuous interface | 7.35 µm at 2 mm stroke |
| Striker final axial speed (m/s) | −13.22, accepted −25 to +15 | −12.78 |

The tests check free-body linear and angular momentum, both precisions, 1/4-thread Gather equality, Atomic, a frictional restart at 80 µs and an erosion restart at 500 µs. They inspect second-layer hosts directly after all 16 top-layer cells erode. Additional fixtures cover two rigid bodies, simultaneous shell and truss impacts, tie selection, both mixed-face diagonals, free-node retention and 289 nodes hitting a single large face. CUDA-enabled builds run backend comparisons. The local Apple Silicon results above cover CPU execution only.

## M7 structural elements

The [mixed example](examples/m7_mixed.k) combines shell skins, a solid, a frame, a truss, a cable, a rigid top and a discrete foundation. The [oscillator](examples/m7_sdof.k) needs only two nodes. Run both from the repository root.

```sh
./build/openexplicit --check-deck examples/m7_mixed.k --json check.json
./build/openexplicit --deck examples/m7_mixed.k --steps 47 --save-ckpt cut.bin
./build/openexplicit --deck examples/m7_mixed.k --threads 4 --load-ckpt cut.bin --vtk final.vtk
./build/openexplicit --deck examples/m7_sdof.k --sample-every 1 --csv sdof.csv
ctest --test-dir build -R test_m7 -V
```

### Shared nodes and time integration

Shells, beams, cables, trusses, discrete elements and point masses index `beam_x`. A repeated external NID across a solid and this domain creates a `SharedNode{solid,beam}`. Gather and Atomic finish element assembly before adding the two contributions. The six-DOF node advances once. Its displacement and velocity are copied to the solid after drift and the second kick. Both views expose the same combined mass and resisting force on that NID. Sum unique nodes or use `result.physical_mass`. Body loads use the selected parts' physical mass. Only shell and bending beam elements contribute nodal rotary inertia. A rigid attachment collects moments, forces and tributary masses once.

The automatic step takes the minimum over wave speeds and the discrete stiffness and damping bounds. A prescribed or fixed anchor can have zero mass. A free point connected only to discrete elements needs a point mass. Fixed `DT` overrides automatic selection. The initial assembly evaluates preload, dashpot velocity and cable tension before the first kick.

### Cards and conventions

| Cards | Interpretation |
|---|---|
| `*SECTION_SHELL`, `*ELEMENT_SHELL[_THICKNESS]` | Default ELFORM 2 is a four-node Belytschko–Tsay shell. ELFORM 4, a missing fourth corner or N3=N4 gives a C0 triangle. Thickness at the center is the mean of the active corner thicknesses. Element thickness overrides the section. SHRF defaults to 5/6 and NIP to 5. |
| `*CONTROL_SHELL`, `*HOURGLASS` | ESORT=1 promotes degenerate quads, also handled by default. WRPANG is retained as metadata. INTGRD=1 on the second card selects Lobatto integration for NIP 3–9. NIP 2 uses Gauss points to integrate bending exactly. The default is Gauss integration for NIP 2–9. Quad hourglass control uses IHQ=4 and QH=0.10 by default. IHQ 1–3 give viscous stabilization. |
| `*SECTION_BEAM` ELFORM 1 | The third node sets the local y direction. CST=0 uses TS1 for width and TT1 for depth. QR=2 uses 2×2 Gauss, QR=3 uses 3×3 Gauss, QR=4 uses 3×3 Lobatto, QR=5 uses 4×4 Gauss. For QR=0 the reader splits the rectangle into quadrants and uses 2×2 Gauss on each. This integrates the fully plastic moment exactly. The explicit QR=2 rule overestimates that limit by 15.47%. CST=1 uses TS1 and TT1 for outer and inner diameters. |
| `*INTEGRATION_BEAM` | A negative QR references a rule. ICST=1 and 5 generate I and box sections from width, flange thickness, depth and web thickness. Torsion uses thin-wall approximations. ICST=0 accepts up to 32 normalized single-material fibers with a net area fraction and relative weights. |
| `*SECTION_BEAM` ELFORM 2 and 3 | Form 2 uses four equivalent fibers matching A, ISS, ITT and a separate torsional J. This reproduces elastic resultants. Plastic response depends on the assumed fibers. Form 3 uses AREA and a signed axial engineering strain. |
| ELFORM 6, `*MAT_071` | Card 2 uses VOL in field 1 and CA in field 4. An omitted CA falls back to VOL. Positive VOL supplies the mass volume, otherwise it is CA times reference length. LCID ordinates are stress versus engineering strain. Force is prestress plus area times stress, clipped at zero. Positive TRAMP ramps F0 from zero. TMAX and LREAD are metadata. |
| `*ELEMENT_DISCRETE`, `*SECTION_DISCRETE` | DRO=0 follows the chord, DRO=1–3 project onto global X, Y or Z, including coincident nodes. VID=0 is supported. Card 2 is optional. S defaults to 1 and multiplies the material force. PF adds preload. S01 and S02 use constant stiffness and viscosity. S04 and S05 use displacement and rate curves. S08 uses an envelope with unloading stiffness and permanent set. |
| `*ELEMENT_MASS[_NODE_SET]` | Each selected node receives the specified mass. Fixed-width fields are I8, I8, E16, I8. |

The [shell kernel](src/common/shell.hpp) works in the current center frame. It transfers corner velocity through each signed warp arm and applies the transpose correction to moments. Edge shear gaps, projected quad hourglass modes and a penalty on drill rotation relative to membrane spin stabilize the element. Each layer has its own plane-stress state. MAT_003 and MAT_024 use a normal-strain Newton correction and support rate dependence. A failed point loses stress. Failure of every point removes the shell resistance and its pressure and blast loads. Mass is retained. The layer, tangent rank, bending patch and [twisted cantilever](https://help.altair.com/hwsolvers/os/topics/solvers/os/twisted_cantilever_beam_verification_r.htm) checks are in [m7_shell.hpp](tests/m7_shell.hpp).

Checkpoint v4 saves layer histories, stabilization terms, deletion and scaling, section fibers, axial reference lengths, discrete history and the existing contact, blast and rigid states. It accepts compatible v1–v3 files with the same topology and precision. A deck that previously split one physical NID into independent solid and beam nodes must be restarted from a new initial state. VTK merges shared points at `X0 + u`. Solids precede beam and discrete lines, then quads and triangles. A rigid-only deck exports its moving mass points as vertices. The CSV `probe_ux_m` and corresponding force columns refer to the first active six-DOF node by default. The force columns store resistance including M8 contact reactions.

### M7 verification

[The M7 test](tests/test_m7_shells_cables_discrete.cpp) reconstructs the supplied R12 cases. The results below are CPU Gather results on Apple Silicon. No R12 executable was run. Both precisions also exercise four threads, Atomic and binary restart. CUDA-enabled builds run the backend comparisons.

| Measurement | LS-DYNA R12 | FP64 | FP32 | Tolerance |
|---|---:|---:|---:|---:|
| Quad4 tip Fz (N) | −174.81 | −168.762 | −168.768 | 6% |
| Tri3 tip Fz (N) | −138.46 | −134.164 | −134.162 | 12% |
| Rectangular beam tip Fz (N) | −34,293.3 | −33,144.9 | −33,179 | 5% |
| Cable extension Fx (N) | −153,620 | −154,600 | −154,599 | 1.5% |
| Cable shortening Fx (N) | 0 | 0 | 0 | 1e−6 N |
| Truss tension / compression Fx (N) | ∓56,822.7 | ∓56,840 | ∓56,840 | 0.5% |
| Oscillator maximum (mm, `LCTM=5 µs`) | 2.8742 | 2.87400 | 2.87400 | 0.1% |
| Oscillator minimum (mm, `LCTM=5 µs`) | −2.3551 | −2.35515 | −2.35515 | 0.1% |
| Oscillator at 25 ms (mm, `LCTM=5 µs`) | 1.9209 | 1.92041 | 1.92042 | 0.1% |

The cantilevers use a clamped root, a free in-plane tip, SHRF=5/6, β=1, a 1 µs step and a half-cosine displacement tabulated at 10 kHz. The beam uses QR=2. Fz is the negative sum of internal forces at the driven tip. With 100 kHz tables the FP64 results change to −161.16 N, −163.96 N and −31.55 kN respectively. These instantaneous reactions are sensitive to the acceleration jumps at the interpolation knots. The plates stay elastic under this stroke. Both refined plate values are close to the elementary bending estimate of −160 N. Separate material tests exercise yielding and failure.

**Oscillator timestep note.** In LS-DYNA R12, `DTINIT` on `*CONTROL_TIMESTEP` sets only the first cycle's step (allowing an uncapped discrete spring-mass system to jump to ~2.2 ms steps / 65 cycles total, giving `2.8696 / -2.3231 / +1.9681 mm` at `t = 24.46 ms`), whereas capping the R12 step to `DT = 5.0 µs` via `LCTM` (Field 6, `5,001` cycles) yields `2.8742 / -2.3551 / +1.9209 mm` (`t = 24.995 ms`), matching both the exact analytical solution `exp(-20t) sin(√99600 t) / √99600` (`1.920629 mm` at `25 ms`) and OpenExplicit (`1.92041 mm`, max error `0.000679 mm` across all 5,000 samples) within `0.026%`.

## M6 dynamic materials and loads

The [SI panel example](examples/m6_rc_panel.k) couples two selectively integrated CSCM bricks and two MAT_024 beam elements. The blast travels toward the top face. The bottom face has an absorbing boundary. This small case exercises the solver and restart path. Its coarse discretization is unsuitable for estimating structural capacity.

```sh
./build/openexplicit --check-deck examples/m6_rc_panel.k
./build/openexplicit --deck examples/m6_rc_panel.k --prec fp64 --threads 1 --steps 1100 --save-ckpt panel.bin
./build/openexplicit --deck examples/m6_rc_panel.k --prec fp64 --threads 4 --steps 1400 --load-ckpt panel.bin --vtk panel.vtk
ctest --test-dir build -C Release -R test_m6_dynamic_blast --output-on-failure -V
```

### Materials and erosion

- `*MAT_024` / `*MAT_PIECEWISE_LINEAR_PLASTICITY` accepts LCSS, inline EPS/ES pairs or SIGY and ETAN, in that order. Hardening curves must start at zero plastic strain. The final slope continues beyond the last point. LCSR overrides Cowper–Symonds, and rate curves hold their endpoint values. For VP=0 the steel update scales the current yield surface with the full symmetric rate, √(2 d:d / 3). The same update supports SRC and SRP on `*MAT_003`. FAIL and FS apply to equivalent plastic strain at a solid point or beam fiber.
- `*MAT_072R3` reads LCRATE from field 6 of card 3. A curve with a negative branch uses negative rates in tension. The enhancement factor is at least one and scales the pressure axis, deviatoric strength and tensile cutoff.
- `*MAT_CSCM_CONCRETE` uses a control card, PRED, then FPC, DAGG, UNITS. Nonpositive DAGG selects 19 mm. The unit indices 0 through 4 select GPa/mm/ms, MPa/mm/ms, MPa/mm/s, psi/in/s and Pa/m/s. Use consistent density, geometry, time and loading throughout the deck. The model converts the generated constants only. `*MAT_CSCM` and `*MAT_159` accept explicit shear, Rubin, cap, fracture energy and rate cards. The [CSCM implementation](src/common/cscm.hpp) uses the [FHWA equations](https://www.fhwa.dot.gov/publications/research/infrastructure/pavements/05062/chapt2b.cfm), a moving cap, a closest-point iteration over pressure and Lode angle, Duvaut–Lions relaxation, and a crack-band length of ∛V₀. The local integration uses at most 256 substeps per cycle. PRED initializes damage. ERODE above 1 requires both damage ≥ 0.99 and maximum logarithmic strain ≥ ERODE − 1.
- `*MAT_ADD_EROSION` checks MXPRES, MNPRES, SIGP1, SIGVM, MXEPS, MNEPS, EFFEPS, VOLEPS, EPSSH and FAILTM on solids and Johnson–Cook sections. Zero and EXCL omit a criterion. Pressure is positive in compression. VOLEPS uses signed log volume change, EPSSH the largest principal strain difference. EFFEPS uses equivalent plastic strain for steel, CSCM and M13 materials, and effective logarithmic strain otherwise. NCS counts simultaneous criteria. NUMFIP selects how many failed points delete the cell, with a default of one. For eight-point solids, 4, −50 and 0.5 all select four points. Partial failures persist. The solver retains lumped mass after deletion.

### Excitation and boundaries

- Use `*LOAD_SEGMENT` or `*LOAD_SEGMENT_SET` with `*SET_SEGMENT`. List the nodes with an outward normal. A positive pressure acts inward on the current area. Repeat the third node as the fourth for a triangle. AT delays the start of the curve. A mapped face becomes inactive when its last owning solid erodes.
- `*LOAD_NODE_POINT` and `*LOAD_NODE_SET` accept global force DOFs 1–3 and moment DOFs 5–7 on nodes with rotations. Rigid forces act at the rotating lever arm. `*INITIAL_VELOCITY` supports a node set, exempt set and `*DEFINE_BOX`. `*INITIAL_VELOCITY_NODE` sets individual rates. `*INITIAL_VELOCITY_GENERATION` selects all parts (0), a part set (1), a part (2) or a node set (3). Use global axes and PHASE=0. Rigid bodies project the initial velocities using mass and inertia.
- `*BOUNDARY_NON_REFLECTING` requires one adjacent deformable solid per face. AD=0 and AS=0 enable the longitudinal and shear impedances independently. Each half-kick uses current nodal velocities, physical density and initial elastic wave speeds.
- `*LOAD_BLAST_ENHANCED` with `*LOAD_BLAST_SEGMENT[_SET]` evaluates the positive phase of a stationary hemispherical (1) or free-air (2) burst. NIDBO selects the reference location of a node. The code fits pulses using the reference centroid and normal, then follows the moving area vector. The surface fits cover Z from 0.06 to 40 m/kg⅓. The [free-air table](src/common/conwep_blast.hpp) samples the [Kingery–Bulmash coefficients in ARL-TR-1310](https://ntrl.ntis.gov/NTRL/dashboard/searchResults/titleDetail/ADA322344.xhtml) at 90 geometric grid points from 0.37 to 100 ft/lbm⅓. The original electronic 90-row table was unavailable for a row-wise comparison. Near-field durations at the low end of the surface fit are particularly sensitive to extrapolation. Out-of-range faces and unsupported burst modes are rejected.
- Blast UNIT=2 uses kg/m/s/Pa. UNIT=1 uses lbm/ft/s/psi, 4 uses g/cm/µs/Mbar, 5 uses multipliers into lbm/ft/ms/psi, 6 uses kg/mm/ms/GPa and 8 uses g/mm/ms/MPa. **M6 maps both 3 and 7 to Mg/mm/s/MPa**. Check existing decks before import, since [LS-DYNA's unit table](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R13.pdf#page=3023) assigns 3 to inch-based units. Card 2 accepts DEATH in column 6 with NEGPHS=0 or 1, or in column 7 in the M6 layout.
- The sampled `applied_fx`, `applied_fy`, `applied_fz` resultant includes pressure, impedance, nodal and rigid forces. It excludes gravity, contact and internal resistance. The solver uses deck units throughout. The legacy output column names assume SI.

### M6 regression results

These are v1.0.0 AppleClang Release CPU FP64 results from [the M6 tests](tests/test_m6_dynamic_blast.cpp) using reconstructed decks and supplied R12 reference values. Both CPU precisions check the same acceptance bands. The reference values cover selected paths. General multiaxial CSCM response and the full scaled-distance range have no independent R12 validation here.

| Observable | R12 | OpenExplicit |
|---|---:|---:|
| CSCM compression, peak / end (MPa) | −40.11 / −37.66 | −40.28 / −38.36 |
| CSCM tension, peak / end (MPa) | 2.95 / 1.29 | 3.00 / 1.30 |
| CSCM compression at 250/s, peak (MPa) | −65.27 | −67.09 |
| MAT_024 at 2/s and 250/s, end (MPa) | 596.84 / 941.83 | 587.65 / 924.23 |
| MAT_003 at 2/s and 250/s, end (MPa) | 418.19 / 664.01 | 414.54 / 648.33 |
| Free air, normal, arrival / peak / impulse (ms, MPa, Pa·s) | 0.998 / 6.192 / 1335.0 | 0.998 / 6.187 / 1329.71 |
| Free air, 45°, same units | 0.998 / 3.872 / 947.65 | 0.998 / 3.872 / 944.98 |
| Surface, normal, same units | 0.882 / 9.868 / 2109.78 | 0.882 / 9.885 / 2105.09 |
| End / peak mechanical energy, free / absorbing | 0.997 / 0.0745 | 0.99985 / 0.00074 |

The wave test uses a 1 µs grid, zero bulk viscosity and kinetic plus recoverable elastic energy. The absorbing end returns substantially less energy than the supplied R12 case. The test checks the requested retention and absorption thresholds.

Structural checkpoint v3 stores the pulse parameters, all point histories, latched failures and the FP64 clock. The same deck reconstructs the load curves, owner lists and impedances. Changes to these inputs invalidate the checkpoint. The test checks byte equality across one and four CPU threads and across mid-pulse restart. CUDA builds add backend comparisons and a CUDA restart check.

## M5 input and compatibility

```sh
./build/openexplicit --check-deck main.k --json compatibility.json
./build/openexplicit --deck main.k --threads 4 --vtk final.vtk --json final.json
```

The [preprocessor](src/io/k_preprocessor.hpp) streams nested files, resolves quoted paths from the including file and include search directories, and rejects cycles. Parameter names are case-insensitive. Local parameters go out of scope when their file ends. Fixed-width fields are sliced before looking up `&name` or `&-name`, so the value cannot change the width of the next column. Expressions accept arithmetic, parentheses, powers (`**` or `^`), trigonometric functions, `atan2`, `sqrt`, `abs`, `exp`, `log`, `min` and `max`.

[check_k_deck](src/io/k_reader.hpp) parses the cards and counts nodes, solid, shell, beam, discrete and mass records, parts and curves before deletion. The CLI returns 0 for compatible syntax and keywords, 2 for unsupported keywords or element formulations and 1 for input errors. JSON includes counts by keyword and each blocker's file, line and reason. Only the explicit output and control allowlist in `Keyword::support` is ignored. The checker also accepts model fragments. `load_k_deck` resolves cross-references and geometry and rejects unsupported physics. A clean keyword report alone cannot establish numerical suitability.

## M5 solid domain

The structural solver accepts arbitrary mixtures of the following formulations. Use `mesh.forms[e]` to select one per element before calling `mesh.build_adjacency()`. An empty vector selects ELFORM 1. The connectivity still reserves eight slots per element. The builder sets unused slots to −1 and excludes them from node adjacency.

| ELFORM | Form | Material updates per cell | VTK cell |
|---|---|---|---|
| 1 | `Hex8_1Pt` with stiffness hourglass control | 1 | 12 |
| 2 | `Hex8_8Pt` with center dilatation | 8 | 12 |
| 10 | `Tet4_1Pt` | 1 | 10 |
| 13 | `Tet4_NodalPressure` with material-specific nodal averaging | 1 | 10 |
| 15 | `Wedge6_2Pt` with mean dilatation | 2 | 13 |

`solid_materials` holds material configurations. `solid_material_id[e]` selects the configuration, and `model.cfg` supplies global integration controls. Models with an empty table continue to use `cfg` for material properties. The reader groups cells by form and material, preserves the external EIDs in `solid_ids`, and reorders inline initial histories with the cells. `state.solid_ip_state` stores the individual integration point histories for forms 2 and 15 in element order. `state.solid_state` stores volume-averaged stresses for those cells. Structural checkpoints include all these histories and the rigid states. The v4 loader accepts compatible version 1, 2 and 3 files.

The signed accelerations in `load_body_x`, `load_body_y` and `load_body_z` include the negative sign of the deck's base acceleration. For `*LOAD_BODY_PARTS`, only the selected parts' physical mass participates, even at shared nodes. In the C++ API, assign the part IDs to `part_sets[psid]` and set `load_body_psid`. Each `SectionPlane{point,normal,psid}` in `section_planes` uses a normalized reference normal. The deck supplies a point and a second point on that normal. A zero PSID selects all elements. Samples contain the legacy `section_y` cuts first, then the general planes.

## M5 regression cases

The original M5 R12 input files were unavailable. The figures below compare reconstructed CPU FP64 tests with the supplied target values. The [column test](tests/m5_column.hpp) uses an 80 × 240 × 80 mm specimen, 2 × 11 × 2 cells, one steel layer followed by five layers each of 40.43 and 55 MPa concrete, damping 200 s⁻¹ and a 101-point quintic stroke. The mesh and hourglass coefficient were selected after comparison with the targets. With QM = 0.025 the peak and final reactions were 282.07 and 207.80 kN, against targets of 274.7 and about 206 kN. The corresponding section forces were 281.90 and 207.78 kN. Changing QM alone to 0.05 gave 300.79 and 267.55 kN in the trial. These values document parameter sensitivity. Independent validation requires the original specimen, mesh, controls and force histories.

The [bending test](tests/m5_solids.hpp) uses 2 × 10 × 2 bricks or conforming splits of each brick into two prisms or six tetrahedra. It fixes the base and applies a 10 mm transverse displacement in 10 ms. J2 inputs are E = 200 GPa, ν = 0.30, yield strength 300 MPa, tangent modulus 1 GPa, β = 0.5 and density 7800 kg/m³.

| ELFORM | Base shear, CPU (kN) | Supplied R12 (kN) |
|---|---:|---:|
| 2 | 32.95 | 31.39 |
| 15 | 33.11 | 33.20 |
| 10 | 115.84 | 111.29 |
| 13 | 44.49 | 44.66 |

## M3d residual capacity

The [RC column builder](src/common/rc_column.hpp) and [Python generator](tools/gen_m3d_rc_column_deck.py) share three default specimens. Run the same pushdown through the built-in model and the keyword reader with these commands.

```sh
./build/openexplicit --rc-column crater --threads 4 --csv native.csv --sample-every 1
python3 tools/gen_m3d_rc_column_deck.py --preset crater --out rc_crater.k
./build/openexplicit --deck rc_crater.k --threads 4 --csv deck.csv --sample-every 1 --vtk crater.vtk
```

The default 160 × 480 × 160 mm column has a fixed base, 40 mm concrete cubes, four 16 mm longitudinal bars and five 8 mm hoops. The 6.28 kg loading plate travels 4 mm in 15 ms along a quintic smooth step tabulated at 101 points. The first 0.5 mm closes the initial gap. The plate can rotate about Z. Negative rotation moves the +X edge down. In the C++ API, pass an [`RCColumnSpec`](src/common/rc_column.hpp) to `make_rc_column<double>(RCDamagePreset::Crater, spec)` to change the mesh, cage cover, hoop spacing in layers, stroke, timing, clearance or initial damage.

| Preset | Concrete on the +X side | Peak normal reaction (kN) | Final RZ (rad) | Final steel share at mid-height |
|---|---|---:|---:|---:|
| `intact` | 192 intact elements in all | 1622.17 | ≈ 0 | 25.73% |
| `pre_damaged` | 48 of 192 cells start at λ = 0.00035 between Y = 120 and 360 mm | 1491.01 | −0.002724 | 29.24% |
| `crater` | 32 cells removed between Y = 160 and 320 mm, leaving 160 | 830.68 | −0.011077 | 49.55% |

These are v1.0.0 four-thread CPU FP64 results without database step alignment. Enabling `--db-dir` in [case 07](#m10-validation-matrix) gives 830.80 kN for the crater. All 68 beams remain present in each specimen. CBIS points in the crater have no host. Steel share is the rebar axial force divided by the sum of both compressive forces at Y = 240 mm. The solver tracks the peak over every cycle in the current invocation, independently of the CSV interval. For a split run, take the larger peak from the two invocations.

For an independent R12 comparison, run `lsdyna_mpp_sp_msmpi.exe i=rc_crater.k` in a separate directory. The generated deck requests RCFORC, SPCFORC, RBDOUT and SECFORC at 10 µs intervals. Section IDs 101–103 report concrete and 201–203 reinforcement at Y = 120, 240 and 360 mm. Align the output times and force signs before comparing peaks. The tests compare OpenExplicit's generated-deck and built-in paths. The M10 reference for the crater is the supplied SCNet R12 run.

Two details matter when importing other decks.

- The generated plate fixes X and Z with `CON1=6` and uses `CON2=0` with explicit zero motions for RX and RY. The reader follows the supplied deck convention that `CON2=0…3` leaves RZ free and `4…7` locks RZ. [R12 Vol. II, p. 2-206](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_II_R12.pdf#page=272) defines 3 as a Z lock and 4 as an X/Y lock. Check these two values when transferring a plate.
- The generator places `VOLEPS` in field 6 of the first `*MAT_ADD_EROSION` card, following [R12 Vol. II, p. 2-67](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_II_R12.pdf#page=133). Field 5 selects effective strain. The legacy compact K&C layout with five fields, a fifth value above 1 and a positive MXEPS still selects VOLEPS.

## M4 execution and file formats

`--threads 1` is the default. Use a positive count, `0` or `auto` to select the CPU pool size. The latter two use hardware concurrency with a minimum of one thread. Both the bar solver and the coupled solver keep the Gather reduction order fixed. Atomic scatter can change the low bits of a sum. The thread count is independent of checkpoint compatibility.

```sh
./build/openexplicit --deck rc_crater.k --steps 4500 --threads 1 --save-ckpt split.bin
./build/openexplicit --deck rc_crater.k --load-ckpt split.bin --threads 4 --json final.json --vtk final.vtk
```

The examples use SI units. A third beam node supplies a director. Contact and beam-in-solid coupling operate on the corresponding domain. The legacy top plate uses a dedicated interface. General contact cards use the [M8 interface list](#m8-general-3d-contact).

The reader accepts comma-separated and fixed-width cards, delayed references and noncontiguous external IDs. Supply topology and materials alongside any `*INITIAL_STRESS_SOLID`, `*INITIAL_STRESS_BEAM` or `*INITIAL_STRESS_SHELL` records. Omitted records start unstressed. In-memory histories are indexed in deformable element order and participate in the checkpoint fingerprint. The separate file-based history API below still expects complete records.

```cpp
#include "io/k_reader.hpp"
#include "io/vtk_writer.hpp"
#include "cpu/structural_cpu.hpp"

void run_deck(const std::string& path) {
    fhy::DeckInfo info;
    auto model = fhy::load_k_deck<double>(path, &info);
    model.cfg.threads = 4;
    auto result = fhy::solve_structural_cpu(model);
    fhy::write_vtk_unstructured("final.vtk", model, result.state);
}
```

The [VTK writer](src/io/vtk_writer.hpp) exports the deformable grid in legacy ASCII format. Points already include the reference translation and physical displacement. Applying a second warp by the displacement vector would double the displacement. Mixed solids precede lines and shell faces. Dead cells retain their connectivity with `alive=0` and zero pressure and von Mises stress. The damage scalar stores K&C delta, active CSCM damage, J2 equivalent plastic strain or the maximum beam or shell point plastic strain. The bar overload takes a mesh, configuration and checkpoint.

The CSV and JSON mid-section values use the middle entry of the section list (upper middle for even counts). Without section planes they are zero. The terminal table uses mm and kN, and machine-readable files use SI units. Loop timing excludes setup and final state export. Elapsed wall time includes parsing, checkpoint I/O and VTK output through the start of reporting.

## M5 rigid bodies and nodal clusters

Each [`RigidBodySpec`](src/common/rigid_body.hpp) defines one body. The reader merges slave parts into their master before computing the center of mass and inertia. Rigid solids supply point masses at their corners. A rigid circular beam contributes half its mass at each end and adds its mass times D²/16 to the scalar `rotary_inertia`. Shared nodes, extra nodes and `*CONSTRAINED_NODAL_RIGID_BODY` (CNRB) members also contribute the physical mass of their attached deformable elements, including beam rotary inertia. A deformable node can belong to one body. The body controls its member velocities and displacements. Apply rigid constraints and motions directly to the body.

For example, this C++ model moves all nine top nodes as a rigid cap through 1.2 mm in 15 ms.

```cpp
#include "cpu/structural_cpu.hpp"

int main() {
    using namespace fhy;
    StructuralModel<double> m;
    m.solid = make_bar<double>({2,9,2,0,.08,.36,.08});
    auto& cap = m.rigid_bodies.emplace_back();
    cap.pid = 200;
    for (int n=0; n<m.solid.node_count(); ++n)
        if (m.solid.bc[n]&Top) cap.solid_nodes.push_back(n);
    cap.locks = rigid_locks(6,7);
    cap.motions.push_back({1,2,{{0,0},{.015,-.0012}}});
    m.cfg.tend = .015;
    auto result = solve_structural_cpu(m);
    return result.state.rigid_bodies[0].u_cm.y == -.0012 ? 0 : 1;
}
```

Use zero-based solid and beam indices in `solid_nodes` and `beam_nodes`. Standalone point entries take a position, mass and optional gravity-participating mass. Body loads and motions use global axes 0–2 for translations and 3–5 for rotations. The corresponding deck DOFs are 1–3 and 5–7. For [global SPC codes](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=935), `rigid_locks(CON1,CON2)` translates the two direction codes into a bit mask. The example locks X, Z and all rotations. The dedicated M3 contact plate retains its Y/RZ integrator and card conventions. For a legacy plate coupled to rigid loads or attachments, the reader sets `contact_body` to the body's index. The contact search then follows the quaternion and transfers the force and full moment about the body center.

`RigidMotion{axis,vad,curve,birth,death}` prescribes velocity (0), acceleration (1) or displacement (2). The motion overrides the axis lock during its active interval. Steps end at each birth and death even with a fixed nominal timestep. When the motion ends, a locked axis holds position and a free axis resumes force-driven motion. For a purely rigid model with no element CFL limit, the default nominal step is `cfg.tend / 1000`. Set `cfg.dt` explicitly for timestep refinement.

`result.state.rigid_bodies` and each sample's `rigid_bodies` follow model order. They store FP64 center displacement and velocity, global angular velocity, a normalized scalar-first quaternion mapping body vectors to world vectors, and integrated global spin components. Use the quaternion for orientation. The force and moment fields give the applied loads minus the member resistances at the second kick. A compressed top cap therefore reports a positive Y force. Checkpoints preserve these states. The [rigid tests](tests/m5_rigid.hpp) check the merged two-block solution and track rotational kinetic energy and the world angular momentum vector throughout an asymmetric free spin.

## Coupled example

This example presses a plate onto a 40 × 60 × 40 mm concrete prism containing three 20 mm rebar elements. The bar and plate coordinates share the mesh's local frame. All inputs use SI units.

```cpp
#include "cpu/structural_cpu.hpp"
#include <iostream>

int main() {
    using namespace fhy;
    StructuralModel<double> m;
    m.cfg.material = MaterialModel::KCConcrete;
    m.solid = make_bar<double>({2,3,2,0,.04,.06,.04});
    m.beam_x = {{.006,0,0},{.006,.02,0},{.006,.04,0},{.006,.06,0}};
    m.beams = {{0,1},{1,2},{2,3}};
    m.beam_bc = {FixY,0,0,0};
    m.cbis = true;
    m.contact = true;
    m.plate = {{-.004,.07,0},{.03,.01,.03},5,.02,true};
    m.plate_uy = {{0,0},{.0004,-.0002}};
    m.damping_global = {{0,15},{.00023,90}};
    m.load_body_y = {{0,-9.81}};
    m.dt2ms = -3e-6;
    m.section_y = {.015,.035};
    m.cfg.tssfac = .55;
    m.cfg.sample_every = 7;
    m.cfg.steps = 71;
    auto first = solve_structural_cpu(m);
    save_structural_checkpoint("coupled.bin",first.state);
    m.cfg.steps = 173;
    auto state = load_structural_checkpoint("coupled.bin",m);
    auto final = solve_structural_cpu(m,&state);
    for (const auto& s : final.samples) {
        const auto& cut = s.sections.front();
        std::cout << s.time << ' ' << s.plate.theta_z << ' '
                  << cut.concrete_axial_force << ' ' << cut.rebar_axial_force << '\n';
    }
}
```

For CUDA include `gpu/structural_gpu.hpp` and call `solve_structural_gpu`. Reference preprocessing builds the CSR lists, masses, candidate faces and original CBIS hosts on the CPU. For mechanical-only solves the host checks the clock in batches of up to 128 steps. [Coupled solves](#explicit-cuda-coupling) use up to 64 steps. Output and control events can shorten a batch. The final state is downloaded at exit.

## Model conventions

- Node and element indices are zero-based. Solids use corner-major connectivity. `beam_x`, plate center and section coordinates all exclude `Mesh::origin_y`. Supply solids, beams, rigid bodies or a combination. Each beam has its own material and an optional global vector `orient` pointing toward local y.
- The default circular beam has diameter 16 mm, density 7800 kg/m³, E = 160 GPa, ν = 0.3, yield stress 410 MPa, tangent modulus 1.5 GPa, β = 0.5 and failure strain 0.14. Each end receives half the mass with scalar rotary inertia equal to its mass times D²/16. The four local fibers each carry A/4. A failed fiber carries no force. All four must fail to delete the beam.
- Set `solid_bc` and `beam_bc` using bitwise combinations of `FixX`, `FixY`, `FixZ` and, for beams, `FixRX`, `FixRY`, `FixRZ`. An empty solid mask inherits the mesh's bottom Y and X/Z locks. The Top flag alone leaves the surface free. A motion entry such as `m.beam_motion.push_back({3,1,{{0,0},{.02,-.004}}})` overrides the corresponding fixity. Axes 0–2 specify translations and 3–5 give integrated global angular rates in radians. Reference displacements start at zero. A nonzero initial nodal displacement is applied in the first drift.
- Curves use strictly increasing times, linear interpolation and constant extrapolation. A velocity-only plate curve is integrated to obtain its displacement. If both plate curves are given, displacement controls geometry and velocity controls relative rates. `damping_global` overrides `cfg.damping`. Gravity multiplies physical nodal mass. Physical mass includes rigid point masses and the deformable domain. Added mass is reported for the deformable domain. The prescribed plate has its own mass and Izz.
- With automatic stepping, each live element updates its CFL estimate every step. A negative `dt2ms` increases an element's retained mass ratio to at least `(|dt2ms| / dt_element)^2`. The automatic step is at least `cfg.tssfac * |dt2ms|` except when clipped to the end time. A positive `cfg.dt` explicitly selects a fixed step. Deleted elements retain nodal inertia.
- CBIS uses each unique end node plus `ncoup` equally spaced interior points per element (default 2). Half-segment tributaries at the endpoints share the physical beam mass without changing the mass matrix. A shared face uses the lowest containing EID. Deletion removes that host permanently. A shared beam node retains only surviving incident tributaries.
- The M3 plate uses reference upward faces and their current positions. Erosion exposes underlying faces. Plate `nx,nz` count bottom sampling intervals. `plate.force` is the world resultant, `plate.normal_force` the scalar normal reaction and `plate.friction_force` the world tangential vector. The Coulomb bound applies to that vector. A tilted normal contributes to the total horizontal force. `theta_z` is in radians and `omega_z` is staggered at the half step.
- A cut projects the resisting forces at the positive-side nodes of each intersected element onto the normal and negates their sum, giving positive compression. A node exactly on the plane belongs to the lower side. The values include the solid's viscosity and hourglass resistance. Use interior cuts. An oblique element is treated as a discrete cut through its connectivity.
- Set `initial_stress_solid` for M3a K&C cards and `initial_stress_beam` for [R12 beam cards](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=2601). They may name the same file. Supply exported coordinates and one record per element. Beam EIDs default to index + 1 or use `beam_ids`. The beam reader supports RULE 2, NPTS 4, LOCAL 0, LARGE 1, NHISV 5, NAXES 12. It reconstructs the trace-free backstress and accepts two transverse directors per end in node-major or director-major order. This legacy file API uses synthetic fixed-width and free-format fixtures. The [structural deck reader](#database-selection-and-springback) supports additional R12 layouts.
- Binary restart uses the same precision and native little-endian record layout. It restores forces, deletion flags, mass ratios, beam directors and fibers, all solid history, plate motion and tangential springs. Reference bindings are reconstructed from the checked input model. `cfg.steps` or `cfg.tend` is an absolute target. Use a step boundary for exact splits. A time-clipped partial run can have a different integration grid. Probes, cadence and assembly mode may change. Gather uses fixed summation order. CUDA Atomic summation can vary in the last bits.

## Checks and reference comparison

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release -V
```

The CPU FP64 results below use the input geometry and time curves from the R12 comparison cases. R12 numbers are the supplied references. These results do not include a fresh LS-DYNA run. The new CUDA comparisons compile conditionally when CMake finds CUDA and require an NVIDIA device for execution.

| Quantity | OpenExplicit | Reference |
|---|---:|---:|
| Cantilever elastic stiffness / (3EI/L³) | 1.00379 | 1 |
| Cantilever reaction, moment at 15 mm | 1839 N, 355.1 N·m | 1807 N, 355 N·m |
| Pinned column maximum over all steps | 48.69 kN at 5.21 ms | requested 33.5–38.5 kN |
| Pinned column maximum on 0.4 ms output grid | 48.69 kN | full R12 series unavailable |
| Pinned column maximum on 2 ms print grid | 34.73 kN | supplied 35.98 kN |
| Pinned column force at 4 mm shortening | 15.88 kN | 16.99 kN |
| Three composite axial stiffness cuts | 399.86–402.66 MN/m | 400.85 MN/m |
| Eccentric plate final rotation | +0.1939 rad | positive |
| Maximum tangential / normal force | 0.3000 | ≤ 0.3 |
| Maximum absolute global horizontal resultant / normal force | 0.3780 | includes tilted normal |

**The full-resolution buckling maximum exceeds the requested interval.** The reference driver requests SPCFORC every 0.4 ms and prints every fifth record in a 20 ms run. Only the printed cadence misses the transient near 5.2 ms. The CTest checks the printed comparison, the post-buckling force, and convergence of the full peak when halving the time step. Reducing TSSFAC from 0.8 to 0.2 changes the maximum from 48.695 to 48.700 kN. A comparison against the full R12 SPCFORC history is still open.

## M16 portable backend and inspection

```sh
cmake -S . -B portable -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_DYNAMIC_CUDA_PLUGIN=ON
cmake --build portable --config Release --target test_m16_hardware_plugin --parallel 4
ctest --test-dir portable -C Release -R test_m16_hardware_plugin --output-on-failure
./portable/openexplicit --detect-hardware --json
./portable/openexplicit --check-deck examples/m9_impact.k --json
./portable/openexplicit --peek-lines examples/m9_impact.k:42:2
```

Use `portable/Release/openexplicit.exe` with a multi-configuration Windows generator. A machine with the toolkit and no GPU needs an explicit architecture such as `-DCMAKE_CUDA_ARCHITECTURES=89`. Without the toolkit, dynamic builds for Linux and Windows can still discover a separately staged matching plugin. The default option is OFF. The original CUDA test executables continue to link `fhy_gpu` directly. CTest registers 23 base tests, plus `cuda_smoke` on CUDA builds or `test_m17_metal_gpu` on Metal builds. Run the entire CUDA suite only with a usable device.

### Loader and inventory

The [loader](src/gpu/cuda_plugin_loader.cpp) probes the system NVIDIA driver and initializes the driver API before opening a module. Linux looks for `libcuda.so.1` and a sibling `libopenexplicit_cuda.so`. Windows uses the system `nvcuda.dll` and sibling `openexplicit_cuda.dll`. macOS reports no CUDA backend. Set `OPENEXPLICIT_CUDA_PLUGIN_PATH` to the exact trusted module or its directory to override the sibling lookup. An invalid override suppresses the sibling lookup. A CPU solve needs no driver probe.

The portable executable has no direct CUDA library dependency. The shared module links the CUDA runtime statically. The [C ABI table](src/gpu/cuda_plugin_api.hpp) returned by `openexplicit_cuda_api` contains a version, inventory function, FP32 and FP64 bar and structural entry points and implicit GPU operations. The loader checks the version and every function slot. Solver inputs and results are opaque C++ objects. **Distribute the CLI and plugin from the same build** with matching layouts, compiler, STL and runtime. Solver exceptions become bounded error strings at the module boundary.

Without a usable CUDA or Metal device, the dynamic build falls back to CPU for `--backend gpu` before the solve starts. A warning goes to stderr. An explicit thread count is retained, otherwise the pool uses hardware concurrency. The run summary records the actual backend. Errors during an active GPU solve propagate to the caller. Retrying a partially written run automatically could duplicate output.

| Hardware JSON field | Interpretation |
|---|---|
| `os`, `arch`, `cpu_cores` | Platform, executable architecture and logical CPUs reported by the standard library, minimum 1. |
| `ram_total_mb`, `ram_available_mb` | Physical memory and estimated available memory in MiB. macOS uses free plus inactive pages. |
| `cuda_driver_available` | Driver library opened. Driver initialization and device enumeration may still fail. |
| `cuda_plugin_loaded` | A valid dynamic module reported a usable device. Always false with static linkage. |
| `cuda_available` | The solver can use CUDA. The driver may enumerate hardware even without the plugin. |
| `metal_available` | The solver found a supported Apple GPU with unified memory. |
| `gpus` | Combined device list. Each entry has `backend`, `index`, `name` and `vram_total_mb`. CUDA entries retain `vram_free_mb` and `compute_cap`. Free capacity may be zero when a device context cannot be queried. |
| `metal_gpus` | The same Metal entries as in `gpus`, including `"backend":"metal"`, `unified_memory` and `max_threads_per_group`. On Metal, `vram_total_mb` is the recommended working set in MiB. The GPU shares physical RAM with the CPU. |

The [M16 CLI test](tests/test_m16_hardware_plugin.cpp) exercises missing-plugin fallback and checks numerical agreement on a GPU-equipped dynamic build. On Linux, `python3 tests/m16_mock_loader.py portable/openexplicit` also checks discovery order, missing symbols and ABI mismatch using test libraries in a temporary directory. The fixtures exercise dispatch only.

### Preflight memory estimates

The `counts` object contains `nodes`, `elements`, `solids`, `beams`, `shells`, `discretes`, `masses`, `parts` and `curves`. The original flat fields remain available. The [estimator](src/common/hardware_info.hpp) multiplies each raw record count by its row weight in bytes, sums the products, rounds up to whole MiB and applies a 16 MiB floor.

| JSON field | Node | Solid | Beam | Shell | Discrete | Mass |
|---|---:|---:|---:|---:|---:|---:|
| `estimated_cpu_ram_mb` | 352 | 1024 | 1152 | 1536 | 256 | 128 |
| `estimated_gpu_vram_fp32_mb` | 224 | 608 | 640 | 896 | 160 | 64 |
| `estimated_gpu_vram_fp64_mb` | 424 | 1152 | 1104 | 1664 | 288 | 96 |

A MirrorFull-sized planning case with 1,200,000 nodes, 1,200,000 solids and 17,774 beams yields 1,595 MiB CPU, 963 MiB FP32 GPU and 1,823 MiB FP64 GPU. These are illustrative explicit-dynamics budgets. Actual peaks vary with topology, history slots, contacts, parser buffers, output and implicit fill-in. A job below the estimate threshold can still run out of memory.

For a blocker pass its reported `file` and one-based physical `line` to `--peek-lines FILE:LINE[:RADIUS]`. It reads the original include before parameter replacement, preserving indentation and blank lines. The default radius is 3, and 0 returns just the selected line. The response contains `file`, `line`, `start_line` and `lines` with `num`, `text` and `highlight`. Missing files and invalid lines return 1.

See the [desktop guide](desktop/README.md) for process isolation, live controls, the 1× preview, restart handoff and SSH output retrieval.

## M17 Apple Silicon Metal

On macOS, CMake enables `OPENEXPLICIT_ENABLE_METAL` by default. The [Objective-C++ implementation](src/gpu/metal_backend.mm) links the system Metal and Foundation frameworks. The first solve compiles the [embedded MSL kernels](src/gpu/metal_kernels.hpp) through `newLibraryWithSource`. No separate GPU SDK, driver installation or offline shader build is required. Other platforms and builds with `-DOPENEXPLICIT_ENABLE_METAL=OFF` omit the Metal target.

```sh
cmake -S . -B build_metal -DCMAKE_BUILD_TYPE=Release
cmake --build build_metal --target test_m17_metal_gpu --parallel 4
./build_metal/openexplicit --backend metal --detect-hardware --json
./build_metal/openexplicit --backend metal --prec fp32 --mesh s --material j2 \
  --delta 0.002 --ramp 0.020 --tend 0.010 --save-ckpt j2.bin
./build_metal/openexplicit --backend cpu --prec fp32 --mesh s --material j2 \
  --delta 0.002 --ramp 0.020 --tend 0.020 --load-ckpt j2.bin --vtu j2.vtu
OPENEXPLICIT_REQUIRE_METAL=1 ./build_metal/test_m17_metal_gpu
```

The [M17 cantilever](examples/m17_hex8.k) uses 40 eight-point Hex8 elements and a transverse nodal load. Keep the included `m12_cantilever.inc` beside it when opening the deck in Desktop.

### Selecting a backend

| `--backend` | Selection |
|---|---|
| `cpu` | Default. CPU and CUDA both default to FP64 and accept FP32. |
| `cuda` | Require a usable CUDA backend. |
| `metal` | Require Apple Metal and a supported model. Omitted precision selects FP32. An explicit FP64 request fails. |
| `gpu` | Prefer usable CUDA, then Metal. With only Metal available, explicit FP64 fails. The portable build retains CPU fallback for unavailable hardware or unsupported model features. |
| `auto` | Try CUDA and then Metal. Fall back to multi-thread CPU for missing hardware, unsupported Metal models or FP64 on a Metal-only system. CPU fallback retains explicit precision and thread settings. With neither specified, it selects FP64 and all logical CPUs. |

### Model limits and numerical behavior

The [C++17 API](src/gpu/metal_backend.hpp) exposes `probe_metal_gpus()`, `metal_gpu_available()`, `solve_metal_bar_fp32` and `solve_metal_structural_fp32`. Call `metal_supports_structural(model, &reason)` on the assembled model to check compatibility. General `--check-deck` success alone cannot establish backend support.

- Explicit Hex8 solids support reduced integration with stiffness hourglass control (`ELFORM=1`, `IHQ=4`) and eight-point integration (`ELFORM=2`). Materials include elastic `MAT_001`, J2 `MAT_003` and `MAT_024` with piecewise and rate options, and K&C `MAT_072R3`. J2 failure strain, native K&C erosion and `MAT_ADD_EROSION` are supported, including partial failure at individual integration points.
- Supported inputs include SPCs, prescribed motion, nodal and body loads, and global damping. See [M21](#m21-r12-regression-and-metal-v2) for mixed solids, CSCM, surface loads and current exclusions. This excludes the built-in RC column presets.
- `MTLResourceStorageModeShared` buffers hold nodal and element fields and histories. Gather uses a fixed CSR corner order. Atomic uses a compare-and-swap loop for FP32 force additions and can vary in the last bits. Command batches run up to 64 steps, limited by CFL updates, sampling and outputs.
- The host advances the clock in FP64. GPU fields use FP32 with compensated energy accumulation. Reference coordinates and displacements stay separate. The output writer forms `X0 + u` once at physical scale.
- CPU and Metal use the same FP32 checkpoint format. Keep the mesh and physical inputs unchanged and raise the cumulative step or time target. Split at a step boundary for direct comparisons. Clipping a step at an intermediate end time can change the subsequent grid. The existing `--ipc-jsonl`, `--control-file`, VTU/PVD, d3plot and binout paths use the common output interfaces.

### Verification

[The M17 test](tests/test_m17_metal_gpu.cpp) checks the CLI inventory and unsupported-model diagnostics. On a live GPU it compares elastic and J2 bars against CPU FP32 at a relative tolerance of `1e-4`, exercises translation and checkpoint restart, and checks K&C compression through softening at `1e-3`. The benchmark reports wall time and `ns/zone-cycle` for 100,000 Hex8 elements over 500 steps, comparing Gather and Atomic on Metal and multi-thread CPU.

When no device is visible, the test prints `METAL_DEVICE_UNAVAILABLE_SKIP`. The test runs the embedded shader bodies with a serial AppleClang harness. It also uses `xcrun metal` if installed. Otherwise it checks pointer address spaces and atomic signatures through AppleClang’s OpenCL C++ frontend. The host checks cannot establish native Metal compilation, GPU numerical agreement or throughput. Set `OPENEXPLICIT_REQUIRE_METAL=1` for hardware acceptance so a missing device fails the test.

**M17 / v2.1.0 Apple M5 live hardware measurements** (`OPENEXPLICIT_REQUIRE_METAL=1`, 10-core Apple M5, 16 GB unified memory, `12,124 MiB` recommended Metal working set, `100,000` Hex8 × `500` steps = `50,000,000` zone-cycles, `FP32`, solver wall time including setup):

| Case | 10-Thread CPU wall / ns·zc⁻¹ | Apple M5 Metal wall / ns·zc⁻¹ | Speedup |
|---|---:|---:|---:|
| Elastic · Gather | `1.585 s` / `31.70 ns` | `0.358 s` / `7.15 ns` | `4.43×` |
| Elastic · Atomic | `1.663 s` / `33.27 ns` | `0.324 s` / `6.47 ns` | `5.14×` |
| J2 Plasticity · Gather | `1.748 s` / `34.97 ns` | `0.399 s` / `7.97 ns` | `4.39×` |
| J2 Plasticity · Atomic | `1.841 s` / `36.82 ns` | `0.366 s` / `7.32 ns` | `5.03×` |

The M17 checks passed on Apple M5 for M1 Elastic Gather (`+3 m` and `+100 m` exact checkpoint byte identity), M2 mixed-hardening J2 (`< 1e-4` full stress/epsp/backstress L2 error; bit-identical Metal→Metal restart; seamless Metal↔CPU FP32 exchange), M3a K&C concrete softening (`< 1e-3`), and mixed `ELFORM=1/2` + `NUMFIP` partial deletion structural decks.

## M18 Mesh import and CFL diagnostics

[Format dispatch](src/io/deck_reader.hpp) recognizes `.inp` and `.msh` case-insensitively and retains the keyword reader for other extensions, including `.k`, `.key` and `.dyn`. `check_k_deck` and `load_k_deck` remain available. Use consistent SI units. No unit conversion is inferred.

```sh
./build/openexplicit --check-deck examples/m18_abaqus_cantilever.inp --json
./build/openexplicit --deck examples/m18_abaqus_cantilever.inp --vtu static.vtu
./build/openexplicit --mesh-quality examples/m18_gmsh_beam_v4.msh --json --export-initial-vtu initial.vtu
./build/openexplicit --deck examples/m18_gmsh_beam_v4.msh --gmsh-config examples/m18_gmsh_beam_config.json --json beam.json
```

Preflight adds `deck_format` (`lsdyna`, `abaqus`, `gmsh`) alongside the existing counts, memory estimates and keyword groups. Both inspection commands print JSON with bare `--json`, or write `--json FILE` and print a summary. Exit 2 indicates an unsupported blocker with file, line, keyword and reason. Exit 1 indicates syntax, I/O or option failure. Completed quality inspection returns 0 even for inverted cells. Check `inverted_count` before relying on a time step. Solving still rejects unsupported inputs. The LS-DYNA continuation package requires a keyword source. For other inputs, runtime `sw3` exports a standalone dynain snapshot.

### Abaqus input subset

The [preprocessor](src/io/abaqus_preprocessor.hpp) handles BOM, CRLF, `**` lines, case-insensitive keywords, comma-separated options and continued headers or incomplete data rows. `*INCLUDE, INPUT=...` resolves relative to the active file and rejects cycles. `*PARAMETER` accepts numeric scalar definitions for `<name>` substitutions in data and options.

The [reader](src/io/abaqus_reader.hpp) supports `*HEADING`, flat meshes and `*PART` / `*ASSEMBLY` / `*INSTANCE` with matching end cards. Instance translation precedes axis rotation in degrees. Instance-local node and element IDs receive separate offsets. Set names are uppercase internally. `*NODE` accepts two or three coordinates, `NSET` and Cartesian coordinates. `*ELEMENT` accepts `ELSET`. `*NSET` and `*ELSET` support lists, `GENERATE`, `INSTANCE` and qualified references such as `Inst-1.Tip`.

| Abaqus type | Structural mapping | Section |
| --- | --- | --- |
| C3D8R, C3D8, C3D8I | One-point Hex8 for R, eight-point Hex8 for the others. Incompatible modes are omitted. | `*SOLID SECTION` |
| C3D4, C3D6 | Nodal-pressure Tet4 (13), two-point Wedge6 (15) | `*SOLID SECTION` |
| S4 / S4R, S3 / S3R | Quad4 (2), Tri3 (4) | `*SHELL SECTION` with thickness and optional 2–9 points |
| B31 | Beam (1) | `*BEAM SECTION` with RECT, CIRC, BOX or I dimensions and optional local Y guide |
| T3D2 | Truss (3) | `*SOLID SECTION` with area (default 1) |
| MASS | Isotropic nodal mass | `*MASS, ELSET=...` with one positive mass |

RECT takes width and height, CIRC takes radius, BOX takes width, height and left, bottom, right, top thicknesses. I takes origin height, depth, bottom and top widths, bottom and top thicknesses and web thickness. Section assignments must cover every element once. Structural materials use `*MATERIAL, NAME=...`, constant `*DENSITY` and isotropic `*ELASTIC` (E, ν). Optional `*PLASTIC` rows give yield stress and increasing plastic strain starting at zero, mapped to isotropic J2 hardening as in MAT_024.

- `*BOUNDARY` accepts a node or set, DOFs 1–6, ENCASTRE, PINNED, XSYMM, YSYMM and ZSYMM. Nonzero displacement or velocity and `*CLOAD` use an optional `*AMPLITUDE`. TABULAR is linear between samples. SMOOTH STEP uses 128 linear segments per quintic span. `*INITIAL CONDITIONS, TYPE=VELOCITY` sets nodal rates.
- `*DLOAD` accepts one GRAV vector (all elements or a selected region) and pressure with optional amplitude. Solid P defaults to P1. Use P1–P6 on hexes, P1–P4 on tets and P1–P5 on wedges. Positive solid pressure acts inward. Shell P and P1 follow the element normal, P2 reverses it.
- Supply one `*STEP` / `*END STEP` procedure or a [supported two-step chain](#m22-preload-damping-and-frequency-response). `*STATIC` and implicit `*DYNAMIC` take initial increment, period, minimum and maximum increment. [`*STATIC, RIKS`](#proportional-static-continuation) selects M19 arc length. Implicit dynamics uses Newmark or HHT with ALPHA. `*DYNAMIC, EXPLICIT` takes `[fixed dt], period`. `*FREQUENCY` and `*BUCKLE` take a mode count. Solver-specific eigensolver selection and normalization use OpenExplicit defaults.
- `CompatIgnored` covers `*OUTPUT`, `*NODE OUTPUT`, `*ELEMENT OUTPUT`, `*HISTORY OUTPUT`, `*PREPRINT`, `*NODE PRINT`, `*EL PRINT`, `*FILE OUTPUT`, `*ENERGY OUTPUT`, restart output and empty `*SYSTEM`. Transformed systems, `*RESTART, READ`, unsupported physics such as `*USER MATERIAL` and `*COHESIVE SECTION`, or unsupported types such as C3D20R and CPE4 block import.

### Gmsh and physical groups

The [Gmsh reader](src/io/gmsh_reader.hpp) accepts ASCII 2.2 and 4.1 with physical names and 4.1 entities. Types 1, 2, 3, 4, 5, 6 and 15 map to beam/truss, Tri3, Quad4, nodal-pressure Tet4, one-point Hex8, Wedge6 and node anchors respectively. Binary files and other versions are rejected. The [configuration guide](GMSH.md) gives the exact group, section, elastic/J2 material, fixed/prescribed motion, nodal load and explicit/static/modal settings. Pass `--gmsh-config FILE.json` or use bare `--gmsh-config` to select the neighboring `<stem>.oe.json`. Without that flag, only inspection is available. Raw estimates use reference steel (210 GPa, ν = 0.3, 7850 kg/m³), 1 mm shells and 10 mm diameter beams. `wave_speed_source` distinguishes `reference_steel` from `deck_materials`.

### Quality, wave speeds and DT2MS

[inspect_mesh_quality](src/common/mesh_quality.hpp) works on reference coordinates in double precision without initializing a solve. `--export-initial-vtu` uses the [raw little-endian UInt64 writer](src/io/vtu_writer.hpp), zero displacement, velocity and stress fields, alive cells and additional `cfl_dt_s`, `min_jacobian`, `aspect_ratio` arrays in VTU cell order. Rigid, point and discrete cells have zero diagnostic fields and do not enter the ranking.

| Kind | Minimum scaled Jacobian | Characteristic length |
| --- | --- | --- |
| Hex8 | Minimum of eight oriented corner triple products divided by incident edge lengths' product | V / largest projected face area |
| Tet4 | √2 × 6V / largest corner edge product | Shortest altitude |
| Wedge6 | Minimum of six normalized corner triple products | 3V / sum of face areas |
| Quad4 | Minimum projected corner sine using the mid-surface normal | Area / longest edge |
| Tri3 | 4√3 × oriented area / sum of squared edge lengths | Area / longest edge |
| Beam, truss, cable | +1 for positive length, −1 otherwise | Chord length |

Shell orientation is local, so reversing a standalone shell flips its normal without implying inversion. Jacobians are clamped to [−1, 1]. Nonpositive Jacobians and collapsed geometry count as inverted. Up to 20 such cells are listed. Poor Jacobians are below 0.2. Aspect ratio is longest / shortest edge (capped at 10³⁰), with values above 10 flagged.

The wave estimate is `dt = length / c`. Solids use the material dilatational speed √((λ + 2μ)/ρ), shells use √(E/(ρ(1−ν²))) and lines use √(E/ρ), with the peak curve slope for tabulated cables. Positive steps determine linearly interpolated quantiles and the ten shortest steps. Slowdown is median / local step. The explicit kernel uses V / largest area for Wedge6 and additional stability bounds for shells and beams. Safety factors, contact, evolving materials and integration costs can change the achieved time step and wall time.

For 1% and 5% budgets, bisection finds the largest feasible target from the minimum through the median step. Each positive-step cell contributes `m_e × max(0, (target / dt_e)² − 1)` to added mass. The denominator is their total physical mass, using density and volume, shell thickness × area or line section × length, with stored cable volume and restart inertia where applicable. The report gives `recommended_dt2ms_s = −target`, predicted speedup `target / min_dt_s`, number of scaled cells and actual added percentage. No input is modified. With no positive steps the summary uses zero and the ranking and recommendations are empty.

[Regression tests](tests/test_m18_abaqus_gmsh_quality.cpp) compare the Abaqus example with the M12 eight-point cantilever and the Gmsh example with its one-point equivalent. The different formulations give about −2.755 mm and −3.643 mm respectively at node 95. The tests also compare four modal frequencies and a separate explicit plastic cube, check mixed assemblies, ASCII versions, blockers, a 10× bottleneck and inverted solids.

## M19 arc length and subcycling

### Proportional static continuation

Run from the repository root. The two shallow-truss decks have matching controls. Use a separate output directory for each run.

```sh
./build/openexplicit --deck examples/m19_mises_truss_riks.k --sample-every 1 --db-dir truss --json truss.json
./build/openexplicit --deck examples/m19_mises_truss_riks.inp --pvd path.pvd --plot-every 5 --json path.json
./build/openexplicit --deck examples/m19_softening_column.inp --arc-length 0.0001 --max-load-factor 0.8 --json capped.json
```

- In `*CONTROL_IMPLICIT_SOLUTION`, NSOLVR 9 reforms the tangent at each corrector. NSOLVR 6 holds the predictor tangent through the increment. The optional continuation row is `ARCLEN,ARCMTH,ARCDMP,ARCPSI,ARCALF,ARCTIM,LSMTP`. Supply it after the reserved output row or directly after the solver row in up to seven fields. A lone eight-field row is treated as output controls. Other fields in the output row have no effect here.
- ARCLEN sets the initial radius. Zero uses the norm of the first linear displacement predictor, scaled by DT0 divided by end time when DT0 is specified. ARCMTH 1 defaults to a sphere with ψ = 1. A zero weight or ARCMTH 3 gives a cylinder. For SI loads large compared to displacements choose a consistent displacement per force scale for ψ. ARCDMP is a positive upper bound on radius. DTMIN and DTMAX on `*CONTROL_IMPLICIT_AUTO` also bound the adaptive radius. The final increment can be shorter.
- ARCALF stops at the first increasing crossing of a positive load factor. Leave this field zero to traverse the peak. ARCTIM starts continuation after a load-controlled proportional ramp. LSMTP limits cumulative increments including preload. Zero disables each optional limit. `--arc-length [DL0]` enables continuation, with automatic radius for the bare flag. `--max-load-factor LPF` overrides ARCALF.
- `*STEP, NLGEOM=YES, INC=N` followed by `*STATIC, RIKS` maps to NSOLVR 9. The supported row is `initial arc, total arc, min arc, max arc, optional max LPF`. INC supplies the step limit. A preceding static step is allowed. Displacement-based termination is unsupported.
- The [continuation solver](src/implicit/arc_length.hpp) freezes the nodal, surface and body load vector at the deck end-time ordinate in the initial geometry. The path is static, with fixed homogeneous constraints. Time-dependent prescribed motion, blast, thermal and pore-fluid evolution are outside this method. A face load retains its initial direction. A nonproportional force history cannot be reconstructed from one load parameter. Use the ordinary time-domain modes for physical rates.

The predictor sign follows the previous converged increment in the metric $||Δu||² + ψ² ||f_\mathrm{ref}||² Δλ²$. The symmetric LDLᵀ solver retains negative pivots across a fold. Each correction uses the same factors for the residual and reference-load solves. Of the two quadratic roots the one most closely aligned with the trial increment is retained. A non-real intersection, invalid geometry or iteration exhaustion discards trial histories and halves the radius. KFAIL, or MAXREF when KFAIL is unset, limits retries. The next accepted radius scales by $\sqrt{\mathrm{ITEOPT}/I}$. The residual reported in JSON is normalized by $||f_\mathrm{ref}||\max(1,|λ|)$ on the free rows. LDLᵀ is used on the continuation path even with a PCG preference.

For time-controlled runs the end time is the total pseudo-arc budget. The reported `time_s` advances by accepted radius, including during unloading. Plot frames use that monotone coordinate. Plot force against displacement with `load_factor` in `glstat.csv`, `spcforc.csv` and `nodout.csv`. For the truss take node 2, $w=-u_y$, and signed apex force $-0.006λ$ N. JSON includes the current run's `load_factors` and the `arc_length` summary. `post_peak_steps` counts accepted steps below the running maximum. Checkpoint v6 ARC1 carries the reference vector, prior increment, signed load increment, peak, counts and available nodal and line work. Continuation restarts retain the same metric.

**Analytical comparison.** Let $S$ denote the physical section of each of the two identical bars. Put $y=h-w$, $L=\sqrt{1+y^2}$ and $L_0=\sqrt{1+h^2}$. The [existing axial law](src/common/beam_hl.hpp) uses engineering strain, giving signed vertical force $2ESy(1/L_0-1/L)$. The shallow Green-strain formula is $ESy(w^2-2hw)/L_0^3$. The factor ½ in Green strain cancels the two bars. In the form $2EAy(w^2-2hw)/L_0^3$ the equivalent area parameter is $A=S/2$. Substituting the full member area for A in that expression doubles the predicted peak to 0.01037829 N, giving about 50% discrepancy. The tests leave the member law and applied load unchanged and check both formulas.

With $h=0.03$ m, $E=500$ Pa and $S=1$ m², the two input formats produced identical FP64 histories over 691 steps. The force peak was 0.00519143 N, compared with 0.00518915 N in the shallow approximation. Its sampled displacement was 12.7265 mm, compared with $h(1-1/\sqrt{3})=12.6795$ mm. The later zero crossing was 59.99994 mm and the trace ended on the rising branch at 63.1060 mm. Maximum absolute force error divided by the analytical peak was 0.05018% for the shallow expression and below 0.000001% for the engineering law. Peak normalization keeps the comparison finite at zero load. Load-controlled Newton with 20 equal load increments and ten iterations converged at λ = 0.85 and failed at 0.90. The [full-integration Hex8 column](examples/m19_softening_column.inp) uses a descending J2 yield table in tension. LPF fell from 0.996708 to 0.754166 over 82 post-peak steps with maximum relative residual 2.31 × 10⁻¹⁰.

### Explicit CPU multi-rate stepping

```sh
./build/openexplicit --deck examples/m19_graded_subcycle.k --subcycle 8 --threads 4 --json graded.json
ctest --test-dir build -R test_m19_riks_subcycling_audit -V
```

`--subcycle` or `--subcycle auto` requests 8×. Explicit caps are 2, 4, 8 and 16. Zero or omission uses the original single-rate loop. Use CPU Gather or [CUDA Gather](#m22-preload-damping-and-frequency-response) for explicit solid meshes. Contact, CBIS, line or shell nodes, springs, point masses, implicit or modal analysis, multiphysics and Atomic assembly trigger a single-rate diagnostic on CPU and a rejection on CUDA. Metal has no subcycling path. The [CPU implementation](src/common/subcycling.hpp) reuses solid material returns, erosion, SPCs, prescribed motion, loads and damping on Hex8, Tet4 and Wedge6 meshes. Incident cells at loaded faces and rigid attachments stay on the fine grid. All projected Tet4 elements share a synchronized rate.

At each macro boundary the solver classifies live cells using current wave speeds. A coarser ratio $k$ requires $k\max(Δt_\min,Δt_\mathrm{tick})≤0.9Δt_e$. The shortest-step cell stays at 1×. A node takes the finest incident rate and neighboring levels differ by at most a factor of two. Coarse corner forces persist between updates. Interface velocity uses the mean of the two fine drifts. A final half-kick correction gives the same integrated coarse impulse to every corner. CSR Gather order is independent of worker count.

Step numbers count fine ticks. A macro interval ends on synchronized output, motion and termination boundaries. Requesting every tick as an output can eliminate all savings. Restart at a macro boundary with the same cap to reproduce uninterrupted steps. The v6 SUB1 block stores corner forces and per-element CFL values. JSON `subcycling` reports the actual maximum, the last tier counts at that maximum, total element evaluations, savings versus updating every cell every tick and a fallback diagnostic. A 10× median/minimum CFL ratio alone does not predict the speedup.

**Measured graded bar.** The small CLI deck illustrates the option. The [timed test](tests/m19_subcycling.hpp) constructs 200 thin (5 mm) and 20,000 coarse (50 mm) Hex8 cells. It compares the same ramp over 256 ticks of 2.5 µs, one CPU thread, FP64 Release. A local Apple Silicon run including setup took 1.111 s single-rate and 0.152 s at cap 8 (7.31×). Timing varies by machine. The four active levels carried 200, 100, 100 and 19,800 cells. There were 704,000 force evaluations instead of 5,171,200, a reduction of 86.386%.

| Final quantity | Single rate | 8× cap | Absolute relative difference |
|---|---:|---:|---:|
| Displacement at y = 0.11 m (µm) | 28.004052 | 28.002474 | 0.00564% |
| Actuator reaction (N) | 25032.099 | 25038.293 | 0.02475% |
| Internal energy (J) | 0.41873729 | 0.41873537 | 0.00046% |

The loaded energy imbalance was −0.04518%. A separate free wave changed momentum by 3.73 × 10⁻¹⁴ kg·m/s from 6.25151 kg·m/s and energy by +0.05489%. The test compares state arrays byte for byte between one and four threads and across a tick-128 checkpoint. These accuracy numbers describe this pulse and mesh. Check temporal resolution for each new load history.

### Explicit CUDA coupling

[Device tables and kernels](src/gpu/coupled_fields.hpp) allocate scalar arrays only for active physics. The [CUDA driver loop](src/gpu/structural_gpu.cu) batches up to 64 adiabatic, prescribed-temperature and undrained cycles between clock checks. It computes the previous temperature, material factors, expansion, Biot projection and plastic heat on device. Each node gathers heat in CSR order. There is no per-cycle download of velocities, the full deletion mask or element plastic work, and no per-cycle upload of interpolated element fields.

Conduction, thermal surface exchange, adaptive heat sources and free-field Darcy diffusion retain the M15 scalar integration cadence. Where a scalar solve is needed, the CPU assembles it using nodal temperatures or the projected pressure RHS and any newly deleted cell IDs. PCG uses [CUDA sparse products](src/gpu/implicit_gpu.cu), retaining unchanged matrices for each field. Direct factorization stays on CPU. Scheduled snapshots, control requests and final output still read the fields they require. Mechanical-only runs retain the original device allocations. Rebuild the CLI and plugin together for the current ABI.

[Coupling tests](tests/m19_gpu.hpp) compare the shared device formulas against CPU coupling on distorted elements and exercise deletion. CUDA builds add 73-step runtime comparisons with and without diffusion, including restart after 65 steps, when a device is available. A host formula pass alone provides no GPU timing or bitwise parity evidence.

## M19 Case 09 physical audit

**The contact convention explains nearly all of the sampled force gap in this comparison. The midspan discrepancy remains open.** The original [M10 deck](tools/gen_v1_validation_matrix.py) omits optional contact Card A. [ANSYS describes SOFT=0 as the default penalty formulation](https://lsdyna.ansys.com/wp-content/uploads/2025/04/LS-DYNA_Manual_Theory_R16.pdf#page=663). OpenExplicit has a [documented automatic choice](#formulation-and-limits) when the card is absent. For this pair the [contact law](src/common/contact_3d.hpp) scales the bulk penalty by $2\sqrt{K_1 K_2}/(K_1+K_2)=0.521759$ for the dissimilar moduli. Explicit `SOFT=0` removes that reduction. The measured 20 µs force peak rises by 127.620 kN, closing 99.95% of the 127.682 kN gap. The displacement magnitude rises by just 0.109 mm, closing 4.49% of its 2.415 mm gap. The final hammer speed moves further from R12. This agreement in one peak cannot establish equality of the contact histories. The existing solver defaults, deck and validation tolerances are unchanged.

### Controlled comparisons

[The observer](tests/m19_audit.hpp) ran nine 6 ms trajectories in about 11 s total on Apple Silicon, AppleClang Release FP64, four CPU threads and Gather. Each run took 4,500 cycles. It retained the original 301 database samples including zero and inspected every completed cycle without inserting time boundaries. Each row changes only the listed setting on a fresh model. The first two result columns use the original database grid, matching the [SCNet R12 reference](tests/data/scnet_r12_12cases.json). The remaining OpenExplicit measurements use all cycles. Positive force and impulse act upward on the hammer, opposite the reported beam-side interface resultant.

| Variant | Min midspan uz (mm) | Peak Fz (kN) | Cycle peak (kN) | Min gap (mm) | Σk at cycle peak (GN/m) | End vz (m/s) | Integrated impulse (N·s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| R12.1-190 | −9.02945 | 653.959 | — | — | — | +1.18860 | unavailable |
| Original, SOFT omitted, IRATE=1 | −6.61492 | 526.277 | 526.651 | −0.79268 | 0.69816 | +1.04838 | 352.41911 |
| SOFT=0 | −6.72344 | 653.897 | 654.945 | −0.53180 | 1.33809 | +1.54296 | 377.14794 |
| SOFT=1 | −6.56454 | 1040.541 | 1136.058 | −0.02199 | 48.75105 | +1.54954 | 377.47698 |
| CSCM IRATE=0 | −7.05885 | 513.740 | 513.857 | −0.77441 | 0.69816 | +1.31950 | 365.97521 |
| Gft × 0.5 | −6.68062 | 525.737 | 526.119 | −0.79176 | 0.69816 | +1.72333 | 386.16623 |
| Gft × 2 | −6.67522 | 526.627 | 527.002 | −0.79323 | 0.69816 | +0.96317 | 348.15865 |
| SFS=SFM=0.5 | −6.86747 | 406.300 | 406.349 | −1.19863 | 0.34908 | +1.39345 | 369.36928 |
| SFS=SFM=2 | −6.56358 | 664.750 | 665.078 | −0.51898 | 1.39632 | +1.08517 | 354.25829 |
| 8 concrete layers | −7.19714 | 536.467 | 536.959 | −0.78605 | 0.74412 | +1.60529 | 380.26469 |

- **Contact.** The gap is the hammer bottom Z minus the highest current Z among the 12 beam-top nodes under the original footprint. Negative values indicate geometric overlap. Σk reconstructs the [facet penalty](src/common/contact_setup.hpp) for each retained spring in both passes, with the half weights, current projection and unclipped CFL step. All nine peaks had 24 springs and zero stiffness caps. The force also depends on the individual projected depths, velocities, damping and friction. The unilateral force can reach zero on unloading while a small geometric overlap remains.
- **Material.** At the cycle force peak the maximum tensile damage is 0.33464 in the baseline and 0.79493 with rate effects disabled. Switching IRATE off increases the deflection magnitude by 0.444 mm and lowers the sampled peak by 12.537 kN. Changing only [Gft](src/common/cscm.hpp) from 76.15551 J/m² to 38.07776 or 152.31102 J/m² holds Gfs and Gfc fixed. The two cases differ by 38.008 N·s in impulse while their sampled peaks differ by 0.891 kN.
- **Mesh.** Doubling the concrete thickness resolution from four to eight layers changes 288 Hex8 cells to 576, preserving geometry, support locations, in-plane contact grid and 96 embedded beams. The bottom probe at (0.60, −0.02, 0) m moves from external ID 246 to 442. The [CSCM regularization length](src/common/cscm.hpp) ∛V₀ drops from 44.814 to 35.569 mm. Both the discretization and the facet volume in the penalty law change. The resulting 0.582 mm increase in deflection magnitude accounts for 24.1% of the original discrepancy. This two-mesh check cannot establish mesh convergence.

### Penetration history and impulse balance

| Baseline event | Time (µs) | Gap (mm) | Σk (GN/m) | Hammer Fz (kN) | Cumulative J (N·s) |
|---|---:|---:|---:|---:|---:|
| Release | 0 | +0.50000 | 0 | 0 | 0 |
| First force | 84.065 | −0.00439 | 0.69816 | 75.388 | 0.05108 |
| Maximum force | 325.420 | −0.78852 | 0.69816 | 526.651 | 89.47219 |
| Deepest overlap | 344.065 | −0.79268 | 0.69816 | 523.161 | 99.26950 |
| First zero after impact | 722.710 | −0.03104 | 0.46544 | 0 | 205.28405 |
| Recontact | 2396.261 | −0.00176 | 0.05435 | 1.388 | 205.28499 |
| Largest midspan deflection | 3345.420 | +0.15474 | 0 | 0 | 335.18997 |
| End | 6000 | +0.52786 | 0 | 0 | 352.41911 |

The hammer is free along Z with no gravity or other Z load. The two [rigid half kicks](src/common/rigid_body.hpp) give the trapezoidal impulse $J=\sum_i(F_{i-1}+F_i)\Delta t_i/2$. Integrating the opposite of the signed midspan `rcforc` resultant gives **352.419109962 N·s**. Separately, the deck mass 49.9999968 kg times the velocity change from −6 to +1.04838265033 m/s gives **352.419109962 N·s**. The largest absolute imbalance over all cycles of all runs was 1.31 × 10⁻¹² N·s. Integrating only the 20 µs baseline samples gives 351.883188 N·s.

The [R12 fixture](tests/data/scnet_r12_12cases.json) supplies extrema and end velocity only. Its reported velocity implies a nominal momentum change of **359.43 N·s** from 50 × (1.1886 + 6). The baseline impulse is 1.95% lower, while its peak force is 19.52% lower. A direct R12 force integral needs the missing signed `rcforc` time series. Matching penetration and material-point histories would also be needed to identify the remaining deflection discrepancy. No sign, unit or missing physics term was established by these comparisons.

With Python available at configure time, CMake generates the original matrix and a separate `case09_z8.k`. The normal M19 test runs the comparisons. To keep all nine per-cycle histories, run

```sh
cmake --build build_m19 --target test_m19_riks_subcycling_audit --parallel 4
OE_M19_AUDIT_DIR=build_m19/case09_histories build_m19/test_m19_riks_subcycling_audit
```

The CSVs record SI units, database flags, spring counts, summed stiffness, hammer and beam positions, signed force, cumulative impulse, momentum change and tensile damage. To reproduce either explicit SOFT choice in a deck copy, insert a line containing `0` or `1` after the contact SFS/SFM card and before `*DATABASE_GLSTAT`. In separate CLI runs with `--threads 4 --db-dir`, all 301 samples of node 246 uz and sign-reversed slave-side Fz matched the observer exactly for each choice. Select just one side of `rcforc.csv` when integrating the signed force.

## M20 post-processing and automation

### Binary frames and visualization

The [Rust preview](desktop/src-tauri/src/d3plot_preview.rs) and [Python reader](python/pyopenexplicit/d3plot.py) follow the [C++ structural reader](src/io/d3plot_reader.hpp). Use the unnumbered root. Control words 11, 15 and 17 (zero-based) must be 1, 4 and 6 at a common little-endian word size of 4 or 8 bytes. The readers accept the unpacked structural layout with MDLOPT 0 or 2. They index the root and consecutive numbered volumes at the stride computed from the control record. Only a timestamp of `-999999.0` at a frame boundary ends a volume. Titles, padding and stress values cannot create extra frames. A numbered volume must have an EOF.

- Geometry uses a shared node table and one-based connectivity. NARBS supplies external IDs. With arbitrary part numbering, NSRMU maps the last connectivity entry to the external PID. Repeated corners encode a Tet4, Wedge6 or triangular shell. The Python SDK retains the padded file rows.
- State order is the clock, globals, coordinates, optional temperature, velocity and acceleration, then solid, beam and shell records. When control word 36 is negative the final deletion flags follow **solid, shell, beam** order. A nonzero flag means live. Hiding eroded cells reveals the surviving side of each shared interface.
- Transient coordinates are already deformed. The preview uses the stored positions and derives displacement by subtracting the reference once. SP positions can lose small differences when a large coordinate offset is present. Select `--d3plot-prec dp` when this matters. Riks uses cumulative arc length as the output clock. Desktop recognizes this via the run's `summary.json`.
- The first six solid and middle-surface shell values give Cauchy stresses. The displayed von Mises stress is the square root of half the sum of the three squared pairwise normal-stress differences plus three times the sum of squared shear stresses. Slot 6 carries effective plastic strain or a material-specific scalar. Beam resultants have different dimensions and are omitted from these ranges. The displacement legend covers all nodes. Faces use mean nodal magnitudes.
- For `d3eigv`, the clock holds frequency or buckling load factor. The CLI writes a DP family with the normalized vector added to the reference positions. Desktop uses the sibling `eigout.csv` header to choose Hz or λ. If the header is unavailable the quantity stays unclassified. The Rust frame API accepts a multiplier on the stored mode vector. The player requests unit gain once per mode and normalizes by the largest nodal vector norm for display. For diagonal D and slider fraction a, peak travel is aD (default 0.05D) and the phase factor is sin(2πφ). A zero translational mode stays fixed. The color field is the original modal magnitude.
- Desktop computes full-field extrema before [surface sampling](#m23-engineering-workstation). WebGL2 requests 150,000 logical faces, lines and points. Canvas 2D defaults to 18,000. Its binary preview checks a 1 GiB estimated decoded mesh budget and indexes at most one million frames. Manual limits affect the color mapping alone. Hidden cells and unsampled values remain in the reported true data range.

### Comparable histories

Use the same quantity, units, direction and entity on both sides. Desktop accepts numeric CSV/TSV and [ASCII](src/io/lsdyna_ascii_writer.hpp) `glstat`, `spcforc`, `rcforc` and `nodout` blocks. Node, part, set, section and contact identifiers separate histories. Contact side and element domain are part of the grouping where present. Empty measurements remain missing. ASCII precision can limit agreement.

[TypeScript](desktop/src/compare.ts) and [Python](python/pyopenexplicit/metrics.py) require finite samples in strictly increasing time order. Retain A's samples in the closed intersection of the two time intervals and interpolate B linearly there. All ten results use that grid. A single sample gives zero integrals. No common A sample is an error. For the aligned signals A, B, residual r = A − B and floor ε = 10⁻³⁰, the definitions are

| Quantity | Definition |
| --- | --- |
| `peak_a`, `peak_b` | First signed sample at the maximum absolute magnitude of each signal |
| `peak_error_pct` | 100 (abs(peak_a) − abs(peak_b)) / max(abs(peak_b), ε) |
| `rmse`, `max_abs_error` | sqrt(mean(r²)), max(abs(r)) |
| `nrmse_pct` | 100 rmse / max(max(B) − min(B), abs(peak_b), ε) |
| `impulse_a`, `impulse_b` | Signed trapezoidal integral using each actual time increment |
| `impulse_error_pct` | 100 (impulse_a − impulse_b) / max(abs(impulse_b), ε) |
| `overlap_points` | Number of retained A samples |

An integral has the units of the signal times the abscissa. Only force integrated over physical time yields impulse. In particular, a Riks integral uses arc length. Near-zero references can give very large percentages. Inspect the raw peaks, integrals and residuals before interpreting the percentages.

### Parameter sweeps and datasets

The [Desktop generator](desktop/src-tauri/src/doe.rs) scans main-deck numeric literals in LS-DYNA `*PARAMETER` and `*PARAMETER_LOCAL`, or Abaqus `*PARAMETER`. Select one or two distinct names without the LS-DYNA type prefix. Integer axes require integral samples. The last axis varies fastest. The Cartesian product is limited to 100 cases. Generated decks keep the source directory available to relative includes. Each job has its own preflight result, working directory and terminal status. See [Desktop usage](desktop/README.md) for the summary columns.

The [Python SDK](python/README.md) supports ordered concurrent sweeps and indexed LSDA histories. Its optional NPZ and HDF5 exports preserve geometry, identifiers, original coordinates, displacement, fields and masks for graph construction. HDF5 writes one state at a time. Neither export applies a display transform.

## M21 R12 regression and Metal v2

### Five measured LS-DYNA R12 cases

The [reference file](tests/data/r12_m13_m15_refs.json) preserves the supplied double-precision MPP measurements from ANSYS v221 `lsdyna_mpp_dp_msmpi.exe`, launched with `mpiexec -n 2`. All five reference runs reported normal termination. The [regression](tests/m21_r12.hpp) runs the installed build's CLI preflight and solves each example on CPU in FP64. OpenExplicit stops at the specified deck time. R12 end times in the JSON include any last-step overshoot. Values below are rounded for display. Checks use the full reference precision.

| Case | Metric (SI) | R12 | OpenExplicit FP64 | Absolute relative error | Limit |
|---|---|---:|---:|---:|---:|
| [Taylor](examples/m13_taylor_jc.k) | Final L/L₀ | 0.670255894 | 0.660161831 | 1.5060% | 2% |
| | Final IE (J) | 39.69573885 | 40.11018320 | 1.0441% | 2% |
| | Initial KE (J) | 40.60097094 | 40.60097094 | <1e−10% | 0.1% |
| [Pile–soil SSI](examples/m13_geotech_ssi.k) | Maximum ux over all nodes and cycles (m) | 0.00516733238 | 0.00513501732 | 0.6254% | 1.5% |
| | Final KE (J) | 16.52457344 | 16.19249788 | 2.0096% | 3% |
| [Lead-rubber bearing](examples/m14_lrb_rubber.k) | Final IE (J) | 377.535517 | 377.696724 | 0.04270% | 0.2% |
| | External work (J) | 377.560066 | 377.696594 | 0.03616% | 0.2% |
| [CFRP](examples/m14_cfrp_impact.k) | Striker vz (m/s) | −143.342276 | −145.180025 | 1.2821% | 2% |
| | Striker dz (m) | −0.017434712 | −0.017592433 | 0.9046% | 1.5% |
| [Thermal bar](examples/m15_thermal_bar.k) | Minimum temperature (K) | 300.20337176 | 300.20360372 | 0.0000773% | 0.01% |
| | Node 9 dz (m) | 0.000601401018 | 0.000601402410 | 0.000232% | 0.1% |
| | Final IE (J) | −3.60141e−17 | 2.60453e−20 | Absolute IE only | <1e−6 J |

R12 retains 64 of 64 degraded shells at default `TFAIL=0`. OpenExplicit deletes four central shells, leaving 60 of 64. The impact check therefore uses striker velocity and displacement. Other recorded quantities, including the Taylor radius ratio and peak contact force, are available for inspection without acceptance limits.

The Taylor deck keeps the original coordinates. The bearing uses the [R12 direct Ogden coefficient rows](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_II_R12.pdf#page=583) with `N=0`. The thermal example models a 1 m long steel bar with a 0.1 m square section, two Hex8 cells and 1 s steps. Its initial temperature is 300 K and both ends are held at 400 K for 20 s. `*DATABASE_TPRINT` is accepted as metadata. OpenExplicit checks temperatures from the computed field. The test uses the supplied R12 results and does not launch a licensed solver.

### Apple Silicon Metal GPU v2 capability matrix

| Component | Supported behavior |
|---|---|
| Explicit solids | Mixed Hex8 (ELFORM 1/2), Tet4 (10/13) and Wedge6 (15). The selective Hex8 and wedge rules store eight and two integration points respectively. |
| Materials | MAT_001, MAT_003/024, MAT_072R3 and MAT_159 on all five forms. CSCM accepts FHWA generation or direct parameters, Rubin Lode dependence, cap return, IRATE 0/1, Gft/Gfc/Gfs softening, ERODE, RECOV and NH/CH. |
| Applied loads | Point histories, body forces, `*LOAD_SEGMENT[_SET]`, `*LOAD_BLAST_ENHANCED` with `*LOAD_BLAST_SEGMENT[_SET]` and `*BOUNDARY_NON_REFLECTING`. Face traction follows the deformed area and is removed once all owners have eroded. |
| Integration | Gather or Atomic, CFL, mass scaling, prescribed motions, damping, section and energy output, CPU ↔ Metal FP32 checkpoints. |
| Outside this backend | FP64, independent EOS and extended material histories, beams, shells, discrete elements, point masses, CBIS, contact, rigid bodies, implicit/modal/buckling solves, multiphysics and subcycling. |

The [driver](src/gpu/metal_driver.hpp) packs the CPU pressure and load topology once. For ELFORM 13, `pressure_project` collects current and reference volumes and velocity divergence. `pressure_finish` reduces them for each (node, material) pair. Both dispatches precede the solid update in the same serial command encoder. The [material kernel](src/gpu/metal_materials.hpp) uses a separate 28-float CSCM history per point and cell summary. A model without CSCM uses a single 16-byte placeholder and a specialized pipeline.

The CPU evaluates [Kingery–Bulmash data](src/common/conwep_blast.hpp) once on the reference geometry. Before each half-kick, [applied_loads](src/gpu/metal_loads.hpp) combines incident and reflected pulses, interpolates point and pressure histories, and evaluates impedance at the current velocity. It processes one active node per thread. Split time values preserve arrival and start offsets. Force evaluation requires no intermediate host readback. Sampling, output and CFL boundaries still end batches.

```sh
./build/openexplicit --backend metal --deck examples/m21_cscm_conwep.k \
  --d3plot d3plot --binout binout0000 --vtu panel.vtu
OPENEXPLICIT_REQUIRE_METAL=1 ctest --test-dir build -R 'test_m(17|21)_' -V
```

The [M21 test](tests/test_m21_metal_v2_r12.cpp) runs the five CPU regressions on all platforms. Metal builds also execute the embedded shader bodies through ShaderHost. A visible Apple GPU adds native checks and a CLI run that reads back the panel's d3plot, binout and VTU outputs. The M17 test reports the 100,000-cell benchmark. Require a live device for performance measurements. ShaderHost timings cannot establish GPU throughput.

## M22 Preload, damping and frequency response

### Abaqus procedures and material cards

Run the [rubber bearing](examples/m22_abaqus_multistep_contact.inp) with the following commands.

~~~sh
./build/openexplicit --check-deck examples/m22_abaqus_multistep_contact.inp --json
./build/openexplicit --deck examples/m22_abaqus_multistep_contact.inp --json bearing.json
~~~

[Preflight](src/io/abaqus_preprocessor.hpp) accepts one procedure or exactly two steps starting with ordinary `*STATIC`. The [reader](src/io/abaqus_reader.hpp) resolves the two sets of controls independently. The first stage converges the preload before the next procedure starts. Unsupported chains, including a third step, are blockers.

| Second step | State at the transition |
| --- | --- |
| `*DYNAMIC, EXPLICIT` | The explicit clock continues from the static period, keeping deformations, material state and contact history. A new prescribed velocity integrates from the preloaded position. Initial velocity data are unsupported with a preload. |
| `*FREQUENCY` | Extract modes at the equilibrated configuration. Use `NLGEOM=YES` on the static step for geometric stiffness. Additional perturbation loads are unsupported. |
| `*STATIC, RIKS` | At load factor λ the force is F₁ + λ(F₂ − F₁), where F₁ and F₂ are the resolved end loads. Use homogeneous constraints. The second step has its own increment count and arc budget. Its checkpoint stores the dead load and preload count. |

For `*BOUNDARY`, `*CLOAD` and `*DLOAD`, `OP=MOD` inherits and edits individual components or faces. `OP=NEW` clears that family once at the beginning of the step. Keep OP consistent within a family. Only one GRAV vector is supported per step. Changing its region requires NEW. A `TIME=STEP TIME` curve starts at the current step origin. Inherited step-time data hold their final value. A `TIME=TOTAL TIME` curve continues across the transition.

- `*HYPERELASTIC` accepts NEO HOOKE (`C10,D1`), MOONEY-RIVLIN (`C10,C01,D1`) and OGDEN with N from 1 to 3 (`mu1,alpha1,...,muN,alphaN,D1,...,DN`). The [rubber law](src/common/hyperelastic.hpp) uses G₀ = 2(C10 + C01) for Mooney-Rivlin and C01 = 0 for Neo Hooke. Each internal Ogden coefficient is 2μᵢ/αᵢ, so its energy prefactor is 2μᵢ/αᵢ². K = 2/D1. Zero D1 selects a finite bulk modulus at ν = 0.495. Higher volume terms contribute (J − 1)⁴/D2 and (J − 1)⁶/D3 when supplied and nonzero. Test-data fitting is unsupported.
- `*SURFACE` accepts ELEMENT faces (S1–S6 as applicable, SPOS or SNEG for shells) and NODE regions. Supply slave then master to `*TIE` or `*CONTACT PAIR, INTERACTION=name`. The master must be a face surface. A named `*SURFACE INTERACTION` may contain one constant `*FRICTION` coefficient used for both static and sliding friction. Keep contact topology fixed across steps.
- Use isotropic constants for `*EXPANSION`, `*CONDUCTIVITY` and `*SPECIFIC HEAT`. Set initial nodal values with `*INITIAL CONDITIONS, TYPE=TEMPERATURE` and prescribe `*TEMPERATURE` with an optional amplitude. Single-step `*HEAT TRANSFER` (DC3D4/6/8) and `*COUPLED TEMPERATURE-DISPLACEMENT` (C3D4T/6T/8T/8RT) select M15 SOLN 1 and 2 respectively. Thermal boundaries also accept DOF 11.

### Rayleigh damping

Use `--rayleigh-alpha` (s⁻¹) and `--rayleigh-beta` (s), or material `*DAMPING, ALPHA=..., BETA=...`. Each CLI flag replaces the corresponding global and part settings. With `*DAMPING_FREQUENCY_RANGE` the fit uses ωᵢ = 2πfᵢ, β = 2 CDAMP/(ω₁ + ω₂) and α = βω₁ω₂. PSID zero selects the whole model. Part sets must resolve and overlapping assignments are rejected. For classical `*DAMPING_PART_STIFFNESS` specify a negative coefficient, for example `5,-0.0001` for β = 0.0001 s on part 5.

For Newmark, the damping force is Cv with C = αM + βK at the committed configuration. The effective tangent adds γC/(β_N Δt). In explicit analysis the mass term acts on nodal velocities. The elastic rate term is separate from the material return so its stress does not update plastic history. For an undamped bound d = h/c, the [time-step limit](src/common/solver_config.hpp) uses d/(hypot(1, β/d) + β/d). This reciprocal form avoids loss of precision for large β. Other stability limits and the time-step safety factor still apply.

### Response spectrum and steady-state FRF

~~~sh
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --spectrum-out deck.json
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --response-spectrum examples/m22_design_spectrum.csv --spectrum-dir X --cqc-damping 0.05 --spectrum-out rsa.json --vtu roof.vtu
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --frf 0:10:101 --frf-method modal --frf-out modal.csv
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --frf 0:10:101 --frf-method direct --frf-out direct.csv
~~~

The [spectral solver](src/implicit/spectral_solver.hpp) uses mass-normalized Lanczos modes. Supply NEIG in the deck or use the default of up to 12 modes. Use a mechanical modal model. The [frame example](examples/m22_seismic_frame_rsa.k) already defines a spectrum, so FRF commands on this deck also write the spectrum report. Choose distinct output paths when retaining multiple runs.

| Spectrum card | Fields |
| --- | --- |
| 1 | `MDMIN,MDMAX,FNMIN,FNMAX,0,MCOMB` selects modes and frequencies. MCOMB 0 selects SRSS and 2 selects CQC. |
| 4 | `DAMPF` is the modal damping ratio. |
| 5a | `LCTYP,DOF,LCID,SF,0,0,0,INFLAG` selects frequency in Hz (1) or period in seconds (6), axis 1–3, acceleration curve and scale. INFLAG 0, 1 and 2 select log-log, semi-log and linear interpolation. |

A CSV overrides the curve. Use `period_s,sa_mps2` or `freq_hz,sa_mps2` and increasing nonnegative abscissae. CSV interpolation is linear with constant end values. `--spectrum-dir` accepts X (default), Y, Z or a nonzero `dx,dy,dz` vector, normalized internally. `--cqc-damping` defaults to 0.05 for CSV input without deck damping settings.

For each mode the pseudo-displacement is Sa/ω², the displacement vector is Γφ Sa/ω² and base shear is M* Sa. The default `rsa.json` lists modal data, cumulative effective mass as a fraction and percentage, and both SRSS and Der Kiureghian CQC results. CQC combines signed modal contributions before taking the square root. The optional VTU adds the component envelopes at 1× to reference coordinates. These maxima need not occur simultaneously. The two-storey model gives 94.081 kN SRSS and 94.128 kN CQC with 37.998 mm at node 30.

`--frf fmin:fmax:npts` sweeps linearly in Hz. Excitation comes from the final load ordinate or, for a model without forces, unit base acceleration −Mr. `--frf-damping` overrides all modal ratios. Otherwise uniform Rayleigh damping gives ζᵣ = α/(2ωᵣ) + βωᵣ/2. Constant global velocity damping adds to α. Part damping and discrete viscous tangents are projected as a matrix. Time-varying damping and S07 relaxation require a different procedure or an explicit modal damping override. Without damping input the default is 0.05. Use `--frf-damping 0` for an undamped sweep. A singular resonance stops the solve. The default modal method truncates to the retained basis. The direct method solves the full complex dynamic stiffness by dense pivoted elimination and is intended for small and medium systems. Prescribing a common ratio can require a full modal basis. In `frf.csv` each `freq_hz,re,im,mag,phase_deg` row describes the largest translational component at that frequency. The controlling DOF may change during a sweep.

### CUDA Gather subcycling

~~~sh
./build/openexplicit --deck examples/m19_graded_subcycle.k --backend cuda --assembly gather --subcycle 8 --json graded.json
OPENEXPLICIT_REQUIRE_CUDA=1 ctest --test-dir build -R test_m22_abaqus_seismic_gpu_subcycle -V
~~~

The environment variable makes missing CUDA hardware or a CPU-only build a test failure. Without it, the shared planner tests run everywhere and the log reports a skipped device comparison when CUDA is unavailable.

The [device implementation](src/gpu/structural_gpu.cu) shares the [dyadic planner](src/common/subcycling.hpp) with CPU Gather. FP32 and FP64 use caps 2, 4, 8 and 16. Tier element, node and interface index lists are uploaded on classification changes. The GPU holds corner forces, velocities and interface impulses through the nested Verlet steps. Synchronization occurs at macro boundaries and output points. Single-rate runs omit the tier workspaces. Desktop disables the option for Metal and Atomic. Rebuild both CLI and optional CUDA plugin from this release because their shared C++ object layouts use ABI 3.

`eval_savings_pct` compares element evaluations to updating every active element on every fine tick. At cap 2 every live element still runs at least every other tick, so the theoretical ceiling is 50% and fine elements lower it further. Ratios 4 and above can exceed 60% on sufficiently graded meshes. Measure runtime separately on the target GPU, including the cost of launches and output.

## M23 Engineering workstation

### Parametric input and verification

[Template Studio](desktop/src/templates.ts) emits self-contained SI decks. The generator rejects nonfinite values, invalid section dimensions and unsupported choices before meshing. Adjustable column and rod meshes are limited to 100,000 elements. The preview counts the actual one-based node and element records. Keyword node sets use at most eight IDs per line. The [native writer and integration tests](desktop/src-tauri/src/templates.rs) use the same deck strings as the editor.

| Model | Inputs and boundary conditions | Default option combinations |
|---|---|---:|
| Column | Hex8 form 2, fixed base, CSCM `*MAT_159` or K&C `*MAT_072R3`. The charge faces the y = 0 surface at mid-height. The pushdown alternative prescribes a downward top displacement. No discrete reinforcement or CBIS. | 4 |
| Cantilever | Solid rectangle or hollow box with four walls. Clamp x = 0. Static and explicit cases ramp a point load in Z at the tip. Modal extraction requests ten modes. Both readers use the same mesh. | 12 |
| Taylor rod | Quarter-symmetry copper rod with `*MAT_015` and `*EOS_GRUNEISEN`. The impact end is restrained in Z from the start. The remaining nodes travel toward it. | 1 |
| Lead-rubber bearing | Two Mooney–Rivlin rubber layers, a 10 mm steel shim and a continuous square `*MAT_024` lead core. Apply compression, then cyclic shear by stroke or force. | 2 |
| Heated column | `*CONTROL_SOLUTION` 2, isotropic steel conduction and thermal expansion. Four lateral faces exchange heat with a constant-temperature gas by convection and radiation. The column can extend axially. | 1 |
| Riks | Two-bar Mises arch or J2 column in tension with descending yield stress. Keyword NSOLVR 9 and Abaqus `*STATIC, RIKS` use corresponding arc increments and step limits. | 4 |

The column and explicit beam use the solid subset shared by CPU, CUDA and Metal v2 FP32. Taylor uses the CPU or CUDA material path. Implicit CUDA support concerns specific solver operations as described under [M12](#m12-implicit-analysis-and-phase-transfer). Use CPU for the modal and continuation examples. The default Riks parameters reproduce small-scale teaching models. Load normalization, arc size and convergence require review after changing stiffness or units.

**Generate & Add to Queue** creates a fresh `<slug>-<timestamp>` folder under the selected directory or the default `OpenExplicit/Runs/Templates`. The queue checks keywords and runs mesh quality inspection with an initial VTU. The user starts the solve separately. Rust tests call Node to generate all 24 combinations, check CLI exit status and empty `unsupported_blockers`, compare counts, check mesh orientation and exercise the CPU queue command through normal completion. These checks establish input compatibility at the defaults. They do not validate arbitrary parameter combinations against physical measurements.

### Coordinates, picking and clipping

The [shared geometry code](desktop/src/webgl3d.ts) keeps physical coordinates at **1×**. Only frames carrying `mode_reference` apply the [normalized mode gain](#binary-frames-and-visualization). Camera zoom uses the same scale on each axis. To preserve small variations around a large datum, the renderer subtracts the same floating origin from vertices, camera center and plane position before conversion to Float32.

The Rust commands `read_vtu_preview` and `read_d3plot_frame` accept optional `maxFaces` (default 18,000, capped at 250,000) and `includeVolumes` (default false). WebGL2 requests 150,000 faces before quad triangulation. Priority elements retain every side, including internal faces, even if the requested sample is smaller. An excessive pinned set raises an error. Alive-only rendering shows the surviving side at erosion interfaces. When eroded elements are shown, those internal interfaces are suppressed.

For axis i, position fraction r and displayed world bounds, the plane is `c = min[i] + r (max[i] − min[i])`. With s = +1 normally and −1 for the inverted cut, discard exactly where `s (p[i] − c) > 0`. The boundary remains visible. The [WebGL2 renderer](desktop/src/webglRenderer.ts) uses this rule for both shaded fragments and the depth-tested RGBA8 pick pass. The 24-bit color indexes a face record containing the original element number. Zero denotes background. Red CFL cells occupy a foreground depth range. The [Canvas fallback](desktop/src/canvas3d.ts) clips edges before projection and tests the resulting paths in reverse draw order.

Enabling slicing requests the connectivity of Tet4, Wedge6 and Hex8 solids. Intersections use straight element edges. Filled sections inherit the cell stress and damage or plastic strain. Displacement magnitude is the mean of nodal magnitudes on a surface face or over the parent cell for a filled section. This display does not interpolate a continuous stress solution. Above 250,000 solids the viewer explicitly falls back to surface-only clipping. The `True data` range still includes hidden and unsampled records.

The transparent PNG export re-renders the current view at 2× or 4× resolution and draws the legend at that density. Manual limits add `Clamped [min, max] · True data [lo, hi]` to the on-screen and exported legends. The scale annotation is `1× True Scale` or `Normalized Mode`.
