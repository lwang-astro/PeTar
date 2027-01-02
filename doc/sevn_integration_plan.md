# SEVN Integration: Status, Defects, and Development Plan

Status: 2027-01-02 — D1 (SEVN random seed from PeTar's parallel random generator) was
implemented in 1893e (release.note entry 163); D2 (GW merger recoil in the SEVN path)
and D3 (3D compact-object spins under SEVN) were implemented in 1868e (release.note
entry 134); all three are kept as pointers; the open items are D4, D5, D6, §2 and §3
Q1. Earlier status (2026-10-26):
SEVN runs work end to end for no-primordial-binary
clusters (N=1k, 12 Myr: 38 type-change + 9 sn_kick events recorded);
binary-rich scenarios were blocked by a pre-existing, family-independent IC
hard failure — root-caused (manual dt_soft over-enlargement + massive-star
r_search growth; lessons-learned, Simulation Execution, 2026-10-04 entry)
and mitigated at parameter/sample level (auto dt via petar.find.dt plus
'--hermite-n-neighbor-max 2000', documented in the N1k-binaries samples;
ticket archived 2026-10-26). Resolved items and false
alarms are recorded in
`.github/skills/petar-nbody-simulation/assets/lessons-learned.md`, not here —
this document lists only open defects and questions.

## 1. Confirmed Defects (Require Development)

### D1 SEVN random seed — implemented in 1893e
- Every SEVN `Star`/`Binstar` construction in `evolve_sevn.cpp` draws its seed from
  PeTar's parallel random generator (`rand_uint64`; 0 is remapped to 1 because SEVN
  replaces a 0 seed by a non-reproducible one) since 1893e, release.note entry 163;
  `--rand-seed` and the `.randseeds` restart file therefore cover SEVN — README →
  "Random numbers in stellar evolution".

### D2 GW merger recoil (gw_kick) in the SEVN path — implemented in 1868e
- The SEVN branch of `evolveBinary()` reuses the shared gw_kick chain (remnant mass,
  spin, kick; `gw_kick` stream via the shared kick writer) since 1868e, release.note
  entry 134. A runtime check of a SEVN GW merger in the `.sevnB.gw_kick` stream
  belongs to D4.

### D3 `spin_3d` under SEVN — implemented in 1868e
- Compact-object 3D chi is recorded in the SEVN path since 1868e (release.note entry
  134); non-compact stars keep the SEVN scalar spin in `spin[0]`. SEVN outputs written
  before the 3D-spin record (Nov 2026) have one spin column per star: read them with
  `spin_3d=False`.

### D4 Binary event file streams unverified under SEVN — Medium priority
- SSE streams are verified working (12 Myr no-binary run: 38 `type_change` +
  9 `sn_kick` events on `data.sevn.*`); all 9 `.sevnB` streams were opened but
  stayed empty — no primordial binaries, and dynamically formed binaries
  produced no logged BSE-binary events within 12 Myr.
- Plan: verify `.sevnB` streams with a binary-rich run (unblocked 2026-10-26:
  use the sample config — auto dt via petar.find.dt, see
  `sample/star_cluster_plummer_N1k_binaries_sevn.sh`; the former
  '--hermite-n-neighbor-max 2000' cap workaround is no longer needed since
  neighbor lists grow on demand); then mark each
  BSE event type's SEVN behaviour (native / missing / equivalent). Note the tide
  write point is unverified under SEVN; the gw_kick/binary_merge write points are
  shared with the BSE branch (D2, since 1868e).

### D5 TDE criterion field assumptions unverified under SEVN — Medium priority
- `getTDERadius()` (bse_interface.h L2421, shared region) relies on `kw`
  (SSE type), `mt/r/mco`; SEVN provides kw via the PhaseBSE mapping, but the
  semantics of `mco` (SEVN's MCO_SEVN vs BSE's mc) are **unchecked**; the actual
  triggering of the ar_interaction TDE interrupt chain (L1590-1612) under a SEVN
  build is untested.
- Plan: construct a CO+star close-encounter binary case and verify that TDE
  events are produced and recorded in SEVN mode.

### D6 Remaining BSE→SEVN capability comparison (initial survey, pending runtime confirmation)
| BSE-family feature | SEVN status |
|---|---|
| SN kick (velocity + direction) | Native (in-library); SSE `sn_kick` events verified (9 in the 12 Myr run) |
| GW merger recoil + remnant mass | Present since 1868e (D2); runtime check under D4 |
| Hyperbolic/binary TDE | Criterion shared but unverified (D5) |
| Mass transfer / CE / common envelope | Native in SEVN (evolv2_SEVN/merge_SEVN), semantics differ from BSE, events via the BEvent columns |
| Dynamical (hyperbolic) merger records | Unverified (depends on the event-flag chain working in the SEVN branch) |
| 3D spin/chi | Compact objects: 3D chi since 1868e (D3); other stars: SEVN scalar spin |
| Metallicity / table coverage | Limited: MIST **gold** set only (verified 0.7–80 M☉ at Z=0.00142857, discrete Z ≤0.00452; usage details in SKILL.md Gate 4 and `sample/star_cluster_plummer_N1k_binaries_sevn.sh`) |
| Random-number reproducibility | Seeded from `--rand-seed` via PeTar's random generator since 1893e (D1) |

## 2. Tooling Leftovers (Low priority)
- `petar.select --require sevn` is supported, but the actual selection flow for
  the sevn binary family is untested (regression-run once after a sevn build is
  installed).
- The sevn variant of `petar.bse.get.init.binary` (`petar.sevn.get.init.binary`)
  has not been adjusted for SEVN parameters (still BSE-biased assumptions);
  review before use.

## 3. Open Questions

1. The installed SEVN library is recent (built with cmake 4.4.3); divergence
   from the version the upstream PR author developed against is unevaluated —
   if `evolve_sevn.cpp`'s use of the SEVN API has version-sensitive spots,
   check them against the SEVN changelog (low priority until a SEVN upgrade).
2. Binary-rich verification (D4) was blocked by the pre-existing
   primordial-binary IC hard failure — not a SEVN defect; root-caused and
   mitigated 2026-10-26 (lessons-learned, Simulation Execution, 2026-10-04
   entry; workaround documented in the N1k-binaries samples).

## 4. Recommended Implementation Order
1. D4+D5 event-stream and TDE verification (D4 binary scenario unblocked
   2026-10-26, see D4);
2. §2 tooling leftovers.
