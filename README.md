# OPFoF

A distributed-memory (MPI) **Friends-of-Friends** halo finder for cosmological
N-body simulations. Each MPI rank owns a contiguous slab of the simulation box
along the z axis, builds a local tree, links particles by percolation, and passes
halos that straddle a slab face to the neighbouring rank, so the union over ranks
is the full periodic FoF catalog.

Written by Juhan Kim (KIAS). Originally built for the GOTPM runs on the K-Spec /
BigRun boxes (2010); this repository is the source restored and made to build on a
modern MPI toolchain.

## Build

```sh
make            # mpicc -O2 -mcmodel=medium -o opfof opfof.c Time.c \
                #   Treewalk.fof.ordered.mod2.c read.c header.c -lm
```

Any MPI C compiler works (Intel oneAPI `mpicc`, OpenMPI `mpicc`). The old PGI
`-mp` flag is not needed -- the code has no OpenMP pragmas.

## Run

```sh
mpirun -np <nid> ./opfof <nstep> <nfile> <O|N> [key=value ...]
```

- `nstep`  integer snapshot tag; selects the parameter file `params.<nstep:05d>`
  and the input file name.
- `nfile`  total number of input slab files. **Must be a multiple of `nid`.**
- `O|N`    parameter-file style: `O` = plain text (see below), `N` = full GOTPM
  `SimParameters` header.

Rank `r` reads files `[r*nfile/nid, (r+1)*nfile/nid)`, i.e. `nfile/nid`
consecutive z-slabs.

### Options (`key=value`, optional, after the 3 required args)

| key | default | meaning |
|-----|---------|---------|
| `b=`         | `0.2`         | linking length in units of `nspace` grid cells |
| `nmin=`      | `15`          | minimum members for a kept halo (was the `MinNumMem` #define) |
| `rawvel=`    | `0`           | `1` writes catalog velocity in raw code units (`vscale=1`) |
| `perrank=`   | `0`           | `1` writes one output file per rank (no rank-0 gather); files get a `.<rank>` suffix |
| `ring=`      | `1`           | `1` token-ring serialized reads (kind to a weak FS); `0` reads in parallel |
| `inprefix=`  | `SyncINITIAL` | input slab file prefix |
| `outprefix=` | `FoF`         | output prefix (`<p>_halo_cat`, `<p>_member_particle`) |

Example: `mpirun -np 16 ./opfof 1 32 O b=0.2 nmin=20 perrank=1 ring=0`

Pick `nid` so a slab is thicker than the largest halo: OPFoF keeps a halo on a rank
only if its z-extent stays inside `[zmin+link, zmax-link]`, and a halo that spans a
whole rank domain is dropped. The final stage prints a `WARNING` naming any such
lost halo, so watch for it if you push `nid` high.

## Input files

`SyncINITIAL.<nstep:05d><file:05d>`, ordered so that the file index increases with
z (file 0 is the lowest-z slab). For the `O` style each file is:

| field | type | note |
|-------|------|------|
| `zstart` | `float32` | informational |
| `zwidth` | `float32` | informational |
| `mp`     | `int32`   | particle count in this file |
| `mp` x record | see below | the particles |

Particle record (`READTYPE` in `fof.h`, 32 bytes, packed, native endian):

```c
struct { float x, y, z, vx, vy, vz; long long indx; };
```

Positions `x,y,z` are in **grid units** `[0, nx)` (with `XYZDBL` undefined,
`XofP(p)=p->x`). The linking length is `b * nspace` grid cells (`b=0.2`).

## Parameter file (`O` style, `params.<nstep:05d>`)

Five whitespace-separated lines:

```
size hubble
npower omep omepb omepl bias smooth
nx ny nz nspace
ntree ntree1 theta
zinit astep anow
```

`pscale = size/nx` converts halo positions to `h^-1 Mpc`; `nspace` is the particle
grid spacing in force-mesh cells.

## Output files

- `FoF_halo_cat.<nstep:05d>` -- a 48-byte run header (`float size,hubble,npower,
  omep,omepb,omepl,bias; int nx,nspace; float amax,astep,anow`) followed by one
  `HaloQ` record per halo:

  ```c
  struct { size_t np; float x, y, z, vx, vy, vz; };   /* 32 bytes; pos in h^-1 Mpc */
  ```

- `FoF_member_particle.<nstep:05d>` -- the member particles of every halo,
  concatenated in catalog order (same `particle` layout as the input record;
  positions in grid units, velocity as stored). Split by the catalog `np` values.

Only halos with at least `MinNumMem` (15, see `fof.h`) members are written.

## Domain decomposition and boundaries

A halo is kept on rank `r` only if its z-extent lies inside
`[zmin_r + link, zmax_r - link]`. Halos touching the bottom face are handed to the
neighbouring rank (`WriteBottomFaceContact` / `ReadBottomFaceContact`), and the
rank `0 <-> nid-1` exchange closes the periodic z boundary, so no halo is lost or
double-counted across slabs.

## Python companions (`python/`)

- `opfof_io.py` -- write particles into OPFoF slab files, run it, and parse the
  output catalog + member particles back into numpy arrays. Handles the per-rank
  files and recomputes halo velocities from member means (bypassing the code-unit
  `vscale`). Set `OPFOF_BIN` / `MPIRUN` env vars to point at the binary / launcher.
- `opfof_post.py` -- spherical-overdensity masses (`M200c`, `M500c`, ...) and
  iterative gravitational unbinding, computed from the halo centres plus the
  particle set. These add what pure FoF lacks (SO masses, unbinding) without
  touching the C code.

## Changes from the original 2010 source

- Builds on a modern MPI toolchain (Intel oneAPI / OpenMPI `mpicc`); dropped the
  PGI `-mp` flag.
- Runtime options (`b`, `nmin`, prefixes, `rawvel`, `perrank`, `ring`) instead of
  recompiling; non-cubic boxes allowed (`ny=nz=nx` force removed).
- Fixed the uninitialized `amax` in the `O` path that produced a garbage velocity
  `vscale`; `amax` is now read (optional 6th value) or defaults to 1.
- Per-rank parallel output and optional parallel reads (no rank-0 gather / no read
  serialization).
- `linked` scratch grows with the rank's particle count instead of a fixed 3.2 GB
  (`MaxLinkedParticles`) buffer.
- Clean synchronized shutdown (`MPI_Barrier` + `MPI_Finalize`) so per-rank output
  does not leave stragglers to be SIGKILLed by the launcher.
- A `WARNING` when a halo spans a full rank z-domain and is dropped (thin slabs).
