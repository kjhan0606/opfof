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
mpirun -np <nid> ./opfof <nstep> <nfile> <O|N>
```

- `nstep`  integer snapshot tag; selects the parameter file `params.<nstep:05d>`
  and the input file name.
- `nfile`  total number of input slab files. **Must be a multiple of `nid`.**
- `O|N`    parameter-file style: `O` = plain text (see below), `N` = full GOTPM
  `SimParameters` header.

Rank `r` reads files `[r*nfile/nid, (r+1)*nfile/nid)`, i.e. `nfile/nid`
consecutive z-slabs.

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
