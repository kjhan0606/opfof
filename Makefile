# OPFoF -- MPI Friends-of-Friends halo finder
#
# Build with an MPI C compiler. On a modern toolchain (Intel oneAPI mpicc or
# OpenMPI mpicc, gcc backend) the original 2010 PGI flags are dropped:
#   -mp (PGI OpenMP) is unnecessary -- there are no OpenMP pragmas.

CC      = mpicc
CFLAGS  = -O2 -mcmodel=medium -g
SRC     = opfof.c Time.c Treewalk.fof.ordered.mod2.c read.c header.c
HDR     = fof.h params.h pmheader.h Time.h Memory.h

opfof: $(SRC) $(HDR)
	$(CC) $(CFLAGS) -o $@ $(SRC) -lm

clean:
	rm -f opfof *.o
