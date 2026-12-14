/*
  ex45_julia.c with repetitions: the whole solve (grid, operators, multigrid setup, solve)
  runs -nrep times in one process, and each repetition solves -nsolve times with the same
  operators. Repetitions after the first carry no start-up cost (process launch, MPI_Init,
  first use of each code path), so their spread measures the run-to-run noise of the solver.

  Each repetition times, from a barrier to the slowest rank:
    create  DMDA, KSP, right-hand side
    setup   operators on every level and PCSetUp (KSPSetUp)
    solve   each KSPSolve, from x = 0; the first one also factors the coarse grid
  and checks the iteration count and the L2 error against the first repetition.

  Options: -Nx -Ny -Nz as in ex45_julia.c, -nrep R (default 1), -nsolve K (default 1).
  Environment: EX45_INIT_THREAD=serialized initializes MPI with MPI_Init_thread, as MPI.jl does.
               EX45_ASSEMBLY=csr hands the operator to PETSc as CSR arrays, as ex45_rep.jl does,
               instead of inserting its entries with MatSetValuesStencil (the default, "stencil").
  The same problem and output format as ex45_rep.jl.
  Build: make -f makefile_rep PETSC_DIR=/path/to/petsc
*/

static char help[] = "3D Laplacian with multigrid, solved repeatedly in one process.\n\n";

#include <petscksp.h>
#include <petscdm.h>
#include <petscdmda.h>
#include <petscdevice.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  PetscInt  Nx, Ny, Nz;
  PetscBool csr; /* assemble the operator from CSR arrays */
} AppCtx;

static PetscErrorCode ComputeMatrix(KSP, Mat, Mat, void *);
static PetscErrorCode ComputeMatrixCSR(KSP, Mat, Mat, void *);
static PetscErrorCode FillRHS(DM, Vec);
static PetscErrorCode L2Error(DM, Vec, PetscReal *);

static inline PetscReal exact_sol(PetscReal x, PetscReal y, PetscReal z)
{
  return sin(2.0 * PETSC_PI * x) * sin(2.0 * PETSC_PI * y) * sin(2.0 * PETSC_PI * z);
}

static inline PetscReal forcing(PetscReal x, PetscReal y, PetscReal z)
{
  return 12.0 * PETSC_PI * PETSC_PI * exact_sol(x, y, z);
}

/* Start of a timed section: every rank enters it together */
static PetscErrorCode Tic(PetscLogDouble *t)
{
  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));
  PetscCall(PetscTime(t));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* End of a timed section: waits for the device's queued work, returns the slowest rank's time */
static PetscErrorCode Toc(PetscLogDouble t0, PetscReal *elapsed)
{
  PetscDeviceContext dctx;
  PetscLogDouble     t1;
  PetscReal          local;

  PetscFunctionBeginUser;
  PetscCall(PetscDeviceContextGetCurrentContext(&dctx));
  PetscCall(PetscDeviceContextSynchronize(dctx));
  PetscCall(PetscTime(&t1));
  local = (PetscReal)(t1 - t0);
  PetscCallMPI(MPI_Allreduce(&local, elapsed, 1, MPIU_REAL, MPIU_MAX, PETSC_COMM_WORLD));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* One repetition: create, set up, solve nsolve times, destroy. Prints one line per timing. */
static PetscErrorCode Repetition(AppCtx *ctx, PetscInt rep, PetscInt nsolve, PetscInt *its_ref, PetscReal *L2_ref)
{
  KSP            ksp;
  DM             da;
  Vec            x, b;
  PetscLogDouble t0;
  PetscReal      t_create, t_setup, t_solve, L2;
  PetscInt       its;

  PetscFunctionBeginUser;
  PetscCall(Tic(&t0));
  PetscCall(DMDACreate3d(PETSC_COMM_WORLD, DM_BOUNDARY_NONE, DM_BOUNDARY_NONE, DM_BOUNDARY_NONE,
                         DMDA_STENCIL_STAR, ctx->Nx, ctx->Ny, ctx->Nz, PETSC_DECIDE, PETSC_DECIDE,
                         PETSC_DECIDE, 1, 1, NULL, NULL, NULL, &da));
  PetscCall(DMSetFromOptions(da));
  /* ComputeMatrix sets every entry, so the DM only preallocates the matrix and skips
     filling its stencil with zeros first, as ex45.jl does */
  PetscCall(DMSetMatrixPreallocateOnly(da, PETSC_TRUE));
  PetscCall(DMSetUp(da));
  PetscCall(KSPCreate(PETSC_COMM_WORLD, &ksp));
  PetscCall(KSPSetDM(ksp, da));
  PetscCall(KSPSetComputeOperators(ksp, ctx->csr ? ComputeMatrixCSR : ComputeMatrix, ctx));
  PetscCall(KSPSetFromOptions(ksp));
  PetscCall(DMCreateGlobalVector(da, &b));
  PetscCall(VecDuplicate(b, &x));
  PetscCall(FillRHS(da, b));
  PetscCall(Toc(t0, &t_create));

  PetscCall(Tic(&t0));
  PetscCall(KSPSetUp(ksp));
  PetscCall(Toc(t0, &t_setup));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "rep %d create %.6f setup %.6f\n", (int)rep, (double)t_create,
                        (double)t_setup));

  for (PetscInt s = 1; s <= nsolve; s++) {
    PetscCall(Tic(&t0));
    PetscCall(KSPSolve(ksp, b, x));    /* x = 0 at the start: the initial guess is zero */
    PetscCall(Toc(t0, &t_solve));
    PetscCall(KSPGetIterationNumber(ksp, &its));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "rep %d solve %d %.6f its %d\n", (int)rep, (int)s,
                          (double)t_solve, (int)its));
    if (*its_ref < 0) *its_ref = its;
    PetscCheck(its == *its_ref, PETSC_COMM_WORLD, PETSC_ERR_PLIB,
               "repetition %d, solve %d: %d iterations, the first solve took %d", (int)rep, (int)s,
               (int)its, (int)*its_ref);
  }

  PetscCall(L2Error(da, x, &L2));
  if (*L2_ref < 0) *L2_ref = L2;
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "rep %d L2 error: %.15e rel diff %.3e\n", (int)rep, (double)L2,
                        (double)(PetscAbsReal(L2 - *L2_ref) / *L2_ref)));
  /* Parallel runs are not bitwise reproducible (the order of some sums changes between
     repetitions), so L2 is compared with a tolerance; a wrong solve shows in the iterations */
  PetscCheck(PetscAbsReal(L2 - *L2_ref) <= 1e-8 * *L2_ref, PETSC_COMM_WORLD, PETSC_ERR_PLIB,
             "repetition %d: L2 error %e, the first repetition gave %e", (int)rep, (double)L2,
             (double)*L2_ref);

  PetscCall(VecDestroy(&x));
  PetscCall(VecDestroy(&b));
  PetscCall(KSPDestroy(&ksp));
  PetscCall(DMDestroy(&da));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv)
{
  AppCtx    ctx;
  PetscInt  nrep = 1, nsolve = 1, its_ref = -1;
  PetscReal L2_ref = -1;

  /* EX45_INIT_THREAD=serialized initializes MPI as MPI.jl does (MPI_Init_thread with
     MPI_THREAD_SERIALIZED) instead of PETSc's MPI_Init, to compare the two */
  const char *init_thread = getenv("EX45_INIT_THREAD");
  PetscBool   own_mpi     = (PetscBool)(init_thread && strcmp(init_thread, "serialized") == 0);
  if (init_thread && !own_mpi) {
    fprintf(stderr, "EX45_INIT_THREAD must be serialized or unset, got %s\n", init_thread);
    return 1;
  }
  if (own_mpi) {
    int provided;
    if (MPI_Init_thread(&argc, &argv, MPI_THREAD_SERIALIZED, &provided) != MPI_SUCCESS || provided < MPI_THREAD_SERIALIZED) {
      fprintf(stderr, "MPI_Init_thread did not provide MPI_THREAD_SERIALIZED\n");
      return 1;
    }
  }

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "MPI initialized by %s\n", own_mpi ? "MPI_Init_thread(SERIALIZED)" : "PETSc"));
  {
    const char *assembly = getenv("EX45_ASSEMBLY");
    ctx.csr              = (PetscBool)(assembly && strcmp(assembly, "csr") == 0);
    PetscCheck(!assembly || ctx.csr || strcmp(assembly, "stencil") == 0, PETSC_COMM_WORLD, PETSC_ERR_ARG_WRONG,
               "EX45_ASSEMBLY must be csr or stencil, got %s", assembly);
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "operator assembled from %s\n", ctx.csr ? "CSR arrays" : "MatSetValuesStencil"));
  }
  ctx.Nx = 7; ctx.Ny = 7; ctx.Nz = 7;
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-Nx", &ctx.Nx, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-Ny", &ctx.Ny, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-Nz", &ctx.Nz, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-nrep", &nrep, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-nsolve", &nsolve, NULL));
  PetscCheck(nrep >= 1 && nsolve >= 1, PETSC_COMM_WORLD, PETSC_ERR_ARG_OUTOFRANGE,
             "-nrep and -nsolve must be at least 1, got %d and %d", (int)nrep, (int)nsolve);
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Fine grid resolution: %d × %d × %d, %d repetitions of %d solves\n",
                        (int)ctx.Nx, (int)ctx.Ny, (int)ctx.Nz, (int)nrep, (int)nsolve));

  for (PetscInt rep = 1; rep <= nrep; rep++) PetscCall(Repetition(&ctx, rep, nsolve, &its_ref, &L2_ref));

  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Outer KSP iterations: %d\n", (int)its_ref));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "L2 error: %e\n", (double)L2_ref));
  PetscCall(PetscFinalize());
  /* PETSc finalizes MPI only when it initialized it */
  if (own_mpi && MPI_Finalize() != MPI_SUCCESS) return 1;
  return 0;
}

/* Right-hand side scaled by h³ like the matrix: Dirichlet rows hold the exact value */
static PetscErrorCode FillRHS(DM dm, Vec b)
{
  DMDALocalInfo info;
  PetscScalar ***barray;
  PetscReal     Hx, Hy, Hz;

  PetscFunctionBeginUser;
  PetscCall(DMDAGetLocalInfo(dm, &info));
  Hx = 1.0 / (PetscReal)(info.mx - 1);
  Hy = 1.0 / (PetscReal)(info.my - 1);
  Hz = 1.0 / (PetscReal)(info.mz - 1);
  PetscCall(DMDAVecGetArray(dm, b, &barray));
  for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        PetscReal x = i * Hx, y = j * Hy, z = k * Hz;
        if (i == 0 || j == 0 || k == 0 || i == info.mx - 1 || j == info.my - 1 || k == info.mz - 1)
          barray[k][j][i] = exact_sol(x, y, z);
        else barray[k][j][i] = forcing(x, y, z) * Hx * Hy * Hz;
      }
    }
  }
  PetscCall(DMDAVecRestoreArray(dm, b, &barray));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* L² error against the exact solution: √(Σ err² h³) */
static PetscErrorCode L2Error(DM dm, Vec x, PetscReal *L2)
{
  DMDALocalInfo info;
  const PetscScalar ***xu;
  PetscReal     Hx, Hy, Hz, local = 0.0;

  PetscFunctionBeginUser;
  PetscCall(DMDAGetLocalInfo(dm, &info));
  Hx = 1.0 / (PetscReal)(info.mx - 1);
  Hy = 1.0 / (PetscReal)(info.my - 1);
  Hz = 1.0 / (PetscReal)(info.mz - 1);
  PetscCall(DMDAVecGetArrayRead(dm, x, &xu));
  for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        PetscReal err = PetscRealPart(xu[k][j][i]) - exact_sol(i * Hx, j * Hy, k * Hz);
        local += err * err * Hx * Hy * Hz;
      }
    }
  }
  PetscCall(DMDAVecRestoreArrayRead(dm, x, &xu));
  PetscCallMPI(MPI_Allreduce(&local, L2, 1, MPIU_REAL, MPIU_SUM, PETSC_COMM_WORLD));
  *L2 = PetscSqrtReal(*L2);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* 7-point Laplacian scaled by h³ (entries O(h)), identity rows on the boundary */
static PetscErrorCode ComputeMatrix(KSP ksp, Mat jac, Mat B, void *ctx)
{
  DM            da;
  DMDALocalInfo info;
  PetscReal     Hx, Hy, Hz, cx, cy, cz, diag;
  PetscScalar   v[7];
  MatStencil    row, col[7];

  PetscFunctionBeginUser;
  PetscCall(KSPGetDM(ksp, &da));
  PetscCall(DMDAGetLocalInfo(da, &info));
  Hx   = 1.0 / (PetscReal)(info.mx - 1);
  Hy   = 1.0 / (PetscReal)(info.my - 1);
  Hz   = 1.0 / (PetscReal)(info.mz - 1);
  cx   = Hy * Hz / Hx;
  cy   = Hx * Hz / Hy;
  cz   = Hx * Hy / Hz;
  diag = 2.0 * (cx + cy + cz);
  for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        row.i = i; row.j = j; row.k = k;
        if (i == 0 || j == 0 || k == 0 || i == info.mx - 1 || j == info.my - 1 || k == info.mz - 1) {
          v[0] = 1.0;
          PetscCall(MatSetValuesStencil(B, 1, &row, 1, &row, v, INSERT_VALUES));
        } else {
          v[0] = -cz;  col[0].i = i;     col[0].j = j;     col[0].k = k - 1;
          v[1] = -cy;  col[1].i = i;     col[1].j = j - 1; col[1].k = k;
          v[2] = -cx;  col[2].i = i - 1; col[2].j = j;     col[2].k = k;
          v[3] = diag; col[3].i = i;     col[3].j = j;     col[3].k = k;
          v[4] = -cx;  col[4].i = i + 1; col[4].j = j;     col[4].k = k;
          v[5] = -cy;  col[5].i = i;     col[5].j = j + 1; col[5].k = k;
          v[6] = -cz;  col[6].i = i;     col[6].j = j;     col[6].k = k + 1;
          PetscCall(MatSetValuesStencil(B, 1, &row, 7, col, v, INSERT_VALUES));
        }
      }
    }
  }
  PetscCall(MatAssemblyBegin(B, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(B, MAT_FINAL_ASSEMBLY));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The operator of ComputeMatrix as CSR arrays of the rows this rank owns, with the columns
   of a row in increasing order, handed to PETSc as ex45.jl does */
static PetscErrorCode ComputeMatrixCSR(KSP ksp, Mat jac, Mat B, void *ctx)
{
  DM                     da;
  DMDALocalInfo          info;
  ISLocalToGlobalMapping ltog;
  const PetscInt        *grow; /* global row of every point of the ghosted box */
  PetscInt               gxs, gys, gzs, gxm, gym, gzm, n, nz = 0, r = 0, *ia, *ja;
  PetscScalar           *va;
  PetscReal              Hx, Hy, Hz, cx, cy, cz, diag;

  PetscFunctionBeginUser;
  PetscCall(KSPGetDM(ksp, &da));
  PetscCall(DMDAGetLocalInfo(da, &info));
  PetscCall(DMDAGetGhostCorners(da, &gxs, &gys, &gzs, &gxm, &gym, &gzm));
  PetscCall(DMGetLocalToGlobalMapping(da, &ltog));
  PetscCall(ISLocalToGlobalMappingGetIndices(ltog, &grow));
  Hx   = 1.0 / (PetscReal)(info.mx - 1);
  Hy   = 1.0 / (PetscReal)(info.my - 1);
  Hz   = 1.0 / (PetscReal)(info.mz - 1);
  cx   = Hy * Hz / Hx;
  cy   = Hx * Hz / Hy;
  cz   = Hx * Hy / Hz;
  diag = 2.0 * (cx + cy + cz);
  n    = info.xm * info.ym * info.zm;
  PetscCall(PetscMalloc3(n + 1, &ia, 7 * n, &ja, 7 * n, &va));
  ia[0] = 0;
#define GROW(ii, jj, kk) grow[((kk) - gzs) * gym * gxm + ((jj) - gys) * gxm + ((ii) - gxs)]
  for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        PetscInt    c[7], m;
        PetscScalar w[7];

        if (i == 0 || j == 0 || k == 0 || i == info.mx - 1 || j == info.my - 1 || k == info.mz - 1) {
          c[0] = GROW(i, j, k); w[0] = 1.0; m = 1;
        } else {
          c[0] = GROW(i, j, k - 1); w[0] = -cz;
          c[1] = GROW(i, j - 1, k); w[1] = -cy;
          c[2] = GROW(i - 1, j, k); w[2] = -cx;
          c[3] = GROW(i, j, k);     w[3] = diag;
          c[4] = GROW(i + 1, j, k); w[4] = -cx;
          c[5] = GROW(i, j + 1, k); w[5] = -cy;
          c[6] = GROW(i, j, k + 1); w[6] = -cz;
          m    = 7;
        }
        /* A neighbor on another rank can number below this rank's rows: insertion sort */
        for (PetscInt a = 1; a < m; a++) {
          PetscInt    ca = c[a];
          PetscScalar wa = w[a];
          PetscInt    b  = a - 1;
          for (; b >= 0 && c[b] > ca; b--) { c[b + 1] = c[b]; w[b + 1] = w[b]; }
          c[b + 1] = ca; w[b + 1] = wa;
        }
        for (PetscInt a = 0; a < m; a++) { ja[nz] = c[a]; va[nz] = w[a]; nz++; }
        ia[++r] = nz;
      }
    }
  }
#undef GROW
  PetscCall(ISLocalToGlobalMappingRestoreIndices(ltog, &grow));
  PetscCall(MatSeqAIJSetPreallocationCSR(jac, ia, ja, va));
  PetscCall(MatMPIAIJSetPreallocationCSR(jac, ia, ja, va));
  PetscCall(PetscFree3(ia, ja, va));
  PetscFunctionReturn(PETSC_SUCCESS);
}
